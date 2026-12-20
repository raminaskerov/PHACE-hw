#!/usr/bin/env python3
"""
Step 3 of Metamorphic Study:
Evaluates ALL 6 canonical fold-switching proteins (KaiB, RfaH, XCL1, Mad2, CLIC1, Selecase)
against their ground-truth dual experimental structures (State A vs State B):

  1. Global 4-way benchmark:
       - Raw PHACE (all scored pairs, plus gap-filtered <20% gaps reported separately)
       - Regulated Tree Score (BranchCorr_ShrinkAPC: pure Fitch AA branch transitions + shrinkage + APC)
       - Global GaussDCA (APC)
       - ESM-2 650M CatJac (single-sequence, zero MSA)
     Measured separately on Shared, State-A-only, and State-B-only contacts (|i-j| >= 6).

  2. TREE-CLUSTER (Phylogenetic Tree Clade Deconvolution — Tree alternative to AF-Cluster DBSCAN):
     - Partitions the IQ-TREE phylogenetic tree into natural monophyletic clades (saving clade sub-MSAs to disk
       so winning clades can be fed directly into AF2/ColabFold!).
     - Scores each clade independently with Clade-DCA and Clade-RegulatedTree.
     - Directly tests whether different clades on the SAME tree FLIP preference between State A and State B!
     - Also computes between-clade differential coupling (max_clade - median_clade) to test whether
       clade heterogeneity specifically flags fold-switching contacts over Shared core contacts.

  3. Arena B Clade-Localization Ground-Truth Check:
     - Tests whether true State-A-only and State-B-only contacts are MORE clade-localized on the
       phylogenetic tree than Shared core contacts!
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
from ete3 import Tree
from sklearn.metrics import roc_auc_score, average_precision_score

REPO = Path(__file__).resolve().parents[1]
STUDY_DIR = Path(__file__).resolve().parent

sys.path.insert(0, str(REPO))
sys.path.insert(0, str(STUDY_DIR))
from distances.run_dca import compute_dca_matrices
from tree_utils import (
    read_fasta_dict, precompute_tree_structures, fitch_assign_and_count,
    score_pair_tree_distribution, fast_tree_topology, apply_apc,
)


def safe_auc(y: np.ndarray, s: np.ndarray, m: np.ndarray) -> float:
    yt, st = y[m], s[m]
    if yt.sum() < 3 or (1 - yt).sum() < 3:
        return np.nan
    return float(roc_auc_score(yt, st))


def compute_branch_corr_shrink_apc(msa: np.ndarray, ts: dict, gap_cut: float = 0.25) -> tuple[np.ndarray, np.ndarray]:
    """Our Regulated Tree Score: pure Fitch AA branch changes (gap=wildcard) + n_co/(n_co+5) shrinkage + APC."""
    M, L = msa.shape
    gap_freq = (msa == "-").mean(axis=0)
    B = np.zeros((ts["n_nodes"], L), dtype=np.float32)
    for c in range(L):
        _, ch = fitch_assign_and_count(msa[:, c].tolist(), ts)
        B[:, c] = ch
    B = B[:-1, :]
    gf_col = gap_freq < gap_cut
    B_gf = B.copy()
    B_gf[:, ~gf_col] = 0.0
    n_co = B_gf.T @ B_gf
    shrink = n_co / (n_co + 5.0)
    Bc = B_gf - B_gf.mean(axis=0, keepdims=True)
    norms = np.sqrt(np.sum(Bc * Bc, axis=0)) + 1e-8
    corr = (Bc.T @ Bc) / np.outer(norms, norms)
    score = apply_apc(np.maximum(corr, 0.0) * shrink)
    return score, n_co


def extract_monophyletic_clades(tree_path: Path, query_name: str, min_leaves: int = 35, max_frac: float = 0.65) -> list[dict]:
    """
    Extract clean monophyletic clades from the rooted IQ-TREE:
      - Collects every internal clade with min_leaves <= n_leaves <= max_frac * M,
        deduplicating nested near-identical clades (keeping clades whose leaf Jaccard < 0.85 with already-kept clades,
        preferring clades across multiple size scales plus the exact minimal clade >= min_leaves containing query).
    """
    t = Tree(str(tree_path), format=1)
    all_leaves = t.get_leaves()
    M = len(all_leaves)
    max_leaves = int(max_frac * M)

    raw_clades = []
    for idx, nd in enumerate(t.traverse("preorder")):
        if nd.is_root() or nd.is_leaf():
            continue
        lfs = [lf.name for lf in nd.get_leaves()]
        n_l = len(lfs)
        if min_leaves <= n_l <= max_leaves:
            has_q = query_name in lfs
            # Depth from root to clade root
            raw_clades.append({
                "node_id": idx,
                "node": nd,
                "leaves": lfs,
                "leaf_set": set(lfs),
                "n_leaves": n_l,
                "frac": n_l / M,
                "has_query": has_q,
                "dist_to_root": float(nd.get_distance(t)),
            })

    # Always include a clean disjoint partition (top-level split down to ~4-8 major clades)
    # Greedily expand largest node in active frontier until we have up to 8 disjoint clades >= min_leaves
    frontier = [t]
    while len(frontier) < 10:
        # Pick largest expandable node whose children include at least two subtrees >= min_leaves (or one big one)
        splittable = [
            nd for nd in frontier
            if not nd.is_leaf() and len(nd.get_leaves()) >= 2 * min_leaves
            and sum(1 for ch in nd.children if len(ch.get_leaves()) >= min_leaves) >= 1
        ]
        if not splittable:
            break
        splittable.sort(key=lambda x: len(x.get_leaves()), reverse=True)
        pick = splittable[0]
        frontier.remove(pick)
        for ch in pick.children:
            if len(ch.get_leaves()) >= min_leaves:
                frontier.append(ch)

    disjoint_sets = [set(lf.name for lf in nd.get_leaves()) for nd in frontier if len(nd.get_leaves()) <= max_leaves]

    # Combine disjoint partition clades + non-redundant diverse sub-clades (sorted largest -> smallest)
    kept = []
    def try_add(entry: dict, is_partition: bool = False):
        s = entry["leaf_set"]
        for prev in kept:
            inter = len(s & prev["leaf_set"])
            union = len(s | prev["leaf_set"])
            if inter / max(1, union) > 0.80:
                if is_partition:
                    prev["is_partition"] = True
                return
        entry = dict(entry)
        entry["is_partition"] = is_partition
        kept.append(entry)

    # First add disjoint partition clades
    for ds in disjoint_sets:
        for rc in raw_clades:
            if rc["leaf_set"] == ds:
                try_add(rc, is_partition=True)
                break

    # Add smallest query-containing clade >= min_leaves
    q_clades = sorted([rc for rc in raw_clades if rc["has_query"]], key=lambda x: x["n_leaves"])
    if q_clades:
        try_add(q_clades[0], is_partition=False)

    # Add remaining non-redundant clades (up to 18 total per protein for fast, thorough scanning)
    for rc in sorted(raw_clades, key=lambda x: x["n_leaves"], reverse=True):
        if len(kept) >= 18:
            break
        try_add(rc, is_partition=False)

    return kept


def load_phace_matrix(phace_rdata: Path, L: int) -> np.ndarray | None:
    if not phace_rdata.exists():
        return None
    df = next(iter(pyreadr.read_r(str(phace_rdata)).values()))
    mat = np.full((L, L), np.nan, dtype=np.float64)
    p1 = df["Pos1"].to_numpy(int) - 1
    p2 = df["Pos2"].to_numpy(int) - 1
    sc = pd.to_numeric(df["PHACE_Score"], errors="coerce").to_numpy(float)
    ok = np.isfinite(sc) & (sc > -0.999)
    mat[p1[ok], p2[ok]] = sc[ok]
    mat[p2[ok], p1[ok]] = sc[ok]
    return mat


def evaluate_one_protein(row) -> tuple[list[dict], list[dict], list[dict]]:
    name, acc, L = row.name, row.accession, int(row.L)
    tdir = STUDY_DIR / f"{name}_{acc}"
    msa_dir = tdir / "msa"
    masked_msa = msa_dir / f"{acc}_MaskedMSA.fasta"
    trimmed_msa = msa_dir / f"{acc}_trimmed.fasta"
    tree_path = msa_dir / f"{acc}.treefile"
    dca_path = tdir / "dca" / f"{acc}_DCA.npz"
    phace_path = tdir / "phace" / f"{acc}_PHACE.RData"
    esm_path = STUDY_DIR / "esm2_results" / f"{acc}_ESM2_CatJac.npz"

    if not (masked_msa.exists() and tree_path.exists() and dca_path.exists()):
        print(f"[SKIP] {name} {acc}: MSA/tree/DCA not ready yet.")
        return [], [], []

    # Load dual ground-truth distances (both intra-only AND 'any' incl biological oligomer contacts!)
    dnpz = np.load(tdir / f"{acc}_dual_distances.npz")
    da_in, db_in = dnpz["d_intra_a"], dnpz["d_intra_b"]
    da_any, db_any = dnpz["d_any_a"], dnpz["d_any_b"]

    # Choose 'any' distances (intra + bio-assembly inter) as primary for oligomeric fold-switchers (XCL1, CLIC1, Selecase, KaiB)
    # AND ALSO evaluate strictly intra-chain so both are 100% transparent!
    ii, jj = np.triu_indices(L, k=6)

    seqs = read_fasta_dict(masked_msa)
    # Also load unmasked trimmed MSA for cleaner clade-DCA (no extra masking artifacts on minority clades!)
    seqs_trim = read_fasta_dict(trimmed_msa) if trimmed_msa.exists() else seqs
    ts = fast_tree_topology(tree_path)
    msa_arr = np.array([list(seqs[nm]) for nm in ts["leaf_names"]])
    M = msa_arr.shape[0]
    gap_freq = (msa_arr == "-").mean(axis=0)
    gf_pair = (gap_freq[ii] < 0.20) & (gap_freq[jj] < 0.20)  # relaxed 20% for metamorphic families with domain indels

    # Note: recompute cleanly via compute_dca_matrices (returns dca_raw, dca_apc, meff) so tuple order is guaranteed!
    _, dca_global, meff_global = compute_dca_matrices(masked_msa)

    reg_tree_global, n_co_global = compute_branch_corr_shrink_apc(msa_arr, ts, gap_cut=0.20)
    phace_mat = load_phace_matrix(phace_path, L)
    phace_gf_mat = None
    if phace_mat is not None:
        phace_gf_mat = phace_mat.copy()
        high_gap = gap_freq >= 0.20
        phace_gf_mat[high_gap, :] = np.nan
        phace_gf_mat[:, high_gap] = np.nan
    esm_mat = np.load(esm_path)["catjac_apc"] if esm_path.exists() else None

    # Helper to score any LxL matrix against Shared, A-only, B-only (using chosen distance pair da, db)
    def score_matrix_dual(mat: np.ndarray, da: np.ndarray, db: np.ndarray, k_top: int):
        va, vb = da[ii, jj], db[ii, jj]
        sc = mat[ii, jj]
        ok = np.isfinite(va) & np.isfinite(vb) & np.isfinite(sc)
        m_sh = ok & (va <= 8.0) & (vb <= 8.0)
        m_a = ok & (va <= 8.0) & (vb >= 12.0)
        m_b = ok & (vb <= 8.0) & (va >= 12.0)
        m_neg = ok & (va >= 16.0) & (vb >= 16.0)

        auc_sh = safe_auc(m_sh.astype(int), sc, m_sh | m_neg)
        auc_a = safe_auc(m_a.astype(int), sc, m_a | m_neg)
        auc_b = safe_auc(m_b.astype(int), sc, m_b | m_neg)
        # Direct A-vs-B discrimination AUC among strictly switching pairs (A-only vs B-only)!
        auc_avb = safe_auc(m_a.astype(int), sc, m_a | m_b)

        ix = np.where(ok)[0]
        top = ix[np.argsort(-sc[ix], kind="mergesort")[:k_top]] if len(ix) else np.array([], int)
        h_sh = int(m_sh[top].sum())
        h_a = int(m_a[top].sum())
        h_b = int(m_b[top].sum())
        return {
            "auc_shared": auc_sh, "auc_A": auc_a, "auc_B": auc_b, "auc_AvsB": auc_avb,
            "top_shared": h_sh, "top_A": h_a, "top_B": h_b, "k_top": len(top),
            "n_sh": int(m_sh.sum()), "n_A": int(m_a.sum()), "n_B": int(m_b.sum()),
        }

    k_half = max(10, L // 2)
    global_rows = []
    global_methods = [
        ("Global_GaussDCA", dca_global),
        ("Global_RegTree", reg_tree_global),
    ]
    if phace_mat is not None:
        global_methods.append(("Global_PHACE", phace_mat))
        global_methods.append(("Global_PHACE_gf20", phace_gf_mat))
    if esm_mat is not None:
        global_methods.append(("ESM2_650M_CatJac", esm_mat))

    for dist_mode, da, db in [("any_incl_olig", da_any, db_any), ("intra_only", da_in, db_in)]:
        for mname, mat in global_methods:
            res = score_matrix_dual(mat, da, db, k_half)
            global_rows.append({
                "name": name, "accession": acc, "L": L, "M": M, "meff": round(meff_global, 1),
                "dist_mode": dist_mode, "method": mname, **res
            })

    # =========================================================================
    # EXPERIMENT 2: TREE-CLUSTER — Clade-Specific DCA & Regulated Tree on Natural Tree Clades
    # =========================================================================
    query_name = f"query_{acc}"
    clades = extract_monophyletic_clades(tree_path, query_name, min_leaves=30, max_frac=0.65)
    clade_dir = tdir / "tree_clades"
    clade_dir.mkdir(parents=True, exist_ok=True)

    clade_rows = []
    clade_dca_mats = []
    qseq_str = seqs_trim[query_name]

    for c_i, cl in enumerate(clades):
        c_fasta = clade_dir / f"clade_{c_i:02d}_n{cl['n_leaves']}.fasta"
        # Write clade sub-MSA (always include query as row 0 if missing? NO — keep PURE clade for DCA so query doesn't bias clade,
        # and save a separate query-prepended version for AF2!)
        cl_seqs = [(nm, seqs_trim[nm]) for nm in cl["leaves"] if nm in seqs_trim]
        c_fasta.write_text("".join(f">{nm}\n{sq}\n" for nm, sq in cl_seqs), encoding="utf-8")

        # Mean sequence identity of clade to query
        q_arr = np.array(list(qseq_str))
        c_arr = np.array([list(sq) for _, sq in cl_seqs])
        non_gap = c_arr != "-"
        mean_id_q = float(np.mean((c_arr == q_arr[None, :]) & non_gap) / max(1e-6, np.mean(non_gap)))

        # Clade-specific GaussDCA (returns dca_raw, dca_apc, meff)
        _, c_dca, c_meff = compute_dca_matrices(c_fasta)
        if cl["is_partition"] and c_meff >= 15.0:
            clade_dca_mats.append(c_dca)

        # Evaluate clade DCA on BOTH any_incl_olig and intra_only
        res_any = score_matrix_dual(c_dca, da_any, db_any, k_half)
        res_in = score_matrix_dual(c_dca, da_in, db_in, k_half)
        clade_rows.append({
            "name": name, "accession": acc, "clade_id": f"clade_{c_i:02d}",
            "n_leaves": cl["n_leaves"], "frac": round(cl["frac"], 3),
            "meff": round(float(c_meff), 1), "has_query": cl["has_query"],
            "is_partition": cl["is_partition"], "mean_id_to_query": round(mean_id_q, 3),
            "any_auc_sh": res_any["auc_shared"], "any_auc_A": res_any["auc_A"], "any_auc_B": res_any["auc_B"],
            "any_auc_AvsB": res_any["auc_AvsB"], "any_top_A": res_any["top_A"], "any_top_B": res_any["top_B"],
            "in_auc_sh": res_in["auc_shared"], "in_auc_A": res_in["auc_A"], "in_auc_B": res_in["auc_B"],
            "in_auc_AvsB": res_in["auc_AvsB"], "in_top_A": res_in["top_A"], "in_top_B": res_in["top_B"],
            "fasta_path": str(c_fasta),
        })

    # Differential Clade Coupling: Delta_C = max_clade(DCA) - median_clade(DCA) across disjoint clades
    if len(clade_dca_mats) >= 2:
        stack = np.stack(clade_dca_mats, axis=0)
        delta_c = np.max(stack, axis=0) - np.median(stack, axis=0)
        max_c = np.max(stack, axis=0)
        for dist_mode, da, db in [("any_incl_olig", da_any, db_any), ("intra_only", da_in, db_in)]:
            for mname, mat in [("TreeCluster_MaxCladeDCA", max_c), ("TreeCluster_DiffCladeDCA", delta_c)]:
                res = score_matrix_dual(mat, da, db, k_half)
                global_rows.append({
                    "name": name, "accession": acc, "L": L, "M": M, "meff": round(meff_global, 1),
                    "dist_mode": dist_mode, "method": mname, **res
                })

    # =========================================================================
    # EXPERIMENT 3: Arena B Ground-Truth Check (Are StateA-only / StateB-only contacts MORE clade-localized than Shared?)
    # =========================================================================
    ts_full = precompute_tree_structures(tree_path)
    col_changed = [fitch_assign_and_count(msa_arr[:, c].tolist(), ts_full)[1] for c in range(L)]

    va, vb = da_any[ii, jj], db_any[ii, jj]
    ok = np.isfinite(va) & np.isfinite(vb) & gf_pair
    cat_masks = {
        "Shared": ok & (va <= 8.0) & (vb <= 8.0),
        "StateA_only": ok & (va <= 8.0) & (vb >= 12.0),
        "StateB_only": ok & (vb <= 8.0) & (va >= 12.0),
        "Neither": ok & (va >= 16.0) & (vb >= 16.0),
    }
    rng = np.random.default_rng(42)
    tree_loc_rows = []
    for cat, mk in cat_masks.items():
        idxs = np.where(mk)[0]
        if cat == "Neither" and len(idxs) > 300:
            idxs = rng.choice(idxs, size=300, replace=False)
        for k in idxs:
            p1, p2 = int(ii[k]), int(jj[k])
            met = score_pair_tree_distribution(msa_arr[:, p1], msa_arr[:, p2], col_changed[p1], col_changed[p2], ts_full)
            tree_loc_rows.append({
                "name": name, "accession": acc, "cat": cat, "pos1": p1 + 1, "pos2": p2 + 1,
                "dca_global": round(float(dca_global[p1, p2]), 4),
                "reg_tree": round(float(reg_tree_global[p1, p2]), 4),
                **met,
            })

    return global_rows, clade_rows, tree_loc_rows


def main() -> None:
    manifest = pd.read_csv(STUDY_DIR / "metamorphic_manifest.csv")
    all_global, all_clades, all_loc = [], [], []

    for r in manifest.itertuples(index=False):
        print(f"Evaluating {r.name} ({r.accession}, L={r.L})...", flush=True)
        g, c, l = evaluate_one_protein(r)
        all_global.extend(g)
        all_clades.extend(c)
        all_loc.extend(l)

    df_g = pd.DataFrame(all_global)
    df_c = pd.DataFrame(all_clades)
    df_l = pd.DataFrame(all_loc)

    df_g.to_csv(STUDY_DIR / "results_global_4way.csv", index=False)
    df_c.to_csv(STUDY_DIR / "results_tree_clades.csv", index=False)
    df_l.to_csv(STUDY_DIR / "results_clade_localization_gt.csv", index=False)

    print("\n================================================================================")
    print("1. GLOBAL METHODS ON 6 METAMORPHIC PROTEINS (any_incl_olig, Top-L/2, sep>=6)")
    print("================================================================================")
    ga = df_g[df_g["dist_mode"] == "any_incl_olig"]
    for name, grp in ga.groupby("name", sort=False):
        print(f"\n  --- {name} ({grp['accession'].iloc[0]}, L={grp['L'].iloc[0]}, M={grp['M'].iloc[0]}, Meff={grp['meff'].iloc[0]}) "
              f"[Shared={grp['n_sh'].iloc[0]}, A-only={grp['n_A'].iloc[0]}, B-only={grp['n_B'].iloc[0]}] ---")
        print(f"  {'Method':<25} | {'AUC_Sh':>6} {'AUC_A':>6} {'AUC_B':>6} {'AvsB':>6} | {'Top Sh':>6} {'Top A':>5} {'Top B':>5}")
        for r in grp.itertuples():
            print(f"  {r.method:<25} | {r.auc_shared:6.3f} {r.auc_A:6.3f} {r.auc_B:6.3f} {r.auc_AvsB:6.3f} | {r.top_shared:6d} {r.top_A:5d} {r.top_B:5d}")

    print("\n================================================================================")
    print("2. TREE-CLUSTER CLADE DECONVOLUTION — DOES THE TREE FLIP BETWEEN STATE A & STATE B?")
    print("================================================================================")
    for name, grp in df_c.groupby("name", sort=False):
        g_ok = grp[grp["meff"] >= 15.0].copy()
        if len(g_ok) == 0:
            g_ok = grp.copy()
        g_ok["bias_any"] = g_ok["any_auc_A"] - g_ok["any_auc_B"]
        best_a = g_ok.sort_values("bias_any", ascending=False).iloc[0]
        best_b = g_ok.sort_values("bias_any", ascending=True).iloc[0]
        q_cl = g_ok[g_ok["has_query"]].sort_values("n_leaves").iloc[0] if g_ok["has_query"].any() else None
        print(f"\n  [{name}] scanned {len(grp)} clades ({len(g_ok)} with Meff>=15):")
        print(f"    Most State-A clade ({best_a['clade_id']}, n={best_a['n_leaves']}, Meff={best_a['meff']:.0f}, idQ={best_a['mean_id_to_query']:.2f}, hasQ={best_a['has_query']}): "
              f"AUC_A={best_a['any_auc_A']:.3f}, AUC_B={best_a['any_auc_B']:.3f}, AvsB={best_a['any_auc_AvsB']:.3f} | Top A={best_a['any_top_A']}, Top B={best_a['any_top_B']}")
        print(f"    Most State-B clade ({best_b['clade_id']}, n={best_b['n_leaves']}, Meff={best_b['meff']:.0f}, idQ={best_b['mean_id_to_query']:.2f}, hasQ={best_b['has_query']}): "
              f"AUC_A={best_b['any_auc_A']:.3f}, AUC_B={best_b['any_auc_B']:.3f}, AvsB={best_b['any_auc_AvsB']:.3f} | Top A={best_b['any_top_A']}, Top B={best_b['any_top_B']}")
        swing = (best_a["any_auc_A"] - best_a["any_auc_B"]) - (best_b["any_auc_A"] - best_b["any_auc_B"])
        flipped = (best_a["any_auc_A"] > best_a["any_auc_B"] + 0.05) and (best_b["any_auc_B"] > best_b["any_auc_A"] + 0.05)
        print(f"    ==> Tree Bias Swing = {swing:+.3f} | CLEAN STATE FLIP (A>B+0.05 in one clade & B>A+0.05 in another)? {flipped}")

    print("\n================================================================================")
    print("3. ARENA B GROUND-TRUTH TEST: ARE FOLD-SWITCHING CONTACTS MORE CLADE-LOCALIZED?")
    print("================================================================================")
    for cat in ["Shared", "StateA_only", "StateB_only", "Neither"]:
        g = df_l[df_l["cat"] == cat]
        g4 = g[g["n_co_branches"] >= 4]
        cl_pct = 100.0 * (g["regime"] == "Clade_Convergent").mean() if len(g) else np.nan
        tw_pct = 100.0 * (g["regime"] == "TreeWide_Convergent").mean() if len(g) else np.nan
        print(
            f"  {cat:<12} (n={len(g):4d}) | med_co={g['n_co_branches'].median():4.1f} | "
            f"CladeConv={cl_pct:5.1f}% | TreeWide={tw_pct:5.1f}% | "
            f"med_clade75(co>=4)={g4['min_clade_frac_75'].median():.3f} | med_pat={g['patristic_ratio'].median():.3f}"
        )


if __name__ == "__main__":
    main()
