#!/usr/bin/env python3
"""
113-protein uniform cohort evaluation vs Paper PHACE_Results & Supplementary Fig 1 protocol.
Keeps the 113 uniform Kaggle cluster-capped proteins strictly separate from the 16 older Oct local runs.
Computes BOTH exact all-pairs (|i-j| >= 1, directly from PHACE.RData & Dist_PDB.RData & DCA.npz)
and strict long-range (|i-j| >= 6) metrics across all 4 regimes:
  1. Strict Unbalanced (|i-j| >= 6, <=8 A vs >=16 A) + Top-L/5 precision (<=8 A)
  2. All-Pairs Unbalanced (|i-j| >= 6, <=8 A vs >8 A)
  3. Paper 1:1 Farthest Neg (|i-j| >= 6, <=8 A vs farthest n_pos)
  4. Paper Supp Fig 1A (ALL |i-j| >= 1, <=8 A vs farthest n_pos)
Also reports exact filter transparency (excluding vs including PHACE == -1 sentinel).
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, average_precision_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

REPO = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


ESM_DIRS = [
    REPO / "kaggle_batch" / "downloads" / "phace-esm2-catjac-shallow" / "extracted" / "esm2_catjac_results",
    REPO / "kaggle_batch" / "downloads" / "phace-esm2-catjac-deep88" / "extracted" / "esm2_catjac_results",
]


def find_esm_npz(pid: str) -> Path | None:
    for d in ESM_DIRS:
        p = d / f"{pid}_ESM2_CatJac.npz"
        if p.exists():
            return p
    return None


def get_cohort(pid: str) -> str:
    meta = REPO / "Data" / "checkpoints" / pid / "msa" / "search_metadata.txt"
    if meta.exists() and "capping=cluster" in meta.read_text(errors="ignore"):
        return "kaggle_cluster"
    return "local_old_oct_16"


def balance_negative_pairs_indices(
    pos1: np.ndarray,
    pos2: np.ndarray,
    dist: np.ndarray,
    target_count: int,
    max_endpoint_counts=(5, 10, 15, 20, 25),
) -> np.ndarray:
    """Exact port of balance_negative_pairs() from AnalysisCodes/ROC_Comparisons.R."""
    n = len(dist)
    if n <= target_count:
        return np.arange(n, dtype=np.int64)
    order = np.argsort(-dist, kind="mergesort")
    for cap in max_endpoint_counts:
        counts: dict[int, int] = {}
        selected = []
        for idx in order:
            p1 = int(pos1[idx])
            p2 = int(pos2[idx])
            c1 = counts.get(p1, 0)
            c2 = counts.get(p2, 0)
            if c1 < cap and c2 < cap:
                selected.append(idx)
                counts[p1] = c1 + 1
                counts[p2] = c2 + 1
                if len(selected) == target_count:
                    return np.array(selected, dtype=np.int64)
    return order[:target_count]


def load_rdata_first_df(path: Path) -> pd.DataFrame:
    res = pyreadr.read_r(str(path))
    return next(iter(res.values()))


def eval_pair_metrics(y: np.ndarray, sc: np.ndarray, valid: np.ndarray) -> tuple[float, float]:
    yt = y[valid]
    sv = sc[valid]
    if yt.sum() < 5 or (1 - yt).sum() < 5:
        return np.nan, np.nan
    return float(roc_auc_score(yt, sv)), float(average_precision_score(yt, sv))


def top_l5_stats(dist: np.ndarray, sc: np.ndarray, valid: np.ndarray, k: int) -> tuple[float, float, float]:
    idx = np.where(valid)[0]
    if len(idx) == 0:
        return np.nan, np.nan, np.nan
    top = idx[np.argsort(-sc[idx])[:k]]
    d_top = dist[top]
    return float(100.0 * (d_top <= 8.0).mean()), float(100.0 * (d_top <= 16.0).mean()), float(np.median(d_top))


def main() -> None:
    pids = sorted(p.name.replace("_pairs.csv", "") for p in (REPO / "Data" / "pairs").glob("*_pairs.csv"))
    rows = []

    # Collect pooled Top-L/5 distances (sep >= 6) for the 113 uniform cohort
    dist_buckets = {
        "Background (all sep>=6)": [],
        "Our PHACE Top-L/5": [],
        "Paper PHACE Top-L/5": [],
        "Our GaussDCA Top-L/5": [],
        "Paper GaussDCA Top-L/5": [],
        "ESM-2 650M CatJac Top-L/5": [],
    }

    for pid in pids:
        cohort = get_cohort(pid)
        ckpt = REPO / "Data" / "checkpoints" / pid
        pap_csv = REPO / "PHACE_Results" / f"{pid}.csv"
        if not pap_csv.exists():
            continue

        # Load Paper table (has ALL pairs |i-j| >= 1)
        df_pap = pd.read_csv(pap_csv)
        # Load Our PHACE.RData (ALL pairs |i-j| >= 1) & Dist_PDB.RData & DCA.npz
        df_our_phace = load_rdata_first_df(ckpt / "phace" / f"{pid}_PHACE.RData")
        df_our_dist = load_rdata_first_df(ckpt / "structure" / f"Dist_PDB_{pid}.RData")
        dca_npz = np.load(ckpt / "dca" / f"{pid}_DCA.npz")
        dca_apc = dca_npz["dca_apc"]
        meff = float(dca_npz["meff"][0])
        L = int(dca_apc.shape[0])
        k_l5 = max(1, L // 5)

        # Normalize column names & types
        df_our_phace = df_our_phace[["Pos1", "Pos2", "PHACE_Score"]].copy()
        df_our_phace["Pos1"] = df_our_phace["Pos1"].astype(np.int64)
        df_our_phace["Pos2"] = df_our_phace["Pos2"].astype(np.int64)
        df_our_phace["PHACE_Score"] = pd.to_numeric(df_our_phace["PHACE_Score"], errors="coerce")

        # Dist_PDB.RData can be matrix or dataframe; handle both
        if isinstance(df_our_dist, pd.DataFrame) and set(["Pos1", "Pos2"]).issubset(df_our_dist.columns):
            dist_col = [c for c in df_our_dist.columns if c not in ("Pos1", "Pos2")][0]
            df_d = df_our_dist[["Pos1", "Pos2", dist_col]].copy()
            df_d.columns = ["Pos1", "Pos2", "our_dist"]
            df_d["Pos1"] = df_d["Pos1"].astype(np.int64)
            df_d["Pos2"] = df_d["Pos2"].astype(np.int64)
            df_d["our_dist"] = pd.to_numeric(df_d["our_dist"], errors="coerce")
            df_all = df_our_phace.merge(df_d, on=["Pos1", "Pos2"], how="inner")
        else:
            dmat = np.asarray(df_our_dist, dtype=np.float64)
            p1a = df_our_phace["Pos1"].to_numpy()
            p2a = df_our_phace["Pos2"].to_numpy()
            valid_idx = (p1a >= 1) & (p1a <= dmat.shape[0]) & (p2a >= 1) & (p2a <= dmat.shape[1])
            df_all = df_our_phace.loc[valid_idx].copy()
            df_all["our_dist"] = dmat[df_all["Pos1"].to_numpy() - 1, df_all["Pos2"].to_numpy() - 1]

        # Attach Our GaussDCA and ESM-2 650M CatJac (when available)
        p1a = df_all["Pos1"].to_numpy()
        p2a = df_all["Pos2"].to_numpy()
        df_all["our_dca"] = dca_apc[p1a - 1, p2a - 1]
        esm_path = find_esm_npz(pid)
        if esm_path is not None:
            esm_apc = np.load(esm_path)["catjac_apc"]
            df_all["esm_catjac"] = esm_apc[p1a - 1, p2a - 1]
        else:
            df_all["esm_catjac"] = np.nan

        # Merge with Paper table on (Pos1, Pos2)
        pap_cols = ["Pos1", "Pos2", "Dist_PDB", "PHACE_Original", "PHACE_Scaled"]
        if "GaussDCA" in df_pap.columns:
            pap_cols.append("GaussDCA")
        df_pap_sub = df_pap[pap_cols].copy()
        df_pap_sub["Pos1"] = df_pap_sub["Pos1"].astype(np.int64)
        df_pap_sub["Pos2"] = df_pap_sub["Pos2"].astype(np.int64)
        for c in pap_cols[2:]:
            df_pap_sub[c] = pd.to_numeric(df_pap_sub[c], errors="coerce")

        m = df_all.merge(df_pap_sub, on=["Pos1", "Pos2"], how="inner")
        m = m[np.isfinite(m["our_dist"]) & (m["our_dist"] > 0)].copy()
        if len(m) < 50:
            continue

        pos1 = m["Pos1"].to_numpy(dtype=np.int64)
        pos2 = m["Pos2"].to_numpy(dtype=np.int64)
        sep = np.abs(pos2 - pos1)
        our_dist = m["our_dist"].to_numpy(dtype=np.float64)
        pap_dist = m["Dist_PDB"].to_numpy(dtype=np.float64)

        s_our_p = m["PHACE_Score"].to_numpy(dtype=np.float64)
        s_pap_po = m["PHACE_Original"].to_numpy(dtype=np.float64)
        s_pap_ps = m["PHACE_Scaled"].to_numpy(dtype=np.float64)
        s_our_d = m["our_dca"].to_numpy(dtype=np.float64)
        s_pap_d = m["GaussDCA"].to_numpy(dtype=np.float64) if "GaussDCA" in m.columns else np.full(len(m), np.nan)
        s_esm = m["esm_catjac"].to_numpy(dtype=np.float64)
        s_invsep = -sep.astype(np.float64)

        # Pairwise agreement between Our vs Paper (sep >= 6)
        m6 = sep >= 6
        vp_both = m6 & np.isfinite(s_our_p) & (s_our_p > -0.999) & np.isfinite(s_pap_po) & (s_pap_po > -0.999)
        rho_phace = float(spearmanr(s_our_p[vp_both], s_pap_po[vp_both])[0]) if vp_both.sum() > 20 else np.nan
        vd_both = m6 & np.isfinite(s_our_d) & np.isfinite(s_pap_d)
        rho_dca = float(spearmanr(s_our_d[vd_both], s_pap_d[vd_both])[0]) if vd_both.sum() > 20 else np.nan
        vdst = m6 & np.isfinite(our_dist) & np.isfinite(pap_dist)
        med_abs_dist_diff = float(np.median(np.abs(our_dist[vdst] - pap_dist[vdst]))) if vdst.sum() > 20 else np.nan

        # Helper to evaluate all methods on a given subset mask & distance vector
        def run_regime(idx_sub: np.ndarray, d_vec: np.ndarray, excl_neg1: bool = True) -> dict:
            y = (d_vec[idx_sub] <= 8.0).astype(np.int32)
            out = {}
            specs = [
                ("our_phace", s_our_p[idx_sub], (s_our_p[idx_sub] > -0.999) if excl_neg1 else np.ones(len(idx_sub), dtype=bool)),
                ("pap_phace", s_pap_ps[idx_sub], np.isfinite(s_pap_ps[idx_sub]) & ((s_pap_po[idx_sub] > -0.999) if excl_neg1 else True)),
                ("our_dca", s_our_d[idx_sub], np.isfinite(s_our_d[idx_sub])),
                ("pap_dca", s_pap_d[idx_sub], np.isfinite(s_pap_d[idx_sub])),
                ("esm_catjac", s_esm[idx_sub], np.isfinite(s_esm[idx_sub])),
                ("inv_sep", s_invsep[idx_sub], np.ones(len(idx_sub), dtype=bool)),
            ]
            for name, sc, vm in specs:
                vm_fin = vm & np.isfinite(sc)
                auc, aupr = eval_pair_metrics(y, sc, vm_fin)
                out[f"{name}_auc"] = auc
                out[f"{name}_aupr"] = aupr
            return out

        # Regime 1: Strict Unbalanced (sep >= 6, <=8 vs >=16) using our_dist
        r1_idx = np.where(m6 & ((our_dist <= 8.0) | (our_dist >= 16.0)))[0]
        r1 = run_regime(r1_idx, our_dist, excl_neg1=True)
        r1_incl = run_regime(r1_idx, our_dist, excl_neg1=False)

        # Regime 2: All-Pairs Unbalanced (sep >= 6, <=8 vs >8)
        r2_idx = np.where(m6)[0]
        r2 = run_regime(r2_idx, our_dist, excl_neg1=True)

        # Regime 3: Paper 1:1 Farthest Neg (sep >= 6, <=8 vs farthest n_pos)
        pos6 = np.where(m6 & (our_dist <= 8.0))[0]
        neg6_pool = np.where(m6 & (our_dist > 8.0))[0]
        if len(pos6) >= 5 and len(neg6_pool) >= 5:
            sel6 = balance_negative_pairs_indices(pos1[neg6_pool], pos2[neg6_pool], our_dist[neg6_pool], len(pos6))
            r3_idx = np.concatenate([pos6, neg6_pool[sel6]])
            r3 = run_regime(r3_idx, our_dist, excl_neg1=True)
        else:
            r3 = {}

        # Regime 4: Paper Supp Fig 1A EXACT (ALL sep >= 1, <=8 vs farthest n_pos)
        # Note: use our_dist (and also check using pap_dist to see if PDB choice changes anything!)
        pos1_all = np.where(our_dist <= 8.0)[0]
        neg1_pool = np.where(our_dist > 8.0)[0]
        if len(pos1_all) >= 5 and len(neg1_pool) >= 5:
            sel1 = balance_negative_pairs_indices(pos1[neg1_pool], pos2[neg1_pool], our_dist[neg1_pool], len(pos1_all))
            r4_idx = np.concatenate([pos1_all, neg1_pool[sel1]])
            r4 = run_regime(r4_idx, our_dist, excl_neg1=True)
            r4_incl = run_regime(r4_idx, our_dist, excl_neg1=False)
        else:
            r4, r4_incl = {}, {}

        # Top-L/5 on sep >= 6
        d6 = our_dist[m6]
        vp6 = np.isfinite(s_our_p[m6]) & (s_our_p[m6] > -0.999)
        vpp6 = np.isfinite(s_pap_ps[m6]) & (s_pap_po[m6] > -0.999)
        vd6 = np.isfinite(s_our_d[m6])
        vpd6 = np.isfinite(s_pap_d[m6])
        ve6 = np.isfinite(s_esm[m6])

        op_l5, op_16, op_med = top_l5_stats(d6, s_our_p[m6], vp6, k_l5)
        pp_l5, pp_16, pp_med = top_l5_stats(d6, s_pap_ps[m6], vpp6, k_l5)
        od_l5, od_16, od_med = top_l5_stats(d6, s_our_d[m6], vd6, k_l5)
        pd_l5, pd_16, pd_med = top_l5_stats(d6, s_pap_d[m6], vpd6, k_l5)
        es_l5, es_16, es_med = top_l5_stats(d6, s_esm[m6], ve6, k_l5)

        if cohort == "kaggle_cluster":
            # Subsample background evenly so plot isn't dominated by long proteins
            step = max(1, len(d6) // 2000)
            dist_buckets["Background (all sep>=6)"].append(d6[::step])
            for label, sc6, vm6 in [
                ("Our PHACE Top-L/5", s_our_p[m6], vp6),
                ("Paper PHACE Top-L/5", s_pap_ps[m6], vpp6),
                ("Our GaussDCA Top-L/5", s_our_d[m6], vd6),
                ("Paper GaussDCA Top-L/5", s_pap_d[m6], vpd6),
                ("ESM-2 650M CatJac Top-L/5", s_esm[m6], ve6),
            ]:
                ix = np.where(vm6)[0]
                if len(ix):
                    top = ix[np.argsort(-sc6[ix], kind="mergesort")[:k_l5]]
                    dist_buckets[label].append(d6[top])

        row = {
            "accession": pid,
            "cohort": cohort,
            "L": L,
            "meff": round(meff, 2),
            "n_pairs_sep6": int(m6.sum()),
            "pct_contacts_sep6": round(100.0 * (d6 <= 8.0).mean(), 2),
            "rho_our_vs_pap_phace": rho_phace,
            "rho_our_vs_pap_dca": rho_dca,
            "med_abs_dist_diff_A": med_abs_dist_diff,
            "our_phace_topL5": op_l5,
            "pap_phace_topL5": pp_l5,
            "our_dca_topL5": od_l5,
            "pap_dca_topL5": pd_l5,
            "esm_catjac_topL5": es_l5,
            "our_phace_topL5_medA": op_med,
            "pap_phace_topL5_medA": pp_med,
            "our_dca_topL5_medA": od_med,
            "pap_dca_topL5_medA": pd_med,
            "esm_catjac_topL5_medA": es_med,
            "r1_our_phace_auc_inclneg1": r1_incl.get("our_phace_auc", np.nan),
            "r4_our_phace_auc_inclneg1": r4_incl.get("our_phace_auc", np.nan),
            "r4_our_phace_aupr_inclneg1": r4_incl.get("our_phace_aupr", np.nan),
        }
        for prefix, d in [("r1_strict", r1), ("r2_all6", r2), ("r3_far6", r3), ("r4_supp1a", r4)]:
            for k, v in d.items():
                row[f"{prefix}_{k}"] = v
        rows.append(row)

    df = pd.DataFrame(rows)
    out_csv = RESULTS_DIR / "cohort_benchmark_metrics.csv"
    df.to_csv(out_csv, index=False)

    for coh in ["kaggle_cluster", "local_old_oct_16"]:
        sub = df[df["cohort"] == coh]
        print(f"\n==================== COHORT: {coh} (N={len(sub)}, L={sub['L'].min()}..{sub['L'].max()}, med Meff={sub['meff'].median():.1f}) ====================")
        print(f"Agreement vs Paper: median rho(Our PHACE, Paper PHACE) = {sub['rho_our_vs_pap_phace'].median():.3f} | "
              f"median rho(Our DCA, Paper DCA) = {sub['rho_our_vs_pap_dca'].median():.3f} | "
              f"median |d_our - d_paper| = {sub['med_abs_dist_diff_A'].median():.2f} A")
        print(f"Top-L/5 (<=8 A, sep>=6): Our PHACE={sub['our_phace_topL5'].mean():.1f}% (med {sub['our_phace_topL5_medA'].median():.1f} A) | "
              f"Paper PHACE={sub['pap_phace_topL5'].mean():.1f}% (med {sub['pap_phace_topL5_medA'].median():.1f} A) | "
              f"Our DCA={sub['our_dca_topL5'].mean():.1f}% (med {sub['our_dca_topL5_medA'].median():.1f} A) | "
              f"Paper DCA={sub['pap_dca_topL5'].mean():.1f}% (med {sub['pap_dca_topL5_medA'].median():.1f} A) | "
              f"ESM-2 CatJac={sub['esm_catjac_topL5'].mean():.1f}% (n={sub['esm_catjac_topL5'].notna().sum()}, med {sub['esm_catjac_topL5_medA'].median():.1f} A)")
        for reg_name, pref in [
            ("1. Strict Unbalanced (sep>=6, <=8 vs >=16)", "r1_strict"),
            ("2. All-Pairs Unbalanced (sep>=6, <=8 vs >8)", "r2_all6"),
            ("3. Paper 1:1 Farthest Neg (sep>=6)", "r3_far6"),
            ("4. Paper Supp Fig 1A EXACT (ALL sep>=1, 1:1 Farthest)", "r4_supp1a"),
        ]:
            print(f"\n  [{reg_name}]")
            print(f"  {'Method':15s} | {'Mean AUC':>9s} {'Med AUC':>9s} | {'Mean AUPR':>9s} {'Med AUPR':>9s} | {'N':>3s}")
            for label, key in [
                ("Our PHACE", "our_phace"),
                ("Paper PHACE", "pap_phace"),
                ("Our GaussDCA", "our_dca"),
                ("Paper GaussDCA", "pap_dca"),
                ("ESM-2 CatJac", "esm_catjac"),
                ("Trivial 1/|i-j|", "inv_sep"),
            ]:
                ac = sub[f"{pref}_{key}_auc"]
                ap = sub[f"{pref}_{key}_aupr"]
                print(f"  {label:15s} | {ac.mean():9.4f} {ac.median():9.4f} | {ap.mean():9.4f} {ap.median():9.4f} | {ac.notna().sum():3d}")
        if coh == "kaggle_cluster":
            m_esm = sub[sub["esm_catjac_topL5"].notna()]
            print(f"\n  [Exact Matched 3-Way Subset (N={len(m_esm)}, all with ESM-2 650M CatJac): Shallow vs Deep]")
            for bname, s in [("All matched", m_esm), ("Shallow (Meff < 150)", m_esm[m_esm["meff"] < 150]), ("Deep (Meff >= 150)", m_esm[m_esm["meff"] >= 150])]:
                print(
                    f"    {bname:22s} (n={len(s):3d}): "
                    f"Top-L/5 PHACE={s['our_phace_topL5'].mean():4.1f}% | DCA={s['our_dca_topL5'].mean():4.1f}% | ESM2={s['esm_catjac_topL5'].mean():4.1f}%  ||  "
                    f"Strict AUC PHACE={s['r1_strict_our_phace_auc'].mean():.3f} | DCA={s['r1_strict_our_dca_auc'].mean():.3f} | ESM2={s['r1_strict_esm_catjac_auc'].mean():.3f}"
                )
        print(f"  (Note: Our PHACE incl -1 sentinel -> Strict AUC={sub['r1_our_phace_auc_inclneg1'].mean():.4f} | "
              f"Supp1A AUC={sub['r4_our_phace_auc_inclneg1'].mean():.4f}, AUPR={sub['r4_our_phace_aupr_inclneg1'].mean():.4f})")

    print(f"\nSaved metrics -> {out_csv}")


if __name__ == "__main__":
    main()
