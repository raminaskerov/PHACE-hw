#!/usr/bin/env python3
"""
Arena A: 100% Offline Biological Homo-Oligomer Inter-Chain Contact Analysis.

Uses ONLY local files already on disk (zero network calls):
  - Data/checkpoints/<ID>/structure/<PDB>.pdb (including REMARK 350 BIOMT biological assemblies!)
  - Data/checkpoints/<ID>/structure/Dist_PDB_<ID>.RData (exact query->PDB residue mapping)
  - Data/pairs/<ID>_pairs.csv + Data/checkpoints/<ID>/dca/<ID>_DCA.npz
  - Data/checkpoints/<ID>/msa/<ID>_MaskedMSA.fasta (gap frequencies)
  - PHACE_Results/<ID>.csv (paper PHACE & paper GaussDCA, where present)
  - kaggle_batch/downloads/phace-esm2-catjac-shallow/extracted/esm2_catjac_results/<ID>_ESM2_CatJac.npz (25 shallow proteins)

Evaluates:
  1. True biological homo-oligomers (REMARK 350 BIOMOLECULE containing chosen chain, >=2 subunit copies)
  2. Built-in negative control: AU multi-chain crystal-packing monomers (>=2 identical chains in AU, monomeric in REMARK 350)
  3. 3-way shallow-MSA comparison (PHACE vs GaussDCA vs ESM-2 650M CatJac) on shallow biological homo-oligomers
  4. Strict intra-chain coordinate verification (our parsed Cbeta/Calpha intra-chain distances vs Dist_PDB_<ID>.RData)
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr
from scipy.spatial.distance import cdist
from sklearn.metrics import roc_auc_score, average_precision_score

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

AA3 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}


def read_fasta_gap_freq(path: Path) -> np.ndarray:
    seqs = []
    cur = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    arr = np.array([list(s) for s in seqs])
    return (arr == "-").mean(axis=0)


def parse_pdb_model1_and_remark350(pdb_path: Path):
    """
    Parse:
      - REMARK 350 biological assemblies: list of {id, desc, blocks: [(chains, {op_id: 3x4 np.ndarray})]}
      - Model 1 standard ATOM coordinates keyed by chain -> {(resno_str, ins_str): {aa, CA, CB}}
      - Title / compound metadata for biological interpretability
    """
    assemblies = []
    cur = None
    cur_chains = []
    cur_mats = {}

    title_lines = []
    compnd_lines = []
    expdta = ""

    # chain -> dict of (resno, ins) -> {'aa': aa, 'CA': xyz, 'CB': xyz}
    chain_atoms: dict[str, dict[tuple[str, str], dict]] = {}
    seen_model = False

    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        rec = line[:6]
        if rec == "TITLE ":
            title_lines.append(line[10:].strip())
        elif rec == "EXPDTA":
            expdta = line[10:].strip()
        elif rec == "COMPND" and ("MOLECULE:" in line):
            compnd_lines.append(line[10:].strip())
        elif line.startswith("REMARK 350"):
            body = line[10:].strip()
            if body.startswith("BIOMOLECULE:"):
                if cur is not None:
                    if cur_chains or cur_mats:
                        cur["blocks"].append((cur_chains, cur_mats))
                    assemblies.append(cur)
                cur = {"id": body.split("BIOMOLECULE:")[1].strip(), "blocks": [], "desc": []}
                cur_chains = []
                cur_mats = {}
            elif cur is None:
                continue
            elif "AUTHOR DETERMINED BIOLOGICAL UNIT:" in body or "SOFTWARE DETERMINED QUATERNARY STRUCTURE:" in body:
                cur["desc"].append(body)
            elif body.startswith("APPLY THE FOLLOWING TO CHAINS:"):
                if cur_chains and cur_mats:
                    cur["blocks"].append((cur_chains, cur_mats))
                    cur_chains = []
                    cur_mats = {}
                cur_chains.extend([c.strip() for c in body.split("CHAINS:")[1].split(",") if c.strip()])
            elif body.startswith("AND CHAINS:"):
                cur_chains.extend([c.strip() for c in body.split("CHAINS:")[1].split(",") if c.strip()])
            elif body.startswith("BIOMT"):
                parts = body.split()
                row_i = int(parts[0][-1]) - 1
                op_id = int(parts[1])
                vals = [float(x) for x in parts[2:6]]
                cur_mats.setdefault(op_id, [None, None, None])[row_i] = vals
        elif rec == "MODEL ":
            if seen_model:
                break
            seen_model = True
        elif rec == "ENDMDL":
            break
        elif rec == "ATOM  ":
            alt = line[16]
            if alt not in (" ", "A", "1"):
                continue
            atom_name = line[12:16].strip()
            if atom_name not in ("CA", "CB"):
                continue
            resn = line[17:20].strip().upper()
            aa = AA3.get(resn)
            if aa is None:
                continue
            ch = line[21]
            resno = line[22:26].strip()
            ins = line[26].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            key = (resno, ins)
            ch_d = chain_atoms.setdefault(ch, {})
            entry = ch_d.get(key)
            if entry is None:
                entry = {"aa": aa}
                ch_d[key] = entry
            if atom_name not in entry:
                entry[atom_name] = np.array([x, y, z], dtype=np.float64)

    if cur is not None:
        if cur_chains or cur_mats:
            cur["blocks"].append((cur_chains, cur_mats))
        assemblies.append(cur)

    # Convert BIOMT lists to 3x4 arrays
    for asm in assemblies:
        conv_blocks = []
        for chs, mats in asm["blocks"]:
            arr_mats = {}
            for op_id, rows in sorted(mats.items()):
                if all(r is not None for r in rows):
                    arr_mats[op_id] = np.array(rows, dtype=np.float64)
            conv_blocks.append((chs, arr_mats))
        asm["blocks"] = conv_blocks

    meta = {
        "title": " ".join(title_lines)[:140],
        "compnd": " | ".join(compnd_lines[:2])[:120],
        "expdta": expdta,
    }
    return assemblies, chain_atoms, meta


def map_chain_coords_to_query(
    chain_dict: dict[tuple[str, str], dict],
    mapped_df: pd.DataFrame,
    L: int,
    ref_coords: np.ndarray | None = None,
) -> tuple[np.ndarray, int, float]:
    """
    Map a PDB chain's Cbeta (Calpha for Gly) coordinates onto query alignment indices 0..L-1
    using the exact (pdb_resno, pdb_insertion_code) from Dist_PDB_<ID>.RData `mapping`.
    Returns (coords[L, 3] with NaN for unmapped, n_matched, seq_identity).
    """
    coords = np.full((L, 3), np.nan, dtype=np.float64)
    n_match = 0
    n_ident = 0

    for row in mapped_df.itertuples(index=False):
        aln_idx = int(row.alignment_position) - 1
        resno = str(row.pdb_resno).strip()
        ins = "" if pd.isna(row.pdb_insertion_code) else str(row.pdb_insertion_code).strip()
        expected_aa = str(row.structure_aa).strip()
        atom_target = str(row.atom_name).strip()  # "CA" for Gly, "CB" otherwise

        entry = chain_dict.get((resno, ins))
        if entry is None:
            continue
        xyz = entry.get(atom_target)
        if xyz is None:
            # Fallback if residue is mutated to Gly in another chain or missing CB
            if entry["aa"] == "G" and "CA" in entry:
                xyz = entry["CA"]
            else:
                continue
        coords[aln_idx] = xyz
        n_match += 1
        if entry["aa"] == expected_aa:
            n_ident += 1

    ident = (n_ident / n_match) if n_match > 0 else 0.0
    return coords, n_match, ident


def compute_min_interchain_dist(instances: list[np.ndarray], L: int) -> np.ndarray:
    """
    Given a list of subunit coordinate arrays [each (L, 3) with NaN for unmapped],
    compute the symmetric LxL matrix of minimum inter-chain Cbeta-Cbeta distances
    across all distinct subunit pairs u != v.
    """
    d_inter = np.full((L, L), np.inf, dtype=np.float64)
    n_inst = len(instances)
    if n_inst < 2:
        return d_inter

    # Check only pairs involving instance 0? No — in asymmetric homo-oligomers (e.g. 6-mer, 8-mer, 24-mer),
    # different pairs (u, v) can have slightly different conformations; compute min across all u < v
    # (cap at max 36 copies -> at most 630 pairs, fast in vectorized cdist).
    valid_masks = [np.isfinite(arr[:, 0]) for arr in instances]
    for u in range(n_inst):
        mu = valid_masks[u]
        iu = np.where(mu)[0]
        if len(iu) == 0:
            continue
        xu = instances[u][iu]
        for v in range(u + 1, n_inst):
            mv = valid_masks[v]
            iv = np.where(mv)[0]
            if len(iv) == 0:
                continue
            xv = instances[v][iv]
            d_uv = cdist(xu, xv)  # (len(iu), len(iv))
            # Map into LxL symmetrically: min(d(i_u, j_v), d(j_u, i_v))
            sub = d_inter[np.ix_(iu, iv)]
            np.minimum(sub, d_uv, out=sub)
            d_inter[np.ix_(iu, iv)] = sub
            sub_t = d_inter[np.ix_(iv, iu)]
            np.minimum(sub_t, d_uv.T, out=sub_t)
            d_inter[np.ix_(iv, iu)] = sub_t

    return d_inter


def deduplicate_instances(instances: list[tuple[str, np.ndarray]], tol_rmsd: float = 0.5) -> list[tuple[str, np.ndarray]]:
    """Remove identical/near-identical coordinate copies (e.g. duplicate BIOMT identity ops)."""
    kept = []
    for label, coords in instances:
        is_dup = False
        m1 = np.isfinite(coords[:, 0])
        for _, prev in kept:
            m = m1 & np.isfinite(prev[:, 0])
            if m.sum() >= 10:
                rmsd = float(np.sqrt(np.mean(np.sum((coords[m] - prev[m]) ** 2, axis=1))))
                if rmsd < tol_rmsd:
                    is_dup = True
                    break
        if not is_dup:
            kept.append((label, coords))
    return kept


def safe_auc_aupr(y: np.ndarray, sc: np.ndarray, mask: np.ndarray) -> tuple[float, float]:
    yt = y[mask]
    sv = sc[mask]
    if yt.sum() < 3 or (1 - yt).sum() < 3:
        return np.nan, np.nan
    return float(roc_auc_score(yt, sv)), float(average_precision_score(yt, sv))


def main() -> None:
    pids = sorted(p.name.replace("_pairs.csv", "") for p in (REPO / "Data" / "pairs").glob("*_pairs.csv"))
    uni = [
        pid for pid in pids
        if (REPO / "Data" / "checkpoints" / pid / "msa" / "search_metadata.txt").exists()
        and "capping=cluster" in (REPO / "Data" / "checkpoints" / pid / "msa" / "search_metadata.txt").read_text(errors="ignore")
    ]
    print(f"Scanning {len(uni)} uniform cluster-capped proteins (100% offline)...\n")

    prot_rows = []
    top_pair_rows = []
    sanity_fails = []

    for pid in uni:
        ckpt = REPO / "Data" / "checkpoints" / pid
        sdir = ckpt / "structure"
        pdb_path = sorted(sdir.glob("*.pdb"))[0]
        pdb_id = pdb_path.stem.upper()

        rdata = pyreadr.read_r(str(sdir / f"Dist_PDB_{pid}.RData"))
        df_dist_r = rdata["dist"]
        mp = rdata["mapping"]
        mp_valid = mp[mp["mapped"] == True].copy()
        chosen_chain = str(mp_valid["pdb_chain"].iloc[0])

        dca_npz = np.load(ckpt / "dca" / f"{pid}_DCA.npz")
        dca_apc = dca_npz["dca_apc"]
        meff = float(dca_npz["meff"][0])
        L = int(dca_apc.shape[0])
        k_l5 = max(1, L // 5)

        gap_freq = read_fasta_gap_freq(ckpt / "msa" / f"{pid}_MaskedMSA.fasta")
        assert len(gap_freq) == L, f"{pid}: gap_freq len {len(gap_freq)} != L {L}"

        assemblies, chain_atoms, pdb_meta = parse_pdb_model1_and_remark350(pdb_path)
        if chosen_chain not in chain_atoms:
            sanity_fails.append((pid, pdb_id, f"chosen_chain {chosen_chain} missing"))
            continue

        # Map chosen chain & strictly verify intra-chain distances vs Dist_PDB_<ID>.RData
        coords_c0, n_m0, ident0 = map_chain_coords_to_query(chain_atoms[chosen_chain], mp_valid, L)
        d_intra_check = cdist(coords_c0, coords_c0)
        p1_r = df_dist_r["Pos1"].to_numpy(int) - 1
        p2_r = df_dist_r["Pos2"].to_numpy(int) - 1
        d_r = df_dist_r["Distance"].to_numpy(float)
        d_ours = d_intra_check[p1_r, p2_r]
        fin_chk = np.isfinite(d_ours) & np.isfinite(d_r)
        max_abs_err = float(np.max(np.abs(d_ours[fin_chk] - d_r[fin_chk]))) if fin_chk.any() else np.nan
        frac_matched_r = float(fin_chk.mean())
        if max_abs_err > 0.10 or frac_matched_r < 0.99:
            sanity_fails.append((pid, pdb_id, f"intra_err={max_abs_err:.3f}A matched={frac_matched_r:.3f}"))

        # Map all homologous chains in the AU (>=60% of C0's mapped residues & >=90% sequence identity)
        au_homo_coords: dict[str, np.ndarray] = {chosen_chain: coords_c0}
        for ch, cdict in chain_atoms.items():
            if ch == chosen_chain:
                continue
            c_arr, nm, idn = map_chain_coords_to_query(cdict, mp_valid, L)
            if nm >= max(15, int(0.60 * n_m0)) and idn >= 0.90:
                au_homo_coords[ch] = c_arr

        # Reconstruct Biological Assembly containing chosen_chain using REMARK 350 BIOMT
        target_asm = None
        for asm in assemblies:
            all_chs = [c for chs, _ in asm["blocks"] for c in chs]
            if chosen_chain in all_chs:
                target_asm = asm
                break

        bio_instances: list[tuple[str, np.ndarray]] = []
        bio_desc = ""
        if target_asm is not None:
            bio_desc = "; ".join(target_asm["desc"])
            for chs, mats in target_asm["blocks"]:
                ops = list(mats.items()) if mats else [(1, np.hstack([np.eye(3), np.zeros((3, 1))]))]
                for ch in chs:
                    if ch not in au_homo_coords:
                        continue
                    base = au_homo_coords[ch]
                    for op_id, mat in ops:
                        R = mat[:, :3]
                        t = mat[:, 3]
                        trans = base @ R.T + t[None, :]
                        bio_instances.append((f"{ch}_op{op_id}", trans))
        bio_instances = deduplicate_instances(bio_instances)

        # Also prepare AU-only instances for crystal-packing negative control
        au_instances = deduplicate_instances([(f"{ch}_AU", arr) for ch, arr in sorted(au_homo_coords.items())])

        is_bio_homo = len(bio_instances) >= 2
        is_crystal_ctrl = (not is_bio_homo) and (len(au_instances) >= 2)
        if not is_bio_homo and not is_crystal_ctrl:
            continue

        mode = "bio_homo" if is_bio_homo else "crystal_ctrl"
        inst_list = [arr for _, arr in (bio_instances if is_bio_homo else au_instances)]
        d_inter_mat = compute_min_interchain_dist(inst_list, L)

        # Check amyloid / fibril flag transparently
        txt_all = (pdb_meta["title"] + " " + pdb_meta["compnd"]).lower()
        is_fibril = any(w in txt_all for w in ["fibril", "amyloid", "filament"])

        # Load pair table (sep >= 6) + optional ESM-2 + optional Paper PHACE/DCA
        dfp = pd.read_csv(REPO / "Data" / "pairs" / f"{pid}_pairs.csv")
        p1 = dfp["pos1"].to_numpy(int) - 1
        p2 = dfp["pos2"].to_numpy(int) - 1
        sep = np.abs(p2 - p1)
        d_intra = dfp["distance_angstrom"].to_numpy(float)
        d_inter = d_inter_mat[p1, p2]
        phace = dfp["phace_score"].to_numpy(float)
        dca = dca_apc[p1, p2].astype(float)
        gf_pair = (gap_freq[p1] < 0.05) & (gap_freq[p2] < 0.05)

        esm_path = find_esm_npz(pid)
        has_esm = esm_path is not None
        if has_esm:
            esm_apc = np.load(esm_path)["catjac_apc"]
            esm = esm_apc[p1, p2].astype(float)
        else:
            esm = np.full(len(dfp), np.nan)

        pap_path = REPO / "PHACE_Results" / f"{pid}.csv"
        has_pap = pap_path.exists()
        if has_pap:
            df_pap = pd.read_csv(pap_path)
            cols_p = ["Pos1", "Pos2", "PHACE_Original", "PHACE_Scaled"]
            if "GaussDCA" in df_pap.columns:
                cols_p.append("GaussDCA")
            df_pap = df_pap[cols_p].copy()
            for c in cols_p[2:]:
                df_pap[c] = pd.to_numeric(df_pap[c], errors="coerce")
            tmp_m = pd.DataFrame({"Pos1": p1 + 1, "Pos2": p2 + 1}).merge(df_pap, on=["Pos1", "Pos2"], how="left")
            pap_po = tmp_m["PHACE_Original"].to_numpy(float)
            pap_ps = tmp_m["PHACE_Scaled"].to_numpy(float)
            pap_dca = tmp_m["GaussDCA"].to_numpy(float) if "GaussDCA" in tmp_m.columns else np.full(len(dfp), np.nan)
        else:
            pap_po = pap_ps = pap_dca = np.full(len(dfp), np.nan)

        # Pair masks (strict sep >= 6)
        m6 = (sep >= 6) & np.isfinite(d_intra) & np.isfinite(d_inter)
        # Inter-chain-only contact definitions:
        #   Strict: d_intra >= 12.0 A AND d_inter <= 8.0 A
        #   HardFP: d_intra >= 16.0 A AND d_inter <= 8.0 A
        #   AnyNonMono: d_intra > 8.0 A AND d_inter <= 8.0 A
        m_nonmono_12 = m6 & (d_intra >= 12.0)
        m_nonmono_16 = m6 & (d_intra >= 16.0)
        m_nonmono_8 = m6 & (d_intra > 8.0)

        n_inter_only_12 = int((m_nonmono_12 & (d_inter <= 8.0)).sum())
        n_inter_only_16 = int((m_nonmono_16 & (d_inter <= 8.0)).sum())
        n_inter_only_8 = int((m_nonmono_8 & (d_inter <= 8.0)).sum())
        n_mono_contacts = int((m6 & (d_intra <= 8.0)).sum())
        bg_rate_12 = float((d_inter[m_nonmono_12] <= 8.0).mean()) if m_nonmono_12.sum() else np.nan
        bg_rate_16 = float((d_inter[m_nonmono_16] <= 8.0).mean()) if m_nonmono_16.sum() else np.nan
        bg_rate_8 = float((d_inter[m_nonmono_8] <= 8.0).mean()) if m_nonmono_8.sum() else np.nan

        # Also check close-sequence inter-chain contacts (1 <= |i-j| <= 5) directly on d_inter_mat & d_intra_check
        idx_i, idx_j = np.triu_indices(L, k=1)
        sep_all = idx_j - idx_i
        m_close = (sep_all <= 5) & np.isfinite(d_intra_check[idx_i, idx_j]) & np.isfinite(d_inter_mat[idx_i, idx_j])
        n_close_inter8 = int((m_close & (d_inter_mat[idx_i, idx_j] <= 8.0)).sum())
        n_self_inter8 = int((np.diag(d_inter_mat) <= 8.0).sum())

        # Binary inter-chain-only evaluation mask (d_intra >= 12 A, pos: d_inter <= 8 A, neg: d_inter >= 16 A)
        m_ic_bin = m_nonmono_12 & ((d_inter <= 8.0) | (d_inter >= 16.0))
        y_ic = (d_inter <= 8.0).astype(int)

        method_specs = [
            ("PHACE", phace, m6 & np.isfinite(phace) & (phace > -0.999)),
            ("PHACE_gf", phace, m6 & np.isfinite(phace) & (phace > -0.999) & gf_pair),
            ("GaussDCA", dca, m6 & np.isfinite(dca)),
            ("GaussDCA_gf", dca, m6 & np.isfinite(dca) & gf_pair),
            ("Paper_PHACE", pap_ps, m6 & np.isfinite(pap_ps) & np.isfinite(pap_po) & (pap_po > -0.999)),
            ("Paper_DCA", pap_dca, m6 & np.isfinite(pap_dca)),
            ("ESM2_CatJac", esm, m6 & np.isfinite(esm)),
        ]

        row = {
            "accession": pid,
            "pdb_id": pdb_id,
            "mode": mode,
            "is_fibril": is_fibril,
            "n_copies": len(inst_list),
            "n_au_homo": len(au_instances),
            "L": L,
            "meff": round(meff, 2),
            "has_esm": has_esm,
            "k_L5": k_l5,
            "intra_max_err_A": round(max_abs_err, 4),
            "n_mono_contacts": n_mono_contacts,
            "n_inter_only_8": n_inter_only_8,
            "n_inter_only_12": n_inter_only_12,
            "n_inter_only_16": n_inter_only_16,
            "n_close_sep1_5_inter8": n_close_inter8,
            "n_self_ii_inter8": n_self_inter8,
            "bg_rate_gt8": bg_rate_8,
            "bg_rate_ge12": bg_rate_12,
            "bg_rate_ge16": bg_rate_16,
            "bio_desc": bio_desc[:80],
            "title": pdb_meta["title"][:90],
        }

        for mname, sc, vm in method_specs:
            # 1) Inter-chain-only AUC & AUPR (among d_intra >= 12 A)
            auc, aupr = safe_auc_aupr(y_ic, sc, m_ic_bin & vm)
            row[f"{mname}_ic_auc"] = auc
            row[f"{mname}_ic_aupr"] = aupr

            # 2) Top-L/5 pairs (ranked over ALL valid sep>=6 pairs, just like standard contact prediction!)
            idx = np.where(vm)[0]
            if len(idx) == 0:
                for suf in ["topL5_mono8", "topL5_nonmono8_n", "topL5_nonmono8_rescued", "topL5_fp12_n", "topL5_fp12_rescued", "topL5_fp16_n", "topL5_fp16_rescued", "topL5_any8"]:
                    row[f"{mname}_{suf}"] = np.nan
                continue

            top = idx[np.argsort(-sc[idx], kind="mergesort")[:k_l5]]
            di_t = d_intra[top]
            dx_t = d_inter[top]

            n_mono = int((di_t <= 8.0).sum())
            n_any = int(((di_t <= 8.0) | (dx_t <= 8.0)).sum())

            m_nm8 = di_t > 8.0
            m_fp12 = di_t >= 12.0
            m_fp16 = di_t >= 16.0

            row[f"{mname}_topL5_n"] = len(top)
            row[f"{mname}_topL5_mono8"] = n_mono
            row[f"{mname}_topL5_any8"] = n_any
            row[f"{mname}_topL5_nonmono8_n"] = int(m_nm8.sum())
            row[f"{mname}_topL5_nonmono8_rescued"] = int((m_nm8 & (dx_t <= 8.0)).sum())
            row[f"{mname}_topL5_fp12_n"] = int(m_fp12.sum())
            row[f"{mname}_topL5_fp12_rescued"] = int((m_fp12 & (dx_t <= 8.0)).sum())
            row[f"{mname}_topL5_fp16_n"] = int(m_fp16.sum())
            row[f"{mname}_topL5_fp16_rescued"] = int((m_fp16 & (dx_t <= 8.0)).sum())

            # Save concrete rescued inter-chain-only pairs for inspection (primary methods only)
            if mname in ("PHACE", "PHACE_gf", "GaussDCA", "ESM2_CatJac"):
                for rank_i, r_idx in enumerate(top, start=1):
                    if d_intra[r_idx] >= 12.0 and d_inter[r_idx] <= 8.0:
                        top_pair_rows.append({
                            "accession": pid,
                            "pdb_id": pdb_id,
                            "mode": mode,
                            "is_fibril": is_fibril,
                            "n_copies": len(inst_list),
                            "L": L,
                            "meff": round(meff, 1),
                            "method": mname,
                            "rank": rank_i,
                            "pos1": int(p1[r_idx]) + 1,
                            "pos2": int(p2[r_idx]) + 1,
                            "sep": int(sep[r_idx]),
                            "score": round(float(sc[r_idx]), 4),
                            "d_intra": round(float(d_intra[r_idx]), 2),
                            "d_inter": round(float(d_inter[r_idx]), 2),
                            "max_gap": round(float(max(gap_freq[p1[r_idx]], gap_freq[p2[r_idx]])), 4),
                            "title": pdb_meta["title"][:70],
                        })

        prot_rows.append(row)

    df = pd.DataFrame(prot_rows)
    df_resc = pd.DataFrame(top_pair_rows)
    out_prot = RESULTS_DIR / "multimer_interchain_proteins.csv"
    out_resc = RESULTS_DIR / "multimer_interchain_rescued_pairs.csv"
    df.to_csv(out_prot, index=False)
    df_resc.to_csv(out_resc, index=False)

    print(f"Sanity Check (parsed PDB Cbeta vs Dist_PDB.RData): {len(sanity_fails)} failures")
    if sanity_fails:
        for sf in sanity_fails[:10]:
            print("  FAIL:", sf)
    else:
        print(f"  PASSED 100%! Max |d_parsed - d_RData| across all {len(df)} proteins = {df['intra_max_err_A'].max():.4f} A\n")

    # Helper to print pooled & per-protein summary table
    def report_cohort(sub: pd.DataFrame, label: str, methods: list[str]) -> None:
        sub_ic = sub[sub["n_inter_only_12"] >= 5].copy()
        print(f"================================================================================")
        print(f"{label}")
        print(f"  Total proteins: {len(sub)} | With >=5 inter-only contacts (d_intra>=12 & d_inter<=8): {len(sub_ic)}")
        if len(sub_ic) == 0:
            return
        bg12 = 100.0 * sub_ic["bg_rate_ge12"].mean()
        bg16 = 100.0 * sub_ic["bg_rate_ge16"].mean()
        print(f"  Mean background P(d_inter<=8 | d_intra>=12) = {bg12:.2f}% | P(d_inter<=8 | d_intra>=16) = {bg16:.2f}%")
        print(f"  {'Method':<13} | {'IC AUC':>6} {'IC AUPR':>7} | {'Mono<=8':>8} {'Any<=8':>8} | {'FP>=12 Rescued (pool)':>22} {'Fold':>5} | {'FP>=16 Rescued (pool)':>22} {'Fold':>5}")
        print(f"  {'-'*13}-+-{'-'*14}-+-{'-'*17}-+-{'-'*28}-+-{'-'*28}")
        for m in methods:
            v = sub_ic[sub_ic[f"{m}_topL5_n"].notna()]
            if len(v) == 0:
                continue
            ic_auc = v[f"{m}_ic_auc"].mean()
            ic_aupr = v[f"{m}_ic_aupr"].mean()
            tot_top = v[f"{m}_topL5_n"].sum()
            mono_pct = 100.0 * v[f"{m}_topL5_mono8"].sum() / max(1, tot_top)
            any_pct = 100.0 * v[f"{m}_topL5_any8"].sum() / max(1, tot_top)

            n12 = int(v[f"{m}_topL5_fp12_n"].sum())
            r12 = int(v[f"{m}_topL5_fp12_rescued"].sum())
            p12 = 100.0 * r12 / max(1, n12)
            # Pooled background weighted by each protein's fp12_n for exact expected count!
            exp12 = (v[f"{m}_topL5_fp12_n"] * v["bg_rate_ge12"]).sum()
            f12 = r12 / max(1e-9, exp12)

            n16 = int(v[f"{m}_topL5_fp16_n"].sum())
            r16 = int(v[f"{m}_topL5_fp16_rescued"].sum())
            p16 = 100.0 * r16 / max(1, n16)
            exp16 = (v[f"{m}_topL5_fp16_n"] * v["bg_rate_ge16"]).sum()
            f16 = r16 / max(1e-9, exp16)

            print(
                f"  {m:<13} | {ic_auc:6.3f} {ic_aupr:7.3f} | {mono_pct:7.1f}% {any_pct:7.1f}% | "
                f"{r12:4d}/{n12:<4d} ({p12:5.1f}%) {f12:5.2f}x | "
                f"{r16:4d}/{n16:<4d} ({p16:5.1f}%) {f16:5.2f}x"
            )
        print()

    bio_all = df[df["mode"] == "bio_homo"]
    bio_nofib = bio_all[~bio_all["is_fibril"]]
    ctrl = df[df["mode"] == "crystal_ctrl"]
    bio_esm = bio_all[bio_all["has_esm"]]
    bio_esm_nofib = bio_nofib[bio_nofib["has_esm"]]
    ctrl_esm = ctrl[ctrl["has_esm"]]

    report_cohort(bio_all, "1. ALL BIOLOGICAL HOMO-OLIGOMERS (REMARK 350, incl fibrils)", ["PHACE", "PHACE_gf", "GaussDCA", "GaussDCA_gf", "Paper_PHACE", "Paper_DCA", "ESM2_CatJac"])
    report_cohort(bio_nofib, "2. GLOBULAR BIOLOGICAL HOMO-OLIGOMERS (excl amyloid fibrils/filaments)", ["PHACE", "PHACE_gf", "GaussDCA", "GaussDCA_gf", "Paper_PHACE", "Paper_DCA", "ESM2_CatJac"])
    report_cohort(ctrl, "3. NEGATIVE CONTROL: CRYSTAL-PACKING MONOMERS (AU >=2 chains, REMARK 350 monomeric)", ["PHACE", "PHACE_gf", "GaussDCA", "GaussDCA_gf", "Paper_PHACE", "Paper_DCA", "ESM2_CatJac"])
    report_cohort(bio_esm, "4. MATCHED 3-WAY BIOLOGICAL HOMO-OLIGOMERS (PHACE vs DCA vs ESM-2 650M)", ["ESM2_CatJac", "GaussDCA", "PHACE", "PHACE_gf"])
    report_cohort(bio_esm_nofib, "5. MATCHED 3-WAY GLOBULAR HOMO-OLIGOMERS (excl fibrils/filaments)", ["ESM2_CatJac", "GaussDCA", "PHACE", "PHACE_gf"])
    report_cohort(ctrl_esm, "6. MATCHED 3-WAY CRYSTAL-PACKING MONOMER CONTROLS", ["ESM2_CatJac", "GaussDCA", "PHACE", "PHACE_gf"])

    print(f"=== MATCHED BIO HOMO-OLIGOMERS WITH ESM-2 (N={len(bio_esm)}) ===")
    cols_s = [
        "accession", "pdb_id", "is_fibril", "n_copies", "L", "meff", "n_mono_contacts", "n_inter_only_12",
        "ESM2_CatJac_ic_auc", "GaussDCA_ic_auc", "PHACE_ic_auc",
        "ESM2_CatJac_topL5_fp12_rescued", "ESM2_CatJac_topL5_fp12_n",
        "GaussDCA_topL5_fp12_rescued", "GaussDCA_topL5_fp12_n",
        "PHACE_topL5_fp12_rescued", "PHACE_topL5_fp12_n",
    ]
    print(bio_esm[cols_s].sort_values("n_inter_only_12", ascending=False).head(20).to_string(index=False, float_format=lambda x: f"{x:.2f}"))

    print("\n=== TOP RESCUED INTER-CHAIN-ONLY CONTACTS (d_intra>=12 & d_inter<=8) BY METHOD (GLOBULAR BIO HOMO) ===")
    glob_resc = df_resc[(df_resc["mode"] == "bio_homo") & (~df_resc["is_fibril"])]
    for m in ["GaussDCA", "PHACE", "PHACE_gf", "ESM2_CatJac"]:
        sub_r = glob_resc[glob_resc["method"] == m]
        print(f"\n  [{m}] total rescued pairs = {len(sub_r)} across {sub_r['accession'].nunique()} proteins")
        if len(sub_r):
            top_prots = sub_r.groupby(["accession", "pdb_id", "n_copies", "meff"]).size().reset_index(name="n_resc").sort_values("n_resc", ascending=False).head(8)
            print(top_prots.to_string(index=False))

    print(f"\nSaved -> {out_prot}")
    print(f"Saved -> {out_resc}")


if __name__ == "__main__":
    main()
