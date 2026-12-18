"""Stages 2–5 Engine Simulator:
  Stage 2.1: 20-AA Ancestral Tolerance Score Matrix & MSA1/MSA2 Binary Recoding
  Stage 2.2: Per-Branch Evolutionary Change (TotalChange) & Pairwise WCCC Coevolution
  Stage 3:   Experimental 3D Structure Mapping (SIFTS/PDB) & Consecutive Cβ Geometry Gate
  Stage 4/5: Pair Table Assembly & Zero-ML Contact/Distance Benchmark Evaluation (Run A vs Run B)
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import re
import subprocess
from typing import Any
import urllib.error
import urllib.request

import numpy as np

from workbench import sim_stage1

REPO = Path(__file__).resolve().parents[1]
CHECKPOINTS_DIR = REPO / "Data" / "checkpoints"
EXPORT_R_SCRIPT = REPO / "workbench" / "export_rdata.R"

AA_ORDER = ["G", "A", "L", "M", "F", "W", "K", "Q", "E", "S", "P", "V", "I", "C", "Y", "H", "R", "N", "D", "T"]


def _resolve_phace_dir(accession: str, run_id: str, seed: int | None = None) -> Path:
    if seed is not None:
        run_dir = sim_stage1._resolve_run_dir(accession, run_id)
        return run_dir / "tree_seeds" / f"seed_{seed}" / "phace"
    if run_id == "baseline":
        return CHECKPOINTS_DIR / accession / "phace"
    run_dir = sim_stage1._resolve_run_dir(accession, run_id)
    return run_dir / "phace"


def has_phace_output(accession: str, run_id: str, seed: int | None = None) -> bool:
    pdir = _resolve_phace_dir(accession, run_id, seed=seed)
    return (pdir / f"{accession}_PHACE.RData").is_file()


def ensure_phace_exported(accession: str, run_id: str, seed: int | None = None) -> dict[str, Any]:
    """Ensure <ID>_PHACE.RData and <ID>_TotalChange.RData are exported to JSON/TSV caches."""
    pdir = _resolve_phace_dir(accession, run_id, seed=seed)
    phace_rdata = pdir / f"{accession}_PHACE.RData"
    if not phace_rdata.is_file():
        return {"available": False}

    summary_json = pdir / "sim_phace_summary.json"
    scores_tsv = pdir / "sim_phace_scores.tsv"
    br_rds = pdir / "sim_branch_cache.rds"

    needs_export = (
        not summary_json.is_file()
        or not scores_tsv.is_file()
        or not br_rds.is_file()
        or summary_json.stat().st_mtime < phace_rdata.stat().st_mtime
    )
    if not needs_export and summary_json.is_file():
        try:
            cur = json.loads(summary_json.read_text(encoding="utf-8"))
            if cur.get("cache_version", 1) < 3:
                needs_export = True
        except Exception:
            needs_export = True

    if needs_export:
        subprocess.run(
            ["Rscript", str(EXPORT_R_SCRIPT), "phace", str(pdir), accession, str(summary_json)],
            cwd=REPO,
            check=True,
            capture_output=True,
            text=True,
        )

    if summary_json.is_file():
        return json.loads(summary_json.read_text(encoding="utf-8"))
    return {"available": False}


def execute_phace_for_run(
    accession: str,
    run_id: str,
    base_model: str = "LG+G4",
    threads: int = 6,
    force: bool = False,
) -> dict[str, Any]:
    """Run Stage 2 (PHACE ASR + Tolerance + MSA1/2 + Part1 + WCCC) on a Stage 1 run."""
    import time
    from run_pipeline import find_iqtree_bin, run_phace

    if base_model not in ("LG+G4", "LG+R4", "LG"):
        raise ValueError("base_model must be 'LG+G4', 'LG+R4', or 'LG'")

    stage1_dir = sim_stage1._resolve_run_dir(accession, run_id)
    masked_msa = stage1_dir / f"{accession}_MaskedMSA.fasta"
    tree_file = stage1_dir / f"{accession}.treefile"
    if not masked_msa.is_file() or not tree_file.is_file():
        raise FileNotFoundError(f"Stage 1 MSA or tree missing in {stage1_dir}")

    phace_dir = _resolve_phace_dir(accession, run_id)
    iqtree_bin = find_iqtree_bin()

    t0 = time.monotonic()
    run_phace(
        acc=accession,
        masked_msa=masked_msa,
        tree_file=tree_file,
        phace_dir=phace_dir,
        iqtree_bin=iqtree_bin,
        base_model=base_model,
        threads=threads,
        force=force,
    )
    elapsed = round(time.monotonic() - t0, 2)
    summary = ensure_phace_exported(accession, run_id)

    # Record in sim_meta.json if this is a sim_run
    meta_path = stage1_dir / "sim_meta.json"
    if meta_path.is_file():
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            meta["has_phace"] = True
            meta["phace_model"] = base_model
            meta["phace_elapsed_sec"] = elapsed
            meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
        except Exception:
            pass

    return {
        "accession": accession,
        "run_id": run_id,
        "base_model": base_model,
        "elapsed_sec": elapsed,
        "available": summary.get("available", False),
    }


def execute_tree_seed_for_run(
    accession: str,
    run_id: str,
    seed: int,
    base_model: str = "LG+G4",
    threads: int = 6,
) -> dict[str, Any]:
    """Re-infer the phylogenetic tree on Run's existing MSA with a new IQ-TREE seed and run downstream PHACE."""
    import shutil
    import time
    from ID_to_MSA.expanded_homolog_search import midpoint_root_tree
    from run_pipeline import find_iqtree_bin, run_phace

    if base_model not in ("LG+G4", "LG+R4", "LG"):
        raise ValueError("base_model must be 'LG+G4', 'LG+R4', or 'LG'")

    stage1_dir = sim_stage1._resolve_run_dir(accession, run_id)
    masked_msa = stage1_dir / f"{accession}_MaskedMSA.fasta"
    trimmed_msa = stage1_dir / f"{accession}_trimmed.fasta"
    if not trimmed_msa.is_file():
        trimmed_msa = masked_msa
    if not masked_msa.is_file() or not trimmed_msa.is_file():
        raise FileNotFoundError(f"Stage 1 MSA missing in {stage1_dir}")

    seed_dir = stage1_dir / "tree_seeds" / f"seed_{int(seed)}"
    seed_dir.mkdir(parents=True, exist_ok=True)
    seed_tree = seed_dir / f"{accession}.treefile"
    phace_dir = seed_dir / "phace"
    iqtree_bin = find_iqtree_bin()

    # 1. Re-infer tree with the requested seed on the existing MSA
    t0 = time.monotonic()
    iqtree_prefix = seed_dir / f"{accession}_iqtree"
    subprocess.run(
        [
            iqtree_bin,
            "-s", str(trimmed_msa),
            "-m", "LG+R4",
            "-T", str(threads),
            "--prefix", str(iqtree_prefix),
            "--seed", str(int(seed)),
            "--fast",
            "--redo",
        ],
        cwd=seed_dir,
        check=True,
        capture_output=True,
        text=True,
    )
    shutil.copy2(seed_dir / f"{accession}_iqtree.treefile", seed_tree)
    midpoint_root_tree(seed_tree, allow_unrooted=True)
    t_tree = round(time.monotonic() - t0, 2)

    # 2. Run downstream PHACE (ASR + Tolerance + MSA1/2 + Part1 + WCCC)
    t1 = time.monotonic()
    run_phace(
        acc=accession,
        masked_msa=masked_msa,
        tree_file=seed_tree,
        phace_dir=phace_dir,
        iqtree_bin=iqtree_bin,
        base_model=base_model,
        threads=threads,
        force=True,
    )
    t_phace = round(time.monotonic() - t1, 2)
    summary = ensure_phace_exported(accession, run_id, seed=int(seed))

    meta = {
        "accession": accession,
        "run_id": run_id,
        "seed": int(seed),
        "tree_method": "iqtree",
        "asr_model": base_model,
        "elapsed_tree_sec": t_tree,
        "elapsed_phace_sec": t_phace,
        "available": summary.get("available", False),
    }
    (seed_dir / "seed_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    meta["available_seeds"] = sim_stage1.list_run_tree_seeds(accession, run_id)
    return meta


# ==============================================================================
# STAGE 2.1: TOLERANCE MATRIX & MSA1/MSA2 BINARY RECODING
# ==============================================================================
def _load_tolerance_and_msa1(accession: str, run_id: str, L: int, seed: int | None = None) -> dict[str, Any]:
    pdir = _resolve_phace_dir(accession, run_id, seed=seed)
    s1_dir = sim_stage1._resolve_run_dir(accession, run_id)
    tol_csv = pdir / "ToleranceScores" / f"{accession}.csv"
    msa1_fa = pdir / "MSA1" / f"{accession}_MSA1.fasta"
    masked_fa = s1_dir / f"{accession}_MaskedMSA.fasta"

    if not tol_csv.is_file() or not msa1_fa.is_file():
        return {"available": False}

    # Read MaskedMSA to get dominant (most frequent non-gap) AA per column, matching MSA1.R lines 23-24
    masked_recs = sim_stage1.parse_fasta_dict(masked_fa) if masked_fa.is_file() else []
    dom_aas: list[str] = []
    for i in range(L):
        counts: dict[str, int] = {}
        for _, seq in masked_recs:
            if i < len(seq) and seq[i] != "-":
                c = seq[i]
                counts[c] = counts.get(c, 0) + 1
        if counts:
            # Sort decreasing by count (R table() order is alphabetical on ties)
            best_aa = sorted(counts.keys(), key=lambda a: (-counts[a], a))[0]
            dom_aas.append(best_aa)
        else:
            dom_aas.append("G")

    # Read ToleranceScores/<ID>.csv and apply exact MSA1.R log transformation:
    # eps = 1e-15; sc = 1 - log(raw + eps) / log(eps)
    eps = 1e-15
    log_eps = math.log(eps)
    tol_matrix: list[list[float]] = []
    tol_class: list[list[str]] = []  # "C" (tolerated) vs "A" (alternative) for each of the 20 AAs
    tolerated_counts: list[int] = []

    with tol_csv.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if i >= L:
                break
            sc_row: list[float] = []
            for aa in AA_ORDER:
                raw_val = float(row.get(aa, 0.0) or 0.0)
                val = 1.0 - math.log(max(0.0, raw_val) + eps) / log_eps
                sc_row.append(round(max(0.0, min(1.0, val)), 4))
            tol_matrix.append(sc_row)

            dom = dom_aas[i] if i < len(dom_aas) else "G"
            dom_idx = AA_ORDER.index(dom) if dom in AA_ORDER else 0
            dom_sc = sc_row[dom_idx]
            # In MSA1.R lines 27-38: dom and any AA with sc > sc[dom] get "C", others get "A"
            cls_row = [
                "C" if ( idx == dom_idx or sc_row[idx] > dom_sc ) else "A"
                for idx in range(20)
            ]
            tol_class.append(cls_row)
            tolerated_counts.append(sum(1 for c in cls_row if c == "C"))

    # Read MSA1.fasta to compute per-column C / A / - fractions
    msa1_recs = sim_stage1.parse_fasta_dict(msa1_fa)
    n_seqs = max(1, len(msa1_recs))
    c_frac: list[float] = []
    a_frac: list[float] = []
    gap_frac: list[float] = []
    for i in range(L):
        col = [seq[i] for _, seq in msa1_recs if i < len(seq)]
        c_cnt = sum(1 for ch in col if ch == "C")
        a_cnt = sum(1 for ch in col if ch == "A")
        g_cnt = sum(1 for ch in col if ch == "-")
        c_frac.append(round(c_cnt / n_seqs, 4))
        a_frac.append(round(a_cnt / n_seqs, 4))
        gap_frac.append(round(g_cnt / n_seqs, 4))

    return {
        "available": True,
        "aa_order": AA_ORDER,
        "dom_aa": dom_aas,
        "tol_matrix": tol_matrix,
        "tol_class": tol_class,
        "tolerated_counts": tolerated_counts,
        "msa1_c_frac": c_frac,
        "msa1_a_frac": a_frac,
        "msa1_gap_frac": gap_frac,
        "mean_tolerated_aas": round(sum(tolerated_counts) / max(1, len(tolerated_counts)), 2),
        "mean_c_frac": round(sum(c_frac) / max(1, len(c_frac)), 4),
        "mean_a_frac": round(sum(a_frac) / max(1, len(a_frac)), 4),
    }


def _load_phace_scores_matrix(phace_dir: Path, L: int) -> tuple[list[list[float]], dict[tuple[int, int], float]]:
    scores_tsv = phace_dir / "sim_phace_scores.tsv"
    mat = [[0.0] * L for _ in range(L)]
    pair_map: dict[tuple[int, int], float] = {}
    if not scores_tsv.is_file():
        return mat, pair_map

    # Vectorized parse (pandas C reader) — ~10x faster than csv.DictReader on ~1M-row tables.
    # Python-level round() is kept so values are bit-identical to the previous implementation.
    import pandas as pd
    try:
        df = pd.read_csv(scores_tsv, sep="\t", usecols=["Pos1", "Pos2", "PHACE_Score"], dtype=str,
                         keep_default_na=False)
    except (ValueError, KeyError):
        return mat, pair_map
    p1s = pd.to_numeric(df["Pos1"], errors="coerce").to_numpy(dtype=float)
    p2s = pd.to_numeric(df["Pos2"], errors="coerce").to_numpy(dtype=float)
    scs = pd.to_numeric(df["PHACE_Score"], errors="coerce").to_numpy(dtype=float)
    # Rows the old parser rejected (unparseable values) are dropped; literal "nan" strings parse as NaN in both.
    raw_sc = df["PHACE_Score"].str.strip().str.lower()
    ok = ~np.isnan(p1s) & ~np.isnan(p2s) & (~np.isnan(scs) | raw_sc.isin(["nan", "+nan", "-nan"]).to_numpy())
    for f1, f2, fsc in zip(p1s[ok].tolist(), p2s[ok].tolist(), scs[ok].tolist()):
        p1 = int(f1)
        p2 = int(f2)
        sc = round(fsc, 5)
        if p1 > p2:
            p1, p2 = p2, p1
        pair_map[(p1, p2)] = sc
        if 1 <= p1 <= L and 1 <= p2 <= L:
            v = round(sc, 4)
            mat[p1 - 1][p2 - 1] = v
            mat[p2 - 1][p1 - 1] = v
    return mat, pair_map


# ==============================================================================
# STAGE 3: EXPERIMENTAL 3D STRUCTURE & GEOMETRY GATE
# ==============================================================================
_AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O",
}


def _fetch_and_parse_alphafold(accession: str, struct_dir: Path) -> dict[str, Any]:
    """Fetch (on-demand, cached locally) and parse AlphaFold DB PDB into Stage 3 schema."""
    struct_dir.mkdir(parents=True, exist_ok=True)
    af_pdb = struct_dir / f"AF-{accession}.pdb"
    af_json = struct_dir / "sim_dist_ALPHAFOLD.json"

    if af_json.is_file() and (not af_pdb.is_file() or af_json.stat().st_mtime >= af_pdb.stat().st_mtime):
        try:
            cached = json.loads(af_json.read_text(encoding="utf-8"))
            if cached.get("cache_version", 1) >= 2:
                return cached
        except Exception:
            pass

    if not af_pdb.is_file():
        api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
        try:
            req = urllib.request.Request(api_url, headers={"User-Agent": "PHACE-Workbench/1.0"})
            with urllib.request.urlopen(req, timeout=15) as resp:
                entries = json.loads(resp.read().decode("utf-8"))
        except Exception as e:
            raise RuntimeError(f"AlphaFold DB API request failed for {accession}: {e}") from e

        if not entries or not isinstance(entries, list) or not entries[0].get("pdbUrl"):
            raise RuntimeError(f"No AlphaFold DB PDB structure available for {accession}")

        pdb_url = entries[0]["pdbUrl"]
        try:
            req = urllib.request.Request(pdb_url, headers={"User-Agent": "PHACE-Workbench/1.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                pdb_bytes = resp.read()
        except Exception as e:
            raise RuntimeError(f"AlphaFold DB PDB download failed for {accession}: {e}") from e

        af_pdb.write_bytes(pdb_bytes)

    # Parse ATOM records from AF-<accession>.pdb
    q_seq = sim_stage1.get_query_sequence(accession) or ""
    L = len(q_seq)
    atoms_by_res: dict[int, dict[str, Any]] = {}
    first_chain: str | None = None

    for line in af_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        atom_name = line[12:16].strip()
        if atom_name not in ("CA", "CB"):
            continue
        alt_loc = line[16].strip()
        if alt_loc not in ("", "A", "1"):
            continue
        chain = line[21].strip() or "A"
        if first_chain is None:
            first_chain = chain
        elif chain != first_chain:
            continue
        try:
            resno = int(line[22:26].strip())
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
            bfac = float(line[60:66].strip()) if len(line) >= 66 and line[60:66].strip() else 0.0
        except ValueError:
            continue
        res3 = line[17:20].strip().upper()
        entry = atoms_by_res.setdefault(resno, {"res3": res3, "chain": chain, "bfactor": bfac})
        if atom_name == "CA" and "ca" not in entry:
            entry["ca"] = (x, y, z)
            entry["bfactor"] = bfac
        elif atom_name == "CB" and "cb" not in entry:
            entry["cb"] = (x, y, z)

    if L == 0 and atoms_by_res:
        L = max(atoms_by_res.keys())
        q_seq = "".join(_AA3_TO_1.get(atoms_by_res.get(p, {}).get("res3", ""), "X") for p in range(1, L + 1))

    mapping: list[dict[str, Any]] = []
    mapped_pos: list[int] = []
    mapped_cb: list[tuple[float, float, float]] = []
    plddts: list[float] = []

    for pos in range(1, L + 1):
        q_aa = q_seq[pos - 1] if pos - 1 < len(q_seq) else "X"
        rec = atoms_by_res.get(pos)
        if rec and "ca" in rec:
            s_aa = _AA3_TO_1.get(rec["res3"], "X")
            ca = rec["ca"]
            cb = rec.get("cb", ca)
            at_name = "CA" if s_aa == "G" or "cb" not in rec else "CB"
            bfac = round(float(rec["bfactor"]), 2)
            plddts.append(bfac)
            mapped_pos.append(pos)
            mapped_cb.append(cb)
            mapping.append({
                "alignment_position": pos,
                "query_aa": q_aa,
                "pdb_chain": rec["chain"],
                "pdb_resno": str(pos),
                "pdb_insertion_code": "",
                "structure_aa": s_aa,
                "atom_name": at_name,
                "mapped": True,
                "ca_x": round(ca[0], 3),
                "ca_y": round(ca[1], 3),
                "ca_z": round(ca[2], 3),
                "cb_x": round(cb[0], 3),
                "cb_y": round(cb[1], 3),
                "cb_z": round(cb[2], 3),
                "bfactor": bfac,
            })
        else:
            mapping.append({
                "alignment_position": pos,
                "query_aa": q_aa,
                "pdb_chain": first_chain or "A",
                "mapped": False,
            })

    consec: list[dict[str, Any]] = []
    pairs_ge6: list[dict[str, Any]] = []
    if mapped_pos:
        coords = np.asarray(mapped_cb, dtype=np.float64)
        pos_arr = np.asarray(mapped_pos, dtype=np.int32)
        # Consecutive (i, i+1)
        for idx in range(len(mapped_pos) - 1):
            if pos_arr[idx + 1] == pos_arr[idx] + 1:
                d = float(np.linalg.norm(coords[idx + 1] - coords[idx]))
                consec.append({
                    "pos1": int(pos_arr[idx]),
                    "pos2": int(pos_arr[idx + 1]),
                    "distance": round(d, 4),
                })
        # All pairs with |i - j| >= 6
        diff = coords[:, None, :] - coords[None, :, :]
        dmat = np.sqrt(np.sum(diff * diff, axis=-1))
        ii, jj = np.where((pos_arr[None, :] - pos_arr[:, None]) >= 6)
        for a, b in zip(ii.tolist(), jj.tolist()):
            pairs_ge6.append({
                "pos1": int(pos_arr[a]),
                "pos2": int(pos_arr[b]),
                "distance": round(float(dmat[a, b]), 4),
            })

    mean_plddt = round(sum(plddts) / len(plddts), 2) if plddts else 0.0
    coverage = round(len(mapped_pos) / max(1, L), 4)
    out = {
        "cache_version": 2,
        "source": "AlphaFold DB",
        "mean_plddt": mean_plddt,
        "coverage": coverage,
        "chain": first_chain or "A",
        "consecutive": consec,
        "pairs_ge6": pairs_ge6,
        "mapping": mapping,
    }
    af_json.write_text(json.dumps(out), encoding="utf-8")
    return out


def _alphafold_candidate_entry(accession: str, struct_dir: Path) -> dict[str, Any]:
    af_json = struct_dir / "sim_dist_ALPHAFOLD.json"
    af_pdb = struct_dir / f"AF-{accession}.pdb"
    if af_json.is_file():
        try:
            meta = json.loads(af_json.read_text(encoding="utf-8"))
            return {
                "pdb_id": "ALPHAFOLD",
                "chain": meta.get("chain", "A"),
                "identity": 1.0,
                "coverage": meta.get("coverage", 1.0),
                "resolution": meta.get("mean_plddt", 0.0),
                "status": "passed",
                "has_rdata": True,
                "is_alphafold": True,
                "cached": True,
            }
        except Exception:
            pass
    return {
        "pdb_id": "ALPHAFOLD",
        "chain": "A",
        "identity": 1.0,
        "coverage": 1.0,
        "resolution": "pLDDT",
        "status": "passed",
        "has_rdata": True,
        "is_alphafold": True,
        "cached": af_pdb.is_file(),
    }


def load_structure_info(accession: str, pdb_id: str | None = None) -> dict[str, Any]:
    struct_dir = CHECKPOINTS_DIR / accession / "structure"
    want_af = bool(pdb_id and pdb_id.strip().upper() == "ALPHAFOLD")

    # Parse structure_choice.txt for candidate screening table
    choice_txt = struct_dir / "structure_choice.txt"
    candidates: list[dict[str, Any]] = []
    if choice_txt.is_file():
        for line in choice_txt.read_text(encoding="utf-8", errors="replace").splitlines():
            m = re.match(
                r"^([A-Za-z0-9]{4}):\s+chain\s+([^\s,]+),\s+identity\s+([\d.]+),\s+coverage\s+([\d.]+),\s+resolution\s+([\d.]+)",
                line.strip(),
            )
            if m:
                p_code, ch, ident, cov, res = m.groups()
                rdata = struct_dir / f"{p_code}_Dist_{accession}.RData"
                candidates.append({
                    "pdb_id": p_code.upper(),
                    "chain": ch,
                    "identity": round(float(ident), 4),
                    "coverage": round(float(cov), 4),
                    "resolution": round(float(res), 2),
                    "status": "passed",
                    "has_rdata": rdata.is_file(),
                })
            elif ":" in line and not line.startswith("candidates"):
                parts = line.split(":", 1)
                if len(parts[0].strip()) == 4:
                    candidates.append({
                        "pdb_id": parts[0].strip().upper(),
                        "chain": "—",
                        "identity": 0.0,
                        "coverage": 0.0,
                        "resolution": 999.0,
                        "status": parts[1].strip()[:80],
                        "has_rdata": False,
                    })

    # Determine best/default PDB
    passed = [c for c in candidates if c["status"] == "passed" and c["has_rdata"]]
    passed.sort(key=lambda r: (-r["coverage"], -r["identity"], r["resolution"]))
    best_pdb = passed[0]["pdb_id"] if passed else None

    if want_af:
        raw = _fetch_and_parse_alphafold(accession, struct_dir)
        af_cand = _alphafold_candidate_entry(accession, struct_dir)
        candidates.append(af_cand)
        consec = raw.get("consecutive", [])
        consec_dists = [float(r["distance"]) for r in consec if r.get("distance") is not None]
        geom_violations = [
            r for r in consec
            if r.get("distance") is not None and (float(r["distance"]) < 3.0 or float(r["distance"]) > 7.0)
        ]
        return {
            "available": True,
            "chosen_pdb": "ALPHAFOLD",
            "is_alphafold": True,
            "active_meta": af_cand,
            "candidates": candidates,
            "consecutive": consec,
            "geometry_pass": len(geom_violations) == 0,
            "geometry_violations_count": len(geom_violations),
            "min_consec_dist": round(min(consec_dists), 2) if consec_dists else 0.0,
            "max_consec_dist": round(max(consec_dists), 2) if consec_dists else 0.0,
            "mean_consec_dist": round(sum(consec_dists) / len(consec_dists), 2) if consec_dists else 0.0,
            "pairs_ge6": raw.get("pairs_ge6", []),
            "mapping": raw.get("mapping", []),
        }

    candidates.append(_alphafold_candidate_entry(accession, struct_dir))

    if not struct_dir.is_dir():
        return {"available": False, "candidates": candidates}

    chosen_pdb = (pdb_id.upper() if pdb_id else best_pdb) or "DEFAULT"
    if chosen_pdb != "DEFAULT" and (struct_dir / f"{chosen_pdb}_Dist_{accession}.RData").is_file():
        dist_rdata = struct_dir / f"{chosen_pdb}_Dist_{accession}.RData"
        cache_json = struct_dir / f"sim_dist_{chosen_pdb}.json"
    else:
        dist_rdata = struct_dir / f"Dist_PDB_{accession}.RData"
        cache_json = struct_dir / "sim_dist_summary.json"
        if best_pdb:
            chosen_pdb = best_pdb

    if not dist_rdata.is_file():
        return {"available": False, "candidates": candidates}

    needs_struct_export = not cache_json.is_file() or cache_json.stat().st_mtime < dist_rdata.stat().st_mtime
    if not needs_struct_export and cache_json.is_file():
        try:
            cur_s = json.loads(cache_json.read_text(encoding="utf-8"))
            if cur_s.get("cache_version", 1) < 2:
                needs_struct_export = True
        except Exception:
            needs_struct_export = True

    if needs_struct_export:
        subprocess.run(
            ["Rscript", str(EXPORT_R_SCRIPT), "structure", str(dist_rdata), str(cache_json)],
            cwd=REPO,
            check=True,
            capture_output=True,
            text=True,
        )

    raw = json.loads(cache_json.read_text(encoding="utf-8"))
    consec = raw.get("consecutive", [])
    consec_dists = [float(r["distance"]) for r in consec if r.get("distance") is not None]
    geom_violations = [
        r for r in consec
        if r.get("distance") is not None and (float(r["distance"]) < 3.0 or float(r["distance"]) > 7.0)
    ]

    active_cand = next((c for c in passed if c["pdb_id"] == chosen_pdb), passed[0] if passed else {})

    return {
        "available": True,
        "chosen_pdb": chosen_pdb,
        "active_meta": active_cand,
        "candidates": candidates,
        "consecutive": consec,
        "geometry_pass": len(geom_violations) == 0,
        "geometry_violations_count": len(geom_violations),
        "min_consec_dist": round(min(consec_dists), 2) if consec_dists else 0.0,
        "max_consec_dist": round(max(consec_dists), 2) if consec_dists else 0.0,
        "mean_consec_dist": round(sum(consec_dists) / len(consec_dists), 2) if consec_dists else 0.0,
        "pairs_ge6": raw.get("pairs_ge6", []),
        "mapping": raw.get("mapping", []),
    }


# ==============================================================================
# STAGE 4 & 5: ZERO-ML CONTACT BENCHMARK & PAIR EVALUATION
# ==============================================================================
def _compute_roc_and_aupr(labels: list[int], scores: list[float]) -> tuple[float, float, list[list[float]]]:
    """Dependency-free exact ROC-AUC, Average Precision (AUPR), and sampled ROC curve."""
    n = len(labels)
    n_pos = sum(labels)
    n_neg = n - n_pos
    if n == 0 or n_pos == 0 or n_neg == 0:
        return 0.5, 0.0, [[0.0, 0.0], [1.0, 1.0]]

    paired = sorted(zip(scores, labels), key=lambda x: -x[0])
    tp = 0
    fp = 0
    prev_tp = 0
    prev_fp = 0
    auc_area = 0.0
    ap_sum = 0.0
    last_score = None

    roc_pts: list[list[float]] = [[0.0, 0.0]]
    step = max(1, n // 120)

    for idx, (sc, y) in enumerate(paired):
        if last_score is not None and sc != last_score:
            auc_area += (fp - prev_fp) * (tp + prev_tp) * 0.5
            prev_tp = tp
            prev_fp = fp
        if y == 1:
            tp += 1
            ap_sum += tp / (idx + 1)
        else:
            fp += 1
        last_score = sc
        if idx % step == 0 or idx == n - 1:
            roc_pts.append([round(fp / n_neg, 4), round(tp / n_pos, 4)])

    auc_area += (fp - prev_fp) * (tp + prev_tp) * 0.5
    roc_auc = auc_area / (n_pos * n_neg)
    aupr = ap_sum / n_pos
    return round(roc_auc, 4), round(aupr, 4), roc_pts


def _evaluate_run_against_structure(
    pair_scores: dict[tuple[int, int], float],
    dist_map: dict[tuple[int, int], float],
    L: int,
) -> dict[str, Any]:
    """Evaluate a PHACE score map against 3D distances (|pos1 - pos2| >= 6)."""
    merged: list[dict[str, Any]] = []
    for (p1, p2), dist in dist_map.items():
        if abs(p2 - p1) < 6:
            continue
        if (p1, p2) not in pair_scores:
            continue
        sc = pair_scores[(p1, p2)]
        merged.append({
            "pos1": p1,
            "pos2": p2,
            "score": sc,
            "distance": dist,
        })

    merged.sort(key=lambda r: (-r["score"], r["pos1"], r["pos2"]))
    n_all = len(merged)
    if n_all == 0:
        return {"available": False}

    # Ambiguous-excluded subset: <= 8.0 A (1) vs >= 16.0 A (0)
    excl = [r for r in merged if r["distance"] <= 8.0 or r["distance"] >= 16.0]
    y_excl = [1 if r["distance"] <= 8.0 else 0 for r in excl]
    s_excl = [r["score"] for r in excl]
    auc_excl, aupr_excl, roc_excl = _compute_roc_and_aupr(y_excl, s_excl)

    # All-pairs subset: <= 8.0 A (1) vs > 8.0 A (0)
    y_all = [1 if r["distance"] <= 8.0 else 0 for r in merged]
    s_all = [r["score"] for r in merged]
    auc_all, aupr_all, roc_all = _compute_roc_and_aupr(y_all, s_all)

    n_contacts_8 = sum(y_all)
    k_L10 = max(3, L // 10)
    k_L5 = max(5, L // 5)
    k_L2 = max(10, L // 2)
    k_L = max(10, L)
    k_2L = max(20, L * 2)

    def _prec_at(k: int) -> dict[str, float]:
        sub = merged[:k]
        if not sub:
            return {"p8": 0.0, "p12": 0.0, "med_dist": 0.0}
        p8 = sum(1 for r in sub if r["distance"] <= 8.0) / len(sub) * 100.0
        p12 = sum(1 for r in sub if r["distance"] < 12.0) / len(sub) * 100.0
        ds = sorted(r["distance"] for r in sub)
        med = ds[len(ds) // 2]
        return {"p8": round(p8, 1), "p12": round(p12, 1), "med_dist": round(med, 2)}

    # Precision curve for k = 1 .. min(2L, n_all)
    max_k_curve = min(max(k_2L, 60), n_all)
    prec_curve_8: list[float] = []
    hits_so_far = 0
    for idx in range(max_k_curve):
        if merged[idx]["distance"] <= 8.0:
            hits_so_far += 1
        prec_curve_8.append(round((hits_so_far / (idx + 1)) * 100.0, 2))

    all_dists = sorted(r["distance"] for r in merged)
    bg_median = all_dists[len(all_dists) // 2] if all_dists else 0.0

    # Active pairs: exclude sentinel -1.0 (uncalculated in PHACE) and NaNs
    active = [r for r in merged if not np.isnan(r["score"]) and abs(r["score"] - (-1.0)) > 1e-6]
    score_dist_r = sim_stage1._pearson_r(
        [r["score"] for r in active],
        [r["distance"] for r in active],
    ) if len(active) > 2 else 0.0

    # Spearman rank correlation vs sequence separation |pos1 - pos2| and 3D distance
    spearman_seq_r = 0.0
    spearman_dist_r = 0.0
    if len(active) > 2:
        try:
            from scipy.stats import spearmanr
            sc_vals = [r["score"] for r in active]
            sep_vals = [abs(r["pos2"] - r["pos1"]) for r in active]
            dist_vals = [r["distance"] for r in active]
            rho_sep, _ = spearmanr(sc_vals, sep_vals)
            rho_dist, _ = spearmanr(sc_vals, dist_vals)
            if not np.isnan(rho_sep):
                spearman_seq_r = float(rho_sep)
            if not np.isnan(rho_dist):
                spearman_dist_r = float(rho_dist)
        except Exception:
            pass

    return {
        "available": True,
        "evaluated_pairs_all": n_all,
        "evaluated_pairs_excl": len(excl),
        "contacts_8A": n_contacts_8,
        "prior_all_pct": round((n_contacts_8 / n_all) * 100.0, 2) if n_all > 0 else 0.0,
        "prior_excl_pct": round((n_contacts_8 / len(excl)) * 100.0, 2) if excl else 0.0,
        "roc_auc_excl": auc_excl,
        "aupr_excl": aupr_excl,
        "roc_auc_all": auc_all,
        "aupr_all": aupr_all,
        "roc_curve_excl": roc_excl,
        "roc_curve_all": roc_all,
        "k_values": {"L10": k_L10, "L5": k_L5, "L2": k_L2, "L": k_L, "2L": k_2L},
        "top_L10": _prec_at(k_L10),
        "top_L5": _prec_at(k_L5),
        "top_L2": _prec_at(k_L2),
        "top_L": _prec_at(k_L),
        "top_2L": _prec_at(k_2L),
        "background_median_dist": round(bg_median, 2),
        "score_distance_corr": round(score_dist_r, 4),
        "spearman_dist_corr": round(spearman_dist_r, 4),
        "spearman_seq_sep": round(spearman_seq_r, 4),
        "spearman_seq_sep_score": round(-spearman_seq_r, 4),
        "prec_curve_8A": prec_curve_8,
        "ranked_pairs": merged,
    }


def _load_and_evaluate_benchmarks(
    accession: str,
    L: int,
    dist_map: dict[tuple[int, int], float],
    rank_map_a: dict[tuple[int, int], int],
    rank_map_b: dict[tuple[int, int], int],
    map_a: dict[tuple[int, int], float],
    map_b: dict[tuple[int, int], float],
    max_top_export: int = 600,
) -> tuple[dict[str, Any], Any]:
    import numpy as np
    import pandas as pd

    paper_csv = REPO / "PHACE_Results" / f"{accession}.csv"
    paper_phace_map: dict[tuple[int, int], float] = {}
    paper_gdca_map: dict[tuple[int, int], float] = {}
    paper_dca_map: dict[tuple[int, int], float] = {}

    if paper_csv.is_file():
        try:
            # Vectorized replacement for the former df.iterrows() loop (same semantics, ~50x faster).
            df_p = pd.read_csv(paper_csv)
            pos1 = pd.to_numeric(df_p["Pos1"], errors="coerce").to_numpy(dtype=float)
            pos2 = pd.to_numeric(df_p["Pos2"], errors="coerce").to_numpy(dtype=float)
            valid = ~np.isnan(pos1) & ~np.isnan(pos2)
            a = pos1[valid].astype(np.int64)
            b = pos2[valid].astype(np.int64)
            lo = np.minimum(a, b)
            hi = np.maximum(a, b)
            keep = (hi - lo) >= 6
            lo_l = lo[keep].tolist()
            hi_l = hi[keep].tolist()

            def _fill(col: str, target: dict[tuple[int, int], float], gate_sentinel: bool) -> None:
                if col not in df_p.columns:
                    return
                vals = df_p[col].to_numpy(dtype=float)[valid][keep]
                m = ~np.isnan(vals)
                if gate_sentinel:
                    m &= vals > -0.999
                for i in np.flatnonzero(m).tolist():
                    target[(lo_l[i], hi_l[i])] = float(vals[i])

            _fill("PHACE_Original", paper_phace_map, True)
            _fill("GaussDCA", paper_gdca_map, False)
            _fill("DCA", paper_dca_map, False)
        except Exception:
            pass

    dca_dir = CHECKPOINTS_DIR / accession / "dca"
    dca_npz = dca_dir / f"{accession}_DCA.npz"
    our_dca_map: dict[tuple[int, int], float] = {}
    meff_val = 0.0

    if not dca_npz.is_file():
        msa_fasta = CHECKPOINTS_DIR / accession / "msa" / f"{accession}_MaskedMSA.fasta"
        if msa_fasta.is_file():
            try:
                from distances.run_dca import run_dca_for_protein
                run_dca_for_protein(accession, ckpt_root=CHECKPOINTS_DIR)
            except Exception:
                pass

    if dca_npz.is_file():
        try:
            npz = np.load(dca_npz)
            dca_apc = npz["dca_apc"]
            meff_val = float(npz["meff"][0]) if "meff" in npz else 0.0
            n_res = dca_apc.shape[0]
            ii, jj = np.triu_indices(n_res, k=6)  # same row-major (i, j>=i+6) order as the old double loop
            vals = dca_apc[ii, jj].astype(float)
            m = ~np.isnan(vals)
            for i, j, sc in zip((ii[m] + 1).tolist(), (jj[m] + 1).tolist(), vals[m].tolist()):
                our_dca_map[(i, j)] = sc
        except Exception:
            pass

    # Sequence Separation baseline: -|pos1 - pos2| (closer in sequence = higher score)
    seq_sep_map: dict[tuple[int, int], float] = {
        (p1, p2): -float(abs(p2 - p1))
        for (p1, p2) in dist_map
        if abs(p2 - p1) >= 6
    }

    track_defs = [
        ("seq_sep", "Sequence Separation Baseline (-|i-j|)", "baseline", seq_sep_map),
        ("paper_phace", "Paper PHACE (Published)", "phace", paper_phace_map),
        ("our_dca", f"Our DCA (GaussDCA, Meff={meff_val:.0f})" if meff_val > 0 else "Our DCA (GaussDCA)", "dca", our_dca_map),
        ("paper_gauss_dca", "Paper GaussDCA (Published)", "dca", paper_gdca_map),
        ("paper_dca", "Paper plmDCA (Published)", "dca", paper_dca_map),
    ]

    eval_by_track: dict[str, dict[str, Any]] = {}
    rank_by_track: dict[str, dict[tuple[int, int], int]] = {}

    for t_key, t_name, t_type, score_map in track_defs:
        if not score_map:
            continue
        ev = _evaluate_run_against_structure(score_map, dist_map, L)
        if not ev.get("available"):
            continue
        r_map = {(r["pos1"], r["pos2"]): idx + 1 for idx, r in enumerate(ev["ranked_pairs"])}
        eval_by_track[t_key] = ev
        rank_by_track[t_key] = r_map

    def _cross_dict(p1: int, p2: int) -> dict[str, Any]:
        pair = (p1, p2)
        return {
            "rank_b": rank_map_b.get(pair, 9999),
            "score_b": round(map_b.get(pair, -1.0), 4),
            "rank_a": rank_map_a.get(pair, 9999),
            "score_a": round(map_a.get(pair, -1.0), 4),
            "rank_seq_sep": rank_by_track.get("seq_sep", {}).get(pair, 9999),
            "score_seq_sep": round(seq_sep_map.get(pair, -999.0), 1),
            "rank_paper_phace": rank_by_track.get("paper_phace", {}).get(pair, 9999),
            "score_paper_phace": round(paper_phace_map.get(pair, -1.0), 4),
            "rank_our_dca": rank_by_track.get("our_dca", {}).get(pair, 9999),
            "score_our_dca": round(our_dca_map.get(pair, -1.0), 4),
            "rank_paper_gauss_dca": rank_by_track.get("paper_gauss_dca", {}).get(pair, 9999),
            "score_paper_gauss_dca": round(paper_gdca_map.get(pair, -1.0), 4),
            "rank_paper_dca": rank_by_track.get("paper_dca", {}).get(pair, 9999),
            "score_paper_dca": round(paper_dca_map.get(pair, -1.0), 4),
        }

    benchmarks: dict[str, Any] = {}
    for t_key, t_name, t_type, score_map in track_defs:
        if t_key not in eval_by_track:
            continue
        ev = eval_by_track[t_key]
        ranked = ev["ranked_pairs"]
        top_preds = []
        for idx, r in enumerate(ranked[:max_top_export]):
            p1, p2 = r["pos1"], r["pos2"]
            entry = {
                "pos1": p1,
                "pos2": p2,
                "score": round(r["score"], 4),
                "rank": idx + 1,
                "distance": round(r["distance"], 2),
                "is_contact": r["distance"] <= 8.0,
            }
            entry.update(_cross_dict(p1, p2))
            top_preds.append(entry)

        benchmarks[t_key] = {
            "available": True,
            "key": t_key,
            "name": t_name,
            "type": t_type,
            "summary": {k: v for k, v in ev.items() if k != "ranked_pairs"},
            "top_predictions": top_preds,
        }

    return benchmarks, _cross_dict, paper_phace_map, rank_by_track.get("paper_phace", {})


def _compute_pair_agreement(
    map_1: dict[tuple[int, int], float],
    map_2: dict[tuple[int, int], float],
    rank_map_1: dict[tuple[int, int], int],
    rank_map_2: dict[tuple[int, int], int],
    dist_map: dict[tuple[int, int], float],
    k_l5: int,
    k_l: int,
    k_2l: int,
    cross_fn: Any,
    max_shared_export: int = 300,
) -> dict[str, Any]:
    """Compute full-proteome and top-K agreement between two score maps, including non-contacts."""
    import numpy as np

    if not map_1 or not map_2:
        return {"available": False}

    common_pairs = [
        p for p in dist_map
        if abs(p[1] - p[0]) >= 6
        and p in map_1 and p in map_2
        and map_1[p] > -0.999 and map_2[p] > -0.999
        and not np.isnan(map_1[p]) and not np.isnan(map_2[p])
    ]
    if len(common_pairs) < 3:
        return {"available": False}

    s1_all = [map_1[p] for p in common_pairs]
    s2_all = [map_2[p] for p in common_pairs]
    noncontact_pairs = [p for p in common_pairs if dist_map[p] >= 16.0]
    gt8_pairs = [p for p in common_pairs if dist_map[p] > 8.0]

    def _corrs(pairs_sub: list[tuple[int, int]]) -> tuple[float, float]:
        if len(pairs_sub) < 3:
            return 0.0, 0.0
        x = [map_1[p] for p in pairs_sub]
        y = [map_2[p] for p in pairs_sub]
        pr = sim_stage1._pearson_r(x, y)
        sr = 0.0
        try:
            from scipy.stats import spearmanr
            rho, _ = spearmanr(x, y)
            if not np.isnan(rho):
                sr = float(rho)
        except Exception:
            pass
        return round(pr, 4), round(sr, 4)

    pearson_all, spearman_all = _corrs(common_pairs)
    pearson_nc, spearman_nc = _corrs(noncontact_pairs)
    pearson_gt8, spearman_gt8 = _corrs(gt8_pairs)

    # ------------------------------------------------------------------
    # Confounder-Regulated Reshaping (APC site hubness + continuous d & |i-j|)
    # and Top-Weighted (Savage) Rank Correlation on Non-Contacts (>=16 A)
    # ------------------------------------------------------------------
    spearman_nc_reg = 0.0
    top_weighted_nc_raw = 0.0
    top_weighted_nc_reg = 0.0
    nc_top_L5_raw_shared = 0
    nc_top_L5_reg_shared = 0
    nc_top_L_raw_shared = 0
    nc_top_L_reg_shared = 0
    nc_top_L_fold_raw = 0.0
    nc_top_L_fold_reg = 0.0
    reg_shared_pairs: list[dict[str, Any]] = []
    z1_map: dict[tuple[int, int], float] = {}
    z2_map: dict[tuple[int, int], float] = {}
    rk_reg1_map: dict[tuple[int, int], int] = {}
    rk_reg2_map: dict[tuple[int, int], int] = {}

    if len(noncontact_pairs) >= 20:
        try:
            from scipy.stats import rankdata, spearmanr

            max_pos = max(max(p[0], p[1]) for p in noncontact_pairs)
            x_nc = np.array([map_1[p] for p in noncontact_pairs], dtype=np.float64)
            y_nc = np.array([map_2[p] for p in noncontact_pairs], dtype=np.float64)
            d_nc = np.array([dist_map[p] for p in noncontact_pairs], dtype=np.float64)
            sep_nc = np.array([p[1] - p[0] for p in noncontact_pairs], dtype=np.float64)

            def _reshape_nc(scores: np.ndarray) -> np.ndarray:
                s_pos = np.maximum(0.0, scores)
                site_sum = np.zeros(max_pos + 2, dtype=np.float64)
                site_cnt = np.zeros(max_pos + 2, dtype=np.float64)
                for idx_p, (pi, pj) in enumerate(noncontact_pairs):
                    v = s_pos[idx_p]
                    site_sum[pi] += v
                    site_sum[pj] += v
                    site_cnt[pi] += 1.0
                    site_cnt[pj] += 1.0
                site_mean = site_sum / np.maximum(1.0, site_cnt)
                g_mean = max(1e-8, float(np.mean(s_pos)))
                apc = np.array([(site_mean[pi] * site_mean[pj]) / g_mean for (pi, pj) in noncontact_pairs])
                s_apc = s_pos - apc

                ld = np.log(np.maximum(8.0, d_nc))
                ls = np.log(np.maximum(6.0, sep_nc))
                ld_z = (ld - ld.mean()) / max(1e-6, float(ld.std()))
                ls_z = (ls - ls.mean()) / max(1e-6, float(ls.std()))
                X_mat = np.column_stack([
                    np.ones(len(s_apc)),
                    ld_z, ld_z ** 2, ld_z ** 3,
                    ls_z, ls_z ** 2, ls_z ** 3,
                    ld_z * ls_z,
                ])
                b_mu, _, _, _ = np.linalg.lstsq(X_mat, s_apc, rcond=None)
                resid = s_apc - (X_mat @ b_mu)
                log_abs = np.log(np.abs(resid) + 1e-4)
                b_sd, _, _, _ = np.linalg.lstsq(X_mat, log_abs, rcond=None)
                sigma = np.exp(np.clip(X_mat @ b_sd, -6.0, 6.0))
                return resid / sigma

            def _savage_corr(u: np.ndarray, v: np.ndarray) -> float:
                n_u = len(u)
                ru = n_u + 1.0 - rankdata(u, method="average")
                rv = n_u + 1.0 - rankdata(v, method="average")
                su = -np.log(ru / (n_u + 1.0))
                sv = -np.log(rv / (n_u + 1.0))
                c = float(np.corrcoef(su, sv)[0, 1])
                return 0.0 if np.isnan(c) else round(c, 4)

            z1 = _reshape_nc(x_nc)
            z2 = _reshape_nc(y_nc)
            rho_reg, _ = spearmanr(z1, z2)
            if not np.isnan(rho_reg):
                spearman_nc_reg = round(float(rho_reg), 4)

            top_weighted_nc_raw = _savage_corr(x_nc, y_nc)
            top_weighted_nc_reg = _savage_corr(z1, z2)

            ord_raw_1 = np.argsort(-x_nc)
            ord_raw_2 = np.argsort(-y_nc)
            ord_reg_1 = np.argsort(-z1)
            ord_reg_2 = np.argsort(-z2)

            for r_idx, p_idx in enumerate(ord_reg_1):
                rk_reg1_map[noncontact_pairs[p_idx]] = r_idx + 1
            for r_idx, p_idx in enumerate(ord_reg_2):
                rk_reg2_map[noncontact_pairs[p_idx]] = r_idx + 1
            for p_idx, p in enumerate(noncontact_pairs):
                z1_map[p] = round(float(z1[p_idx]), 3)
                z2_map[p] = round(float(z2[p_idx]), 3)

            k5_nc = min(k_l5, len(noncontact_pairs))
            kl_nc = min(k_l, len(noncontact_pairs))
            k2l_nc = min(k_2l, len(noncontact_pairs))
            exp_l = max(0.05, (kl_nc * kl_nc) / len(noncontact_pairs))

            nc_top_L5_raw_shared = len(set(ord_raw_1[:k5_nc]) & set(ord_raw_2[:k5_nc]))
            nc_top_L5_reg_shared = len(set(ord_reg_1[:k5_nc]) & set(ord_reg_2[:k5_nc]))
            nc_top_L_raw_shared = len(set(ord_raw_1[:kl_nc]) & set(ord_raw_2[:kl_nc]))
            nc_top_L_reg_shared = len(set(ord_reg_1[:kl_nc]) & set(ord_reg_2[:kl_nc]))
            nc_top_L_fold_raw = round(nc_top_L_raw_shared / exp_l, 1)
            nc_top_L_fold_reg = round(nc_top_L_reg_shared / exp_l, 1)

            reg_cand_idxs = sorted(
                set(ord_reg_1[:k2l_nc]) & set(ord_reg_2[:k2l_nc]),
                key=lambda i: -min(float(z1[i]), float(z2[i])),
            )
            for i in reg_cand_idxs[:max_shared_export]:
                p = noncontact_pairs[i]
                d = dist_map[p]
                entry_reg: dict[str, Any] = {
                    "pos1": p[0],
                    "pos2": p[1],
                    "score": round(min(map_1[p], map_2[p]), 4),
                    "z_reg_1": z1_map[p],
                    "z_reg_2": z2_map[p],
                    "rank_reg_1": rk_reg1_map[p],
                    "rank_reg_2": rk_reg2_map[p],
                    "distance": round(d, 2),
                    "is_contact": False,
                    "label": "noncontact",
                }
                entry_reg.update(cross_fn(p[0], p[1]))
                reg_shared_pairs.append(entry_reg)
        except Exception:
            pass

    def _overlap_at(k: int) -> dict[str, int]:
        shared = [
            p for p in common_pairs
            if rank_map_1.get(p, 999999) <= k and rank_map_2.get(p, 999999) <= k
        ]
        tp = sum(1 for p in shared if dist_map[p] <= 8.0)
        near = sum(1 for p in shared if 8.0 < dist_map[p] < 16.0)
        nc = sum(1 for p in shared if dist_map[p] >= 16.0)
        return {
            "k": k,
            "shared_total": len(shared),
            "shared_tp": tp,
            "shared_near": near,
            "shared_noncontact": nc,
            "shared_gt8": near + nc,
        }

    # Collect shared high-score / top-ranked pairs (in Top-2L of both OR both >= 0.15)
    high_score_shared_nc = sum(
        1 for p in noncontact_pairs if map_1[p] >= 0.15 and map_2[p] >= 0.15
    )
    high_score_shared_gt8 = sum(
        1 for p in gt8_pairs if map_1[p] >= 0.15 and map_2[p] >= 0.15
    )
    candidate_shared = [
        p for p in common_pairs
        if (rank_map_1.get(p, 999999) <= k_2l and rank_map_2.get(p, 999999) <= k_2l)
        or (map_1[p] >= 0.15 and map_2[p] >= 0.15)
    ]
    candidate_shared.sort(
        key=lambda p: (
            -min(map_1[p], map_2[p]),
            max(rank_map_1.get(p, 999999), rank_map_2.get(p, 999999)),
            p[0],
            p[1],
        )
    )

    shared_pairs: list[dict[str, Any]] = []
    for p in candidate_shared[:max_shared_export]:
        d = dist_map[p]
        entry: dict[str, Any] = {
            "pos1": p[0],
            "pos2": p[1],
            "score": round(min(map_1[p], map_2[p]), 4),
            "min_score": round(min(map_1[p], map_2[p]), 4),
            "mean_score": round((map_1[p] + map_2[p]) * 0.5, 4),
            "max_rank": max(rank_map_1.get(p, 9999), rank_map_2.get(p, 9999)),
            "z_reg_1": z1_map.get(p),
            "z_reg_2": z2_map.get(p),
            "rank_reg_1": rk_reg1_map.get(p),
            "rank_reg_2": rk_reg2_map.get(p),
            "distance": round(d, 2),
            "is_contact": d <= 8.0,
            "label": "contact" if d <= 8.0 else ("ambiguous" if d < 16.0 else "noncontact"),
        }
        entry.update(cross_fn(p[0], p[1]))
        shared_pairs.append(entry)

    return {
        "available": True,
        "n_common_active": len(common_pairs),
        "n_common_noncontact": len(noncontact_pairs),
        "n_common_gt8": len(gt8_pairs),
        "pearson_all": pearson_all,
        "spearman_all": spearman_all,
        "pearson_noncontact": pearson_nc,
        "spearman_noncontact": spearman_nc,
        "spearman_noncontact_reg": spearman_nc_reg,
        "top_weighted_nc_raw": top_weighted_nc_raw,
        "top_weighted_nc_reg": top_weighted_nc_reg,
        "nc_top_L5_raw_shared": nc_top_L5_raw_shared,
        "nc_top_L5_reg_shared": nc_top_L5_reg_shared,
        "nc_top_L_raw_shared": nc_top_L_raw_shared,
        "nc_top_L_reg_shared": nc_top_L_reg_shared,
        "nc_top_L_fold_raw": nc_top_L_fold_raw,
        "nc_top_L_fold_reg": nc_top_L_fold_reg,
        "pearson_gt8": pearson_gt8,
        "spearman_gt8": spearman_gt8,
        "high_score_shared_noncontact": high_score_shared_nc,
        "high_score_shared_gt8": high_score_shared_gt8,
        "top_L5": _overlap_at(k_l5),
        "top_L": _overlap_at(k_l),
        "top_2L": _overlap_at(k_2l),
        "shared_pairs": shared_pairs,
        "reg_shared_pairs": reg_shared_pairs,
    }


def compare_stages2_to_5(
    accession: str,
    run_a_id: str = "baseline",
    run_b_id: str = "baseline",
    pdb_id: str | None = None,
    seed_b: int | None = None,
) -> dict[str, Any]:
    """Compare Run A and Run B across Stages 2.1, 2.2, 3, and 4/5."""
    q_seq = sim_stage1.get_query_sequence(accession)
    L = len(q_seq)

    sum_a = ensure_phace_exported(accession, run_a_id)
    sum_b = ensure_phace_exported(accession, run_b_id, seed=seed_b)
    has_a = bool(sum_a.get("available"))
    has_b = bool(sum_b.get("available"))

    struct_info = load_structure_info(accession, pdb_id=pdb_id)

    # Stage 2.1: Tolerance & MSA1 Recoding
    tol_a = _load_tolerance_and_msa1(accession, run_a_id, L) if has_a else {"available": False}
    tol_b = _load_tolerance_and_msa1(accession, run_b_id, L, seed=seed_b) if has_b else {"available": False}

    stage2_1_diff: dict[str, Any] = {
        "available_a": tol_a.get("available", False),
        "available_b": tol_b.get("available", False),
    }
    use_tol_a = tol_a if tol_a.get("available") else tol_b
    use_tol_b = tol_b if tol_b.get("available") else tol_a
    if use_tol_a.get("available") and use_tol_b.get("available"):
        dom_changed = sum(1 for i in range(L) if use_tol_a["dom_aa"][i] != use_tol_b["dom_aa"][i])
        flipped_cells = 0
        for i in range(L):
            for j in range(20):
                if use_tol_a["tol_class"][i][j] != use_tol_b["tol_class"][i][j]:
                    flipped_cells += 1
        stage2_1_diff.update({
            "aa_order": AA_ORDER,
            "dom_changed_cols": dom_changed,
            "tol_class_flipped_cells": flipped_cells,
            "total_tol_cells": L * 20,
            "mean_tolerated_aas_a": use_tol_a["mean_tolerated_aas"],
            "mean_tolerated_aas_b": use_tol_b["mean_tolerated_aas"],
            "mean_c_frac_a": use_tol_a["mean_c_frac"],
            "mean_c_frac_b": use_tol_b["mean_c_frac"],
            "mean_a_frac_a": use_tol_a["mean_a_frac"],
            "mean_a_frac_b": use_tol_b["mean_a_frac"],
            "run_a": use_tol_a,
            "run_b": use_tol_b,
        })

    # Stage 2.2: Branch Change & WCCC Matrix
    pdir_a = _resolve_phace_dir(accession, run_a_id)
    pdir_b = _resolve_phace_dir(accession, run_b_id, seed=seed_b)
    mat_a, map_a = _load_phace_scores_matrix(pdir_a, L) if has_a else ([], {})
    mat_b, map_b = _load_phace_scores_matrix(pdir_b, L) if has_b else ([], {})

    stage2_2_diff: dict[str, Any] = {
        "available_a": has_a,
        "available_b": has_b,
    }
    use_mat_a, use_map_a, use_sum_a = (mat_a, map_a, sum_a) if has_a else (mat_b, map_b, sum_b)
    use_mat_b, use_map_b, use_sum_b = (mat_b, map_b, sum_b) if has_b else (mat_a, map_a, sum_a)

    if (has_a or has_b) and use_map_a and use_map_b:
        common_keys = sorted(set(use_map_a.keys()) & set(use_map_b.keys()))
        active_both = [k for k in common_keys if use_map_a[k] > -0.999 and use_map_b[k] > -0.999]
        xs = [use_map_a[k] for k in active_both]
        ys = [use_map_b[k] for k in active_both]
        wccc_r = sim_stage1._pearson_r(xs, ys) if len(active_both) > 2 else 1.0

        stage2_2_diff.update({
            "n_branches_a": use_sum_a.get("n_branches", 0),
            "n_branches_b": use_sum_b.get("n_branches", 0),
            "general_mean_change_a": use_sum_a.get("general_mean_change", 0.0),
            "general_mean_change_b": use_sum_b.get("general_mean_change", 0.0),
            "active_pairs_a": sum(1 for v in use_map_a.values() if v > -0.999),
            "active_pairs_b": sum(1 for v in use_map_b.values() if v > -0.999),
            "gated_pairs_a": sum(1 for v in use_map_a.values() if v <= -0.999),
            "gated_pairs_b": sum(1 for v in use_map_b.values() if v <= -0.999),
            "mean_active_wccc_a": round(sum(xs) / len(xs), 4) if xs else 0.0,
            "mean_active_wccc_b": round(sum(ys) / len(ys), 4) if ys else 0.0,
            "wccc_pearson_r": round(wccc_r, 4),
            "pos_total_change_a": use_sum_a.get("pos_total_change", []),
            "pos_total_change_b": use_sum_b.get("pos_total_change", []),
            "pos_ac_branches_a": use_sum_a.get("pos_ac_branches", []),
            "pos_ac_branches_b": use_sum_b.get("pos_ac_branches", []),
            "pos_gap_X_branches_a": use_sum_a.get("pos_gap_X_branches", []),
            "pos_gap_X_branches_b": use_sum_b.get("pos_gap_X_branches", []),
            "pos_singletons_a": use_sum_a.get("pos_singletons", []),
            "pos_singletons_b": use_sum_b.get("pos_singletons", []),
            "matrix_a": use_mat_a,
            "matrix_b": use_mat_b,
        })

    # Stage 4/5: Evaluation against 3D distances
    eval_diff: dict[str, Any] = {"available": False}
    if struct_info.get("available") and (has_a or has_b):
        dist_map: dict[tuple[int, int], float] = {}
        true_contacts_8A: list[list[int]] = []
        for r in struct_info.get("pairs_ge6", []):
            p1 = int(r["pos1"])
            p2 = int(r["pos2"])
            if p1 > p2:
                p1, p2 = p2, p1
            d = float(r["distance"])
            dist_map[(p1, p2)] = d
            if d <= 8.0:
                true_contacts_8A.append([p1, p2, round(d, 2)])

        eval_map_a = map_a if has_a else map_b
        eval_map_b = map_b if has_b else map_a
        ev_a = _evaluate_run_against_structure(eval_map_a, dist_map, L)
        ev_b = _evaluate_run_against_structure(eval_map_b, dist_map, L)

        if ev_a.get("available") and ev_b.get("available"):
            rank_map_a = {(r["pos1"], r["pos2"]): idx + 1 for idx, r in enumerate(ev_a["ranked_pairs"])}
            rank_map_b = {(r["pos1"], r["pos2"]): idx + 1 for idx, r in enumerate(ev_b["ranked_pairs"])}
            k_l10 = ev_a["k_values"]["L10"]
            k_l5 = ev_a["k_values"]["L5"]
            k_l2 = ev_a["k_values"]["L2"]
            k_l = ev_a["k_values"]["L"]
            k_2l = ev_a["k_values"].get("2L", max(20, L * 2))

            # Export up to 600 top predictions for Run A and Run B (covers 2L and beyond)
            max_top_export = min(max(k_2l * 2, 600), len(ev_a["ranked_pairs"]))

            top_predictions_a = [
                {
                    "pos1": r["pos1"],
                    "pos2": r["pos2"],
                    "score": round(r["score"], 4),
                    "score_a": round(r["score"], 4),
                    "score_b": round(map_b.get((r["pos1"], r["pos2"]), -1.0), 4),
                    "rank_a": idx + 1,
                    "rank_b": rank_map_b.get((r["pos1"], r["pos2"]), 9999),
                    "distance": round(r["distance"], 2),
                    "is_contact": r["distance"] <= 8.0,
                }
                for idx, r in enumerate(ev_a["ranked_pairs"][:max_top_export])
            ]
            top_predictions_b = [
                {
                    "pos1": r["pos1"],
                    "pos2": r["pos2"],
                    "score": round(r["score"], 4),
                    "score_a": round(map_a.get((r["pos1"], r["pos2"]), -1.0), 4),
                    "score_b": round(r["score"], 4),
                    "rank_a": rank_map_a.get((r["pos1"], r["pos2"]), 9999),
                    "rank_b": idx + 1,
                    "distance": round(r["distance"], 2),
                    "is_contact": r["distance"] <= 8.0,
                }
                for idx, r in enumerate(ev_b["ranked_pairs"][:max_top_export])
            ]

            top_l5_a = top_predictions_a[:k_l5]
            top_l5_b = top_predictions_b[:k_l5]

            # Load published Paper and DCA benchmarks (exact scores & rank evaluations)
            benchmarks, cross_fn, paper_phace_map, rank_map_paper = _load_and_evaluate_benchmarks(
                accession=accession,
                L=L,
                dist_map=dist_map,
                rank_map_a=rank_map_a,
                rank_map_b=rank_map_b,
                map_a=eval_map_a,
                map_b=eval_map_b,
                max_top_export=max_top_export,
            )

            # Enrich Run A and Run B predictions with cross-method ranks and scores
            for r in top_predictions_a:
                r.update(cross_fn(r["pos1"], r["pos2"]))
            for r in top_predictions_b:
                r.update(cross_fn(r["pos1"], r["pos2"]))

            # Compute full-proteome & non-contact agreement summaries
            agreement = {
                "our_vs_paper": _compute_pair_agreement(
                    eval_map_b, paper_phace_map,
                    rank_map_b, rank_map_paper,
                    dist_map, k_l5, k_l, k_2l, cross_fn,
                ),
                "run_a_vs_run_b": _compute_pair_agreement(
                    eval_map_a, eval_map_b,
                    rank_map_a, rank_map_b,
                    dist_map, k_l5, k_l, k_2l, cross_fn,
                ),
            }

            # Sample pairs for scatter charts (contacts + top 300 of Run A/B/Paper + high-score pairs + uniform sample)
            scatter_pairs: list[dict[str, Any]] = []
            for idx, r in enumerate(ev_b["ranked_pairs"]):
                key = (r["pos1"], r["pos2"])
                sc_a = eval_map_a.get(key, -1.0)
                sc_b = r["score"]
                sc_pp = paper_phace_map.get(key, -1.0)
                rk_a = rank_map_a.get(key, 9999)
                rk_pp = rank_map_paper.get(key, 9999)
                if (
                    idx < 300
                    or rk_a <= 300
                    or rk_pp <= 300
                    or r["distance"] <= 8.0
                    or sc_b >= 0.15
                    or sc_a >= 0.15
                    or sc_pp >= 0.25
                    or idx % 6 == 0
                ):
                    scatter_pairs.append({
                        "pos1": r["pos1"],
                        "pos2": r["pos2"],
                        "score_a": round(sc_a, 4),
                        "score_b": round(sc_b, 4),
                        "score_paper_phace": round(sc_pp, 4) if key in paper_phace_map else None,
                        "rank_a": rk_a,
                        "rank_b": idx + 1,
                        "rank_paper_phace": rk_pp,
                        "distance": round(r["distance"], 2),
                        "label": "contact" if r["distance"] <= 8.0 else ("ambiguous" if r["distance"] < 16.0 else "noncontact"),
                    })

            # Strip full ranked_pairs before sending JSON
            ev_a_clean = {k: v for k, v in ev_a.items() if k != "ranked_pairs"}
            ev_b_clean = {k: v for k, v in ev_b.items() if k != "ranked_pairs"}

            eval_diff = {
                "available": True,
                "available_a": has_a,
                "available_b": has_b,
                "is_candidate_pending": not (has_a and has_b),
                "k_L10": k_l10,
                "k_L5": k_l5,
                "k_L2": k_l2,
                "k_L": k_l,
                "k_2L": k_2l,
                "k_values": ev_a["k_values"],
                "max_predictions": max_top_export,
                "eval_a": ev_a_clean,
                "eval_b": ev_b_clean,
                "eval_seq_sep": benchmarks.get("seq_sep", {}).get("summary", {}),
                "true_contacts_8A": true_contacts_8A,
                "top_l5_a": top_l5_a,
                "top_l5_b": top_l5_b,
                "top_predictions_a": top_predictions_a,
                "top_predictions_b": top_predictions_b,
                "benchmarks": benchmarks,
                "agreement": agreement,
                "scatter_pairs": scatter_pairs,
            }

    return {
        "accession": accession,
        "query_length": L,
        "query_sequence": q_seq,
        "run_a_id": run_a_id,
        "run_b_id": run_b_id,
        "stage2_1_tolerance": stage2_1_diff,
        "stage2_2_wccc": stage2_2_diff,
        "stage3_structure": {k: v for k, v in struct_info.items() if k != "pairs_ge6"},
        "stage4_5_eval": eval_diff,
    }


def inspect_pair_wccc(
    accession: str,
    pos1: int,
    pos2: int,
    run_a_id: str = "baseline",
    run_b_id: str = "baseline",
    seed_b: int | None = None,
) -> dict[str, Any]:
    """Return exact branch-by-branch WCCC equation decomposition for residue pair (pos1, pos2) in Run A and Run B."""
    if pos1 > pos2:
        pos1, pos2 = pos2, pos1

    def _get_one(run_id: str, seed: int | None = None) -> dict[str, Any]:
        ensure_phace_exported(accession, run_id, seed=seed)
        pdir = _resolve_phace_dir(accession, run_id, seed=seed)
        br_rds = pdir / "sim_branch_cache.rds"
        if not br_rds.is_file():
            return {"available": False}
        proc = subprocess.run(
            ["Rscript", str(EXPORT_R_SCRIPT), "pair_detail", str(pdir), accession, str(pos1), str(pos2)],
            cwd=REPO,
            capture_output=True,
            text=True,
            check=True,
        )
        data = json.loads(proc.stdout)
        data["available"] = True
        return data

    from concurrent.futures import ThreadPoolExecutor

    if run_a_id == run_b_id and seed_b is None:
        da = _get_one(run_a_id, None)
        db = da
    else:
        with ThreadPoolExecutor(max_workers=2) as pool:
            fa = pool.submit(_get_one, run_a_id, None)
            fb = pool.submit(_get_one, run_b_id, seed_b)
            da = fa.result()
            db = fb.result()

    return {
        "accession": accession,
        "pos1": pos1,
        "pos2": pos2,
        "run_a_id": run_a_id,
        "run_b_id": run_b_id,
        "detail_a": da,
        "detail_b": db,
    }


def summarize_seed_effects(
    accession: str,
    run_a_id: str = "baseline",
    run_b_id: str = "baseline",
    pdb_id: str | None = None,
) -> dict[str, Any]:
    """Compare downstream PHACE + 3D evaluation metrics across all tree seeds on Run B."""
    from workbench import api_cache

    seeds_meta = sim_stage1.list_run_tree_seeds(accession, run_b_id)
    seed_list: list[int | None] = [None] + [int(s["seed"]) for s in seeds_meta if s.get("has_phace")]
    rows: list[dict[str, Any]] = []

    for sd in seed_list:
        params = {"run_a": run_a_id, "run_b": run_b_id, "pdb_id": pdb_id, "seed_b": sd}
        gz = api_cache.get_or_compute(
            "compare_stages2_5",
            accession,
            params,
            lambda s=sd: compare_stages2_to_5(accession, run_a_id=run_a_id, run_b_id=run_b_id, pdb_id=pdb_id, seed_b=s),
        )
        import gzip
        data = json.loads(gzip.decompress(gz).decode("utf-8"))
        ev_b = data.get("stage4_5_eval", {}).get("eval_b", {})
        wccc = data.get("stage2_2_wccc", {})
        tol = data.get("stage2_1_tolerance", {})
        rows.append({
            "seed": sd,
            "label": "Original Run B" if sd is None else f"Seed {sd}",
            "wccc_r_vs_a": wccc.get("wccc_pearson_r"),
            "tol_flipped_cells": tol.get("tol_class_flipped_cells"),
            "prec_l10": ev_b.get("top_L10", {}).get("precision"),
            "prec_l5": ev_b.get("top_L5", {}).get("precision"),
            "prec_l2": ev_b.get("top_L2", {}).get("precision"),
            "prec_l": ev_b.get("top_L", {}).get("precision"),
            "roc_auc_excl": ev_b.get("roc_auc_excl"),
            "aupr_excl": ev_b.get("aupr_excl"),
            "score_dist_r": ev_b.get("score_distance_corr"),
        })

    return {
        "accession": accession,
        "run_a_id": run_a_id,
        "run_b_id": run_b_id,
        "rows": rows,
    }


def list_af_multimers(accession: str, refresh: bool = False, cache_only: bool = False) -> dict[str, Any]:
    """Query 3D-Beacons (on-demand, cached locally) for AlphaFold-Multimer / oligomeric complex models."""
    import urllib.request

    struct_dir = CHECKPOINTS_DIR / accession / "structure"
    struct_dir.mkdir(parents=True, exist_ok=True)
    cache_path = struct_dir / "af_multimers_index.json"

    if cache_path.is_file() and not refresh:
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            cached["cached"] = True
            return cached
        except Exception:
            pass

    if cache_only:
        return {"accession": accession, "multimers": [], "cached": False, "not_fetched": True}

    url = f"https://www.ebi.ac.uk/pdbe/pdbe-kb/3dbeacons/api/uniprot/summary/{accession}.json"
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "PHACE-Workbench/1.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        raw = json.loads(resp.read().decode("utf-8"))

    multimers: list[dict[str, Any]] = []
    seen_ids: set[str] = set()
    for entry in raw.get("structures", []):
        s = entry.get("summary", {})
        prov = str(s.get("provider") or "")
        cat = str(s.get("model_category") or "")
        oligo = str(s.get("oligomeric_state") or "").upper()
        entities = s.get("entities") or []
        total_chains = sum(len(e.get("chain_ids") or []) for e in entities)
        model_url = s.get("model_url")
        model_id = str(s.get("model_identifier") or "")
        if not model_url or not model_id or model_id in seen_ids:
            continue
        is_multimer = (oligo not in ("", "NONE", "MONOMER")) or (len(entities) > 1) or (total_chains > 1)
        is_af_provider = prov in ("AlphaFold DB", "levylab", "ModelArchive") or (
            cat == "AB-INITIO" and str(s.get("confidence_type") or "").upper() == "PLDDT" and prov not in ("Bindome", "isoform.io")
        )
        if not (is_multimer and is_af_provider):
            continue

        seen_ids.add(model_id)
        query_chains: list[str] = []
        partners: list[dict[str, Any]] = []
        for ent in entities:
            ident = str(ent.get("identifier") or "")
            desc = str(ent.get("description") or "")
            cids = [str(c) for c in (ent.get("chain_ids") or [])]
            if ident.upper() == accession.upper():
                query_chains.extend(cids)
            partners.append({"identifier": ident, "description": desc, "chain_ids": cids, "is_query": ident.upper() == accession.upper()})

        partner_names = [
            f"{p['identifier']}" + (f" ({p['description'][:26]})" if p["description"] else "")
            for p in partners
            if not p["is_query"]
        ]
        conf = s.get("confidence_avg_local_score")
        conf_str = f"pLDDT {float(conf):.1f}" if conf is not None else "pLDDT —"
        partner_tag = f"with {', '.join(partner_names[:2])}" if partner_names else f"{total_chains}× {accession}"
        label = f"{oligo or 'MULTIMER'}: {model_id} ({partner_tag}, {conf_str}) [{prov}]"

        multimers.append({
            "model_id": model_id,
            "provider": prov,
            "oligomeric_state": oligo or "MULTIMER",
            "model_format": str(s.get("model_format") or "MMCIF").upper(),
            "model_url": model_url,
            "model_page_url": s.get("model_page_url"),
            "confidence": round(float(conf), 2) if conf is not None else None,
            "coverage": round(float(s.get("coverage")), 3) if s.get("coverage") is not None else None,
            "query_chains": query_chains,
            "partners": partners,
            "label": label,
        })

    def _sort_key(m: dict[str, Any]) -> tuple[int, float]:
        prov_rank = 0 if m["provider"] == "AlphaFold DB" else (1 if m["provider"] == "levylab" else 2)
        return (prov_rank, -(m["confidence"] or 0.0))

    multimers.sort(key=_sort_key)
    out = {"accession": accession, "multimers": multimers, "cached": False}
    cache_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def _parse_ca_chains_from_text(text: str, fmt: str) -> dict[str, list[dict[str, Any]]]:
    """Parse C-alpha backbone + C-beta contact coordinates per chain from PDB or mmCIF text."""
    ca_by_chain: dict[str, dict[int, dict[str, Any]]] = {}
    cb_by_chain: dict[str, dict[int, tuple[float, float, float]]] = {}

    if fmt == "pdb":
        for line in text.splitlines():
            if not line.startswith("ATOM  "):
                continue
            atom_name = line[12:16].strip()
            if atom_name not in ("CA", "CB"):
                continue
            alt = line[16].strip()
            if alt not in ("", "A", "1"):
                continue
            chain_id = line[21].strip() or "A"
            try:
                resno = int(line[22:26].strip())
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
                bfac = float(line[60:66].strip() or 0.0)
            except ValueError:
                continue
            if atom_name == "CA":
                cmap = ca_by_chain.setdefault(chain_id, {})
                if resno not in cmap:
                    aa = _AA3_TO_1.get(line[17:20].strip().upper(), "X")
                    cmap[resno] = {
                        "resno": resno, "aa": aa,
                        "x": round(x, 3), "y": round(y, 3), "z": round(z, 3),
                        "plddt": round(bfac, 2),
                    }
            else:
                cbmap = cb_by_chain.setdefault(chain_id, {})
                if resno not in cbmap:
                    cbmap[resno] = (round(x, 3), round(y, 3), round(z, 3))
    else:
        # mmCIF parser for _atom_site loop
        lines = text.splitlines()
        n = len(lines)
        i = 0
        cols: list[str] = []
        while i < n:
            ln = lines[i].strip()
            if ln == "loop_":
                j = i + 1
                loop_cols: list[str] = []
                while j < n and lines[j].strip().startswith("_atom_site."):
                    loop_cols.append(lines[j].strip().split(".", 1)[1])
                    j += 1
                if loop_cols:
                    cols = loop_cols
                    i = j
                    break
            i += 1

        if cols:
            col_idx = {c: idx for idx, c in enumerate(cols)}
            i_grp = col_idx.get("group_PDB")
            i_atom = col_idx.get("label_atom_id") if "label_atom_id" in col_idx else col_idx.get("auth_atom_id")
            i_comp = col_idx.get("label_comp_id") if "label_comp_id" in col_idx else col_idx.get("auth_comp_id")
            i_chain = col_idx.get("auth_asym_id") if "auth_asym_id" in col_idx else col_idx.get("label_asym_id")
            i_seq = col_idx.get("auth_seq_id") if "auth_seq_id" in col_idx else col_idx.get("label_seq_id")
            i_x = col_idx.get("Cartn_x")
            i_y = col_idx.get("Cartn_y")
            i_z = col_idx.get("Cartn_z")
            i_b = col_idx.get("B_iso_or_equiv")
            i_alt = col_idx.get("label_alt_id")
            i_mod = col_idx.get("pdbx_PDB_model_num")
            if None not in (i_grp, i_atom, i_chain, i_seq, i_x, i_y, i_z):
                import shlex
                for k in range(i, n):
                    ln = lines[k].strip()
                    if not ln or ln.startswith("#") or ln.startswith("_") or ln == "loop_":
                        if ln.startswith("#") or ln.startswith("loop_") or ln.startswith("_"):
                            break
                        continue
                    toks = shlex.split(ln) if ("'" in ln or '"' in ln) else ln.split()
                    if len(toks) < len(cols):
                        continue
                    if toks[i_grp] != "ATOM":
                        continue
                    atom_name = toks[i_atom]
                    if atom_name not in ("CA", "CB"):
                        continue
                    if i_mod is not None and toks[i_mod] not in ("1", ".", "?"):
                        continue
                    if i_alt is not None and toks[i_alt] not in (".", "?", "A", "1"):
                        continue
                    chain_id = toks[i_chain]
                    try:
                        resno = int(toks[i_seq])
                        x = float(toks[i_x])
                        y = float(toks[i_y])
                        z = float(toks[i_z])
                        bfac = float(toks[i_b]) if (i_b is not None and toks[i_b] not in (".", "?")) else 0.0
                    except ValueError:
                        continue
                    if atom_name == "CA":
                        cmap = ca_by_chain.setdefault(chain_id, {})
                        if resno not in cmap:
                            aa = _AA3_TO_1.get(toks[i_comp].upper(), "X") if i_comp is not None else "X"
                            cmap[resno] = {
                                "resno": resno, "aa": aa,
                                "x": round(x, 3), "y": round(y, 3), "z": round(z, 3),
                                "plddt": round(bfac, 2),
                            }
                    else:
                        cbmap = cb_by_chain.setdefault(chain_id, {})
                        if resno not in cbmap:
                            cbmap[resno] = (round(x, 3), round(y, 3), round(z, 3))

    chains: dict[str, list[dict[str, Any]]] = {}
    for cid, cmap in ca_by_chain.items():
        cbmap = cb_by_chain.get(cid, {})
        res_list = []
        for resno in sorted(cmap.keys()):
            rec = cmap[resno]
            cb = cbmap.get(resno)
            rec["cbx"] = cb[0] if cb else rec["x"]
            rec["cby"] = cb[1] if cb else rec["y"]
            rec["cbz"] = cb[2] if cb else rec["z"]
            res_list.append(rec)
        chains[cid] = res_list
    return chains


def load_af_multimer_structure(accession: str, model_id: str) -> dict[str, Any]:
    """Download (and cache) an AlphaFold-Multimer structure and return parsed C-alpha chains."""
    import gzip
    import re
    import urllib.request

    idx = list_af_multimers(accession, refresh=False)
    entry = next((m for m in idx.get("multimers", []) if m["model_id"] == model_id), None)
    if entry is None:
        raise FileNotFoundError(f"Multimer model {model_id} not found for {accession}")

    fmt = "cif" if "CIF" in entry.get("model_format", "") or entry["model_url"].lower().endswith(".cif") else "pdb"
    safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", model_id)
    struct_dir = CHECKPOINTS_DIR / accession / "structure"
    struct_dir.mkdir(parents=True, exist_ok=True)
    local_path = struct_dir / f"AF_MULTIMER_{safe_id}.{fmt}"

    if not local_path.is_file():
        req = urllib.request.Request(entry["model_url"], headers={"User-Agent": "PHACE-Workbench/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw_bytes = resp.read()
        if raw_bytes[:2] == b"\x1f\x8b":
            raw_bytes = gzip.decompress(raw_bytes)
        local_path.write_bytes(raw_bytes)

    raw_bytes = local_path.read_bytes()
    if raw_bytes[:2] == b"\x1f\x8b":
        raw_bytes = gzip.decompress(raw_bytes)
        local_path.write_bytes(raw_bytes)
    text = raw_bytes.decode("utf-8", errors="replace")
    raw_chains = _parse_ca_chains_from_text(text, fmt)

    partner_by_chain: dict[str, dict[str, Any]] = {}
    for p in entry.get("partners", []):
        for cid in p.get("chain_ids", []):
            partner_by_chain[cid] = p

    chains_out: list[dict[str, Any]] = []
    for cid, residues in raw_chains.items():
        pinfo = partner_by_chain.get(cid, {})
        chains_out.append({
            "chain_id": cid,
            "is_query": bool(pinfo.get("is_query", cid in entry.get("query_chains", []))),
            "identifier": pinfo.get("identifier", ""),
            "description": pinfo.get("description", ""),
            "residues": residues,
        })

    return {
        "accession": accession,
        "model_id": model_id,
        "provider": entry.get("provider"),
        "oligomeric_state": entry.get("oligomeric_state"),
        "confidence": entry.get("confidence"),
        "format": fmt,
        "chains": chains_out,
    }
