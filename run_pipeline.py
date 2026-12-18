#!/usr/bin/env python3
"""
================================================================================
PHACE Pipeline: From UniProt Accession to ML-Ready Pair Tables
================================================================================
Single master command that executes the entire pipeline for one or more proteins:
  1. ID_to_MSA:  Homolog search (MMseqs2/ColabFold), alignment, tree, masking
  2. PHACE_Codes: Ancestral state reconstruction (IQ-TREE) and coevolution scores
  3. distances:  PDBe SIFTS structure selection & true Cβ coordinate distance mapping
  4. Pair Table: Merging scores and labels into ML/data/<ID>_pairs.csv

Usage:
  python3 run_pipeline.py P06681
  python3 run_pipeline.py P06681 Q16663 O15392
  python3 run_pipeline.py P06681 --force-phace
  python3 run_pipeline.py P06681 --force-structure
================================================================================
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

# Paths
REPO = Path(__file__).resolve().parent
ID_TO_MSA_SCRIPT = REPO / "ID_to_MSA" / "expanded_homolog_search.py"
PHACE_CODES_DIR = REPO / "PHACE_Codes"
DISTANCES_DIR = REPO / "distances"
COMPUTE_MAPPED_DIST_R = DISTANCES_DIR / "compute_mapped_distances.R"
BUILD_PAIRS_SCRIPT = DISTANCES_DIR / "build_pairs.py"
VALS_MSA1 = REPO / "Data" / "vals_MSA1.txt"
VALS_MSA2 = REPO / "Data" / "vals_MSA2.txt"
DATA_CHECKPOINTS = REPO / "Data" / "checkpoints"
DATA_PAIRS = REPO / "Data" / "pairs"
ML_DATA_DIR = REPO / "ML" / "data"

# Ensure repo root and .venv packages are on sys.path
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
VENV_SITE = REPO / ".venv" / "lib" / f"python{sys.version_info.major}.{sys.version_info.minor}" / "site-packages"
if VENV_SITE.is_dir() and str(VENV_SITE) not in sys.path:
    sys.path.insert(0, str(VENV_SITE))

# Automatically ensure conda environment bins are on PATH if missing
CONDA_ENV_BIN = Path.home() / "miniforge3" / "envs" / "phace-pipeline" / "bin"
if CONDA_ENV_BIN.is_dir() and (not shutil.which("mafft")):
    os.environ["PATH"] = f"{CONDA_ENV_BIN}:{os.environ.get('PATH', '')}"

SUMMARY_RE = re.compile(
    r"Mapped (\d+)/(\d+) MSA positions \(identity ([\d.]+), coverage ([\d.]+)\) to chain '([^']+)'"
)


def find_iqtree_bin(custom_path: str | None = None) -> str:
    """Locate IQ-TREE binary (bundled local or system PATH), resolving wrapper scripts."""
    candidates = []
    if custom_path:
        candidates.append(Path(custom_path))
    if os.environ.get("IQTREE_BIN"):
        candidates.append(Path(os.environ["IQTREE_BIN"]))
    bundled_dir = REPO / "iqtree-3.1.4-Linux" / "bin"
    candidates.extend([
        bundled_dir / "iqtree3_intel",
        bundled_dir / "iqtree3_arm",
        bundled_dir / "iqtree3",
    ])
    for name in ["iqtree3_intel", "iqtree3_arm", "iqtree3", "iqtree2", "iqtree"]:
        found = shutil.which(name)
        if found:
            candidates.append(Path(found))
    for cand in candidates:
        if cand.is_file() and os.access(cand, os.X_OK):
            try:
                content = cand.read_bytes()[:100]
                if content.startswith(b"#!/bin/bash") or content.startswith(b"#!/bin/sh"):
                    import platform
                    arch = platform.machine()
                    target_bin = "iqtree3_arm" if arch == "aarch64" else "iqtree3_intel"
                    underlying = cand.parent / target_bin
                    if underlying.is_file() and os.access(underlying, os.X_OK):
                        return str(underlying.resolve())
            except Exception:
                pass
            return str(cand.resolve())
    raise FileNotFoundError("IQ-TREE executable not found. Ensure iqtree-3.1.4-Linux/bin/iqtree3 exists or set IQTREE_BIN.")


# ==============================================================================
# STAGE 1: ID TO MSA (Homolog Search & Masked Alignment)
# ==============================================================================
def run_id_to_msa(acc: str, msa_dir: Path, threads: int, force: bool = False) -> tuple[Path, Path]:
    """Search homologs, trim to query, infer tree, and mask MSA."""
    msa_dir.mkdir(parents=True, exist_ok=True)
    masked_msa = msa_dir / f"{acc}_MaskedMSA.fasta"
    tree_file = msa_dir / f"{acc}.treefile"

    if masked_msa.exists() and tree_file.exists() and not force:
        print(f"[{acc}] Step 1: Masked MSA and tree already exist. Skipping.")
        return masked_msa, tree_file

    print(f"[{acc}] Step 1: Running homolog search and alignment in {msa_dir}...")
    python_bin = str(CONDA_ENV_BIN / "python") if (CONDA_ENV_BIN / "python").is_file() else sys.executable
    cmd = [
        python_bin,
        str(ID_TO_MSA_SCRIPT),
        acc,
        "--output-dir",
        str(msa_dir),
        "--threads",
        str(threads),
    ]
    subprocess.run(cmd, cwd=REPO, check=True)

    if not (masked_msa.exists() and tree_file.exists()):
        raise RuntimeError(f"Step 1 finished but expected outputs missing: {masked_msa} or {tree_file}")
    return masked_msa, tree_file


# ==============================================================================
# STAGE 2: PHACE COEVOLUTION CALCULATION
# ==============================================================================
def run_phace(
    acc: str,
    masked_msa: Path,
    tree_file: Path,
    phace_dir: Path,
    iqtree_bin: str,
    base_model: str = "LG+R4",
    threads: int = 4,
    force: bool = False,
) -> Path:
    """Execute IQ-TREE ancestral reconstruction and PHACE R algorithms."""
    phace_dir = Path(phace_dir).resolve()
    masked_msa = Path(masked_msa).resolve()
    tree_file = Path(tree_file).resolve()
    phace_dir.mkdir(parents=True, exist_ok=True)
    phace_rdata = phace_dir / f"{acc}_PHACE.RData"

    if phace_rdata.exists() and not force:
        print(f"[{acc}] Step 2: PHACE result already present. Skipping.")
        return phace_rdata

    print(f"[{acc}] Step 2: Running PHACE coevolution calculations...")

    # Subdirectories required by PHACE R codes
    for subdir in ["ToleranceScores", "MSA1", "MSA2", "Part1_AC", "Part1_Gap"]:
        (phace_dir / subdir).mkdir(parents=True, exist_ok=True)

    # Symlink helper R scripts
    for helper in ["position_score.R", "coev_diff_MSA1.R", "coev_diff_MSA2.R"]:
        src = PHACE_CODES_DIR / helper
        dst = phace_dir / helper
        if dst.exists():
            dst.unlink()
        if src.is_file():
            os.symlink(src, dst)

    # Copy MSA and Tree into workdir
    local_msa = phace_dir / f"{acc}_MaskedMSA.fasta"
    local_tree = phace_dir / f"{acc}.treefile"
    if not local_msa.exists() or force:
        shutil.copy2(masked_msa, local_msa)
    if not local_tree.exists() or force:
        shutil.copy2(tree_file, local_tree)

    def exec_cmd(cmd: list[str]):
        res = subprocess.run(cmd, cwd=phace_dir, capture_output=True, text=True)
        if res.returncode != 0:
            err = res.stderr or res.stdout
            raise RuntimeError(f"Command failed ({' '.join(cmd)}):\n{err[-500:]}")

    # 1. Baseline ASR
    base_state = phace_dir / f"{acc}_BASE.state"
    base_tree = phace_dir / f"{acc}_BASE.treefile"
    if not (base_state.exists() and base_tree.exists()) or force:
        print(f"[{acc}] Step 2.1: Running baseline ASR (IQ-TREE)...")
        exec_cmd([
            iqtree_bin, "-redo", "-T", str(threads), "-s", local_msa.name, "-te", local_tree.name,
            "-m", base_model, "-asr", "--prefix", f"{acc}_BASE", "--safe"
        ])
    else:
        print(f"[{acc}] Step 2.1: Baseline ASR already exists. Skipping.")

    # 2. ToleranceScore.R
    tol_file = phace_dir / "ToleranceScores" / f"{acc}.csv"
    if not tol_file.exists() or force:
        print(f"[{acc}] Step 2.2: Computing tolerance scores using {threads} threads...")
        exec_cmd([
            "Rscript", str(PHACE_CODES_DIR / "ToleranceScore.R"),
            acc, local_msa.name, base_tree.name, base_state.name, str(threads)
        ])
    else:
        print(f"[{acc}] Step 2.2: Tolerance scores already exist. Skipping.")

    # 3. MSA1.R and MSA2.R
    msa1_fa = phace_dir / "MSA1" / f"{acc}_MSA1.fasta"
    msa2_fa = phace_dir / "MSA2" / f"{acc}_MSA2.fasta"
    if not (msa1_fa.exists() and msa2_fa.exists()) or force:
        print(f"[{acc}] Step 2.3: Generating MSA1 and MSA2 fasta...")
        exec_cmd(["Rscript", str(PHACE_CODES_DIR / "MSA1.R"), acc])
        exec_cmd(["Rscript", str(PHACE_CODES_DIR / "MSA2.R"), acc])
    else:
        print(f"[{acc}] Step 2.3: MSA1 and MSA2 fasta already exist. Skipping.")

    # 4. IQ-TREE on MSA1 and MSA2
    msa1_state = phace_dir / f"{acc}_MSA1.state"
    msa2_state = phace_dir / f"{acc}_MSA2.state"
    if not msa1_state.exists() or force:
        print(f"[{acc}] Step 2.4a: Running IQ-TREE on MSA1...")
        exec_cmd([
            iqtree_bin, "-redo", "-T", str(threads), "-s", f"MSA1/{acc}_MSA1.fasta",
            "-te", base_tree.name, "-blfix", "-m", str(VALS_MSA1),
            "-asr", "--prefix", f"{acc}_MSA1", "--safe"
        ])
    else:
        print(f"[{acc}] Step 2.4a: MSA1 ASR already exists. Skipping.")

    if not msa2_state.exists() or force:
        print(f"[{acc}] Step 2.4b: Running IQ-TREE on MSA2...")
        exec_cmd([
            iqtree_bin, "-redo", "-T", str(threads), "-s", f"MSA2/{acc}_MSA2.fasta",
            "-te", base_tree.name, "-blfix", "-m", str(VALS_MSA2),
            "-asr", "--prefix", f"{acc}_MSA2", "--safe"
        ])
    else:
        print(f"[{acc}] Step 2.4b: MSA2 ASR already exists. Skipping.")

    # Symlinks for Part1 scripts
    for m in ["MSA1", "MSA2"]:
        src = phace_dir / m / f"{acc}_{m}.fasta"
        dst = phace_dir / f"{acc}_{m}.fasta"
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        if src.is_file():
            os.symlink(src, dst)

    # 5. Part1_MSA1.R and Part1_MSA2.R
    part1_ac = phace_dir / "Part1_AC" / f"{acc}_MSA1.RData"
    part1_gap = phace_dir / "Part1_Gap" / f"{acc}_MSA2.RData"
    if not part1_ac.exists() or force:
        print(f"[{acc}] Step 2.5a: Computing Part1 AC (amino acid substitutions) using {threads} threads...")
        exec_cmd(["Rscript", str(PHACE_CODES_DIR / "Part1_MSA1.R"), acc, str(threads)])
    else:
        print(f"[{acc}] Step 2.5a: Part1 AC already exists. Skipping.")

    if not part1_gap.exists() or force:
        print(f"[{acc}] Step 2.5b: Computing Part1 Gap (insertion/deletion changes) using {threads} threads...")
        exec_cmd(["Rscript", str(PHACE_CODES_DIR / "Part1_MSA2.R"), acc, str(threads)])
    else:
        print(f"[{acc}] Step 2.5b: Part1 Gap already exists. Skipping.")

    # 6. Total Change and PHACE matrix
    total_change = phace_dir / f"{acc}_TotalChange.RData"
    if not total_change.exists() or force:
        print(f"[{acc}] Step 2.6a: Combining change matrices...")
        exec_cmd(["Rscript", str(PHACE_CODES_DIR / "GetTotalChangeMatrix.R"), acc])
    else:
        print(f"[{acc}] Step 2.6a: TotalChange matrix already exists. Skipping.")

    if not phace_rdata.exists() or force:
        print(f"[{acc}] Step 2.6b: Calculating final PHACE coevolution matrix using {threads} threads...")
        exec_cmd(["Rscript", str(PHACE_CODES_DIR / "PHACE.R"), acc, str(threads)])
    else:
        print(f"[{acc}] Step 2.6b: PHACE coevolution matrix already exists. Skipping.")

    if not phace_rdata.exists():
        raise RuntimeError(f"PHACE computation finished but {phace_rdata} was not generated.")
    return phace_rdata


# ==============================================================================
# STAGE 3: SIFTS PDB SELECTION & DISTANCE MAPPING
# ==============================================================================
def get_pdb_candidates(acc: str) -> tuple[list[str], str]:
    """Retrieve candidate PDB IDs from PDBe SIFTS API (fallback: UniProt)."""
    ids: list[str] = []
    source = "SIFTS best_structures"
    try:
        url = f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{acc}"
        req = urllib.request.Request(url, headers={"User-Agent": "PHACE-SIFTS/1.0"})
        with urllib.request.urlopen(req, timeout=30) as response:
            data = json.load(response)
            if acc in data and isinstance(data[acc], list):
                ids = [item["pdb_id"] for item in data[acc] if "pdb_id" in item]
    except Exception:
        pass

    if not ids:
        source = "UniProt PDB cross-references"
        try:
            url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
            req = urllib.request.Request(url, headers={"User-Agent": "PHACE-SIFTS/1.0"})
            with urllib.request.urlopen(req, timeout=40) as response:
                entry = json.load(response)
            ids = [
                ref["id"] for ref in entry.get("uniProtKBCrossReferences", [])
                if ref.get("database") == "PDB"
            ]
        except Exception:
            pass

    cleaned = list(dict.fromkeys(i.strip().upper() for i in ids if i.strip()))
    return cleaned, source


def download_pdb(pdb_id: str, dest: Path) -> Path:
    if not dest.exists():
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        with urllib.request.urlopen(url, timeout=60) as response:
            dest.write_bytes(response.read())
    return dest


def get_resolution(pdb_path: Path) -> float:
    for line in pdb_path.read_text(errors="ignore").splitlines():
        if line.startswith("REMARK   2 RESOLUTION"):
            match = re.search(r"([\d.]+)\s+ANGSTROM", line)
            if match:
                return float(match.group(1))
    return 999.0


def run_structure_selection(acc: str, masked_msa: Path, struct_dir: Path, force: bool = False) -> Path:
    """Download candidate PDBs, map residues with SIFTS, and pick best valid structure."""
    struct_dir.mkdir(parents=True, exist_ok=True)
    final_dist = struct_dir / f"Dist_PDB_{acc}.RData"

    if final_dist.exists() and not force:
        print(f"[{acc}] Step 3: Structural distance file already exists. Skipping.")
        return final_dist

    print(f"[{acc}] Step 3: Finding candidate structures via SIFTS...")
    candidates, source = get_pdb_candidates(acc)
    log = [f"candidates from {source}: {' '.join(candidates) or 'none'}"]

    if not candidates:
        (struct_dir / "structure_choice.txt").write_text("\n".join(log) + "\n")
        raise RuntimeError(f"No PDB cross-references found for {acc}.")

    passed = []
    for pdb_id in candidates:
        pdb_path = struct_dir / f"{pdb_id}.pdb"
        try:
            download_pdb(pdb_id, pdb_path)
        except Exception as e:
            log.append(f"{pdb_id}: download failed ({e})")
            continue

        trial_rdata = struct_dir / f"{pdb_id}_Dist_{acc}.RData"
        proc = subprocess.run(
            ["Rscript", str(COMPUTE_MAPPED_DIST_R), acc, str(masked_msa), str(pdb_path), str(trial_rdata), f"query_{acc}"],
            cwd=REPO, capture_output=True, text=True,
        )

        if proc.returncode != 0:
            lines = [l.strip() for l in (proc.stderr or "").splitlines() if l.strip()]
            reason = " | ".join(lines[-3:]) if lines else "R mapping error"
            log.append(f"{pdb_id}: rejected ({reason})")
            continue

        match = SUMMARY_RE.search((proc.stdout or "") + (proc.stderr or ""))
        if not match:
            log.append(f"{pdb_id}: rejected (no alignment summary)")
            continue

        mapped, total, identity, coverage, chain = match.groups()
        res = get_resolution(pdb_path)
        passed.append({
            "pdb": pdb_id,
            "path": pdb_path,
            "trial": trial_rdata,
            "mapped": int(mapped),
            "total": int(total),
            "identity": float(identity),
            "coverage": float(coverage),
            "chain": chain,
            "resolution": res,
        })
        log.append(f"{pdb_id}: chain {chain}, identity {float(identity):.3f}, coverage {float(coverage):.3f}, resolution {res} A")

    (struct_dir / "structure_choice.txt").write_text("\n".join(log) + "\n")

    if not passed:
        raise RuntimeError(f"No candidate structure passed alignment/geometry checks for {acc}. See structure_choice.txt")

    # Best structure sorted by: coverage (desc), identity (desc), resolution (asc)
    best = max(passed, key=lambda r: (r["coverage"], r["identity"], -r["resolution"]))
    print(f"[{acc}] Best structure: {best['pdb']} (chain {best['chain']}, cov={best['coverage']:.2f}, res={best['resolution']} Å)")

    dest_pdb = struct_dir / f"{best['pdb']}.pdb"
    if best["path"].resolve() != dest_pdb.resolve():
        shutil.copy2(best["path"], dest_pdb)
    shutil.copy2(best["trial"], final_dist)
    return final_dist


# ==============================================================================
# STAGE 4: PAIR TABLE ASSEMBLY
# ==============================================================================
def run_build_pairs(acc: str, phace_rdata: Path, dist_rdata: Path, out_csv: Path) -> Path:
    """Combine PHACE score and distance into final pair CSV table."""
    from distances.build_pairs import build_pair_table
    print(f"[{acc}] Step 4: Assembling pair table...")
    df = build_pair_table(
        protein_id=acc,
        phace_path=phace_rdata,
        dist_path=dist_rdata,
        out_path=out_csv,
    )
    # Also copy to Data/pairs/ and ML/data/
    DATA_PAIRS.mkdir(parents=True, exist_ok=True)
    ML_DATA_DIR.mkdir(parents=True, exist_ok=True)
    data_pairs_dest = DATA_PAIRS / f"{acc}_pairs.csv"
    ml_dest = ML_DATA_DIR / f"{acc}_pairs.csv"
    shutil.copy2(out_csv, data_pairs_dest)
    shutil.copy2(out_csv, ml_dest)
    n_contacts = (df["contact_label"] == 1.0).sum()
    n_noncontacts = (df["contact_label"] == 0.0).sum()
    print(f"[{acc}] Pair table ready: {len(df):,d} pairs ({n_contacts:,d} contacts, {n_noncontacts:,d} non-contacts)")
    print(f"[{acc}] Saved to checkpoints, {data_pairs_dest}, and {ml_dest}")
    return out_csv


# ==============================================================================
# STAGE 5: ZERO-ML PHACE BENCHMARK EVALUATION
# ==============================================================================
def run_phace_evaluation(
    acc: str,
    pair_csv: Path,
    eval_dir: Path,
    exclude_ambiguous: bool = True,
) -> dict[str, object]:
    """Evaluate raw PHACE coevolution scores against structural contacts without training ML models.
    
    Computes both ambiguous-excluded (8-16 A excluded) and all-pairs metrics side-by-side
    with explicitly matched denominators.
    """
    import numpy as np
    import pandas as pd
    from sklearn.metrics import roc_auc_score, average_precision_score

    eval_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n[{acc}] Step 5: Evaluating PHACE coevolution benchmark (Zero-ML)...")

    df = pd.read_csv(pair_csv).dropna(subset=["phace_score", "distance_angstrom"])
    if "sequence_separation" in df.columns:
        df = df[df["sequence_separation"] >= 6].copy()
    else:
        df = df[(df["pos2"] - df["pos1"]).abs() >= 6].copy()

    L = int(max(df["pos1"].max(), df["pos2"].max())) if len(df) > 0 else 0
    k_L10 = max(3, L // 10)
    k_L5 = max(5, L // 5)
    k_L2 = max(10, L // 2)
    k_L = max(10, L)

    sorted_df = df.sort_values("phace_score", ascending=False)
    n_pairs = len(df)
    n_contacts = int((df["distance_angstrom"] <= 8.0).sum())

    # Metric set 1: Ambiguous excluded (8-16 A excluded, <=8 A vs >=16 A)
    df_excl = df[(df["distance_angstrom"] <= 8.0) | (df["distance_angstrom"] >= 16.0)].copy()
    y_excl = (df_excl["distance_angstrom"] <= 8.0).astype(int)
    auc_excl = float(roc_auc_score(y_excl, df_excl["phace_score"])) if len(y_excl.unique()) > 1 else 0.5
    ap_excl = float(average_precision_score(y_excl, df_excl["phace_score"])) if len(y_excl.unique()) > 1 else 0.0

    # Metric set 2: All pairs (<=8 A vs >8 A, including 8-16 A as negative)
    y_all = (df["distance_angstrom"] <= 8.0).astype(int)
    auc_all = float(roc_auc_score(y_all, df["phace_score"])) if len(y_all.unique()) > 1 else 0.5
    ap_all = float(average_precision_score(y_all, df["phace_score"])) if len(y_all.unique()) > 1 else 0.0

    # Sequence Separation baseline: -|pos1 - pos2| (closer in sequence = higher rank)
    seq_sep_col = df["sequence_separation"] if "sequence_separation" in df.columns else (df["pos2"] - df["pos1"]).abs()
    seq_sep_excl = df_excl["sequence_separation"] if "sequence_separation" in df_excl.columns else (df_excl["pos2"] - df_excl["pos1"]).abs()
    seq_score_all = -seq_sep_col.astype(float)
    seq_score_excl = -seq_sep_excl.astype(float)

    seq_auc_excl = float(roc_auc_score(y_excl, seq_score_excl)) if len(y_excl.unique()) > 1 else 0.5
    seq_ap_excl = float(average_precision_score(y_excl, seq_score_excl)) if len(y_excl.unique()) > 1 else 0.0
    seq_auc_all = float(roc_auc_score(y_all, seq_score_all)) if len(y_all.unique()) > 1 else 0.5
    seq_ap_all = float(average_precision_score(y_all, seq_score_all)) if len(y_all.unique()) > 1 else 0.0

    # Top-L/5 precision of sequence separation
    sorted_seq_df = df.assign(_seq_sep=seq_sep_col).sort_values("_seq_sep", ascending=True)
    sub_seq_L5 = sorted_seq_df.head(k_L5)
    seq_p8_L5 = float((sub_seq_L5["distance_angstrom"] <= 8.0).mean() * 100) if len(sub_seq_L5) > 0 else 0.0

    # Spearman rank correlation of PHACE score against sequence separation |pos1 - pos2| and distance
    from scipy.stats import spearmanr
    rho_seq, _ = spearmanr(df["phace_score"], seq_sep_col)
    spearman_score_vs_seq_sep = float(rho_seq) if not np.isnan(rho_seq) else 0.0
    rho_dist, _ = spearmanr(df["phace_score"], df["distance_angstrom"])
    spearman_score_vs_dist = float(rho_dist) if not np.isnan(rho_dist) else 0.0

    def get_prec(k: int):
        sub = sorted_df.head(k)
        if len(sub) == 0:
            return 0.0, 0.0, 0.0
        p8 = float((sub["distance_angstrom"] <= 8.0).mean() * 100)
        p12 = float((sub["distance_angstrom"] < 12.0).mean() * 100)
        med = float(sub["distance_angstrom"].median())
        return round(p8, 1), round(p12, 1), round(med, 2)

    p8_L10, p12_L10, _ = get_prec(k_L10)
    p8_L5, p12_L5, med_L5 = get_prec(k_L5)
    p8_L2, p12_L2, _ = get_prec(k_L2)
    p8_L, p12_L, _ = get_prec(k_L)

    overall_med = round(float(df["distance_angstrom"].median()), 2) if len(df) > 0 else 0.0

    # Hub analysis
    top_l5_df = sorted_df.head(k_L5)
    pos_counts = pd.concat([top_l5_df["pos1"], top_l5_df["pos2"]]).value_counts()
    hubs = [{"pos": int(p), "count": int(c)} for p, c in pos_counts.head(6).items()]

    chosen_auc = auc_excl if exclude_ambiguous else auc_all
    chosen_pairs = len(df_excl) if exclude_ambiguous else n_pairs

    metrics = {
        "protein_id": acc,
        "evaluated_pairs": chosen_pairs,
        "ground_truth_contacts_8A": n_contacts,
        "contact_prevalence_pct": round(n_contacts / chosen_pairs * 100, 2) if chosen_pairs > 0 else 0.0,
        "phace_roc_auc": round(chosen_auc, 4),
        "phace_roc_auc_ambiguous_excluded": round(auc_excl, 4),
        "evaluated_pairs_ambiguous_excluded": len(df_excl),
        "phace_roc_auc_all_pairs": round(auc_all, 4),
        "evaluated_pairs_all_pairs": n_pairs,
        "precision_Top_L10_8A": p8_L10,
        "precision_Top_L10_12A": p12_L10,
        "precision_Top_L5_8A": p8_L5,
        "precision_Top_L5_12A": p12_L5,
        "precision_Top_L2_8A": p8_L2,
        "precision_Top_L2_12A": p12_L2,
        "precision_Top_L_8A": p8_L,
        "precision_Top_L_12A": p12_L,
        "overall_median_distance": overall_med,
        "top_l5_median_distance": med_L5,
        "hubs": hubs,
        "sequence_separation_baseline": {
            "roc_auc_ambiguous_excluded": round(seq_auc_excl, 4),
            "roc_auc_all_pairs": round(seq_auc_all, 4),
            "pr_auc_ambiguous_excluded": round(seq_ap_excl, 4),
            "pr_auc_all_pairs": round(seq_ap_all, 4),
            "precision_Top_L5_8A": round(seq_p8_L5, 1),
        },
        "spearman_score_vs_seq_sep": round(spearman_score_vs_seq_sep, 4),
        "spearman_score_vs_dist": round(spearman_score_vs_dist, 4),
    }

    metrics_json = eval_dir / f"{acc}_metrics.json"
    metrics_json.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    metrics_csv = eval_dir / f"{acc}_metrics.csv"
    with metrics_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["task", "model", "metric", "value"])
        writer.writerow(["contact", "PHACE Raw Score", "roc_auc_ambiguous_excluded", f"{auc_excl:.4f}"])
        writer.writerow(["contact", "PHACE Raw Score", "roc_auc_all_pairs", f"{auc_all:.4f}"])
        writer.writerow(["contact", "PHACE Raw Score", "precision_top_L5_8A", f"{p8_L5}"])
        writer.writerow(["contact", "PHACE Raw Score", "precision_top_L5_12A", f"{p12_L5}"])
        writer.writerow(["contact", "Sequence Separation Baseline", "roc_auc_ambiguous_excluded", f"{seq_auc_excl:.4f}"])
        writer.writerow(["contact", "Sequence Separation Baseline", "roc_auc_all_pairs", f"{seq_auc_all:.4f}"])
        writer.writerow(["contact", "Sequence Separation Baseline", "precision_top_L5_8A", f"{seq_p8_L5:.1f}"])
        writer.writerow(["correlation", "PHACE Raw Score", "spearman_vs_sequence_separation", f"{spearman_score_vs_seq_sep:.4f}"])
        writer.writerow(["correlation", "PHACE Raw Score", "spearman_vs_distance", f"{spearman_score_vs_dist:.4f}"])
        writer.writerow(["distance", "Background", "median_distance_angstrom", f"{overall_med}"])
        writer.writerow(["distance", "PHACE Top-L/5", "median_distance_angstrom", f"{med_L5}"])

    print(f"[{acc}] Benchmark evaluated:")
    print(f"      Ambiguous Excluded (<=8 A vs >=16 A): N={len(df_excl):,d}, AUC={auc_excl:.4f}")
    print(f"      All Pairs (<=8 A vs >8 A):           N={n_pairs:,d}, AUC={auc_all:.4f}")
    print(f"      Top-L/5 Precision (<8 A):             {p8_L5}%")
    print(f"      Seq-Sep Baseline AUC (excl):         {seq_auc_excl:.4f}, Top-L/5: {seq_p8_L5:.1f}%")
    print(f"      Spearman rho(PHACE vs |i-j|):         {spearman_score_vs_seq_sep:.4f}")
    print(f"      Spearman rho(PHACE vs 3D Dist):       {spearman_score_vs_dist:.4f}")
    return metrics


# ==============================================================================
# MAIN PIPELINE ORCHESTRATOR
# ==============================================================================
def process_protein(
    acc: str,
    checkpoints_root: Path,
    threads: int,
    iqtree_bin: str,
    force_search: bool = False,
    force_phace: bool = False,
    force_structure: bool = False,
    skip_visualizer: bool = False,
) -> bool:
    print("\n" + "=" * 70)
    print(f"PROCESSING PROTEIN: {acc}")
    print("=" * 70)

    protein_ckpt_dir = checkpoints_root / acc
    msa_dir = protein_ckpt_dir / "msa"
    phace_dir = protein_ckpt_dir / "phace"
    struct_dir = protein_ckpt_dir / "structure"
    pair_csv = protein_ckpt_dir / f"{acc}_pairs.csv"

    try:
        # Step 1: Upstream ID to MSA
        masked_msa, tree_file = run_id_to_msa(acc, msa_dir, threads=threads, force=force_search)

        # Step 2: PHACE computation
        phace_rdata = run_phace(
            acc, masked_msa, tree_file, phace_dir,
            iqtree_bin=iqtree_bin, threads=threads, force=force_phace
        )

        # Step 3: PDB selection and SIFTS distance mapping
        dist_rdata = run_structure_selection(acc, masked_msa, struct_dir, force=force_structure)

        # Step 4: Assemble pair table
        run_build_pairs(acc, phace_rdata, dist_rdata, pair_csv)

        # Step 5: Zero-ML Evaluation
        eval_dir = protein_ckpt_dir / "eval"
        run_phace_evaluation(acc, pair_csv, eval_dir)

        # Step 6: Update Pipeline Visualizer Studio
        run_workbench_update(acc, skip=skip_visualizer)

        print(f"\n>>> [SUCCESS] {acc} completed end-to-end!")
        print(f"    Checkpoints stored in: {protein_ckpt_dir}")
        print(f"    Train ML: python3 ML/ml.py --data {ML_DATA_DIR / f'{acc}_pairs.csv'}")
        print(f"    Visualizer: file://{(REPO / 'workbench' / 'phace_studio.html').resolve()}")
        return True

    except Exception as e:
        print(f"\n>>> [FAILED] {acc}: {e}", file=sys.stderr)
        return False


# ==============================================================================
# STAGE 6: WORKBENCH PIPELINE VISUALIZER UPDATE
# ==============================================================================
def run_workbench_update(acc: str, skip: bool = False) -> None:
    """Compile manifest for protein and export updated standalone phace_studio.html.

    Ensures that every completed pipeline run automatically appears in the visualizer.
    """
    if skip:
        return
    print(f"\n[{acc}] Step 6: Updating Pipeline Visualizer Studio...")
    try:
        from workbench.adapters.phace_adapter import get_or_build_manifest_dict
        from workbench.app import build_index_html, WORKBENCH_DIR

        # 1. Compile/refresh manifest for this protein
        manifest_dict = get_or_build_manifest_dict(acc, force=True)
        n_steps = len(manifest_dict.get("steps", []))
        print(f"[{acc}] Manifest compiled: workbench/{acc}_manifest.json ({n_steps} steps)")

        # 2. Export updated standalone self-contained dashboard
        studio_path = WORKBENCH_DIR / "phace_studio.html"
        html = build_index_html(inline_standalone=True)
        studio_path.write_text(html, encoding="utf-8")
        print(f"[{acc}] Standalone visualizer updated: {studio_path}")
    except Exception as e:
        print(f"[{acc}] [WARNING] Visualizer update failed: {e}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Run PHACE pipeline end-to-end for one or more UniProt accessions.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("accessions", nargs="*", help="UniProt accession(s), e.g. P06681 Q16663")
    parser.add_argument("--checkpoints-dir", type=Path, default=DATA_CHECKPOINTS, help="Directory for checkpointed intermediate outputs")
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 4, help="CPU threads for IQ-TREE, MAFFT, and PHACE")
    parser.add_argument("--iqtree-bin", type=str, default=None, help="Path to IQ-TREE executable")
    parser.add_argument("--force-search", action="store_true", help="Rerun homolog search even if MSA exists")
    parser.add_argument("--force-phace", action="store_true", help="Rerun PHACE even if result exists")
    parser.add_argument("--force-structure", action="store_true", help="Redo PDB selection and distance mapping")
    parser.add_argument("--skip-visualizer", action="store_true", help="Skip updating workbench visualizer")
    parser.add_argument(
        "--update-visualizer",
        action="store_true",
        help="Compile visualizer manifests and export phace_studio.html for completed runs and exit",
    )

    args = parser.parse_args()

    # Handle update-visualizer standalone mode
    if args.update_visualizer:
        from workbench.adapters.phace_adapter import get_or_build_manifest_dict, list_available_proteins
        from workbench.app import build_index_html, WORKBENCH_DIR

        avail = [p["id"] for p in list_available_proteins()]
        targets = args.accessions if args.accessions else avail
        print(f"Updating visualizer for {len(targets)} protein(s): {', '.join(targets)}")
        for pid in targets:
            try:
                manifest_dict = get_or_build_manifest_dict(pid, force=True)
                print(f"  [OK] workbench/{pid}_manifest.json ({len(manifest_dict.get('steps', []))} steps)")
            except Exception as e:
                print(f"  [ERROR] {pid}: {e}", file=sys.stderr)
        studio_path = WORKBENCH_DIR / "phace_studio.html"
        html = build_index_html(inline_standalone=True)
        studio_path.write_text(html, encoding="utf-8")
        print(f"✅ Standalone studio exported to: {studio_path}")
        return

    if not args.accessions:
        parser.error("UniProt accession(s) required (or pass --update-visualizer)")

    iqtree_bin = find_iqtree_bin(args.iqtree_bin)
    print(f"Using IQ-TREE binary: {iqtree_bin}")

    successes = []
    failures = []
    for acc in args.accessions:
        ok = process_protein(
            acc=acc,
            checkpoints_root=args.checkpoints_dir,
            threads=args.threads,
            iqtree_bin=iqtree_bin,
            force_search=args.force_search,
            force_phace=args.force_phace,
            force_structure=args.force_structure,
            skip_visualizer=args.skip_visualizer,
        )
        if ok:
            successes.append(acc)
        else:
            failures.append(acc)

    print("\n" + "=" * 70)
    print("PIPELINE SUMMARY")
    print("=" * 70)
    print(f"Total processed: {len(args.accessions)}")
    print(f"Successful:      {len(successes)} ({', '.join(successes) or 'none'})")
    if successes and not args.skip_visualizer:
        print(f"Visualizer:      file://{(REPO / 'workbench' / 'phace_studio.html').resolve()}")
        print("Serve live:      python3 workbench/app.py 8080")
    if failures:
        print(f"Failed:          {len(failures)} ({', '.join(failures)})")
        sys.exit(1)


if __name__ == "__main__":
    main()
