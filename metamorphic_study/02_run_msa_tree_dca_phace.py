#!/usr/bin/env python3
"""
Step 2 of Metamorphic Study:
For all 6 verified metamorphic targets (KaiB, RfaH, XCL1, Mad2, CLIC1, Selecase):
  Phase A (fast, ~3-5 min total):
    - ColabFold MMseqs2 homolog search (--min-identity 0.20, --min-coverage 0.70, --max-homologs 1200, cluster-diverse)
      (lower identity threshold preserves distant alternative-fold clades like NusG for RfaH & Trx-KaiB for KaiB!)
    - MAFFT alignment + query-anchored trimming + IQ-TREE midpoint-rooted phylogenetic tree + MaskedMSA
    - Global GaussDCA (APC) via repo's exact distances/run_dca.py
  Phase B (~5-15 min total):
    - Full PHACE (IQ-TREE ASR + ToleranceScore + MSA1/MSA2 + PHACE.R) via repo's exact run_pipeline.run_phace()
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path("/home/ramin/PHACE")
STUDY_DIR = REPO / "metamorphic_study"

# Ensure phace-pipeline conda bin (mafft, Rscript with bio3d/tidytree/Peptides) is first on PATH
CONDA_BIN = Path.home() / "miniforge3" / "envs" / "phace-pipeline" / "bin"
if CONDA_BIN.is_dir():
    os.environ["PATH"] = f"{CONDA_BIN}:{os.environ.get('PATH', '')}"

sys.path.insert(0, str(REPO))
from distances.run_dca import compute_dca_matrices
from run_pipeline import find_iqtree_bin, run_phace


def run_phase_a_one(name: str, acc: str, threads: int = 6) -> tuple[Path, Path]:
    tdir = STUDY_DIR / f"{name}_{acc}"
    msa_dir = tdir / "msa"
    dca_dir = tdir / "dca"
    msa_dir.mkdir(parents=True, exist_ok=True)
    dca_dir.mkdir(parents=True, exist_ok=True)

    # Copy our verified query FASTA (e.g. mature XCL1 without signal peptide) so expanded_homolog_search uses it!
    src_q = tdir / f"{acc}_query.fasta"
    dst_q = msa_dir / f"{acc}_query.fasta"
    if not dst_q.exists():
        shutil.copy2(src_q, dst_q)

    masked_msa = msa_dir / f"{acc}_MaskedMSA.fasta"
    tree_file = msa_dir / f"{acc}.treefile"

    if not (masked_msa.exists() and tree_file.exists()):
        t0 = time.time()
        print(f"\n[{name} {acc}] Phase A1: ColabFold search + MAFFT + IQ-TREE (min_id=0.20, min_cov=0.70, max_hom=1200)...", flush=True)
        py_bin = str(CONDA_BIN / "python") if (CONDA_BIN / "python").is_file() else sys.executable
        cmd = [
            py_bin,
            str(REPO / "ID_to_MSA" / "expanded_homolog_search.py"),
            acc,
            "--output-dir", str(msa_dir),
            "--threads", str(threads),
            "--min-identity", "0.20",
            "--min-coverage", "0.70",
            "--max-homologs", "1200",
            "--cap-strategy", "cluster",
            "--cluster-id", "0.65",
            "--max-pairwise-id", "0.90",
        ]
        # Retry up to 2 times on transient ColabFold timeouts
        for attempt in range(1, 4):
            res = subprocess.run(cmd, cwd=REPO, text=True)
            if res.returncode == 0 and masked_msa.exists() and tree_file.exists():
                break
            print(f"[{name} {acc}] Attempt {attempt} failed (rc={res.returncode}); retrying in 20s...", flush=True)
            time.sleep(20)
        if not (masked_msa.exists() and tree_file.exists()):
            raise RuntimeError(f"Phase A1 failed for {name} {acc}")
        print(f"[{name} {acc}] Phase A1 done in {time.time() - t0:.1f}s", flush=True)
    else:
        print(f"[{name} {acc}] Phase A1 already exists, skipping.", flush=True)

    # Global GaussDCA on MaskedMSA (and also on trimmed unmasked MSA for comparison!)
    dca_out = dca_dir / f"{acc}_DCA.npz"
    if not dca_out.exists():
        t0 = time.time()
        dca_raw, dca_apc, meff = compute_dca_matrices(masked_msa)
        np.savez_compressed(dca_out, dca_apc=dca_apc.astype(np.float32), dca_raw=dca_raw.astype(np.float32), meff=np.array([meff]))
        print(f"[{name} {acc}] Global GaussDCA done in {time.time() - t0:.1f}s | Meff={meff:.1f}", flush=True)
    else:
        meff = float(np.load(dca_out)["meff"][0])
        print(f"[{name} {acc}] Global GaussDCA exists | Meff={meff:.1f}", flush=True)

    return masked_msa, tree_file


def main() -> None:
    manifest = pd.read_csv(STUDY_DIR / "metamorphic_manifest.csv")
    iqtree_bin = find_iqtree_bin()
    print(f"IQ-TREE binary: {iqtree_bin}", flush=True)

    # Phase A for ALL 6 targets first (fast -> gets MSAs, Trees, and GaussDCA ready immediately)
    ready = []
    for r in manifest.itertuples(index=False):
        try:
            msa, tree = run_phase_a_one(r.name, r.accession, threads=6)
            ready.append((r.name, r.accession, msa, tree))
        except Exception as exc:
            print(f"[ERROR Phase A] {r.name} {r.accession}: {exc}", flush=True)

    print(f"\n=== Phase A complete for {len(ready)}/{len(manifest)} targets. Starting Phase B (PHACE)... ===", flush=True)

    # Phase B: PHACE for all ready targets
    for name, acc, msa, tree in ready:
        phace_dir = STUDY_DIR / f"{name}_{acc}" / "phace"
        t0 = time.time()
        try:
            run_phace(acc, msa, tree, phace_dir, iqtree_bin, base_model="LG+R4", threads=6, force=False)
            print(f"[{name} {acc}] Phase B (PHACE) done in {time.time() - t0:.1f}s", flush=True)
        except Exception as exc:
            print(f"[ERROR Phase B] {name} {acc}: {exc}", flush=True)

    print("\n[ALL DONE] Metamorphic MSA + Tree + GaussDCA + PHACE pipeline finished!", flush=True)


if __name__ == "__main__":
    main()
