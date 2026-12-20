#!/usr/bin/env python3
"""
Assemble pair tables from PHACE scores and structural distances.

Usage:
    python3 distances/build_pairs.py --protein <ID> --phace <path_to_PHACE.RData> --dist <path_to_Dist.RData> --out <output.csv>
"""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr


def build_pair_table(
    protein_id: str,
    phace_path: Path | str,
    dist_path: Path | str,
    out_path: Path | str,
    min_separation: int = 6,
    contact_cutoff: float = 8.0,
    noncontact_cutoff: float = 16.0,
) -> pd.DataFrame:
    """Load PHACE and distance RData, merge residue pairs, filter, and write pair CSV."""
    phace_path = Path(phace_path)
    dist_path = Path(dist_path)
    out_path = Path(out_path)

    if not phace_path.is_file():
        raise FileNotFoundError(f"PHACE result not found: {phace_path}")
    if not dist_path.is_file():
        raise FileNotFoundError(f"Distance file not found: {dist_path}")

    # 1. Load PHACE matrix
    phace_objs = pyreadr.read_r(str(phace_path))
    if "mat" not in phace_objs:
        raise KeyError(f"Expected 'mat' dataframe in {phace_path}")
    mat = phace_objs["mat"]
    required_phace = {"Pos1", "Pos2", "PHACE_Score"}
    if not required_phace.issubset(mat.columns):
        raise ValueError(f"{phace_path} missing columns: {required_phace - set(mat.columns)}")

    # Canonicalize residue pair: pos1 <= pos2
    p1 = mat["Pos1"].to_numpy().astype(int)
    p2 = mat["Pos2"].to_numpy().astype(int)
    mat_clean = pd.DataFrame({
        "pos1": np.minimum(p1, p2),
        "pos2": np.maximum(p1, p2),
        "phace_score": mat["PHACE_Score"].to_numpy().astype(float),
    }).drop_duplicates(subset=["pos1", "pos2"]).dropna()

    # 2. Load Distance matrix
    dist_objs = pyreadr.read_r(str(dist_path))
    if "dist" not in dist_objs:
        raise KeyError(f"Expected 'dist' dataframe in {dist_path}")
    dist = dist_objs["dist"]
    if dist.shape[1] < 3:
        raise ValueError(f"{dist_path} needs at least 3 columns: Pos1, Pos2, Distance")

    dp1 = pd.to_numeric(dist.iloc[:, 0], errors="coerce")
    dp2 = pd.to_numeric(dist.iloc[:, 1], errors="coerce")
    dval = pd.to_numeric(dist.iloc[:, 2], errors="coerce")

    dist_raw = pd.DataFrame({
        "pos1": dp1,
        "pos2": dp2,
        "distance_angstrom": dval,
    }).dropna()
    p1_d = dist_raw["pos1"].to_numpy(dtype=int)
    p2_d = dist_raw["pos2"].to_numpy(dtype=int)
    dist_clean = pd.DataFrame({
        "pos1": np.minimum(p1_d, p2_d),
        "pos2": np.maximum(p1_d, p2_d),
        "distance_angstrom": dist_raw["distance_angstrom"].to_numpy(dtype=float),
    }).drop_duplicates(subset=["pos1", "pos2"])

    # 3. Merge on residue coordinates (pos1, pos2)
    merged = pd.merge(mat_clean, dist_clean, on=["pos1", "pos2"], how="inner")
    merged.insert(0, "protein_id", protein_id)

    # 4. Filter by sequence separation
    merged["sequence_separation"] = (merged["pos2"] - merged["pos1"]).abs()
    merged = merged[merged["sequence_separation"] >= min_separation].copy()

    # 5. Assign binary contact label: 1 (<=8 A), 0 (>=16 A), NaN (8-16 A)
    d = merged["distance_angstrom"].to_numpy()
    labels = np.where(d <= contact_cutoff, 1.0, np.where(d >= noncontact_cutoff, 0.0, np.nan))
    merged["contact_label"] = labels

    out_path.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(out_path, index=False)
    return merged


def main():
    parser = argparse.ArgumentParser(description="Build pair table from PHACE and distance RData.")
    parser.add_argument("--protein", required=True, help="Protein UniProt accession")
    parser.add_argument("--phace", required=True, type=Path, help="Path to <ID>_PHACE.RData")
    parser.add_argument("--dist", required=True, type=Path, help="Path to Dist_PDB_<ID>.RData")
    parser.add_argument("--out", required=True, type=Path, help="Path to output pair CSV")
    parser.add_argument("--min-separation", type=int, default=6, help="Minimum sequence separation")
    parser.add_argument("--contact-cutoff", type=float, default=8.0, help="Contact distance cutoff (Angstroms)")
    parser.add_argument("--noncontact-cutoff", type=float, default=16.0, help="Non-contact distance cutoff (Angstroms)")

    args = parser.parse_args()
    df = build_pair_table(
        protein_id=args.protein,
        phace_path=args.phace,
        dist_path=args.dist,
        out_path=args.out,
        min_separation=args.min_separation,
        contact_cutoff=args.contact_cutoff,
        noncontact_cutoff=args.noncontact_cutoff,
    )
    print(f"Created pair table for {args.protein}: {len(df):,d} pairs -> {args.out}")


if __name__ == "__main__":
    main()
