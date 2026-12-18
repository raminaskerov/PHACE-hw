#!/usr/bin/env python3
"""
Step 1 of Metamorphic Study:
Fetch UniProt sequences and BOTH experimental PDB structures (State A & State B)
for 6 canonical fold-switching proteins, map residues cleanly to the query sequence,
verify consecutive Cbeta/Calpha neighbor geometry (3.0-7.0 A), and count exact
Shared, State-A-only, and State-B-only contacts (|i-j| >= 6).
"""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
import sys

sys.path.insert(0, "/home/ramin/.gemini/antigravity-cli/brain/2c49f200-3f80-40ad-a94a-4015a0101abd/scratch")
from eval_interchain_offline import (
    AA3, parse_pdb_model1_and_remark350, deduplicate_instances, compute_min_interchain_dist
)

STUDY_DIR = Path("/home/ramin/PHACE/metamorphic_study")
STUDY_DIR.mkdir(parents=True, exist_ok=True)

# 6 canonical metamorphic proteins from AF-Cluster (Wayment-Steele et al. Nature 2023) & Porter/Looger
TARGETS = [
    {
        "name": "KaiB",
        "accession": "Q79V61",
        "state_a": ("2QKE", "Ground-tetramer"),
        "state_b": ("5JYT", "Fold-switched-Trx"),
        "trim_signal": 0,  # full sequence
    },
    {
        "name": "RfaH",
        "accession": "P0AFW0",
        "state_a": ("2OUG", "Autoinhibited-alphaCTD"),
        "state_b": ("6C6S", "Active-betaCTD"),  # full-length active RfaH (fallback 2LCL for CTD)
        "state_b_alt": ("2LCL", "Isolated-betaCTD"),
        "trim_signal": 0,
    },
    {
        "name": "XCL1",
        "accession": "P47992",
        "state_a": ("1J8I", "Chemokine-monomer"),
        "state_b": ("2JP1", "BetaSheet-dimer"),
        "trim_signal": 21,  # mature human XCL1 starts at residue 22 (V22..G114 = 93 aa)
    },
    {
        "name": "Mad2",
        "accession": "Q13257",
        "state_a": ("1DUJ", "Open-Mad2"),
        "state_b": ("2V64", "Closed-Mad2"),
        "trim_signal": 0,
    },
    {
        "name": "CLIC1",
        "accession": "O00299",
        "state_a": ("1K0M", "Reduced-monomer"),
        "state_b": ("1RK4", "Oxidized-dimer"),
        "trim_signal": 0,
    },
    {
        "name": "Selecase",
        "accession": "Q58610",
        "state_a": ("4QHF", "Active-monomer"),
        "state_b": ("4QHH", "Inhibited-tetramer"),
        "trim_signal": 0,
    },
]


def download_if_missing(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists() or dest.stat().st_size < 50:
        req = urllib.request.Request(url, headers={"User-Agent": "PHACE-metamorphic/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            dest.write_bytes(resp.read())
    return dest


def fetch_uniprot_seq(acc: str, dest: Path) -> str:
    download_if_missing(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", dest)
    lines = [l.strip() for l in dest.read_text().splitlines() if l.strip() and not l.startswith(">")]
    return "".join(lines).upper()


def smith_waterman(query: str, subject: str, match=3, mismatch=-2, gap=-4):
    """Exact local sequence alignment returning aligned (q_idx_list, s_idx_list, identity, coverage)."""
    nq, ns = len(query), len(subject)
    H = np.zeros((nq + 1, ns + 1), dtype=np.int32)
    T = np.zeros((nq + 1, ns + 1), dtype=np.int8)
    for i in range(1, nq + 1):
        qi = query[i - 1]
        for j in range(1, ns + 1):
            sc = match if qi == subject[j - 1] else mismatch
            d = H[i - 1, j - 1] + sc
            u = H[i - 1, j] + gap
            l = H[i, j - 1] + gap
            best = max(0, d, u, l)
            H[i, j] = best
            if best == 0:
                T[i, j] = 0
            elif best == d:
                T[i, j] = 1
            elif best == u:
                T[i, j] = 2
            else:
                T[i, j] = 3
    i, j = np.unravel_index(np.argmax(H), H.shape)
    best_score = int(H[i, j])
    qi_list, si_list = [], []
    while i > 0 and j > 0 and T[i, j] != 0:
        if T[i, j] == 1:
            qi_list.append(i - 1)
            si_list.append(j - 1)
            i -= 1
            j -= 1
        elif T[i, j] == 2:
            i -= 1
        else:
            j -= 1
    qi_list.reverse()
    si_list.reverse()
    n_aln = len(qi_list)
    n_id = sum(query[a] == subject[b] for a, b in zip(qi_list, si_list))
    return qi_list, si_list, (n_id / max(1, n_aln)), (n_aln / max(1, nq)), best_score


def map_pdb_to_query(pdb_path: Path, query: str):
    """
    Find best-matching chain in PDB, align to query sequence, extract Cbeta (Calpha for Gly)
    coordinates for intra-chain AND biological-assembly inter-chain distances (REMARK 350).
    """
    L = len(query)
    assemblies, chain_atoms, meta = parse_pdb_model1_and_remark350(pdb_path)

    best = None
    for ch, rdict in chain_atoms.items():
        # Preserve PDB order of residues
        keys = list(rdict.keys())
        seq = "".join(rdict[k]["aa"] for k in keys)
        if len(seq) < 25:
            continue
        qi, si, ident, cov, score = smith_waterman(query, seq)
        if best is None or score > best["score"]:
            best = {
                "chain": ch, "keys": keys, "seq": seq,
                "qi": qi, "si": si, "ident": ident, "cov": cov, "score": score
            }

    if best is None:
        raise RuntimeError(f"No matching protein chain in {pdb_path}")

    def extract_chain_coords(ch_id: str, ref_best: dict) -> tuple[np.ndarray, int, float]:
        rdict = chain_atoms[ch_id]
        keys = list(rdict.keys())
        seq = "".join(rdict[k]["aa"] for k in keys)
        qi, si, ident, cov, _ = smith_waterman(query, seq)
        coords = np.full((L, 3), np.nan, dtype=np.float64)
        n_m = 0
        for q_pos, s_pos in zip(qi, si):
            entry = rdict[keys[s_pos]]
            atom = "CA" if entry["aa"] == "G" else "CB"
            xyz = entry.get(atom)
            if xyz is None and entry["aa"] == "G":
                xyz = entry.get("CA")
            if xyz is not None:
                coords[q_pos] = xyz
                n_m += 1
        return coords, n_m, ident

    chosen_ch = best["chain"]
    coords_0, n_mapped, ident_0 = extract_chain_coords(chosen_ch, best)
    d_intra = cdist(coords_0, coords_0)

    # Check consecutive neighbor geometry (3.0-7.0 A) on mapped consecutive query residues
    bad_nb = 0
    tot_nb = 0
    for i in range(L - 1):
        if np.isfinite(d_intra[i, i + 1]):
            tot_nb += 1
            if d_intra[i, i + 1] < 3.0 or d_intra[i, i + 1] > 7.0:
                bad_nb += 1

    # Reconstruct biological assembly inter-chain distances (REMARK 350)
    au_homo = {chosen_ch: coords_0}
    for ch in chain_atoms:
        if ch == chosen_ch:
            continue
        ca, nm, idn = extract_chain_coords(ch, best)
        if nm >= max(20, int(0.60 * n_mapped)) and idn >= 0.80:
            au_homo[ch] = ca

    target_asm = None
    for a in assemblies:
        if chosen_ch in [c for chs, _ in a["blocks"] for c in chs]:
            target_asm = a
            break

    bio_inst = []
    if target_asm is not None:
        for chs, mats in target_asm["blocks"]:
            ops = list(mats.items()) if mats else [(1, np.hstack([np.eye(3), np.zeros((3, 1))]))]
            for ch in chs:
                if ch in au_homo:
                    for op_id, mat in ops:
                        bio_inst.append((f"{ch}_{op_id}", au_homo[ch] @ mat[:, :3].T + mat[:, 3][None, :]))
    bio_inst = deduplicate_instances(bio_inst)
    if len(bio_inst) >= 2:
        d_inter = compute_min_interchain_dist([x for _, x in bio_inst], L)
    else:
        d_inter = np.full((L, L), np.inf, dtype=np.float64)

    return {
        "chain": chosen_ch,
        "n_mapped": n_mapped,
        "ident": round(ident_0, 3),
        "cov": round(n_mapped / L, 3),
        "bad_nb": bad_nb,
        "tot_nb": tot_nb,
        "n_bio_copies": max(1, len(bio_inst)),
        "d_intra": d_intra,
        "d_inter": d_inter,
        "d_any": np.minimum(d_intra, d_inter),
        "title": meta["title"][:80],
    }


def main() -> None:
    manifest = []
    for t in TARGETS:
        name = t["name"]
        acc = t["accession"]
        tdir = STUDY_DIR / f"{name}_{acc}"
        sdir = tdir / "structures"
        sdir.mkdir(parents=True, exist_ok=True)

        full_seq = fetch_uniprot_seq(acc, tdir / f"{acc}_uniprot_full.fasta")
        qseq = full_seq[t["trim_signal"]:]
        L = len(qseq)
        (tdir / f"{acc}_query.fasta").write_text(f">query_{acc}\n{qseq}\n", encoding="utf-8")

        pdb_a, desc_a = t["state_a"]
        pdb_b, desc_b = t["state_b"]
        pa = download_if_missing(f"https://files.rcsb.org/download/{pdb_a}.pdb", sdir / f"{pdb_a}.pdb")
        pb = download_if_missing(f"https://files.rcsb.org/download/{pdb_b}.pdb", sdir / f"{pdb_b}.pdb")

        ra = map_pdb_to_query(pa, qseq)
        rb = map_pdb_to_query(pb, qseq)

        # If State B has an alt PDB (e.g. RfaH 2LCL vs 6C6S), check coverage and pick better or report both
        if "state_b_alt" in t:
            pdb_b2, desc_b2 = t["state_b_alt"]
            pb2 = download_if_missing(f"https://files.rcsb.org/download/{pdb_b2}.pdb", sdir / f"{pdb_b2}.pdb")
            rb2 = map_pdb_to_query(pb2, qseq)
            print(f"  [{name} State B check] {pdb_b}: mapped={rb['n_mapped']}/{L} id={rb['ident']} | {pdb_b2}: mapped={rb2['n_mapped']}/{L} id={rb2['ident']}")
            # Prefer full-length 6C6S if it covers >= 100 residues cleanly, else 2LCL
            if rb["n_mapped"] < rb2["n_mapped"]:
                pdb_b, desc_b, rb = pdb_b2, desc_b2, rb2

        # Compute upper-triangle pair masks (sep >= 6) where BOTH State A and State B are resolved!
        ii, jj = np.triu_indices(L, k=6)
        da = ra["d_intra"][ii, jj]
        db = rb["d_intra"][ii, jj]
        da_any = ra["d_any"][ii, jj]
        db_any = rb["d_any"][ii, jj]

        both_ok = np.isfinite(da) & np.isfinite(db)
        n_both = int(both_ok.sum())
        # Strict intra-chain fold-switching contacts:
        n_shared = int((both_ok & (da <= 8.0) & (db <= 8.0)).sum())
        n_a_only = int((both_ok & (da <= 8.0) & (db >= 12.0)).sum())
        n_b_only = int((both_ok & (db <= 8.0) & (da >= 12.0)).sum())
        # Including oligomer inter-chain contacts (important for XCL1 2JP1 & CLIC1 1RK4 & MinE 2KXO!):
        n_a_only_any = int((both_ok & (da_any <= 8.0) & (db_any >= 12.0)).sum())
        n_b_only_any = int((both_ok & (db_any <= 8.0) & (da_any >= 12.0)).sum())

        np.savez_compressed(
            tdir / f"{acc}_dual_distances.npz",
            d_intra_a=ra["d_intra"], d_inter_a=ra["d_inter"], d_any_a=ra["d_any"],
            d_intra_b=rb["d_intra"], d_inter_b=rb["d_inter"], d_any_b=rb["d_any"],
        )

        rec = {
            "name": name, "accession": acc, "L": L,
            "pdb_a": pdb_a, "desc_a": desc_a, "ch_a": ra["chain"], "cov_a": ra["cov"], "id_a": ra["ident"], "cop_a": ra["n_bio_copies"], "badnb_a": ra["bad_nb"],
            "pdb_b": pdb_b, "desc_b": desc_b, "ch_b": rb["chain"], "cov_b": rb["cov"], "id_b": rb["ident"], "cop_b": rb["n_bio_copies"], "badnb_b": rb["bad_nb"],
            "n_shared": n_shared,
            "n_a_only_intra": n_a_only, "n_b_only_intra": n_b_only,
            "n_a_only_any": n_a_only_any, "n_b_only_any": n_b_only_any,
        }
        manifest.append(rec)
        print(
            f"[{name:<5} {acc} L={L:3d}] A={pdb_a}({ra['chain']}, cov={ra['cov']:.2f}, id={ra['ident']:.2f}, {ra['n_bio_copies']}mer, badnb={ra['bad_nb']}) "
            f"| B={pdb_b}({rb['chain']}, cov={rb['cov']:.2f}, id={rb['ident']:.2f}, {rb['n_bio_copies']}mer, badnb={rb['bad_nb']}) "
            f"| Shared={n_shared:3d} | A-only={n_a_only:3d}(any:{n_a_only_any:3d}) | B-only={n_b_only:3d}(any:{n_b_only_any:3d})"
        )

    pd.DataFrame(manifest).to_csv(STUDY_DIR / "metamorphic_manifest.csv", index=False)
    print(f"\nSaved -> {STUDY_DIR / 'metamorphic_manifest.csv'}")


if __name__ == "__main__":
    main()
