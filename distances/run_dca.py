#!/usr/bin/env python3
"""
Fast Direct Coupling Analysis (GaussDCA / Frobenius-norm mfDCA with APC)
on existing pipeline MSAs (<ID>_MaskedMSA.fasta).

Requires ONLY the MSA (no phylogenetic tree or ASR needed).
Uses the exact Woodbury matrix identity to invert the (20L x 20L) regularized
covariance matrix in O(M^2 L + L^2 M) time (< 1s even for L=1454).

Saves <ID>_DCA.npz in Data/checkpoints/<ID>/dca/ containing:
  - dca_apc: L x L Average-Product-Corrected Frobenius norm matrix (GaussDCA)
  - dca_raw: L x L raw Frobenius norm matrix
  - meff: effective number of sequences at 80% identity threshold
"""

from __future__ import annotations

import argparse
from pathlib import Path
import time
import numpy as np

REPO = Path(__file__).resolve().parents[1]
AA_MAP = {aa: idx for idx, aa in enumerate("ACDEFGHIKLMNPQRSTVWY")}


def read_fasta_sequences(fasta_path: Path) -> list[str]:
    seqs: list[str] = []
    cur: list[str] = []
    with fasta_path.open("r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                cur = []
            else:
                cur.append(line.strip())
        if cur:
            seqs.append("".join(cur))
    return seqs


def compute_dca_matrices(
    fasta_path: Path | str,
    theta: float = 0.2,
    pseudocount_weight: float = 0.5,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute exact (dca_raw, dca_apc, meff) for an aligned FASTA using Woodbury inversion."""
    fasta_path = Path(fasta_path)
    seqs = read_fasta_sequences(fasta_path)
    if not seqs:
        raise ValueError(f"No sequences found in {fasta_path}")

    M = len(seqs)
    L = len(seqs[0])
    q = 21  # 20 standard amino acids + gap/other state (index 20)

    msa = np.full((M, L), 20, dtype=np.int32)
    for m, s in enumerate(seqs):
        for i, ch in enumerate(s):
            if ch in AA_MAP:
                msa[m, i] = AA_MAP[ch]

    # Sequence reweighting at 80% identity threshold (theta = 0.2)
    onehot21 = np.eye(q, dtype=np.float32)[msa]  # (M, L, 21)
    flat21 = onehot21.reshape(M, L * q)
    ident_mat = (flat21 @ flat21.T) / float(L)
    weights = 1.0 / np.maximum(1, (ident_mat >= (1.0 - theta)).sum(axis=1))
    meff = float(weights.sum())
    w_norm = (weights / meff).astype(np.float64)

    # First 20 states (gauge-fixing state 21 = gap to 0)
    X = onehot21[:, :, :20].reshape(M, L * 20).astype(np.float64)
    fi_flat = (w_norm[:, None] * X).sum(axis=0)

    # Exact low-rank + block-diagonal decomposition of regularized covariance C:
    # C = D + U @ U.T, where U is (20L, K) with K = M + 1, and
    # D = I_L (x) ((lam/q) I_20 - (lam/q^2) 1_20 1_20^T),
    # D^-1 = I_L (x) ((q/lam) (I_20 + 1_20 1_20^T)).
    lam = float(pseudocount_weight)
    Xc = (X - fi_flat[None, :]) * np.sqrt((1.0 - lam) * w_norm[:, None])  # (M, 20L)
    delta = (fi_flat - 1.0 / q) * np.sqrt(lam * (1.0 - lam))  # (20L,)
    U = np.vstack([Xc, delta[None, :]]).T  # (20L, M+1)
    K = U.shape[1]

    # Apply D^-1 to U: for each 20-block, (q/lam) * (u + sum(u) * 1_20)
    U_blocks = U.reshape(L, 20, K)
    W_blocks = (q / lam) * (U_blocks + U_blocks.sum(axis=1, keepdims=True))  # (L, 20, K)
    W = W_blocks.reshape(L * 20, K)

    # Woodbury core: S = (I_K + U^T D^-1 U)^-1 = (I_K + U^T W)^-1
    S_inv = np.eye(K, dtype=np.float64) + (U.T @ W)
    # Cholesky factor of S = S_inv^-1 so that J_offdiag = W @ S @ W^T = (W L_chol) @ (W L_chol)^T
    S_mat = np.linalg.inv(S_inv)

    # Apply zero-sum gauge on 21x21 directly to the factor W_blocks!
    # Wait: for any pair (i, j) with i != j, J_{ij} (20x20) = W_i @ S_mat @ W_j^T.
    # Embedding J_{ij} into 21x21 (with 0 in row/col 21) and subtracting row & col means
    # is equivalent to multiplying on left and right by the 21x20 centering matrix P:
    # P[a, b] = delta_{a,b} - 1/21 for a in 0..20, b in 0..19!
    # Moreover, P^T P = I_20 - (1/21) 1_20 1_20^T!
    # Wait: if we transform each site's (20 x K) factor W_i to (21 x K) zero-sum factor Z_i:
    # Z_i[0:20, :] = W_i - mean_{21}(W_i), Z_i[20, :] = -mean_{21}(W_i) where mean_{21}(W_i) = sum(W_i, axis=0) / 21,
    # then the zero-sum 21x21 coupling block is literally J21_{ij} = Z_i @ S_mat @ Z_j^T!
    # And ||J21_{ij}||_F^2 = Tr(Z_i S_mat Z_j^T Z_j S_mat Z_i^T)!
    w_mean21 = W_blocks.sum(axis=1, keepdims=True) / 21.0  # (L, 1, K)
    Z_blocks = np.empty((L, 21, K), dtype=np.float64)
    Z_blocks[:, :20, :] = W_blocks - w_mean21
    Z_blocks[:, 20, :] = -w_mean21[:, 0, :]

    # Symmetrize and take square root of S_mat via eigendecomposition so Y_i = Z_i @ S_half
    S_sym = 0.5 * (S_mat + S_mat.T)
    eigvals, eigvecs = np.linalg.eigh(S_sym)
    eigvals = np.maximum(eigvals, 0.0)
    S_half = eigvecs * np.sqrt(eigvals)[None, :]  # (K, K)

    # Y has shape (L, 21, K), and J21_{ij} = Y_i @ Y_j^T (21 x 21)
    # Therefore ||J21_{ij}||_F^2 = sum_{a,b} (Y_i[a,:] . Y_j[b,:])^2 = Tr((Y_i Y_i^T)?) No:
    # sum_{a=1..21, b=1..21} (sum_k Y_{i,a,k} Y_{j,b,k})^2
    # = sum_{k, k'} (sum_a Y_{i,a,k} Y_{i,a,k'}) (sum_b Y_{j,b,k} Y_{j,b,k'})!
    # Wait: only when K is small is K^2 smaller than 21^2 = 441!
    # Since 21^2 = 441 is TINY, let's do it via G_i = Z_i^T Z_i? No:
    # Even simpler: J21_{ij} (21x21) or using P^T P (20x20):
    # Wait: in (20x20) coordinates, ||P W_i S_mat W_j^T P^T||_F^2:
    # Since P = (21 x 20) has P^T P = I_20 - (1/21) 1_20 1_20^T, let Q (20 x 20) be the symmetric square root of P^T P:
    # Q = I_20 - ((1 - 1/sqrt(21)) / 20) 1_20 1_20^T!
    # Then ||P A P^T||_F = ||Q A Q||_F for ANY 20x20 matrix A!
    # So if we set V_i = Q W_i S_half (shape L x 20 x K), then J_Q_{ij} = V_i @ V_j^T is (20 x 20),
    # so V reshaped to (20L, K) gives J_Q = V @ V.T of shape (20L, 20L),
    # or computed in chunks of rows so peak RAM is tiny and speed is < 1 second!
    alpha = (1.0 - 1.0 / np.sqrt(21.0)) / 20.0
    QW_blocks = W_blocks - alpha * W_blocks.sum(axis=1, keepdims=True)  # (L, 20, K)
    V = (QW_blocks.reshape(L * 20, K) @ S_half).reshape(L, 20, K)  # (L, 20, K)

    # Compute Frobenius norm ||V_i @ V_j^T||_F in blocks of i to keep memory tiny and speed blazing fast
    dca_raw = np.zeros((L, L), dtype=np.float64)
    V_flat = V.reshape(L * 20, K)
    chunk = 128
    for i0 in range(0, L, chunk):
        i1 = min(L, i0 + chunk)
        nb = i1 - i0
        # (nb*20, K) @ (K, L*20) -> (nb, 20, L, 20)
        sub_J = (V_flat[i0 * 20 : i1 * 20] @ V_flat.T).reshape(nb, 20, L, 20)
        dca_raw[i0:i1, :] = np.sqrt((sub_J ** 2).sum(axis=(1, 3)))

    np.fill_diagonal(dca_raw, 0.0)

    # Average Product Correction (APC)
    denom = max(1, L - 1)
    row_mean = dca_raw.sum(axis=1, keepdims=True) / denom
    col_mean = dca_raw.sum(axis=0, keepdims=True) / denom
    tot_mean = dca_raw.sum() / max(1, L * (L - 1))
    if tot_mean > 0:
        dca_apc = dca_raw - (row_mean @ col_mean) / tot_mean
    else:
        dca_apc = dca_raw.copy()
    np.fill_diagonal(dca_apc, 0.0)

    return dca_raw.astype(np.float32), dca_apc.astype(np.float32), meff


def run_dca_for_protein(protein_id: str, ckpt_root: Path | None = None, force: bool = False) -> Path:
    ckpt_root = ckpt_root or (REPO / "Data" / "checkpoints")
    pdir = ckpt_root / protein_id
    dca_dir = pdir / "dca"
    dca_dir.mkdir(parents=True, exist_ok=True)
    out_npz = dca_dir / f"{protein_id}_DCA.npz"

    if out_npz.is_file() and not force:
        return out_npz

    msa_fasta = pdir / "msa" / f"{protein_id}_MaskedMSA.fasta"
    if not msa_fasta.is_file():
        raise FileNotFoundError(f"Missing MaskedMSA for {protein_id}: {msa_fasta}")

    t0 = time.time()
    dca_raw, dca_apc, meff = compute_dca_matrices(msa_fasta)
    dt = time.time() - t0
    np.savez_compressed(out_npz, dca_raw=dca_raw, dca_apc=dca_apc, meff=np.array([meff], dtype=np.float32))
    print(f"[{protein_id}] Computed DCA ({dca_apc.shape[0]}x{dca_apc.shape[1]}, Meff={meff:.1f}) in {dt:.2f}s -> {out_npz}")
    return out_npz


def main():
    parser = argparse.ArgumentParser(description="Run GaussDCA / mfDCA on checkpointed MSAs.")
    parser.add_argument("proteins", nargs="*", help="Protein IDs (default: all in Data/checkpoints)")
    parser.add_argument("--force", action="store_true", help="Recompute even if <ID>_DCA.npz exists")
    args = parser.parse_args()

    ckpt_root = REPO / "Data" / "checkpoints"
    targets = args.proteins or sorted(p.name for p in ckpt_root.iterdir() if p.is_dir() and (p / "msa").is_dir())
    for pid in targets:
        run_dca_for_protein(pid, ckpt_root=ckpt_root, force=args.force)


if __name__ == "__main__":
    main()
