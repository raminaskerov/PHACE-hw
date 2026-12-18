"""Stage 1 Engine Simulator: Homolog Selection Thresholds -> MAFFT & Masking -> Phylogenetic Tree.

This module is intentionally self-contained, transparent, and free of hidden heuristics.
Every metric has an explicit mathematical definition so you can inspect:
1. How (min_coverage, min_identity, max_identity) filter the cached ColabFold hit pool.
2. How the resulting homolog set changes MAFFT alignment columns and MSA_Masking.R behavior
   (separating composition changes from MAFFT re-alignment shifts on shared sequences).
3. How the alignment and taxon set change the phylogenetic tree topology (exact bipartition
   Robinson-Foulds distance on shared sequences, plus internal branch split preservation)
   and branch lengths.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import time
from typing import Any

REPO = Path(__file__).resolve().parents[1]
CHECKPOINTS_DIR = REPO / "Data" / "checkpoints"
SEARCH_SCRIPT = REPO / "ID_to_MSA" / "expanded_homolog_search.py"

CONDA_ENV_BIN = Path.home() / "miniforge3" / "envs" / "phace-pipeline" / "bin"
CONDA_PYTHON = CONDA_ENV_BIN / "python"
if CONDA_ENV_BIN.is_dir() and (not shutil.which("mafft")):
    os.environ["PATH"] = f"{CONDA_ENV_BIN}:{os.environ.get('PATH', '')}"

STANDARD_AAS = "ACDEFGHIKLMNPQRSTVWY"

# In-memory cache for parsed hit pools per accession
_HIT_POOL_CACHE: dict[str, dict[str, Any]] = {}

_RE_NON_UPPER = re.compile(r"[^A-Z]")
_RE_NON_UPPER_OR_GAP = re.compile(r"[^A-Z\-]")


def _a3m_clean(a3m_seq: str) -> str:
    """Uppercase residues only (unaligned sequence). Regex fast path; exact fallback for non-ASCII."""
    if a3m_seq.isascii():
        return _RE_NON_UPPER.sub("", a3m_seq)
    return "".join(c for c in a3m_seq if c.isupper() and c.isalpha())


def _a3m_profile(a3m_seq: str) -> str:
    """Query-aligned profile: uppercase residues + '-' (drops lowercase insertions and '.')."""
    if a3m_seq.isascii():
        return _RE_NON_UPPER_OR_GAP.sub("", a3m_seq)
    return "".join(c for c in a3m_seq if (c.isupper() or c == "-") and c != ".")


def parse_fasta_dict(path: Path) -> list[tuple[str, str]]:
    """Read a FASTA file into an ordered list of (id, sequence)."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    seq_parts: list[str] = []
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq_parts)))
            header = line[1:].split()[0]
            seq_parts = []
        else:
            seq_parts.append(line)
    if header is not None:
        records.append((header, "".join(seq_parts)))
    return records


def get_query_sequence(accession: str) -> str:
    """Read the query sequence for an accession from its checkpoint."""
    q_path = CHECKPOINTS_DIR / accession / "msa" / f"{accession}_query.fasta"
    if not q_path.is_file():
        raise FileNotFoundError(f"Query FASTA not found: {q_path}")
    recs = parse_fasta_dict(q_path)
    if not recs:
        raise ValueError(f"Empty query FASTA: {q_path}")
    return recs[0][1].upper()


def list_proteins() -> list[dict[str, Any]]:
    """List all proteins in Data/checkpoints/ that have Stage 1 archives ready for simulation."""
    proteins: list[dict[str, Any]] = []
    if not CHECKPOINTS_DIR.is_dir():
        return proteins

    for pdir in sorted(CHECKPOINTS_DIR.iterdir()):
        if not pdir.is_dir():
            continue
        acc = pdir.name
        msa_dir = pdir / "msa"
        q_fasta = msa_dir / f"{acc}_query.fasta"
        archive = msa_dir / f"{acc}_colabfold_env_search.tar.gz"
        audit_tsv = msa_dir / f"{acc}_hit_audit.tsv"
        if not q_fasta.is_file() or not (archive.is_file() or audit_tsv.is_file()):
            continue

        q_seq = get_query_sequence(acc)
        sel_tsv = msa_dir / f"{acc}_selected_hits.tsv"
        n_selected = 0
        if sel_tsv.is_file():
            with sel_tsv.open("r", encoding="utf-8") as f:
                n_selected = max(0, sum(1 for _ in f) - 1)

        sim_runs_dir = pdir / "sim_runs"
        n_runs = 1  # baseline
        if sim_runs_dir.is_dir():
            n_runs += sum(
                1 for d in sim_runs_dir.iterdir()
                if d.is_dir() and (d / f"{acc}_MaskedMSA.fasta").is_file()
            )

        proteins.append({
            "accession": acc,
            "query_length": len(q_seq),
            "baseline_homologs": n_selected,
            "run_count": n_runs,
        })
    return proteins


def load_hit_pool(accession: str) -> dict[str, Any]:
    """Load all raw MMseqs2/ColabFold hits for an accession (cached in memory, invalidated on audit mtime change)."""
    msa_dir = CHECKPOINTS_DIR / accession / "msa"
    audit_tsv = msa_dir / f"{accession}_hit_audit.tsv"
    cur_mtime = audit_tsv.stat().st_mtime if audit_tsv.is_file() else 0.0
    if accession in _HIT_POOL_CACHE and _HIT_POOL_CACHE[accession].get("_audit_mtime") == cur_mtime:
        return _HIT_POOL_CACHE[accession]

    q_seq = get_query_sequence(accession)
    q_sha = hashlib.sha256(q_seq.encode("ascii")).hexdigest()
    archive = msa_dir / f"{accession}_colabfold_env_search.tar.gz"

    # Extract profile-aligned sequence lookup from archive once so dynamic clustering works on any threshold
    sha_to_profile: dict[str, str] = {}
    if archive.is_file():
        from ID_to_MSA.expanded_homolog_search import ENV_A3M, UNIREf_A3M, a3m_records
        try:
            with tarfile.open(archive, mode="r:gz") as tar:
                for source_name in (UNIREf_A3M, ENV_A3M):
                    for _, a3m_seq in a3m_records(tar, source_name):
                        seq_clean = _a3m_clean(a3m_seq)
                        if not seq_clean:
                            continue
                        sha = hashlib.sha256(seq_clean.encode("ascii")).hexdigest()
                        if sha not in sha_to_profile:
                            sha_to_profile[sha] = _a3m_profile(a3m_seq)
        except Exception:
            pass

    records: list[dict[str, Any]] = []
    if audit_tsv.is_file():
        with audit_tsv.open("r", encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for idx, row in enumerate(reader):
                try:
                    seq_len = int(row.get("sequence_length", 0))
                    if seq_len <= 0:
                        continue
                    src_raw = row.get("source", "")
                    src = "UniRef" if "uniref" in src_raw.lower() else "Env"
                    c_id_raw = row.get("cluster_id", "")
                    c_rank_raw = row.get("cluster_rank", "")
                    c_id = int(c_id_raw) if (c_id_raw != "" and c_id_raw is not None) else -1
                    c_rank = int(c_rank_raw) if (c_rank_raw != "" and c_rank_raw is not None) else -1
                    sha = row.get("sha256", "")
                    records.append({
                        "idx": idx,
                        "target": row.get("target", ""),
                        "source": src,
                        "source_index": int(row.get("source_index", 0)),
                        "record_index": int(row.get("record_index", idx)),
                        "identity": round(float(row.get("identity", 0.0)), 4),
                        "coverage": round(float(row.get("query_coverage", 0.0)), 4),
                        "evalue": float(row.get("evalue", 1.0)),
                        "bit_score": float(row.get("bit_score", 0.0)),
                        "seq_length": seq_len,
                        "sha256": sha,
                        "cluster_id": c_id,
                        "cluster_rank": c_rank,
                        "_aligned_profile": sha_to_profile.get(sha, ""),
                        "sequence": sha_to_profile.get(sha, ""),
                    })
                except (ValueError, TypeError):
                    continue
    elif archive.is_file():
        from ID_to_MSA.expanded_homolog_search import ENV_A3M, UNIREf_A3M, a3m_records
        idx = 0
        with tarfile.open(archive, mode="r:gz") as tar:
            for source_index, source_name in enumerate((UNIREf_A3M, ENV_A3M)):
                src = "UniRef" if source_index == 0 else "Env"
                for record_index, (header, a3m_seq) in enumerate(a3m_records(tar, source_name)):
                    fields = header.split("\t")
                    if len(fields) < 10:
                        continue
                    try:
                        bit_score = float(fields[1])
                        identity = float(fields[2])
                        evalue = float(fields[3])
                        q_start, q_end, q_length = map(int, fields[4:7])
                    except (ValueError, TypeError):
                        continue
                    if q_length <= 0 or q_end < q_start:
                        continue
                    cov = (q_end - q_start + 1) / q_length
                    seq_clean = _a3m_clean(a3m_seq)
                    if not seq_clean:
                        continue
                    sha = hashlib.sha256(seq_clean.encode("ascii")).hexdigest()
                    prof = _a3m_profile(a3m_seq)
                    records.append({
                        "idx": idx,
                        "target": fields[0],
                        "source": src,
                        "source_index": source_index,
                        "record_index": record_index,
                        "identity": round(identity, 4),
                        "coverage": round(cov, 4),
                        "evalue": evalue,
                        "bit_score": bit_score,
                        "seq_length": len(seq_clean),
                        "sha256": sha,
                        "_aligned_profile": prof,
                        "sequence": prof,
                    })
                    idx += 1

    # Pre-sort records in exact MMseqs ranking order used by expanded_homolog_search.py:
    # (evalue ASC, -bit_score DESC, source_index ASC, record_index ASC)
    records.sort(
        key=lambda r: (r["evalue"], -r["bit_score"], r["source_index"], r["record_index"])
    )

    pool = {
        "accession": accession,
        "query_sequence": q_seq,
        "query_length": len(q_seq),
        "query_sha256": q_sha,
        "records": records,
        "_audit_mtime": cur_mtime,
    }
    _HIT_POOL_CACHE[accession] = pool
    return pool


def _select_homologs_from_pool(
    pool: dict[str, Any],
    min_coverage: float,
    min_identity: float,
    max_identity: float,
    max_evalue: float = 1e-5,
    max_homologs: int = 999,
    cap_strategy: str = "cluster",
    max_pairwise_id: float = 0.90,
    cluster_id: float = 0.65,
) -> tuple[dict[str, dict[str, Any]], set[str]]:
    """Apply exact filter, deduplication, and cap rules from expanded_homolog_search.py.

    Returns:
      selected_by_sha: ordered dict {sha256 -> record_with_rank}
      passed_filter_shas: set of sha256 that passed thresholds before cap
    """
    q_sha = pool["query_sha256"]
    seen_sha: set[str] = {q_sha}
    passed_records: list[dict[str, Any]] = []
    passed_filter_shas: set[str] = set()

    for r in pool["records"]:
        if (
            r["evalue"] <= max_evalue
            and r["coverage"] >= min_coverage
            and min_identity <= r["identity"] <= max_identity
        ):
            sha = r["sha256"]
            if not sha or sha == q_sha:
                continue
            passed_filter_shas.add(sha)
            if sha in seen_sha:
                continue
            seen_sha.add(sha)
            passed_records.append(r)

    selected_by_sha: dict[str, dict[str, Any]] = {}
    has_profiles = any(bool(r.get("_aligned_profile")) for r in passed_records)

    if cap_strategy == "cluster" and has_profiles:
        from ID_to_MSA.expanded_homolog_search import iterative_cluster_cap
        # Work on shallow copies so cluster_id/cluster_rank don't mutate cached records across different threshold calls
        candidates_copy = [dict(r) for r in passed_records]
        chosen = iterative_cluster_cap(
            pool["query_sequence"],
            candidates_copy,
            max_homologs=max_homologs,
            max_pairwise_id=max_pairwise_id,
            cluster_id=cluster_id,
        )
        for rank_idx, r in enumerate(chosen, start=1):
            sha = r["sha256"]
            selected_by_sha[sha] = {
                **r,
                "rank": rank_idx,
            }
    elif cap_strategy == "cluster" and any(r.get("cluster_id", -1) >= 0 for r in passed_records):
        # Fallback if archive profiles are unavailable
        if len(passed_records) <= max_homologs:
            for rank_idx, r in enumerate(passed_records, start=1):
                selected_by_sha[r["sha256"]] = {**r, "rank": rank_idx}
        else:
            clusters: dict[int, list[dict[str, Any]]] = {}
            for r in passed_records:
                cid = r.get("cluster_id", -1)
                clusters.setdefault(cid, []).append(r)
            for cid in clusters:
                clusters[cid].sort(key=lambda x: (x.get("cluster_rank", 9999), x["evalue"]))

            cluster_list = [clusters[cid] for cid in sorted(clusters.keys(), key=lambda c: (0 if c >= 0 else 1, c))]
            round_idx = 0
            while len(selected_by_sha) < max_homologs:
                added = False
                for c in cluster_list:
                    if round_idx < len(c):
                        r = c[round_idx]
                        sha = r["sha256"]
                        if sha not in selected_by_sha:
                            selected_by_sha[sha] = {
                                **r,
                                "rank": len(selected_by_sha) + 1,
                            }
                            added = True
                            if len(selected_by_sha) >= max_homologs:
                                break
                if not added:
                    break
                round_idx += 1
    else:
        for r in passed_records[:max_homologs]:
            sha = r["sha256"]
            selected_by_sha[sha] = {
                **r,
                "rank": len(selected_by_sha) + 1,
            }

    return selected_by_sha, passed_filter_shas


def preview_thresholds(
    accession: str,
    cov_a: float = 0.80,
    min_id_a: float = 0.30,
    max_id_a: float = 0.95,
    cov_b: float = 0.80,
    min_id_b: float = 0.30,
    max_id_b: float = 0.95,
    max_evalue: float = 1e-5,
    max_homologs: int = 999,
    cap_strategy_a: str = "evalue",
    cap_strategy_b: str = "cluster",
    max_pairwise_id_a: float = 1.0,
    max_pairwise_id_b: float = 0.90,
) -> dict[str, Any]:
    """Compare two sets of homolog selection thresholds (A vs B) on the cached hit pool."""
    pool = load_hit_pool(accession)
    sel_a, pass_a = _select_homologs_from_pool(
        pool, cov_a, min_id_a, max_id_a, max_evalue, max_homologs,
        cap_strategy=cap_strategy_a, max_pairwise_id=max_pairwise_id_a,
    )
    sel_b, pass_b = _select_homologs_from_pool(
        pool, cov_b, min_id_b, max_id_b, max_evalue, max_homologs,
        cap_strategy=cap_strategy_b, max_pairwise_id=max_pairwise_id_b,
    )

    shas_a = set(sel_a.keys())
    shas_b = set(sel_b.keys())
    shared_shas = shas_a & shas_b
    added_shas = shas_b - shas_a
    dropped_shas = shas_a - shas_b
    union_shas = shas_a | shas_b

    # Deduplicate pool by sha256 (keeping highest-ranked occurrence) so scatter plot
    # represents distinct candidate sequences cleanly
    q_sha = pool["query_sha256"]
    unique_hits: list[dict[str, Any]] = []
    seen: set[str] = {q_sha}
    for r in pool["records"]:
        sha = r["sha256"]
        if not sha or sha in seen:
            continue
        seen.add(sha)
        in_a = sha in shas_a
        in_b = sha in shas_b
        if in_a and in_b:
            status = "shared"
        elif in_b:
            status = "added"
        elif in_a:
            status = "dropped"
        else:
            status = "excluded"

        # Explain why added or dropped (threshold change vs cap rank shift)
        reason = ""
        if status == "added":
            reason = "rank_promoted" if (sha in pass_a) else "threshold_admitted"
        elif status == "dropped":
            reason = "rank_displaced" if (sha in pass_b) else "threshold_excluded"

        unique_hits.append({
            "sha256": sha[:16],
            "target": r["target"],
            "source": r["source"],
            "identity": r["identity"],
            "coverage": r["coverage"],
            "evalue": r["evalue"],
            "seq_length": r["seq_length"],
            "status": status,
            "reason": reason,
            "rank_a": sel_a[sha]["rank"] if in_a else None,
            "rank_b": sel_b[sha]["rank"] if in_b else None,
        })

    def _summarize(sel_dict: dict[str, dict[str, Any]], pass_set: set[str]) -> dict[str, Any]:
        vals = list(sel_dict.values())
        n = len(vals)
        if n == 0:
            return {
                "selected_count": 0,
                "qualifying_unique": len(pass_set),
                "mean_identity": 0.0,
                "mean_coverage": 0.0,
                "uniref_count": 0,
                "env_count": 0,
            }
        return {
            "selected_count": n,
            "qualifying_unique": len(pass_set),
            "mean_identity": round(sum(v["identity"] for v in vals) / n, 4),
            "mean_coverage": round(sum(v["coverage"] for v in vals) / n, 4),
            "uniref_count": sum(1 for v in vals if v["source"] == "UniRef"),
            "env_count": sum(1 for v in vals if v["source"] == "Env"),
        }

    return {
        "accession": accession,
        "query_length": pool["query_length"],
        "total_raw_records": len(pool["records"]),
        "total_unique_candidates": len(unique_hits),
        "params_a": {"min_coverage": cov_a, "min_identity": min_id_a, "max_identity": max_id_a},
        "params_b": {"min_coverage": cov_b, "min_identity": min_id_b, "max_identity": max_id_b},
        "summary_a": _summarize(sel_a, pass_a),
        "summary_b": _summarize(sel_b, pass_b),
        "diff": {
            "shared_count": len(shared_shas),
            "added_count": len(added_shas),
            "dropped_count": len(dropped_shas),
            "jaccard": round(len(shared_shas) / len(union_shas), 4) if union_shas else 1.0,
            "added_by_threshold": sum(1 for h in unique_hits if h["status"] == "added" and h["reason"] == "threshold_admitted"),
            "added_by_cap_shift": sum(1 for h in unique_hits if h["status"] == "added" and h["reason"] == "rank_promoted"),
            "dropped_by_threshold": sum(1 for h in unique_hits if h["status"] == "dropped" and h["reason"] == "threshold_excluded"),
            "dropped_by_cap_shift": sum(1 for h in unique_hits if h["status"] == "dropped" and h["reason"] == "rank_displaced"),
        },
        "hits": unique_hits,
    }


def _format_run_id(
    min_coverage: float,
    min_identity: float,
    max_identity: float,
    tree_method: str,
    cap_strategy: str = "cluster",
) -> str:
    c = int(round(min_coverage * 100))
    i_min = int(round(min_identity * 100))
    i_max = int(round(max_identity * 100))
    base = f"cov{c}_id{i_min}_{i_max}_{tree_method}"
    if cap_strategy == "evalue":
        base += "_evalue"
    return base


def _resolve_run_dir(accession: str, run_id: str) -> Path:
    if run_id == "baseline":
        return CHECKPOINTS_DIR / accession / "msa"
    # Check sim_runs first, then legacy variants folder if any
    sim_dir = CHECKPOINTS_DIR / accession / "sim_runs" / run_id
    if sim_dir.is_dir():
        return sim_dir
    var_dir = CHECKPOINTS_DIR / accession / "variants" / run_id
    if var_dir.is_dir():
        return var_dir
    return sim_dir


def list_runs(accession: str) -> list[dict[str, Any]]:
    """List the baseline run plus all completed Stage 1 simulation runs for an accession."""
    runs: list[dict[str, Any]] = []
    base_dir = CHECKPOINTS_DIR / accession / "msa"
    if (base_dir / f"{accession}_MaskedMSA.fasta").is_file():
        sel_tsv = base_dir / f"{accession}_selected_hits.tsv"
        n_hom = 0
        if sel_tsv.is_file():
            with sel_tsv.open("r", encoding="utf-8") as f:
                n_hom = max(0, sum(1 for _ in f) - 1)
        runs.append({
            "run_id": "baseline",
            "label": "Baseline (E-value cap, cov≥0.80, id 0.30–0.95, iqtree) [Full PHACE]",
            "min_coverage": 0.80,
            "min_identity": 0.30,
            "max_identity": 0.95,
            "tree_method": "iqtree",
            "cap_strategy": "evalue",
            "max_pairwise_id": 1.0,
            "selected_count": n_hom,
            "has_tree": (base_dir / f"{accession}.treefile").is_file(),
            "has_phace": (CHECKPOINTS_DIR / accession / "phace" / f"{accession}_PHACE.RData").is_file(),
            "elapsed_sec": None,
        })

    sim_root = CHECKPOINTS_DIR / accession / "sim_runs"
    if sim_root.is_dir():
        for rdir in sorted(sim_root.iterdir()):
            if not rdir.is_dir():
                continue
            meta_file = rdir / "sim_meta.json"
            masked = rdir / f"{accession}_MaskedMSA.fasta"
            if not masked.is_file():
                continue
            if meta_file.is_file():
                try:
                    meta = json.loads(meta_file.read_text(encoding="utf-8"))
                    meta["has_tree"] = (rdir / f"{accession}.treefile").is_file()
                    has_ph = (rdir / "phace" / f"{accession}_PHACE.RData").is_file()
                    meta["has_phace"] = has_ph
                    tag = " [Full PHACE]" if has_ph else " [MSA+Tree]"
                    base_lbl = re.sub(r"\s*\[(Full PHACE|MSA\+Tree)\]$", "", meta.get("label", rdir.name))
                    meta["label"] = base_lbl + tag
                    runs.append(meta)
                except Exception:
                    pass
    return runs


def execute_run(
    accession: str,
    min_coverage: float = 0.80,
    min_identity: float = 0.30,
    max_identity: float = 0.95,
    tree_method: str = "fasttree",
    cap_strategy: str = "cluster",
    max_pairwise_id: float = 0.90,
    cluster_id: float = 0.65,
    max_homologs: int = 999,
    threads: int = 6,
    force: bool = False,
) -> dict[str, Any]:
    """Execute Stage 1 (Filter -> MAFFT -> Trim -> Mask -> Tree) for given thresholds."""
    min_coverage = round(float(min_coverage), 4)
    min_identity = round(float(min_identity), 4)
    max_identity = round(float(max_identity), 4)
    if tree_method not in ("fasttree", "iqtree"):
        raise ValueError("tree_method must be 'fasttree' or 'iqtree'")

    # Check if identical to baseline
    if (
        abs(min_coverage - 0.80) < 1e-4
        and abs(min_identity - 0.30) < 1e-4
        and abs(max_identity - 0.95) < 1e-4
        and tree_method == "iqtree"
        and cap_strategy == "evalue"
        and not force
    ):
        for r in list_runs(accession):
            if r["run_id"] == "baseline":
                return r

    run_id = _format_run_id(min_coverage, min_identity, max_identity, tree_method, cap_strategy=cap_strategy)
    run_dir = CHECKPOINTS_DIR / accession / "sim_runs" / run_id
    masked_path = run_dir / f"{accession}_MaskedMSA.fasta"
    tree_path = run_dir / f"{accession}.treefile"
    meta_path = run_dir / "sim_meta.json"

    if masked_path.is_file() and tree_path.is_file() and meta_path.is_file() and not force:
        return json.loads(meta_path.read_text(encoding="utf-8"))

    run_dir.mkdir(parents=True, exist_ok=True)
    base_msa_dir = CHECKPOINTS_DIR / accession / "msa"
    archive = base_msa_dir / f"{accession}_colabfold_env_search.tar.gz"
    if not archive.is_file():
        raise FileNotFoundError(f"Cached ColabFold archive missing: {archive}")

    python_bin = str(CONDA_PYTHON) if CONDA_PYTHON.is_file() else sys.executable
    cmd = [
        python_bin,
        str(SEARCH_SCRIPT),
        accession,
        "--output-dir",
        str(run_dir),
        "--archive-source",
        str(archive),
        "--threads",
        str(threads),
        "--min-coverage",
        str(min_coverage),
        "--min-identity",
        str(min_identity),
        "--max-identity",
        str(max_identity),
        "--max-homologs",
        str(max_homologs),
        "--cap-strategy",
        cap_strategy,
        "--max-pairwise-id",
        str(max_pairwise_id),
        "--cluster-id",
        str(cluster_id),
        "--tree-method",
        tree_method,
    ]

    t0 = time.monotonic()
    proc = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    elapsed = round(time.monotonic() - t0, 2)
    if proc.returncode != 0:
        err_msg = (proc.stderr or proc.stdout or f"Exit code {proc.returncode}").strip()
        raise RuntimeError(f"Stage 1 execution failed: {err_msg}")

    sel_tsv = run_dir / f"{accession}_selected_hits.tsv"
    n_hom = 0
    if sel_tsv.is_file():
        with sel_tsv.open("r", encoding="utf-8") as f:
            n_hom = max(0, sum(1 for _ in f) - 1)

    label = (
        f"cov≥{min_coverage:.2f}, id {min_identity:.2f}–{max_identity:.2f} "
        f"({tree_method}, M={n_hom})"
    )
    if cap_strategy == "evalue":
        label += " [evalue-cut]"

    meta = {
        "run_id": run_id,
        "label": label,
        "accession": accession,
        "min_coverage": min_coverage,
        "min_identity": min_identity,
        "max_identity": max_identity,
        "tree_method": tree_method,
        "cap_strategy": cap_strategy,
        "max_pairwise_id": max_pairwise_id,
        "cluster_id": cluster_id,
        "selected_count": n_hom,
        "has_tree": tree_path.is_file(),
        "elapsed_sec": elapsed,
        "command": " ".join(cmd),
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    # Automatically precompute and cache UMAP sequence manifold and Neff metrics
    try:
        umap_res = compute_or_load_msa_umap(
            accession,
            run_a_id="baseline",
            run_b_id=run_id,
            theta=0.80,
            force_recompute=True,
        )
        meta["neff_b"] = umap_res.get("neff_b")
        meta["neff_a"] = umap_res.get("neff_a")
        meta["clusters_covered_b"] = umap_res.get("clusters_covered_b")
        meta["total_clusters"] = umap_res.get("total_clusters")
        meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    except Exception:
        pass

    return meta


# ==============================================================================
# NEWICK PARSER & EXACT BIPARTITION / TREE COMPARISON
# ==============================================================================
class TreeNode:
    __slots__ = ("name", "length", "children", "parent", "leaves", "depth", "id")

    def __init__(self, name: str = "", length: float = 0.0):
        self.name = name
        self.length = length
        self.children: list[TreeNode] = []
        self.parent: TreeNode | None = None
        self.leaves: set[str] = set()
        self.depth: float = 0.0
        self.id: int = 0


def parse_newick(newick_str: str) -> TreeNode:
    """Clean, dependency-free Newick parser supporting branch lengths and internal labels."""
    s = newick_str.strip()
    if s.endswith(";"):
        s = s[:-1].strip()

    tokens = re.findall(r"\(|\)|,|[^(),:;]+|:[^\s(),;]+", s)
    root = TreeNode()
    curr = root
    node_counter = 0

    for tok in tokens:
        if tok == "(":
            child = TreeNode()
            child.parent = curr
            curr.children.append(child)
            curr = child
        elif tok == ",":
            if curr.parent is None:
                raise ValueError("Malformed Newick: unexpected comma at root")
            sibling = TreeNode()
            sibling.parent = curr.parent
            curr.parent.children.append(sibling)
            curr = sibling
        elif tok == ")":
            if curr.parent is None:
                raise ValueError("Malformed Newick: unbalanced closing parenthesis")
            curr = curr.parent
        elif tok.startswith(":"):
            try:
                curr.length = max(0.0, float(tok[1:]))
            except ValueError:
                curr.length = 0.0
        else:
            curr.name = tok.strip()

    # Post-order pass to assign IDs, leaf sets, and root-to-node depths
    def _walk(node: TreeNode, acc_depth: float) -> set[str]:
        nonlocal node_counter
        node.id = node_counter
        node_counter += 1
        node.depth = acc_depth + node.length
        if not node.children:
            node.leaves = {node.name}
        else:
            leaves: set[str] = set()
            for ch in node.children:
                leaves |= _walk(ch, node.depth)
            node.leaves = leaves
        return node.leaves

    root.depth = 0.0
    for ch in root.children:
        _walk(ch, 0.0)
    root.leaves = set().union(*(ch.leaves for ch in root.children)) if root.children else {root.name}
    return root


def _canonical_split(subset: set[str], universe: set[str], anchor: str) -> frozenset[str] | None:
    """Return canonical side of an unrooted bipartition (the side NOT containing anchor).
    Ignores trivial splits of size < 2 or > |universe| - 2.
    """
    n = len(universe)
    k = len(subset)
    if k < 2 or k > n - 2:
        return None
    if anchor in subset:
        return frozenset(universe - subset)
    return frozenset(subset)


def _extract_shared_splits(root: TreeNode, shared_universe: set[str], anchor: str) -> set[frozenset[str]]:
    """Extract all non-trivial unrooted bipartitions induced on `shared_universe`."""
    splits: set[frozenset[str]] = set()
    if len(shared_universe) < 4:
        return splits

    def _visit(node: TreeNode) -> None:
        if node.children:
            induced = node.leaves & shared_universe
            sp = _canonical_split(induced, shared_universe, anchor)
            if sp is not None:
                splits.add(sp)
            for ch in node.children:
                _visit(ch)

    for ch in root.children:
        _visit(ch)
    return splits


def _serialize_tree_for_ui(
    root: TreeNode,
    seq_id_to_sha: dict[str, str],
    sha_meta: dict[str, dict[str, Any]],
    other_tree_splits: set[frozenset[str]],
    shared_universe: set[str],
    anchor: str,
) -> dict[str, Any]:
    """Serialize tree into nested JSON with per-leaf status and per-branch split preservation."""
    total_branches = 0
    total_length = 0.0
    max_branch = 0.0
    leaf_depths: dict[str, float] = {}
    leaf_terminals: dict[str, float] = {}
    tip_order: list[str] = []
    internal_tested = 0
    internal_preserved = 0

    def _conv(node: TreeNode, is_root: bool = False) -> dict[str, Any]:
        nonlocal total_branches, total_length, max_branch, internal_tested, internal_preserved
        if not is_root:
            total_branches += 1
            total_length += node.length
            if node.length > max_branch:
                max_branch = node.length

        if not node.children:
            sha = seq_id_to_sha.get(node.name, node.name)
            info = sha_meta.get(sha, {})
            leaf_depths[sha] = node.depth
            leaf_terminals[sha] = node.length
            tip_order.append(sha)
            return {
                "name": node.name,
                "sha": sha[:16] if len(sha) > 16 else sha,
                "target": info.get("target", node.name),
                "status": info.get("status", "shared"),
                "identity": info.get("identity", 1.0),
                "coverage": info.get("coverage", 1.0),
                "length": round(node.length, 5),
                "depth": round(node.depth, 5),
            }

        # Check if this internal clade's induced bipartition on shared sequences is preserved in the other tree
        induced = node.leaves & shared_universe
        sp = _canonical_split(induced, shared_universe, anchor) if not is_root else None
        split_status = "trivial"
        if sp is not None:
            internal_tested += 1
            if sp in other_tree_splits:
                split_status = "preserved"
                internal_preserved += 1
            else:
                split_status = "rearranged"

        return {
            "name": node.name or f"Internal_{node.id}",
            "length": round(node.length, 5),
            "depth": round(node.depth, 5),
            "split_status": split_status,
            "n_leaves": len(node.leaves),
            "n_shared": len(induced),
            "children": [_conv(ch, False) for ch in node.children],
        }

    tree_json = _conv(root, True)
    mean_branch = (total_length / total_branches) if total_branches > 0 else 0.0
    mean_rtt = (sum(leaf_depths.values()) / len(leaf_depths)) if leaf_depths else 0.0
    max_rtt = max(leaf_depths.values()) if leaf_depths else 0.0

    return {
        "tree": tree_json,
        "tip_order": tip_order,
        "stats": {
            "n_tips": len(leaf_depths),
            "total_branches": total_branches,
            "total_length": round(total_length, 4),
            "mean_branch": round(mean_branch, 5),
            "max_branch": round(max_branch, 5),
            "mean_root_to_tip": round(mean_rtt, 4),
            "max_root_to_tip": round(max_rtt, 4),
            "internal_splits_tested": internal_tested,
            "internal_splits_preserved": internal_preserved,
        },
        "leaf_depths": leaf_depths,
        "leaf_terminals": leaf_terminals,
    }


# ==============================================================================
# ALIGNMENT & TREE RUN COMPARISON
# ==============================================================================
def _load_run_hits(run_dir: Path, accession: str, query_sha: str) -> tuple[dict[str, str], dict[str, dict[str, Any]]]:
    """Read <ID>_selected_hits.tsv to map sequence_id (expandedXXXX) <-> sha256."""
    id_to_sha: dict[str, str] = {f"query_{accession}": query_sha}
    sha_to_meta: dict[str, dict[str, Any]] = {
        query_sha: {
            "sha256": query_sha,
            "target": f"query_{accession}",
            "source": "Query",
            "identity": 1.0,
            "coverage": 1.0,
            "evalue": 0.0,
            "seq_id": f"query_{accession}",
        }
    }
    tsv_path = run_dir / f"{accession}_selected_hits.tsv"
    if tsv_path.is_file():
        with tsv_path.open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                seq_id = row.get("sequence_id", "")
                sha = row.get("sha256", "")
                if not seq_id or not sha:
                    continue
                id_to_sha[seq_id] = sha
                src_raw = row.get("source", "")
                c_id_raw = row.get("cluster_id", "")
                c_rank_raw = row.get("cluster_rank", "")
                c_id = int(c_id_raw) if (c_id_raw != "" and c_id_raw is not None) else -1
                c_rank = int(c_rank_raw) if (c_rank_raw != "" and c_rank_raw is not None) else -1
                sha_to_meta[sha] = {
                    "sha256": sha,
                    "target": row.get("target", seq_id),
                    "source": "UniRef" if "uniref" in src_raw.lower() else "Env",
                    "identity": round(float(row.get("identity", 0.0)), 4),
                    "coverage": round(float(row.get("query_coverage", 0.0)), 4),
                    "evalue": float(row.get("evalue", 0.0)),
                    "seq_length": int(row.get("sequence_length", 0)),
                    "seq_id": seq_id,
                    "cluster_id": c_id,
                    "cluster_rank": c_rank,
                }
    return id_to_sha, sha_to_meta


def _column_entropy_and_freqs(chars: list[str]) -> tuple[float, dict[str, float]]:
    """Compute Shannon entropy (in bits) and AA probability distribution among non-gap residues."""
    counts: dict[str, int] = {}
    total = 0
    for c in chars:
        if c != "-" and c in STANDARD_AAS:
            counts[c] = counts.get(c, 0) + 1
            total += 1
    if total == 0:
        return 0.0, {}
    ent = 0.0
    freqs: dict[str, float] = {}
    for aa, cnt in counts.items():
        p = cnt / total
        freqs[aa] = p
        ent -= p * math.log2(p)
    return ent, freqs


def _pearson_r(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 2:
        return 1.0
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    denx = sum((x - mx) ** 2 for x in xs)
    deny = sum((y - my) ** 2 for y in ys)
    if denx <= 1e-15 or deny <= 1e-15:
        return 1.0
    return num / math.sqrt(denx * deny)


def list_run_tree_seeds(accession: str, run_id: str) -> list[dict[str, Any]]:
    """List seeded tree + downstream PHACE variants stored inside a Stage 1 run."""
    run_dir = _resolve_run_dir(accession, run_id)
    seeds_root = run_dir / "tree_seeds"
    out: list[dict[str, Any]] = []
    if not seeds_root.is_dir():
        return out
    for sdir in sorted(seeds_root.iterdir()):
        if not sdir.is_dir() or not sdir.name.startswith("seed_"):
            continue
        try:
            seed_val = int(sdir.name[len("seed_"):])
        except ValueError:
            continue
        meta_path = sdir / "seed_meta.json"
        meta: dict[str, Any] = {}
        if meta_path.is_file():
            try:
                meta = json.loads(meta_path.read_text(encoding="utf-8"))
            except Exception:
                meta = {}
        out.append({
            "seed": seed_val,
            "tree_method": meta.get("tree_method", "iqtree"),
            "asr_model": meta.get("asr_model", "LG+G4"),
            "has_tree": (sdir / f"{accession}.treefile").is_file(),
            "has_phace": (sdir / "phace" / f"{accession}_PHACE.RData").is_file(),
        })
    out.sort(key=lambda r: r["seed"])
    return out


def compare_runs(
    accession: str,
    run_a_id: str = "baseline",
    run_b_id: str = "baseline",
    seed_b: int | None = None,
) -> dict[str, Any]:
    """Compute a complete, exact causal diff between Run A and Run B across:
    1. Homolog set selection (Shared, Added, Dropped matched by SHA256)
    2. MAFFT Alignment & MSA_Masking.R (per-column depth, masking, entropy, and shared-homolog alignment shifts)
    3. Phylogenetic Tree topology (exact induced RF distance & per-branch split preservation) & branch lengths
    """
    dir_a = _resolve_run_dir(accession, run_a_id)
    dir_b = _resolve_run_dir(accession, run_b_id)
    if not dir_a.is_dir():
        raise FileNotFoundError(f"Run A directory not found: {dir_a}")
    is_candidate_pending = False
    if not dir_b.is_dir() or run_b_id == "candidate":
        dir_b = dir_a
        is_candidate_pending = True

    q_seq = get_query_sequence(accession)
    q_sha = hashlib.sha256(q_seq.encode("ascii")).hexdigest()
    L = len(q_seq)

    id2sha_a, meta_a = _load_run_hits(dir_a, accession, q_sha)
    id2sha_b, meta_b = _load_run_hits(dir_b, accession, q_sha)

    hom_shas_a = set(meta_a.keys()) - {q_sha}
    hom_shas_b = set(meta_b.keys()) - {q_sha}
    shared_hom_shas = hom_shas_a & hom_shas_b
    added_hom_shas = hom_shas_b - hom_shas_a
    dropped_hom_shas = hom_shas_a - hom_shas_b

    # Unified metadata lookup keyed by sha256
    combined_meta: dict[str, dict[str, Any]] = {}
    for sha in (hom_shas_a | hom_shas_b | {q_sha}):
        base = meta_b.get(sha) or meta_a.get(sha) or {}
        if sha == q_sha:
            status = "query"
        elif sha in shared_hom_shas:
            status = "shared"
        elif sha in added_hom_shas:
            status = "added"
        else:
            status = "dropped"
        combined_meta[sha] = {
            **base,
            "status": status,
            "seq_id_a": meta_a[sha]["seq_id"] if sha in meta_a else None,
            "seq_id_b": meta_b[sha]["seq_id"] if sha in meta_b else None,
        }

    # --------------------------------------------------------------------------
    # LEVEL 2: ALIGNMENT & MASKING COMPARISON
    # --------------------------------------------------------------------------
    def _load_msa_by_sha(fasta_path: Path, id2sha: dict[str, str]) -> dict[str, str]:
        if not fasta_path.is_file():
            return {}
        return {
            id2sha.get(hdr, hdr): seq
            for hdr, seq in parse_fasta_dict(fasta_path)
        }

    untrimmed_a = parse_fasta_dict(dir_a / f"{accession}_aligned_untrimmed.fasta") if (dir_a / f"{accession}_aligned_untrimmed.fasta").is_file() else []
    untrimmed_b = parse_fasta_dict(dir_b / f"{accession}_aligned_untrimmed.fasta") if (dir_b / f"{accession}_aligned_untrimmed.fasta").is_file() else []
    untrimmed_len_a = len(untrimmed_a[0][1]) if untrimmed_a else L
    untrimmed_len_b = len(untrimmed_b[0][1]) if untrimmed_b else L

    trim_a = _load_msa_by_sha(dir_a / f"{accession}_trimmed.fasta", id2sha_a)
    trim_b = _load_msa_by_sha(dir_b / f"{accession}_trimmed.fasta", id2sha_b)
    mask_a = _load_msa_by_sha(dir_a / f"{accession}_MaskedMSA.fasta", id2sha_a)
    mask_b = _load_msa_by_sha(dir_b / f"{accession}_MaskedMSA.fasta", id2sha_b)

    seqs_a = list(mask_a.keys())
    seqs_b = list(mask_b.keys())
    n_seqs_a = max(1, len(seqs_a))
    n_seqs_b = max(1, len(seqs_b))

    shared_ordered = sorted(
        shared_hom_shas,
        key=lambda s: combined_meta[s].get("evalue", 0.0),
    )
    n_shared = len(shared_ordered)

    col_depth_trim_a: list[float] = []
    col_depth_trim_b: list[float] = []
    col_depth_mask_a: list[float] = []
    col_depth_mask_b: list[float] = []
    col_masked_by_r_a: list[float] = []
    col_masked_by_r_b: list[float] = []
    col_entropy_a: list[float] = []
    col_entropy_b: list[float] = []
    col_tvd_ab: list[float] = []
    col_shared_mafft_shift: list[float] = []
    col_shared_mask_flip: list[float] = []

    total_shared_cells = n_shared * L
    total_mafft_shifted_cells = 0
    total_mask_flipped_cells = 0
    total_masked_Diff_cells = 0

    for i in range(L):
        t_chars_a = [trim_a[s][i] for s in seqs_a if s in trim_a and len(trim_a[s]) > i]
        t_chars_b = [trim_b[s][i] for s in seqs_b if s in trim_b and len(trim_b[s]) > i]
        m_chars_a = [mask_a[s][i] for s in seqs_a if s in mask_a and len(mask_a[s]) > i]
        m_chars_b = [mask_b[s][i] for s in seqs_b if s in mask_b and len(mask_b[s]) > i]

        non_gap_t_a = sum(1 for c in t_chars_a if c != "-")
        non_gap_t_b = sum(1 for c in t_chars_b if c != "-")
        non_gap_m_a = sum(1 for c in m_chars_a if c != "-")
        non_gap_m_b = sum(1 for c in m_chars_b if c != "-")

        col_depth_trim_a.append(round(non_gap_t_a / n_seqs_a, 4))
        col_depth_trim_b.append(round(non_gap_t_b / n_seqs_b, 4))
        col_depth_mask_a.append(round(non_gap_m_a / n_seqs_a, 4))
        col_depth_mask_b.append(round(non_gap_m_b / n_seqs_b, 4))
        col_masked_by_r_a.append(round(max(0, non_gap_t_a - non_gap_m_a) / n_seqs_a, 4))
        col_masked_by_r_b.append(round(max(0, non_gap_t_b - non_gap_m_b) / n_seqs_b, 4))

        ent_a, freqs_a = _column_entropy_and_freqs(m_chars_a)
        ent_b, freqs_b = _column_entropy_and_freqs(m_chars_b)
        col_entropy_a.append(round(ent_a, 4))
        col_entropy_b.append(round(ent_b, 4))

        all_aas = set(freqs_a.keys()) | set(freqs_b.keys())
        tvd = 0.5 * sum(abs(freqs_a.get(a, 0.0) - freqs_b.get(a, 0.0)) for a in all_aas)
        col_tvd_ab.append(round(tvd, 4))

        # Exact shared-homolog cell-by-cell comparison at column i
        shifted_i = 0
        mask_flip_i = 0
        for s in shared_ordered:
            ca_t = trim_a[s][i] if (s in trim_a and len(trim_a[s]) > i) else "-"
            cb_t = trim_b[s][i] if (s in trim_b and len(trim_b[s]) > i) else "-"
            ca_m = mask_a[s][i] if (s in mask_a and len(mask_a[s]) > i) else "-"
            cb_m = mask_b[s][i] if (s in mask_b and len(mask_b[s]) > i) else "-"

            if ca_t != cb_t:
                shifted_i += 1
                total_mafft_shifted_cells += 1
            elif ca_m != cb_m:
                mask_flip_i += 1
                total_mask_flipped_cells += 1
            if ca_m != cb_m:
                total_masked_Diff_cells += 1

        col_shared_mafft_shift.append(round(shifted_i / n_shared, 4) if n_shared > 0 else 0.0)
        col_shared_mask_flip.append(round(mask_flip_i / n_shared, 4) if n_shared > 0 else 0.0)

    # Also load Stage 2.1 binary MSA1 recoded alignments if available
    phace_dir_a = (CHECKPOINTS_DIR / accession / "phace") if run_a_id == "baseline" else (dir_a / "phace")
    if seed_b is not None:
        seed_dir_b = dir_b / "tree_seeds" / f"seed_{seed_b}"
        phace_dir_b = seed_dir_b / "phace"
        base_tree_b = seed_dir_b / f"{accession}.treefile"
    else:
        phace_dir_b = (CHECKPOINTS_DIR / accession / "phace") if run_b_id == "baseline" else (dir_b / "phace")
        base_tree_b = dir_b / f"{accession}.treefile"
    msa1_a = _load_msa_by_sha(phace_dir_a / "MSA1" / f"{accession}_MSA1.fasta", id2sha_a)
    msa1_b = _load_msa_by_sha(phace_dir_b / "MSA1" / f"{accession}_MSA1.fasta", id2sha_b)

    # --------------------------------------------------------------------------
    # LEVEL 3: PHYLOGENETIC TREE COMPARISON (computed before msa_rows so we can
    # attach exact tree tip indices tip_idx_a and tip_idx_b to every MSA row)
    # --------------------------------------------------------------------------
    # Prefer <ID>_MSA1.treefile from phace_dir if available so internal nodes have exact IQ-TREE Node1..NodeK labels
    tree_path_a = (phace_dir_a / f"{accession}_MSA1.treefile") if (phace_dir_a / f"{accession}_MSA1.treefile").is_file() else (dir_a / f"{accession}.treefile")
    tree_path_b = (phace_dir_b / f"{accession}_MSA1.treefile") if (phace_dir_b / f"{accession}_MSA1.treefile").is_file() else base_tree_b
    tree_comparison: dict[str, Any] = {"available": False}
    tip_idx_map_a: dict[str, int] = {}
    tip_idx_map_b: dict[str, int] = {}

    if tree_path_a.is_file() and tree_path_b.is_file():
        root_a = parse_newick(tree_path_a.read_text(encoding="utf-8"))
        root_b = parse_newick(tree_path_b.read_text(encoding="utf-8"))

        # Relabel internal leaf sets from expandedXXXX -> canonical sha256
        def _remap_leaves_to_sha(node: TreeNode, id2sha: dict[str, str]) -> set[str]:
            if not node.children:
                sha = id2sha.get(node.name, node.name)
                node.leaves = {sha}
                return node.leaves
            s: set[str] = set()
            for ch in node.children:
                s |= _remap_leaves_to_sha(ch, id2sha)
            node.leaves = s
            return s

        _remap_leaves_to_sha(root_a, id2sha_a)
        _remap_leaves_to_sha(root_b, id2sha_b)

        shared_tree_universe = (shared_hom_shas | {q_sha}) & root_a.leaves & root_b.leaves
        anchor = q_sha if q_sha in shared_tree_universe else (next(iter(shared_tree_universe)) if shared_tree_universe else "")

        splits_a = _extract_shared_splits(root_a, shared_tree_universe, anchor) if anchor else set()
        splits_b = _extract_shared_splits(root_b, shared_tree_universe, anchor) if anchor else set()

        sym_diff = splits_a ^ splits_b
        rf_dist = len(sym_diff)
        max_rf = len(splits_a) + len(splits_b)
        norm_rf = (rf_dist / max_rf) if max_rf > 0 else 0.0

        ser_a = _serialize_tree_for_ui(root_a, id2sha_a, combined_meta, splits_b, shared_tree_universe, anchor)
        ser_b = _serialize_tree_for_ui(root_b, id2sha_b, combined_meta, splits_a, shared_tree_universe, anchor)

        tip_idx_map_a = {sha: i for i, sha in enumerate(ser_a["tip_order"])}
        tip_idx_map_b = {sha: i for i, sha in enumerate(ser_b["tip_order"])}

        # Shared leaf branch length & root-to-tip comparison
        shared_leaf_scatter: list[dict[str, Any]] = []
        term_xs: list[float] = []
        term_ys: list[float] = []
        rtt_xs: list[float] = []
        rtt_ys: list[float] = []

        for sha in sorted(shared_tree_universe, key=lambda x: (0 if x == q_sha else 1, combined_meta.get(x, {}).get("evalue", 0.0))):
            ta = ser_a["leaf_terminals"].get(sha, 0.0)
            tb = ser_b["leaf_terminals"].get(sha, 0.0)
            da = ser_a["leaf_depths"].get(sha, 0.0)
            db = ser_b["leaf_depths"].get(sha, 0.0)
            term_xs.append(ta)
            term_ys.append(tb)
            rtt_xs.append(da)
            rtt_ys.append(db)
            info = combined_meta.get(sha, {})
            shared_leaf_scatter.append({
                "sha": sha[:16],
                "target": info.get("target", sha[:12]),
                "status": info.get("status", "shared"),
                "identity": info.get("identity", 1.0),
                "coverage": info.get("coverage", 1.0),
                "terminal_a": round(ta, 5),
                "terminal_b": round(tb, 5),
                "rtt_a": round(da, 5),
                "rtt_b": round(db, 5),
            })

        tree_comparison = {
            "available": True,
            "shared_taxa_count": len(shared_tree_universe),
            "rf_distance": rf_dist,
            "max_rf": max_rf,
            "norm_rf": round(norm_rf, 4),
            "shared_splits_a": len(splits_a),
            "shared_splits_b": len(splits_b),
            "shared_splits_common": len(splits_a & splits_b),
            "terminal_branch_corr": round(_pearson_r(term_xs, term_ys), 4),
            "root_to_tip_corr": round(_pearson_r(rtt_xs, rtt_ys), 4),
            "stats_a": ser_a["stats"],
            "stats_b": ser_b["stats"],
            "tree_a": ser_a["tree"],
            "tree_b": ser_b["tree"],
            "shared_leaf_scatter": shared_leaf_scatter,
        }

    # Build complete Full Alignment row set (100% of homologs in A U B, no truncation)
    msa_rows: list[dict[str, Any]] = []
    q_m1_a = msa1_a.get(q_sha, "")
    q_m1_b = msa1_b.get(q_sha, "")
    msa_rows.append({
        "sha": q_sha[:16],
        "target": f"query_{accession}",
        "seq_id_a": f"query_{accession}",
        "seq_id_b": f"query_{accession}",
        "status": "query",
        "identity": 1.0,
        "coverage": 1.0,
        "tip_idx_a": tip_idx_map_a.get(q_sha, 0),
        "tip_idx_b": tip_idx_map_b.get(q_sha, 0),
        "seq_a": mask_a.get(q_sha, q_seq),
        "seq_b": mask_b.get(q_sha, q_seq),
        "trim_a": trim_a.get(q_sha, q_seq),
        "trim_b": trim_b.get(q_sha, q_seq),
        "msa1_a": q_m1_a,
        "msa1_b": q_m1_b,
        "mafft_diffs": 0,
        "mask_flips": 0,
        "msa1_flips": sum(1 for i in range(L) if i < len(q_m1_a) and i < len(q_m1_b) and q_m1_a[i] != q_m1_b[i]),
    })

    shared_rows_temp: list[dict[str, Any]] = []
    for s in shared_ordered:
        sa_t = trim_a.get(s, "-" * L)
        sb_t = trim_b.get(s, "-" * L)
        sa_m = mask_a.get(s, "-" * L)
        sb_m = mask_b.get(s, "-" * L)
        sa_1 = msa1_a.get(s, "")
        sb_1 = msa1_b.get(s, "")
        m_diffs = sum(1 for i in range(L) if sa_t[i] != sb_t[i])
        k_flips = sum(1 for i in range(L) if sa_t[i] == sb_t[i] and sa_m[i] != sb_m[i])
        m1_flips = sum(1 for i in range(L) if i < len(sa_1) and i < len(sb_1) and sa_1[i] != sb_1[i])
        info = combined_meta[s]
        shared_rows_temp.append({
            "sha": s[:16],
            "target": info["target"],
            "seq_id_a": info.get("seq_id_a"),
            "seq_id_b": info.get("seq_id_b"),
            "status": "shared",
            "identity": info["identity"],
            "coverage": info["coverage"],
            "tip_idx_a": tip_idx_map_a.get(s, 9999),
            "tip_idx_b": tip_idx_map_b.get(s, 9999),
            "seq_a": sa_m,
            "seq_b": sb_m,
            "trim_a": sa_t,
            "trim_b": sb_t,
            "msa1_a": sa_1,
            "msa1_b": sb_1,
            "mafft_diffs": m_diffs,
            "mask_flips": k_flips,
            "msa1_flips": m1_flips,
        })

    shared_rows_temp.sort(key=lambda r: (-(r["mafft_diffs"] + r["mask_flips"] + r["msa1_flips"]), -r["identity"]))
    msa_rows.extend(shared_rows_temp)

    added_ordered = sorted(added_hom_shas, key=lambda s: combined_meta[s].get("evalue", 0.0))
    for s in added_ordered:
        info = combined_meta[s]
        msa_rows.append({
            "sha": s[:16],
            "target": info["target"],
            "seq_id_a": None,
            "seq_id_b": info.get("seq_id_b"),
            "status": "added",
            "identity": info["identity"],
            "coverage": info["coverage"],
            "tip_idx_a": 9999,
            "tip_idx_b": tip_idx_map_b.get(s, 9999),
            "seq_a": "",
            "seq_b": mask_b.get(s, "-" * L),
            "trim_a": "",
            "trim_b": trim_b.get(s, "-" * L),
            "msa1_a": "",
            "msa1_b": msa1_b.get(s, ""),
            "mafft_diffs": 0,
            "mask_flips": 0,
            "msa1_flips": 0,
        })

    dropped_ordered = sorted(dropped_hom_shas, key=lambda s: combined_meta[s].get("evalue", 0.0))
    for s in dropped_ordered:
        info = combined_meta[s]
        msa_rows.append({
            "sha": s[:16],
            "target": info["target"],
            "seq_id_a": info.get("seq_id_a"),
            "seq_id_b": None,
            "status": "dropped",
            "identity": info["identity"],
            "coverage": info["coverage"],
            "tip_idx_a": tip_idx_map_a.get(s, 9999),
            "tip_idx_b": 9999,
            "seq_a": mask_a.get(s, "-" * L),
            "seq_b": "",
            "trim_a": trim_a.get(s, "-" * L),
            "trim_b": "",
            "msa1_a": msa1_a.get(s, ""),
            "msa1_b": "",
            "mafft_diffs": 0,
            "mask_flips": 0,
            "msa1_flips": 0,
        })

    return {
        "accession": accession,
        "run_a_id": run_a_id,
        "run_b_id": run_b_id,
        "query_length": L,
        "query_sequence": q_seq,
        "homolog_diff": {
            "count_a": len(hom_shas_a),
            "count_b": len(hom_shas_b),
            "shared_count": len(shared_hom_shas),
            "added_count": len(added_hom_shas),
            "dropped_count": len(dropped_hom_shas),
            "jaccard": round(
                len(shared_hom_shas) / len(hom_shas_a | hom_shas_b), 4
            ) if (hom_shas_a | hom_shas_b) else 1.0,
        },
        "alignment_diff": {
            "untrimmed_cols_a": untrimmed_len_a,
            "untrimmed_cols_b": untrimmed_len_b,
            "trimmed_cols": L,
            "mean_depth_trimmed_a": round(sum(col_depth_trim_a) / L, 4),
            "mean_depth_trimmed_b": round(sum(col_depth_trim_b) / L, 4),
            "mean_depth_masked_a": round(sum(col_depth_mask_a) / L, 4),
            "mean_depth_masked_b": round(sum(col_depth_mask_b) / L, 4),
            "mean_masked_by_r_a": round(sum(col_masked_by_r_a) / L, 4),
            "mean_masked_by_r_b": round(sum(col_masked_by_r_b) / L, 4),
            "mean_entropy_a": round(sum(col_entropy_a) / L, 4),
            "mean_entropy_b": round(sum(col_entropy_b) / L, 4),
            "mean_tvd_ab": round(sum(col_tvd_ab) / L, 4),
            "shared_homolog_count": n_shared,
            "shared_total_cells": total_shared_cells,
            "shared_mafft_shifted_cells": total_mafft_shifted_cells,
            "shared_mafft_shift_pct": round((total_mafft_shifted_cells / total_shared_cells) * 100, 3) if total_shared_cells > 0 else 0.0,
            "shared_mask_flipped_cells": total_mask_flipped_cells,
            "shared_mask_flip_pct": round((total_mask_flipped_cells / total_shared_cells) * 100, 3) if total_shared_cells > 0 else 0.0,
            "shared_sequences_with_mafft_shift": sum(1 for r in shared_rows_temp if r["mafft_diffs"] > 0),
            "shared_sequences_with_mask_flip": sum(1 for r in shared_rows_temp if r["mask_flips"] > 0),
            "columns": {
                "depth_trimmed_a": col_depth_trim_a,
                "depth_trimmed_b": col_depth_trim_b,
                "depth_masked_a": col_depth_mask_a,
                "depth_masked_b": col_depth_mask_b,
                "masked_by_r_a": col_masked_by_r_a,
                "masked_by_r_b": col_masked_by_r_b,
                "entropy_a": col_entropy_a,
                "entropy_b": col_entropy_b,
                "tvd_ab": col_tvd_ab,
                "shared_mafft_shift": col_shared_mafft_shift,
                "shared_mask_flip": col_shared_mask_flip,
            },
            "msa_rows": msa_rows,
        },
        "tree_diff": tree_comparison,
        "is_candidate_pending": is_candidate_pending,
        "seed_b": seed_b,
        "available_seeds_b": list_run_tree_seeds(accession, run_b_id),
    }


def compute_or_load_msa_umap(
    accession: str,
    run_a_id: str = "baseline",
    run_b_id: str = "baseline",
    theta: float = 0.80,
    force_recompute: bool = False,
    cov_b: float | None = None,
    min_id_b: float | None = None,
    max_id_b: float | None = None,
    cap_strategy_b: str = "cluster",
    max_pairwise_id_b: float = 0.90,
) -> dict[str, Any]:
    """Calculate 2D UMAP sequence embedding, Neff redundancy weights, and connected component clusters (>= theta identity).

    Results are cached to disk in Data/checkpoints/<accession>/sim_runs/umap_<run_a>_<run_b>_<theta>.json
    for sub-10ms retrieval on subsequent requests.
    """
    cache_dir = CHECKPOINTS_DIR / accession / "sim_runs"
    cache_dir.mkdir(parents=True, exist_ok=True)

    if run_b_id == "candidate":
        c_cov = round(float(cov_b if cov_b is not None else 0.80), 2)
        c_min_id = round(float(min_id_b if min_id_b is not None else 0.30), 2)
        c_max_id = round(float(max_id_b if max_id_b is not None else 0.95), 2)
        c_cap = str(cap_strategy_b or "cluster")
        c_pw = round(float(max_pairwise_id_b if max_pairwise_id_b is not None else 0.90), 2)
        cache_file = cache_dir / f"umap_{run_a_id}_candidate_{int(c_cov*100)}_{int(c_min_id*100)}_{int(c_max_id*100)}_{c_cap}_{int(c_pw*100)}_{int(theta * 100)}.json"
        base_trim = CHECKPOINTS_DIR / accession / "msa" / f"{accession}_trimmed.fasta"
        latest_msa_mtime = base_trim.stat().st_mtime if base_trim.is_file() else 0.0
    else:
        cache_file = cache_dir / f"umap_{run_a_id}_{run_b_id}_{int(theta * 100)}.json"
        run_a_dir = _resolve_run_dir(accession, run_a_id)
        run_b_dir = _resolve_run_dir(accession, run_b_id)
        trim_a_file = run_a_dir / f"{accession}_trimmed.fasta"
        trim_b_file = run_b_dir / f"{accession}_trimmed.fasta"
        latest_msa_mtime = max(
            trim_a_file.stat().st_mtime if trim_a_file.is_file() else 0.0,
            trim_b_file.stat().st_mtime if trim_b_file.is_file() else 0.0,
        )

    if cache_file.is_file() and not force_recompute and cache_file.stat().st_mtime >= latest_msa_mtime:
        try:
            with cache_file.open("r", encoding="utf-8") as f:
                cached_d = json.load(f)
                if "pca_variance_ratio" in cached_d and len(cached_d.get("points", [])) > 0 and "x_pca" in cached_d["points"][0]:
                    return cached_d
        except Exception:
            pass

    import numpy as np
    import scipy.sparse.csgraph as csgraph
    import umap
    from sklearn.decomposition import PCA

    q_seq = get_query_sequence(accession)
    q_sha = hashlib.sha256(q_seq.encode("ascii")).hexdigest()
    L = len(q_seq)

    run_a_dir = _resolve_run_dir(accession, run_a_id)
    id2sha_a, meta_a = _load_run_hits(run_a_dir, accession, q_sha)

    def _load_seqs(run_dir: Path, id2sha: dict[str, str]) -> dict[str, str]:
        fasta_path = run_dir / f"{accession}_trimmed.fasta"
        if not fasta_path.is_file():
            fasta_path = run_dir / f"{accession}_MaskedMSA.fasta"
        if not fasta_path.is_file():
            return {}
        return {id2sha.get(h, h): s.upper() for h, s in parse_fasta_dict(fasta_path)}

    seqs_a = _load_seqs(run_a_dir, id2sha_a)

    if run_b_id == "candidate":
        pool = load_hit_pool(accession)
        c_cov = float(cov_b if cov_b is not None else 0.80)
        c_min_id = float(min_id_b if min_id_b is not None else 0.30)
        c_max_id = float(max_id_b if max_id_b is not None else 0.95)
        c_cap = str(cap_strategy_b or "cluster")
        c_pw = float(max_pairwise_id_b if max_pairwise_id_b is not None else 0.90)

        sel_b, _ = _select_homologs_from_pool(
            pool,
            min_coverage=c_cov,
            min_identity=c_min_id,
            max_identity=c_max_id,
            cap_strategy=c_cap,
            max_pairwise_id=c_pw,
        )
        seqs_b = {sha: r["_aligned_profile"].upper() for sha, r in sel_b.items() if r.get("_aligned_profile")}
        seqs_b[q_sha] = q_seq
        id2sha_b = {sha: sha for sha in sel_b}
        meta_b = {
            sha: {
                "sha256": sha,
                "target": r.get("target", sha),
                "source": r.get("source", "Hit"),
                "identity": round(float(r.get("identity", 0.0)), 4),
                "coverage": round(float(r.get("coverage", 0.0)), 4),
                "evalue": float(r.get("evalue", 0.0)),
                "seq_length": int(r.get("seq_length", 0)),
                "cluster_id": int(r.get("cluster_id", -1)),
                "cluster_rank": int(r.get("cluster_rank", -1)),
            }
            for sha, r in sel_b.items()
        }
        meta_b[q_sha] = {
            "sha256": q_sha,
            "target": f"query_{accession}",
            "source": "Query",
            "identity": 1.0,
            "coverage": 1.0,
            "evalue": 0.0,
            "seq_id": f"query_{accession}",
        }
    else:
        run_b_dir = _resolve_run_dir(accession, run_b_id)
        id2sha_b, meta_b = _load_run_hits(run_b_dir, accession, q_sha)
        seqs_b = _load_seqs(run_b_dir, id2sha_b)

    all_shas = set(seqs_a.keys()) | set(seqs_b.keys()) | {q_sha}
    seq_by_sha: dict[str, str] = {}
    for s in all_shas:
        seq_by_sha[s] = seqs_b.get(s) or seqs_a.get(s) or (q_seq if s == q_sha else "-" * L)

    ordered_shas = [q_sha] + [s for s in sorted(all_shas) if s != q_sha]
    M = len(ordered_shas)

    chars = np.array([[ord(c) for c in seq_by_sha[s]] for s in ordered_shas], dtype=np.uint8)
    gap_val = ord("-")

    chunk_size = 200
    sim = np.zeros((M, M), dtype=np.float32)
    for i in range(0, M, chunk_size):
        chunk = chars[i : i + chunk_size]
        matches = (chunk[:, None, :] == chars[None, :, :]) & (chunk[:, None, :] != gap_val)
        valid = (chunk[:, None, :] != gap_val) & (chars[None, :, :] != gap_val)
        denom = np.maximum(1, valid.sum(axis=2))
        sim[i : i + chunk_size] = matches.sum(axis=2) / denom

    dist = np.clip(1.0 - sim, 0.0, 1.0)
    np.fill_diagonal(dist, 0.0)

    adj = (sim >= theta).astype(np.int32)
    cluster_sizes = adj.sum(axis=1)
    weights = 1.0 / cluster_sizes
    neff_total = float(weights.sum())

    n_clusters, labels = csgraph.connected_components(adj, directed=False)

    indices_a = set(i for i, s in enumerate(ordered_shas) if s in seqs_a or s == q_sha)
    indices_b = set(i for i, s in enumerate(ordered_shas) if s in seqs_b or s == q_sha)

    idx_a_list = sorted(indices_a)
    sim_a = sim[np.ix_(idx_a_list, idx_a_list)]
    weights_a = 1.0 / (sim_a >= theta).sum(axis=1)
    neff_a = float(weights_a.sum())
    clusters_covered_a = len(set(labels[i] for i in idx_a_list))

    idx_b_list = sorted(indices_b)
    sim_b = sim[np.ix_(idx_b_list, idx_b_list)]
    weights_b = 1.0 / (sim_b >= theta).sum(axis=1)
    neff_b = float(weights_b.sum())
    clusters_covered_b = len(set(labels[i] for i in idx_b_list))

    reducer = umap.UMAP(n_neighbors=15, min_dist=0.15, metric="precomputed", random_state=42)
    coords = reducer.fit_transform(dist)

    c_min = coords.min(axis=0)
    c_max = coords.max(axis=0)
    span = np.maximum(1e-5, c_max - c_min)
    norm_coords = 0.05 + 0.90 * (coords - c_min) / span

    # Principal Component Analysis (PCA) on pairwise sequence identities
    pca = PCA(n_components=2, random_state=42)
    coords_pca = pca.fit_transform(sim)
    p_min = coords_pca.min(axis=0)
    p_max = coords_pca.max(axis=0)
    p_span = np.maximum(1e-5, p_max - p_min)
    norm_coords_pca = 0.05 + 0.90 * (coords_pca - p_min) / p_span
    pca_var = [
        round(float(pca.explained_variance_ratio_[0]) * 100, 2),
        round(float(pca.explained_variance_ratio_[1]) * 100, 2),
    ]

    points: list[dict[str, Any]] = []
    for i, s in enumerate(ordered_shas):
        meta = meta_b.get(s) or meta_a.get(s) or {}
        if s == q_sha:
            status = "query"
        elif i in indices_a and i in indices_b:
            status = "shared"
        elif i in indices_b:
            status = "added"
        else:
            status = "dropped"

        points.append({
            "sha256": s[:16],
            "full_sha": s,
            "target": meta.get("target", "query" if s == q_sha else f"seq_{s[:8]}"),
            "source": "Query" if s == q_sha else meta.get("source", "Unknown"),
            "status": status,
            "identity": round(float(meta.get("identity", 1.0 if s == q_sha else 0.0)), 4),
            "coverage": round(float(meta.get("coverage", 1.0 if s == q_sha else 0.0)), 4),
            "evalue": float(meta.get("evalue", 0.0)),
            "x": round(float(norm_coords[i, 0]), 4),
            "y": round(float(norm_coords[i, 1]), 4),
            "x_umap": round(float(norm_coords[i, 0]), 4),
            "y_umap": round(float(norm_coords[i, 1]), 4),
            "x_pca": round(float(norm_coords_pca[i, 0]), 4),
            "y_pca": round(float(norm_coords_pca[i, 1]), 4),
            "neff_weight": round(float(weights[i]), 4),
            "cluster_size": int(cluster_sizes[i]),
            "cluster_id": int(labels[i]),
            "in_a": i in indices_a,
            "in_b": i in indices_b,
        })

    unique, counts = np.unique(labels, return_counts=True)

    result = {
        "accession": accession,
        "run_a_id": run_a_id,
        "run_b_id": run_b_id,
        "theta": theta,
        "query_length": L,
        "total_sequences": M,
        "neff_total": round(neff_total, 2),
        "neff_a": round(neff_a, 2),
        "neff_b": round(neff_b, 2),
        "neff_l_a": round(neff_a / max(1, L), 3),
        "neff_l_b": round(neff_b / max(1, L), 3),
        "delta_neff": round(neff_b - neff_a, 2),
        "total_clusters": int(n_clusters),
        "clusters_covered_a": clusters_covered_a,
        "clusters_covered_b": clusters_covered_b,
        "shared_count": len(indices_a & indices_b),
        "added_count": len(indices_b - indices_a),
        "dropped_count": len(indices_a - indices_b),
        "largest_cluster_size": int(counts.max()),
        "singletons_count": int((counts == 1).sum()),
        "multi_seq_clusters_count": int((counts > 1).sum()),
        "pca_variance_ratio": pca_var,
        "points": points,
    }

    try:
        with cache_file.open("w", encoding="utf-8") as f:
            json.dump(result, f)
    except Exception:
        pass

    return result

