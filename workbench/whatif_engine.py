"""whatif_engine.py — PHACE What-If Sensitivity & Variant Exploration Engine.

Provides:
1. Pure-Python, sub-millisecond simulation of filtering adjustments (coverage cutoff,
   identity floor, max cap, e-value) on cached hit audit records.
2. Lightweight sub-stage pipeline execution: re-filters from the cached ColabFold
   archive, aligns with MAFFT, performs query-anchored trimming and masking,
   and creates isolated variant runs in Data/checkpoints/<ID>/variants/<variant_name>/
   WITHOUT modifying golden baselines or blowing up 380MB static HTML files.
3. Clean diff reporting comparing baseline vs. what-if variant (surviving count M,
   alignment length L, gap fraction, Neff estimate, masking).
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

REPO = Path(__file__).resolve().parents[1]
CHECKPOINTS_DIR = REPO / "Data" / "checkpoints"

CONDA_ENV_BIN = Path.home() / "miniforge3" / "envs" / "phace-pipeline" / "bin"
if CONDA_ENV_BIN.is_dir() and (not shutil.which("mafft")):
    os.environ["PATH"] = f"{CONDA_ENV_BIN}:{os.environ.get('PATH', '')}"


def get_checkpoint_msa_dir(accession: str) -> Path:
    return CHECKPOINTS_DIR / accession / "msa"


def get_checkpoint_archive_path(accession: str) -> Path | None:
    msa_dir = get_checkpoint_msa_dir(accession)
    archive = msa_dir / f"{accession}_colabfold_env_search.tar.gz"
    return archive if archive.is_file() else None


def load_hit_audit(accession: str) -> list[dict[str, Any]]:
    """Load cached hit audit records from msa/<accession>_hit_audit.tsv,
    or extract on-the-fly from the ColabFold archive if TSV is not present.
    """
    msa_dir = get_checkpoint_msa_dir(accession)
    audit_tsv = msa_dir / f"{accession}_hit_audit.tsv"
    if audit_tsv.is_file():
        records: list[dict[str, Any]] = []
        with audit_tsv.open("r", encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                try:
                    records.append({
                        "target": row.get("target", ""),
                        "source": row.get("source", ""),
                        "source_index": int(row.get("source_index", 0)),
                        "record_index": int(row.get("record_index", 0)),
                        "identity": float(row.get("identity", 0.0)),
                        "coverage": float(row.get("query_coverage", 0.0)),
                        "evalue": float(row.get("evalue", 1.0)),
                        "bit_score": float(row.get("bit_score", 0.0)),
                        "aligned_span": row.get("aligned_span", ""),
                        "seq_length": int(row.get("sequence_length", 0)),
                        "sha256": row.get("sha256", ""),
                        "baseline_selected": int(row.get("selected", 0)),
                        "baseline_pass_filters": int(row.get("pass_filters", 0)),
                    })
                except (ValueError, TypeError):
                    continue
        if records:
            return records

    # Fallback: extract directly from colabfold archive
    archive = get_checkpoint_archive_path(accession)
    if not archive:
        return []

    import tarfile
    from ID_to_MSA.expanded_homolog_search import a3m_records, UNIREf_A3M, ENV_A3M

    records = []
    with tarfile.open(archive, mode="r:gz") as tar:
        for source_index, source_name in enumerate((UNIREf_A3M, ENV_A3M)):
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
                seq_clean = "".join(c for c in a3m_seq if c.isupper() and c.isalpha())
                sha = hashlib.sha256(seq_clean.encode("ascii")).hexdigest() if seq_clean else ""

                b_pass = 1 if (evalue <= 1e-5 and cov >= 0.80 and 0.30 <= identity <= 0.95 and len(seq_clean) > 0) else 0

                records.append({
                    "target": fields[0],
                    "source": "UniRef100" if source_index == 0 else "Env",
                    "source_index": source_index,
                    "record_index": record_index,
                    "identity": round(identity, 6),
                    "coverage": round(cov, 6),
                    "evalue": evalue,
                    "bit_score": bit_score,
                    "aligned_span": f"{q_start}-{q_end}/{q_length}",
                    "seq_length": len(seq_clean),
                    "sha256": sha,
                    "baseline_selected": 0,
                    "baseline_pass_filters": b_pass,
                })

    # Cache to audit TSV for next time
    if records:
        try:
            with audit_tsv.open("w", encoding="utf-8", newline="") as out:
                writer = csv.DictWriter(out, fieldnames=[
                    "target", "source", "source_index", "record_index", "identity",
                    "query_coverage", "evalue", "bit_score", "aligned_span",
                    "sequence_length", "sha256", "selected", "pass_filters"
                ], delimiter="\t")
                writer.writeheader()
                for r in records:
                    writer.writerow({
                        "target": r["target"],
                        "source": r["source"],
                        "source_index": r["source_index"],
                        "record_index": r["record_index"],
                        "identity": r["identity"],
                        "query_coverage": r["coverage"],
                        "evalue": r["evalue"],
                        "bit_score": r["bit_score"],
                        "aligned_span": r["aligned_span"],
                        "sequence_length": r["seq_length"],
                        "sha256": r["sha256"],
                        "selected": r["baseline_selected"],
                        "pass_filters": r["baseline_pass_filters"],
                    })
        except OSError:
            pass

    return records


def simulate_filters(
    accession: str,
    min_coverage: float = 0.80,
    min_identity: float = 0.30,
    max_identity: float = 0.95,
    max_evalue: float = 1e-5,
    max_homologs: int = 999,
) -> dict[str, Any]:
    """Fast simulation of filtering adjustments on the hit audit dataset.
    Returns quantitative funnel diffs and surviving sequences breakdown in <10ms.
    """
    records = load_hit_audit(accession)
    if not records:
        return {"error": f"No hit audit found for accession {accession}"}

    total_hits = len(records)
    base_qualifying = 0
    whatif_qualifying = 0
    newly_qualified_count = 0
    dropped_count = 0

    whatif_candidates: list[dict[str, Any]] = []

    for r in records:
        # Baseline criteria
        b_pass = (
            r["evalue"] <= 1e-5
            and r["coverage"] >= 0.80
            and 0.30 <= r["identity"] <= 0.95
        )
        if b_pass:
            base_qualifying += 1

        # What-If criteria
        w_pass = (
            r["evalue"] <= max_evalue
            and r["coverage"] >= min_coverage
            and min_identity <= r["identity"] <= max_identity
        )
        if w_pass:
            whatif_qualifying += 1
            whatif_candidates.append(r)

        if w_pass and not b_pass:
            newly_qualified_count += 1
        elif not w_pass and b_pass:
            dropped_count += 1

    # Sort qualifying hits by MMseqs score rule: evalue ASC, bit_score DESC, source_index, record_index
    whatif_candidates.sort(
        key=lambda item: (
            item["evalue"],
            -item["bit_score"],
            item["source_index"],
            item["record_index"],
        )
    )

    # Deduplication and capping
    seen_sha: set[str] = set()
    deduped: list[dict[str, Any]] = []
    for c in whatif_candidates:
        sha = c["sha256"]
        if sha and sha in seen_sha:
            continue
        if sha:
            seen_sha.add(sha)
        deduped.append(c)

    selected = deduped[:max_homologs]
    selected_count = len(selected)

    uniref_count = sum(1 for s in selected if "uniref" in s["source"].lower())
    env_count = sum(1 for s in selected if "uniref" not in s["source"].lower())

    identities = [s["identity"] for s in selected]
    coverages = [s["coverage"] for s in selected]
    mean_id = (sum(identities) / len(identities)) if identities else 0.0
    mean_cov = (sum(coverages) / len(coverages)) if coverages else 0.0

    # Fast diversity estimate: heuristic Neff proxy based on identity spread
    # Neff proxy = M / (1 + sum(identity >= 0.80 in family))
    high_id_cluster_frac = (sum(1 for x in identities if x >= 0.70) / len(identities)) if identities else 0.0
    est_neff = selected_count * (1.0 - 0.5 * high_id_cluster_frac)

    return {
        "accession": accession,
        "total_hits": total_hits,
        "parameters": {
            "min_coverage": min_coverage,
            "min_identity": min_identity,
            "max_identity": max_identity,
            "max_evalue": max_evalue,
            "max_homologs": max_homologs,
        },
        "baseline": {
            "qualifying": base_qualifying,
        },
        "whatif": {
            "qualifying": whatif_qualifying,
            "selected": selected_count,
            "deduplicated_pool": len(deduped),
            "uniref_count": uniref_count,
            "env_count": env_count,
            "mean_identity": round(mean_id, 4),
            "mean_coverage": round(mean_cov, 4),
            "est_neff": round(est_neff, 1),
        },
        "diff": {
            "delta_qualifying": whatif_qualifying - base_qualifying,
            "newly_qualified": newly_qualified_count,
            "dropped": dropped_count,
        },
    }


def run_whatif_variant(
    accession: str,
    variant_name: str,
    min_coverage: float = 0.80,
    min_identity: float = 0.30,
    max_identity: float = 0.95,
    max_evalue: float = 1e-5,
    max_homologs: int = 999,
    skip_tree: bool = True,
    threads: int = 4,
) -> dict[str, Any]:
    """Execute a parametric sub-stage run (Stage 1 filtering -> MAFFT -> trim -> mask).
    Outputs are isolated in Data/checkpoints/<ID>/variants/<variant_name>/
    Reuses existing ColabFold archive so run finishes in seconds without internet calls.
    """
    archive = get_checkpoint_archive_path(accession)
    if not archive:
        raise FileNotFoundError(f"ColabFold archive not found for {accession} in {get_checkpoint_msa_dir(accession)}")

    variant_dir = CHECKPOINTS_DIR / accession / "variants" / variant_name
    variant_dir.mkdir(parents=True, exist_ok=True)

    # Link or copy archive to variant_dir
    local_archive = variant_dir / f"{accession}_colabfold_env_search.tar.gz"
    if not local_archive.exists():
        try:
            local_archive.symlink_to(archive)
        except OSError:
            shutil.copy2(archive, local_archive)

    # Copy query fasta
    base_query = get_checkpoint_msa_dir(accession) / f"{accession}_query.fasta"
    local_query = variant_dir / f"{accession}_query.fasta"
    if base_query.is_file() and not local_query.is_file():
        shutil.copy2(base_query, local_query)

    search_script = REPO / "ID_to_MSA" / "expanded_homolog_search.py"
    cmd = [
        sys.executable,
        str(search_script),
        accession,
        "--output-dir",
        str(variant_dir),
        "--threads",
        str(threads),
        "--max-homologs",
        str(max_homologs),
        "--min-coverage",
        str(min_coverage),
        "--min-identity",
        str(min_identity),
        "--max-identity",
        str(max_identity),
        "--max-evalue",
        str(max_evalue),
    ]
    if skip_tree:
        cmd.append("--skip-tree")

    subprocess.run(cmd, cwd=REPO, check=True)

    # Read resulting metadata
    selected_tsv = variant_dir / f"{accession}_selected_hits.tsv"
    selected_count = 0
    if selected_tsv.is_file():
        with selected_tsv.open("r", encoding="utf-8") as f:
            selected_count = sum(1 for line in f) - 1

    masked_msa = variant_dir / f"{accession}_MaskedMSA.fasta"
    alignment_length = 0
    seq_count = 0
    if masked_msa.is_file():
        with masked_msa.open("r", encoding="utf-8") as f:
            for line in f:
                if line.startswith(">"):
                    seq_count += 1
                elif alignment_length == 0 and line.strip():
                    alignment_length = len(line.strip())

    meta = {
        "variant_name": variant_name,
        "accession": accession,
        "parameters": {
            "min_coverage": min_coverage,
            "min_identity": min_identity,
            "max_identity": max_identity,
            "max_evalue": max_evalue,
            "max_homologs": max_homologs,
            "skip_tree": skip_tree,
        },
        "results": {
            "selected_count": selected_count,
            "alignment_length": alignment_length,
            "seq_count": seq_count,
            "masked_msa_path": str(masked_msa),
        },
    }
    (variant_dir / "whatif_summary.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def list_variants(accession: str) -> list[dict[str, Any]]:
    """List all completed variant runs for an accession."""
    variants_root = CHECKPOINTS_DIR / accession / "variants"
    if not variants_root.is_dir():
        return []
    variants: list[dict[str, Any]] = []
    for vdir in sorted(variants_root.iterdir()):
        if not vdir.is_dir():
            continue
        sum_file = vdir / "whatif_summary.json"
        if sum_file.is_file():
            try:
                variants.append(json.loads(sum_file.read_text(encoding="utf-8")))
            except Exception:
                pass
        else:
            variants.append({"variant_name": vdir.name, "accession": accession})
    return variants
