#!/usr/bin/env python3
"""Build expanded-search MSAs and trees using the ColabFold MMseqs2 API."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np


API_ROOT = "https://api.colabfold.com"
UNIPROT_ROOT = "https://rest.uniprot.org/uniprotkb"
ENV_A3M = "bfd.mgnify30.metaeuk30.smag30.a3m"
UNIREf_A3M = "uniref.a3m"
USER_AGENT = "PHACE-expanded-search/1.0"
ID_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
ALPHABET_PROTEIN = "-ACDEFGHIKLMNPQRSTVWY"
CHAR_TO_INT = {c: i for i, c in enumerate(ALPHABET_PROTEIN)}

CONDA_ENV_BIN = Path.home() / "miniforge3" / "envs" / "phace-pipeline" / "bin"
if CONDA_ENV_BIN.is_dir() and (not shutil.which("mafft")):
    os.environ["PATH"] = f"{CONDA_ENV_BIN}:{os.environ.get('PATH', '')}"


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    sequence: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(sequence)))
            header, sequence = line[1:], []
        elif line:
            if header is None:
                raise ValueError("FASTA sequence data precedes its first header.")
            sequence.append(line)
    if header is not None:
        records.append((header, "".join(sequence)))
    return records


def fetch_query(accession: str) -> str:
    request = Request(
        f"{UNIPROT_ROOT}/{accession}.fasta",
        headers={"User-Agent": USER_AGENT},
    )
    try:
        with urlopen(request, timeout=30) as response:
            records = parse_fasta(response.read().decode("utf-8"))
    except (HTTPError, URLError, TimeoutError) as error:
        raise RuntimeError(f"Could not fetch UniProt sequence for {accession}: {error}") from error
    if len(records) != 1 or not records[0][1]:
        raise RuntimeError(f"UniProt returned no single protein sequence for {accession}.")
    return records[0][1].upper()


def api_json(path: str, *, form: dict[str, str] | None = None) -> dict[str, object]:
    data = urlencode(form).encode("utf-8") if form is not None else None
    request = Request(
        f"{API_ROOT}/{path}",
        data=data,
        headers={"User-Agent": USER_AGENT},
    )
    try:
        with urlopen(request, timeout=30) as response:
            payload = json.loads(response.read().decode("utf-8"))
    except (HTTPError, URLError, TimeoutError, json.JSONDecodeError) as error:
        raise RuntimeError(f"ColabFold API request failed at {path}: {error}") from error
    if not isinstance(payload, dict):
        raise RuntimeError(f"ColabFold API returned an unexpected response at {path}.")
    return payload


def download_archive(job_id: str, archive_path: Path) -> None:
    request = Request(
        f"{API_ROOT}/result/download/{job_id}",
        headers={"User-Agent": USER_AGENT},
    )
    try:
        with urlopen(request, timeout=180) as response:
            archive_bytes = response.read()
        with tarfile.open(fileobj=io.BytesIO(archive_bytes), mode="r:gz") as archive:
            names = {Path(member.name).name for member in archive.getmembers()}
            if UNIREf_A3M not in names or ENV_A3M not in names:
                raise RuntimeError(
                    "ColabFold archive is missing its UniRef or environmental A3M."
                )
    except (HTTPError, URLError, TimeoutError, tarfile.TarError) as error:
        raise RuntimeError(f"Could not download/validate ColabFold results: {error}") from error
    archive_path.write_bytes(archive_bytes)


def run_search(sequence: str, archive_path: Path, timeout_seconds: int) -> str:
    query = f">101\n{sequence}\n"
    deadline = time.monotonic() + timeout_seconds
    retries = 0
    while True:
        result = api_json("ticket/msa", form={"q": query, "mode": "env"})
        status = result.get("status")
        if status in {"RATELIMIT", "UNKNOWN"}:
            retries += 1
            if retries > 20:
                raise RuntimeError(f"ColabFold repeatedly returned {status} for the submission.")
            delay = 30 if status == "RATELIMIT" else 10
            print(f"ColabFold returned {status}; retrying in {delay} seconds.", file=sys.stderr)
            time.sleep(delay)
            continue
        if status in {"ERROR", "MAINTENANCE"}:
            raise RuntimeError(f"ColabFold rejected the search: {status}")
        job_id = result.get("id")
        if not isinstance(job_id, str) or not job_id:
            raise RuntimeError(f"ColabFold returned no job ID: {result}")
        break

    while True:
        if time.monotonic() >= deadline:
            raise TimeoutError(f"ColabFold job {job_id} did not finish before the timeout.")
        time.sleep(10)
        result = api_json(f"ticket/{job_id}")
        status = result.get("status")
        print(f"ColabFold job {job_id}: {status}", file=sys.stderr)
        if status == "COMPLETE":
            download_archive(job_id, archive_path)
            return job_id
        if status in {"ERROR", "MAINTENANCE"}:
            raise RuntimeError(f"ColabFold job {job_id} failed: {status}")


def a3m_records(archive: tarfile.TarFile, expected_name: str) -> list[tuple[str, str]]:
    member = next(
        (
            item
            for item in archive.getmembers()
            if Path(item.name).name == expected_name and item.isfile()
        ),
        None,
    )
    if member is None:
        raise RuntimeError(f"Search archive does not contain {expected_name}.")
    stream = archive.extractfile(member)
    if stream is None:
        raise RuntimeError(f"Could not read {expected_name} from search archive.")
    return parse_fasta(stream.read().decode("utf-8"))


def _seqs_to_int_matrix(seqs: list[str], expected_len: int) -> np.ndarray:
    """Convert profile-aligned sequences of length `expected_len` to an int8 matrix for fast pairwise comparison."""
    lut = np.zeros(256, dtype=np.int8)
    for c, idx in CHAR_TO_INT.items():
        lut[ord(c)] = idx
    normalized = [
        s[:expected_len].ljust(expected_len, "-") if len(s) != expected_len else s
        for s in seqs
    ]
    raw = np.frombuffer("".join(normalized).encode("ascii", errors="replace"), dtype=np.uint8).reshape(len(seqs), expected_len)
    return lut[raw]


def iterative_cluster_cap(
    query_sequence: str,
    deduplicated_hits: list[dict[str, object]],
    max_homologs: int,
    max_pairwise_id: float = 0.90,
    cluster_id: float = 0.65,
) -> list[dict[str, object]]:
    """Select up to `max_homologs` homologs using EVcouplings-style pairwise redundancy filtering
    combined with round-robin (iterative) sampling across evolutionary clusters.

    Key regulation rules so shallow proteins are never starved and threshold changes remain monotonic:
    1. If the total number of passing deduplicated hits is already <= `max_homologs`, NO sequences
       are dropped; all passing hits are kept and annotated with their cluster IDs.
    2. Otherwise (> `max_homologs` candidates):
       - Candidates are grouped into evolutionary clusters at `cluster_id` (default 65% pairwise ID)
         while holding out near-clones (>= `max_pairwise_id`, default 90% pairwise ID) into an overflow pool.
       - Round-robin (iterative) sampling picks the 1st member of every cluster, then 2nd member of
         every cluster, etc., up to `max_homologs`.
       - If the primary round-robin selection has fewer than `max_homologs` sequences, it backfills
         from the near-clone overflow pool in cluster round-robin order until reaching `max_homologs`.
    """
    if not deduplicated_hits or max_homologs <= 0:
        return []

    L = len(query_sequence)
    profile_seqs = [query_sequence] + [str(h.get("_aligned_profile", h["sequence"])) for h in deduplicated_hits]
    mat_int = _seqs_to_int_matrix(profile_seqs, L)
    non_gap = (mat_int != 0)
    L_seq = np.maximum(np.sum(non_gap, axis=1).astype(np.float32), 1.0)

    # Index 0 in mat_int is the query; indices 1..N correspond to deduplicated_hits[0..N-1]
    cluster_reps = [0]
    clusters: list[list[int]] = [[]]          # primary (<max_pairwise_id) members per cluster
    overflow_clusters: list[list[int]] = [[]] # near-clone (>=max_pairwise_id) members per cluster

    for mat_idx in range(1, len(profile_seqs)):
        seq_i = mat_int[mat_idx]
        ng_i = non_gap[mat_idx]
        len_i = L_seq[mat_idx]

        rep_mat = mat_int[cluster_reps]
        sims = np.sum((rep_mat == seq_i) & ng_i, axis=1) / len_i
        best_c = int(np.argmax(sims))
        best_sim = float(sims[best_c])

        if best_sim >= max_pairwise_id:
            overflow_clusters[best_c].append(mat_idx)
            continue
        elif best_sim >= cluster_id:
            c_members = clusters[best_c]
            if c_members:
                mem_mat = mat_int[c_members]
                mem_sims = np.sum((mem_mat == seq_i) & ng_i, axis=1) / len_i
                if np.any(mem_sims >= max_pairwise_id):
                    overflow_clusters[best_c].append(mat_idx)
                    continue
            clusters[best_c].append(mat_idx)
        else:
            cluster_reps.append(mat_idx)
            clusters.append([mat_idx])
            overflow_clusters.append([])

    # Annotate cluster assignment and within-cluster rank on all hits (primary first, then overflow)
    mat_idx_to_cluster: dict[int, tuple[int, int]] = {}
    for c_id in range(len(clusters)):
        rank = 0
        for m_idx in clusters[c_id]:
            rank += 1
            mat_idx_to_cluster[m_idx] = (c_id, rank)
        for m_idx in overflow_clusters[c_id]:
            rank += 1
            mat_idx_to_cluster[m_idx] = (c_id, rank)

    # Rule 1: If total passing candidates <= max_homologs, keep ALL of them (never drop homologs when under cap)
    if len(deduplicated_hits) <= max_homologs:
        selected_mat_indices = list(range(1, len(deduplicated_hits) + 1))
    else:
        # Rule 2a: Primary round-robin selection across clusters (diverse representatives < max_pairwise_id)
        selected_mat_indices = []
        round_idx = 0
        while len(selected_mat_indices) < max_homologs:
            added = False
            for c in clusters:
                if round_idx < len(c):
                    selected_mat_indices.append(c[round_idx])
                    added = True
                    if len(selected_mat_indices) >= max_homologs:
                        break
            if not added:
                break
            round_idx += 1

        # Rule 2b: Backfill from overflow_clusters in round-robin order if primary pool < max_homologs
        if len(selected_mat_indices) < max_homologs:
            round_idx = 0
            while len(selected_mat_indices) < max_homologs:
                added = False
                for oc in overflow_clusters:
                    if round_idx < len(oc):
                        selected_mat_indices.append(oc[round_idx])
                        added = True
                        if len(selected_mat_indices) >= max_homologs:
                            break
                if not added:
                    break
                round_idx += 1

    selected_hits: list[dict[str, object]] = []
    selected_set = set(selected_mat_indices)
    for mat_idx, hit in enumerate(deduplicated_hits, start=1):
        audit_rec = hit.get("_audit_rec")
        c_id, c_rank = mat_idx_to_cluster.get(mat_idx, (-1, -1))
        hit["cluster_id"] = c_id
        hit["cluster_rank"] = c_rank
        if audit_rec is not None:
            audit_rec["cluster_id"] = c_id
            audit_rec["cluster_rank"] = c_rank
            if mat_idx in selected_set:
                audit_rec["pass_cap"] = 1
                audit_rec["selected"] = 1
            else:
                audit_rec["pass_cap"] = 0
                audit_rec["selected"] = 0

    for mat_idx in selected_mat_indices:
        selected_hits.append(deduplicated_hits[mat_idx - 1])

    return selected_hits


def filter_hits(
    archive_path: Path,
    query_sequence: str,
    max_homologs: int,
    min_coverage: float = 0.80,
    min_identity: float = 0.30,
    max_identity: float = 0.95,
    max_evalue: float = 1e-5,
    cap_strategy: str = "cluster",
    max_pairwise_id: float = 0.90,
    cluster_id: float = 0.65,
) -> tuple[list[dict[str, object]], int, list[dict[str, object]]]:
    """Parse ColabFold A3M archive, evaluate independent filtering criteria, and return:
    (kept_homologs, qualifying_count, all_audit_records).
    """
    candidates: list[dict[str, object]] = []
    all_audit_records: list[dict[str, object]] = []
    with tarfile.open(archive_path, mode="r:gz") as archive:
        for source_index, source_name in enumerate((UNIREf_A3M, ENV_A3M)):
            for record_index, (header, a3m_sequence) in enumerate(
                a3m_records(archive, source_name)
            ):
                fields = header.split("\t")
                if len(fields) == 1:
                    continue
                if len(fields) < 10:
                    raise RuntimeError(f"Malformed MMseqs hit metadata: {header}")
                try:
                    bit_score = float(fields[1])
                    identity = float(fields[2])
                    evalue = float(fields[3])
                    query_start, query_end, query_length = map(int, fields[4:7])
                except ValueError as error:
                    raise RuntimeError(f"Malformed MMseqs hit metadata: {header}") from error
                if query_length <= 0 or query_end < query_start:
                    raise RuntimeError(f"Invalid query coordinates in MMseqs hit: {header}")
                query_coverage = (query_end - query_start + 1) / query_length
                sequence = "".join(
                    char for char in a3m_sequence if char.isupper() and char.isalpha()
                )
                aligned_profile = "".join(
                    char for char in a3m_sequence if (char.isupper() or char == "-") and char != "."
                )

                # Independent filter criteria
                pass_evalue = 1 if evalue <= max_evalue else 0
                pass_coverage = 1 if query_coverage >= min_coverage else 0
                pass_identity_low = 1 if identity >= min_identity else 0
                pass_identity_high = 1 if identity <= max_identity else 0
                pass_filters = 1 if (
                    pass_evalue and pass_coverage and pass_identity_low and pass_identity_high and len(sequence) > 0
                ) else 0

                audit_rec = {
                    "target": fields[0],
                    "source": source_name,
                    "source_index": source_index,
                    "record_index": record_index,
                    "identity": f"{identity:.6f}",
                    "evalue": f"{evalue:.6g}",
                    "bit_score": f"{bit_score:.2f}",
                    "query_start": query_start,
                    "query_end": query_end,
                    "query_length": query_length,
                    "aligned_span": f"{query_start}-{query_end}/{query_length}",
                    "query_coverage": f"{query_coverage:.6f}",
                    "pass_evalue": pass_evalue,
                    "pass_coverage": pass_coverage,
                    "pass_identity_low": pass_identity_low,
                    "pass_identity_high": pass_identity_high,
                    "pass_filters": pass_filters,
                    "is_duplicate": 0,
                    "pass_cap": 0,
                    "selected": 0,
                    "cluster_id": -1,
                    "cluster_rank": -1,
                    "sequence_length": len(sequence),
                    "sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest() if sequence else "",
                    "_sequence": sequence,
                }
                all_audit_records.append(audit_rec)

                if pass_filters:
                    candidates.append(
                        {
                            "target": fields[0],
                            "sequence": sequence,
                            "_aligned_profile": aligned_profile,
                            "identity": identity,
                            "evalue": evalue,
                            "query_coverage": query_coverage,
                            "bit_score": bit_score,
                            "source": source_name,
                            "source_index": source_index,
                            "record_index": record_index,
                            "_audit_rec": audit_rec,
                        }
                    )

    deduplicated: list[dict[str, object]] = []
    seen = {query_sequence}
    for hit in sorted(
        candidates,
        key=lambda item: (
            float(item["evalue"]),
            -float(item["bit_score"]),
            int(item["source_index"]),
            int(item["record_index"]),
        ),
    ):
        sequence = str(hit["sequence"])
        audit_rec = hit.get("_audit_rec")
        if sequence in seen:
            if audit_rec is not None:
                audit_rec["is_duplicate"] = 1
            continue
        seen.add(sequence)
        if audit_rec is not None:
            audit_rec["is_duplicate"] = 0
        deduplicated.append(hit)

    if cap_strategy == "cluster":
        selected_homologs = iterative_cluster_cap(
            query_sequence,
            deduplicated,
            max_homologs=max_homologs,
            max_pairwise_id=max_pairwise_id,
            cluster_id=cluster_id,
        )
    else:
        for idx, hit in enumerate(deduplicated):
            audit_rec = hit.get("_audit_rec")
            if audit_rec is not None:
                if idx < max_homologs:
                    audit_rec["pass_cap"] = 1
                    audit_rec["selected"] = 1
                else:
                    audit_rec["pass_cap"] = 0
                    audit_rec["selected"] = 0
        selected_homologs = deduplicated[:max_homologs]

    # Clean internal temporary keys from audit records and candidate dicts
    for rec in all_audit_records:
        rec.pop("_sequence", None)
    for hit in deduplicated:
        hit.pop("_aligned_profile", None)

    return selected_homologs, len(candidates), all_audit_records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as output:
        for header, sequence in records:
            output.write(f">{header}\n")
            for start in range(0, len(sequence), 80):
                output.write(f"{sequence[start : start + 80]}\n")


def trim_to_query(aligned_records: list[tuple[str, str]], query_header: str) -> list[tuple[str, str]]:
    """Trim alignment by keeping only columns where the query sequence has a residue.
    
    This preserves 100% of the query protein's sequence without amputating terminal
    or internal residues, ensuring exact 1:1 coordinate matching with wild-type structures
    and preventing premature start-codon masking.
    """
    query_record = next(
        (seq for hdr, seq in aligned_records if hdr.split()[0] == query_header),
        None,
    )
    if query_record is None:
        raise ValueError(f"Query sequence '{query_header}' not found in alignment.")
    keep_indices = [i for i, char in enumerate(query_record) if char not in "-."]
    trimmed: list[tuple[str, str]] = []
    for hdr, seq in aligned_records:
        subseq = "".join(seq[i] for i in keep_indices)
        subseq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY-]", "-", subseq.upper())
        trimmed.append((hdr, subseq))
    return trimmed


def run_logged(command: list[str], log_path: Path, *, stdout_path: Path | None = None) -> None:
    with log_path.open("w", encoding="utf-8") as log:
        if stdout_path is None:
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT, text=True)
        else:
            with stdout_path.open("w", encoding="utf-8") as output:
                subprocess.run(command, check=True, stdout=output, stderr=log, text=True)


def require_executable(executable: str) -> str:
    resolved = shutil.which(executable)
    if resolved is None:
        raise RuntimeError(f"Required executable not found on PATH: {executable}")
    return resolved


def find_iqtree_bin(custom_path: str | None = None) -> str:
    """Locate IQ-TREE executable, resolving wrapper scripts to actual binary."""
    candidates = []
    if custom_path:
        candidates.append(Path(custom_path))
    if os.environ.get("IQTREE_BIN"):
        candidates.append(Path(os.environ["IQTREE_BIN"]))
    if os.environ.get("IQTREE2_BIN"):
        candidates.append(Path(os.environ["IQTREE2_BIN"]))

    repo_root = Path(__file__).resolve().parents[1]
    bundled_dir = repo_root / "iqtree-3.1.4-Linux" / "bin"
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
            # If cand is the bash wrapper script, resolve to the underlying binary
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

    raise RuntimeError(
        "IQ-TREE executable not found. Please install IQ-TREE or provide --iqtree-bin."
    )


def get_iqtree_version(iqtree_bin: str) -> str:
    """Extract IQ-TREE version string."""
    try:
        proc = subprocess.run([iqtree_bin, "--version"], capture_output=True, text=True, timeout=10)
        out = proc.stdout.strip() or proc.stderr.strip()
        first_line = out.splitlines()[0] if out else "Unknown version"
        return first_line
    except Exception as e:
        return f"Unknown version ({e})"


def midpoint_root_tree(tree_path: Path, allow_unrooted: bool = False) -> str:
    """Root the tree at its evolutionary midpoint using ete3.
    
    Returns rooting status string: 'midpoint-rooted' or 'unrooted'.
    If ete3 is missing or fails, raises RuntimeError loudly unless allow_unrooted=True.
    """
    try:
        from ete3 import Tree
    except ImportError as e:
        if allow_unrooted:
            print(f"Warning: ete3 not available, tree left unrooted: {e}", file=sys.stderr)
            return "unrooted"
        raise RuntimeError(
            f"ete3 is required for phylogenetic tree midpoint rooting: {e}. "
            "Ensure ete3 (and legacy-cgi on Python 3.13+) is installed or specify --allow-unrooted."
        ) from e

    try:
        t = Tree(str(tree_path))
        mid = t.get_midpoint_outgroup()
        if mid is not None:
            t.set_outgroup(mid)
            t.write(outfile=str(tree_path))
            return "midpoint-rooted"
        else:
            if allow_unrooted:
                print("Warning: tree midpoint outgroup could not be determined; tree left unrooted.", file=sys.stderr)
                return "unrooted"
            raise RuntimeError(f"Midpoint rooting failed: Tree midpoint outgroup could not be determined for {tree_path}.")
    except Exception as e:
        if allow_unrooted:
            print(f"Warning: midpoint rooting failed ({e}); tree left unrooted.", file=sys.stderr)
            return "unrooted"
        raise RuntimeError(f"Midpoint rooting failed for {tree_path}: {e}") from e


def check_prerequisites(
    mafft_bin: str,
    trimal_bin: str = "trimal",
    tree_method: str = "iqtree",
    fasttree_bin: str = "FastTree",
    iqtree_bin: str | None = None,
) -> None:
    # Note: trimAl is not required as query-anchored trimming preserves 100% of the query sequence.
    required = [
        ("MAFFT", mafft_bin, "--mafft-bin"),
        ("Rscript", "Rscript", None),
    ]
    if tree_method == "fasttree":
        required.append(("FastTree", fasttree_bin, "--fasttree-bin"))
    else:
        try:
            find_iqtree_bin(iqtree_bin)
        except RuntimeError as e:
            raise RuntimeError(f"Missing required IQ-TREE executable for direct ML tree search: {e}") from e

    missing = [
        f"  {name}: {executable}"
        + (f" (or provide {option})" if option else "")
        for name, executable, option in required
        if shutil.which(executable) is None
    ]
    if missing:
        raise RuntimeError(
            "Missing required executables:\n"
            + "\n".join(missing)
            + "\nInstall the alignment/tree tools in the active Conda environment, e.g.:\n"
            "  conda install -c conda-forge -c bioconda mafft fasttree\n"
            "Then reactivate that environment and rerun the command."
        )


def check_alignment(path: Path, expected_count: int) -> list[tuple[str, str]]:
    records = parse_fasta(path.read_text(encoding="utf-8"))
    lengths = {len(sequence) for _, sequence in records}
    if len(records) != expected_count or len(lengths) != 1 or not lengths or 0 in lengths:
        raise RuntimeError(f"Alignment validation failed for {path}.")
    return records


def check_tree(tree_path: Path, expected_ids: set[str]) -> None:
    tree = tree_path.read_text(encoding="utf-8").strip()
    tips = set(re.findall(r"(?<=[(,])([^():,;]+):", tree))
    if not tree.endswith(";") or tips != expected_ids:
        raise RuntimeError(
            f"Tree tips do not match the trimmed MSA in {tree_path} "
            f"(missing={len(expected_ids - tips)}, extra={len(tips - expected_ids)})."
        )


def process_accession(
    accession: str,
    output_root: Path,
    *,
    max_homologs: int,
    threads: int,
    timeout_seconds: int,
    mafft_bin: str,
    trimal_bin: str = "trimal",
    tree_method: str = "iqtree",
    fasttree_bin: str = "FastTree",
    iqtree_bin: str | None = None,
    output_dir: Path | None = None,
    seed: int = 42,
    allow_unrooted: bool = False,
    min_coverage: float = 0.80,
    min_identity: float = 0.30,
    max_identity: float = 0.95,
    max_evalue: float = 1e-5,
    cap_strategy: str = "cluster",
    max_pairwise_id: float = 0.90,
    cluster_id: float = 0.65,
    archive_source_path: Path | None = None,
    skip_tree: bool = False,
) -> Path:
    if not ID_PATTERN.fullmatch(accession):
        raise ValueError(f"Invalid UniProt accession: {accession}")
    mafft = require_executable(mafft_bin)
    rscript = require_executable("Rscript")
    output_dir = Path(output_dir).resolve() if output_dir else (output_root / f"{accession}_Expanded")
    output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = output_dir / f"{accession}_colabfold_env_search.tar.gz"
    repo_root = Path(__file__).resolve().parents[1]
    local_query_path = output_dir / f"{accession}_query.fasta"
    ckpt_query_path = repo_root / "Data" / "checkpoints" / accession / "msa" / f"{accession}_query.fasta"
    if local_query_path.is_file():
        query_sequence = parse_fasta(local_query_path.read_text(encoding="utf-8"))[0][1].upper()
    elif ckpt_query_path.is_file():
        query_sequence = parse_fasta(ckpt_query_path.read_text(encoding="utf-8"))[0][1].upper()
        write_fasta(local_query_path, [(f"query_{accession}", query_sequence)])
    else:
        query_sequence = fetch_query(accession)
        write_fasta(local_query_path, [(f"query_{accession}", query_sequence)])

    job_id = "reused-existing-archive"
    if not archive_path.is_file():
        # Check explicit archive source, or standard checkpoints directory
        repo_root = Path(__file__).resolve().parents[1]
        default_candidate = repo_root / "Data" / "checkpoints" / accession / "msa" / f"{accession}_colabfold_env_search.tar.gz"
        source_candidate = archive_source_path if (archive_source_path and archive_source_path.is_file()) else (default_candidate if default_candidate.is_file() else None)
        if source_candidate:
            try:
                archive_path.symlink_to(source_candidate)
            except OSError:
                shutil.copy2(source_candidate, archive_path)
        else:
            job_id = run_search(query_sequence, archive_path, timeout_seconds)

    homologs, qualifying_count, all_audit_records = filter_hits(
        archive_path,
        query_sequence,
        max_homologs,
        min_coverage=min_coverage,
        min_identity=min_identity,
        max_identity=max_identity,
        max_evalue=max_evalue,
        cap_strategy=cap_strategy,
        max_pairwise_id=max_pairwise_id,
        cluster_id=cluster_id,
    )
    if not homologs:
        raise RuntimeError(f"No homologs passed the search filters for {accession}.")
    records = [(f"query_{accession}", query_sequence)]
    selected_ids: set[str] = {records[0][0]}
    for index, hit in enumerate(homologs, start=1):
        sequence_id = f"expanded{index:04d}"
        selected_ids.add(sequence_id)
        records.append((sequence_id, str(hit["sequence"])))
        hit["sequence_id"] = sequence_id
        if hit.get("_audit_rec") is not None:
            hit["_audit_rec"]["sequence_id"] = sequence_id

    homologs_path = output_dir / f"{accession}_homologs.fasta"
    write_fasta(homologs_path, records)

    # Write per-hit audit TSV with independent filter flags
    audit_path = output_dir / f"{accession}_hit_audit.tsv"
    with audit_path.open("w", encoding="utf-8", newline="") as output:
        audit_fields = (
            "target",
            "source",
            "source_index",
            "record_index",
            "identity",
            "evalue",
            "bit_score",
            "query_start",
            "query_end",
            "query_length",
            "aligned_span",
            "query_coverage",
            "pass_evalue",
            "pass_coverage",
            "pass_identity_low",
            "pass_identity_high",
            "pass_filters",
            "is_duplicate",
            "pass_cap",
            "selected",
            "sequence_id",
            "cluster_id",
            "cluster_rank",
            "sequence_length",
            "sha256",
        )
        writer = csv.DictWriter(output, fieldnames=audit_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for hit_rec in all_audit_records:
            writer.writerow(hit_rec)

    metadata_path = output_dir / f"{accession}_selected_hits.tsv"
    with metadata_path.open("w", encoding="utf-8", newline="") as output:
        fields = (
            "sequence_id",
            "source",
            "target",
            "identity",
            "evalue",
            "query_coverage",
            "cluster_id",
            "cluster_rank",
            "sequence_length",
            "sha256",
        )
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for hit in homologs:
            sequence = str(hit["sequence"])
            writer.writerow(
                {
                    "sequence_id": hit["sequence_id"],
                    "source": hit["source"],
                    "target": hit["target"],
                    "identity": f"{float(hit['identity']):.6f}",
                    "evalue": f"{float(hit['evalue']):.6g}",
                    "query_coverage": f"{float(hit['query_coverage']):.6f}",
                    "cluster_id": int(hit.get("cluster_id", -1)),
                    "cluster_rank": int(hit.get("cluster_rank", -1)),
                    "sequence_length": len(sequence),
                    "sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
                }
            )

    aligned_path = output_dir / f"{accession}_aligned_untrimmed.fasta"
    run_logged(
        [mafft, "--auto", "--thread", str(threads), str(homologs_path)],
        output_dir / "mafft.log",
        stdout_path=aligned_path,
    )
    untrimmed = check_alignment(aligned_path, len(records))

    trimmed_path = output_dir / f"{accession}_trimmed.fasta"
    trimmed_records = trim_to_query(untrimmed, f"query_{accession}")
    write_fasta(trimmed_path, trimmed_records)
    (output_dir / "trimming.log").write_text(
        f"Query-anchored trimming: {len(untrimmed[0][1])} columns -> {len(trimmed_records[0][1])} columns "
        f"preserving 100% of query residues for {accession}.\n",
        encoding="utf-8",
    )
    trimmed = check_alignment(trimmed_path, len(records))
    if {header.split()[0] for header, _ in trimmed} != selected_ids:
        raise RuntimeError(f"Trimming changed sequence identifiers for {accession}.")

    tree_path = output_dir / f"{accession}.treefile"
    iqtree_resolved = ""
    iqtree_version = ""
    rooting_status = "skipped"
    if not skip_tree:
        if tree_method == "iqtree":
            iqtree = find_iqtree_bin(iqtree_bin)
            iqtree_resolved = iqtree
            iqtree_version = get_iqtree_version(iqtree)
            iqtree_prefix = output_dir / f"{accession}_iqtree"
            run_logged(
                [
                    iqtree,
                    "-s",
                    str(trimmed_path),
                    "-m",
                    "LG+R4",
                    "-T",
                    str(threads),
                    "--prefix",
                    str(iqtree_prefix),
                    "--seed",
                    str(seed),
                    "--fast",
                    "--redo",
                ],
                output_dir / "iqtree_tree.log",
            )
            shutil.copy2(output_dir / f"{accession}_iqtree.treefile", tree_path)
        else:
            fasttree = require_executable(fasttree_bin)
            run_logged(
                [fasttree, "-lg", str(trimmed_path)],
                output_dir / "fasttree.log",
                stdout_path=tree_path,
            )

        rooting_status = midpoint_root_tree(tree_path, allow_unrooted=allow_unrooted)
        check_tree(tree_path, selected_ids)
    else:
        (output_dir / "tree_skipped.txt").write_text("Tree inference skipped for what-if MSA variant exploration.\n", encoding="utf-8")

    repo_root = Path(__file__).resolve().parents[1]
    masked_path = output_dir / f"{accession}_MaskedMSA.fasta"
    run_logged(
        [
            rscript,
            str(repo_root / "PHACE_Codes" / "MSA_Masking.R"),
            str(trimmed_path),
            accession,
            str(output_dir),
        ],
        output_dir / "masking.log",
    )
    masked = check_alignment(masked_path, len(records))
    if {header.split()[0] for header, _ in masked} != selected_ids:
        raise RuntimeError(f"Masking changed sequence identifiers for {accession}.")

    metadata = (
        f"Query: UniProt {accession}\n"
        f"Search service: {API_ROOT} (MMseqs2 MSA endpoint, mode=env)\n"
        f"Search job: {job_id}\n"
        f"Retrieved: {datetime.now(timezone.utc).date().isoformat()}\n"
        "Included sources: UniRef and BFD/MGnify/MetaEuk/SMAG environmental databases\n"
        f"Selection: identity {min_identity*100:.1f}-{max_identity*100:.1f}%; E-value <= {max_evalue}; query coverage >= {min_coverage*100:.1f}%; "
        f"capping={cap_strategy} (max_pairwise_id={max_pairwise_id}, cluster_id={cluster_id})\n"
        f"Total raw hits in archives: {len(all_audit_records)}\n"
        f"Qualifying records before deduplication: {qualifying_count}\n"
        f"Selected: {len(homologs)} distinct homologs plus the query "
        f"({len(records)} sequences total; cap {max_homologs} homologs)\n"
        f"Raw response archive: {archive_path.name}\n"
        f"Hit audit TSV: {audit_path.name}\n"
        f"Alignment: MAFFT --auto --thread {threads}; query-anchored trimming (100% query length preserved)\n"
        f"Tree: {tree_method} ({rooting_status})\n"
    )
    if tree_method == "iqtree" and not skip_tree:
        metadata += (
            f"IQ-TREE binary: {iqtree_resolved}\n"
            f"IQ-TREE version: {iqtree_version}\n"
            f"IQ-TREE seed: {seed}\n"
        )
    metadata += "PHACE input: masked MSA generated from the trimmed alignment\n"
    (output_dir / "search_metadata.txt").write_text(metadata, encoding="utf-8")
    return output_dir


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Search UniProt accessions against ColabFold environmental MMseqs2 and build MSAs/trees."
    )
    parser.add_argument("accessions", nargs="+", help="UniProt accession(s)")
    parser.add_argument(
        "--output-root",
        default="PHACE_Runs/HumanPilot",
        help="Directory under which <accession>_Expanded folders are created.",
    )
    parser.add_argument("--threads", type=int, default=6)
    parser.add_argument("--max-homologs", type=int, default=999)
    parser.add_argument("--min-coverage", type=float, default=0.80, help="Minimum query coverage fraction (default: 0.80)")
    parser.add_argument("--min-identity", type=float, default=0.30, help="Minimum sequence identity fraction (default: 0.30)")
    parser.add_argument("--max-identity", type=float, default=0.95, help="Maximum sequence identity fraction (default: 0.95)")
    parser.add_argument("--max-evalue", type=float, default=1e-5, help="Maximum E-value threshold (default: 1e-5)")
    parser.add_argument(
        "--cap-strategy",
        choices=["cluster", "evalue"],
        default="cluster",
        help="Capping strategy: 'cluster' for iterative round-robin across pairwise identity clusters (default) or 'evalue' for legacy top E-value cut.",
    )
    parser.add_argument("--max-pairwise-id", type=float, default=0.90, help="Pairwise identity redundancy cutoff for cluster capping (default: 0.90)")
    parser.add_argument("--cluster-id", type=float, default=0.65, help="Pairwise identity threshold for forming clusters in round-robin capping (default: 0.65)")
    parser.add_argument("--archive-source", type=Path, default=None, help="Existing colabfold .tar.gz archive to reuse")
    parser.add_argument("--skip-tree", action="store_true", help="Skip phylogenetic tree inference (fast MSA-only exploration)")
    parser.add_argument("--timeout-minutes", type=int, default=180)
    parser.add_argument("--mafft-bin", default="mafft")
    parser.add_argument("--trimal-bin", default="trimal")
    parser.add_argument(
        "--tree-method",
        choices=["iqtree", "fasttree"],
        default="iqtree",
        help="Tree inference method: 'iqtree' for direct ML tree search (recommended) or 'fasttree' for fast heuristic.",
    )
    parser.add_argument("--fasttree-bin", default="FastTree")
    parser.add_argument("--iqtree-bin", default=None, help="Path to IQ-TREE executable.")
    parser.add_argument("--output-dir", default=None, help="Exact output directory (for a single accession).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for IQ-TREE (default: 42).")
    parser.add_argument("--allow-unrooted", action="store_true", help="Allow tree to remain unrooted if midpoint rooting fails.")
    args = parser.parse_args()
    if args.threads < 1 or args.max_homologs < 1 or args.timeout_minutes < 1:
        parser.error("threads, max-homologs, and timeout-minutes must be positive.")

    check_prerequisites(
        args.mafft_bin,
        args.trimal_bin,
        tree_method=args.tree_method,
        fasttree_bin=args.fasttree_bin,
        iqtree_bin=args.iqtree_bin,
    )

    output_root = Path(args.output_root).resolve()
    for accession in args.accessions:
        print(f"[{accession}] Processing homologs and building MSA/tree ({args.tree_method}).", flush=True)
        output_dir = process_accession(
            accession,
            output_root,
            max_homologs=args.max_homologs,
            threads=args.threads,
            timeout_seconds=args.timeout_minutes * 60,
            mafft_bin=args.mafft_bin,
            trimal_bin=args.trimal_bin,
            tree_method=args.tree_method,
            fasttree_bin=args.fasttree_bin,
            iqtree_bin=args.iqtree_bin,
            output_dir=Path(args.output_dir) if args.output_dir else None,
            seed=args.seed,
            allow_unrooted=args.allow_unrooted,
            min_coverage=args.min_coverage,
            min_identity=args.min_identity,
            max_identity=args.max_identity,
            max_evalue=args.max_evalue,
            cap_strategy=args.cap_strategy,
            max_pairwise_id=args.max_pairwise_id,
            cluster_id=args.cluster_id,
            archive_source_path=args.archive_source,
            skip_tree=args.skip_tree,
        )
        print(f"[{accession}] Inputs ready: {output_dir}", flush=True)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, RuntimeError, TimeoutError, ValueError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
