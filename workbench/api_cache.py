"""Response cache for the expensive Workbench simulator endpoints.

Why: `/api/sim/compare_stages2_5` and `/api/sim/compare` re-parse ~1M-row PHACE score
tables, re-rank every residue pair and re-serialize 10–100 MB of JSON on *every*
request (minutes and GBs of RAM for L≈1400 proteins). Results are pure functions of
(request params, files under Data/checkpoints/<ID>/, PHACE_Results/<ID>.csv, engine code),
so we memoize the gzipped JSON bytes keyed by a cheap fingerprint of those inputs.

Features:
- Automatic invalidation: the key includes (mtime_ns, size) of every input file, so new
  sim runs / PHACE recomputes / structure changes produce a fresh key.
- Two tiers: bounded in-memory LRU + on-disk gzip files (survive server restarts).
- Single-flight: concurrent identical requests wait for one computation.
- Per-kind concurrency limit: at most one heavy computation of each kind at a time,
  which prevents several large proteins from being evaluated in parallel and pushing
  the machine into swap.
"""

from __future__ import annotations

from collections import OrderedDict
import gzip
import hashlib
import json
import os
from pathlib import Path
import threading
from typing import Any, Callable

REPO = Path(__file__).resolve().parents[1]
CHECKPOINTS_DIR = REPO / "Data" / "checkpoints"
CACHE_DIR = REPO / "workbench" / ".cache" / "api"
CACHE_VERSION = "2"

# Engine code whose changes must invalidate cached results.
_CODE_FILES = [
    REPO / "workbench" / "sim_stage1.py",
    REPO / "workbench" / "sim_stages2_5.py",
    REPO / "ID_to_MSA" / "expanded_homolog_search.py",
    REPO / "distances" / "run_dca.py",
]

_MEM_MAX_BYTES = 192 * 1024 * 1024  # compressed bytes held in RAM
_DISK_MAX_FILES = 300

_mem: "OrderedDict[str, bytes]" = OrderedDict()
_mem_bytes = 0
_mem_lock = threading.Lock()
_key_locks: dict[str, threading.Lock] = {}
_key_locks_guard = threading.Lock()
_kind_sems: dict[str, threading.BoundedSemaphore] = {}


def _is_ignored(name: str) -> bool:
    # UMAP caches are written by a different endpoint and are not inputs to compare/preview.
    return name.startswith("umap_") and name.endswith(".json")


def input_fingerprint(accession: str) -> str:
    """Cheap fingerprint (stat-only, no reads) of everything a result for `accession` depends on."""
    h = hashlib.sha1()
    h.update(CACHE_VERSION.encode())
    root = CHECKPOINTS_DIR / accession
    entries: list[tuple[str, int, int]] = []
    if root.is_dir():
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames.sort()
            for fn in filenames:
                if _is_ignored(fn):
                    continue
                p = os.path.join(dirpath, fn)
                try:
                    st = os.stat(p)
                except OSError:
                    continue
                entries.append((os.path.relpath(p, root), st.st_mtime_ns, st.st_size))
    extra = [REPO / "PHACE_Results" / f"{accession}.csv", *_CODE_FILES]
    for p in extra:
        try:
            st = p.stat()
            entries.append((str(p), st.st_mtime_ns, st.st_size))
        except OSError:
            entries.append((str(p), 0, 0))
    entries.sort()
    for e in entries:
        h.update(f"{e[0]}|{e[1]}|{e[2]}\n".encode())
    return h.hexdigest()


def _make_key(kind: str, accession: str, params: dict[str, Any], fp: str) -> str:
    blob = json.dumps({"k": kind, "a": accession, "p": params, "f": fp}, sort_keys=True, default=str)
    return hashlib.sha1(blob.encode()).hexdigest()


def _mem_get(key: str) -> bytes | None:
    with _mem_lock:
        data = _mem.get(key)
        if data is not None:
            _mem.move_to_end(key)
        return data


def _mem_put(key: str, data: bytes) -> None:
    global _mem_bytes
    if len(data) > _MEM_MAX_BYTES // 2:
        return
    with _mem_lock:
        if key in _mem:
            _mem_bytes -= len(_mem.pop(key))
        _mem[key] = data
        _mem_bytes += len(data)
        while _mem_bytes > _MEM_MAX_BYTES and _mem:
            _, old = _mem.popitem(last=False)
            _mem_bytes -= len(old)


def _disk_path(key: str) -> Path:
    return CACHE_DIR / f"{key}.json.gz"


def _disk_get(key: str) -> bytes | None:
    p = _disk_path(key)
    try:
        data = p.read_bytes()
        os.utime(p)  # LRU touch
        return data
    except OSError:
        return None


def _disk_put(key: str, data: bytes) -> None:
    try:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        tmp = _disk_path(key).with_suffix(".tmp")
        tmp.write_bytes(data)
        os.replace(tmp, _disk_path(key))
        files = sorted(CACHE_DIR.glob("*.json.gz"), key=lambda f: f.stat().st_mtime)
        for f in files[: max(0, len(files) - _DISK_MAX_FILES)]:
            f.unlink(missing_ok=True)
    except OSError:
        pass


def _lock_for(key: str) -> threading.Lock:
    with _key_locks_guard:
        lk = _key_locks.get(key)
        if lk is None:
            lk = _key_locks[key] = threading.Lock()
        return lk


def _sem_for(kind: str) -> threading.BoundedSemaphore:
    with _key_locks_guard:
        s = _kind_sems.get(kind)
        if s is None:
            s = _kind_sems[kind] = threading.BoundedSemaphore(1)
        return s


def encode(data: Any) -> bytes:
    return gzip.compress(json.dumps(data).encode("utf-8"), compresslevel=5)


def get_or_compute(kind: str, accession: str, params: dict[str, Any],
                   compute: Callable[[], Any], persist: bool = True) -> bytes:
    """Return gzipped JSON bytes for `compute()`, served from cache when inputs are unchanged."""
    fp = input_fingerprint(accession)
    key = _make_key(kind, accession, params, fp)
    data = _mem_get(key)
    if data is not None:
        return data
    with _lock_for(key):  # single-flight per key
        data = _mem_get(key) or (_disk_get(key) if persist else None)
        if data is not None:
            _mem_put(key, data)
            return data
        with _sem_for(kind):  # at most one heavy computation per kind at a time
            result = compute()
        data = encode(result)
        del result
        _mem_put(key, data)
        if persist:
            _disk_put(key, data)
        # compute() may itself write derived caches (e.g. sim_phace_summary.json) into the
        # checkpoint dir; store under the post-compute fingerprint too so the next hit is warm.
        fp_after = input_fingerprint(accession)
        if fp_after != fp:
            key2 = _make_key(kind, accession, params, fp_after)
            _mem_put(key2, data)
            if persist:
                _disk_put(key2, data)
        return data
