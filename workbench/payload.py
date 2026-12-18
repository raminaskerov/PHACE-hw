"""Slim, binary-backed payloads for the BioGlass client (latency layer).

The adapter produces one large JSON manifest per protein. Shipping that verbatim
is what made the studio heavy: the L x L PHACE matrix was serialized as nested
JSON lists, re-serialized a second time as a ~1M-key ``scores_map`` dict, and
``methods_comparison`` was copied into three cards. This module derives, and
caches on disk under ``workbench/.cache/``:

* ``<ID>.slim.json``        manifest without O(L^2) payloads; identical large
                            per-card values are hoisted once into ``shared``.
* ``<ID>.phace_matrix.f32`` row-major little-endian float32 L x L matrix.

It never modifies the adapter or the source manifest. Caches are invalidated by
mtime against the source manifest and this file.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
import threading
from typing import Any

import numpy as np

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from workbench.adapters import phace_adapter  # noqa: E402

WORKBENCH_DIR = REPO / "workbench"
CACHE_DIR = WORKBENCH_DIR / ".cache"
SELF_PATH = Path(__file__).resolve()
ADAPTER_PATH = Path(phace_adapter.__file__).resolve()

# Values at least this large (serialized bytes) that are identical across cards
# are stored once in manifest["shared"] and referenced by key.
SHARE_MIN_BYTES = 50_000

_lock = threading.Lock()


def _mtime(p: Path) -> float:
    try:
        return p.stat().st_mtime
    except OSError:
        return 0.0


def _pairs_path(pid: str) -> Path:
    if pid.endswith("_boring"):
        base = pid[:-7]
        return REPO / "boring_runs" / base / f"{base}_pairs.csv"
    p = REPO / "Data" / "checkpoints" / pid / f"{pid}_pairs.csv"
    return p if p.is_file() else REPO / "Data" / "pairs" / f"{pid}_pairs.csv"


def _source_manifest_fresh(pid: str) -> bool:
    """Mirror of the adapter's own cache-freshness rule (without parsing the JSON)."""
    src = WORKBENCH_DIR / f"{pid}_manifest.json"
    pairs = _pairs_path(pid)
    return (
        src.is_file()
        and pairs.is_file()
        and _mtime(src) >= _mtime(pairs)
        and _mtime(src) >= _mtime(ADAPTER_PATH)
    )


def _safe_id(pid: str) -> str:
    if not pid or any(c in pid for c in "/\\.") or len(pid) > 64:
        raise ValueError(f"invalid protein id: {pid!r}")
    return pid


def slim_manifest(manifest: dict[str, Any]) -> tuple[dict[str, Any], dict[str, bytes]]:
    """Split a full manifest into (slim JSON dict, {blob_name: bytes})."""
    blobs: dict[str, bytes] = {}
    cards = [c for st in manifest.get("steps", []) for c in st.get("visualizations", [])]

    for card in cards:
        d = card.get("data")
        if not isinstance(d, dict):
            continue
        if "phace_matrix" in d:
            arr = np.asarray(d.pop("phace_matrix"), dtype="<f4")
            L = int(arr.shape[0]) if arr.ndim == 2 else 0
            blobs["phace_matrix"] = np.ascontiguousarray(arr).tobytes()
            d["phace_matrix_ref"] = {"blob": "phace_matrix", "L": L, "dtype": "f32"}
        if "total_change_matrix" in d:
            arr = np.asarray(d.pop("total_change_matrix"), dtype="<f8")
            blobs["total_change"] = np.ascontiguousarray(arr).tobytes()
            d["total_change_ref"] = {"blob": "total_change", "dtype": "f64"}
        elif "total_change_ref" in d:
            bname = d["total_change_ref"].get("blob", "total_change")
            target_id = manifest.get("target_id", "")
            bin_file = CACHE_DIR / f"{target_id}.{bname}.f64"
            if bin_file.is_file():
                blobs[bname] = bin_file.read_bytes()
        # scores_map duplicated phace_matrix as ~L^2/2 string keys; the client
        # now reads scores directly from the float32 matrix.
        d.pop("scores_map", None)

    # Hoist identical large values shared across cards.
    shared: dict[str, Any] = {}
    seen: dict[str, dict[str, int]] = {}
    for card in cards:
        d = card.get("data")
        if not isinstance(d, dict):
            continue
        for key in list(d.keys()):
            val = d[key]
            if not isinstance(val, (dict, list)):
                continue
            text = json.dumps(val, separators=(",", ":"), sort_keys=True)
            if len(text) < SHARE_MIN_BYTES:
                continue
            digest = hashlib.sha1(text.encode("utf-8")).hexdigest()[:16]
            seen.setdefault(key, {})
            seen[key][digest] = seen[key].get(digest, 0) + 1
            card.setdefault("_hash", {})[key] = digest
    for card in cards:
        hashes = card.pop("_hash", None)
        if not hashes:
            continue
        d = card["data"]
        for key, digest in hashes.items():
            if seen[key][digest] < 2:
                continue
            skey = f"{key}@{digest}"
            if skey not in shared:
                shared[skey] = d[key]
            del d[key]
            d.setdefault("$shared", {})[key] = skey

    manifest["shared"] = shared
    manifest["blobs"] = {name: len(b) for name, b in blobs.items()}
    return manifest, blobs


def ensure_slim(pid: str) -> Path:
    """Return path to a fresh slim JSON for pid, (re)building caches if needed."""
    pid = _safe_id(pid)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    slim_path = CACHE_DIR / f"{pid}.slim.json"
    src = WORKBENCH_DIR / f"{pid}_manifest.json"

    with _lock:
        if (
            slim_path.is_file()
            and _source_manifest_fresh(pid)
            and _mtime(slim_path) >= _mtime(src)
            and _mtime(slim_path) >= _mtime(SELF_PATH)
        ):
            return slim_path

        full = phace_adapter.get_or_build_manifest_dict(pid)
        slim, blobs = slim_manifest(full)
        for name, data in blobs.items():
            ext = ".f64" if name == "total_change" else ".f32"
            tmp = CACHE_DIR / f"{pid}.{name}{ext}.tmp"
            tmp.write_bytes(data)
            tmp.replace(CACHE_DIR / f"{pid}.{name}{ext}")
        tmp = slim_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(slim, separators=(",", ":")), encoding="utf-8")
        tmp.replace(slim_path)
        return slim_path


def get_slim_bytes(pid: str) -> bytes:
    return ensure_slim(pid).read_bytes()


def get_blob_bytes(pid: str, name: str) -> bytes:
    pid = _safe_id(pid)
    if name not in ("phace_matrix", "total_change"):
        raise ValueError(f"unknown blob: {name!r}")
    ensure_slim(pid)
    ext = ".f64" if name == "total_change" else ".f32"
    return (CACHE_DIR / f"{pid}.{name}{ext}").read_bytes()


# ---------------------------------------------------------------------------
# Protein list: the adapter's version parses every full manifest + pairs CSV
# (5-8 s for 16 proteins) and the client polls it every 15 s. Memoize it on a
# cheap stat()-only signature.
# ---------------------------------------------------------------------------
_proteins_cache: dict[str, Any] = {"sig": None, "data": None}


def _proteins_signature() -> str:
    parts: list[str] = [str(_mtime(ADAPTER_PATH))]
    roots = [REPO / "Data" / "checkpoints", REPO / "boring_runs"]
    for root in roots:
        if not root.is_dir():
            continue
        for pdir in sorted(root.iterdir()):
            if not pdir.is_dir():
                continue
            pid = pdir.name
            for f in (
                pdir / f"{pid}_pairs.csv",
                REPO / "Data" / "pairs" / f"{pid}_pairs.csv",
                pdir / "structure" / "structure_choice.txt",
                pdir / "msa" / f"{pid}_selected_hits.tsv",
                WORKBENCH_DIR / f"{pid}_manifest.json",
            ):
                parts.append(f"{f}:{_mtime(f)}")
    return hashlib.sha1("|".join(parts).encode("utf-8")).hexdigest()


def list_proteins_cached() -> list[dict[str, Any]]:
    sig = _proteins_signature()
    if _proteins_cache["sig"] == sig:
        return _proteins_cache["data"]
    disk = CACHE_DIR / "proteins.json"
    if disk.is_file():
        try:
            obj = json.loads(disk.read_text(encoding="utf-8"))
            if obj.get("sig") == sig:
                _proteins_cache.update(sig=sig, data=obj["data"])
                return obj["data"]
        except Exception:
            pass
    data = phace_adapter.list_available_proteins()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    disk.write_text(json.dumps({"sig": sig, "data": data}), encoding="utf-8")
    _proteins_cache.update(sig=sig, data=data)
    return data
