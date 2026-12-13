"""Hash-verified certification cache & manifest integrity verifier (`Q4`, Layer 3).

Supports `--no-cache` cold recomputation bypass and fails closed with
`MANIFEST-INTEGRITY-FAIL` on any tamper, float injection, or digest mismatch.
Zero IEEE-754 floats; zero `ast.Div` (`/`).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .units import raise_refusal, reject_floats

CERT_CACHE_SCHEMA = "ftqc_cert_cache-1"
CERT_CACHE_MANIFEST_SCHEMA = "ftqc_cert_cache_manifest-1"


def _no_float_json(tok: str) -> Any:
    raise_refusal("MANIFEST-INTEGRITY-FAIL", f"FLOAT-FORBIDDEN: float token {tok!r} in cache JSON")


def _unique_object_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: duplicate key {k!r} in cache JSON")
        out[k] = v
    return out


def canonical_json(obj: Any) -> str:
    """Canonical compact deterministic JSON string (zero floats)."""
    reject_floats(obj, "cert_cache")
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def sha256_obj(obj: Any) -> str:
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def parse_cache_json(path: Path) -> tuple[Any, bytes]:
    raw = path.read_bytes()
    try:
        doc = json.loads(
            raw.decode("utf-8"),
            parse_float=_no_float_json,
            parse_constant=_no_float_json,
            object_pairs_hook=_unique_object_pairs,
        )
    except json.JSONDecodeError as exc:
        raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: invalid JSON in {path.name}: {exc}")
    except ValueError:
        raise
    except Exception as exc:
        raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: invalid JSON in {path.name}: {exc}")
    reject_floats(doc, path.name)
    return doc, raw


def compute_cache_key(
    *,
    problem_sha256: str | None,
    qasm_sha256: str | None,
    source_sha256: str,
    ir_sha256: str | None,
    provenance_digest: str,
    bundle_digest: str = "",
    sandbox_limits: dict[str, Any] | None = None,
    legacy_v2: bool = False,
    strict_clean: bool = False,
    registry_sha256: str = "",
) -> str:
    """Compute cryptographically complete cache key across all verdict inputs."""
    payload = {
        "schema": CERT_CACHE_SCHEMA,
        "problem_sha256": str(problem_sha256 or ""),
        "qasm_sha256": str(qasm_sha256 or ""),
        "source_sha256": str(source_sha256),
        "ir_sha256": str(ir_sha256 or ""),
        "provenance_digest": str(provenance_digest),
        "bundle_digest": str(bundle_digest),
        "sandbox_limits": sandbox_limits or {"max_int_bits": None, "max_arith_gas": 50_000_000},
        "legacy_v2": bool(legacy_v2),
        "strict_clean": bool(strict_clean),
        "registry_sha256": str(registry_sha256 or ""),
    }
    return sha256_obj(payload)


def verify_and_load_cache(
    cache_path: Path | None,
    manifest_path: Path | None = None,
    *,
    no_cache: bool = False,
    expected_bundle_digest: str | None = None,
    require_manifest: bool = True,
) -> dict[str, dict[str, Any]]:
    """Load and cryptographically verify `cert_cache.json` + `cert_cache_manifest.json`."""
    if no_cache or cache_path is None:
        return {}
    cpath = Path(cache_path)
    mpath = Path(manifest_path) if manifest_path is not None else cpath.with_name("cert_cache_manifest.json")

    if not cpath.exists() and not mpath.exists():
        return {}
    if not cpath.is_file():
        raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: cache file missing at {cpath}")
    if require_manifest and not mpath.is_file():
        raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: cache manifest missing at {mpath}")

    doc, raw_cache = parse_cache_json(cpath)
    if not isinstance(doc, dict) or doc.get("schema") != CERT_CACHE_SCHEMA:
        raise_refusal("MANIFEST-INTEGRITY-FAIL", "MANIFEST-INTEGRITY-FAIL: invalid cert_cache schema")
    entries = doc.get("entries")
    if not isinstance(entries, dict):
        raise_refusal("MANIFEST-INTEGRITY-FAIL", "MANIFEST-INTEGRITY-FAIL: cert_cache.entries must be a dict")

    if mpath.is_file():
        mdoc, _ = parse_cache_json(mpath)
        if not isinstance(mdoc, dict) or mdoc.get("schema") != CERT_CACHE_MANIFEST_SCHEMA:
            raise_refusal("MANIFEST-INTEGRITY-FAIL", "MANIFEST-INTEGRITY-FAIL: invalid cert_cache_manifest schema")
        actual_cache_sha = sha256_bytes(raw_cache)
        if mdoc.get("cache_sha256") != actual_cache_sha:
            raise_refusal(
                "MANIFEST-INTEGRITY-FAIL",
                f"MANIFEST-INTEGRITY-FAIL: cert_cache sha256 mismatch ({mdoc.get('cache_sha256')} != {actual_cache_sha})",
            )
        actual_entries_sha = sha256_obj(entries)
        if mdoc.get("entries_sha256") != actual_entries_sha:
            raise_refusal(
                "MANIFEST-INTEGRITY-FAIL",
                "MANIFEST-INTEGRITY-FAIL: cert_cache entries_sha256 mismatch",
            )
        if mdoc.get("entry_count") != len(entries):
            raise_refusal("MANIFEST-INTEGRITY-FAIL", "MANIFEST-INTEGRITY-FAIL: cert_cache entry_count mismatch")
        if expected_bundle_digest is not None and mdoc.get("bundle_digest") != expected_bundle_digest:
            raise_refusal(
                "MANIFEST-INTEGRITY-FAIL",
                f"MANIFEST-INTEGRITY-FAIL: cache bundle_digest mismatch ({mdoc.get('bundle_digest')} != {expected_bundle_digest})",
            )

    verified: dict[str, dict[str, Any]] = {}
    for key, rec in entries.items():
        if not isinstance(key, str) or len(key) != 64 or not isinstance(rec, dict):
            raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: corrupt entry for key {key!r}")
        rec_sha = rec.get("record_sha256")
        if not isinstance(rec_sha, str) or len(rec_sha) != 64:
            raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: missing record_sha256 for {key}")
        body = {k: v for k, v in rec.items() if k != "record_sha256"}
        calc = sha256_obj({"cache_key": key, **body})
        if rec_sha != calc:
            raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: record_sha256 tamper on {key}")
        verified[key] = dict(rec)
    return verified


def lookup_cache_entry(entries: dict[str, dict[str, Any]], cache_key: str) -> dict[str, Any] | None:
    rec = entries.get(cache_key)
    if not isinstance(rec, dict):
        return None
    body = {k: v for k, v in rec.items() if k != "record_sha256"}
    if rec.get("record_sha256") != sha256_obj({"cache_key": cache_key, **body}):
        raise_refusal("MANIFEST-INTEGRITY-FAIL", f"MANIFEST-INTEGRITY-FAIL: in-memory cache tamper for {cache_key}")
    return dict(body)


def store_cache_entry(entries: dict[str, dict[str, Any]], cache_key: str, payload: dict[str, Any]) -> dict[str, Any]:
    reject_floats(payload, "cert_cache.payload")
    body = dict(payload)
    body.pop("record_sha256", None)
    rec = dict(body)
    rec["record_sha256"] = sha256_obj({"cache_key": cache_key, **body})
    entries[cache_key] = rec
    return rec


def save_verified_cache(
    cache_path: Path,
    manifest_path: Path | None,
    entries: dict[str, dict[str, Any]],
    *,
    bundle_digest: str = "",
) -> dict[str, Any]:
    """Persist sorted canonical `cert_cache.json` and `cert_cache_manifest.json`."""
    cpath = Path(cache_path)
    mpath = Path(manifest_path) if manifest_path is not None else cpath.with_name("cert_cache_manifest.json")
    cpath.parent.mkdir(parents=True, exist_ok=True)

    norm_entries: dict[str, dict[str, Any]] = {}
    for k in sorted(entries.keys()):
        rec = dict(entries[k])
        body = {ek: ev for ek, ev in rec.items() if ek != "record_sha256"}
        norm_entries[k] = {**body, "record_sha256": sha256_obj({"cache_key": k, **body})}

    cache_doc = {
        "schema": CERT_CACHE_SCHEMA,
        "entries": norm_entries,
    }
    raw_txt = json.dumps(cache_doc, indent=2, sort_keys=True, allow_nan=False) + "\n"
    raw_bytes = raw_txt.encode("utf-8")
    cpath.write_bytes(raw_bytes)

    manifest_doc = {
        "schema": CERT_CACHE_MANIFEST_SCHEMA,
        "cache_sha256": sha256_bytes(raw_bytes),
        "entries_sha256": sha256_obj(norm_entries),
        "entry_count": len(norm_entries),
        "bundle_digest": str(bundle_digest),
    }
    mpath.write_text(json.dumps(manifest_doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return manifest_doc
