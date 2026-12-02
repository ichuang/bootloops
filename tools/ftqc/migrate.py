"""Migrate legacy path-bound FTQC specs to content-addressed dependencies and v2 receipts."""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

from .compat import compare_claims, extract_claim
from .provenance import parse_strict_json


def _find_dep_and_sha(path_val: str | None, sha_val: str | None, dep_dir: Path | None) -> tuple[str, str]:
    candidates: list[Path] = []
    if path_val:
        p = Path(path_val)
        if p.is_file():
            candidates.append(p)
        if dep_dir is not None:
            candidates.append(dep_dir / p.name)
    if sha_val and dep_dir is not None:
        candidates.append(dep_dir / f"{sha_val.lower()}.json")
    if dep_dir is not None and dep_dir.is_dir():
        if sha_val:
            for cand in sorted(dep_dir.rglob("*.json")):
                if hashlib.sha256(cand.read_bytes()).hexdigest() == sha_val.lower():
                    candidates.append(cand)
                    break
        if path_val:
            for cand in sorted(dep_dir.rglob(Path(path_val).name)):
                if cand.is_file():
                    candidates.append(cand)
                    break

    found = None
    for c in candidates:
        try:
            if c.is_file():
                found = c
                break
        except OSError:
            continue
    if found is None:
        raise ValueError(
            f"MISSING-DEPENDENCY: cannot locate {path_val or sha_val!r}; pass --dep-dir pointing to cached receipts"
        )
    got_sha = hashlib.sha256(found.read_bytes()).hexdigest()
    if sha_val and got_sha != sha_val.lower():
        raise ValueError(f"DEPENDENCY-SHA-MISMATCH: {found} has sha256 {got_sha} != {sha_val}")
    return found.name, got_sha


def migrate_spec(
    spec_path: str | Path,
    *,
    dep_dir: str | Path | None = None,
    out_spec: str | Path | None = None,
    recertify_out: str | Path | None = None,
    old_receipt: str | Path | None = None,
) -> dict[str, Any]:
    """Upgrade legacy path-bound `receipt_cache_paths` to `{phaseN_id, phaseN_sha256}`."""
    sp = Path(spec_path)
    dep_root = Path(dep_dir) if dep_dir else None
    spec = parse_strict_json(sp.read_text(encoding="utf-8"), allow_duplicate_keys=True)
    migrated = copy.deepcopy(spec)

    changes: list[str] = []
    ftb = migrated.get("ft_bound")
    if isinstance(ftb, dict) and isinstance(ftb.get("receipt_cache_paths"), dict):
        rc = dict(ftb["receipt_cache_paths"])
        new_rc: dict[str, str] = {}
        for tag in ("phase1", "phase3"):
            pval = rc.get(f"{tag}_path")
            idval = rc.get(f"{tag}_id")
            sval = rc.get(f"{tag}_sha256")
            if pval or idval:
                dep_id, sha = _find_dep_and_sha(pval or idval, sval, dep_root)
                new_rc[f"{tag}_id"] = dep_id
                new_rc[f"{tag}_sha256"] = sha
                if pval and f"{tag}_path" in rc:
                    changes.append(f"ft_bound.receipt_cache_paths.{tag}_path -> {tag}_id={dep_id!r}, {tag}_sha256={sha[:12]}...")
        ftb["receipt_cache_paths"] = new_rc

    if out_spec is not None:
        Path(out_spec).write_text(json.dumps(migrated, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    recert_receipt = None
    claim_comparison = None
    if recertify_out is not None:
        from ftqc_compose.__main__ import receipt as compose_receipt
        from ftqc_compose.surface_magic_factory import dependency_dir_scope

        with dependency_dir_scope(str(dep_root) if dep_root else None):
            recert_receipt = compose_receipt(migrated)
        Path(recertify_out).write_text(
            json.dumps(recert_receipt, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        if old_receipt is not None:
            old_obj = parse_strict_json(Path(old_receipt).read_text(encoding="utf-8"), allow_duplicate_keys=True)
            tier, diffs = compare_claims(extract_claim(old_obj), extract_claim(recert_receipt))
            claim_comparison = {"verdict": tier, "diffs": diffs}

    return {
        "migrated_spec": migrated,
        "changes": changes,
        "recertified_schema": recert_receipt.get("schema") if recert_receipt else None,
        "claim_comparison": claim_comparison,
    }
