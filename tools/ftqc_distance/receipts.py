"""Strict zero-float JSON receipts, verification, and cross-engine agreement.

Schema: ftqc_distance-cert-1.
Refuses any IEEE-754 float in certified fields (planted-truth control P6),
any missing/incomplete/mismatched shard (P3), any failed witness replay (P4),
any timeout raising a lower bound (P7), and any cross-engine disagreement (P8).
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import SCHEMA_VERSION


class ReceiptError(ValueError):
    """Raised when a receipt violates schema, zero-float, or soundness rules."""


def _reject_float(tok: str) -> Any:
    raise ReceiptError(f"IEEE-754 float literal {tok!r} forbidden in certified JSON")


def _reject_constant(tok: str) -> Any:
    raise ReceiptError(f"Non-finite constant {tok!r} forbidden in certified JSON")


def assert_no_floats(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool):
        return
    if isinstance(obj, float):
        raise ReceiptError(f"IEEE-754 float forbidden at {path}: {obj!r}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert_no_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            assert_no_floats(v, f"{path}[{i}]")


def load_json_strict(path: Path) -> Any:
    text = Path(path).read_text(encoding="utf-8")
    obj = json.loads(text, parse_float=_reject_float, parse_constant=_reject_constant)
    assert_no_floats(obj)
    return obj


def dump_json_strict(obj: Any, path: Path) -> None:
    assert_no_floats(obj)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(
        json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    tmp.replace(path)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_json(obj: Any) -> str:
    assert_no_floats(obj)
    canon = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return sha256_bytes(canon)


def _lineage_of_engine(engine: str) -> str:
    e = engine.strip().lower()
    if e.startswith("tropidist"):
        return "tropidist"
    if e.startswith("qedist"):
        return "qedist"
    if e.startswith("sat") or e.startswith("lrat") or e.startswith("ftqc_faults"):
        return "sat_lrat"
    if e.startswith("highs"):
        return "mip_highs"
    if e.startswith("gurobi"):
        return "mip_gurobi"
    if e.startswith("dist_m4ri") or e.startswith("dist-m4ri"):
        return "dist_m4ri"
    return e


def assemble_certificate(
    *,
    instance_id: str,
    instance_sha256: str,
    dem_sha256: str,
    sector: str,
    thresholds: Sequence[Dict[str, Any]],
    witnesses: Sequence[Dict[str, Any]],
    extra: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Build a strictly validated ftqc_distance-cert-1 receipt.

    Soundness invariants enforced here:
      - P6: zero floats anywhere.
      - P7: only threshold records with completed=True and decision="excluded"
        may raise the lower bound.
      - P8: if any threshold has decision="found_witness" at cutoff W, no
        completed exclusion may exist at W' >= W (cross-engine disagreement).
      - Lineage rule: lower_status is "two_engine_certified" only when at least
        two distinct engine lineages exclude through the claimed (lower - 1).
    """
    best_upper: Optional[int] = None
    for w in witnesses:
        if not (w.get("replay_referee_ok") is True and w.get("replay_stim_ok") is True):
            raise ReceiptError(f"Unreplayed witness cannot be certified: {w.get('engine')}")
        wt = int(w["weight"])
        if wt <= 0:
            raise ReceiptError(f"Invalid witness weight {wt}")
        if best_upper is None or wt < best_upper:
            best_upper = wt

    excluded_by_cutoff: Dict[int, set[str]] = {}
    found_witness_cutoffs: List[Tuple[int, str]] = []
    for t in thresholds:
        assert_no_floats(t, "threshold")
        if t.get("instance_sha256") != instance_sha256:
            raise ReceiptError("Threshold instance_sha256 mismatch")
        if t.get("dem_sha256") != dem_sha256:
            raise ReceiptError("Threshold dem_sha256 mismatch")
        if t.get("sector") != sector:
            raise ReceiptError("Threshold sector mismatch")
        if t.get("completed") is not True:
            # P7: interrupted/timeout thresholds never raise lower bound.
            continue
        cutoff = int(t["cutoff"])
        decision = t.get("decision")
        engine = str(t["engine"])
        if decision == "excluded":
            # Verify shard completeness if sharded.
            if t.get("sharded") is True:
                sm = t.get("shard_manifest")
                if not isinstance(sm, dict):
                    raise ReceiptError("Sharded threshold missing shard_manifest")
                n_expected = int(sm["num_shards"])
                n_present = int(sm["completed_shards"])
                if n_expected < 1 or n_present != n_expected or sm.get("all_hashes_match") is not True:
                    raise ReceiptError(
                        f"Incomplete or inconsistent shard manifest: {n_present}/{n_expected}"
                    )
            excluded_by_cutoff.setdefault(cutoff, set()).add(_lineage_of_engine(engine))
        elif decision == "found_witness":
            found_witness_cutoffs.append((cutoff, engine))
        else:
            raise ReceiptError(f"Unknown completed threshold decision: {decision!r}")

    # Cross-engine disagreement check (P8).
    max_single_excl = max(excluded_by_cutoff.keys()) if excluded_by_cutoff else None
    if max_single_excl is not None:
        if best_upper is not None and best_upper <= max_single_excl:
            raise ReceiptError(
                f"Disagreement (P8): witness weight {best_upper} <= excluded cutoff {max_single_excl}"
            )
        for wf, eng in found_witness_cutoffs:
            if wf <= max_single_excl:
                raise ReceiptError(
                    f"Disagreement (P8): {eng} reported witness <= {wf} vs excluded cutoff {max_single_excl}"
                )

    # Lower bound from single vs two distinct lineages.
    lower_single: Optional[int] = (max_single_excl + 1) if max_single_excl is not None else 1
    two_engine_cutoffs = [c for c, lins in excluded_by_cutoff.items() if len(lins) >= 2]
    if two_engine_cutoffs:
        max_two_excl = max(two_engine_cutoffs)
        lower_two: Optional[int] = max_two_excl + 1
        lower_status = "two_engine_certified" if lower_two == lower_single else "single_engine"
    else:
        lower_two = None
        lower_status = "single_engine" if max_single_excl is not None else "unbounded"

    rec: Dict[str, Any] = {
        "schema": SCHEMA_VERSION,
        "instance_id": instance_id,
        "instance_sha256": instance_sha256,
        "dem_sha256": dem_sha256,
        "sector": sector,
        "interval": {
            "lower_single_engine": lower_single,
            "lower_two_engine": lower_two,
            "upper_witness": best_upper,
            "lower_status": lower_status,
            "exact": (
                best_upper is not None
                and lower_two is not None
                and lower_two == best_upper
            ),
        },
        "thresholds": list(thresholds),
        "witnesses": list(witnesses),
    }
    if extra:
        assert_no_floats(extra, "extra")
        rec["extra"] = extra
    assert_no_floats(rec)
    rec["receipt_sha256"] = sha256_json(rec)
    return rec


def verify_certificate(
    rec: Dict[str, Any],
    *,
    require_two_engine: bool = False,
) -> Tuple[bool, str]:
    """Validate a ftqc_distance-cert-1 receipt strictly."""
    try:
        assert_no_floats(rec)
        if rec.get("schema") != SCHEMA_VERSION:
            raise ReceiptError(f"Bad schema: {rec.get('schema')!r}")
        saved_hash = rec.get("receipt_sha256")
        body = {k: v for k, v in rec.items() if k != "receipt_sha256"}
        calc_hash = sha256_json(body)
        if saved_hash != calc_hash:
            raise ReceiptError("receipt_sha256 mismatch (receipt tampered)")
        rebuilt = assemble_certificate(
            instance_id=rec["instance_id"],
            instance_sha256=rec["instance_sha256"],
            dem_sha256=rec["dem_sha256"],
            sector=rec["sector"],
            thresholds=rec["thresholds"],
            witnesses=rec["witnesses"],
            extra=rec.get("extra"),
        )
        if rebuilt["interval"] != rec["interval"]:
            raise ReceiptError(f"Interval mismatch: {rec['interval']} vs {rebuilt['interval']}")
        if require_two_engine and rec["interval"]["lower_status"] != "two_engine_certified":
            raise ReceiptError(f"Lower bound not two-engine certified: {rec['interval']['lower_status']}")
        return True, "ok"
    except (ReceiptError, KeyError, TypeError, ValueError) as exc:
        return False, str(exc)
