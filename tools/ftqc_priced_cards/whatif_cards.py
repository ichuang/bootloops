"""What-if price overlays for the UHR FTQC competition referee (research tooling, FB1).

Runs the *unmodified* competition referee (`verify.verify_program`) in this process with selected
card prices replaced. Every card still passes the referee's own registry check on its real
directory (structure, digests, verifier snapshot); only afterwards are declared what-if values
written into the card dictionary the referee prices from (`report["registry_card"]`, which
`verifier.card_sets.load_card_set` copies into the card). Card files and digests are untouched.

A what-if price certifies nothing. Every receipt records the overlay and its digest.

Zero IEEE-754 floats: values are decimal strings or `Fraction`s.
"""
from __future__ import annotations

import contextlib
import copy
import gzip
import hashlib
import json
import math
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Tuple

PREC = 80

# Fields an overlay may change.
COMPONENT_FIELDS = {"measured_upper", "p_acc_lo", "footprint_qubits", "duration_ticks"}
FACTORY_FIELDS = {"eps_out_upper", "p_acc_lo", "footprint_qubits", "duration_ticks"}


def _reject_float(tok: str) -> None:
    raise ValueError(f"IEEE-754 float literal {tok!r} forbidden")


def load_json(path: Path) -> Any:
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh:
        return json.load(fh, parse_float=_reject_float, parse_constant=_reject_float)


def dump_json(obj: Any, path: Path) -> None:
    _assert_no_floats(obj)
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    if path.suffix == ".gz":
        with gzip.open(tmp, "wt", encoding="utf-8") as fh:
            json.dump(obj, fh, sort_keys=True)
    else:
        tmp.write_text(json.dumps(obj, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    tmp.replace(path)


def _assert_no_floats(obj: Any) -> None:
    if isinstance(obj, float):
        raise TypeError("float in output")
    if isinstance(obj, dict):
        for v in obj.values():
            _assert_no_floats(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _assert_no_floats(v)


def canon_digest(obj: Any) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def dec_str(x: Fraction | Decimal | int | str, rounding=ROUND_CEILING) -> str:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = rounding
        if isinstance(x, Fraction):
            d = Decimal(x.numerator) / Decimal(x.denominator)
        else:
            d = Decimal(str(x))
        return str(+d)


# --------------------------------------------------------------------------------------------
# Overlay validation and application
# --------------------------------------------------------------------------------------------

def validate_overlay(overlay: Dict[str, Any]) -> None:
    """Overlay schema: {card_id: {"primitives": {PRIM: {field: str}}} | {"factory": {field: str}}}."""
    for cid, spec in overlay.items():
        if not isinstance(spec, dict) or not spec or set(spec) - {"primitives", "factory"}:
            raise ValueError(f"overlay for {cid!r} must have 'primitives' and/or 'factory'")
        for prim, fields in (spec.get("primitives") or {}).items():
            bad = set(fields) - COMPONENT_FIELDS
            if bad:
                raise ValueError(f"overlay {cid}.{prim}: unpriced fields {sorted(bad)}")
        bad = set(spec.get("factory") or {}) - FACTORY_FIELDS
        if bad:
            raise ValueError(f"overlay {cid}.factory: unpriced fields {sorted(bad)}")
        for fields in list((spec.get("primitives") or {}).values()) + [spec.get("factory") or {}]:
            for k, v in fields.items():
                if not isinstance(v, str):
                    raise TypeError(f"overlay {cid}.{k} must be a decimal string")
                Decimal(v)


def apply_overlay_to_card(card: Dict[str, Any], spec: Dict[str, Any]) -> Dict[str, Any]:
    """Return a copy of `card` with `spec` applied; raises on primitives the card lacks."""
    out = copy.deepcopy(card)
    prims = {p["primitive"]: p for p in out.get("primitives", [])}
    for pname, fields in (spec.get("primitives") or {}).items():
        if pname not in prims:
            raise ValueError(f"card {card.get('card_id')!r} has no primitive {pname!r}")
        p = prims[pname]
        for k, v in fields.items():
            if k in ("measured_upper", "p_acc_lo"):
                p.setdefault("certified_error", {})[k] = v
            else:
                p[k] = v
    fac = spec.get("factory") or {}
    for k, v in fac.items():
        if k in ("eps_out_upper", "p_acc_lo"):
            out.setdefault("certified_error", {})[k] = v
        else:
            out[k] = v
    return out


@contextlib.contextmanager
def overlay_referee(overlay: Dict[str, Any]) -> Iterator[Dict[str, Any]]:
    """Patch `verify.check_card` so that cards named in `overlay` are priced with what-if values.

    Yields a dict that records which overlay card ids were applied. On exit, every card id in the
    overlay must have been applied at least once (P2: an overlay that names a card outside the
    entry's card set fails loudly).
    """
    validate_overlay(overlay)
    import verify  # competition module, on sys.path

    real = verify.check_card
    applied: Dict[str, int] = {}

    def checker(directory, *, verify_receipt=True, **context):
        rep = real(directory, verify_receipt=verify_receipt, **context)
        rc = rep.get("registry_card")
        if rc is None or not rep.get("passed"):
            return rep
        cid = rc.get("card_id")
        if cid in overlay:
            rep = dict(rep)
            rep["registry_card"] = apply_overlay_to_card(rc, overlay[cid])
            applied[cid] = applied.get(cid, 0) + 1
        return rep

    verify.check_card = checker
    try:
        yield applied
    finally:
        verify.check_card = real
    missing = set(overlay) - set(applied)
    if missing:
        raise ValueError(f"overlay names cards not in the card set: {sorted(missing)}")


# --------------------------------------------------------------------------------------------
# Factory price card re-pricing on an overlaid component card
# --------------------------------------------------------------------------------------------

def _min_r_inj(r0: int, p0: Fraction, p: Fraction) -> int:
    """Smallest r >= r0 with (1-p)^r <= (1-p0)^r0 (exact)."""
    if p >= p0:
        return r0
    target = (1 - p0) ** r0
    q = 1 - p
    r, val = r0, q ** r0
    while val > target:
        r += 1
        val *= q
        if r > 100000:
            raise ValueError("no feasible r_inj")
    return r


def reprice_composed_factory(fac_prices: Dict[str, Any], code_card: Dict[str, Any], *, board: str,
                             ref_inj_p_acc: Optional[str] = None) -> Dict[str, Any]:
    """Recompute a `composed_cards` factory card's price on `code_card` (already overlaid).

    Error and acceptance come from the competition's own exact stage evaluator. The footprint is
    `sum(count * primitive footprint)` over `footprint_spec`. If the injection capacity
    (`inj_patches * floor(duration / inj_duration)`) falls short of the required attempts, the
    number of `INJ` patches is raised (and, if one `INJ` outlasts the run, the duration is raised
    to one `INJ` duration); both changes are reported.

    With `ref_inj_p_acc` (the certified `INJ` acceptance the card was designed for), a lower
    overlaid acceptance raises the per-input attempt budget `r_inj` to the smallest value whose
    exhaustion probability (1-p)^r does not exceed the certified one; the factory designer's choice,
    stated as an assumption of the what-if, not a rule of the competition.
    """
    from verifier.factory_card_builder import _eval_stages_exact  # competition module

    cert = fac_prices["certificate"]
    if "groups" in (cert.get("footprint_spec") or {}):
        raise NotImplementedError("phase-grouped footprint_spec")
    r_inj = int(cert["r_inj"]) if cert.get("r_inj") is not None else None
    r_inj_cert = r_inj
    if r_inj is not None and ref_inj_p_acc is not None:
        p_new = Fraction(next(p for p in code_card["primitives"] if p["primitive"] == "INJ")["certified_error"]["p_acc_lo"])
        r_inj = _min_r_inj(r_inj, Fraction(ref_inj_p_acc), p_new)
    p_acc, eps, req, _ = _eval_stages_exact(cert["stages"], code_card, board=board, r_inj=r_inj)
    prims = {p["primitive"]: p for p in code_card["primitives"]}
    terms = cert["footprint_spec"]["terms"]
    inj_count = sum(int(t["count"]) for t in terms if t.get("primitive") == "INJ")
    other_fp = sum(int(t["count"]) * int(prims[t["primitive"]]["footprint_qubits"]) for t in terms if t.get("primitive") != "INJ")
    dur = int(fac_prices["duration_ticks"])
    inj_dur = int(prims["INJ"]["duration_ticks"])
    inj_fp = int(prims["INJ"]["footprint_qubits"])
    stretched = False
    if inj_dur > dur:
        dur = inj_dur
        stretched = True
    windows = dur // inj_dur
    need_patches = -(-req // windows) if req else inj_count
    patches = max(inj_count, need_patches)
    fp = other_fp + patches * inj_fp
    return {
        "eps_out_upper": dec_str(eps, ROUND_CEILING),
        "p_acc_lo": dec_str(p_acc, ROUND_FLOOR),
        "footprint_qubits": str(fp),
        "duration_ticks": str(dur),
        "_diag": {"required_inj_attempts": str(req), "inj_patches": str(patches),
                  "inj_patches_declared": str(inj_count), "duration_stretched": stretched,
                  "r_inj": str(r_inj), "r_inj_certified": str(r_inj_cert)},
    }


# --------------------------------------------------------------------------------------------
# F1 DAG rewrite: remove the leaf T-distillation level, feed its consumers RAW_T
# --------------------------------------------------------------------------------------------

def _is_leaf_t_factory(fac: Dict[str, Any]) -> bool:
    states = (fac.get("outputs") or {}).get("states") or []
    if not states or any(s.get("state_type") != "T" for s in states):
        return False
    if "factory_card" in fac:
        return True
    ins = fac.get("inputs") or []
    return bool(ins) and all(i.get("source") in ("RAW_T", "INJ") for i in ins)


def rewrite_dag_f1(dag: Dict[str, Any], compute: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Return `(new_dag, info)`; raises ValueError when F1 does not apply.

    Removes every leaf T factory whose outputs go only to other factories (never to the
    computation), rewrites each consumer's inputs from such a factory to `RAW_T` and its
    schedule's matching `MAGIC_IN` allocations to `RAW_T` allocations, and drops the removed
    factories' batches and links. Done times are kept (conservative). Consumers must be inline
    factories (priced on a component card's `INJ` row).
    """
    dag = copy.deepcopy(dag)
    facs = {f["id"]: f for f in dag["factories"]}
    batch_fac = {b["batch_id"]: b["factory_id"] for b in dag["batches"]}
    comp_s = json.dumps(compute)
    used_by_compute = {batch_fac[b] for b in batch_fac if f'"{b}"' in comp_s}
    leaves = {fid for fid, f in facs.items() if _is_leaf_t_factory(f) and fid not in used_by_compute}
    if not leaves:
        raise ValueError("F1 not applicable: no leaf T factory feeding only factories")
    consumers = [f for f in dag["factories"] if f["id"] not in leaves and any(i.get("source") in leaves for i in f.get("inputs") or [])]
    if not consumers:
        raise ValueError("F1 not applicable: leaf factories have no factory consumers")
    for f in consumers:
        if "card" not in f:
            raise ValueError(f"F1 not applicable: consumer {f['id']!r} is not an inline factory")
        if any(i.get("source") not in leaves and i.get("source") not in ("RAW_T", "INJ") for i in f["inputs"]):
            # mixed inputs: only rewrite ports from removed leaves
            pass
        repl_ports = set()
        for idx, inp in enumerate(f["inputs"]):
            if inp.get("source") in leaves:
                inp["source"] = "RAW_T"
                repl_ports.add(int(inp.get("port", idx)))
        n = 0
        for cyc in (f.get("schedule") or {}).get("cycles", []):
            new_alloc = []
            for a in cyc.get("alloc", []):
                if a.get("op") == "MAGIC_IN" and int(a.get("input_port", 0)) in repl_ports:
                    qs = a["qubits"]
                    if len(qs) != 1 or a.get("state_type", "T") != "T":
                        raise ValueError(f"F1: multi-qubit MAGIC_IN in {f['id']!r}")
                    new_alloc.append({"input_idx": a["input_idx"], "input_port": a.get("input_port", 0), "op": "RAW_T", "q": qs[0]})
                    n += 1
                else:
                    new_alloc.append(a)
            cyc["alloc"] = new_alloc
        if n == 0:
            raise ValueError(f"F1: no MAGIC_IN rewritten in {f['id']!r}")
    dag["factories"] = [f for f in dag["factories"] if f["id"] not in leaves]
    removed_batches = {b["batch_id"] for b in dag["batches"] if b["factory_id"] in leaves}
    dag["batches"] = [b for b in dag["batches"] if b["batch_id"] not in removed_batches]
    dag["inter_stage_links"] = [l for l in dag.get("inter_stage_links", []) if l["from_batch"] not in removed_batches]
    return dag, {"removed_factories": sorted(leaves), "consumers": sorted(f["id"] for f in consumers),
                 "removed_batches": len(removed_batches)}


# --------------------------------------------------------------------------------------------
# One referee run under an overlay
# --------------------------------------------------------------------------------------------

def run_entry(comp_root: Path, benchmark: str, contract: str, board: str, compute_path: Path, dag_path: Path,
              overlay: Dict[str, Any], *, seed: int = 20261215, skip_functional: bool = False) -> Dict[str, Any]:
    comp_root = Path(comp_root)
    if str(comp_root) not in sys.path:
        sys.path.insert(0, str(comp_root))
    import verify

    with overlay_referee(overlay) as applied:
        rep = verify.verify_program(benchmark, contract, board, None, Path(dag_path), Path(compute_path),
                                    seed=seed, skip_functional=skip_functional)
    m = rep.get("metrics") or {}
    tl = rep.get("timeline_score") or {}
    out = {
        "benchmark_id": benchmark, "contract": contract, "board": board,
        "passed": bool(rep.get("passed")), "errors": [str(e) for e in rep.get("errors", [])],
        "overlay_digest": canon_digest(overlay), "overlay_applied": {k: str(v) for k, v in applied.items()},
        "V_phys": str(m.get("V_phys")), "Q_peak": str(m.get("Q_peak")), "D_ticks": str(m.get("D_ticks")),
        "eps_total": str(m.get("eps_total")), "target_epsilon": str(rep.get("target_epsilon")),
        "volume_split": {k: str(v) for k, v in (m.get("volume_split") or {}).items()},
        "timeline_V": str(tl.get("V_phys")), "timeline_Q_peak": str(tl.get("Q_peak")),
        "skip_functional": skip_functional,
    }
    return out
