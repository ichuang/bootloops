"""Composed 2D-yoked surface storage cards (`uhr-ftqc-concat-card-v1`, family `concat-yoked2d`).

Implements the Phase 2 exporter of `ANALYSIS-rs-over-bb-for-uhr-ftqc-2026-12-17` (DESIGN §2, §3a,
§5, §7; prove/SPEC.md ERR-2 and ERR-5):

  * `build_yoke_check_context`: the K7-A check super-instance.  One w-patch product measurement
    (`yoke_bus`) compiled by `ftqc_cards.uhr.compile_three_stage_surgery`, with `r_ext` memory
    rounds of the w patches on each side (the super-instance, ERR-5) plus `r_pad` padding rounds
    (Downgrade A), `r_merge >= 2 d_in` ([YS] C62).  Every patch logical is an observable: the
    outcome, the w-1 surviving logicals, and (readout basis = axis) the product at readout.
  * `build_patch_window_context`: a whole-stretch memory window padded in its own MEM rounds.
  * `peierls_price`: contract DEM by exact backward sweep, one `matching_peierls` certificate per
    observable in that observable's sector, summed (sector-union bound) as an exact Fraction.
  * `c2`, `yoked_epoch_bound`: the ERR-5 bound
        (M+1) [4w r_out eps_chk + c2(w) eps_B^2 + C(n,3) eps_B^3 + n(n-1) eps_I (2 eps_B + eps_I)
               + n^2 eps_I^2],   n = w^2,
    with c2(4) = 90 by enumeration and c2(w) = (3w^4 + 3w^3 - 11w^2 + 4w)/8 for 4 | w >= 8.
  * `export_yoked2d_card`: the bundle (card JSON, noiseless circuits in the competition format,
    witnesses, compiled epoch schedule, receipt with stage timings).

Zero IEEE-754 floats and zero `ast.Div` in this module.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import time
from fractions import Fraction
from math import comb
from pathlib import Path
from typing import Any, Sequence

from ftqc_codes import gf2
from ftqc_decoders.decimal_bounds import RefusalError, fraction_to_outward_strs
from ftqc_decoders.dem import DecodingProblem, transpose_bitmasks
from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_problem
from ftqc_cards.uhr.circuit_ir import (
    CircuitSpecError,
    ContractSpec,
    TickCircuit,
    backward_sweep,
    compile_contract_circuit,
    compute_max_mech_span,
    verify_noiseless_tableau,
)
from ftqc_cards.uhr.surgery_compiler import compile_three_stage_surgery, compile_uhr_memory_context

from .yoke_bus import (
    array_footprint,
    array_layout,
    array_yoke_bus,
    audit_yoke_bus,
    block_partitions,
    build_bus_code,
    linear_yoke_bus,
    surgery_layers,
)
from .yoked_surface import build_2d_yoked_code

SCHEMA = "uhr-ftqc-concat-card-v1"
TICKS_PER_ROUND = 6
_EXPECTED_NOISE = {
    "1q_gate": "D1",
    "idle": "D1",
    "2q_gate": "D2",
    "reset_z": "XE",
    "reset_x": "ZE",
    "meas_z": "XE",
    "meas_x": "ZE",
}


class ConcatCardError(ValueError):
    """Refusal with a structured tag."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code


def _frac_str(v: Fraction) -> str:
    return f"{v.numerator}/{v.denominator}"


def _up(v: Fraction) -> str:
    """Outward (upward) decimal string of an exact rational."""
    return fraction_to_outward_strs(v, digits=30)[1]


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


# ---------------------------------------------------------------------------------- contract


def load_contract(contract: Any) -> tuple[ContractSpec, dict[str, Any]]:
    """Contract from a path, a parsed JSON dict or a `ContractSpec`.

    A JSON contract must declare the uniform circuit-level channels that
    `ftqc_cards.uhr.circuit_ir.compile_contract_circuit` inserts; anything else is refused."""
    if isinstance(contract, ContractSpec):
        return contract, {"contract_name": contract.connectivity, "contract_id": None}
    if isinstance(contract, (str, Path)):
        raw = json.loads(Path(contract).read_text(encoding="utf-8"), parse_float=_refuse_float)
    elif isinstance(contract, dict):
        raw = contract
    else:
        raise ConcatCardError("INVALID-CONTRACT", f"unsupported contract type {type(contract).__name__}")
    if raw.get("schema_version") != "uhr-ftqc-contract-v1":
        raise ConcatCardError("INVALID-CONTRACT", f"schema_version {raw.get('schema_version')!r}")
    nm = raw.get("noise_model", {})
    for key, chan in _EXPECTED_NOISE.items():
        ent = nm.get(key, {})
        if ent.get("channel") != chan or ent.get("prob") != "p":
            raise ConcatCardError("CONTRACT-NOISE-MISMATCH", f"{key}: expected {chan}(p), got {ent!r}")
    spec = ContractSpec(
        connectivity=str(raw["connectivity"]),
        p=Fraction(str(raw["p"])),
        reaction_latency_ticks=int(raw["reaction_latency_ticks"]),
    )
    return spec, {"contract_name": raw.get("contract_name"), "contract_id": raw.get("contract_id")}


def _refuse_float(s: str) -> Any:
    raise ConcatCardError("FLOAT-FORBIDDEN", f"float literal {s!r} in contract")


# ------------------------------------------------------------------------------- contexts


def _check_code(w: int, d_in: int, axis: str, geometry: str, line: str, index: int, bus_height: int | None) -> dict[str, Any]:
    if geometry == "linear":
        return linear_yoke_bus(w, d_in, axis, bus_height=bus_height)
    if geometry == "array":
        return array_yoke_bus(w, d_in, axis, line, index)
    raise ConcatCardError("INVALID-GEOMETRY", f"geometry must be 'linear' or 'array', got {geometry!r}")


def build_yoke_check_context(
    w: int,
    d_in: int,
    axis: str,
    contract: Any,
    r_pad: int | None = None,
    r_merge: int | None = None,
    *,
    r_ext: int | None = None,
    readout_basis: str | None = None,
    geometry: str = "linear",
    line: str = "row",
    index: int = 0,
    bus_height: int | None = None,
) -> TickCircuit:
    """K7-A yoke-check super-instance (ERR-5, Downgrade A) as a noiseless 3-zone context.

    MEM rounds before and after the merge: `r_ext + r_pad` (default `d_in + d_in`): `r_ext` rounds
    belong to the super-instance (ERR-5 "d_in memory rounds of its w patches on each side") and
    `r_pad` rounds pad it (Downgrade A).  `r_merge` defaults to `2 d_in`; less is refused (C62).
    The circuit is checked against the contract (grid adjacency) before it is returned.
    """
    spec, _meta = load_contract(contract)
    if axis not in ("Z", "X"):
        raise ConcatCardError("INVALID-AXIS", f"axis must be 'Z' or 'X', got {axis!r}")
    rp = d_in if r_pad is None else int(r_pad)
    re_ = d_in if r_ext is None else int(r_ext)
    rm = 2 * d_in if r_merge is None else int(r_merge)
    if rm < 2 * d_in:
        raise ConcatCardError("C62-HOOK-DISTANCE-VIOLATION", f"r_merge={rm} < 2*d_in={2 * d_in}")
    if rp < d_in:
        raise ConcatCardError("DOWNGRADE-A-PADDING", f"r_pad={rp} < d_in={d_in}")
    if re_ < 0:
        raise ConcatCardError("INVALID-EXTENSION", f"r_ext={re_} < 0")
    ro = axis if readout_basis is None else readout_basis
    bc = _check_code(w, d_in, axis, geometry, line, index, bus_height)
    sl = surgery_layers(bc)
    tc = compile_three_stage_surgery(
        n_base=bc["n_base"],
        hx_base=bc["hx_base"],
        hz_base=bc["hz_base"],
        x_bars=bc["x_bars"],
        z_bars=bc["z_bars"],
        n_merged=bc["n_merged"],
        hx_merged=bc["hx_merged"],
        hz_merged=bc["hz_merged"],
        target_ops=bc["target_ops"],
        surgery_axis=axis,
        r_in=re_ + rp,
        r_merge=rm,
        r_out=re_ + rp,
        readout_basis=ro,
        block_partitions=block_partitions(bc),
        block_round_layers_override=sl["block_layers"],
        merge_round_layers_override=sl["merge_layers"],
        primitive_name="YOKE_CHECK",
    )
    tc.grid_coords = sl["coords"]
    labels = ["outcome"] + [f"surviving_{l}" for l in range(w - 1)]
    if ro == axis:
        # Product of the w patch logicals at readout against the target reference: with the
        # outcome and the w-1 surviving logicals this spans every patch logical (K7-A).
        n_meas = tc.n_meas()
        m0 = n_meas - bc["n_base"] - w
        prod = bc["target_ops"][0]
        tc.observables.append(sorted([m0 + q for q in range(bc["n_base"]) if (prod >> q) & 1] + [m0 + bc["n_base"]]))
        labels.append("product_at_readout")
    tc.meta.update(
        {
            "kind": "surface_yoke_check",
            "w": w,
            "d_in": d_in,
            "axis": axis,
            "geometry": geometry,
            "line": line,
            "index": index,
            "r_ext": re_,
            "r_pad": rp,
            "r_merge_rounds": rm,
            "instance_body_ticks": (1 + rm * TICKS_PER_ROUND + 1),
            "instance_start_tick": (re_ + rp) * TICKS_PER_ROUND,
            "observable_labels": labels,
            "observable_types": _obs_types_from_labels(labels, axis, ro),
            "bus_code": {k: bc[k] for k in ("name", "n_base", "n_merged", "trimmed_cells")},
        }
    )
    compile_contract_circuit(tc, spec)  # grid adjacency and zone rules
    return tc


def _obs_types_from_labels(labels: Sequence[str], axis: str, ro: str) -> list[str]:
    return [axis if lab == "outcome" else ro for lab in labels]


def build_yoke_check_pair(w: int, d_in: int, axis: str, contract: Any, **kw: Any) -> dict[str, TickCircuit]:
    """Both Choi readout bases of one check super-instance."""
    return {ro: build_yoke_check_context(w, d_in, axis, contract, readout_basis=ro, **kw) for ro in ("Z", "X")}


def build_patch_window_context(
    d_in: int,
    rounds: int,
    contract: Any,
    *,
    r_pad: int | None = None,
    readout_basis: str = "Z",
) -> TickCircuit:
    """Whole-stretch memory window of one patch, padded in its own MEM rounds (Downgrade A)."""
    spec, _meta = load_contract(contract)
    rp = d_in if r_pad is None else int(r_pad)
    if rp < d_in:
        raise ConcatCardError("DOWNGRADE-A-PADDING", f"r_pad={rp} < d_in={d_in}")
    if rounds < 1:
        raise ConcatCardError("INVALID-ROUNDS", f"rounds={rounds} < 1")
    bc = build_bus_code(d_in, [(0, 0)], [], "Z", name=f"patch_d{d_in}")
    sl = surgery_layers(bc)
    tc = compile_uhr_memory_context(
        bc["n_base"],
        hx=bc["hx_base"],
        hz=bc["hz_base"],
        x_bars=bc["x_bars"],
        z_bars=bc["z_bars"],
        r_in=rp,
        r_inst=rounds,
        r_out=rp,
        basis=readout_basis,
        round_layers_override=sl["merge_layers"],
    )
    tc.grid_coords = sl["coords"]
    tc.meta.update(
        {
            "kind": "surface_mem",
            "d_in": d_in,
            "rounds": rounds,
            "r_pad": rp,
            "instance_start_tick": rp * TICKS_PER_ROUND,
            "instance_body_ticks": rounds * TICKS_PER_ROUND,
            "observable_labels": ["logical"],
            "observable_types": [readout_basis],
        }
    )
    compile_contract_circuit(tc, spec)
    return tc


# ------------------------------------------------------------------------- DEM and Peierls


def _meas_types(flat: Sequence[tuple[Any, ...]]) -> list[str]:
    out: list[str] = []
    for op in flat:
        if op[0] == "M":
            out.extend("Z" * len(op[1]))
        elif op[0] == "MX":
            out.extend("X" * len(op[1]))
    return out


def _rec_type(recs: Sequence[int], mt: Sequence[str], what: str) -> str:
    ts = {mt[r] for r in recs}
    if len(ts) != 1:
        raise ConcatCardError("MIXED-SECTOR", f"{what} mixes M and MX records")
    return ts.pop()


def verify_noiseless(tc: TickCircuit, contract: Any, *, tableau: bool = True) -> dict[str, Any]:
    """Determinism of every detector and observable (backward sweep) plus the signed tableau."""
    spec, _ = load_contract(contract)
    t0 = time.perf_counter_ns()
    flat, metrics = compile_contract_circuit(tc, spec)
    nondet, mechs = backward_sweep(flat, tc.nq, tc.detectors, tc.observables)
    t1 = time.perf_counter_ns()
    if nondet:
        raise ConcatCardError("NONDETERMINISTIC", f"nondeterministic bits {nondet:#x}")
    ok = True
    msg = "skipped"
    if tableau:
        ok, msg = verify_noiseless_tableau(flat, tc.nq, tc.detectors, tc.observables)
        if not ok:
            raise ConcatCardError("TABLEAU-SIGN-FAIL", msg)
    t2 = time.perf_counter_ns()
    return {
        "metrics": metrics,
        "mechanisms": len(mechs),
        "max_mech_round_span": compute_max_mech_span(mechs, tc.det_rounds, len(tc.detectors)),
        "tableau": msg,
        "ns_sweep": t1 - t0,
        "ns_tableau": t2 - t1,
        "_flat": flat,
        "_mechs": mechs,
    }


def peierls_price(
    circuit: TickCircuit,
    contract: Any,
    *,
    observables: Sequence[int] | None = None,
    noise: str = "depolarizing",
    mgf_mode: str = "bernoulli",
    optimize_chernoff_t: bool = True,
    precomputed: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Sector-union Peierls bound on the context's logical failure.

    For each observable, the DEM of the contract circuit is projected onto that observable's
    sector (detectors whose records have its measurement type), mechanisms with equal projected
    columns are summed (union bound per edge), and `certify_matching_peierls` bounds equal-weight
    MWPM failure.  Non-graphlike projections are refused (`NON-GRAPHLIKE-MECHANISM`); the
    Bernoulli MGF is refused under local-stochastic noise (`BERNOULLI-LS-FORBIDDEN`), both by
    `matching_peierls` itself.  The returned bound is the exact sum over observables.
    """
    spec, _ = load_contract(contract)
    pre = precomputed if precomputed is not None else verify_noiseless(circuit, spec, tableau=False)
    flat = pre["_flat"]
    mechs = pre["_mechs"]
    mt = _meas_types(flat)
    nd = len(circuit.detectors)
    det_t = [_rec_type(dt, mt, f"detector {i}") for i, dt in enumerate(circuit.detectors)]
    obs_ids = list(range(len(circuit.observables))) if observables is None else [int(o) for o in observables]
    sha = hashlib.sha256(circuit_card_text(circuit).encode("utf-8")).hexdigest()
    per_obs: list[dict[str, Any]] = []
    total = Fraction(0)
    for o in obs_ids:
        t0 = time.perf_counter_ns()
        sec = _rec_type(circuit.observables[o], mt, f"observable {o}")
        sel = [i for i in range(nd) if det_t[i] == sec]
        remap = {old: new for new, old in enumerate(sel)}
        sel_mask = 0
        for i in sel:
            sel_mask |= 1 << i
        obit = nd + o
        acc: dict[tuple[int, int], Fraction] = {}
        for _loc, _lab, p, mask in mechs:
            ob = (mask >> obit) & 1
            dm = mask & sel_mask
            if dm == 0 and ob == 0:
                continue
            proj = 0
            cur = dm
            while cur:
                lsb = cur & -cur
                proj |= 1 << remap[lsb.bit_length() - 1]
                cur ^= lsb
            key = (proj, ob)
            acc[key] = acc.get(key, Fraction(0)) + p
        keys = sorted(acc)
        mech_det = [k[0] for k in keys]
        check_rows = list(transpose_bitmasks(mech_det, len(sel)))
        obs_row = 0
        for j, k in enumerate(keys):
            if k[1]:
                obs_row |= 1 << j
        priors = [acc[k] for k in keys]
        if any(q > Fraction(1, 2) for q in priors):
            raise ConcatCardError("EDGE-PRIOR-ABOVE-HALF", "aggregated edge prior exceeds 1/2")
        problem = DecodingProblem.from_matrices(
            check_rows,
            [obs_row],
            len(keys),
            name=f"{circuit.meta.get('kind', 'context')}_obs{o}_{sec}",
            priors=priors,
        )
        mg = extract_matching_graph_from_problem(problem, None, noise=noise, obs_index=0)
        res = certify_matching_peierls(mg, mgf_mode=mgf_mode, optimize_chernoff_t=optimize_chernoff_t)
        eps = Fraction(res["ler_hi_exact"])
        total += eps
        t1 = time.perf_counter_ns()
        per_obs.append(
            {
                "observable": o,
                "label": (circuit.meta.get("observable_labels") or [None] * (o + 1))[o] if o < len(circuit.meta.get("observable_labels", [])) else None,
                "sector": sec,
                "sector_detectors": len(sel),
                "graph_edges": len(keys),
                "d_circ": res.get("d_circ"),
                "ler_hi_exact": res["ler_hi_exact"],
                "ler_hi": res["ler_hi"],
                "witness": res,
                "ns": t1 - t0,
            }
        )
    total = min(Fraction(1), total)
    return {
        "mode": "sector_union_matching_peierls",
        "noise": noise,
        "mgf_mode": mgf_mode,
        "circuit_card_sha256": sha,
        "eps_exact": total,
        "eps_exact_str": _frac_str(total),
        "eps_upward": fraction_to_outward_strs(total, digits=30)[1],
        "d_circ_min": min((r["d_circ"] for r in per_obs if r["d_circ"] is not None), default=None),
        "per_observable": per_obs,
    }


# ------------------------------------------------------------------------------ outer bound


def _pair_fractions(hdet: Sequence[int], hstab: Sequence[int], n: int) -> dict[int, Fraction]:
    """Uniform-tie min-weight failure fraction of every weight-2 pattern (one Pauli type)."""
    syn1: dict[tuple[int, ...], int] = {}
    for a in range(n):
        syn1[tuple(((h >> a) & 1) for h in hdet)] = a
    stab = gf2.Echelon(list(hstab))
    bysyn: dict[tuple[int, ...], list[int]] = {}
    for a in range(n):
        for b in range(a + 1, n):
            e = (1 << a) | (1 << b)
            bysyn.setdefault(tuple(((h & e).bit_count() & 1) for h in hdet), []).append(e)
    out: dict[int, Fraction] = {}
    for s, lst in bysyn.items():
        if s in syn1 or not any(s):
            raise ConcatCardError("C2-STRUCTURE", "a weight-2 pattern shares a syndrome with weight <= 1")
        for e in lst:
            bad = sum(1 for c in lst if (e ^ c) and (e ^ c) not in stab)
            out[e] = Fraction(bad, len(lst))
    return out


def c2_enumerated(w: int) -> Fraction:
    """c2(w) = sum over patch pairs of P[fail | Y on both], both sectors, independent uniform coins."""
    code = build_2d_yoked_code(w)
    n = int(code["n_o"])
    hx = code["hx_rows"]
    hz = code["hz_rows"]
    fz = _pair_fractions(hx, hz, n)  # Z deposits: detected by X checks, modulo Z stabilizers
    fx = _pair_fractions(hz, hx, n)
    tot = Fraction(0)
    for e, f in fz.items():
        tot += 1 - (1 - f) * (1 - fx[e])
    return tot


def c2_closed_form(w: int) -> Fraction:
    if w % 4 or w < 8:
        raise ConcatCardError("C2-CLOSED-FORM-RANGE", f"closed form holds for 4 | w >= 8, got w={w}")
    return Fraction(3 * w**4 + 3 * w**3 - 11 * w**2 + 4 * w, 8)


def c2(w: int, *, tie_coins: str = "uniform") -> Fraction:
    """ERR-5 pair coefficient: enumeration at w = 4, closed form for 4 | w >= 8, C(w^2, 2) for
    non-uniform tie coins."""
    if tie_coins == "fixed":
        return Fraction(comb(w * w, 2))
    if tie_coins != "uniform":
        raise ConcatCardError("INVALID-TIE-COINS", f"tie_coins must be 'uniform' or 'fixed', got {tie_coins!r}")
    if w == 4:
        return c2_enumerated(4)
    return c2_closed_form(w)


def yoked_epoch_bound(
    w: int,
    r_out: int,
    eps_chk: Fraction | int | str,
    eps_B: Fraction | int | str,
    eps_I: Fraction | int | str,
    M: int,
    *,
    tie_coins: str = "uniform",
) -> dict[str, Any]:
    """ERR-5: P(outer failure in M epochs) <= (M+1) B_ep (exact Fractions, uncapped and capped)."""
    for name, v in (("eps_chk", eps_chk), ("eps_B", eps_B), ("eps_I", eps_I)):
        if isinstance(v, bool) or not isinstance(v, (Fraction, int, str)):
            raise ConcatCardError("FLOAT-FORBIDDEN", f"{name} must be exact, got {type(v).__name__}")
    ec = Fraction(eps_chk)
    eb = Fraction(eps_B)
    ei = Fraction(eps_I)
    if min(ec, eb, ei) < 0:
        raise ConcatCardError("NEGATIVE-RATE", "rates must be >= 0")
    if type(r_out) is not int or r_out < 1 or r_out % 2 == 0:
        raise ConcatCardError("INVALID-R-OUT", f"r_out must be an odd int >= 1 (majority vote), got {r_out!r}")
    if type(M) is not int or M < 1:
        raise ConcatCardError("INVALID-M", f"M must be an int >= 1, got {M!r}")
    n = w * w
    cc = c2(w, tie_coins=tie_coins)
    terms = {
        "check": 4 * w * r_out * ec,
        "pair": cc * eb * eb,
        "triple": comb(n, 3) * eb * eb * eb,
        "idle_mixed": n * (n - 1) * ei * (2 * eb + ei),
        "idle_sq": n * n * ei * ei,
    }
    b_ep = sum(terms.values(), Fraction(0))
    total = (M + 1) * b_ep
    return {
        "formula": "ERR-5: (M+1)*[4w*r_out*eps_chk + c2(w)*eps_B^2 + C(n,3)*eps_B^3 + n(n-1)*eps_I*(2eps_B+eps_I) + n^2*eps_I^2]",
        "w": w,
        "n": n,
        "r_out": r_out,
        "M": M,
        "tie_coins": tie_coins,
        "c2": _frac_str(cc),
        "terms": {k: _frac_str(v) for k, v in terms.items()},
        "B_ep": b_ep,
        "bound": total,
        "bound_capped": min(Fraction(1), total),
        "bound_str": _frac_str(total),
        "bound_upward": fraction_to_outward_strs(min(Fraction(1), total), digits=30)[1],
    }


# ----------------------------------------------------------------------------- circuit text


def circuit_card_text(tc: TickCircuit) -> str:
    """Noiseless competition-format context circuit (ZONE_*, QUBIT_COORDS, INSTANCE markers)."""
    lines: list[str] = []
    refs = sorted(tc.noiseless_qubits)
    if refs:
        lines.append("#!REF_QUBITS " + " ".join(str(q) for q in refs))
    for q in sorted(tc.grid_coords or {}):
        x, y = tc.grid_coords[q]
        lines.append(f"QUBIT_COORDS({x}, {y}) {q}")
    zone = None
    body_idx = 0
    start = int(tc.meta.get("instance_start_tick", 0))
    stop = start + int(tc.meta.get("instance_body_ticks", 1))
    zname = {"ENCODE": "ZONE_ENCODE", "BODY": "ZONE_BODY", "READOUT": "ZONE_READOUT"}
    for z, ops in tc.ticks:
        if z != zone:
            lines.append(zname[z])
            zone = z
        if z == "BODY" and body_idx == start:
            lines.append("INSTANCE_START")
        for op in ops:
            lines.append(f"{op[0]} " + " ".join(str(q) for q in op[1]))
        lines.append("TICK")
        if z == "BODY":
            body_idx += 1
            if body_idx == stop:
                lines.append("INSTANCE_END")
    if body_idx < stop:
        raise ConcatCardError(
            "INSTANCE-UNCLOSED",
            f"instance [{start}, {stop}) runs past the last ZONE_BODY tick ({body_idx} body ticks)",
        )
    nm = tc.n_meas()
    for det in tc.detectors:
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in det))
    for k, ob in enumerate(tc.observables):
        lines.append(f"OBSERVABLE_INCLUDE({k}) " + " ".join(f"rec[{r - nm}]" for r in ob))
    return "\n".join(lines) + "\n"


def _prob_text(p: Fraction) -> str:
    """Exact decimal text of a terminating rational (refuses non-terminating values)."""
    den = p.denominator
    twos = 0
    fives = 0
    while den % 2 == 0:
        den //= 2
        twos += 1
    while den % 5 == 0:
        den //= 5
        fives += 1
    if den != 1:
        raise ConcatCardError("NONTERMINATING-PROB", f"{p} has no exact decimal form")
    k = max(twos, fives)
    scaled = p.numerator * (10**k) // p.denominator
    s = str(scaled).rjust(k + 1, "0")
    return s[: len(s) - k] + ("." + s[len(s) - k :] if k else "")


def circuit_stim_noisy_text(tc: TickCircuit, contract: Any) -> str:
    """Noisy Stim text of the contract circuit (for Monte Carlo oracles only; never certified)."""
    spec, _ = load_contract(contract)
    flat, _m = compile_contract_circuit(tc, spec)
    chan = {"XE": "X_ERROR", "ZE": "Z_ERROR", "D1": "DEPOLARIZE1", "D2": "DEPOLARIZE2"}
    lines: list[str] = []
    for op in flat:
        if op[0] in chan:
            lines.append(f"{chan[op[0]]}({_prob_text(op[1])}) " + " ".join(str(q) for q in op[2]))
        elif op[0] == "SDG":
            lines.append("S_DAG " + " ".join(str(q) for q in op[1]))
        elif op[0] == "I":
            continue
        else:
            lines.append(f"{op[0]} " + " ".join(str(q) for q in op[1]))
    nm = tc.n_meas()
    for det in tc.detectors:
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in det))
    for k, ob in enumerate(tc.observables):
        lines.append(f"OBSERVABLE_INCLUDE({k}) " + " ".join(f"rec[{r - nm}]" for r in ob))
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------------------------ export


def _sha_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def canonical_json_sha256(obj: Any) -> str:
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return _sha_bytes(raw)


def card_digest(card: dict[str, Any], file_sha: dict[str, str], component_digests: Sequence[str]) -> str:
    """DESIGN §3a: SHA-256 (canonical JSON) over the card minus `card_digest` and
    `certified_error`, the SHA-256 of every referenced file, and the component digests."""
    core = {k: v for k, v in card.items() if k not in ("card_digest", "certified_error")}
    return canonical_json_sha256(
        {"card": core, "files": sorted([p, h] for p, h in file_sha.items()), "components": list(component_digests)}
    )


def _hex_row(mask: int, n: int) -> str:
    return format(mask, f"0{_ceil_div(n, 4)}x")


def yoked_epoch_schedule(w: int, d_in: int, r_out: int, r_merge: int, E_per: int) -> dict[str, Any]:
    """Compiled epoch schedule: memory block, then r_out repetitions of the four check layers
    (each layer partitions the w^2 patches, so every patch is in exactly one check per layer and
    the check block has no idle stretch: eps_I = 0)."""
    code = build_2d_yoked_code(w)
    fam = {"X": [("row", i) for i in range(w)] + [("col", i) for i in range(w)],
           "Z": [("bicol", i) for i in range(w)] + [("birow", i) for i in range(w)]}
    layers = [("X", "row"), ("X", "col"), ("Z", "bicol"), ("Z", "birow")]
    steps: list[dict[str, Any]] = [{"kind": "memory", "rounds": E_per * d_in, "patches": "all"}]
    inst = 0
    for rep in range(r_out):
        for axis, line in layers:
            checks = [i for (ln, i) in fam[axis] if ln == line]
            steps.append({"kind": "check_layer", "rep": rep, "axis": axis, "line": line, "checks": checks,
                          "rounds": r_merge, "ticks": r_merge * TICKS_PER_ROUND + 2})
            inst += len(checks)
    # every patch in exactly one check of every layer
    for axis, line in layers:
        sel = [r for r, (ln, _i) in zip(_layer_rows(w, axis), fam[axis]) if ln == line]
        acc = 0
        for r in sel:
            if acc & r:
                raise ConcatCardError("LAYER-OVERLAP", f"layer {axis}-{line} not a partition")
            acc |= r
        if acc != (1 << (w * w)) - 1:
            raise ConcatCardError("LAYER-COVER", f"layer {axis}-{line} misses a patch")
    xs = set(code["hx_rows"])
    zs = set(code["hz_rows"])
    if set(_layer_rows(w, "X")) != xs or set(_layer_rows(w, "Z")) != zs:
        raise ConcatCardError("LAYER-CODE-MISMATCH", "schedule families differ from build_2d_yoked_code")
    ticks = E_per * d_in * TICKS_PER_ROUND + sum(s.get("ticks", 0) for s in steps if s["kind"] == "check_layer")
    return {"steps": steps, "check_instances": inst, "epoch_ticks": ticks, "eps_I_stretches": 0}


def _layer_rows(w: int, axis: str) -> list[int]:
    """Outer check masks in the order of `yoked_epoch_schedule`'s families."""
    idx = lambda r, c: r * w + c
    if axis == "X":
        rows = [sum(1 << idx(r, c) for c in range(w)) for r in range(w)]
        cols = [sum(1 << idx(r, c) for r in range(w)) for c in range(w)]
        return rows + cols
    bicol = []
    for k in range(w):
        i, rho = divmod(k, 2)
        bicol.append(sum(1 << idx(r, c) for r in range(rho, w, 2) for c in (2 * i, 2 * i + 1)))
    birow = []
    for k in range(w):
        j, g = divmod(k, 2)
        birow.append(sum(1 << idx(r, c) for r in (2 * j, 2 * j + 1) for c in range(g, w, 2)))
    return bicol + birow


def outer_check_patches(w: int, d: int, axis: str, line: str, index: int) -> list[tuple[int, int]]:
    """Patches (r, c) of one outer check, in the patch order of `array_yoke_bus`."""
    bc = array_yoke_bus(w, d, axis, line, index)
    pitch = array_layout(w, d)["pitch"]
    return [(j0 // pitch, i0 // pitch) for i0, j0 in bc["patch_origins"]]


def export_yoked2d_card(
    out_dir: str | Path,
    *,
    w: int,
    d_in: int,
    contract: Any,
    r_out: int = 3,
    M: int = 1,
    E_per: int = 1,
    r_pad: int | None = None,
    r_ext: int | None = None,
    r_merge: int | None = None,
    tie_coins: str = "uniform",
    noise: str = "depolarizing",
    mgf_mode: str = "bernoulli",
    bootloops_commit: str = "unknown",
    tableau: bool = True,
) -> dict[str, Any]:
    """Build, verify, price and export one `concat-yoked2d` card bundle (Peierls components).

    Superseded for competition cards (2026-12-18): the referee refuses these bundles (Peierls
    components, pre-referee schema, `card_digest` over {"card", "files", "components"}, gzip
    schedule bytes).  Use `yoked2d_card.export_yoked2d_composed_card`.  Kept for the archived
    Peierls bundles and the `export` CLI.

    The four check families of the [G] code are compiled on the fixed array (X: rows, columns;
    Z: bi-columns, bi-rows); each family is priced on its index-0 member (members of a family
    are translates by an even multiple of the pitch, so their compiled circuits are isomorphic).
    `eps_chk` is the maximum over families; `eps_B` is the padded whole-stretch window of
    `max(E_per d_in, ceil(latency / 6))` rounds; `eps_I = 0` (no idle stretch in the check block).
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    spec, cmeta = load_contract(contract)
    rp = d_in if r_pad is None else r_pad
    re_ = d_in if r_ext is None else r_ext
    rm = 2 * d_in if r_merge is None else r_merge
    timings: dict[str, Any] = {}
    files: dict[str, bytes] = {}
    components: list[dict[str, Any]] = []
    component_digests: list[str] = []
    contexts: list[dict[str, Any]] = []

    def _stage(name: str, ns: int) -> None:
        timings[name] = timings.get(name, 0) + ns

    def _price_ctx(tag: str, tc: TickCircuit, dem_kind: str, obs: Sequence[int] | None) -> dict[str, Any]:
        t0 = time.perf_counter_ns()
        pre = verify_noiseless(tc, spec, tableau=tableau)
        t1 = time.perf_counter_ns()
        pr = peierls_price(tc, spec, observables=obs, noise=noise, mgf_mode=mgf_mode, precomputed=pre)
        t2 = time.perf_counter_ns()
        _stage(f"{tag}.noiseless_checks_ns", t1 - t0)
        _stage(f"{tag}.peierls_ns", t2 - t1)
        text = circuit_card_text(tc).encode("utf-8")
        cpath = f"circuits/{tag}.stim"
        wpath = f"witnesses/{tag}.json"
        wit = {
            "schema": "concat-peierls-witness-v1",
            "context": tag,
            "dem_kind": dem_kind,
            "contract": cmeta,
            "circuit_path": cpath,
            "circuit_sha256": _sha_bytes(text),
            "observables": [r["observable"] for r in pr["per_observable"]],
            "eps_exact": pr["eps_exact_str"],
            "eps_upward": pr["eps_upward"],
            "noise": noise,
            "mgf_mode": mgf_mode,
            "per_observable": [{k: v for k, v in r.items() if k != "ns"} for r in pr["per_observable"]],
        }
        wbytes = (json.dumps(wit, sort_keys=True, indent=1) + "\n").encode("utf-8")
        files[cpath] = text
        files[wpath] = wbytes
        comp = {"source": "peierls", "dem_kind": dem_kind, "circuit_path": cpath, "witness_path": wpath,
                "sector": "+".join(sorted({r["sector"] for r in pr["per_observable"]})),
                "observables": wit["observables"], "eps_exact": pr["eps_exact_str"]}
        components.append(comp)
        component_digests.append(_sha_bytes(wbytes))
        info = {
            "tag": tag,
            "nq": tc.nq,
            "detectors": len(tc.detectors),
            "observables": len(tc.observables),
            "mechanisms": pre["mechanisms"],
            "max_mech_round_span": pre["max_mech_round_span"],
            "d_circ_min": pr["d_circ_min"],
            "eps_exact": pr["eps_exact_str"],
            "eps_upward": pr["eps_upward"],
            "ns_sweep": pre["ns_sweep"],
            "ns_tableau": pre["ns_tableau"],
            "ns_peierls": t2 - t1,
        }
        contexts.append(info)
        return {"eps": pr["eps_exact"], "info": info}

    # ---- check families
    families = [("X", "row"), ("X", "col"), ("Z", "bicol"), ("Z", "birow")]
    eps_family: dict[str, Fraction] = {}
    audits: dict[str, Any] = {}
    for axis, line in families:
        fam = f"check_{axis.lower()}_{line}"
        t0 = time.perf_counter_ns()
        bc = array_yoke_bus(w, d_in, axis, line, 0)
        audits[fam] = audit_yoke_bus(bc)
        t1 = time.perf_counter_ns()
        _stage(f"{fam}.merged_code_ns", t1 - t0)
        eps_f = Fraction(0)
        for ro in ("Z", "X"):
            t2 = time.perf_counter_ns()
            tc = build_yoke_check_context(w, d_in, axis, spec, r_pad=rp, r_merge=rm, r_ext=re_,
                                          readout_basis=ro, geometry="array", line=line, index=0)
            _stage(f"{fam}.compile_ns", time.perf_counter_ns() - t2)
            # in the readout != axis context the outcome is priced already in the other context
            obs = [i for i, lab in enumerate(tc.meta["observable_labels"]) if not (ro != axis and lab == "outcome")]
            eps_f += _price_ctx(f"{fam}_w{w}_d{d_in}_ro{ro.lower()}", tc, "surface_yoke_check", obs)["eps"]
        eps_family[fam] = min(Fraction(1), eps_f)  # a probability: the family sum is capped at 1
    eps_chk = max(eps_family.values())

    # ---- patch window (B-stretch)
    lat_rounds = _ceil_div(spec.reaction_latency_ticks, TICKS_PER_ROUND)
    rounds_B = max(E_per * d_in, lat_rounds)
    eps_B = Fraction(0)
    for ro in ("Z", "X"):
        t0 = time.perf_counter_ns()
        tc = build_patch_window_context(d_in, rounds_B, spec, r_pad=rp, readout_basis=ro)
        _stage("patch_window.compile_ns", time.perf_counter_ns() - t0)
        eps_B += _price_ctx(f"patch_window_d{d_in}_r{rounds_B}_ro{ro.lower()}", tc, "surface_mem", None)["eps"]
    eps_B = min(Fraction(1), eps_B)
    eps_I = Fraction(0)

    # ---- outer code, schedule, bound
    t0 = time.perf_counter_ns()
    code = build_2d_yoked_code(w)
    sched = yoked_epoch_schedule(w, d_in, r_out, rm, E_per)
    bound = yoked_epoch_bound(w, r_out, eps_chk, eps_B, eps_I, M, tie_coins=tie_coins)
    _stage("outer_bound_ns", time.perf_counter_ns() - t0)
    if sched["check_instances"] != 4 * w * r_out:
        raise ConcatCardError("SCHEDULE-COUNT", f"{sched['check_instances']} check instances != 4w r_out")

    sbuf = io.BytesIO()
    with gzip.GzipFile(fileobj=sbuf, mode="wb", mtime=0) as gz:
        gz.write((json.dumps(sched, sort_keys=True) + "\n").encode("utf-8"))
    files["schedule/epoch.json.gz"] = sbuf.getvalue()

    n_o = int(code["n_o"])
    fp = array_footprint(w, d_in)
    card: dict[str, Any] = {
        "schema_version": SCHEMA,
        "card_id": f"concat_yoked2d_w{w}_d{d_in}_{cmeta.get('contract_name') or spec.connectivity}",
        "contract": cmeta.get("contract_name") or spec.connectivity,
        "family": "concat-yoked2d",
        "evidence_tier": "composed_concat",
        "admissibility": "admissible",
        "conditional_on": "H1 inner containment for decoder-defined windows (K8' CONFIRMED-CONDITIONAL, ERR-5)",
        "primitives": ["MEM"],
        "outer": {
            "kind": "css_gf2",
            "css_gf2": {"n": n_o, "hx_rows": [_hex_row(r, n_o) for r in code["hx_rows"]],
                        "hz_rows": [_hex_row(r, n_o) for r in code["hz_rows"]],
                        "claimed_k": int(code["k_o"]), "claimed_d": 4},
            "decoding": "hard",
            "decoder_rule": ("per sector: majority of the r_out repetitions of each of the 2w measured checks; "
                             "abstain (no correction, frame kept) when the voted syndrome is inconsistent; "
                             "else minimum-weight correction over all w^2 patches with independent uniform tie coins"),
            "tie_coins": tie_coins,
            "mixing": "none",
        },
        "module": {"rows": w, "cols": w, "inner_blocks": n_o, "inner_distance": d_in,
                   "logical_qubits": int(code["k_o"]), "physical_qubits": fp["physical_qubits"],
                   "patch_qubits": fp["patch_qubits"], "routing_qubits": fp["routing_qubits"]},
        "components": components,
        "schedule": {"round_ticks": sched["epoch_ticks"], "epoch_rounds_memory": E_per * d_in,
                     "r_out": r_out, "r_merge": rm, "r_ext": re_, "r_pad": rp, "M": M,
                     "instances_per_round": [{"component": "check_*", "per_block_uses": 4 * r_out, "support": "row"},
                                             {"component": "patch_window_*", "per_block_uses": 1, "support": "single"}],
                     "check_instances": sched["check_instances"], "rounds_B": rounds_B,
                     "compiled_path": "schedule/epoch.json.gz", "worst_case_over_mixing": True},
        "certified_error": {
            "MEM": bound["bound_upward"],
            "MEM_exact_sha256": _sha_bytes(bound["bound_str"].encode("utf-8")),
            "bound_terms": {"eps_chk": _up(eps_chk), "eps_B": _up(eps_B), "eps_I": _up(eps_I),
                            "eps_check_families": {k: _up(v) for k, v in eps_family.items()},
                            **{k: _up(Fraction(v)) for k, v in bound["terms"].items()},
                            "c2": bound["c2"], "M_plus_1": M + 1, "rounding": "upward, 30 significant digits"},
        },
        "provenance": {"bootloops_commit": bootloops_commit, "exporter": "ftqc_compose/concat_card.py"},
    }
    file_sha = {p: _sha_bytes(b) for p, b in files.items()}
    card["card_digest"] = card_digest(card, file_sha, component_digests)
    for p, b in files.items():
        fp_ = out.joinpath(p)
        fp_.parent.mkdir(parents=True, exist_ok=True)
        fp_.write_bytes(b)
    out.joinpath("card.json").write_text(json.dumps(card, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    receipt = {
        "schema": "concat-card-receipt-v1",
        "card_id": card["card_id"],
        "card_digest": card["card_digest"],
        "file_sha256": file_sha,
        "merged_code_audits": audits,
        "contexts": contexts,
        "bound": {k: (v if not isinstance(v, Fraction) else _frac_str(v)) for k, v in bound.items()},
        "timings_ns": timings,
        "parameters": {"w": w, "d_in": d_in, "r_out": r_out, "M": M, "E_per": E_per, "r_pad": rp, "r_ext": re_,
                       "r_merge": rm, "rounds_B": rounds_B, "noise": noise, "mgf_mode": mgf_mode, "tableau": tableau},
    }
    out.joinpath("receipt.json").write_text(json.dumps(receipt, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    return {"card": card, "receipt": receipt, "eps_chk": eps_chk, "eps_B": eps_B, "eps_I": eps_I, "bound": bound}


# ------------------------------------------------------- yoke-check component card (PPM_IN)


COMPONENT_SCHEMA = "uhr-ftqc-card-v1"


def _referee_card_digest(card: dict[str, Any], files_hashes: dict[str, str]) -> str:
    """Reproduction of the competition referee's `verify_card.compute_card_digest` for a
    `uhr-ftqc-card-v1` card (non-interface branch): the listed top-level keys only, every
    primitive minus `certified_error`, and the SHA-256 of every context circuit and decoder file."""
    frozen = {
        "schema_version": card["schema_version"],
        "card_id": card["card_id"],
        "contract": card["contract"],
        "d_window": card["d_window"],
        "block": card["block"],
        "decoder": card.get("decoder") or {},
        "primitives": [{k: v for k, v in p.items() if k != "certified_error"} for p in card["primitives"]],
        "files_hashes": files_hashes,
    }
    return canonical_json_sha256(frozen)


def _readout_ref_bases(tc: TickCircuit) -> dict[int, tuple[int, str]]:
    """Measurement index -> (reference position, basis) for every reference-qubit measurement."""
    refs = sorted(tc.noiseless_qubits)
    pos = {q: i for i, q in enumerate(refs)}
    out: dict[int, tuple[int, str]] = {}
    m = 0
    for _z, ops in tc.ticks:
        for op in ops:
            if op[0] in ("M", "MX"):
                for q in op[1]:
                    if q in pos:
                        out[m] = (pos[q], "Z" if op[0] == "M" else "X")
                    m += 1
    return out


def _ref_paulis(tc: TickCircuit) -> list[str]:
    """Pauli string on the reference qubits of each observable, read off its reference records
    (the referee's Claim 01-R check reads them the same way)."""
    info = _readout_ref_bases(tc)
    nref = len(tc.noiseless_qubits)
    out: list[str] = []
    for ob in tc.observables:
        acc = ["I"] * nref
        for r in ob:
            if r in info:
                i, b = info[r]
                if acc[i] == "I":
                    acc[i] = b
                elif acc[i] == b:
                    acc[i] = "I"
                else:
                    raise ConcatCardError("REF-PAULI-MIXED", f"reference {i} measured in two bases")
        out.append("".join(acc))
    return out


def _body_qubits(tc: TickCircuit) -> list[int]:
    qs: set[int] = set()
    for z, ops in tc.ticks:
        if z == "BODY":
            for op in ops:
                qs.update(op[1])
    return sorted(qs)


def _text_instance_ticks(text: str) -> int:
    inside = False
    n = 0
    for line in text.splitlines():
        if line == "INSTANCE_START":
            inside = True
        elif line == "INSTANCE_END":
            inside = False
        elif inside and line == "TICK":
            n += 1
    return n


def _witness_context(tc_dual: TickCircuit, w: int, n_base: int, dual_bar: int) -> TickCircuit:
    """E02 witness: the readout-dual context with observables [outcome, single-patch dual logical
    on the data alone].  Same ZONE_ENCODE and ZONE_BODY (the same compiled ticks)."""
    n_meas = tc_dual.n_meas()
    m0 = n_meas - n_base - w
    dual = sorted(m0 + q for q in range(n_base) if (dual_bar >> q) & 1)
    wit = TickCircuit(
        nq=tc_dual.nq,
        ticks=tc_dual.ticks,
        detectors=tc_dual.detectors,
        observables=[list(tc_dual.observables[0]), dual],
        det_rounds=tc_dual.det_rounds,
        noiseless_qubits=tc_dual.noiseless_qubits,
        live_body_qubits=tc_dual.live_body_qubits,
        grid_coords=tc_dual.grid_coords,
        meta=dict(tc_dual.meta, observable_labels=["outcome", "witness_dual_patch0"]),
    )
    return wit


def export_yoke_check_card(
    w: int,
    d_in: int,
    axis: str,
    contract_path: str | Path,
    out_dir: str | Path,
    *,
    anchors: Sequence[str],
    anchor_shots: Sequence[int],
    witness_shots: int = 2000,
    geometry: str = "linear",
    line: str = "row",
    index: int = 0,
    bus_height: int | None = None,
    card_id: str | None = None,
    decoder_dir: str | Path | None = None,
    referee_root: str | Path | None = None,
    check_noiseless: bool = True,
    bootloops_commit: str = "unknown",
    contributed_by: str | None = None,
) -> dict[str, Any]:
    """Export ONE yoke-check super-instance as a competition `uhr-ftqc-card-v1` card offering
    only `PPM_IN` (anchored), for certification by `verify_card.py --certify` and binding by
    digest as the `eps_chk` component of a `concat-yoked2d` card.

    Block: k = w rotated surface patches of distance d_in, `n_physical = w d_in^2` (data qubits,
    as the shipped surface cards count them), `d_window = d_in`.  The circuit is the ERR-5 /
    Downgrade-A super-instance of `build_yoke_check_context` (r_in = r_out = 2 d_in MEM rounds,
    merge of 2 d_in rounds between INSTANCE_START/END; `r_in_rounds = r_out_rounds = 2 d_in`).

    Contexts (all share ZONE_ENCODE and ZONE_BODY byte for byte):

      * `ppm_in_z`  basis "Z": Z readout of data and references.
      * `ppm_in_x`  basis "X": X readout (the axis reference, which carries the outcome, stays
        in the axis basis).
        Primary, deterministic.  Observable 0 is the outcome m ^ P_ref; the others are the w-1
        surviving logicals in the readout basis (and, readout = axis, the product at readout).
        Both are sampled.  They carry different basis tags so that the referee's union factor
        is 2: it pools the two contexts' shots and failures, and 2 x pooled rate = the sum of
        the two readout sectors' failure rates (tagging both with the axis would halve that).
      * `ppm_in_z_wit`, `ppm_in_x_wit`: E02 witnesses, one per basis tag, both pointing at one
        circuit `circuits/ppm_in_wit.stim`: the readout-dual-of-axis context with observables
        [outcome, dual logical of patch 0 on the data alone] (reference Pauli identity), which
        is nondeterministic.  Choice forced by the referee: observable 0 must stay the
        deterministic outcome in every PPM context, so the axis reference is read in the axis
        basis and the destroyed Choi stabilizer (dual_0 (x) its reference partner) cannot be
        formed; the data-only dual logical is the shipped surface convention
        (`surface_card_builder.build_surface_ppm_in_dual`, expected `[P, "I"]`).  For k = w the
        witness patch is a choice; patch 0 is used (its dual logical anticommutes with the
        measured product).

    `provenance` (top level) is tolerated by the referee and is NOT in its digest; everything
    that fixes the circuit is bound through the circuit-file hashes.  `card_digest` reproduces
    the referee's `compute_card_digest`; when the competition referee is importable (from
    `referee_root`, default: two levels above `contract_path`) the two are asserted equal.
    """
    if axis not in ("Z", "X"):
        raise ConcatCardError("INVALID-AXIS", f"axis must be 'Z' or 'X', got {axis!r}")
    anchors_l = [str(a) for a in anchors]
    shots_l = [int(s) for s in anchor_shots]
    if len(anchors_l) != len(shots_l) or not anchors_l:
        raise ConcatCardError("ANCHOR-SHOTS", f"{len(anchors_l)} anchors vs {len(shots_l)} shot counts")
    for a in anchors_l:
        Fraction(a)  # decimal string, refused if malformed
        if "e" in a.lower() or "." not in a:
            raise ConcatCardError("ANCHOR-FORMAT", f"anchor {a!r} must be a plain decimal string")
    cpath = Path(contract_path)
    spec, cmeta = load_contract(cpath)
    cname = str(cmeta.get("contract_name") or spec.connectivity)
    if cname not in ("grid", "free"):
        raise ConcatCardError("INVALID-CONTRACT", f"contract_name {cname!r} not one of the referee's grid/free")
    comp_root = cpath.resolve().parent.parent
    dec_src = Path(decoder_dir) if decoder_dir is not None else comp_root.joinpath("cards", f"surface_d15_{cname}_anchored", "decoders")
    out = Path(out_dir)
    timings: dict[str, int] = {}

    t0 = time.perf_counter_ns()
    kw = dict(geometry=geometry, line=line, index=index, bus_height=bus_height)
    tcs = {ro: build_yoke_check_context(w, d_in, axis, spec, readout_basis=ro, **kw) for ro in ("Z", "X")}
    bc = _check_code(w, d_in, axis, geometry, line, index, bus_height)
    dual_ax = "X" if axis == "Z" else "Z"
    dual_bar = (bc["x_bars"] if axis == "Z" else bc["z_bars"])[0]
    if not bin(dual_bar & bc["target_ops"][0]).count("1") & 1:
        raise ConcatCardError("WITNESS-COMMUTES", "patch-0 dual logical commutes with the measured product")
    wit = _witness_context(tcs[dual_ax], w, bc["n_base"], dual_bar)
    timings["compile_ns"] = time.perf_counter_ns() - t0

    if [t for t in tcs["Z"].ticks if t[0] != "READOUT"] != [t for t in tcs["X"].ticks if t[0] != "READOUT"]:
        raise ConcatCardError("ENCODE-BODY-DIFFER", "Z- and X-readout contexts differ outside ZONE_READOUT")

    if check_noiseless:
        t0 = time.perf_counter_ns()
        for ro in ("Z", "X"):
            verify_noiseless(tcs[ro], spec, tableau=True)
        flat, _m = compile_contract_circuit(wit, spec)
        nondet, _mechs = backward_sweep(flat, wit.nq, wit.detectors, wit.observables)
        n_det = len(wit.detectors)
        if nondet != (1 << (n_det + 1)):
            raise ConcatCardError("WITNESS-NOT-NONDET", f"witness nondet bits {nondet:#x}, want only observable 1")
        timings["noiseless_ns"] = time.perf_counter_ns() - t0

    texts = {
        "circuits/ppm_in_z.stim": circuit_card_text(tcs["Z"]),
        "circuits/ppm_in_x.stim": circuit_card_text(tcs["X"]),
        "circuits/ppm_in_wit.stim": circuit_card_text(wit),
    }
    durs = {_text_instance_ticks(t) for t in texts.values()}
    fps = {len(_body_qubits(tc)) for tc in (tcs["Z"], tcs["X"], wit)}
    if len(durs) != 1 or len(fps) != 1:
        raise ConcatCardError("FOOTPRINT-DURATION", f"durations {durs}, footprints {fps}")
    duration = durs.pop()
    footprint = fps.pop()
    if duration != int(tcs["Z"].meta["instance_body_ticks"]):
        raise ConcatCardError("DURATION-MISMATCH", f"{duration} != {tcs['Z'].meta['instance_body_ticks']}")

    n_data = w * d_in * d_in
    if bc["n_base"] != n_data:
        raise ConcatCardError("N-BASE", f"n_base={bc['n_base']} != w d_in^2 = {n_data}")
    r_side = int(tcs["Z"].meta["r_ext"]) + int(tcs["Z"].meta["r_pad"])
    refs = {"Z": _ref_paulis(tcs["Z"]), "X": _ref_paulis(tcs["X"]), "wit": _ref_paulis(wit)}
    ax_ref = refs[axis][0]
    if ax_ref.count("I") != w - 1 or axis not in ax_ref or refs["wit"] != [ax_ref, "I" * w]:
        raise ConcatCardError("REF-PAULI-SHAPE", f"unexpected reference Paulis {refs}")

    def _ctx(cid: str, basis: str, path: str, tc: TickCircuit, ref_ps: list[str], shots: Any) -> dict[str, Any]:
        return {
            "context_id": cid,
            "basis": basis,
            "circuit_path": path,
            "r_in_rounds": r_side,
            "r_out_rounds": r_side,
            "k_logical": w,
            "n_data_out": n_data,
            "expected_ref_paulis": ref_ps,
            "noiseless_obs_pred": [0] * len(tc.observables),
            "anchor_shots": shots,
        }

    contexts = [
        _ctx("ppm_in_z", "Z", "circuits/ppm_in_z.stim", tcs["Z"], refs["Z"], list(shots_l)),
        _ctx("ppm_in_z_wit", "Z", "circuits/ppm_in_wit.stim", wit, refs["wit"], int(witness_shots)),
        _ctx("ppm_in_x", "X", "circuits/ppm_in_x.stim", tcs["X"], refs["X"], list(shots_l)),
        _ctx("ppm_in_x_wit", "X", "circuits/ppm_in_wit.stim", wit, refs["wit"], int(witness_shots)),
    ]
    files: dict[str, bytes] = {p: t.encode("utf-8") for p, t in texts.items()}
    dec_files = ["decoders/run_mwpm.py", "decoders/mwpm_decoder.cpp"]
    for rel in dec_files:
        files[rel] = dec_src.joinpath(Path(rel).name).read_bytes()
    decoder = {"command": ["python3", "decoders/run_mwpm.py"], "deterministic": True, "source_files": dec_files}

    geo = geometry if geometry == "linear" else f"{geometry}-{line}{index}"
    card: dict[str, Any] = {
        "schema_version": COMPONENT_SCHEMA,
        "card_id": card_id or f"yoke_check_w{w}_d{d_in}_{axis.lower()}_{geo}_{cname}",
        "contract": cname,
        "family": "surface-yoke-check",
        "d_window": d_in,
        "block": {"k": w, "n_physical": n_data, "module_permanently_attached": False, "module_footprint_qubits": 0},
        "decoder": decoder,
        "primitives": [
            {
                "primitive": "PPM_IN",
                "n_inst": 1,
                "footprint_qubits": footprint,
                "duration_ticks": duration,
                "evidence_tier": "anchored",
                "anchors": anchors_l,
                "concurrency_per_block": 1,
                "contexts": contexts,
            }
        ],
        "provenance": {
            "role": "component card: eps_chk of a concat-yoked2d card (ERR-5 super-instance)",
            "exporter": "ftqc_compose/concat_card.py:export_yoke_check_card",
            "bootloops_commit": bootloops_commit,
            "w": w,
            "d_in": d_in,
            "axis": axis,
            "geometry": geometry,
            "line": line,
            "index": index,
            "bus_height": bus_height,
            "bus_code": tcs["Z"].meta["bus_code"]["name"],
            "n_merged": bc["n_merged"],
            "r_ext": tcs["Z"].meta["r_ext"],
            "r_pad": tcs["Z"].meta["r_pad"],
            "r_merge_rounds": tcs["Z"].meta["r_merge_rounds"],
            "contract_id": cmeta.get("contract_id"),
            "observable_labels": {"ppm_in_z": tcs["Z"].meta["observable_labels"],
                                  "ppm_in_x": tcs["X"].meta["observable_labels"],
                                  "ppm_in_wit": wit.meta["observable_labels"]},
            "witness": f"data-only {dual_ax}-logical of patch 0, readout {dual_ax}",
            "digest_note": "provenance is outside the referee digest; the circuits are bound by hash",
        },
    }
    if contributed_by is not None:
        if not isinstance(contributed_by, str) or not contributed_by:
            raise ConcatCardError("INVALID-CONTRIBUTOR", f"contributed_by must be a nonempty string, got {contributed_by!r}")
        card["contributed_by"] = contributed_by
    files_hashes = {p: _sha_bytes(files[p]) for p in sorted(set(c["circuit_path"] for c in contexts)) + dec_files}
    digest = _referee_card_digest(card, files_hashes)

    out.mkdir(parents=True, exist_ok=True)
    for p, b in files.items():
        fp_ = out.joinpath(p)
        fp_.parent.mkdir(parents=True, exist_ok=True)
        fp_.write_bytes(b)
    out.joinpath("decoders", "run_mwpm.py").chmod(0o755)
    card["card_digest"] = digest
    out.joinpath("card.json").write_text(json.dumps(card, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    ref_root = Path(referee_root) if referee_root is not None else comp_root
    referee_checked = False
    if ref_root.joinpath("verify_card.py").is_file():
        import sys

        sys.path.insert(0, str(ref_root))
        try:
            from verify_card import compute_card_digest as _rcd  # type: ignore[import-not-found]
            from verifier.io_utils import load_json_strict as _ljs  # type: ignore[import-not-found]
        finally:
            sys.path.pop(0)
        theirs = _rcd(out, _ljs(out.joinpath("card.json"), allow_floats=False))
        if theirs != digest:
            raise ConcatCardError("DIGEST-MISMATCH", f"referee digest {theirs} != ours {digest}")
        referee_checked = True
    elif referee_root is not None:
        raise ConcatCardError("REFEREE-MISSING", f"no verify_card.py under {ref_root}")
    return {
        "card": card,
        "card_dir": str(out),
        "card_digest": digest,
        "referee_digest_checked": referee_checked,
        "files_hashes": files_hashes,
        "timings_ns": timings,
    }


__all__ = [
    "ConcatCardError",
    "build_patch_window_context",
    "build_yoke_check_context",
    "build_yoke_check_pair",
    "c2",
    "c2_closed_form",
    "c2_enumerated",
    "card_digest",
    "circuit_card_text",
    "circuit_stim_noisy_text",
    "export_yoke_check_card",
    "export_yoked2d_card",
    "load_contract",
    "outer_check_patches",
    "peierls_price",
    "verify_noiseless",
    "yoked_epoch_bound",
    "yoked_epoch_schedule",
]


def _main(argv: Sequence[str] | None = None) -> int:
    import argparse
    import subprocess

    ap = argparse.ArgumentParser(description="Export a concat-yoked2d card bundle, or time contexts.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    ex = sub.add_parser("export")
    ex.add_argument("--w", type=int, required=True)
    ex.add_argument("--d", type=int, required=True)
    ex.add_argument("--contract", required=True)
    ex.add_argument("--out", required=True)
    ex.add_argument("--r-out", type=int, default=3)
    ex.add_argument("--M", type=int, default=1)
    ex.add_argument("--no-tableau", action="store_true")
    tm = sub.add_parser("time")
    tm.add_argument("--w", type=int, required=True)
    tm.add_argument("--d", type=int, required=True)
    tm.add_argument("--contract", required=True)
    tm.add_argument("--family", default="Z:birow")
    tm.add_argument("--readout", default="Z")
    tm.add_argument("--stages", default="code,compile,sweep,peierls")
    a = ap.parse_args(argv)
    if a.cmd == "export":
        try:
            commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True,
                                    cwd=Path(__file__).resolve().parent).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            commit = "unknown"
        res = export_yoked2d_card(a.out, w=a.w, d_in=a.d, contract=a.contract, r_out=a.r_out, M=a.M,
                                  bootloops_commit=commit, tableau=not a.no_tableau)
        print(json.dumps({"card_id": res["card"]["card_id"], "card_digest": res["card"]["card_digest"],
                          "eps_chk": _up(res["eps_chk"]), "eps_B": _up(res["eps_B"]),
                          "bound_upward": res["bound"]["bound_upward"],
                          "terms": {k: _up(Fraction(v)) for k, v in res["bound"]["terms"].items()},
                          "timings_ns": res["receipt"]["timings_ns"]}, indent=1, sort_keys=True))
        return 0
    spec, _ = load_contract(a.contract)
    axis, line = a.family.split(":")
    st = set(a.stages.split(","))
    rec: dict[str, Any] = {"w": a.w, "d_in": a.d, "family": a.family, "readout": a.readout}
    t0 = time.perf_counter_ns()
    if "code" in st:
        bc = array_yoke_bus(a.w, a.d, axis, line, 0)
        rec["n_merged"] = bc["n_merged"]
    t1 = time.perf_counter_ns()
    rec["code_ns"] = t1 - t0
    tc = build_yoke_check_context(a.w, a.d, axis, spec, readout_basis=a.readout, geometry="array", line=line)
    t2 = time.perf_counter_ns()
    rec.update({"compile_ns": t2 - t1, "nq": tc.nq, "detectors": len(tc.detectors)})
    print(json.dumps(rec, sort_keys=True), flush=True)
    if "sweep" in st:
        pre = verify_noiseless(tc, spec, tableau="tableau" in st)
        t3 = time.perf_counter_ns()
        rec.update({"sweep_ns": pre["ns_sweep"], "tableau_ns": pre["ns_tableau"], "mechanisms": pre["mechanisms"]})
        print(json.dumps(rec, sort_keys=True), flush=True)
        if "peierls" in st:
            obs = [0] if "peierls1" in st else None
            pr = peierls_price(tc, spec, observables=obs, precomputed=pre)
            rec.update({"peierls_ns": time.perf_counter_ns() - t3, "peierls_obs": len(pr["per_observable"]),
                        "d_circ_min": pr["d_circ_min"], "eps_upward": pr["eps_upward"]})
    pw0 = time.perf_counter_ns()
    pw = build_patch_window_context(a.d, a.d, spec, readout_basis=a.readout)
    pre_w = verify_noiseless(pw, spec, tableau=False)
    pw1 = time.perf_counter_ns()
    prw = peierls_price(pw, spec, precomputed=pre_w)
    rec.update({"window_build_sweep_ns": pw1 - pw0, "window_peierls_ns": time.perf_counter_ns() - pw1,
                "window_eps_upward": prw["eps_upward"], "window_mechanisms": pre_w["mechanisms"]})
    print(json.dumps(rec, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
