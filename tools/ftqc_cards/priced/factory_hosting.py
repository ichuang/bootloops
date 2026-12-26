"""High-rate block factory hosting, packing, compilation, and exact zero-float pricing (FH1).

Extends `ftqc_cards.priced` with:
  1. Strict L-PPM factory schedule validation and qubit-PPM hypergraph extraction
     (`extract_factory_hypergraph`), catching extra qubits, overlapping same-cycle PPMs,
     invalid protocol digests, and illegal multi-block primitive assignments.
  2. Two independent block packers respecting exact per-cycle block capacity (`<= k` live
     logical qubits per block in every cycle) with automatic interval-coloring slot reuse:
       - `pack_heuristic`: multi-start hypergraph-guided clustering + FM/KL 1-move & 2-swap
         local search minimizing cross-block PPMs, extra crossings, and >=3-block spans.
       - `pack_exact_milp`: exact integer linear program via HiGHS (`scipy.optimize.milp`),
         returning exact optimum and integer lower bound / gap on small factories (`W <= 64`).
  3. Host-neutral compiler and exact zero-float pricer (`compile_and_price_hosted_factory`)
     supporting:
       - Surface `k = 1` control (reproducing `verifier/factory_costs.py` exactly, Control P1);
       - Season 0 legal high-rate hosting (`c = 1`, `m = 2`, 2-block `PPM_X` + exact
         ancilla-bridge decomposition for `s > 2` blocks, BE1 Gate J `INJ` boxes);
       - Counterfactual Season 1 primitive sweep (`c`, `m`, extra gadget qubits, ticks, error)
         with exact O(1) rational closed-form break-even `e_ppm*` solver (`solve_breakeven_ppm_error`).

Zero IEEE-754 floats in all outputs and zero `ast.Div` (`/`) in the module.
"""
from __future__ import annotations

from pathlib import Path

import hashlib
import itertools
import json
import random
import re
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

PREC = 80
ELL_REACT_DEFAULT = 10
IDENT_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")

# Verdict classes fixed by FH1 PLAN.md
VERDICT_WIN_LEGAL = "WIN_LEGAL"
VERDICT_WIN_NEEDS_PRIMITIVE = "WIN_NEEDS_PRIMITIVE"
VERDICT_ERROR_OUT_OF_REACH = "ERROR_OUT_OF_REACH"
VERDICT_LOSE_AT_ZERO_ERROR = "LOSE_AT_ZERO_ERROR"
VERDICT_NO_LEGAL_SCHEDULE = "NO_LEGAL_SCHEDULE"

ERROR_REACH_FLOOR = Fraction(1, 10 ** 7)  # 1e-7 floor per FH1 PLAN.md


def _ceil_div(a: int, b: int) -> int:
    if b <= 0:
        raise ValueError(f"denominator must be positive, got {b}")
    return -((-a) // b)


def _frac_div(num: Fraction, den: Fraction) -> Fraction:
    """Exact rational quotient num / den without ast.Div."""
    if den == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(num.numerator * den.denominator, num.denominator * den.numerator)


def _frac_to_dec(x: Fraction, sig: int = PREC, rounding=ROUND_CEILING) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = max(sig, PREC) + 16
        ctx.rounding = rounding
        q = ctx.divide(Decimal(x.numerator), Decimal(x.denominator))
        ctx.prec = sig
        return +q


def dec_str(x: Fraction | Decimal | int, sig: int = 10, rounding=ROUND_CEILING) -> str:
    if isinstance(x, Fraction):
        return str(_frac_to_dec(x, sig, rounding))
    with localcontext() as ctx:
        ctx.prec = sig
        ctx.rounding = rounding
        return str(+Decimal(x))


def sci_str(x: Fraction, sig: int = 8, rounding=ROUND_CEILING) -> str:
    d = _frac_to_dec(x, sig, rounding)
    if d == 0:
        return "0"
    s = format(d, f".{sig - 1}e")
    return re.sub(r"e([+-])0+(\d)", r"e\1\2", s)


def assert_no_floats(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        raise TypeError(f"IEEE-754 float forbidden at {path}: {obj!r}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert_no_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            assert_no_floats(v, f"{path}[{i}]")


def canonical_protocol_digest(factory: Dict[str, Any]) -> str:
    """Canonical SHA-256 protocol digest matching verifier/factory_protocol.py."""
    if not isinstance(factory, dict):
        raise ValueError("Factory must be a dict")
    for req in ("inputs", "outputs", "error_model", "schedule"):
        if req not in factory:
            raise ValueError(f"Factory missing required field {req!r}")
    norm_inputs = []
    for idx, inp in enumerate(factory["inputs"]):
        cnt = inp.get("count")
        wid = inp.get("width")
        if type(cnt) is not int or cnt < 0 or type(wid) is not int or wid < 1:
            raise ValueError(f"Invalid factory input {idx}: {inp!r}")
        norm_inputs.append({
            "count": cnt,
            "width": wid,
            "state_type": str(inp.get("state_type", "T")),
        })
    view = {
        "inputs": norm_inputs,
        "outputs": factory["outputs"],
        "error_model": factory["error_model"],
        "schedule": factory["schedule"],
    }
    blob = json.dumps(view, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _extract_expr_vars(expr: Any) -> Set[str]:
    if not expr or not isinstance(expr, str):
        return set()
    return {m.group(0) for m in IDENT_RE.finditer(expr) if m.group(0) not in ("0", "1")}


def _eval_bool_expr(expr: str, env: Dict[str, int]) -> int:
    """Evaluate a competition Boolean expression (~, !, &, ^, |, 0, 1, vars)."""
    toks = re.findall(r"[A-Za-z_][A-Za-z0-9_]*|[01]|[~!&^|()]", expr)
    pos = [0]

    def peek() -> Optional[str]:
        return toks[pos[0]] if pos[0] < len(toks) else None

    def eat(expected: Optional[str] = None) -> str:
        t = toks[pos[0]]
        if expected is not None and t != expected:
            raise ValueError(f"Expected {expected!r}, got {t!r} in {expr!r}")
        pos[0] += 1
        return t

    def parse_or() -> int:
        v = parse_xor()
        while peek() == "|":
            eat("|")
            v = v | parse_xor()
        return v

    def parse_xor() -> int:
        v = parse_and()
        while peek() == "^":
            eat("^")
            v = v ^ parse_and()
        return v

    def parse_and() -> int:
        v = parse_not()
        while peek() == "&":
            eat("&")
            v = v & parse_not()
        return v

    def parse_not() -> int:
        if peek() in ("~", "!"):
            eat()
            return 1 ^ parse_not()
        if peek() == "(":
            eat("(")
            v = parse_or()
            eat(")")
            return v
        t = eat()
        if t == "0":
            return 0
        if t == "1":
            return 1
        return int(env.get(t, 0))

    val = parse_or()
    if pos[0] != len(toks):
        raise ValueError(f"Trailing tokens in boolean expr {expr!r}")
    return val


def _conds_mutually_exclusive(cond_a: Optional[str], cond_b: Optional[str]) -> bool:
    """True iff cond_a and cond_b are both present and never simultaneously true."""
    if not cond_a or not cond_b:
        return False
    vs = sorted(_extract_expr_vars(cond_a) | _extract_expr_vars(cond_b))
    if len(vs) > 12:
        return False
    for bits in itertools.product((0, 1), repeat=len(vs)):
        env = dict(zip(vs, bits))
        if _eval_bool_expr(cond_a, env) and _eval_bool_expr(cond_b, env):
            return False
    return True


def extract_factory_hypergraph(
    factory: Dict[str, Any],
    *,
    expected_protocol_digest: Optional[str] = None,
    expected_w_peak: Optional[int] = None,
) -> Dict[str, Any]:
    """Validate an L-PPM factory schedule and extract its qubit lifetimes & PPM hypergraph.

    Raises ValueError loudly on:
      - protocol digest mismatch (`expected_protocol_digest`);
      - declared/expected `W_peak` mismatch or undeclared/extra live qubits;
      - two same-cycle PPMs with overlapping static supports that are not mutually exclusive;
      - PPM or measurement acting on a qubit that is not alive in that cycle.
    """
    dig = canonical_protocol_digest(factory)
    if expected_protocol_digest is not None and dig != expected_protocol_digest:
        raise ValueError(
            f"Protocol digest mismatch: computed {dig} != expected {expected_protocol_digest}"
        )

    sched = factory.get("schedule")
    if not isinstance(sched, dict):
        raise ValueError("Factory missing schedule dict")
    t_run = int(sched.get("T_run", 0))
    if t_run < 1:
        raise ValueError(f"Invalid T_run={t_run}")

    by_t: Dict[int, Dict[str, Any]] = {}
    for cyc in sched.get("cycles", []):
        t = int(cyc["t"])
        if t < 1 or t > t_run or t in by_t:
            raise ValueError(f"Invalid or duplicate cycle t={t}")
        by_t[t] = cyc

    alive: Set[str] = set()
    ever_allocated: Set[str] = set()
    birth: Dict[str, int] = {}
    death: Dict[str, int] = {}
    live_sets_by_t: Dict[int, Set[str]] = {}
    cycles_info: List[Dict[str, Any]] = []
    hyperedge_counts: Counter[Tuple[str, ...]] = Counter()
    all_ppms: List[Dict[str, Any]] = []
    produced_bits: Set[str] = set()
    w_peak = 0
    v_run = 0

    for t in range(1, t_run + 1):
        cyc = by_t.get(t) or {}
        inits: List[str] = []
        raw_ts: List[str] = []
        magic_ins: List[str] = []
        meas_qs: List[str] = []
        ppms_t: List[Dict[str, Any]] = []
        has_adaptive_dep = False
        new_bits: Set[str] = set()

        for op in cyc.get("alloc", []):
            kind = op.get("op")
            if kind == "INIT":
                q = str(op["q"])
                if q in ever_allocated:
                    raise ValueError(f"Cycle {t}: qubit {q!r} allocated twice")
                ever_allocated.add(q)
                alive.add(q)
                birth[q] = t
                inits.append(q)
            elif kind == "RAW_T":
                q = str(op["q"])
                if q in ever_allocated:
                    raise ValueError(f"Cycle {t}: qubit {q!r} allocated twice")
                ever_allocated.add(q)
                alive.add(q)
                birth[q] = t
                raw_ts.append(q)
            elif kind == "MAGIC_IN":
                qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
                for q in qs:
                    if q in ever_allocated:
                        raise ValueError(f"Cycle {t}: qubit {q!r} allocated twice")
                    ever_allocated.add(q)
                    alive.add(q)
                    birth[q] = t
                    magic_ins.append(q)
            else:
                raise ValueError(f"Cycle {t}: unsupported alloc op {kind!r}")

        w_t = len(alive)
        if w_t > w_peak:
            w_peak = w_t
        v_run += w_t
        live_sets_by_t[t] = set(alive)

        for phase_key in ("pre_clif", "post_clif"):
            for op in cyc.get(phase_key, []):
                q = str(op["q"])
                if q not in alive:
                    raise ValueError(f"Cycle {t}: {phase_key} on dead qubit {q!r}")
                refs = _extract_expr_vars(op.get("cond"))
                if refs & produced_bits:
                    has_adaptive_dep = True

        # Check PPMs and enforce pairwise disjointness (or mutual exclusion)
        seen_ppms_t: List[Tuple[Set[str], Optional[str]]] = []
        for p_idx, op in enumerate(cyc.get("ppms", [])):
            pauli_map = op.get("pauli") or {}
            cond_pauli_map = op.get("cond_pauli") or {}
            supp = {str(q) for q in pauli_map} | {str(q) for q in cond_pauli_map}
            if not supp:
                raise ValueError(f"Cycle {t}: empty PPM support")
            missing = supp - alive
            if missing:
                raise ValueError(f"Cycle {t}: PPM references non-live qubits {sorted(missing)}")
            cond_top = op.get("cond")
            for prev_supp, prev_cond in seen_ppms_t:
                if not supp.isdisjoint(prev_supp):
                    if not _conds_mutually_exclusive(cond_top, prev_cond):
                        raise ValueError(
                            f"Cycle {t}: overlapping same-cycle PPM supports "
                            f"{sorted(supp & prev_supp)} without mutually exclusive conds"
                        )
            seen_ppms_t.append((supp, cond_top))

            refs = _extract_expr_vars(cond_top)
            for cv in cond_pauli_map.values():
                if isinstance(cv, dict):
                    refs |= _extract_expr_vars(cv.get("cond"))
            if refs & produced_bits:
                has_adaptive_dep = True

            out_b = op.get("out")
            if out_b:
                new_bits.add(str(out_b))

            s_tup = tuple(sorted(supp))
            hyperedge_counts[s_tup] += 1
            ppm_rec = {
                "cycle": t,
                "idx": p_idx,
                "support": list(s_tup),
                "weight": len(s_tup),
                "has_cond": bool(cond_top or cond_pauli_map),
            }
            ppms_t.append(ppm_rec)
            all_ppms.append(ppm_rec)

        for op in cyc.get("meas", []):
            q = str(op["q"])
            if q not in alive:
                raise ValueError(f"Cycle {t}: MEAS_1Q on non-live qubit {q!r}")
            refs = _extract_expr_vars(op.get("cond"))
            if refs & produced_bits:
                has_adaptive_dep = True
            out_b = op.get("out")
            if out_b:
                new_bits.add(str(out_b))
            alive.remove(q)
            death[q] = t
            meas_qs.append(q)

        produced_bits.update(new_bits)
        cycles_info.append({
            "t": t,
            "width": w_t,
            "inits": inits,
            "raw_ts": raw_ts,
            "magic_ins": magic_ins,
            "ppms": ppms_t,
            "meas": meas_qs,
            "has_adaptive_dep": has_adaptive_dep,
        })

    # Remaining alive qubits must match declared output qubits
    out_qubits: List[str] = []
    for st in (factory.get("outputs") or {}).get("states", []):
        for q in st.get("qubits", []):
            out_qubits.append(str(q))
    if out_qubits:
        expected_alive = set(out_qubits)
        if alive != expected_alive:
            raise ValueError(
                f"Output/unfreed qubit mismatch at T_run: alive={sorted(alive - expected_alive)} extra, "
                f"missing={sorted(expected_alive - alive)}"
            )
    for q in alive:
        death[q] = t_run

    decl_w = sched.get("W_peak")
    if decl_w is not None and int(decl_w) != w_peak:
        raise ValueError(f"Declared W_peak={decl_w} != observed W_peak={w_peak}")
    if expected_w_peak is not None and w_peak != expected_w_peak:
        raise ValueError(f"Observed W_peak={w_peak} != expected W_peak={expected_w_peak}")

    qubits_sorted = sorted(ever_allocated, key=lambda q: (birth[q], death[q], q))
    m_f = int((factory.get("outputs") or {}).get("m_F", len((factory.get("outputs") or {}).get("states", [])) or 1))
    n_raw_t_total = sum(len(c["raw_ts"]) for c in cycles_info)

    return {
        "protocol_digest": dig,
        "T_run": t_run,
        "W_peak": w_peak,
        "V_run": v_run,
        "m_F": m_f,
        "n_raw_t": n_raw_t_total,
        "qubits": qubits_sorted,
        "birth": birth,
        "death": death,
        "live_sets_by_t": live_sets_by_t,
        "cycles": cycles_info,
        "ppms": all_ppms,
        "hyperedges": [(list(k), int(v)) for k, v in sorted(hyperedge_counts.items())],
        "output_qubits": out_qubits,
    }


def validate_packing(hg: Dict[str, Any], assignment: Dict[str, int], k: int) -> Dict[str, Any]:
    """Validate that `assignment` maps every qubit to a block in [0..B-1] with <= k live/cycle."""
    if k < 1:
        raise ValueError(f"Invalid block capacity k={k}")
    qubits = hg["qubits"]
    if set(assignment.keys()) != set(qubits):
        missing = set(qubits) - set(assignment.keys())
        extra = set(assignment.keys()) - set(qubits)
        raise ValueError(f"Packing qubit mismatch: missing={len(missing)}, extra={len(extra)}")

    blocks_used_set = sorted(set(assignment.values()))
    if not blocks_used_set:
        return {
            "blocks_used": 0,
            "idle_slot_cycles": 0,
            "cross_block_ppms": 0,
            "span_ge3_ppms": 0,
            "total_extra_crossings": 0,
            "span_histogram": {},
            "slot_assignment": {},
        }
    if min(blocks_used_set) < 0:
        raise ValueError("Negative block index in packing")

    # Normalize block indices check and per-cycle capacity check
    n_blocks = max(blocks_used_set) + 1
    idle_slot_cycles = 0
    for t in range(1, hg["T_run"] + 1):
        live = hg["live_sets_by_t"][t]
        cnt_by_b: Counter[int] = Counter()
        for q in live:
            cnt_by_b[assignment[q]] += 1
        for b, cnt in cnt_by_b.items():
            if cnt > k:
                raise ValueError(f"Packing capacity violated at cycle {t} block {b}: {cnt} > k={k}")
        idle_slot_cycles += n_blocks * k - len(live)

    # Exact greedy interval coloring inside each block -> physical slot in [0..k-1]
    slot_assignment: Dict[str, Tuple[int, int]] = {}
    for b in range(n_blocks):
        qs_b = [q for q in qubits if assignment[q] == b]
        qs_b.sort(key=lambda q: (hg["birth"][q], hg["death"][q], q))
        slot_free_after = [0] * k
        for q in qs_b:
            bq = hg["birth"][q]
            dq = hg["death"][q]
            chosen = -1
            for s in range(k):
                if slot_free_after[s] < bq:
                    chosen = s
                    break
            if chosen < 0:
                raise ValueError(f"Interval coloring failed on block {b} for qubit {q!r}")
            slot_free_after[chosen] = dq
            slot_assignment[q] = (b, chosen)

    # Compute exact PPM block-span statistics
    span_hist: Counter[int] = Counter()
    cross_block_ppms = 0
    span_ge3_ppms = 0
    total_extra_crossings = 0
    for ppm in hg["ppms"]:
        blks = {assignment[q] for q in ppm["support"]}
        sp = len(blks)
        span_hist[sp] += 1
        if sp >= 2:
            cross_block_ppms += 1
            total_extra_crossings += sp - 1
        if sp >= 3:
            span_ge3_ppms += 1

    return {
        "blocks_used": n_blocks,
        "idle_slot_cycles": idle_slot_cycles,
        "cross_block_ppms": cross_block_ppms,
        "span_ge3_ppms": span_ge3_ppms,
        "total_extra_crossings": total_extra_crossings,
        "span_histogram": {str(s): int(c) for s, c in sorted(span_hist.items())},
        "slot_assignment": {q: [b, s] for q, (b, s) in slot_assignment.items()},
    }


def _interval_color_tracks(hg: Dict[str, Any]) -> Tuple[int, Dict[str, int], List[List[str]]]:
    """Color qubit lifetimes into exactly W_peak disjoint tracks."""
    w_peak = hg["W_peak"]
    qs = sorted(hg["qubits"], key=lambda q: (hg["birth"][q], hg["death"][q], q))
    track_end = [0] * w_peak
    q_to_track: Dict[str, int] = {}
    tracks: List[List[str]] = [[] for _ in range(w_peak)]
    for q in qs:
        bq = hg["birth"][q]
        dq = hg["death"][q]
        chosen = -1
        for tr in range(w_peak):
            if track_end[tr] < bq:
                chosen = tr
                break
        if chosen < 0:
            raise RuntimeError("Interval graph coloring exceeded W_peak")
        track_end[chosen] = dq
        q_to_track[q] = chosen
        tracks[chosen].append(q)
    return w_peak, q_to_track, tracks


def pack_heuristic(
    hg: Dict[str, Any],
    k: int,
    *,
    seed: int = 20261224,
    n_restarts: int = 12,
    extra_blocks: int = 0,
) -> Dict[str, Any]:
    """Hypergraph-partition heuristic minimizing cross-block PPMs under exact per-cycle capacity <= k."""
    qubits = hg["qubits"]
    w_peak = hg["W_peak"]
    t_run = hg["T_run"]
    if not qubits:
        return {"method": "heuristic", "assignment": {}, **validate_packing(hg, {}, k)}

    n_blocks = _ceil_div(w_peak, k) + int(extra_blocks)
    if n_blocks == 1:
        assign = {q: 0 for q in qubits}
        return {"method": "heuristic", "assignment": assign, **validate_packing(hg, assign, k)}

    if k == 1:
        # Each track must occupy its own block (unique up to permutation)
        _, q_to_track, _ = _interval_color_tracks(hg)
        assign = dict(q_to_track)
        return {"method": "heuristic", "assignment": assign, **validate_packing(hg, assign, k)}

    # Index qubits and weighted hyperedges for fast incremental evaluation
    q_idx = {q: i for i, q in enumerate(qubits)}
    nq = len(qubits)
    q_birth = [hg["birth"][q] for q in qubits]
    q_death = [hg["death"][q] for q in qubits]

    # Hyperedges with weight > 0 and size >= 2 (size-1 PPMs never cross blocks)
    edges: List[Tuple[Tuple[int, ...], int]] = []
    q_edges: List[List[int]] = [[] for _ in range(nq)]
    for supp, wt in hg["hyperedges"]:
        if len(supp) >= 2:
            ei = len(edges)
            e_tup = tuple(q_idx[q] for q in supp)
            edges.append((e_tup, wt))
            for qi in e_tup:
                q_edges[qi].append(ei)
    ne = len(edges)

    # Precompute track-level co-occurrence for strong seed initialization
    _, q_to_track, tracks = _interval_color_tracks(hg)
    tr_adj: List[Counter[int]] = [Counter() for _ in range(w_peak)]
    for e_tup, wt in edges:
        trs = list({q_to_track[qubits[qi]] for qi in e_tup})
        # Weight inversely by edge size so small-weight PPMs pull tightly together
        pull = max(1, (wt * 12) // max(1, len(trs) - 1))
        for i in range(len(trs)):
            ti = trs[i]
            for j in range(i + 1, len(trs)):
                tj = trs[j]
                tr_adj[ti][tj] += pull
                tr_adj[tj][ti] += pull

    def evaluate_full(blk: List[int]) -> Tuple[int, int, int]:
        cross = 0
        extra = 0
        ge3 = 0
        for e_tup, wt in edges:
            seen = {blk[qi] for qi in e_tup}
            sp = len(seen)
            if sp >= 2:
                cross += wt
                extra += wt * (sp - 1)
                if sp >= 3:
                    ge3 += wt
        return (cross, extra, ge3)

    def local_search(blk: List[int], rng: random.Random) -> Tuple[List[int], Tuple[int, int, int]]:
        # Track load[b][t] for t in 0..t_run-1 and edge block counts
        load = [[0] * t_run for _ in range(n_blocks)]
        for qi in range(nq):
            b = blk[qi]
            for t0 in range(q_birth[qi] - 1, q_death[qi]):
                load[b][t0] += 1

        edge_cnts: List[Dict[int, int]] = []
        cross = 0
        extra = 0
        ge3 = 0
        for e_tup, wt in edges:
            dc: Dict[int, int] = {}
            for qi in e_tup:
                b = blk[qi]
                dc[b] = dc.get(b, 0) + 1
            edge_cnts.append(dc)
            sp = len(dc)
            if sp >= 2:
                cross += wt
                extra += wt * (sp - 1)
                if sp >= 3:
                    ge3 += wt

        def can_place(qi: int, b_to: int) -> bool:
            lb = load[b_to]
            for t0 in range(q_birth[qi] - 1, q_death[qi]):
                if lb[t0] >= k:
                    return False
            return True

        def delta_move(qi: int, b_from: int, b_to: int) -> Tuple[int, int, int]:
            dc_cross = 0
            dc_extra = 0
            dc_ge3 = 0
            for ei in q_edges[qi]:
                wt = edges[ei][1]
                ec = edge_cnts[ei]
                sp_old = len(ec)
                c_from = ec[b_from]
                c_to = ec.get(b_to, 0)
                sp_new = sp_old - (1 if c_from == 1 else 0) + (1 if c_to == 0 else 0)
                if sp_new != sp_old:
                    if sp_old >= 2:
                        dc_cross -= wt
                        dc_extra -= wt * (sp_old - 1)
                        if sp_old >= 3:
                            dc_ge3 -= wt
                    if sp_new >= 2:
                        dc_cross += wt
                        dc_extra += wt * (sp_new - 1)
                        if sp_new >= 3:
                            dc_ge3 += wt
            return (dc_cross, dc_extra, dc_ge3)

        def apply_move(qi: int, b_from: int, b_to: int, dm: Tuple[int, int, int]) -> None:
            nonlocal cross, extra, ge3
            blk[qi] = b_to
            lf = load[b_from]
            lt = load[b_to]
            for t0 in range(q_birth[qi] - 1, q_death[qi]):
                lf[t0] -= 1
                lt[t0] += 1
            for ei in q_edges[qi]:
                ec = edge_cnts[ei]
                if ec[b_from] == 1:
                    del ec[b_from]
                else:
                    ec[b_from] -= 1
                ec[b_to] = ec.get(b_to, 0) + 1
            cross += dm[0]
            extra += dm[1]
            ge3 += dm[2]

        # Iterative 1-move + 2-swap descent
        order = list(range(nq))
        for _pass in range(25):
            improved = False
            rng.shuffle(order)
            # Phase A: greedy 1-moves
            for qi in order:
                b_from = blk[qi]
                # Candidate target blocks: blocks present on incident edges
                cand_blks: Set[int] = set()
                for ei in q_edges[qi]:
                    cand_blks.update(edge_cnts[ei].keys())
                cand_blks.discard(b_from)
                best_b = -1
                best_dm = (0, 0, 0)
                for b_to in cand_blks:
                    if not can_place(qi, b_to):
                        continue
                    dm = delta_move(qi, b_from, b_to)
                    if dm < best_dm:
                        best_dm = dm
                        best_b = b_to
                if best_b >= 0:
                    apply_move(qi, b_from, best_b, best_dm)
                    improved = True

            # Phase B: 2-swaps across blocks (critical when blocks are full at capacity k!)
            # Prioritize qubits on cross-block edges
            active_qs = [qi for qi in order if any(len(edge_cnts[ei]) >= 2 for ei in q_edges[qi])]
            # Limit swap checks for very wide factories (W > 200) to keep runtime fast
            max_swaps_per_pass = 4000
            checked = 0
            for qi in active_qs:
                if checked >= max_swaps_per_pass:
                    break
                b1 = blk[qi]
                # Find partner blocks where qi has strong pull
                pull_b: Counter[int] = Counter()
                for ei in q_edges[qi]:
                    wt = edges[ei][1]
                    for b_o in edge_cnts[ei]:
                        if b_o != b1:
                            pull_b[b_o] += wt
                if not pull_b:
                    continue
                target_blks = [b_o for b_o, _ in pull_b.most_common(3)]
                best_swap = None
                best_gain = (0, 0, 0)
                for b2 in target_blks:
                    # Pick candidate partners qj in b2 that overlap in lifetime (or any in b2)
                    cands_j = [qj for qj in range(nq) if blk[qj] == b2]
                    if len(cands_j) > 16:
                        cands_j = rng.sample(cands_j, 16)
                    for qj in cands_j:
                        checked += 1
                        # Check capacity after simultaneous swap (qi: b1->b2, qj: b2->b1)
                        # Only need to check cycles where one is alive and the other is not
                        ok = True
                        l1 = load[b1]
                        l2 = load[b2]
                        bi, di = q_birth[qi] - 1, q_death[qi]
                        bj, dj = q_birth[qj] - 1, q_death[qj]
                        for t0 in range(bi, di):
                            if not (bj <= t0 < dj) and l2[t0] >= k:
                                ok = False
                                break
                        if not ok:
                            continue
                        for t0 in range(bj, dj):
                            if not (bi <= t0 < di) and l1[t0] >= k:
                                ok = False
                                break
                        if not ok:
                            continue
                        # Temporarily apply qi->b2, compute delta for qj->b1, revert if not better
                        dm1 = delta_move(qi, b1, b2)
                        # Quick optimistic prune? No, exact apply/revert on shared edges is fast
                        # Update edge_cnts temporarily for qi
                        for ei in q_edges[qi]:
                            ec = edge_cnts[ei]
                            if ec[b1] == 1:
                                del ec[b1]
                            else:
                                ec[b1] -= 1
                            ec[b2] = ec.get(b2, 0) + 1
                        dm2 = delta_move(qj, b2, b1)
                        # Revert edge_cnts for qi
                        for ei in q_edges[qi]:
                            ec = edge_cnts[ei]
                            if ec[b2] == 1:
                                del ec[b2]
                            else:
                                ec[b2] -= 1
                            ec[b1] = ec.get(b1, 0) + 1
                        tot_dm = (dm1[0] + dm2[0], dm1[1] + dm2[1], dm1[2] + dm2[2])
                        if tot_dm < best_gain:
                            best_gain = tot_dm
                            best_swap = (qj, b2, dm1, dm2)
                if best_swap is not None:
                    qj, b2, dm1, dm2 = best_swap
                    # Apply both moves (capacity already verified)
                    blk[qi] = b2
                    blk[qj] = b1
                    l1 = load[b1]
                    l2 = load[b2]
                    for t0 in range(q_birth[qi] - 1, q_death[qi]):
                        l1[t0] -= 1
                        l2[t0] += 1
                    for t0 in range(q_birth[qj] - 1, q_death[qj]):
                        l2[t0] -= 1
                        l1[t0] += 1
                    for ei in q_edges[qi]:
                        ec = edge_cnts[ei]
                        if ec[b1] == 1:
                            del ec[b1]
                        else:
                            ec[b1] -= 1
                        ec[b2] = ec.get(b2, 0) + 1
                    for ei in q_edges[qj]:
                        ec = edge_cnts[ei]
                        if ec[b2] == 1:
                            del ec[b2]
                        else:
                            ec[b2] -= 1
                        ec[b1] = ec.get(b1, 0) + 1
                    cross += best_gain[0]
                    extra += best_gain[1]
                    ge3 += best_gain[2]
                    improved = True
            if not improved:
                break

        return blk, (cross, extra, ge3)

    rng = random.Random(seed)
    best_blk: Optional[List[int]] = None
    best_score: Optional[Tuple[int, int, int]] = None

    # Generate diverse initial track-to-block seeds:
    # Seed 0: greedy affinity-grown clusters of size k;
    # Seed 1: sequential track order;
    # Seeds 2..n_restarts-1: randomized affinity-grown clusters from random seed tracks.
    for r in range(max(2, n_restarts)):
        tr_to_blk = [-1] * w_peak
        if r == 1:
            for tr in range(w_peak):
                tr_to_blk[tr] = tr // k
        else:
            unassigned = list(range(w_peak))
            if r == 0:
                unassigned.sort(key=lambda tr: -sum(tr_adj[tr].values()))
            else:
                rng.shuffle(unassigned)
            rem = set(unassigned)
            for b in range(n_blocks):
                if not rem:
                    break
                # Pick seed track
                if r == 0:
                    seed_tr = max(rem, key=lambda tr: sum(tr_adj[tr].values()))
                else:
                    seed_tr = rng.choice(sorted(rem))
                cluster = [seed_tr]
                rem.remove(seed_tr)
                tr_to_blk[seed_tr] = b
                while len(cluster) < k and rem:
                    # Pick track in rem with maximum affinity to current cluster
                    best_t = max(
                        rem,
                        key=lambda tr: (sum(tr_adj[tr].get(c, 0) for c in cluster), -sum(tr_adj[tr].values())),
                    )
                    cluster.append(best_t)
                    rem.remove(best_t)
                    tr_to_blk[best_t] = b
        init_blk = [tr_to_blk[q_to_track[qubits[qi]]] for qi in range(nq)]
        cand_blk, cand_score = local_search(init_blk, rng)
        if best_score is None or cand_score < best_score:
            best_score = cand_score
            best_blk = cand_blk

    assert best_blk is not None
    assign = {qubits[i]: best_blk[i] for i in range(nq)}
    stats = validate_packing(hg, assign, k)
    return {"method": "heuristic", "assignment": assign, **stats}


def pack_exact_milp(
    hg: Dict[str, Any],
    k: int,
    *,
    time_limit_sec: int = 600,
    extra_blocks: int = 0,
) -> Dict[str, Any]:
    """Exact integer linear program minimizing cross-block PPMs via HiGHS (`scipy.optimize.milp`).

    Formulation:
      - Binary x[q, b] in {0, 1}: qubit q assigned to block b in {0..B-1}.
      - Binary u[e, b] in {0, 1}: hyperedge e (|e| >= 2, weight w_e) lies ENTIRELY in block b.
      - Constraints:
          sum_b x[q, b] == 1                             for all q
          sum_{q live at t} x[q, b] <= k                 for all maximal live sets t, all b
          u[e, b] <= x[q, b]                             for all e, b, q in e
      - Symmetry breaking: highest-degree qubit anchored to block 0; block qubit-cycle sums
        non-increasing across b = 0..B-1.
      - Objective: minimize N_multi_ppm - sum_{e, b} w_e * u[e, b] (= exact cross-block PPMs).
    """
    import time as _time
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csc_matrix

    t0 = _time.monotonic()
    qubits = hg["qubits"]
    w_peak = hg["W_peak"]
    if not qubits:
        return {
            "method": "exact_milp",
            "status": "OPTIMAL",
            "opt_cross_block_ppms": 0,
            "lower_bound_cross_block_ppms": 0,
            "gap_ppms": 0,
            "elapsed_ms": 0,
            "assignment": {},
            **validate_packing(hg, {}, k),
        }

    n_blocks = _ceil_div(w_peak, k) + int(extra_blocks)
    if n_blocks == 1:
        assign = {q: 0 for q in qubits}
        return {
            "method": "exact_milp",
            "status": "OPTIMAL",
            "opt_cross_block_ppms": 0,
            "lower_bound_cross_block_ppms": 0,
            "gap_ppms": 0,
            "elapsed_ms": int(round((_time.monotonic() - t0) * 1000)),
            "assignment": assign,
            **validate_packing(hg, assign, k),
        }

    if k == 1:
        _, q_to_track, _ = _interval_color_tracks(hg)
        assign = dict(q_to_track)
        stats = validate_packing(hg, assign, k)
        return {
            "method": "exact_milp",
            "status": "OPTIMAL",
            "opt_cross_block_ppms": stats["cross_block_ppms"],
            "lower_bound_cross_block_ppms": stats["cross_block_ppms"],
            "gap_ppms": 0,
            "elapsed_ms": int(round((_time.monotonic() - t0) * 1000)),
            "assignment": assign,
            **stats,
        }

    nq = len(qubits)
    q_idx = {q: i for i, q in enumerate(qubits)}
    edges: List[Tuple[Tuple[int, ...], int]] = []
    q_deg = [0] * nq
    total_multi_wt = 0
    for supp, wt in hg["hyperedges"]:
        if len(supp) >= 2:
            e_tup = tuple(q_idx[q] for q in supp)
            edges.append((e_tup, wt))
            total_multi_wt += wt
            for qi in e_tup:
                q_deg[qi] += wt
    ne = len(edges)

    # Variable layout:
    # x[qi, b] at index qi * n_blocks + b            (nq * n_blocks vars)
    # u[ei, b] at index nq * n_blocks + ei * n_blocks + b  (ne * n_blocks vars)
    n_x = nq * n_blocks
    n_u = ne * n_blocks
    n_vars = n_x + n_u

    c = np.zeros(n_vars, dtype=np.float64)
    for ei, (_, wt) in enumerate(edges):
        base = n_x + ei * n_blocks
        for b in range(n_blocks):
            c[base + b] = -int(wt)

    rows: List[int] = []
    cols: List[int] = []
    vals: List[int] = []
    lbs: List[int] = []
    ubs: List[int] = []
    r_idx = 0

    # 1. Assignment constraints: sum_b x[qi, b] == 1
    for qi in range(nq):
        base = qi * n_blocks
        for b in range(n_blocks):
            rows.append(r_idx)
            cols.append(base + b)
            vals.append(1)
        lbs.append(1)
        ubs.append(1)
        r_idx += 1

    # 2. Capacity constraints on maximal unique live sets: sum_{q in live} x[q, b] <= k
    unique_live = sorted({frozenset(hg["live_sets_by_t"][t]) for t in range(1, hg["T_run"] + 1)}, key=lambda s: -len(s))
    maximal_live: List[frozenset[str]] = []
    for s in unique_live:
        if len(s) <= k:
            continue
        if any(s.issubset(m) for m in maximal_live):
            continue
        maximal_live.append(s)

    for s in maximal_live:
        qis = [q_idx[q] for q in s]
        for b in range(n_blocks):
            for qi in qis:
                rows.append(r_idx)
                cols.append(qi * n_blocks + b)
                vals.append(1)
            lbs.append(0)
            ubs.append(k)
            r_idx += 1

    # 3. Hyperedge containment: u[ei, b] - x[qi, b] <= 0  for all qi in e
    for ei, (e_tup, _wt) in enumerate(edges):
        # If |e| > k, hyperedge can NEVER fit inside one block -> fix u[ei, b] == 0 via upper bound!
        if len(e_tup) > k:
            continue
        u_base = n_x + ei * n_blocks
        for b in range(n_blocks):
            for qi in e_tup:
                rows.append(r_idx)
                cols.append(u_base + b)
                vals.append(1)
                rows.append(r_idx)
                cols.append(qi * n_blocks + b)
                vals.append(-1)
                lbs.append(-1)
                ubs.append(0)
                r_idx += 1

    # 4. Valid symmetry breaking: order blocks by total qubit-cycles sum_q L_q x[q, b] >= sum_q L_q x[q, b+1]
    q_life = [hg["death"][q] - hg["birth"][q] + 1 for q in qubits]
    max_life_sum = sum(q_life)
    for b in range(n_blocks - 1):
        for qi in range(nq):
            rows.append(r_idx)
            cols.append(qi * n_blocks + b)
            vals.append(q_life[qi])
            rows.append(r_idx)
            cols.append(qi * n_blocks + (b + 1))
            vals.append(-q_life[qi])
        lbs.append(0)
        ubs.append(max_life_sum)
        r_idx += 1

    ub_var = np.ones(n_vars, dtype=np.float64)
    lb_var = np.zeros(n_vars, dtype=np.float64)
    # Fix u[ei, b] == 0 whenever |e| > k
    for ei, (e_tup, _wt) in enumerate(edges):
        if len(e_tup) > k:
            u_base = n_x + ei * n_blocks
            ub_var[u_base : u_base + n_blocks] = 0

    A = csc_matrix((np.array(vals, dtype=np.float64), (rows, cols)), shape=(r_idx, n_vars))
    # All x are binary; u variables are continuous in [0, 1] (automatically integral at optimum when x is binary!)
    integrality = np.zeros(n_vars, dtype=np.int8)
    integrality[:n_x] = 1

    res = milp(
        c=c,
        integrality=integrality,
        bounds=Bounds(lb_var, ub_var),
        constraints=LinearConstraint(A, np.array(lbs, dtype=np.float64), np.array(ubs, dtype=np.float64)),
        options={"time_limit": int(time_limit_sec), "mip_rel_gap": 0, "disp": False},
    )
    elapsed_ms = int(round((_time.monotonic() - t0) * 1000))

    if res.x is None:
        return {
            "method": "exact_milp",
            "status": f"NO_SOLUTION_{res.status}",
            "opt_cross_block_ppms": None,
            "lower_bound_cross_block_ppms": 0,
            "gap_ppms": None,
            "elapsed_ms": elapsed_ms,
            "assignment": None,
        }

    # Extract exact integer assignment from res.x[:n_x]
    assign: Dict[str, int] = {}
    for qi, q in enumerate(qubits):
        base = qi * n_blocks
        best_b = max(range(n_blocks), key=lambda b: res.x[base + b])
        assign[q] = int(best_b)

    stats = validate_packing(hg, assign, k)
    exact_cross = stats["cross_block_ppms"]

    # Convert HiGHS dual bound on (-in_block) -> exact integer lower bound on cross_block_ppms
    if res.status == 0:
        status_str = "OPTIMAL"
        lb_cross = exact_cross
    else:
        status_str = "TIME_LIMIT"
        # res.fun is upper bound on (-in_block); dual_bound <= res.fun <= 0, so max in_block <= floor(-dual_bound)
        dual_raw = getattr(res, "mip_dual_bound", None)
        if dual_raw is not None:
            d_val = Decimal(str(dual_raw))
            # min cross = total_multi_wt + dual_bound; since cross is integer, take ceiling (with tiny 1e-9 guard)
            lb_dec = Decimal(total_multi_wt) + d_val - Decimal("1e-9")
            lb_cross = max(0, min(exact_cross, int(lb_dec.to_integral_value(rounding=ROUND_CEILING))))
        else:
            lb_cross = 0

    return {
        "method": "exact_milp",
        "status": status_str,
        "opt_cross_block_ppms": exact_cross,
        "lower_bound_cross_block_ppms": lb_cross,
        "gap_ppms": exact_cross - lb_cross,
        "elapsed_ms": elapsed_ms,
        "assignment": assign,
        **stats,
    }


def _schedule_waves_edge_coloring(op_blocks_list: List[Set[int]]) -> List[List[int]]:
    """Greedy wave scheduler for multi-block ops where two ops sharing a block cannot run together."""
    waves: List[List[int]] = []
    wave_used: List[Set[int]] = []
    # Largest-span ops first
    order = sorted(range(len(op_blocks_list)), key=lambda i: -len(op_blocks_list[i]))
    for idx in order:
        bs = op_blocks_list[idx]
        placed = False
        for wi, used in enumerate(wave_used):
            if used.isdisjoint(bs):
                waves[wi].append(idx)
                used.update(bs)
                placed = True
                break
        if not placed:
            waves.append([idx])
            wave_used.append(set(bs))
    return waves


def compile_and_price_hosted_factory(
    hg: Dict[str, Any],
    assignment: Dict[str, int],
    *,
    k: int,
    fp_mem: int,
    d_mem: int,
    d_io: int,
    d_ppm_in: int,
    d_ppm_x: int,
    e_mem: Fraction,
    e_io: Fraction,
    e_ppm_in: Fraction,
    e_ppm_x: Fraction,
    concurrency_c: int,
    max_blocks_m: Optional[int],
    extra_q_per_c: int,
    routing_tile_q: int,
    inj_box: Dict[str, Any],
    ell_react: int = ELL_REACT_DEFAULT,
    is_surface_k1_control: bool = False,
    allow_multi_block_decomp: bool = True,
    p_acc_distill: Optional[Fraction] = None,
    eps_distill: Optional[Fraction] = None,
    error_formula: str = "claim03r_inline",
    reserve_retries: bool = False,
    ports_per_block: int = 1,
) -> Dict[str, Any]:
    """Compile a packed factory onto host blocks and compute exact zero-float physical costs.

    Parameters
    ----------
    reserve_retries:
        Reserve r_inj serial attempts for each input in each allocation wave.
        False preserves the original one-attempt timing convention.
    ports_per_block:
        Concurrent independent ports per block. The caller supplies incremental
        footprint per port and must establish physical co-schedulability.
    max_blocks_m:
        Maximum blocks a single `PPM_X` may span directly (`2` under Season 0 high-rate rules;
        `None` for unlimited in F4 or `surface` `k = 1` control).
    is_surface_k1_control:
        When True (`k = 1` surface host), enforces exact parity with the competition referee's
        `verifier/factory_costs.py` (`recompute_factory_physical_costs`, Control P1).
    allow_multi_block_decomp:
        When False and any PPM spans `> max_blocks_m` blocks, raises `ValueError` (Control P3).
    """
    if type(ports_per_block) is not int or ports_per_block < 1:
        raise ValueError("ports_per_block must be a positive integer")
    if (reserve_retries or ports_per_block != 1) and is_surface_k1_control:
        raise ValueError("use the surface referee and explicit capacity check")
    if ports_per_block != 1 and not reserve_retries:
        raise ValueError("parallel injection must reserve retries")
    if concurrency_c < 1:
        raise ValueError(f"concurrency_c must be >= 1, got {concurrency_c}")
    if max_blocks_m is not None and max_blocks_m < 1:
        raise ValueError(f"max_blocks_m must be >= 1 or None, got {max_blocks_m}")

    pstats = validate_packing(hg, assignment, k)
    n_blocks = pstats["blocks_used"]

    # --- Exact Control P1 path: surface k = 1 host matching verifier/factory_costs.py ---
    if is_surface_k1_control:
        if k != 1:
            raise ValueError("is_surface_k1_control requires k == 1")
        d_inj = int(inj_box["duration_ticks"])
        counts = {"IO": 0, "PPM_IN": 0, "PPM_X": 0, "MEM": 0}
        t_run_phys = 0
        for cyc in hg["cycles"]:
            t = cyc["t"]
            live_before = set(hg["live_sets_by_t"][t])
            cyc_dur = d_mem
            busy: Set[str] = set()
            for q in cyc["inits"]:
                counts["IO"] += 1
                busy.add(q)
                cyc_dur = max(cyc_dur, d_io)
            if cyc["raw_ts"]:
                cyc_dur = max(cyc_dur, d_inj)
            for ppm in cyc["ppms"]:
                supp = ppm["support"]
                busy.update(supp)
                if len(supp) <= 1:
                    counts["PPM_IN"] += 1
                    cyc_dur = max(cyc_dur, d_ppm_in)
                else:
                    counts["PPM_X"] += 1
                    cyc_dur = max(cyc_dur, d_ppm_x)
            live_after_meas = set(live_before)
            for q in cyc["meas"]:
                counts["IO"] += 1
                busy.add(q)
                live_after_meas.discard(q)
                cyc_dur = max(cyc_dur, d_io)
            mem_mult = max(1, cyc_dur // max(1, d_mem))
            counts["MEM"] += len(live_after_meas - busy) * mem_mult
            t_run_phys += cyc_dur

        w_peak_phys = hg["W_peak"] * fp_mem
        n_raw_t = hg["n_raw_t"]
        p_acc_inj = Fraction(Decimal(str(inj_box.get("p_acc_lo", "1"))))
        r_inj = int(inj_box.get("r_inj", 8))
        delta_stored = Fraction(Decimal(str(inj_box.get("delta_stored", "0"))))
        # Note: in referee inline factory_costs.py, delta_clif = sum(cnt * err) (without inj_exhaustion
        # unless composed_cards; we report both referee_delta_clif and full_delta_clif!).
        ref_delta_clif = (
            counts["IO"] * e_io
            + counts["PPM_IN"] * e_ppm_in
            + counts["PPM_X"] * e_ppm_x
            + counts["MEM"] * e_mem
        )
        # Exact 80-digit term-by-term ROUND_CEILING sum matching verifier/factory_costs.py:144-149
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_CEILING
            ref_dc_dec = Decimal(0)
            for pname, e_f in (("IO", e_io), ("PPM_IN", e_ppm_in), ("PPM_X", e_ppm_x), ("MEM", e_mem)):
                cnt_p = counts[pname]
                if cnt_p > 0:
                    ref_dc_dec += Decimal(cnt_p) * _frac_to_dec(e_f, PREC, ROUND_CEILING)
        p_exh = (Fraction(1, 1) - p_acc_inj) ** r_inj if (p_acc_inj < 1 and n_raw_t > 0) else Fraction(0, 1)
        full_delta_clif = ref_delta_clif + n_raw_t * delta_stored
        res_out: Dict[str, Any] = {
            "legal": True,
            "is_surface_k1_control": True,
            "blocks_used": n_blocks,
            "ancilla_blocks_added": 0,
            "w_peak_phys": w_peak_phys,
            "t_run_phys": t_run_phys,
            "raw_volume_qt": w_peak_phys * t_run_phys,
            "counts": {kk: vv for kk, vv in counts.items() if vv > 0},
            "n_decomposed_ppms": 0,
            "delta_clif_referee": ref_delta_clif,
            "delta_clif_referee_80d": str(ref_dc_dec),
            "delta_clif": full_delta_clif,
            "inj_exhaustion_term": n_raw_t * p_exh,
            "m_F": hg["m_F"],
            "span_histogram": pstats["span_histogram"],
        }
        if p_acc_distill is not None and eps_distill is not None:
            res_out.update(_apply_error_model(
                w_peak_phys, t_run_phys, hg["m_F"], p_acc_distill, eps_distill, full_delta_clif, error_formula
            ))
        return res_out

    # --- General high-rate block hosting compiler (BB288, PP576, F3 & F4) ---
    f_inj = int(inj_box["footprint_qubits"])
    t_inj = int(inj_box["duration_ticks"])
    p_acc_inj = Fraction(Decimal(str(inj_box.get("p_acc_lo", "1"))))
    r_inj = int(inj_box.get("r_inj", 8))
    delta_stored = Fraction(Decimal(str(inj_box.get("delta_stored", "0"))))

    counts = {"IO": 0, "PPM_IN": 0, "PPM_X": 0, "MEM": 0}
    n_decomposed_ppms = 0
    max_ancilla_blocks_needed = 0
    total_ticks = 0
    # Track peak extra qubits (gadgets + routing tiles + injection) across waves
    peak_extra_q = 0
    # Track idle gap ticks per block (list of busy intervals [t0, t1) per block)
    block_busy_intervals: List[List[Tuple[int, int]]] = [[] for _ in range(n_blocks)]

    for cyc in hg["cycles"]:
        t = cyc["t"]
        live_t = hg["live_sets_by_t"][t]
        live_count_by_b: Counter[int] = Counter(assignment[q] for q in live_t)

        # Reaction latency ell_react before cycle t if adaptive on earlier measurement
        if cyc["has_adaptive_dep"] and ell_react > 0:
            total_ticks += ell_react

        # 1. Alloc phase: INIT (IO) and RAW_T (injection box)
        init_blks = {assignment[q] for q in cyc["inits"]}
        raw_t_by_blk: Counter[int] = Counter(assignment[q] for q in cyc["raw_ts"])

        if init_blks:
            t0 = total_ticks
            t1 = t0 + d_io
            for b in init_blks:
                counts["IO"] += 1
                block_busy_intervals[b].append((t0, t1))
            total_ticks = t1

        if raw_t_by_blk:
            # An output stays on its assigned port through its retry budget.
            # Ports are additional physical resources above the memory block.
            runs = r_inj if reserve_retries else 1
            if reserve_retries and (runs < 1 or t_inj <= 0 or f_inj < 0 or not 0 < p_acc_inj <= 1):
                raise ValueError("invalid injection reservation")
            local_ticks = {b: _ceil_div(count, ports_per_block) * runs * t_inj
                           for b, count in raw_t_by_blk.items()}
            max_inj_ticks = max(local_ticks.values())
            n_inj_ch = sum(min(ports_per_block, count) for count in raw_t_by_blk.values())
            if n_inj_ch * f_inj > peak_extra_q:
                peak_extra_q = n_inj_ch * f_inj
            t0 = total_ticks
            for b, ticks in local_ticks.items():
                block_busy_intervals[b].append((t0, t0 + ticks))
            total_ticks = t0 + max_inj_ticks

        # 2. PPM phase: separate in-block (span == 1) and multi-block (span >= 2)
        inblock_by_b: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
        direct_multiblock: List[Set[int]] = []
        decomp_multiblock: List[List[int]] = []

        for ppm in cyc["ppms"]:
            blks = sorted({assignment[q] for q in ppm["support"]})
            sp = len(blks)
            if sp == 1:
                inblock_by_b[blks[0]].append(ppm)
            elif max_blocks_m is None or sp <= max_blocks_m:
                direct_multiblock.append(set(blks))
            else:
                if not allow_multi_block_decomp:
                    raise ValueError(
                        f"Illegal {sp}-block PPM priced directly when max_blocks_m={max_blocks_m}"
                    )
                if max_blocks_m < 2:
                    raise ValueError(f"Cannot decompose {sp}-block PPM with max_blocks_m={max_blocks_m}")
                decomp_multiblock.append(blks)
                n_decomposed_ppms += 1

        # 2a. Schedule in-block PPMs across blocks in waves of up to concurrency_c per block
        if inblock_by_b:
            max_waves = max(_ceil_div(len(plist), concurrency_c) for plist in inblock_by_b.values())
            for wi in range(max_waves):
                t0 = total_ticks
                t1 = t0 + d_ppm_in
                wave_extra_q = 0
                for b, plist in inblock_by_b.items():
                    start_i = wi * concurrency_c
                    if start_i < len(plist):
                        batch_sz = min(concurrency_c, len(plist) - start_i)
                        counts["PPM_IN"] += batch_sz
                        wave_extra_q += batch_sz * extra_q_per_c
                        block_busy_intervals[b].append((t0, t1))
                if wave_extra_q > peak_extra_q:
                    peak_extra_q = wave_extra_q
                total_ticks = t1

        # 2b. Schedule direct multi-block PPM_X ops (span in [2 .. max_blocks_m])
        if direct_multiblock:
            waves = _schedule_waves_edge_coloring(direct_multiblock)
            for wave in waves:
                t0 = total_ticks
                t1 = t0 + d_ppm_x
                wave_rt = 0
                for op_i in wave:
                    bs = direct_multiblock[op_i]
                    counts["PPM_X"] += 1
                    # Routing tile scales with (span - 1) links for multi-block extractor (equals 1*rt for 2-block)
                    wave_rt += (len(bs) - 1) * routing_tile_q
                    for b in bs:
                        block_busy_intervals[b].append((t0, t1))
                if wave_rt > peak_extra_q:
                    peak_extra_q = wave_rt
                total_ticks = t1

        # 2c. Schedule decomposed multi-block PPMs (span s > max_blocks_m >= 2)
        # Exact ancilla-bridge chain: split s blocks into L = ceil((s - 1)/(m - 1)) chunks of size <= m
        # sharing L - 1 bridge ancillas.
        # If intermediate bridge blocks have >= 1 free slot at cycle t, bridge in-place (L PPM_Xs in 2 waves,
        # 0 extra ancilla blocks!). If an intermediate block is full (live == k), allocate an ancilla slot on
        # a dedicated bridge ancilla block (adds 1 extra PPM_X link to the hub for that bridge).
        if decomp_multiblock:
            assert max_blocks_m is not None and max_blocks_m >= 2
            m_step = max_blocks_m - 1
            for blks in decomp_multiblock:
                s = len(blks)
                # Partition blks into overlapping chunks of size <= max_blocks_m
                # chunk 0: blks[0 : m], chunk 1: [bridge_1] + blks[m : m + m_step], etc.
                chunks: List[Set[int]] = []
                bridge_blks_in_place: List[int] = []
                need_ext_anc = 0
                pos = 0
                while pos < s:
                    if pos == 0:
                        end = min(s, max_blocks_m)
                        chunks.append(set(blks[0:end]))
                        pos = end
                    else:
                        prev_anchor = blks[pos - 1]
                        if live_count_by_b[prev_anchor] < k:
                            # Free slot exists on prev_anchor! Use in-place bridge ancilla.
                            bridge_blks_in_place.append(prev_anchor)
                            end = min(s, pos + m_step)
                            chunks.append({prev_anchor} | set(blks[pos:end]))
                            pos = end
                        else:
                            # Block prev_anchor is full -> use external bridge ancilla block
                            need_ext_anc += 1
                            end = min(s, pos + m_step)
                            # Connects prev_anchor -> ext_anc -> blks[pos:end] (needs 1 extra hop if m==2)
                            chunks.append({prev_anchor, -need_ext_anc})
                            chunks.append({-need_ext_anc} | set(blks[pos:end]))
                            pos = end

                if need_ext_anc > 0:
                    anc_blks_here = _ceil_div(need_ext_anc, k)
                    if anc_blks_here > max_ancilla_blocks_needed:
                        max_ancilla_blocks_needed = anc_blks_here

                # Ancilla init (IO)
                n_bridge_total = len(bridge_blks_in_place) + need_ext_anc
                if n_bridge_total > 0:
                    t0 = total_ticks
                    t1 = t0 + d_io
                    counts["IO"] += n_bridge_total
                    for bb in bridge_blks_in_place:
                        block_busy_intervals[bb].append((t0, t1))
                    total_ticks = t1

                # Execute chunks in edge-colored waves (always <= 2 waves for in-place chains!)
                # Normalize negative external ancilla slot IDs to external block IDs -(1 + (id-1)//k)
                norm_chunks: List[Set[int]] = []
                for ch in chunks:
                    nch = set()
                    for x in ch:
                        if x < 0:
                            nch.add(-(1 + ((-x - 1) // k)))
                        else:
                            nch.add(x)
                    norm_chunks.append(nch)
                c_waves = _schedule_waves_edge_coloring(norm_chunks)
                for cw in c_waves:
                    t0 = total_ticks
                    t1 = t0 + d_ppm_x
                    wave_rt = 0
                    for op_i in cw:
                        bs = norm_chunks[op_i]
                        counts["PPM_X"] += 1
                        wave_rt += max(1, len(bs) - 1) * routing_tile_q
                        for b in bs:
                            if b >= 0:
                                block_busy_intervals[b].append((t0, t1))
                    if wave_rt > peak_extra_q:
                        peak_extra_q = wave_rt
                    total_ticks = t1

                # Ancilla X-disentangle readout (IO)
                if n_bridge_total > 0:
                    t0 = total_ticks
                    t1 = t0 + d_io
                    counts["IO"] += n_bridge_total
                    for bb in bridge_blks_in_place:
                        block_busy_intervals[bb].append((t0, t1))
                    total_ticks = t1

        # 3. Destructive measurement phase (IO on blocks with freed qubits)
        meas_blks = {assignment[q] for q in cyc["meas"]}
        if meas_blks:
            t0 = total_ticks
            t1 = t0 + d_io
            for b in meas_blks:
                counts["IO"] += 1
                block_busy_intervals[b].append((t0, t1))
            total_ticks = t1

    if total_ticks == 0:
        total_ticks = d_mem

    # Exact idle MEM window counting per data block (merging overlapping busy intervals)
    total_mem_windows = 0
    for b in range(n_blocks):
        ivs = sorted(block_busy_intervals[b])
        merged: List[Tuple[int, int]] = []
        for s0, e0 in ivs:
            if e0 <= s0:
                continue
            if merged and s0 <= merged[-1][1]:
                if e0 > merged[-1][1]:
                    merged[-1] = (merged[-1][0], e0)
            else:
                merged.append((s0, e0))
        cur = 0
        w_b = 0
        for s0, e0 in merged:
            if s0 > cur:
                w_b += _ceil_div(s0 - cur, d_mem)
            cur = max(cur, e0)
        if total_ticks > cur:
            w_b += _ceil_div(total_ticks - cur, d_mem)
        total_mem_windows += w_b
    # Also include MEM windows for any extra ancilla blocks over total_ticks
    if max_ancilla_blocks_needed > 0:
        total_mem_windows += max_ancilla_blocks_needed * _ceil_div(total_ticks, d_mem)
    counts["MEM"] = total_mem_windows

    total_blocks = n_blocks + max_ancilla_blocks_needed
    w_peak_phys = total_blocks * fp_mem + peak_extra_q
    n_raw_t = hg["n_raw_t"]
    p_exh = (Fraction(1, 1) - p_acc_inj) ** r_inj if (p_acc_inj < 1 and n_raw_t > 0) else Fraction(0, 1)
    delta_non_ppm = (
        counts["MEM"] * e_mem
        + counts["IO"] * e_io
        + n_raw_t * p_exh
        + n_raw_t * delta_stored
    )
    delta_clif = delta_non_ppm + counts["PPM_IN"] * e_ppm_in + counts["PPM_X"] * e_ppm_x

    res_out = {
        "legal": True,
        "is_surface_k1_control": False,
        "blocks_used": n_blocks,
        "ancilla_blocks_added": max_ancilla_blocks_needed,
        "total_blocks": total_blocks,
        "w_peak_phys": w_peak_phys,
        "peak_extra_q": peak_extra_q,
        "t_run_phys": total_ticks,
        "raw_volume_qt": w_peak_phys * total_ticks,
        "counts": {kk: vv for kk, vv in counts.items() if vv > 0},
        "n_decomposed_ppms": n_decomposed_ppms,
        "delta_non_ppm": delta_non_ppm,
        "delta_clif": delta_clif,
        "m_F": hg["m_F"],
        "span_histogram": pstats["span_histogram"],
    }
    if p_acc_distill is not None and eps_distill is not None:
        res_out.update(_apply_error_model(
            w_peak_phys, total_ticks, hg["m_F"], p_acc_distill, eps_distill, delta_clif, error_formula
        ))
    return res_out


def _apply_error_model(
    w_peak_phys: int,
    t_run_phys: int,
    m_f: int,
    p_acc_d: Fraction,
    eps_d: Fraction,
    delta_clif: Fraction,
    error_formula: str,
) -> Dict[str, Any]:
    one = Fraction(1, 1)
    zero = Fraction(0, 1)
    p_tot = p_acc_d - delta_clif
    if p_tot <= zero or p_acc_d <= zero:
        return {
            "p_acc_total": zero,
            "eps_out": one,
            "qt_per_state": None,
            "feasible_p_acc": False,
        }
    if error_formula == "form_b":
        eps_out = min(one, eps_d + _frac_div(delta_clif, p_tot))
    else:
        # Claim 03-R inline factory formula (`verifier/core/dag_cost_audit.py` L207)
        eps_out = min(one, eps_d + _frac_div(delta_clif, p_acc_d))
    qt_per_state = _frac_div(Fraction(w_peak_phys * t_run_phys, 1), Fraction(m_f, 1) * p_tot)
    return {
        "p_acc_total": p_tot,
        "eps_out": eps_out,
        "qt_per_state": qt_per_state,
        "feasible_p_acc": True,
    }


def solve_breakeven_ppm_error(
    *,
    w_peak_phys: int,
    t_run_phys: int,
    m_f: int,
    n_ppm_total: int,
    delta_non_ppm: Fraction,
    p_acc_distill: Fraction,
    eps_distill: Fraction,
    surface_qt_per_state: Fraction,
    target_ratio: Fraction,
    target_eps: Fraction,
    error_formula: str = "claim03r_inline",
) -> Optional[Fraction]:
    """Exact O(1) rational closed-form max per-PPM error e_ppm* satisfying BOTH:
      1. eps_out(e_ppm) <= target_eps
      2. qt_per_state(e_ppm) <= target_ratio * surface_qt_per_state

    Returns None if infeasible even at e_ppm == 0, else the exact largest Fraction e_ppm* >= 0.
    """
    zero = Fraction(0, 1)
    if p_acc_distill <= delta_non_ppm:
        return None
    if eps_distill > target_eps:
        return None

    # Constraint 1: eps_out(delta_clif) <= target_eps
    gap_eps = target_eps - eps_distill
    if error_formula == "form_b":
        # eps_d + delta / (p_d - delta) <= target_eps  <=>  delta <= p_d * gap_eps / (1 + gap_eps)
        max_delta_eps = _frac_div(p_acc_distill * gap_eps, Fraction(1, 1) + gap_eps)
    else:
        # eps_d + delta / p_d <= target_eps  <=>  delta <= p_d * gap_eps
        max_delta_eps = p_acc_distill * gap_eps

    # Constraint 2: raw_vol / (m_f * (p_d - delta)) <= target_ratio * surface_qt_per_state
    # <=> p_d - delta >= raw_vol / (m_f * target_ratio * surface_qt_per_state)
    denom_vol = Fraction(m_f, 1) * target_ratio * surface_qt_per_state
    if denom_vol <= zero:
        return None
    min_p_tot = _frac_div(Fraction(w_peak_phys * t_run_phys, 1), denom_vol)
    max_delta_vol = p_acc_distill - min_p_tot

    max_delta = min(max_delta_eps, max_delta_vol)
    slack_ppm = max_delta - delta_non_ppm
    if slack_ppm < zero:
        return None
    if n_ppm_total == 0:
        return Fraction(1, 1)
    return min(Fraction(1, 1), _frac_div(slack_ppm, Fraction(n_ppm_total, 1)))


def classify_verdict(
    *,
    f3_legal: bool,
    f3_ratio_d19: Optional[Fraction],
    f4_best_zero_err_ratio_d19: Optional[Fraction],
    f4_best_breakeven_err: Optional[Fraction],
) -> str:
    """Assign exact FH1 verdict class fixed in PLAN.md."""
    one = Fraction(1, 1)
    if f3_legal and f3_ratio_d19 is not None and f3_ratio_d19 <= one:
        return VERDICT_WIN_LEGAL
    if f4_best_zero_err_ratio_d19 is None or f4_best_zero_err_ratio_d19 > one:
        if not f3_legal:
            return VERDICT_NO_LEGAL_SCHEDULE
        return VERDICT_LOSE_AT_ZERO_ERROR
    # Wins at zero error in F4: check whether required error is within reach (>= 1e-7)
    if f4_best_breakeven_err is None or f4_best_breakeven_err < ERROR_REACH_FLOOR:
        return VERDICT_ERROR_OUT_OF_REACH
    return VERDICT_WIN_NEEDS_PRIMITIVE


# ---------------------------------------------------------------------------
# Magic-chain composition, delivery pricing, and provenance/causality guards
# ---------------------------------------------------------------------------

ALLOWED_INJ_STATUSES = (
    "CERTIFIED",
    "CERTIFIED_SURFACE_CONTROL",
    "PILOT_NOT_CERTIFIED",
    "REFERENCE_HYPOTHETICAL_BOX",
)


def _to_frac(val: Any, name: str) -> Fraction:
    """Convert int, Fraction, Decimal, or numeric string to exact Fraction (rejecting floats/bools)."""
    if isinstance(val, bool) or isinstance(val, float):
        raise TypeError(f"{name}: IEEE-754 float/bool forbidden ({val!r})")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, Decimal):
        return Fraction(val)
    if isinstance(val, str):
        s = val.strip()
        if not s:
            raise ValueError(f"{name}: empty numeric string")
        return Fraction(Decimal(s))
    raise TypeError(f"{name}: expected exact int/Fraction/Decimal/str, got {type(val).__name__}")


def validate_injection_row(
    inj_row: Dict[str, Any],
    *,
    require_certified: bool = False,
) -> Dict[str, Any]:
    """Validate an injection row's provenance label and exact numerical fields.

    Refuses loudly (`ValueError`) if:
      - `status_label` is missing or unknown;
      - a pilot/unverified row is labelled `CERTIFIED` without `verified_receipt_sha256`
        or while `source_status == "PILOT_NOT_CERTIFIED"` (Control P3e);
      - `require_certified=True` and the row is not certified;
      - `p_acc_lo` not in `(0, 1]`, `error_upper` not in `[0, 1]`, `r_inj < 1`,
        `duration_ticks < 0`, or `footprint_qubits < 0`.
    """
    status = str(inj_row.get("status_label", ""))
    if status not in ALLOWED_INJ_STATUSES:
        raise ValueError(f"Unknown injection status_label={status!r}")
    src_status = inj_row.get("source_status")
    if status == "CERTIFIED":
        if src_status == "PILOT_NOT_CERTIFIED":
            raise ValueError("Pilot row cannot be labelled CERTIFIED")
        rec_sha = str(inj_row.get("verified_receipt_sha256", "")).strip()
        if len(rec_sha) != 64:
            raise ValueError(
                "Injection row labelled CERTIFIED requires a 64-hex verified_receipt_sha256"
            )
    if require_certified and status not in ("CERTIFIED", "CERTIFIED_SURFACE_CONTROL"):
        raise ValueError(f"Certified injection row required, got status_label={status!r}")

    p_acc = _to_frac(inj_row.get("p_acc_lo"), "inj_row.p_acc_lo")
    eps_u = _to_frac(inj_row.get("error_upper"), "inj_row.error_upper")
    if p_acc <= 0 or p_acc > 1:
        raise ValueError(f"inj_row.p_acc_lo must be in (0, 1], got {p_acc}")
    if eps_u < 0 or eps_u > 1:
        raise ValueError(f"inj_row.error_upper must be in [0, 1], got {eps_u}")

    r_inj = int(inj_row.get("r_inj", 0))
    if r_inj < 1:
        raise ValueError(f"inj_row.r_inj must be >= 1, got {r_inj}")
    dur = int(inj_row.get("duration_ticks", -1))
    fp = int(inj_row.get("footprint_qubits", -1))
    if dur < 0 or fp < 0:
        raise ValueError(f"inj_row duration_ticks ({dur}) and footprint_qubits ({fp}) must be >= 0")

    return {
        "status_label": status,
        "p_acc_lo": p_acc,
        "error_upper": eps_u,
        "r_inj": r_inj,
        "duration_ticks": dur,
        "footprint_qubits": fp,
    }


def validate_injection_attempts(
    n_raw_t: int,
    r_inj: int,
    p_acc_lo: Fraction,
    *,
    available_attempts: Optional[int] = None,
    dur_ticks: Optional[int] = None,
    d_inj: Optional[int] = None,
    k_inj_channels: int = 1,
    declared_exhaustion: Optional[Fraction] = None,
) -> Dict[str, Any]:
    """Verify injection retry capacity and exhaustion probability against `p_acc_lo` (Control P3c).

    Raises `ValueError` if retries are undercounted against `n_raw_t * r_inj`, if
    `k_inj_channels * (dur_ticks // d_inj) < n_raw_t * r_inj`, or if `declared_exhaustion`
    under-reports `n_raw_t * (1 - p_acc_lo) ** r_inj`.
    """
    if n_raw_t < 0:
        raise ValueError(f"n_raw_t must be >= 0, got {n_raw_t}")
    if r_inj < 1:
        raise ValueError(f"r_inj must be >= 1, got {r_inj}")
    if k_inj_channels < 1:
        raise ValueError(f"k_inj_channels must be >= 1, got {k_inj_channels}")
    p_acc = _to_frac(p_acc_lo, "p_acc_lo")
    if p_acc <= 0 or p_acc > 1:
        raise ValueError(f"p_acc_lo must be in (0, 1], got {p_acc}")

    req_attempts = n_raw_t * r_inj
    if available_attempts is not None and int(available_attempts) < req_attempts:
        raise ValueError(
            f"Injection attempts undercounted: available={available_attempts} < required={req_attempts} "
            f"(n_raw_t={n_raw_t}, r_inj={r_inj})"
        )
    if dur_ticks is not None and d_inj is not None and n_raw_t > 0:
        if d_inj <= 0:
            raise ValueError(f"d_inj must be > 0 when checking duration capacity, got {d_inj}")
        cap = k_inj_channels * (int(dur_ticks) // int(d_inj))
        if cap < req_attempts:
            raise ValueError(
                f"Injection window capacity undercounted: k_inj*(dur//d_inj)={cap} < required={req_attempts}"
            )
    p_rej = Fraction(1, 1) - p_acc
    p_exh_one = p_rej ** r_inj if (p_rej > 0 and n_raw_t > 0) else Fraction(0, 1)
    exh_total = n_raw_t * p_exh_one
    if declared_exhaustion is not None:
        decl = _to_frac(declared_exhaustion, "declared_exhaustion")
        if decl < exh_total:
            raise ValueError(
                f"Injection exhaustion undercounted: declared={decl} < required={exh_total}"
            )
    return {
        "required_attempts": req_attempts,
        "p_exh_per_t": p_exh_one,
        "inj_exhaustion_total": exh_total,
    }


def effective_factory_footprint(
    w_peak_phys: int,
    m_f: int,
    *,
    whole_block_only: bool = True,
    amortize_m_f: bool = False,
) -> int:
    """Return effective physical footprint under whole-block or amortized convention (Control P3b).

    Under strict `whole_block_only=True`, a factory with `m_F >= 2` occupies its full
    `w_peak_phys` block footprint; attempting to amortize by `1 / m_F` raises `ValueError`.
    """
    if w_peak_phys <= 0 or m_f < 1:
        raise ValueError(f"Invalid footprint/outputs: w_peak_phys={w_peak_phys}, m_f={m_f}")
    if whole_block_only and amortize_m_f and m_f > 1:
        raise ValueError(
            f"Whole-block rule forbids amortizing m_F={m_f} factory footprint ({w_peak_phys}q)"
        )
    if amortize_m_f:
        return _ceil_div(w_peak_phys, m_f)
    return w_peak_phys


def validate_chain_causality(
    stage1_done_ticks: Sequence[int],
    stage2_start_ticks: Sequence[int],
    *,
    m_f_stage1: int,
    n_in_per_stage2: int,
) -> Dict[str, int]:
    """Check causal supply-before-consumption between Stage 1 and Stage 2 batches (Control P3d).

    Raises `ValueError` loudly at the first tick where cumulative T states consumed by
    Stage 2 exceeds cumulative T states produced by Stage 1 up to and including that tick.
    """
    if m_f_stage1 < 1 or n_in_per_stage2 < 1:
        raise ValueError(f"Invalid batch arities: m_f_stage1={m_f_stage1}, n_in_per_stage2={n_in_per_stage2}")
    events: List[Tuple[int, int, int]] = []
    # Productions (kind=0) processed before consumptions (kind=1) at the same tick
    for t_done in stage1_done_ticks:
        events.append((int(t_done), 0, m_f_stage1))
    for t_start in stage2_start_ticks:
        events.append((int(t_start), 1, -n_in_per_stage2))
    events.sort()

    stock = 0
    peak_buffer = 0
    for tick, _kind, delta in events:
        stock += delta
        if stock < 0:
            raise ValueError(
                f"Causal T-state deficit at tick {tick}: balance={stock} "
                f"(Stage 2 consumed more T than Stage 1 produced)"
            )
        if stock > peak_buffer:
            peak_buffer = stock

    total_produced = len(stage1_done_ticks) * m_f_stage1
    total_consumed = len(stage2_start_ticks) * n_in_per_stage2
    return {
        "total_produced": total_produced,
        "total_consumed": total_consumed,
        "wasted_outputs": total_produced - total_consumed,
        "peak_buffered_states": peak_buffer,
    }


def price_delivery_into_stage2(
    *,
    stage2_w_peak_phys: int,
    stage2_t_run_phys: int,
    stage2_blocks_used: int,
    stage2_m_f: int,
    stage2_n_in_t: int,
    stage2_delta_clif: Fraction,
    host_fp_mem: int,
    host_d_mem: int,
    host_e_mem: Fraction,
    eps_t_src: Fraction,
    delivery_spec: Dict[str, Any],
    stage2_eval_fn: Any,
    max_in_per_block: Optional[int] = None,
    n_parallel_links: int = 1,
    src_patch_qubits: int = 0,
    stage1_spec: Optional[Dict[str, Any]] = None,
    whole_block_only: bool = True,
    amortize_stage1_m_f: bool = False,
    allow_zero_fee_probe: bool = False,
    error_formula: str = "claim03r_inline",
) -> Dict[str, Any]:
    """Price T-state delivery into a hosted Stage-2 factory across Routes A, B, and C.

    Single unified code path for:
      - Route A (co-hosted BB288 -> BB288 same-block or certified `PPM_X`);
      - Route B (surface 15-to-1 -> BB288 via rebound link or parametric box);
      - Route C (FH1 free-delivery reference).

    Enforces Control P3a (refuses dropped delivery fee on cross-block links unless
    `allow_zero_fee_probe=True`) and Control P3b (whole-block footprint check on Stage 1).
    """
    req_link = bool(delivery_spec.get("requires_cross_block_link", False))
    rt_q = int(delivery_spec.get("routing_qubits_per_T", 0))
    d_deliv = int(delivery_spec.get("duration_ticks_per_T", 0))
    e_deliv = _to_frac(delivery_spec.get("error_per_T", "0"), "delivery_spec.error_per_T")

    if rt_q < 0 or d_deliv < 0 or e_deliv < 0 or e_deliv > 1:
        raise ValueError(f"Invalid delivery fee parameters: rt={rt_q}, d={d_deliv}, e={e_deliv}")
    if req_link and not allow_zero_fee_probe:
        if rt_q <= 0 or d_deliv <= 0 or e_deliv <= 0:
            raise ValueError(
                f"Cross-block delivery fee dropped on route {delivery_spec.get('mode')!r}: "
                f"rt={rt_q}, d={d_deliv}, e={e_deliv}"
            )
    if n_parallel_links < 1:
        raise ValueError(f"n_parallel_links must be >= 1, got {n_parallel_links}")

    eff_max_in = (
        int(max_in_per_block)
        if max_in_per_block is not None
        else _ceil_div(stage2_n_in_t, max(1, n_parallel_links))
    )
    deliv_ticks_total = eff_max_in * d_deliv if (stage2_n_in_t > 0 and d_deliv > 0) else 0
    deliv_extra_q = (n_parallel_links * (rt_q + int(src_patch_qubits))) if deliv_ticks_total > 0 else 0
    w_s2_with_deliv = max(stage2_w_peak_phys, stage2_blocks_used * host_fp_mem + deliv_extra_q)
    t_s2_with_deliv = stage2_t_run_phys + deliv_ticks_total

    # Idle MEM windows on Stage-2 blocks while waiting for T-state delivery
    deliv_mem_windows = (
        stage2_blocks_used * _ceil_div(deliv_ticks_total, host_d_mem)
        if deliv_ticks_total > 0
        else 0
    )
    delta_clif_total = stage2_delta_clif + Fraction(deliv_mem_windows, 1) * host_e_mem

    eps_t_eff = min(Fraction(1, 1), _to_frac(eps_t_src, "eps_t_src") + e_deliv)
    p_acc_d2, eps_d2 = stage2_eval_fn(eps_t_eff)
    p_acc_d2 = _to_frac(p_acc_d2, "p_acc_d2")
    eps_d2 = _to_frac(eps_d2, "eps_d2")

    s2_err = _apply_error_model(
        w_s2_with_deliv,
        t_s2_with_deliv,
        stage2_m_f,
        p_acc_d2,
        eps_d2,
        delta_clif_total,
        error_formula,
    )

    out: Dict[str, Any] = {
        "route_family": str(delivery_spec.get("route_family", "")),
        "mode": str(delivery_spec.get("mode", "")),
        "status_label": str(delivery_spec.get("status_label", "")),
        "eps_t_delivered": eps_t_eff,
        "deliv_ticks_total": deliv_ticks_total,
        "deliv_extra_q": deliv_extra_q,
        "deliv_mem_windows": deliv_mem_windows,
        "w_peak_phys": w_s2_with_deliv,
        "t_run_phys": t_s2_with_deliv,
        "raw_volume_qt": w_s2_with_deliv * t_s2_with_deliv,
        "delta_clif_total": delta_clif_total,
        "p_acc_distill": p_acc_d2,
        "eps_distill": eps_d2,
        **s2_err,
    }

    if stage1_spec is not None:
        s1_w = effective_factory_footprint(
            int(stage1_spec["w_peak_phys"]),
            int(stage1_spec["m_F"]),
            whole_block_only=whole_block_only,
            amortize_m_f=amortize_stage1_m_f,
        )
        s1_t = int(stage1_spec["t_run_phys"])
        s1_mf = int(stage1_spec["m_F"])
        s1_p_acc = _to_frac(stage1_spec["p_acc_total"], "stage1_spec.p_acc_total")
        if s1_p_acc <= 0 or not s2_err["feasible_p_acc"]:
            out["chain_qt_per_out_steady"] = None
            out["chain_qt_per_out_discrete"] = None
            out["stage1_batches_per_stage2"] = _ceil_div(stage2_n_in_t, s1_mf)
            out["stage1_wasted_t_per_stage2"] = out["stage1_batches_per_stage2"] * s1_mf - stage2_n_in_t
        else:
            p_tot_s2 = s2_err["p_acc_total"]
            # Steady-state exact qt per T from Stage 1 (using full s1_w * s1_t / (s1_mf * s1_p_acc))
            s1_qt_per_t = _frac_div(Fraction(s1_w * s1_t, 1), Fraction(s1_mf, 1) * s1_p_acc)
            # Steady-state chain volume per Stage-2 output state (amortized across continuous batches)
            s1_part_steady = _frac_div(Fraction(stage2_n_in_t, 1) * s1_qt_per_t, Fraction(stage2_m_f, 1) * p_tot_s2)
            out["chain_qt_per_out_steady"] = s1_part_steady + s2_err["qt_per_state"]
            # Discrete whole-batch chain volume (unused Stage-1 outputs per Stage-2 batch wasted!)
            n_s1_batches = _ceil_div(stage2_n_in_t, s1_mf)
            s1_part_disc = _frac_div(
                Fraction(n_s1_batches * s1_w * s1_t, 1),
                Fraction(stage2_m_f, 1) * s1_p_acc * p_tot_s2,
            )
            out["stage1_batches_per_stage2"] = n_s1_batches
            out["stage1_wasted_t_per_stage2"] = n_s1_batches * s1_mf - stage2_n_in_t
            out["chain_qt_per_out_discrete"] = s1_part_disc + s2_err["qt_per_state"]
    return out


def compose_two_level_first_stage(
    *,
    l0_spec: Dict[str, Any],
    l1_w_peak_phys: int,
    l1_t_run_phys: int,
    l1_blocks_used: int,
    l1_m_f: int,
    l1_n_in_t: int,
    l1_delta_clif: Fraction,
    host_fp_mem: int,
    host_d_mem: int,
    host_e_mem: Fraction,
    delivery_spec: Dict[str, Any],
    l1_eval_fn: Any,
    max_in_per_block: Optional[int] = None,
    n_parallel_links: int = 1,
    whole_block_only: bool = True,
    error_formula: str = "claim03r_inline",
) -> Dict[str, Any]:
    """Compose a two-level hosted first-stage T chain (L0 RAW_T->T feeding L1 T->T) with priced delivery."""
    eps_l0 = _to_frac(l0_spec["eps_out"], "l0_spec.eps_out")
    res = price_delivery_into_stage2(
        stage2_w_peak_phys=l1_w_peak_phys,
        stage2_t_run_phys=l1_t_run_phys,
        stage2_blocks_used=l1_blocks_used,
        stage2_m_f=l1_m_f,
        stage2_n_in_t=l1_n_in_t,
        stage2_delta_clif=l1_delta_clif,
        host_fp_mem=host_fp_mem,
        host_d_mem=host_d_mem,
        host_e_mem=host_e_mem,
        eps_t_src=eps_l0,
        delivery_spec=delivery_spec,
        stage2_eval_fn=l1_eval_fn,
        max_in_per_block=max_in_per_block,
        n_parallel_links=n_parallel_links,
        src_patch_qubits=0,
        stage1_spec=l0_spec,
        whole_block_only=whole_block_only,
        amortize_stage1_m_f=False,
        error_formula=error_formula,
    )
    l0_w = int(l0_spec["w_peak_phys"])
    l0_t = int(l0_spec["t_run_phys"])
    n_l0_b = int(res["stage1_batches_per_stage2"])
    # Serialized single-copy warmup duration for a complete L0 -> L1 cycle
    res["chain_serial_warmup_ticks"] = n_l0_b * l0_t + int(res["t_run_phys"])
    res["chain_combined_footprint_qubits"] = l0_w + int(res["w_peak_phys"])
    return res


def solve_breakeven_inj_error(
    eval_at_eps_fn: Any,
    *,
    target_eps: Fraction,
    surface_qt_per_state: Optional[Fraction] = None,
    lo: Fraction = Fraction(0, 1),
    hi: Fraction = Fraction(1, 5),
    n_iter: int = 60,
) -> Dict[str, Optional[Fraction]]:
    """Exact rational bisection solving for max `eps_inj` meeting target error and surface volume tie.

    `eval_at_eps_fn(eps_inj: Fraction)` must return `(feasible: bool, eps_out: Fraction, qt_per_state: Optional[Fraction])`
    monotonically non-decreasing in `eps_inj`. Uses zero floats and zero `ast.Div`.
    """
    half = Fraction(1, 2)

    def bisect_max(pred: Any) -> Optional[Fraction]:
        if not pred(lo):
            return None
        if pred(hi):
            return hi
        a, b = lo, hi
        for _ in range(n_iter):
            mid = (a + b) * half
            if pred(mid):
                a = mid
            else:
                b = mid
        return a

    def ok_err(e: Fraction) -> bool:
        feas, eo, _qt = eval_at_eps_fn(e)
        return bool(feas and eo <= target_eps)

    e_strict = bisect_max(ok_err)

    e_tie: Optional[Fraction] = None
    if surface_qt_per_state is not None:
        def ok_vol(e: Fraction) -> bool:
            feas, _eo, qt = eval_at_eps_fn(e)
            return bool(feas and qt is not None and qt <= surface_qt_per_state)

        e_tie = bisect_max(ok_vol)

    return {
        "eps_inj_strict": e_strict,
        "eps_inj_volume_tie": e_tie,
    }


def solve_breakeven_delivery_frontier(
    *,
    stage2_w_peak_phys: int,
    stage2_t_run_phys: int,
    stage2_blocks_used: int,
    stage2_m_f: int,
    stage2_n_in_t: int,
    stage2_delta_clif: Fraction,
    host_fp_mem: int,
    host_d_mem: int,
    host_e_mem: Fraction,
    eps_t_src: Fraction,
    stage2_eval_fn: Any,
    surface_stage2_qt_per_out: Fraction,
    target_eps: Fraction,
    ref_rt_q: int,
    ref_d_deliv: int,
    ref_e_deliv: Fraction,
    n_parallel_links: int = 1,
    src_patch_qubits: int = 721,
    error_formula: str = "claim03r_inline",
) -> Dict[str, Any]:
    """Solve exact break-even delivery parameters `(q_rt_max, d_deliv_max, e_deliv_max)` per T state.

    Each axis holds the other two at their reference values (`ref_rt_q`, `ref_d_deliv`, `ref_e_deliv`)
    and finds the exact maximum where Stage 2 + Delivery still satisfies BOTH:
      - `eps_out <= target_eps`, and
      - `qt_per_state <= surface_stage2_qt_per_out`.
    """
    half = Fraction(1, 2)

    def eval_pt(rt_q: int, d_deliv: int, e_deliv: Fraction) -> bool:
        dspec = {
            "route_family": "B_frontier_probe",
            "mode": "parametric_probe",
            "status_label": "HYPOTHETICAL_BOX",
            "requires_cross_block_link": True,
            "routing_qubits_per_T": rt_q,
            "duration_ticks_per_T": d_deliv,
            "error_per_T": e_deliv,
        }
        res = price_delivery_into_stage2(
            stage2_w_peak_phys=stage2_w_peak_phys,
            stage2_t_run_phys=stage2_t_run_phys,
            stage2_blocks_used=stage2_blocks_used,
            stage2_m_f=stage2_m_f,
            stage2_n_in_t=stage2_n_in_t,
            stage2_delta_clif=stage2_delta_clif,
            host_fp_mem=host_fp_mem,
            host_d_mem=host_d_mem,
            host_e_mem=host_e_mem,
            eps_t_src=eps_t_src,
            delivery_spec=dspec,
            stage2_eval_fn=stage2_eval_fn,
            n_parallel_links=n_parallel_links,
            src_patch_qubits=src_patch_qubits,
            allow_zero_fee_probe=True,
            error_formula=error_formula,
        )
        return bool(
            res["feasible_p_acc"]
            and res["eps_out"] <= target_eps
            and res["qt_per_state"] is not None
            and res["qt_per_state"] <= surface_stage2_qt_per_out
        )

    # 1. Max delivery ticks per T at (ref_rt_q, ref_e_deliv) — integer binary search
    d_max: Optional[int] = None
    if eval_pt(ref_rt_q, 0, ref_e_deliv):
        lo_i, hi_i = 0, 1
        while hi_i < 200000 and eval_pt(ref_rt_q, hi_i, ref_e_deliv):
            lo_i = hi_i
            hi_i *= 2
        while lo_i + 1 < hi_i:
            mid = (lo_i + hi_i) // 2
            if eval_pt(ref_rt_q, mid, ref_e_deliv):
                lo_i = mid
            else:
                hi_i = mid
        d_max = lo_i

    # 2. Max delivery routing qubits per T at (ref_d_deliv, ref_e_deliv) — integer binary search
    q_max: Optional[int] = None
    if eval_pt(0, ref_d_deliv, ref_e_deliv):
        lo_i, hi_i = 0, 1
        while hi_i < 500000 and eval_pt(hi_i, ref_d_deliv, ref_e_deliv):
            lo_i = hi_i
            hi_i *= 2
        while lo_i + 1 < hi_i:
            mid = (lo_i + hi_i) // 2
            if eval_pt(mid, ref_d_deliv, ref_e_deliv):
                lo_i = mid
            else:
                hi_i = mid
        q_max = lo_i

    # 3. Max delivery error per T at (ref_rt_q, ref_d_deliv) — exact rational bisection
    e_max: Optional[Fraction] = None
    if eval_pt(ref_rt_q, ref_d_deliv, Fraction(0, 1)):
        a_f, b_f = Fraction(0, 1), Fraction(1, 5)
        if eval_pt(ref_rt_q, ref_d_deliv, b_f):
            e_max = b_f
        else:
            for _ in range(56):
                mid = (a_f + b_f) * half
                if eval_pt(ref_rt_q, ref_d_deliv, mid):
                    a_f = mid
                else:
                    b_f = mid
            e_max = a_f

    # Also compute pure error ceiling at zero ticks/qubits (ideal link error limit)
    e_max_zero_ovh: Optional[Fraction] = None
    if eval_pt(0, 0, Fraction(0, 1)):
        a_f, b_f = Fraction(0, 1), Fraction(1, 5)
        if eval_pt(0, 0, b_f):
            e_max_zero_ovh = b_f
        else:
            for _ in range(56):
                mid = (a_f + b_f) * half
                if eval_pt(0, 0, mid):
                    a_f = mid
                else:
                    b_f = mid
            e_max_zero_ovh = a_f

    return {
        "max_duration_ticks_per_T": d_max,
        "max_routing_qubits_per_T": q_max,
        "max_error_per_T_at_ref_qt": e_max,
        "max_error_per_T_at_zero_ovh": e_max_zero_ovh,
    }


# ---------------------------------------------------------------------------
# T8: Census re-pricing with card overrides, gadget budget grids & baselines
# ---------------------------------------------------------------------------

def _load_factory_json_strict(path: Path) -> Any:
    import gzip
    def _reject_float(tok: str) -> Any:
        raise ValueError(f"IEEE-754 float forbidden in factory input: {tok!r}")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh_in:
        return json.load(fh_in, parse_float=_reject_float, parse_constant=_reject_float)


def load_factory_record(entry: Dict[str, Any], comp_root: Path, msd_root: Path) -> Dict[str, Any]:
    """Load a factory JSON record referenced by an FH1 census entry."""
    if entry["source_kind"] == "standalone":
        doc = _load_factory_json_strict(msd_root.joinpath(entry["source_ref"]))
        facs = doc["factories"] if "factories" in doc else [doc]
        return facs[-1]
    dag_rel, fid = entry["source_ref"].split("::", 1)
    dag = _load_factory_json_strict(comp_root.joinpath(dag_rel))
    by_id = {f["id"]: f for f in dag["factories"]}
    return by_id[fid]


def _price_surface_baseline_qt(
    hg: Dict[str, Any],
    surf_assignment: Dict[str, int],
    baseline_prims: Dict[str, Dict[str, Any]],
    surf_ibox: Dict[str, Any],
    pa_d: Fraction,
    eps_d: Fraction,
) -> Optional[Fraction]:
    res = compile_and_price_hosted_factory(
        hg,
        surf_assignment,
        k=1,
        fp_mem=int(baseline_prims["MEM"]["footprint_qubits"]),
        d_mem=int(baseline_prims["MEM"]["duration_ticks"]),
        d_io=int(baseline_prims["IO"]["duration_ticks"]),
        d_ppm_in=int(baseline_prims["PPM_IN"]["duration_ticks"]),
        d_ppm_x=int(baseline_prims["PPM_X"]["duration_ticks"]),
        e_mem=_to_frac(baseline_prims["MEM"]["error_upper"], "baseline.MEM.error_upper"),
        e_io=_to_frac(baseline_prims["IO"]["error_upper"], "baseline.IO.error_upper"),
        e_ppm_in=_to_frac(baseline_prims["PPM_IN"]["error_upper"], "baseline.PPM_IN.error_upper"),
        e_ppm_x=_to_frac(baseline_prims["PPM_X"]["error_upper"], "baseline.PPM_X.error_upper"),
        concurrency_c=1,
        max_blocks_m=None,
        extra_q_per_c=0,
        routing_tile_q=int(baseline_prims["PPM_X"].get("routing_tile_qubits", 0)),
        inj_box=surf_ibox,
        is_surface_k1_control=True,
        p_acc_distill=pa_d,
        eps_distill=eps_d,
        error_formula="claim03r_inline",
    )
    return res["qt_per_state"]


def evaluate_gadget_budget_grid(
    hg: Dict[str, Any],
    assign: Dict[str, int],
    *,
    k_val: int,
    fp_mem: int,
    d_mem: int,
    d_io: int,
    e_mem: Fraction,
    e_io: Fraction,
    routing_tile_q: int,
    ibox: Dict[str, Any],
    pa_d: Fraction,
    eps_d: Fraction,
    surf_qt: Optional[Fraction],
    eff_meas_target: Fraction,
    footprints: Sequence[int],
    durations: Sequence[int],
    concurrency_c: int = 1,
    max_blocks_m: Optional[int] = 2,
    target_ratio: Fraction = Fraction(1, 1),
) -> Dict[str, Dict[str, Any]]:
    """Evaluate exact break-even measurement error across a `(footprint, duration)` grid."""
    grid: Dict[str, Dict[str, Any]] = {}
    for fp_g in footprints:
        eq_c = max(0, int(fp_g) - int(fp_mem))
        for d_ppm in durations:
            res0 = compile_and_price_hosted_factory(
                hg,
                assign,
                k=k_val,
                fp_mem=fp_mem,
                d_mem=d_mem,
                d_io=d_io,
                d_ppm_in=int(d_ppm),
                d_ppm_x=int(d_ppm),
                e_mem=e_mem,
                e_io=e_io,
                e_ppm_in=Fraction(0, 1),
                e_ppm_x=Fraction(0, 1),
                concurrency_c=concurrency_c,
                max_blocks_m=max_blocks_m,
                extra_q_per_c=eq_c,
                routing_tile_q=routing_tile_q,
                inj_box=ibox,
                allow_multi_block_decomp=True,
                p_acc_distill=pa_d,
                eps_distill=eps_d,
                error_formula="claim03r_inline",
            )
            r0 = None if (res0["qt_per_state"] is None or surf_qt is None or surf_qt <= 0) else _frac_div(res0["qt_per_state"], surf_qt)
            n_ppm_tot = int(res0["counts"].get("PPM_IN", 0)) + int(res0["counts"].get("PPM_X", 0))
            e_star = None
            if surf_qt is not None and surf_qt > 0:
                e_star = solve_breakeven_ppm_error(
                    w_peak_phys=res0["w_peak_phys"],
                    t_run_phys=res0["t_run_phys"],
                    m_f=hg["m_F"],
                    n_ppm_total=n_ppm_tot,
                    delta_non_ppm=res0["delta_non_ppm"],
                    p_acc_distill=pa_d,
                    eps_distill=eps_d,
                    surface_qt_per_state=surf_qt,
                    target_ratio=target_ratio,
                    target_eps=eff_meas_target,
                )
            ckey = f"q{int(fp_g)}_t{int(d_ppm)}"
            grid[ckey] = {
                "footprint_qubits": int(fp_g),
                "duration_ticks": int(d_ppm),
                "zero_err_ratio": dec_str(r0, 6, ROUND_CEILING) if r0 is not None else None,
                "wins_zero_err": bool(r0 is not None and r0 <= target_ratio),
                "breakeven_e_ppm": sci_str(e_star, 6, ROUND_FLOOR) if e_star is not None else None,
                "n_ppm_total": n_ppm_tot,
                "eps_out_zero_ppm": sci_str(res0["eps_out"], 8, ROUND_CEILING),
            }
    return grid


def reprice_factory_row_with_overrides(
    entry: Dict[str, Any],
    pack_row: Dict[str, Any],
    distill_row: Dict[str, Any],
    hosts_doc: Dict[str, Any],
    *,
    host_key: str = "pp576",
    host_override: Optional[Dict[str, Dict[str, Any]]] = None,
    baseline_card_id: str = "surface_d19",
    baseline_override: Optional[Dict[str, Dict[str, Any]]] = None,
    baseline_inj_box: Optional[Dict[str, Any]] = None,
    measurement_status: str = "HYPOTHETICAL_MEASUREMENT_PRIMITIVE",
    comp_root: Path,
    msd_root: Path,
    run_f4_grid: bool = True,
    budget_grid_footprints: Optional[Sequence[int]] = None,
    budget_grid_durations: Optional[Sequence[int]] = None,
    target_eps_meas: Optional[Fraction] = None,
) -> Dict[str, Any]:
    """Re-price one FH1 factory row with card overrides, optional baseline card, and budget grid."""
    fac = load_factory_record(entry, comp_root, msd_root)
    hg = extract_factory_hypergraph(fac, expected_protocol_digest=entry["protocol_digest"])
    hosts = hosts_doc["hosts"]
    inj_boxes = hosts_doc["inj_boxes"]
    base_pr = json.loads(json.dumps(hosts["surface_d19"]["primitives"]))
    if baseline_override:
        for pk, pv in baseline_override.items():
            if pk not in base_pr:
                base_pr[pk] = dict(pv)
            else:
                base_pr[pk].update(pv)
    host_pr = json.loads(json.dumps(hosts[host_key]["primitives"]))
    if host_override:
        for pk, pv in host_override.items():
            host_pr[pk].update(pv)

    eff_target_tight = (
        Fraction(Decimal("0.00011891519745541695394263419712101309601031129631435863728262630842311317286224512"))
        if target_eps_meas is None
        else _to_frac(target_eps_meas, "target_eps_meas")
    )
    eff_target_loose = Fraction(1, 1000)
    ratio_10 = Fraction(1, 1)

    def _get_distill(p_str: str) -> Tuple[Fraction, Fraction]:
        d = distill_row["by_p_in"][p_str]
        if not d.get("ok"):
            return Fraction(0, 1), Fraction(1, 1)
        return _to_frac(d["p_acc"], "distill.p_acc"), _to_frac(d["P_block"], "distill.P_block")

    assign = pack_row["hosts"][host_key]["best_assignment"]
    surf_assign = pack_row["hosts"]["surface_d19"]["best_assignment"]
    k_val = int(hosts[host_key]["k"])
    fp_mem = int(host_pr["MEM"]["footprint_qubits"])
    d_mem = int(host_pr["MEM"]["duration_ticks"])
    d_io = int(host_pr["IO"]["duration_ticks"])
    e_mem = _to_frac(host_pr["MEM"]["error_upper"], "MEM.error_upper")
    e_io = _to_frac(host_pr["IO"]["error_upper"], "IO.error_upper")
    d_pin = int(host_pr["PPM_IN"]["duration_ticks"])
    e_pin = _to_frac(host_pr["PPM_IN"]["error_upper"], "PPM_IN.error_upper")
    eq_pin = int(host_pr["PPM_IN"]["footprint_qubits"]) - fp_mem
    d_px = int(host_pr["PPM_X"]["duration_ticks"])
    e_px = _to_frac(host_pr["PPM_X"]["error_upper"], "PPM_X.error_upper")
    rt_q = int(host_pr["PPM_X"]["routing_tile_qubits"])

    out_by_box: Dict[str, Any] = {}
    for bkey, eps_key, ibox_name, p_acc_m in (
        ("fast_box", "0.002", "gateK_min_f50_t12_e2e-3", "0.95"),
        ("moderate_box", "0.005", "moderate_f150_t40_e5e-3", "0.90"),
    ):
        ibox = inj_boxes[ibox_name]
        if baseline_inj_box is not None:
            s_ibox = dict(baseline_inj_box)
        else:
            s_ibox = {**inj_boxes["surface_d19_inj"], "error_upper": eps_key, "p_acc_lo": p_acc_m}
            if baseline_override and "INJ" in baseline_override:
                s_ibox["footprint_qubits"] = int(baseline_override["INJ"]["footprint_qubits"])
                if "duration_ticks" in baseline_override["INJ"]:
                    s_ibox["duration_ticks"] = int(baseline_override["INJ"]["duration_ticks"])
        pa_d, eps_d = _get_distill(eps_key)
        surf_qt = _price_surface_baseline_qt(hg, surf_assign, base_pr, s_ibox, pa_d, eps_d)
        eff_meas_target = eff_target_tight if eps_d <= eff_target_tight else eff_target_loose

        res_f3 = compile_and_price_hosted_factory(
            hg, assign, k=k_val, fp_mem=fp_mem, d_mem=d_mem, d_io=d_io,
            d_ppm_in=d_pin, d_ppm_x=d_px, e_mem=e_mem, e_io=e_io,
            e_ppm_in=e_pin, e_ppm_x=e_px, concurrency_c=1, max_blocks_m=2,
            extra_q_per_c=eq_pin, routing_tile_q=rt_q, inj_box=ibox,
            allow_multi_block_decomp=True, p_acc_distill=pa_d, eps_distill=eps_d,
            error_formula="claim03r_inline",
        )
        r_base = None if (res_f3["qt_per_state"] is None or surf_qt is None or surf_qt <= 0) else _frac_div(res_f3["qt_per_state"], surf_qt)
        eps_ok = _to_frac(res_f3["eps_out"], "res_f3.eps_out") <= eff_meas_target
        f3_r_str = dec_str(r_base, 6, ROUND_CEILING) if r_base is not None else None
        f3_eps_str = sci_str(res_f3["eps_out"], 8, ROUND_CEILING)
        f3_r_legal_for_verdict = (Fraction(Decimal(f3_r_str)) if (f3_r_str is not None and eps_ok) else None)

        box_rec: Dict[str, Any] = {
            "f3_ratio_d19_matched": f3_r_str,
            "f3_eps_out": f3_eps_str,
            "f3_meets_eff_meas_target": bool(eps_ok),
            "f3_wins_legal_vol_and_err": bool(r_base is not None and r_base <= ratio_10 and eps_ok),
            "baseline_card_id": baseline_card_id,
            "surf_qt_per_state": sci_str(surf_qt, 8, ROUND_CEILING) if surf_qt is not None else None,
        }
        if run_f4_grid:
            best_zero_err_ratio: Optional[Fraction] = None
            best_e_star_10_meas: Optional[Fraction] = None
            best_e_op_unif_10_meas: Optional[Fraction] = None
            n_win_zero = 0
            for c_val in (1, 2, 4, 8, 12):
                for m_val in (2, 4, 8, None):
                    for eq_c in (0, 63, 124):
                        for d_ppm in (146, 182, 254):
                            res0 = compile_and_price_hosted_factory(
                                hg, assign, k=k_val, fp_mem=fp_mem, d_mem=d_mem, d_io=d_io,
                                d_ppm_in=d_ppm, d_ppm_x=d_ppm, e_mem=e_mem, e_io=e_io,
                                e_ppm_in=Fraction(0, 1), e_ppm_x=Fraction(0, 1),
                                concurrency_c=c_val, max_blocks_m=m_val,
                                extra_q_per_c=eq_c, routing_tile_q=rt_q, inj_box=ibox,
                                allow_multi_block_decomp=True, p_acc_distill=pa_d, eps_distill=eps_d,
                                error_formula="claim03r_inline",
                            )
                            r0_d = None if (res0["qt_per_state"] is None or surf_qt is None or surf_qt <= 0) else _frac_div(res0["qt_per_state"], surf_qt)
                            n_ppm_tot = int(res0["counts"].get("PPM_IN", 0)) + int(res0["counts"].get("PPM_X", 0))
                            d_non = res0["delta_non_ppm"]
                            if r0_d is not None:
                                if best_zero_err_ratio is None or r0_d < best_zero_err_ratio:
                                    best_zero_err_ratio = r0_d
                                if r0_d <= ratio_10:
                                    n_win_zero += 1
                            if surf_qt is not None and surf_qt > 0:
                                e10_m = solve_breakeven_ppm_error(
                                    w_peak_phys=res0["w_peak_phys"], t_run_phys=res0["t_run_phys"], m_f=hg["m_F"],
                                    n_ppm_total=n_ppm_tot, delta_non_ppm=d_non, p_acc_distill=pa_d, eps_distill=eps_d,
                                    surface_qt_per_state=surf_qt, target_ratio=ratio_10, target_eps=eff_meas_target,
                                )
                                if e10_m is not None and (best_e_star_10_meas is None or e10_m > best_e_star_10_meas):
                                    best_e_star_10_meas = e10_m
                                n_ops_all = int(res0["counts"].get("MEM", 0)) + int(res0["counts"].get("IO", 0)) + n_ppm_tot
                                d_inj_only = d_non - (
                                    Fraction(int(res0["counts"].get("MEM", 0)), 1) * e_mem
                                    + Fraction(int(res0["counts"].get("IO", 0)), 1) * e_io
                                )
                                e_unif_m = solve_breakeven_ppm_error(
                                    w_peak_phys=res0["w_peak_phys"], t_run_phys=res0["t_run_phys"], m_f=hg["m_F"],
                                    n_ppm_total=n_ops_all, delta_non_ppm=d_inj_only, p_acc_distill=pa_d, eps_distill=eps_d,
                                    surface_qt_per_state=surf_qt, target_ratio=ratio_10, target_eps=eff_meas_target,
                                )
                                if e_unif_m is not None and (best_e_op_unif_10_meas is None or e_unif_m > best_e_op_unif_10_meas):
                                    best_e_op_unif_10_meas = e_unif_m
            verdict_meas = classify_verdict(
                f3_legal=True,
                f3_ratio_d19=f3_r_legal_for_verdict,
                f4_best_zero_err_ratio_d19=best_zero_err_ratio,
                f4_best_breakeven_err=best_e_star_10_meas,
            )
            box_rec.update({
                "f4_n_win_zero_err": n_win_zero,
                "f4_wins_zero_err_any": bool(n_win_zero > 0),
                "f4_best_zero_err_ratio_d19": dec_str(best_zero_err_ratio, 6, ROUND_CEILING) if best_zero_err_ratio is not None else None,
                "f4_best_e_star_10_meas": sci_str(best_e_star_10_meas, 6, ROUND_FLOOR) if best_e_star_10_meas is not None else None,
                "f4_best_e_op_uniform_10_meas": sci_str(best_e_op_unif_10_meas, 6, ROUND_FLOOR) if best_e_op_unif_10_meas is not None else None,
                "verdict_measured": verdict_meas,
            })
        if budget_grid_footprints and budget_grid_durations:
            box_rec["budget_grid"] = evaluate_gadget_budget_grid(
                hg, assign, k_val=k_val, fp_mem=fp_mem, d_mem=d_mem, d_io=d_io,
                e_mem=e_mem, e_io=e_io, routing_tile_q=rt_q, ibox=ibox,
                pa_d=pa_d, eps_d=eps_d, surf_qt=surf_qt, eff_meas_target=eff_meas_target,
                footprints=budget_grid_footprints, durations=budget_grid_durations,
                concurrency_c=1, max_blocks_m=2, target_ratio=ratio_10,
            )
        out_by_box[bkey] = box_rec

    return {
        "fh1_id": entry["fh1_id"],
        "canonical_name": entry["canonical_name"],
        "W_peak": int(hg["W_peak"]),
        "n_raw_t": int(hg["n_raw_t"]),
        "measurement_status": measurement_status,
        "baseline_card_id": baseline_card_id,
        "boxes": out_by_box,
    }


def _reprice_worker(task: Tuple[Any, ...]) -> Dict[str, Any]:
    (
        entry, pack_row, distill_row, hosts_doc, host_key, host_override,
        baseline_card_id, baseline_override, baseline_inj_box, measurement_status,
        comp_root_s, msd_root_s, run_f4_grid, bg_fps, bg_durs,
    ) = task
    return reprice_factory_row_with_overrides(
        entry, pack_row, distill_row, hosts_doc,
        host_key=host_key, host_override=host_override,
        baseline_card_id=baseline_card_id, baseline_override=baseline_override,
        baseline_inj_box=baseline_inj_box, measurement_status=measurement_status,
        comp_root=Path(comp_root_s), msd_root=Path(msd_root_s),
        run_f4_grid=run_f4_grid,
        budget_grid_footprints=bg_fps,
        budget_grid_durations=bg_durs,
    )


def reprice_census_with_overrides(
    label: str,
    entries: Sequence[Dict[str, Any]],
    pack_by_id: Dict[str, Dict[str, Any]],
    distill_by_id: Dict[str, Dict[str, Any]],
    hosts_doc: Dict[str, Any],
    *,
    host_key: str = "pp576",
    host_override: Optional[Dict[str, Dict[str, Any]]] = None,
    baseline_card_id: str = "surface_d19",
    baseline_override: Optional[Dict[str, Dict[str, Any]]] = None,
    baseline_inj_box: Optional[Dict[str, Any]] = None,
    measurement_status: str = "HYPOTHETICAL_MEASUREMENT_PRIMITIVE",
    comp_root: str | Path,
    msd_root: str | Path,
    run_f4_grid: bool = True,
    budget_grid_footprints: Optional[Sequence[int]] = None,
    budget_grid_durations: Optional[Sequence[int]] = None,
    workers: int = 4,
) -> Dict[str, Any]:
    """Re-price an FH1 census list under overrides, baseline cards, and optional budget grid."""
    from collections import Counter
    from concurrent.futures import ProcessPoolExecutor
    import time

    t0 = time.monotonic()
    tasks = [
        (
            e, pack_by_id[e["fh1_id"]], distill_by_id[e["fh1_id"]], hosts_doc,
            host_key, host_override, baseline_card_id, baseline_override,
            baseline_inj_box, measurement_status, str(comp_root), str(msd_root),
            run_f4_grid, list(budget_grid_footprints) if budget_grid_footprints else None,
            list(budget_grid_durations) if budget_grid_durations else None,
        )
        for e in entries
    ]
    rows: List[Dict[str, Any]] = []
    if workers <= 1:
        for t in tasks:
            rows.append(_reprice_worker(t))
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for r in ex.map(_reprice_worker, tasks):
                rows.append(r)
    rows.sort(key=lambda x: x["fh1_id"])

    summary: Dict[str, Any] = {
        "n_factories": len(rows),
        "baseline_card_id": baseline_card_id,
    }
    for bk in ("fast_box", "moderate_box"):
        b_sum: Dict[str, Any] = {
            "n_win_legal": sum(1 for r in rows if r["boxes"][bk]["f3_wins_legal_vol_and_err"]),
        }
        if run_f4_grid:
            vc = Counter(r["boxes"][bk]["verdict_measured"] for r in rows)
            b_sum["verdicts"] = dict(sorted(vc.items()))
            b_sum["n_f4_zero_err_wins"] = sum(1 for r in rows if r["boxes"][bk]["f4_wins_zero_err_any"])
            if bk == "fast_box":
                b_sum["n_e_op_ge_5e7"] = sum(
                    1 for r in rows
                    if r["boxes"][bk]["f4_best_e_op_uniform_10_meas"]
                    and Decimal(r["boxes"][bk]["f4_best_e_op_uniform_10_meas"]) >= Decimal("5e-7")
                )
                b_sum["n_e_op_ge_1e7"] = sum(
                    1 for r in rows
                    if r["boxes"][bk]["f4_best_e_op_uniform_10_meas"]
                    and Decimal(r["boxes"][bk]["f4_best_e_op_uniform_10_meas"]) >= Decimal("1e-7")
                )
        if budget_grid_footprints and budget_grid_durations:
            bg_sum: Dict[str, Dict[str, Any]] = {}
            for fp_g in budget_grid_footprints:
                for d_ppm in budget_grid_durations:
                    ckey = f"q{int(fp_g)}_t{int(d_ppm)}"
                    wins = [
                        Decimal(r["boxes"][bk]["budget_grid"][ckey]["breakeven_e_ppm"])
                        for r in rows
                        if r["boxes"][bk]["budget_grid"][ckey]["wins_zero_err"]
                        and r["boxes"][bk]["budget_grid"][ckey]["breakeven_e_ppm"] is not None
                    ]
                    wins_sorted = sorted(wins)
                    bg_sum[ckey] = {
                        "footprint_qubits": int(fp_g),
                        "duration_ticks": int(d_ppm),
                        "n_win_zero_err": sum(
                            1 for r in rows if r["boxes"][bk]["budget_grid"][ckey]["wins_zero_err"]
                        ),
                        "n_with_breakeven": len(wins_sorted),
                        "breakeven_min": format(wins_sorted[0], "E") if wins_sorted else None,
                        "breakeven_q1": format(wins_sorted[len(wins_sorted) // 4], "E") if wins_sorted else None,
                        "breakeven_median": format(wins_sorted[len(wins_sorted) // 2], "E") if wins_sorted else None,
                        "breakeven_max": format(wins_sorted[-1], "E") if wins_sorted else None,
                    }
            b_sum["budget_grid_summary"] = bg_sum
        summary[bk] = b_sum

    out = {
        "label": label,
        "measurement_status": measurement_status,
        "baseline_card_id": baseline_card_id,
        "host_key": host_key,
        "host_override": host_override,
        "elapsed_ms": int((time.monotonic() - t0) * 1000),
        "summary": summary,
        "rows": rows,
    }
    assert_no_floats(out)
    return out


def required_factory_box(*, ceiling_qt: Fraction, target_error: Fraction,
                         qubits: int, ticks: int, outputs: int, p_distill: Fraction,
                         eps_distill: Fraction, other_error: Fraction, measurements: int,
                         raw_inputs: int, retries: int, injection_acceptance: Fraction) -> Dict[str, Any]:
    '''Intersect the time and error constraints for a fixed candidate schedule.

    The measurement bound applies uniformly to the specified measurement calls.
    Other error includes memory, IO, delivery and non-swept Clifford terms.
    Return a negative margin for an infeasible corner, never clip it to zero.
    '''
    if any(type(x) is not int or x < 1 for x in (qubits, ticks, outputs, retries)):
        raise ValueError("invalid schedule dimensions")
    if any(type(x) is not int or x < 0 for x in (measurements, raw_inputs)):
        raise ValueError("invalid operation count")
    if any(not isinstance(x, Fraction) or not 0 <= x <= 1 for x in
           (p_distill, eps_distill, other_error, injection_acceptance, target_error)):
        raise ValueError("invalid exact probability")
    if not isinstance(ceiling_qt, Fraction) or ceiling_qt <= 0 or not p_distill or not injection_acceptance:
        raise ValueError("invalid price or acceptance")
    exhaustion = raw_inputs * (1 - injection_acceptance) ** retries
    fixed = other_error + exhaustion
    acceptance_needed = _frac_div(Fraction(qubits * ticks, outputs), ceiling_qt)
    by_time = p_distill - acceptance_needed - fixed
    by_error = (target_error - eps_distill) * p_distill - fixed
    margin = min(by_time, by_error)
    return dict(feasible_at_zero_measurement_error=margin >= 0,
                exhaustion=exhaustion, min_acceptance=acceptance_needed,
                margin_time=by_time, margin_error=by_error,
                max_measurement_error=min(Fraction(1), _frac_div(margin, Fraction(measurements)))
                if measurements else None,
                max_ticks_at_zero_measurement_error=(ceiling_qt * outputs * (p_distill - fixed)) // qubits)
