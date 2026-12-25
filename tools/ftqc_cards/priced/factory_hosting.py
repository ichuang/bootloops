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
) -> Dict[str, Any]:
    """Compile a packed factory onto host blocks and compute exact zero-float physical costs.

    Parameters
    ----------
    max_blocks_m:
        Maximum blocks a single `PPM_X` may span directly (`2` under Season 0 high-rate rules;
        `None` for unlimited in F4 or `surface` `k = 1` control).
    is_surface_k1_control:
        When True (`k = 1` surface host), enforces exact parity with the competition referee's
        `verifier/factory_costs.py` (`recompute_factory_physical_costs`, Control P1).
    allow_multi_block_decomp:
        When False and any PPM spans `> max_blocks_m` blocks, raises `ValueError` (Control P3).
    """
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
            # Each block receiving r_b raw T states is busy for r_b * t_inj ticks;
            # distinct blocks inject in parallel using 1 injection channel (f_inj) per active block.
            max_inj_ticks = max(raw_t_by_blk.values()) * t_inj
            n_inj_ch = len(raw_t_by_blk)
            if n_inj_ch * f_inj > peak_extra_q:
                peak_extra_q = n_inj_ch * f_inj
            t0 = total_ticks
            for b, cnt_b in raw_t_by_blk.items():
                block_busy_intervals[b].append((t0, t0 + cnt_b * t_inj))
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
