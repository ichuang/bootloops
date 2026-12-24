"""Zero-float exact-rational mixed-fleet DAG optimizer & buffer tightener (`P0`-compliant).

Optimizes combinations of existing `contrib/`/`track1/`/`track2/` factories,
`RM(2,9)`/`eBCH` symmetry-certified factories, and heterogeneous multi-state bundles
under the Unified L-PPM model (`eps_routed <= 1e-13`, `ceil(req / m_F)` anti-dilution,
and exact `V_buffer` deadline alignment).

Pure Python stdlib; zero IEEE-754 float literals or `ast.Div` (`/`).
"""
from __future__ import annotations

from collections import defaultdict
import copy
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .exact_math import DECIMAL_PREC


TARGET_EPS_1E13 = Decimal("1e-13")
P_RAW_1E3 = Decimal("0.001")


def exact_error_sum_80d(block_errs: Sequence[Decimal], raw_comp_err: Decimal) -> Decimal:
    """Match `verifier/core/dag_cost_audit.py::_error_sum` bit-for-bit with guard digits."""
    terms = sorted([raw_comp_err, *block_errs])
    with localcontext() as ctx:
        ctx.rounding = ROUND_CEILING
        ctx.prec = DECIMAL_PREC + len(str(len(terms))) + 8
        total = sum(terms, Decimal(0))
        ctx.prec = DECIMAL_PREC
        return +total


def schedule_vrun_exact(fac: Dict[str, Any]) -> Tuple[int, int, int]:
    """Return exact `(V_run, T_run, W_peak)` of a factory schedule matching `custom_audit`."""
    sch = fac.get("schedule", fac)
    t_run = int(sch["T_run"])
    cyc_map: Dict[int, Dict[str, Any]] = {int(c["t"]): c for c in sch.get("cycles", [])}
    live: set[str] = set()
    v_run = 0
    w_peak = 0
    for t in range(1, t_run + 1):
        c = cyc_map.get(t, {})
        for op in c.get("alloc", []):
            if "q" in op:
                live.add(str(op["q"]))
            for q in op.get("qubits", []):
                live.add(str(q))
        w = len(live)
        v_run += w
        if w > w_peak:
            w_peak = w
        for op in c.get("meas", []):
            if "q" in op:
                live.discard(str(op["q"]))
        for op in c.get("dealloc", []):
            if "q" in op:
                live.discard(str(op["q"]))
    return v_run, t_run, w_peak


def extract_compute_demands(
    comp: Dict[str, Any],
) -> Tuple[Dict[str, List[Tuple[int, List[Dict[str, Any]]]]], int]:
    """Extract grouped `MAGIC_IN` state demands `{state_type: [(t_use, ops), ...]}` and `raw_t_count`."""
    by_bs: Dict[Tuple[str, int], List[Tuple[int, Dict[str, Any]]]] = defaultdict(list)
    raw_t = 0
    for cyc in comp.get("cycles", []):
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
            kind = op.get("op")
            if kind == "RAW_T":
                raw_t += 1
            elif kind == "MAGIC_IN":
                bid = str(op.get("batch_id"))
                si = int(op.get("state_idx", 0))
                by_bs[(bid, si)].append((tc, op))
    demands: Dict[str, List[Tuple[int, List[Dict[str, Any]]]]] = defaultdict(list)
    for (_bid, _si), evs in by_bs.items():
        t_use = min(tc for tc, _ in evs)
        stype = str(evs[0][1].get("state_type", "?"))
        demands[stype].append((t_use, [op for _, op in evs]))
    for stype in demands:
        demands[stype].sort(key=lambda item: item[0])
    return dict(demands), raw_t


def small_r0_doping_pareto(
    n_in: int,
    v_run: int,
    m_out: int,
    l1_feeders: Sequence[Dict[str, Any]],
    *,
    max_states_budget: Optional[Decimal] = None,
) -> List[Dict[str, Any]]:
    """Exact Pareto curve for an r=0 `small_r_upper_bound` factory fed by a mix of L1 feeders.

    Each entry of `l1_feeders` is `{"id": str, "q_state": Decimal_str, "unit_cost": Decimal_str}`.
    With `r == 0`, `p_acc == 1` and `P_block_upper = 1 - prod_j (1 - q_j)`, so monotone
    greedy marginal swaps yield the exact convex Pareto trade-off frontier.
    """
    if n_in < 1 or m_out < 1 or not l1_feeders:
        raise ValueError("n_in, m_out must be >= 1 and l1_feeders non-empty")
    parsed = [
        {
            "id": str(f["id"]),
            "q": Decimal(str(f["q_state"])),
            "cost": Decimal(str(f["unit_cost"])),
        }
        for f in l1_feeders
    ]
    parsed.sort(key=lambda x: (x["q"], x["cost"]))
    pareto_f: List[Dict[str, Any]] = []
    min_cost: Optional[Decimal] = None
    for f in parsed:
        if min_cost is None or f["cost"] < min_cost:
            pareto_f.append(f)
            min_cost = f["cost"]

    with localcontext() as ctx:
        ctx.prec = DECIMAL_PREC + 12
        counts = [0] * len(pareto_f)
        counts[0] = n_in
        out: List[Dict[str, Any]] = []

        def _record(cur_counts: Sequence[int]) -> Optional[Dict[str, Any]]:
            p_zero = Decimal(1)
            in_cost = Decimal(0)
            for idx, c in enumerate(cur_counts):
                if c:
                    q_i = pareto_f[idx]["q"]
                    p_zero *= (Decimal(1) - q_i) ** c
                    in_cost += Decimal(c) * pareto_f[idx]["cost"]
            p_blk = Decimal(1) - p_zero
            if max_states_budget is not None and p_blk > max_states_budget:
                return None
            ctx.prec = DECIMAL_PREC
            ctx.rounding = ROUND_CEILING
            p_blk_r = +p_blk
            tot_batch = +(Decimal(v_run) + in_cost)
            per_state = +ctx.divide(tot_batch, Decimal(m_out))
            ctx.prec = DECIMAL_PREC + 12
            return {
                "counts": {pareto_f[i]["id"]: c for i, c in enumerate(cur_counts) if c},
                "V_run": v_run,
                "m_F": m_out,
                "E_V_batch": str(tot_batch),
                "E_V_per_state": str(per_state),
                "P_block": str(p_blk_r),
            }

        rec0 = _record(counts)
        if rec0 is not None:
            out.append(rec0)

        while sum(counts[:-1]) > 0:
            best_idx = -1
            best_ratio: Optional[Decimal] = None
            for idx in range(len(pareto_f) - 1):
                if counts[idx] == 0:
                    continue
                dc = pareto_f[idx]["cost"] - pareto_f[idx + 1]["cost"]
                dq = pareto_f[idx + 1]["q"] - pareto_f[idx]["q"]
                ratio = Decimal("1e99") if dc <= 0 else ctx.divide(dq, dc)
                if best_ratio is None or ratio < best_ratio:
                    best_ratio = ratio
                    best_idx = idx
            if best_idx < 0:
                break
            counts[best_idx] -= 1
            counts[best_idx + 1] += 1
            rec = _record(counts)
            if rec is None:
                break
            out.append(rec)
    return out


def optimize_mixed_fleet_exact(
    demands_by_type: Dict[str, int],
    options: Sequence[Dict[str, Any]],
    eps_budget_str: str = "1e-13",
) -> Dict[str, Any]:
    """Exact DP + branch-and-bound solver for single-type & heterogeneous mixed fleets."""
    eps_cap = Decimal(str(eps_budget_str))
    req_types = sorted(st for st, cnt in demands_by_type.items() if cnt > 0)
    if not req_types:
        return {"feasible": True, "allocation": [], "total_E_V": "0", "total_eps": "0"}

    valid_opts: List[Dict[str, Any]] = []
    for op in options:
        yb = {k: int(v) for k, v in op["yield_by_type"].items() if k in demands_by_type and int(v) > 0}
        if not yb:
            continue
        p_blk = Decimal(str(op["P_block"]))
        if p_blk > eps_cap:
            continue
        tot_useful = sum(yb.values())
        ev = Decimal(str(op["E_V_batch"]))
        with localcontext() as ctx:
            ctx.prec = DECIMAL_PREC
            unit_eff = ctx.divide(ev, Decimal(tot_useful))
        valid_opts.append({
            "id": str(op["id"]),
            "yield": yb,
            "ev": ev,
            "p_blk": p_blk,
            "unit_eff": unit_eff,
            "meta": op.get("meta"),
        })

    coupled_opts = [op for op in valid_opts if len(op["yield"]) > 1]
    if not coupled_opts:
        per_type_frontiers: Dict[str, List[Tuple[Decimal, Decimal, Dict[str, int]]]] = {}
        for st in req_types:
            req = int(demands_by_type[st])
            st_ops = [op for op in valid_opts if st in op["yield"]]
            if not st_ops:
                return {"feasible": False, "reason": f"No valid factory produces {st}"}
            pareto_ops: List[Dict[str, Any]] = []
            with localcontext() as ctx:
                ctx.prec = DECIMAL_PREC
                st_rates = []
                for op in st_ops:
                    st_y = Decimal(op["yield"][st])
                    st_rates.append((ctx.divide(op["p_blk"], st_y), ctx.divide(op["ev"], st_y), op))
                st_rates.sort(key=lambda t: (t[0], t[1]))
                min_ev_per_st: Optional[Decimal] = None
                for _pb, rate, op in st_rates:
                    if min_ev_per_st is None or rate < min_ev_per_st:
                        pareto_ops.append(op)
                        min_ev_per_st = rate
                    elif len(pareto_ops) < 8 and op["yield"][st] < pareto_ops[-1]["yield"][st]:
                        pareto_ops.append(op)
            if len(pareto_ops) > 6:
                keep = [pareto_ops[0], pareto_ops[-1]] + sorted(pareto_ops[1:-1], key=lambda x: x["ev"])[:4]
                seen_ids: set[str] = set()
                pareto_ops = [x for x in keep if not (x["id"] in seen_ids or seen_ids.add(x["id"]))]

            if len(pareto_ops) == 1:
                op0 = pareto_ops[0]
                m0 = op0["yield"][st]
                nb = (req + m0 - 1) // m0
                tot_c = op0["ev"] * Decimal(nb)
                tot_e = op0["p_blk"] * Decimal(nb)
                if tot_e > eps_cap:
                    return {"feasible": False, "reason": f"Min-error option for {st} exceeds eps_cap"}
                per_type_frontiers[st] = [(tot_c, tot_e, {op0["id"]: nb})]
                continue

            cand_mixes: List[Tuple[Decimal, Decimal, Dict[str, int]]] = []
            op_cheap = pareto_ops[-1]
            op_safe = pareto_ops[0]
            m_ch = op_cheap["yield"][st]
            m_sf = op_safe["yield"][st]

            if req <= 60 and len(pareto_ops) <= 4:
                dp: Dict[int, List[Tuple[Decimal, Decimal, Dict[str, int]]]] = {0: [(Decimal(0), Decimal(0), {})]}
                for op in pareto_ops:
                    m_op = op["yield"][st]
                    ev_op = op["ev"]
                    pb_op = op["p_blk"]
                    oid = op["id"]
                    max_b = (req + m_op - 1) // m_op
                    new_dp: Dict[int, List[Tuple[Decimal, Decimal, Dict[str, int]]]] = {}
                    for cov, pts in dp.items():
                        for b in range(0, max_b + 1):
                            ncov = min(req, cov + b * m_op)
                            add_c = ev_op * Decimal(b)
                            add_e = pb_op * Decimal(b)
                            for c0, e0, d0 in pts:
                                ne = e0 + add_e
                                if ne > eps_cap:
                                    continue
                                nc = c0 + add_c
                                nd = dict(d0)
                                if b > 0:
                                    nd[oid] = nd.get(oid, 0) + b
                                new_dp.setdefault(ncov, []).append((nc, ne, nd))
                            if cov + b * m_op >= req:
                                break
                    dp = {}
                    for cov, pts in new_dp.items():
                        pts.sort(key=lambda t: (t[0], t[1]))
                        pruned: List[Tuple[Decimal, Decimal, Dict[str, int]]] = []
                        min_e: Optional[Decimal] = None
                        for pt in pts:
                            if min_e is None or pt[1] < min_e:
                                pruned.append(pt)
                                min_e = pt[1]
                        dp[cov] = pruned[:24]
                cand_mixes = dp.get(req, [])
            else:
                # Always test every pure single-factory option AND every pairwise blend across pareto_ops!
                for op_solo in pareto_ops:
                    ms = op_solo["yield"][st]
                    bs = (req + ms - 1) // ms
                    ec = op_solo["p_blk"] * Decimal(bs)
                    if ec <= eps_cap:
                        cand_mixes.append((op_solo["ev"] * Decimal(bs), ec, {op_solo["id"]: bs}))
                for idx_a in range(len(pareto_ops)):
                    for idx_b in range(idx_a + 1, len(pareto_ops)):
                        op_s = pareto_ops[idx_a]
                        op_c = pareto_ops[idx_b]
                        ms_s = op_s["yield"][st]
                        ms_c = op_c["yield"][st]
                        max_b_c = (req + ms_c - 1) // ms_c
                        # Fast exact closed-form max batches of op_c feasible with op_s!
                        max_f_c = 0
                        lo_b, hi_b = 0, max_b_c
                        while lo_b <= hi_b:
                            mid_b = (lo_b + hi_b) // 2
                            rem_s = max(0, req - mid_b * ms_c)
                            bs_s = (rem_s + ms_s - 1) // ms_s if rem_s > 0 else 0
                            if op_c["p_blk"] * Decimal(mid_b) + op_s["p_blk"] * Decimal(bs_s) <= eps_cap:
                                max_f_c = mid_b
                                lo_b = mid_b + 1
                            else:
                                hi_b = mid_b - 1
                        sample_bs = sorted(set(
                            list(range(max(0, max_f_c - 6), min(max_b_c, max_f_c + 1) + 1))
                            + [0, max_b_c]
                            + [(max_f_c * ki) // 8 for ki in range(1, 8)]
                        ))
                        for b_c in sample_bs:
                            rem_s = max(0, req - b_c * ms_c)
                            b_s = (rem_s + ms_s - 1) // ms_s if rem_s > 0 else 0
                            tot_e = op_c["p_blk"] * Decimal(b_c) + op_s["p_blk"] * Decimal(b_s)
                            if tot_e <= eps_cap:
                                cnts: Dict[str, int] = {}
                                if b_c > 0:
                                    cnts[op_c["id"]] = b_c
                                if b_s > 0:
                                    cnts[op_s["id"]] = cnts.get(op_s["id"], 0) + b_s
                                tot_c = op_c["ev"] * Decimal(b_c) + op_s["ev"] * Decimal(b_s)
                                cand_mixes.append((tot_c, tot_e, cnts))
                max_b_ch = (req + m_ch - 1) // m_ch
                test_b_ch = [0]
                for b_c in test_b_ch:
                    rem_st = max(0, req - b_c * m_ch)
                    b_s = (rem_st + m_sf - 1) // m_sf if rem_st > 0 else 0
                    for op_mid in pareto_ops[1:-1]:
                        m_mid = op_mid["yield"][st]
                        if rem_st == 0 and b_c > 0 and (b_c * m_ch - req) > 0:
                            need_m = req - (b_c - 1) * m_ch
                            bm2 = (need_m + m_mid - 1) // m_mid
                            c2 = op_cheap["ev"] * Decimal(b_c - 1) + op_mid["ev"] * Decimal(bm2)
                            e2 = op_cheap["p_blk"] * Decimal(b_c - 1) + op_mid["p_blk"] * Decimal(bm2)
                            if e2 <= eps_cap:
                                d2: Dict[str, int] = {}
                                if b_c - 1 > 0:
                                    d2[op_cheap["id"]] = b_c - 1
                                if bm2 > 0:
                                    d2[op_mid["id"]] = bm2
                                cand_mixes.append((c2, e2, d2))
                cand_mixes.sort(key=lambda t: (t[0], t[1]))
                pruned_m: List[Tuple[Decimal, Decimal, Dict[str, int]]] = []
                min_e_m: Optional[Decimal] = None
                for pt in cand_mixes:
                    if min_e_m is None or pt[1] < min_e_m:
                        pruned_m.append(pt)
                        min_e_m = pt[1]
                cand_mixes = pruned_m[:48]
            if not cand_mixes:
                return {"feasible": False, "reason": f"Empty frontier under eps_cap for {st}"}
            per_type_frontiers[st] = cand_mixes

        combo: List[Tuple[Decimal, Decimal, Dict[str, int]]] = [(Decimal(0), Decimal(0), {})]
        for st in req_types:
            nxt_combo: List[Tuple[Decimal, Decimal, Dict[str, int]]] = []
            for c_a, e_a, d_a in combo:
                for c_b, e_b, d_b in per_type_frontiers[st]:
                    if e_a + e_b > eps_cap:
                        continue
                    nd = dict(d_a)
                    for k_id, v_cnt in d_b.items():
                        nd[k_id] = nd.get(k_id, 0) + v_cnt
                    nxt_combo.append((c_a + c_b, e_a + e_b, nd))
            nxt_combo.sort(key=lambda t: (t[0], t[1]))
            pruned_c: List[Tuple[Decimal, Decimal, Dict[str, int]]] = []
            min_ec: Optional[Decimal] = None
            for pt in nxt_combo:
                if min_ec is None or pt[1] < min_ec:
                    pruned_c.append(pt)
                    min_ec = pt[1]
            combo = pruned_c[:128]
            if not combo:
                return {"feasible": False, "reason": f"Combined eps_cap exceeded at {st}"}
        best_cost, best_eps, best_alloc = combo[0]
        return {
            "feasible": True,
            "allocation": [{"id": k, "batches": v} for k, v in sorted(best_alloc.items())],
            "total_E_V": str(best_cost),
            "total_eps": str(best_eps),
        }

    base_res = optimize_mixed_fleet_exact(
        demands_by_type,
        [op for op in options if len({k: v for k, v in op["yield_by_type"].items() if demands_by_type.get(k, 0) > 0}) <= 1],
        eps_budget_str,
    )
    best_overall = base_res if base_res.get("feasible") else None
    best_cost_val = Decimal(base_res["total_E_V"]) if base_res.get("feasible") else None

    def _dfs_coupled(
        idx: int,
        rem_demands: Dict[str, int],
        cur_alloc: Dict[str, int],
        cur_cost: Decimal,
        cur_eps: Decimal,
    ) -> None:
        nonlocal best_overall, best_cost_val
        if cur_eps > eps_cap:
            return
        if best_cost_val is not None and cur_cost >= best_cost_val:
            return
        if idx == len(coupled_opts):
            rem_eps = eps_cap - cur_eps
            sub = optimize_mixed_fleet_exact(
                rem_demands,
                [op for op in options if len({k: v for k, v in op["yield_by_type"].items() if rem_demands.get(k, 0) > 0}) <= 1],
                str(rem_eps),
            )
            if sub.get("feasible"):
                tot_c = cur_cost + Decimal(sub["total_E_V"])
                tot_e = cur_eps + Decimal(sub["total_eps"])
                if best_cost_val is None or tot_c < best_cost_val:
                    best_cost_val = tot_c
                    merged = dict(cur_alloc)
                    for item in sub["allocation"]:
                        merged[item["id"]] = merged.get(item["id"], 0) + item["batches"]
                    best_overall = {
                        "feasible": True,
                        "allocation": [{"id": k, "batches": v} for k, v in sorted(merged.items())],
                        "total_E_V": str(tot_c),
                        "total_eps": str(tot_e),
                    }
            return

        cop = coupled_opts[idx]
        max_b = max(
            ((rem_demands.get(st, 0) + y - 1) // y for st, y in cop["yield"].items() if rem_demands.get(st, 0) > 0),
            default=0,
        )
        if cop["p_blk"] > 0:
            with localcontext() as ctx:
                ctx.prec = DECIMAL_PREC
                ctx.rounding = ROUND_FLOOR
                max_by_e = int(ctx.divide(eps_cap - cur_eps, cop["p_blk"]))
            if max_by_e < max_b:
                max_b = max_by_e
        for b in range(0, min(max_b, 32) + 1):
            n_rem = {st: max(0, rem_demands[st] - b * cop["yield"].get(st, 0)) for st in rem_demands}
            n_alloc = dict(cur_alloc)
            if b > 0:
                n_alloc[cop["id"]] = b
            _dfs_coupled(
                idx + 1,
                n_rem,
                n_alloc,
                cur_cost + cop["ev"] * Decimal(b),
                cur_eps + cop["p_blk"] * Decimal(b),
            )

    _dfs_coupled(0, dict(demands_by_type), {}, Decimal(0), Decimal(0))
    if best_overall is None:
        return {"feasible": False, "reason": "No feasible allocation including heterogeneous options"}
    return best_overall


def _tighten_t_done_only(dag: Dict[str, Any], comp: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Strictly preserve batch & slot assignments; only tighten every `t_done = min(t_use) - 1`."""
    new_dag = copy.deepcopy(dag)
    fac_map = {f["id"]: f for f in new_dag["factories"]}
    batches = {b["batch_id"]: b for b in new_dag.get("batches", [])}

    topo: List[str] = []
    seen_f: set[str] = set()

    def _vis(fid: str) -> None:
        if fid in seen_f or fid not in fac_map:
            return
        seen_f.add(fid)
        for inp in fac_map[fid].get("inputs", []):
            src = inp.get("source", "RAW_T")
            if src != "RAW_T":
                _vis(src)
        topo.append(fid)

    for f in new_dag["factories"]:
        _vis(f["id"])

    tau_by_f: Dict[str, Dict[Tuple[int, int], int]] = {}
    for fid, f in fac_map.items():
        tm: Dict[Tuple[int, int], int] = {}
        for cyc in f["schedule"]["cycles"]:
            ct = int(cyc["t"])
            for op in cyc.get("alloc", []):
                if op.get("op") in ("MAGIC_IN", "RAW_T"):
                    key = (int(op.get("input_port", 0)), int(op["input_idx"]))
                    if key not in tm or ct < tm[key]:
                        tm[key] = ct
        tau_by_f[fid] = tm

    comp_min_by_bid: Dict[str, int] = {}
    for cyc in comp.get("cycles", []):
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
            if op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                if bid not in comp_min_by_bid or tc < comp_min_by_bid[bid]:
                    comp_min_by_bid[bid] = tc

    links_from: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for lnk in new_dag.get("inter_stage_links", []):
        links_from[lnk["from_batch"]].append(lnk)

    for fid in reversed(topo):
        for b in new_dag.get("batches", []):
            if b.get("factory_id") != fid:
                continue
            bid = b["batch_id"]
            t_uses: List[int] = []
            if bid in comp_min_by_bid:
                t_uses.append(comp_min_by_bid[bid])
            for lnk in links_from.get(bid, []):
                tb = batches[lnk["to_batch"]]
                pfid = tb["factory_id"]
                pfac = fac_map[pfid]
                tp, ti = int(lnk["to_input_port"]), int(lnk["to_input_idx"])
                t_par = int(pfac["schedule"]["T_run"])
                td_par = int(tb["t_done"])
                t_uses.append(td_par - t_par + tau_by_f[pfid][(tp, ti)])
            if t_uses:
                b["t_done"] = min(t_uses) - 1
    return new_dag, comp


def _exact_v_buf_top_cost(dag: Dict[str, Any], comp: Dict[str, Any]) -> int:
    """Compute exact integer `V_buf_top` (returns 10**18 if causality fails)."""
    batches = {b["batch_id"]: int(b["t_done"]) for b in dag.get("batches", [])}
    tot = 0
    for cyc in comp.get("cycles", []):
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
            if op.get("op") == "MAGIC_IN":
                td = batches.get(str(op["batch_id"]))
                if td is None or tc < td + 1:
                    return 10 ** 18
                tot += tc - td - 1
    return tot


def _exact_buf_inter_unit_proxy(dag: Dict[str, Any]) -> Tuple[bool, int]:
    """Check inter-stage causality and return unweighted inter-stage buffer sum."""
    fac_map = {f["id"]: f for f in dag["factories"]}
    batches = {b["batch_id"]: b for b in dag.get("batches", [])}
    tau_by_f: Dict[str, Dict[Tuple[int, int, int], int]] = {}
    for fid, f in fac_map.items():
        tm: Dict[Tuple[int, int, int], int] = {}
        for cyc in f["schedule"]["cycles"]:
            ct = int(cyc["t"])
            for op in cyc.get("alloc", []):
                if op.get("op") in ("MAGIC_IN", "RAW_T"):
                    ip = int(op.get("input_port", 0))
                    ii = int(op["input_idx"])
                    qs = op.get("qubits")
                    sqis = list(range(len(qs))) if qs is not None else [int(op.get("state_qubit_idx", 0))]
                    for sqi in sqis:
                        key = (ip, ii, sqi)
                        if key not in tm or ct < tm[key]:
                            tm[key] = ct
        tau_by_f[fid] = tm
    tot = 0
    for lnk in dag.get("inter_stage_links", []):
        fb, tb = lnk["from_batch"], lnk["to_batch"]
        if fb not in batches or tb not in batches:
            return False, 10 ** 18
        pfid = batches[tb]["factory_id"]
        pfac = fac_map[pfid]
        tp, ti = int(lnk["to_input_port"]), int(lnk["to_input_idx"])
        t_par = int(pfac["schedule"]["T_run"])
        td_par = int(batches[tb]["t_done"])
        td_ch = int(batches[fb]["t_done"])
        w_in = int(pfac["inputs"][tp]["width"])
        for sqi in range(w_in):
            tau_val = tau_by_f[pfid].get((tp, ti, sqi))
            if tau_val is None:
                return False, 10 ** 18
            t_use = td_par - t_par + tau_val
            if t_use < td_ch + 1:
                return False, 10 ** 18
            tot += t_use - td_ch - 1
    return True, tot


def tighten_dag_buffers_in_place(dag: Dict[str, Any], comp: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Strictly monotone buffer tightener: never worsens `(V_buf_top, V_buf_inter)`."""
    td_dag, _ = _tighten_t_done_only(dag, comp)
    orig_vbt = _exact_v_buf_top_cost(dag, comp)
    orig_ok, orig_vbi = _exact_buf_inter_unit_proxy(dag)
    td_vbt = _exact_v_buf_top_cost(td_dag, comp)
    td_ok, td_vbi = _exact_buf_inter_unit_proxy(td_dag)

    best_dag = copy.deepcopy(dag)
    best_comp = copy.deepcopy(comp)
    best_key = (0 if orig_ok else 1, orig_vbt, orig_vbi)
    if td_ok and (0, td_vbt, td_vbi) < best_key:
        best_dag = td_dag
        best_comp = copy.deepcopy(comp)
        best_key = (0, td_vbt, td_vbi)

    new_dag = copy.deepcopy(dag)
    new_comp = copy.deepcopy(comp)
    fac_map = {f["id"]: f for f in new_dag["factories"]}
    batches = {b["batch_id"]: b for b in new_dag.get("batches", [])}

    topo: List[str] = []
    seen_f: set[str] = set()

    def _vis(fid: str) -> None:
        if fid in seen_f or fid not in fac_map:
            return
        seen_f.add(fid)
        for inp in fac_map[fid].get("inputs", []):
            src = inp.get("source", "RAW_T")
            if src != "RAW_T":
                _vis(src)
        topo.append(fid)

    for f in new_dag["factories"]:
        _vis(f["id"])

    tau_by_f: Dict[str, Dict[Tuple[int, int], int]] = {}
    for fid, f in fac_map.items():
        tm: Dict[Tuple[int, int], int] = {}
        for cyc in f["schedule"]["cycles"]:
            ct = int(cyc["t"])
            for op in cyc.get("alloc", []):
                if op.get("op") in ("MAGIC_IN", "RAW_T"):
                    key = (int(op.get("input_port", 0)), int(op["input_idx"]))
                    if key not in tm or ct < tm[key]:
                        tm[key] = ct
        tau_by_f[fid] = tm

    comp_by_bs: Dict[Tuple[str, int], Tuple[int, List[Dict[str, Any]]]] = {}
    raw_by_bs: Dict[Tuple[str, int], List[Tuple[int, Dict[str, Any]]]] = defaultdict(list)
    for cyc in new_comp.get("cycles", []):
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
            if op.get("op") == "MAGIC_IN":
                raw_by_bs[(str(op["batch_id"]), int(op.get("state_idx", 0)))].append((tc, op))
    for bs, evs in raw_by_bs.items():
        comp_by_bs[bs] = (min(tc for tc, _ in evs), [op for _, op in evs])

    for fid in reversed(topo):
        fobj = fac_map[fid]
        f_batches = [b for b in new_dag["batches"] if b["factory_id"] == fid]
        if not f_batches:
            continue
        f_bid_set = {b["batch_id"] for b in f_batches}
        outs = fobj["outputs"]["states"]
        m_f = len(outs)
        has_inter_out = any(lnk["from_batch"] in f_bid_set for lnk in new_dag.get("inter_stage_links", []))
        if not has_inter_out and len({st["state_type"] for st in outs}) == 1:
            items = [
                (t_use, ops)
                for (bid, _si), (t_use, ops) in comp_by_bs.items()
                if bid in f_bid_set
            ]
            items.sort(key=lambda it: it[0])
            n_it = len(items)
            n_b = len(f_batches)
            base_sz, extra = divmod(n_it, n_b)
            idx_it = 0
            for b_i, b in enumerate(f_batches):
                cnt_b = base_sz + (1 if b_i < extra else 0)
                td_vals: List[int] = []
                for si in range(cnt_b):
                    tu, ops = items[idx_it]
                    idx_it += 1
                    for op in ops:
                        op["batch_id"] = b["batch_id"]
                        op["state_idx"] = si
                    td_vals.append(tu)
                if td_vals:
                    b["t_done"] = min(td_vals) - 1
            for bid in f_bid_set:
                for si in range(m_f):
                    comp_by_bs.pop((bid, si), None)
            for tu, ops in items:
                comp_by_bs[(str(ops[0]["batch_id"]), int(ops[0]["state_idx"]))] = (tu, ops)

        links_from: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
        for lnk in new_dag.get("inter_stage_links", []):
            if lnk["from_batch"] in f_bid_set:
                links_from[lnk["from_batch"]].append(lnk)
        for b in f_batches:
            bid = b["batch_id"]
            t_uses: List[int] = []
            for si in range(m_f):
                if (bid, si) in comp_by_bs:
                    t_uses.append(comp_by_bs[(bid, si)][0])
            for lnk in links_from.get(bid, []):
                tb = batches[lnk["to_batch"]]
                pfid = tb["factory_id"]
                pfac = fac_map[pfid]
                tp, ti = int(lnk["to_input_port"]), int(lnk["to_input_idx"])
                t_par = int(pfac["schedule"]["T_run"])
                td_par = int(tb["t_done"])
                t_uses.append(td_par - t_par + tau_by_f[pfid][(tp, ti)])
            if t_uses:
                b["t_done"] = min(t_uses) - 1

    cand_vbt = _exact_v_buf_top_cost(new_dag, new_comp)
    cand_ok, cand_vbi = _exact_buf_inter_unit_proxy(new_dag)
    if cand_ok and (0, cand_vbt, cand_vbi) < best_key:
        return new_dag, new_comp
    return best_dag, best_comp


def _perm_binary_str(row_str: str, old_for_new: Sequence[int]) -> str:
    return "".join(row_str[old_j] for old_j in old_for_new)


def retarget_t_inputs(
    fac: Dict[str, Any],
    source_counts: Sequence[Tuple[str, int]],
    *,
    new_id: Optional[str] = None,
    slot_perm: Optional[Sequence[int]] = None,
) -> Dict[str, Any]:
    """Re-wire a T-fed factory (`width == 1` inputs) across a new port split `(source_id, count)`.

    Re-indexes `RAW_T` / `MAGIC_IN` ops across cycles (cleaning `"q"` vs `"qubits"` fields per
    `affine_proof.py` schema) and permutes `error_model.generator_matrix` (`G0`, `G1`) columns
    identically so `audit_one_factory` sees exact linear parity.
    """
    out = copy.deepcopy(fac)
    if new_id is not None:
        out["id"] = str(new_id)
    old_inputs = out.get("inputs", [])
    if any(int(inp.get("width", 1)) != 1 or inp.get("state_type", "T") != "T" for inp in old_inputs):
        raise ValueError("retarget_t_inputs requires all inputs to be single-qubit T states")

    n_in = sum(int(inp["count"]) for inp in old_inputs)
    clean_sc = [(str(src), int(cnt)) for src, cnt in source_counts if int(cnt) > 0]
    if sum(cnt for _, cnt in clean_sc) != n_in:
        raise ValueError(f"Source counts sum to {sum(cnt for _, cnt in clean_sc)}, expected {n_in}")

    old_port_off: Dict[int, int] = {}
    acc = 0
    for p_idx, inp in enumerate(old_inputs):
        old_port_off[int(inp.get("port", p_idx))] = acc
        acc += int(inp["count"])

    if slot_perm is None:
        old_for_new = list(range(n_in))
    else:
        if len(slot_perm) != n_in or sorted(slot_perm) != list(range(n_in)):
            raise ValueError("slot_perm must a permutation of 0..n_in-1")
        old_for_new = list(slot_perm)
    new_for_old = [0] * n_in
    for nj, oj in enumerate(old_for_new):
        new_for_old[oj] = nj

    new_port_map: List[Tuple[int, int, str]] = []
    out["inputs"] = []
    for np_idx, (src, cnt) in enumerate(clean_sc):
        out["inputs"].append({
            "port": np_idx,
            "source": src,
            "state_type": "T",
            "width": 1,
            "count": cnt,
        })
        for ni in range(cnt):
            new_port_map.append((np_idx, ni, src))

    for cyc in out["schedule"]["cycles"]:
        for op in cyc.get("alloc", []):
            kind = op.get("op")
            if kind in ("MAGIC_IN", "RAW_T"):
                op_p = int(op.get("input_port", 0))
                op_i = int(op["input_idx"])
                old_flat = old_port_off[op_p] + op_i
                new_flat = new_for_old[old_flat]
                np_idx, ni, src = new_port_map[new_flat]
                op["input_port"] = np_idx
                op["input_idx"] = ni
                q_list = op.pop("qubits", None)
                q_single = op.pop("q", None)
                q_name = str(q_list[0]) if q_list is not None else str(q_single)
                op.pop("state_qubit_idx", None)
                op.pop("state_type", None)
                if src == "RAW_T":
                    op["op"] = "RAW_T"
                    op["q"] = q_name
                else:
                    op["op"] = "MAGIC_IN"
                    op["qubits"] = [q_name]
                    op["state_type"] = "T"

    em = out.get("error_model", {})
    gm = em.get("generator_matrix")
    if isinstance(gm, dict):
        if "G0" in gm and isinstance(gm["G0"], list):
            gm["G0"] = [_perm_binary_str(r, old_for_new) for r in gm["G0"]]
        if "G1" in gm and isinstance(gm["G1"], list):
            gm["G1"] = [_perm_binary_str(r, old_for_new) for r in gm["G1"]]
    if "G0" in em and isinstance(em["G0"], list):
        em["G0"] = [_perm_binary_str(r, old_for_new) for r in em["G0"]]
    if "G1" in em and isinstance(em["G1"], list):
        em["G1"] = [_perm_binary_str(r, old_for_new) for r in em["G1"]]
    return out


def pack_1d_hetero_batches(
    sorted_t_uses: Sequence[int],
    batch_caps: Sequence[Tuple[str, int]],
    state_width: int = 1,
) -> List[Tuple[str, int, int, int]]:
    """Assign chronological demands `[0..D-1]` into contiguous batch slices matching `batch_caps`."""
    d_cnt = len(sorted_t_uses)
    if d_cnt == 0:
        return []
    cap_groups: Dict[int, List[str]] = defaultdict(list)
    for fid, c in batch_caps:
        cap_groups[int(c)].append(str(fid))
    distinct_caps = sorted(cap_groups.keys())

    if len(distinct_caps) == 1:
        c0 = distinct_caps[0]
        fids = cap_groups[c0]
        nb = len(fids)
        base_sz, extra = divmod(d_cnt, nb)
        if base_sz > c0 or (base_sz == c0 and extra > 0):
            raise ValueError(f"Insufficient cap for single size {c0}: {d_cnt} > {nb * c0}")
        out: List[Tuple[str, int, int, int]] = []
        if extra == 0:
            pos = 0
            for bi, fid in enumerate(fids):
                out.append((fid, bi, pos, pos + base_sz))
                pos += base_sz
            return out
        if extra <= 64 and nb <= 400:
            dp_cost: Dict[int, int] = {0: 0}
            parent_choice: List[Dict[int, int]] = []
            for bi in range(nb):
                nxt: Dict[int, int] = {}
                p_ch: Dict[int, int] = {}
                rem_b = nb - bi - 1
                for e_used, cst in dp_cost.items():
                    e_rem = extra - e_used
                    if e_rem < 0:
                        continue
                    pos_cur = bi * base_sz + e_used
                    for add_e in (0, 1):
                        if add_e == 1 and e_rem <= 0:
                            continue
                        if e_rem - add_e > rem_b:
                            continue
                        sz = base_sz + add_e
                        t0 = sorted_t_uses[pos_cur]
                        blk_c = sum((sorted_t_uses[k] - t0) for k in range(pos_cur, pos_cur + sz)) * state_width
                        ne = e_used + add_e
                        nc = cst + blk_c
                        if ne not in nxt or nc < nxt[ne]:
                            nxt[ne] = nc
                            p_ch[ne] = add_e
                dp_cost = nxt
                parent_choice.append(p_ch)
            if extra in dp_cost:
                e_cur = extra
                sizes = [0] * nb
                for bi in range(nb - 1, -1, -1):
                    ad = parent_choice[bi][e_cur]
                    sizes[bi] = base_sz + ad
                    e_cur -= ad
                pos = 0
                for bi, fid in enumerate(fids):
                    out.append((fid, bi, pos, pos + sizes[bi]))
                    pos += sizes[bi]
                return out
        pos = 0
        for bi, fid in enumerate(fids):
            sz = base_sz + (1 if bi < extra else 0)
            out.append((fid, bi, pos, pos + sz))
            pos += sz
        return out

    if len(distinct_caps) == 2:
        c_s, c_l = distinct_caps[0], distinct_caps[1]
        f_s, f_l = cap_groups[c_s], cap_groups[c_l]
        n_s, n_l = len(f_s), len(f_l)
        tot_cap = n_s * c_s + n_l * c_l
        slack = tot_cap - d_cnt
        if slack < 0:
            raise ValueError(f"Insufficient 2-size capacity: {d_cnt} > {tot_cap}")
        if slack <= 4 and min(n_s, n_l) <= 40 and (n_s + n_l) <= 400:
            tot_b = n_s + n_l
            cur_dp: Dict[Tuple[int, int], int] = {(0, 0): 0}
            trace: List[Dict[Tuple[int, int], Tuple[int, int, int]]] = []
            for b_step in range(tot_b):
                nxt_dp: Dict[Tuple[int, int], int] = {}
                t_map: Dict[Tuple[int, int], Tuple[int, int, int]] = {}
                for (il, su), cst in cur_dp.items():
                    is_idx = b_step - il
                    pos_cur = is_idx * c_s + il * c_l - su
                    if is_idx < n_s:
                        max_sl = min(slack - su, c_s - 1)
                        for sl in range(0, max_sl + 1):
                            sz = c_s - sl
                            if pos_cur + sz > d_cnt:
                                continue
                            t0 = sorted_t_uses[pos_cur]
                            bc = sum((sorted_t_uses[k] - t0) for k in range(pos_cur, pos_cur + sz)) * state_width
                            st_k = (il, su + sl)
                            nc = cst + bc
                            if st_k not in nxt_dp or nc < nxt_dp[st_k]:
                                nxt_dp[st_k] = nc
                                t_map[st_k] = (il, su, 0)
                    if il < n_l:
                        max_sl = min(slack - su, c_l - 1)
                        for sl in range(0, max_sl + 1):
                            sz = c_l - sl
                            if pos_cur + sz > d_cnt:
                                continue
                            t0 = sorted_t_uses[pos_cur]
                            bc = sum((sorted_t_uses[k] - t0) for k in range(pos_cur, pos_cur + sz)) * state_width
                            st_k = (il + 1, su + sl)
                            nc = cst + bc
                            if st_k not in nxt_dp or nc < nxt_dp[st_k]:
                                nxt_dp[st_k] = nc
                                t_map[st_k] = (il, su, 1)
                cur_dp = nxt_dp
                trace.append(t_map)
            goal = (n_l, slack)
            if goal in cur_dp:
                seq: List[Tuple[int, int]] = []
                cur_k = goal
                for step in range(tot_b - 1, -1, -1):
                    pil, psu, kind = trace[step][cur_k]
                    sl_here = cur_k[1] - psu
                    sz = (c_l if kind == 1 else c_s) - sl_here
                    seq.append((kind, sz))
                    cur_k = (pil, psu)
                seq.reverse()
                res: List[Tuple[str, int, int, int]] = []
                idx_s = 0
                idx_l = 0
                pos = 0
                for kind, sz in seq:
                    if kind == 1:
                        res.append((f_l[idx_l], idx_l, pos, pos + sz))
                        idx_l += 1
                    else:
                        res.append((f_s[idx_s], idx_s, pos, pos + sz))
                        idx_s += 1
                    pos += sz
                return res

    ordered_caps = sorted(batch_caps, key=lambda x: (-x[1], x[0]))
    out_fb: List[Tuple[str, int, int, int]] = []
    pos = 0
    local_idx: Dict[str, int] = defaultdict(int)
    rem_d = d_cnt
    for fid, c in ordered_caps:
        if rem_d <= 0:
            break
        take = min(c, rem_d)
        out_fb.append((fid, local_idx[fid], pos, pos + take))
        local_idx[fid] += 1
        pos += take
        rem_d -= take
    return out_fb


def rewire_mixed_fleet_dag(
    orig_dag: Dict[str, Any],
    orig_comp: Dict[str, Any],
    factory_defs: Sequence[Dict[str, Any]],
    top_batch_counts: Dict[str, int],
    *,
    track: Optional[str] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build a complete, anti-dilution & SPEC-4.3-compliant DAG+compute from a mixed fleet."""
    from .champion_wiring import _extract_input_tau, _pack_demands_no_dilution

    comp = copy.deepcopy(orig_comp)
    fac_by_id = {f["id"]: copy.deepcopy(f) for f in factory_defs}

    needed: set[str] = set()
    q_stack = [fid for fid, cnt in top_batch_counts.items() if int(cnt) > 0]
    while q_stack:
        cur = q_stack.pop()
        if cur in needed:
            continue
        if cur not in fac_by_id:
            raise KeyError(f"Missing factory {cur!r} in factory_defs")
        needed.add(cur)
        for inp in fac_by_id[cur].get("inputs", []):
            src = inp.get("source", "RAW_T")
            if src != "RAW_T" and src not in needed:
                q_stack.append(src)

    topo_facs: List[Dict[str, Any]] = []
    seen_t: set[str] = set()

    def _vis(fid: str) -> None:
        if fid in seen_t or fid not in needed:
            return
        seen_t.add(fid)
        for inp in fac_by_id[fid].get("inputs", []):
            src = inp.get("source", "RAW_T")
            if src != "RAW_T":
                _vis(src)
        topo_facs.append(fac_by_id[fid])

    for fid in sorted(needed):
        _vis(fid)

    comp_demands, _ = extract_compute_demands(comp)
    orig_bid_fid = {b["batch_id"]: b["factory_id"] for b in orig_dag.get("batches", [])}
    orig_slots_by_fid_bid: Dict[str, Dict[str, List[Tuple[int, int, List[Dict[str, Any]]]]]] = defaultdict(lambda: defaultdict(list))
    for _stype, dlist in comp_demands.items():
        for tu, ops in dlist:
            obid = str(ops[0]["batch_id"])
            osi = int(ops[0].get("state_idx", 0))
            ofid = orig_bid_fid.get(obid, "")
            orig_slots_by_fid_bid[ofid][obid].append((tu, osi, ops))

    active_top = [(fid, int(cnt)) for fid, cnt in top_batch_counts.items() if int(cnt) > 0]
    hetero_top = [
        (fid, cnt)
        for fid, cnt in active_top
        if len({st["state_type"] for st in fac_by_id[fid]["outputs"]["states"]}) > 1
    ]
    batches_out: List[Dict[str, Any]] = []
    top_batches_info: List[Tuple[str, str, int]] = []

    if hetero_top:
        ptr: Dict[str, int] = {st: 0 for st in comp_demands}
        ordered_top = sorted(
            active_top,
            key=lambda item: (-len({st["state_type"] for st in fac_by_id[item[0]]["outputs"]["states"]}), item[0]),
        )
        for fid, cnt in ordered_top:
            outs = fac_by_id[fid]["outputs"]["states"]
            st_slots: Dict[str, List[int]] = defaultdict(list)
            for si, st in enumerate(outs):
                st_slots[str(st["state_type"])].append(si)
            for bi in range(cnt):
                bid = f"{fid}_b{bi}"
                assigned_t_uses: List[int] = []
                for stype, s_indices in st_slots.items():
                    dlist = comp_demands.get(stype, ())
                    for si in s_indices:
                        if ptr.get(stype, 0) >= len(dlist):
                            continue
                        tu, ops = dlist[ptr[stype]]
                        ptr[stype] += 1
                        for op in ops:
                            op["batch_id"] = bid
                            op["state_idx"] = si
                        assigned_t_uses.append(tu)
                if not assigned_t_uses:
                    raise ValueError(f"Top batch {bid} received 0 compute demands (anti-dilution violated!)")
                td = min(assigned_t_uses) - 1
                batches_out.append({"batch_id": bid, "factory_id": fid, "t_done": td})
                top_batches_info.append((bid, fid, td))
        for stype, dlist in comp_demands.items():
            if ptr[stype] != len(dlist):
                raise ValueError(f"Unassigned {stype} demands: {ptr[stype]} != {len(dlist)}")
    else:
        by_stype_fids: Dict[str, List[Tuple[str, int]]] = defaultdict(list)
        for fid, cnt in sorted(active_top):
            outs = fac_by_id[fid]["outputs"]["states"]
            st_type = str(outs[0]["state_type"])
            by_stype_fids[st_type].append((fid, cnt))

        for stype, dlist in sorted(comp_demands.items()):
            f_specs = by_stype_fids.get(stype, [])
            if not f_specs:
                raise ValueError(f"No top factory supplied for {stype}")
            all_preserved = all(
                fid in orig_slots_by_fid_bid and cnt == len(orig_slots_by_fid_bid[fid])
                for fid, cnt in f_specs
            ) and sum(
                len(evs) for fid, _ in f_specs for evs in orig_slots_by_fid_bid[fid].values()
            ) == len(dlist)

            if all_preserved:
                for fid, _ in f_specs:
                    bmap = orig_slots_by_fid_bid[fid]
                    for obid, evs in sorted(bmap.items(), key=lambda it: min(x[0] for x in it[1])):
                        td = min(x[0] for x in evs) - 1
                        batches_out.append({"batch_id": obid, "factory_id": fid, "t_done": td})
                        top_batches_info.append((obid, fid, td))
            else:
                sorted_tu = [tu for tu, _ops in dlist]
                batch_caps: List[Tuple[str, int]] = []
                st_w = len(fac_by_id[f_specs[0][0]]["outputs"]["states"][0]["qubits"])
                for fid, cnt in f_specs:
                    m_f = int(fac_by_id[fid]["outputs"]["m_F"])
                    for _b in range(cnt):
                        batch_caps.append((fid, m_f))
                assignments = pack_1d_hetero_batches(sorted_tu, batch_caps, state_width=st_w)
                local_cnt: Dict[str, int] = defaultdict(int)
                for fid, _loc, i0, i1 in assignments:
                    if i1 <= i0:
                        raise ValueError(f"Top batch {fid} received 0 compute demands (anti-dilution violated!)")
                    bi = local_cnt[fid]
                    local_cnt[fid] += 1
                    bid = f"{fid}_b{bi}"
                    td = min(sorted_tu[k] for k in range(i0, i1)) - 1
                    batches_out.append({"batch_id": bid, "factory_id": fid, "t_done": td})
                    top_batches_info.append((bid, fid, td))
                    for si, d_idx in enumerate(range(i0, i1)):
                        _tu, ops = dlist[d_idx]
                        for op in ops:
                            op["batch_id"] = bid
                            op["state_idx"] = si

    demands_by_child: Dict[str, List[Tuple[int, str, int, int]]] = defaultdict(list)
    tau_cache = {f["id"]: _extract_input_tau(f) for f in topo_facs}

    def _enqueue_parent_inputs(parent_bid: str, parent_fid: str, td_par: int) -> None:
        pfac = fac_by_id[parent_fid]
        t_par = int(pfac["schedule"]["T_run"])
        ptau = tau_cache[parent_fid]
        for ip, inp in enumerate(pfac.get("inputs", [])):
            src = inp.get("source", "RAW_T")
            if src == "RAW_T":
                continue
            for ii in range(int(inp["count"])):
                t_u = td_par - t_par + ptau[(ip, ii)]
                demands_by_child[src].append((t_u, parent_bid, ip, ii))

    for bid, fid, td in top_batches_info:
        _enqueue_parent_inputs(bid, fid, td)

    links_out: List[Dict[str, Any]] = []
    top_fid_set = {fid for fid, cnt in top_batch_counts.items() if int(cnt) > 0}
    for fac in reversed(topo_facs):
        fid = fac["id"]
        if fid in top_fid_set:
            if demands_by_child.get(fid):
                raise ValueError(f"Mixed top+inter-stage factory {fid} unsupported directly; separate factory IDs")
            continue
        slots = demands_by_child.get(fid, [])
        if not slots:
            continue
        m_ch = int(fac["outputs"]["m_F"])
        groups = _pack_demands_no_dilution(
            slots,
            m_ch,
            lambda it: it[0],
            lambda it: it[1],
        )
        for j, grp in enumerate(groups):
            cbid = f"{fid}_b{j}"
            td = min(it[0] for it in grp) - 1
            batches_out.append({"batch_id": cbid, "factory_id": fid, "t_done": td})
            for si, (_tu, pbid, ip, ii) in enumerate(grp):
                links_out.append({
                    "from_batch": cbid,
                    "from_state_idx": si,
                    "to_batch": pbid,
                    "to_input_port": ip,
                    "to_input_idx": ii,
                })
            _enqueue_parent_inputs(cbid, fid, td)

    dag_out = {
        "schema_version": orig_dag.get("schema_version", "lppm-factory-dag-v1"),
        "track": track if track is not None else orig_dag.get("track", "track2"),
        "p_raw": orig_dag.get("p_raw", "0.001"),
        "target_epsilon": orig_dag.get("target_epsilon", "1e-13"),
        "factories": topo_facs,
        "batches": batches_out,
        "inter_stage_links": links_out,
    }
    return tighten_dag_buffers_in_place(dag_out, comp)


def build_partial_t_doped_l1_ccz_ladder(
    base_l1_ccz: Dict[str, Any],
    t_feeders: Sequence[Dict[str, Any]],
    *,
    max_k: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """Build exact minimum-error partial-T-doped `L1_CCZ` variants (syndrome-covered columns first)."""
    n_in = sum(int(i["count"]) for i in base_l1_ccz["inputs"])
    k_lim = n_in if max_k is None else min(n_in, int(max_k))
    ladder: List[Dict[str, Any]] = []
    gm = base_l1_ccz.get("error_model", {}).get("generator_matrix", {})
    g0_strs = gm.get("G0", [])
    g0_ints = [int(r, 2) for r in g0_strs] if g0_strs else []

    col_scores = []
    for c in range(n_in):
        cov = sum(1 for gr in g0_ints if (gr >> (n_in - 1 - c)) & 1)
        col_scores.append((cov, c))
    col_scores.sort(reverse=True)
    ranked_cols = [c for _, c in col_scores]

    for tf in t_feeders:
        tid = str(tf["id"])
        for k in range(1, k_lim + 1):
            doped_cols = ranked_cols[:k]
            rest_cols = [c for c in range(n_in) if c not in doped_cols]
            perm = doped_cols + rest_cols
            nid = f"{base_l1_ccz['id']}__k{k}_{tid}"
            sc = [(tid, k)] + ([("RAW_T", n_in - k)] if n_in - k > 0 else [])
            ladder.append(retarget_t_inputs(base_l1_ccz, sc, new_id=nid, slot_perm=perm))
    return ladder


def gf2_independent_syndrome_pivots(g0_strs: Sequence[str], n_in: int) -> List[int]:
    """Return ordered column indices whose r-bit G0 syndrome vectors are GF(2)-linearly independent."""
    if not g0_strs:
        return []
    g0_ints = [int(r, 2) for r in g0_strs]
    pivots: Dict[int, int] = {}
    chosen: List[int] = []
    # Prefer columns with higher syndrome weight first for tie-breaking
    col_vecs: List[Tuple[int, int, int]] = []
    for c in range(n_in):
        bit = 1 << (n_in - 1 - c)
        sv = 0
        wt = 0
        for ri, row in enumerate(g0_ints):
            if row & bit:
                sv |= (1 << ri)
                wt += 1
        if sv > 0:
            col_vecs.append((wt, c, sv))
    col_vecs.sort(reverse=True)
    for _wt, c, sv in col_vecs:
        v = sv
        while v:
            lsb = (v & -v).bit_length() - 1
            if lsb in pivots:
                v ^= pivots[lsb]
            else:
                pivots[lsb] = v
                chosen.append(c)
                break
    return chosen


def pick_best_asymmetric_t_doping(
    fac: Dict[str, Any],
    base_l1_id: str,
    weak_l1_id: str,
    *,
    k_weak: int = 1,
    switch_to_small_r: bool = False,
) -> Optional[Dict[str, Any]]:
    """Construct an asymmetric L1-doped variant replacing `k_weak` GF(2)-independent G0 pivot columns.

    Because the chosen `k_weak` columns span an independent subspace of G0 syndromes, every
    non-empty fault supported solely inside those columns has nonzero syndrome, driving their
    contribution to `O(p_weak * p_strong)` even for `k_weak > 1`.
    """
    if any(int(inp.get("width", 1)) != 1 or inp.get("state_type", "T") != "T" for inp in fac.get("inputs", [])):
        return None
    n_in = sum(int(inp["count"]) for inp in fac["inputs"])
    if k_weak <= 0 or k_weak >= n_in:
        return None
    em = fac.get("error_model", {})
    gm = em.get("generator_matrix", {})
    g0_strs = gm.get("G0", [])
    if not g0_strs:
        return None
    indep_cols = gf2_independent_syndrome_pivots(g0_strs, n_in)
    if len(indep_cols) < k_weak:
        return None
    weak_cols = indep_cols[:k_weak]
    strong_cols = [c for c in range(n_in) if c not in weak_cols]
    perm = weak_cols + strong_cols
    nid = f"{fac['id']}__piv_{weak_l1_id[:8]}x{k_weak}_{base_l1_id[:8]}"
    sc = [(weak_l1_id, k_weak), (base_l1_id, n_in - k_weak)]
    out = retarget_t_inputs(fac, sc, new_id=nid, slot_perm=perm)
    if switch_to_small_r and 1 <= len(g0_strs) <= 18:
        out_em = out.get("error_model", {})
        out_em["method"] = "small_r_upper_bound"
    return out


def rank_g0_columns_by_sensitivity(g0_strs: Sequence[str], n_in: int) -> List[int]:
    """Rank columns of G0 from least-sensitive (best for weak inputs) to most-sensitive."""
    if not g0_strs:
        return list(range(n_in))
    indep = gf2_independent_syndrome_pivots(g0_strs, n_in)
    indep_set = set(indep)
    g0_ints = [int(r, 2) for r in g0_strs]
    # Among remaining columns, higher syndrome coverage + distinct column signature is safer
    col_syns: Dict[int, int] = {}
    sig_freq: Dict[int, int] = defaultdict(int)
    col_cov: Dict[int, int] = {}
    for c in range(n_in):
        bit = 1 << (n_in - 1 - c)
        sv = 0
        cov = 0
        for ri, gr in enumerate(g0_ints):
            if gr & bit:
                sv |= (1 << ri)
                cov += 1
        col_syns[c] = sv
        sig_freq[sv] += 1
        col_cov[c] = cov
    rem = [c for c in range(n_in) if c not in indep_set]
    rem.sort(key=lambda c: (sig_freq[col_syns[c]], -col_cov[c], c))
    return list(indep) + rem


def pick_best_explicit_routing_t_doping(
    fac: Dict[str, Any],
    tiers: Sequence[Tuple[str, int]],
    *,
    slot_order: Optional[Sequence[int]] = None,
    switch_to_exact_if_small: bool = False,
    switch_to_small_r: bool = False,
    tag: str = "exrt",
) -> Optional[Dict[str, Any]]:
    """Construct an explicit_routing multi-tier doped factory assigning weaker sources to lowest-sensitivity cols."""
    if any(int(inp.get("width", 1)) != 1 or inp.get("state_type", "T") != "T" for inp in fac.get("inputs", [])):
        return None
    n_in = sum(int(inp["count"]) for inp in fac["inputs"])
    if sum(cnt for _s, cnt in tiers) != n_in:
        return None
    em = fac.get("error_model", {})
    gm = em.get("generator_matrix", {})
    g0_strs = gm.get("G0", [])
    g1_strs = gm.get("G1", [])
    if not g0_strs:
        return None
    ranked_weak_first = list(slot_order) if slot_order is not None else rank_g0_columns_by_sensitivity(g0_strs, n_in)
    if len(ranked_weak_first) != n_in:
        return None
    # tiers are expected ordered strong-to-weak? Place last (weakest) tiers into weak-first cols,
    # or reverse so port 0 aligns cleanly with strongest source on highest-sensitivity columns.
    clean_tiers = [(str(s), int(c)) for s, c in tiers if int(c) > 0]
    strong_first_cols = list(reversed(ranked_weak_first))
    nid = f"{fac['id']}__{tag}"
    out = retarget_t_inputs(fac, clean_tiers, new_id=nid, slot_perm=strong_first_cols)
    out_em = out.setdefault("error_model", {})
    out_em["marginal_mode"] = "explicit_routing"
    if switch_to_exact_if_small and len(g0_strs) + len(g1_strs) <= 15:
        out_em["method"] = "macwilliams_exact"
    elif switch_to_small_r and 1 <= len(g0_strs) <= 17:
        out_em["method"] = "small_r_upper_bound"
    return out


def upgrade_factory_to_explicit_routing(
    fac: Dict[str, Any],
    *,
    switch_to_exact_if_small: bool = False,
    switch_to_small_r: bool = False,
) -> Optional[Dict[str, Any]]:
    """Upgrade a multi-stage factory with heterogeneous/child inputs to explicit_routing in-place."""
    inps = fac.get("inputs", [])
    if not inps or all(inp.get("source") == "RAW_T" for inp in inps):
        return None
    em = copy.deepcopy(fac.get("error_model", {}))
    method = em.get("method", "")
    g0_strs = em.get("generator_matrix", {}).get("G0", [])
    g1_strs = em.get("generator_matrix", {}).get("G1", [])
    if method not in ("macwilliams_exact", "small_r_upper_bound"):
        if switch_to_exact_if_small and g0_strs and len(g0_strs) + len(g1_strs) <= 15:
            em["method"] = "macwilliams_exact"
        elif switch_to_small_r and 1 <= len(g0_strs) <= 17:
            em["method"] = "small_r_upper_bound"
        else:
            return None
    if em.get("marginal_mode", "q_max") == "explicit_routing" and em.get("method") == method:
        return None
    out = copy.deepcopy(fac)
    em["marginal_mode"] = "explicit_routing"
    out["error_model"] = em
    out["id"] = f"{fac['id']}_exrt"
    return out


def surgical_optimize_champion_dag(
    orig_dag: Dict[str, Any],
    orig_comp: Dict[str, Any],
    *,
    track: str,
    l1_t_pool: Sequence[Dict[str, Any]],
    extra_bundles: Sequence[Sequence[Dict[str, Any]]],
    fast_eval_dag_fn: Any,
    verify_factory_fn: Optional[Any] = None,
    fast_fac_error_fn: Optional[Any] = None,
    enable_schedule_compress: bool = True,
) -> Dict[str, Any]:
    """Zero-regression surgical optimizer starting directly from the `#1` champion DAG.

    Latency-guarded ordering:
      Pass 0: Monotone buffer tighten
      Pass 2: Track 2 `klein_24CCZ_4TOF` + sibling-tightening mixed-fleet injection
      Pass 3: Uniform + GF(2)-independent syndrome-pivot asymmetric doping (Track 1 & 2, pre-filtered by `fast_fac_error_fn`)
      Pass 1: Fast `compress_lppm_schedule` (n_in <= 180) + pre-filtered `extra_bundles` drop-ins
      Pass 4: Sorted small-`m_F` batch-granularity splits for `V_buf_top` reduction
    """
    from .champion_wiring import swap_factory_in_champion_dag
    from .compiler import compress_lppm_schedule

    base_rep = fast_eval_dag_fn(orig_dag, orig_comp)
    if not base_rep.get("ok"):
        raise ValueError(f"Champion baseline failed fast_eval_dag_fn: {base_rep.get('errors')}")

    best_dag = copy.deepcopy(orig_dag)
    best_comp = copy.deepcopy(orig_comp)
    best_rep = base_rep
    best_v = Decimal(str(base_rep["V_total"]))
    moves_log: List[str] = []

    def _try_accept(cand_dag: Dict[str, Any], cand_comp: Dict[str, Any], tag: str) -> bool:
        nonlocal best_dag, best_comp, best_rep, best_v
        try:
            td_dag, td_comp = tighten_dag_buffers_in_place(cand_dag, cand_comp)
            rep = fast_eval_dag_fn(td_dag, td_comp)
            if not rep.get("ok"):
                return False
            vc = Decimal(str(rep["V_total"]))
            if vc < best_v and Decimal(str(rep["eps_routed"])) <= TARGET_EPS_1E13:
                best_dag = td_dag
                best_comp = td_comp
                best_rep = rep
                best_v = vc
                moves_log.append(f"{tag}: V={str(vc)[:12]} eps={str(rep['eps_routed'])[:12]}")
                return True
        except Exception:
            return False
        return False

    # Pass 0: Monotone buffer tighten
    _try_accept(best_dag, best_comp, "pass0_buf_tighten")

    l1_by_id: Dict[str, Dict[str, Any]] = {"RAW_T": {"id": "RAW_T", "factory": None}}
    for l1o in l1_t_pool:
        l1_by_id[str(l1o["id"])] = copy.deepcopy(l1o)
    for f in best_dag["factories"]:
        outs = f.get("outputs", {}).get("states", [])
        if outs and all(st.get("state_type") == "T" for st in outs) and all(i.get("source") == "RAW_T" for i in f.get("inputs", [])):
            l1_by_id.setdefault(f["id"], {"id": f["id"], "factory": copy.deepcopy(f)})

    def _current_top_fids(d_obj: Dict[str, Any], c_obj: Dict[str, Any]) -> List[str]:
        bid_map = {b["batch_id"]: b["factory_id"] for b in d_obj.get("batches", [])}
        res_f: set[str] = set()
        for cyc in c_obj.get("cycles", []):
            for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
                if op.get("op") == "MAGIC_IN":
                    fid_m = bid_map.get(op["batch_id"])
                    if fid_m is not None:
                        res_f.add(fid_m)
        return sorted(res_f)

    # Pass 1 (Fast Pre-Filtered): `compress_lppm_schedule` (n_in <= 180) + analytic-filtered `extra_bundles` drop-ins
    if enable_schedule_compress:
        for fid in [f["id"] for f in best_dag["factories"]]:
            fmap = {f["id"]: f for f in best_dag["factories"]}
            if fid not in fmap:
                continue
            fobj = fmap[fid]
            n_in_f = sum(int(i.get("count", 0)) * int(i.get("width", 1)) for i in fobj.get("inputs", []))
            if n_in_f > 180:
                continue
            try:
                v0, _, _ = schedule_vrun_exact(fobj)
                fcmp = compress_lppm_schedule(copy.deepcopy(fobj), restarts=3, seed=42)
                vc, _, _ = schedule_vrun_exact(fcmp)
                if vc < v0:
                    fcmp["id"] = f"{fid}_cmp"
                    if verify_factory_fn is None or verify_factory_fn(fcmp):
                        cd, cc = swap_factory_in_champion_dag(
                            best_dag, best_comp, fid, [fcmp], track=track, allow_fast_path=True
                        )
                        _try_accept(cd, cc, f"pass1_cmp_{fid}")
            except Exception:
                pass

    # Pre-filter extra_bundles by needed top-level (state_type, width) before invoking eval_single_factory_error_80d
    needed_top_types: set[Tuple[str, int]] = set()
    fmap_need = {f["id"]: f for f in best_dag["factories"]}
    for fid_n in _current_top_fids(best_dag, best_comp):
        if fid_n not in fmap_need:
            continue
        outs_n = fmap_need[fid_n].get("outputs", {}).get("states", [])
        if len({st.get("state_type") for st in outs_n}) == 1 and outs_n:
            needed_top_types.add((str(outs_n[0]["state_type"]), len(outs_n[0].get("qubits", []))))

    bdl_info_cache: Dict[int, Tuple[Decimal, Decimal, str, int, int]] = {}
    for bi, bdl in enumerate(extra_bundles):
        if not bdl:
            continue
        outs_b = bdl[-1].get("outputs", {}).get("states", [])
        if len({st.get("state_type") for st in outs_b}) != 1:
            continue
        st_b = str(outs_b[0]["state_type"])
        w_b = len(outs_b[0].get("qubits", []))
        if needed_top_types and (st_b, w_b) not in needed_top_types:
            continue
        m_b = int(bdl[-1]["outputs"]["m_F"])
        if fast_fac_error_fn is not None:
            er_b = fast_fac_error_fn(bdl)
            if er_b is None:
                continue
            ev_b, pb_b = Decimal(str(er_b[0])), Decimal(str(er_b[1]))
            if pb_b > TARGET_EPS_1E13:
                continue
        else:
            vr_b, _, _ = schedule_vrun_exact(bdl[-1])
            ev_b, pb_b = Decimal(vr_b), Decimal(0)
        with localcontext() as ctx:
            ctx.prec = DECIMAL_PREC
            ev_per = ctx.divide(ev_b, Decimal(m_b))
        bdl_info_cache[bi] = (ev_per, pb_b, st_b, w_b, m_b)

    for fid in _current_top_fids(best_dag, best_comp):
        fmap = {f["id"]: f for f in best_dag["factories"]}
        if fid not in fmap:
            continue
        f_outs = fmap[fid]["outputs"]["states"]
        if len({st["state_type"] for st in f_outs}) != 1:
            continue
        st0 = str(f_outs[0]["state_type"])
        w0 = len(f_outs[0]["qubits"])
        # Compute baseline per-state cost of fid
        cur_stack: List[Dict[str, Any]] = []
        seen_s: set[str] = set()

        def _vis_s(x: str) -> None:
            if x in seen_s or x == "RAW_T" or x not in fmap:
                return
            seen_s.add(x)
            for inp in fmap[x].get("inputs", []):
                _vis_s(inp.get("source", "RAW_T"))
            cur_stack.append(fmap[x])

        _vis_s(fid)
        base_per = None
        if fast_fac_error_fn is not None:
            be = fast_fac_error_fn(cur_stack)
            if be is not None:
                with localcontext() as ctx:
                    ctx.prec = DECIMAL_PREC
                    base_per = ctx.divide(Decimal(str(be[0])), Decimal(len(f_outs)))

        matched_bi = [
            bi for bi, (_ep, _pb, sb, wb, _mb) in bdl_info_cache.items()
            if sb == st0 and wb == w0
        ]
        matched_bi.sort(key=lambda bi: bdl_info_cache[bi][0])
        for bi in matched_bi[:12]:
            ev_per, pb_b, _sb, _wb, _mb = bdl_info_cache[bi]
            # Accept drop-in check only if cheaper per state OR ultra-clean error (10x margin)
            if base_per is not None and ev_per >= base_per and pb_b > Decimal("1e-16"):
                continue
            bdl = extra_bundles[bi]
            try:
                cd, cc = swap_factory_in_champion_dag(best_dag, best_comp, fid, bdl, track=track)
                _try_accept(cd, cc, f"pass1_dropin_{fid}->{bdl[-1]['id']}")
            except Exception:
                pass

    # Pass 2: Track 2 `klein_24CCZ_4TOF` + sibling-tightening mixed-fleet injection
    if track == "track2":
        klein24_bdl = next((b for b in extra_bundles if b and "klein_24CCZ_4TOF" in b[-1]["id"]), None)
        fmap = {f["id"]: f for f in best_dag["factories"]}
        klein25_fid = next((fid for fid in fmap if "Klein_25CCZ_3TOF" in fid), None)
        if klein24_bdl is not None and klein25_fid is not None:
            tight_dag = copy.deepcopy(best_dag)
            tight_comp = copy.deepcopy(best_comp)
            strong_t_id = "T_32_8_3" if "T_32_8_3" in l1_by_id else ("T_26_6_3" if "T_26_6_3" in l1_by_id else None)
            if strong_t_id is not None and l1_by_id[strong_t_id].get("factory") is not None:
                strong_tfac = l1_by_id[strong_t_id]["factory"]
                for tfid in [f["id"] for f in tight_dag["factories"]]:
                    tfmap = {f["id"]: f for f in tight_dag["factories"]}
                    if tfid not in tfmap or tfid == klein25_fid:
                        continue
                    tf = tfmap[tfid]
                    outs = tf.get("outputs", {}).get("states", [])
                    if not outs or outs[0].get("state_type") == "TOF":
                        continue
                    if all(i.get("width", 1) == 1 and i.get("state_type", "T") == "T" for i in tf.get("inputs", [])) and tf.get("inputs", [])[0].get("source") != "RAW_T":
                        nin = sum(int(i["count"]) for i in tf["inputs"])
                        try:
                            new_f = retarget_t_inputs(tf, [(strong_t_id, nin)], new_id=f"{tfid}_tight")
                            cand_d, cand_c = swap_factory_in_champion_dag(
                                tight_dag, tight_comp, tfid, [copy.deepcopy(strong_tfac), new_f], track=track
                            )
                            r_tmp = fast_eval_dag_fn(cand_d, cand_c)
                            if r_tmp.get("ok"):
                                tight_dag, tight_comp = cand_d, cand_c
                        except Exception:
                            pass

            for base_d, base_c, tag_p in ((best_dag, best_comp, "direct"), (tight_dag, tight_comp, "tight")):
                comp_dem, _ = extract_compute_demands(base_c)
                d_tof = len(comp_dem.get("TOF", ()))
                if d_tof < 4:
                    continue
                bmap = {f["id"]: f for f in base_d["factories"]}
                if klein25_fid not in bmap:
                    continue
                k24_id = klein24_bdl[-1]["id"]
                bid_to_fid = {b["batch_id"]: b["factory_id"] for b in base_d["batches"]}
                seen_bids: Dict[str, set[str]] = defaultdict(set)
                for _st, dl in comp_dem.items():
                    for _tu, ops in dl:
                        ob = str(ops[0]["batch_id"])
                        seen_bids[bid_to_fid[ob]].add(ob)
                max_b4 = min(d_tof // 4, 8)
                for b4 in range(1, max_b4 + 1):
                    rem = d_tof - 4 * b4
                    b3 = (rem + 2) // 3
                    try:
                        all_facs = list(base_d["factories"]) + [copy.deepcopy(f) for f in klein24_bdl if f["id"] not in bmap]
                        top_cnts: Dict[str, int] = defaultdict(int)
                        for fid_x, bset in seen_bids.items():
                            if fid_x != klein25_fid:
                                top_cnts[fid_x] = len(bset)
                        top_cnts[k24_id] = b4
                        if b3 > 0:
                            top_cnts[klein25_fid] = b3
                        cd, cc = rewire_mixed_fleet_dag(base_d, base_c, all_facs, dict(top_cnts), track=track)
                        _try_accept(cd, cc, f"pass2_klein24x{b4}_{tag_p}")
                    except Exception:
                        pass

    # Pass 3: Track-filtered & bounded Uniform + GF(2)-Independent Syndrome-Pivot Asymmetric T-Doping
    l1_choices_all = list(l1_by_id.values())
    if track == "track1":
        track_uni_prefixes = ("T1_", "pivot_119", "anc_161", "quotient_121", "quadratic_121", "T_120")
        weak_ids_track = ["RAW_T", "T1_63T_11T_d3", "T1_47T_5T_d3", "T1_14T_2T_d2"]
    else:
        track_uni_prefixes = ("T_14", "T_20", "T_26", "T_32", "joint_", "linked_")
        weak_ids_track = ["RAW_T", "T_14_2_3", "T_20_4_3", "T_26_6_3"]

    for _round in range(6):
        improved = False
        fids_now = [f["id"] for f in best_dag["factories"]]
        for fid in fids_now:
            fmap = {f["id"]: f for f in best_dag["factories"]}
            if fid not in fmap:
                continue
            fobj = fmap[fid]
            inps = fobj.get("inputs", [])
            if not inps or any(int(i.get("width", 1)) != 1 or i.get("state_type", "T") != "T" for i in inps):
                continue
            if all(i.get("source") == "RAW_T" for i in inps):
                continue
            method = fobj.get("error_model", {}).get("method", "")
            n_in = sum(int(i["count"]) for i in inps)
            dom_inp = max(inps, key=lambda x: int(x["count"]))
            base_src = str(dom_inp["source"])
            g0_strs = fobj.get("error_model", {}).get("generator_matrix", {}).get("G0", [])
            r_len = len(g0_strs)
            r_eff = len(gf2_independent_syndrome_pivots(g0_strs, n_in)) if g0_strs else 0

            base_stack_fid: List[Dict[str, Any]] = []
            for i_dep in inps:
                s_dep = str(i_dep["source"])
                if s_dep != "RAW_T" and s_dep in fmap and all(x["id"] != s_dep for x in base_stack_fid):
                    base_stack_fid.append(fmap[s_dep])
            base_stack_fid.append(fobj)
            base_err_info = fast_fac_error_fn(base_stack_fid) if fast_fac_error_fn is not None else None
            base_ev = Decimal(str(base_err_info[0])) if base_err_info is not None else None

            raw_cands: List[Tuple[str, Dict[str, Any], List[Dict[str, Any]]]] = []
            if r_len >= 18:
                uni_allow = ("pivot_119T_to_13xT_v592",) if track == "track1" else ("T_14_2_3", "T_20_4_3", "T_26_6_3")
            else:
                uni_allow = None

            for l1o in l1_choices_all:
                lid = str(l1o["id"])
                if lid == base_src and len(inps) == 1:
                    continue
                if uni_allow is not None:
                    if lid not in uni_allow:
                        continue
                elif lid != "RAW_T" and not lid.startswith(track_uni_prefixes):
                    continue
                if lid == "RAW_T":
                    nf = retarget_t_inputs(fobj, [("RAW_T", n_in)], new_id=f"{fid}_raw")
                    raw_cands.append(("uni_RAW", nf, []))
                elif l1o.get("factory") is not None:
                    nf = retarget_t_inputs(fobj, [(lid, n_in)], new_id=f"{fid}_u_{lid[:10]}")
                    raw_cands.append((f"uni_{lid[:12]}", nf, [copy.deepcopy(l1o["factory"])]))

            can_small_r = method in ("macwilliams_exact", "small_r_upper_bound") or (
                method in ("accepted_tail_upper_bound", "macwilliams_c0_tail_upper_bound") and 1 <= r_len <= 14
            )
            if can_small_r and r_eff >= 1:
                if r_len >= 18:
                    strong_bases = [base_src]
                    if track == "track2":
                        weak_ids = ["RAW_T", "T_14_2_3"] if r_len >= 20 else ["RAW_T", "T_14_2_3", "T_20_4_3"]
                    else:
                        weak_ids = ["RAW_T", "T1_47T_5T_d3"] if r_len >= 20 else weak_ids_track[:3]
                    seen_kw = [1] if r_len >= 20 else [k for k in (1, 2) if k <= min(r_eff, n_in - 1)]
                elif 15 <= r_len <= 17:
                    strong_bases = [base_src]
                    weak_ids = list(weak_ids_track)
                    seen_kw = [k for k in (1, 2, 3) if k <= min(r_eff, n_in - 1)]
                else:
                    strong_bases = [base_src]
                    extra_s_list = ("T_26_6_3", "T_32_8_3") if track == "track2" else ("anc_161T_to_21xT_v924", "quotient_121T_to_13xT_v615")
                    for extra_s in extra_s_list:
                        if extra_s not in strong_bases and extra_s in l1_by_id:
                            strong_bases.append(extra_s)
                    weak_ids = list(weak_ids_track)
                    max_kw = min(r_eff, 10, n_in - 1)
                    kw_list = list(range(1, min(max_kw, 4) + 1))
                    if max_kw > 4:
                        kw_list.extend([max_kw - 1, max_kw])
                    seen_kw = sorted({k for k in kw_list if 1 <= k <= max_kw})

                for s_bid in strong_bases:
                    if s_bid == "RAW_T" or s_bid not in l1_by_id or l1_by_id[s_bid].get("factory") is None:
                        continue
                    for wid in weak_ids:
                        if wid == s_bid:
                            continue
                        if wid != "RAW_T" and (wid not in l1_by_id or l1_by_id[wid].get("factory") is None):
                            continue
                        for kw in seen_kw:
                            nf = pick_best_asymmetric_t_doping(
                                fobj,
                                s_bid,
                                wid,
                                k_weak=kw,
                                switch_to_small_r=(method in ("accepted_tail_upper_bound", "macwilliams_c0_tail_upper_bound")),
                            )
                            if nf is not None:
                                deps = [copy.deepcopy(l1_by_id[s_bid]["factory"])]
                                if wid != "RAW_T":
                                    deps.append(copy.deepcopy(l1_by_id[wid]["factory"]))
                                raw_cands.append((f"piv_{wid[:7]}x{kw}_{s_bid[:7]}", nf, deps))

            scored_cands: List[Tuple[Decimal, Decimal, str, Dict[str, Any], List[Dict[str, Any]]]] = []
            for tag_c, nf, deps in raw_cands:
                if fast_fac_error_fn is not None:
                    ce = fast_fac_error_fn(deps + [nf])
                    if ce is None:
                        continue
                    c_ev, c_pb = Decimal(str(ce[0])), Decimal(str(ce[1]))
                    if c_pb > TARGET_EPS_1E13:
                        continue
                    if base_ev is not None and c_ev >= base_ev:
                        continue
                else:
                    c_ev, c_pb = Decimal(0), Decimal(0)
                scored_cands.append((c_ev, c_pb, tag_c, nf, deps))

            scored_cands.sort(key=lambda item: (item[0], item[1], item[2]))
            for _c_ev, _c_pb, tag_c, nf, deps in scored_cands[:8]:
                if verify_factory_fn is not None:
                    if not verify_factory_fn({"factories": deps + [nf]}):
                        continue
                try:
                    cd, cc = swap_factory_in_champion_dag(
                        best_dag, best_comp, fid, deps + [nf], track=track
                    )
                    if _try_accept(cd, cc, f"pass3_{fid}_{tag_c}"):
                        improved = True
                        break
                except Exception:
                    pass
        if not improved:
            break

    # Pass 3b: Simultaneous multi-factory shared-L1 asymmetric doping (eliminates B_acc rounding loss across siblings!)
    weak_shared_pool = ("T1_47T_5T_d3", "T1_63T_11T_d3", "RAW_T") if track == "track1" else ("T_14_2_3", "T_20_4_3", "RAW_T")
    for weak_shared in weak_shared_pool:
        if weak_shared != "RAW_T" and (weak_shared not in l1_by_id or l1_by_id[weak_shared].get("factory") is None):
            continue
        cur_facs = {f["id"]: f for f in best_dag["factories"]}
        cand_dag = copy.deepcopy(best_dag)
        cand_comp = copy.deepcopy(best_comp)
        changed_any = False
        for fid in list(cur_facs):
            fmap_c = {f["id"]: f for f in cand_dag["factories"]}
            if fid not in fmap_c:
                continue
            fobj = fmap_c[fid]
            inps = fobj.get("inputs", [])
            if not inps or any(int(i.get("width", 1)) != 1 or i.get("state_type", "T") != "T" for i in inps):
                continue
            if all(i.get("source") == "RAW_T" for i in inps):
                continue
            dom_inp = max(inps, key=lambda x: int(x["count"]))
            base_src = str(dom_inp["source"])
            if base_src == "RAW_T" or base_src == weak_shared or base_src not in l1_by_id or l1_by_id[base_src].get("factory") is None:
                continue
            method = fobj.get("error_model", {}).get("method", "")
            g0_strs = fobj.get("error_model", {}).get("generator_matrix", {}).get("G0", [])
            can_small_r_3b = (
                (method in ("macwilliams_exact", "small_r_upper_bound") and len(g0_strs) <= 17)
                or (method in ("accepted_tail_upper_bound", "macwilliams_c0_tail_upper_bound") and 1 <= len(g0_strs) <= 14)
            )
            if not can_small_r_3b or not g0_strs:
                continue
            nf = pick_best_asymmetric_t_doping(
                fobj,
                base_src,
                weak_shared,
                k_weak=1,
                switch_to_small_r=(method in ("accepted_tail_upper_bound", "macwilliams_c0_tail_upper_bound")),
            )
            if nf is None:
                continue
            deps = [copy.deepcopy(l1_by_id[base_src]["factory"])]
            if weak_shared != "RAW_T":
                deps.append(copy.deepcopy(l1_by_id[weak_shared]["factory"]))
            if fast_fac_error_fn is not None:
                ce = fast_fac_error_fn(deps + [nf])
                if ce is None or Decimal(str(ce[1])) > TARGET_EPS_1E13:
                    continue
            if verify_factory_fn is not None and not verify_factory_fn({"factories": deps + [nf]}):
                continue
            try:
                nd, nc = swap_factory_in_champion_dag(cand_dag, cand_comp, fid, deps + [nf], track=track)
                # Keep building joint shared pool; check final DAG once all eligible siblings join!
                r_mid = fast_eval_dag_fn(nd, nc)
                if r_mid.get("ok") and Decimal(str(r_mid["eps_routed"])) <= TARGET_EPS_1E13:
                    cand_dag, cand_comp = nd, nc
                    changed_any = True
            except Exception:
                pass
        if changed_any:
            _try_accept(cand_dag, cand_comp, f"pass3b_shared_{weak_shared[:10]}")

    # Pass 3c (F5): Explicit-routing upgrade & multi-tier sensitivity arbitrage
    for fid in [f["id"] for f in best_dag["factories"]]:
        fmap_3c = {f["id"]: f for f in best_dag["factories"]}
        if fid not in fmap_3c:
            continue
        fobj = fmap_3c[fid]
        inps = fobj.get("inputs", [])
        if not inps or all(i.get("source") == "RAW_T" for i in inps):
            continue
        up_f = upgrade_factory_to_explicit_routing(fobj, switch_to_exact_if_small=True, switch_to_small_r=True)
        if up_f is not None:
            deps_u = [
                copy.deepcopy(fmap_3c[i["source"]])
                for i in inps
                if i.get("source") != "RAW_T" and i.get("source") in fmap_3c
            ]
            seen_du: set[str] = set()
            uniq_du: List[Dict[str, Any]] = []
            for df in deps_u:
                if df["id"] not in seen_du:
                    seen_du.add(df["id"])
                    uniq_du.append(df)
            try:
                cd, cc = swap_factory_in_champion_dag(best_dag, best_comp, fid, uniq_du + [up_f], track=track)
                _try_accept(cd, cc, f"pass3c_exrt_{fid[:14]}")
            except Exception:
                pass
        fmap_3c = {f["id"]: f for f in best_dag["factories"]}
        if fid not in fmap_3c:
            continue
        fobj = fmap_3c[fid]
        inps = fobj.get("inputs", [])
        if any(int(i.get("width", 1)) != 1 or i.get("state_type", "T") != "T" for i in inps):
            continue
        n_in = sum(int(i["count"]) for i in inps)
        g0_s = fobj.get("error_model", {}).get("generator_matrix", {}).get("G0", [])
        if not g0_s or len(g0_s) > 17:
            continue
        dom_s = str(max(inps, key=lambda x: int(x["count"]))["source"])
        if dom_s == "RAW_T" or dom_s not in l1_by_id or l1_by_id[dom_s].get("factory") is None:
            continue
        w_cands = [w for w in weak_ids_track if w != dom_s and (w == "RAW_T" or (w in l1_by_id and l1_by_id[w].get("factory") is not None))]
        for wid in w_cands[:2]:
            for kw in (1, 2, 3):
                if kw >= n_in:
                    continue
                ef = pick_best_explicit_routing_t_doping(
                    fobj, [(dom_s, n_in - kw), (wid, kw)],
                    switch_to_exact_if_small=True, switch_to_small_r=True, tag=f"exrt_{wid[:6]}x{kw}",
                )
                if ef is None:
                    continue
                deps_e = [copy.deepcopy(l1_by_id[dom_s]["factory"])]
                if wid != "RAW_T":
                    deps_e.append(copy.deepcopy(l1_by_id[wid]["factory"]))
                if fast_fac_error_fn is not None:
                    ce = fast_fac_error_fn(deps_e + [ef])
                    if ce is None or Decimal(str(ce[1])) > TARGET_EPS_1E13:
                        continue
                if verify_factory_fn is not None and not verify_factory_fn({"factories": deps_e + [ef]}):
                    continue
                try:
                    cd, cc = swap_factory_in_champion_dag(best_dag, best_comp, fid, deps_e + [ef], track=track)
                    if _try_accept(cd, cc, f"pass3c_tier_{fid[:10]}_{wid[:6]}x{kw}"):
                        break
                except Exception:
                    pass

    # Pass 4: Sorted small-m_F batch-granularity mixed splits (`pack_1d_hetero_batches`) when V_buf_top > 50
    vbt_now = Decimal(str(best_rep.get("V_buf_top", "0")))
    if vbt_now > Decimal("50"):
        comp_dem_4, _ = extract_compute_demands(best_comp)
        fmap_4 = {f["id"]: f for f in best_dag["factories"]}
        bid_fid_4 = {b["batch_id"]: b["factory_id"] for b in best_dag["batches"]}
        for stype, dl in sorted(comp_dem_4.items()):
            used_fids = sorted({bid_fid_4[str(ops[0]["batch_id"])] for _tu, ops in dl})
            if len(used_fids) == 1:
                dom_fid = used_fids[0]
                m_dom = int(fmap_4[dom_fid]["outputs"]["m_F"])
                if m_dom <= 2:
                    continue
                d_tot = len(dl)
                smaller_bi = [
                    bi for bi, (_ep, _pb, sb, _wb, mb) in bdl_info_cache.items()
                    if sb == stype and mb < m_dom
                ]
                smaller_bi.sort(key=lambda bi: bdl_info_cache[bi][0])
                for bi in smaller_bi[:5]:
                    s_bdl = extra_bundles[bi]
                    sfac = s_bdl[-1]
                    sid = sfac["id"]
                    m_s = int(sfac["outputs"]["m_F"])
                    if sid in fmap_4:
                        continue
                    b_s_cands = sorted({
                        k for k in (1, 2, 4, max(1, d_tot // (10 * m_s)), max(1, d_tot // (4 * m_s)), max(1, d_tot // (2 * m_s)))
                        if 1 <= k <= d_tot // m_s
                    })
                    for b_s in b_s_cands:
                        rem_d = d_tot - b_s * m_s
                        b_d = (rem_d + m_dom - 1) // m_dom
                        if b_s * m_s + b_d * m_dom < d_tot:
                            continue
                        try:
                            all_facs = list(best_dag["factories"]) + [copy.deepcopy(f) for f in s_bdl if f["id"] not in fmap_4]
                            top_c: Dict[str, int] = defaultdict(int)
                            for st_x, dl_x in comp_dem_4.items():
                                if st_x == stype:
                                    continue
                                bs_seen: Dict[str, set[str]] = defaultdict(set)
                                for _tu, ops_x in dl_x:
                                    ob = str(ops_x[0]["batch_id"])
                                    bs_seen[bid_fid_4[ob]].add(ob)
                                for fx, bset in bs_seen.items():
                                    top_c[fx] += len(bset)
                            top_c[sid] = b_s
                            if b_d > 0:
                                top_c[dom_fid] = b_d
                            cd, cc = rewire_mixed_fleet_dag(best_dag, best_comp, all_facs, dict(top_c), track=track)
                            _try_accept(cd, cc, f"pass4_split_{dom_fid}+{sid}x{b_s}")
                        except Exception:
                            pass

    return {
        "best_dag": best_dag,
        "best_comp": best_comp,
        "best_report": best_rep,
        "baseline_V_total": str(base_rep["V_total"]),
        "best_V_total": str(best_v),
        "improved": best_v < Decimal(str(base_rep["V_total"])),
        "moves": moves_log,
    }
