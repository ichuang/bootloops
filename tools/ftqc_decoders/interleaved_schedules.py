"""Interleaved Z_P-equivariant CPM-PP syndrome-extraction schedules (`Theorem T1.2`).

Compresses sequential `2*L`-tick CPM-PP extraction (`18` circuit ticks on `PP104`) into
interleaved `<= 14`-tick CNOT schedules (`tick_plan`) that simultaneously satisfy:
  1. Single-tick data & ancilla block disjointness (`PARALLEL-TICK-COLLISION` guard),
  2. Exact Heisenberg stabilizer pullback (`LP-CYCLE-COMMUTATION-FAILED` guard),
  3. Full Z_P spacetime DEM cyclic equivariance (`r -> r + s mod P`),
  4. Quantitative mid-round hook reduction (`audit_single_round_hooks`).
Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

import random
from typing import Any, Sequence

# Populated with verified compact interleaved schedules found & audited by search_interleaved_pp_schedules.
INTERLEAVED_PP_SCHEDULES: dict[str, list[list[tuple[str, int, int]]]] = {
    "PP104": [
        [("X", 0, 3), ("X", 1, 1), ("X", 2, 2), ("Z", 0, 6), ("Z", 1, 4), ("Z", 2, 0)],
        [("X", 1, 2), ("X", 2, 4), ("Z", 0, 3), ("Z", 1, 7), ("Z", 2, 5)],
        [("X", 0, 0), ("X", 1, 4), ("X", 2, 1), ("Z", 0, 5), ("Z", 1, 3), ("Z", 2, 6)],
        [("X", 0, 6), ("X", 1, 7), ("X", 2, 5), ("Z", 0, 1), ("Z", 1, 0), ("Z", 2, 2)],
        [("X", 0, 7), ("Z", 0, 2), ("Z", 1, 1), ("Z", 2, 4)],
        [("X", 0, 4), ("X", 1, 5), ("X", 2, 6), ("Z", 1, 2), ("Z", 2, 1)],
        [("X", 0, 5), ("X", 1, 6), ("X", 2, 7), ("Z", 0, 0), ("Z", 2, 3)],
        [("X", 0, 1), ("X", 1, 3), ("X", 2, 0), ("Z", 0, 7), ("Z", 1, 5)],
        [("X", 0, 2), ("X", 1, 0), ("X", 2, 3), ("Z", 0, 4), ("Z", 1, 6), ("Z", 2, 7)],
    ],
    "K4_P31_C1_D6_U5_29": [
        [('X', 0, 3), ('X', 1, 4), ('X', 2, 5), ('Z', 0, 7), ('Z', 1, 0), ('Z', 2, 6)],
        [('X', 0, 7), ('X', 1, 3), ('X', 2, 1), ('Z', 0, 0), ('Z', 1, 4), ('Z', 2, 2)],
        [('X', 0, 4), ('X', 1, 2), ('X', 2, 6), ('Z', 0, 3), ('Z', 1, 7), ('Z', 2, 1)],
        [('X', 0, 6), ('X', 1, 7), ('X', 2, 0), ('Z', 0, 1), ('Z', 1, 5), ('Z', 2, 4)],
        [('X', 1, 0), ('X', 2, 7), ('Z', 0, 6), ('Z', 1, 3), ('Z', 2, 5)],
        [('X', 0, 0), ('X', 1, 5), ('X', 2, 2), ('Z', 0, 4), ('Z', 1, 1), ('Z', 2, 3)],
        [('X', 0, 2), ('X', 1, 1), ('Z', 0, 5)],
        [('X', 0, 5), ('X', 1, 6), ('X', 2, 4), ('Z', 1, 2), ('Z', 2, 7)],
        [('X', 0, 1), ('X', 2, 3), ('Z', 0, 2), ('Z', 1, 6), ('Z', 2, 0)],
    ],
}


def _extract_cpm_meta(code: Any) -> tuple[int, int, list[list[int]], list[list[int]], int, int]:
    from ftqc_decoders.cluster_cert import RefusalError

    cpm = (getattr(code, "meta", {}) or {}).get("cpm_pp")
    if not isinstance(cpm, dict):
        raise RefusalError("UNSUPPORTED-LP-CODE", f"Code {getattr(code, 'name', code)!r} lacks cpm_pp metadata")
    lift_p = int(cpm["lift"])
    num_l = int(cpm["L"])
    ex = [[int(s) % lift_p for s in row] for row in cpm["ex_shifts"]]
    ez = [[int(s) % lift_p for s in row] for row in cpm["ez_shifts"]]
    return lift_p, num_l, ex, ez, len(ex), len(ez)


def _canonicalize_tick_plan(
    tick_plan: Sequence[Sequence[tuple[str, int, int]]],
    jx: int,
    jz: int,
    num_l: int,
) -> list[list[tuple[str, int, int]]]:
    from ftqc_decoders.cluster_cert import RefusalError

    if not tick_plan:
        raise RefusalError("INVALID-SCHEDULE", "tick_plan must contain at least one tick")

    seen_ops: set[tuple[str, int, int]] = set()
    clean_plan: list[list[tuple[str, int, int]]] = []

    for t_idx, raw_tick in enumerate(tick_plan):
        used_data: set[int] = set()
        used_x_chk: set[int] = set()
        used_z_chk: set[int] = set()
        clean_tick: list[tuple[str, int, int]] = []
        for item in raw_tick:
            if not isinstance(item, (tuple, list)) or len(item) != 3:
                raise RefusalError("INVALID-SCHEDULE", f"Malformed op {item!r} at tick {t_idx}")
            kind_raw, chk_raw, dat_raw = item
            kind = str(kind_raw).upper()
            if kind not in ("X", "Z"):
                raise RefusalError("INVALID-SCHEDULE", f"Invalid op kind {kind_raw!r} at tick {t_idx}")
            chk_b = int(chk_raw)
            dat_b = int(dat_raw)
            max_chk = jx if kind == "X" else jz
            if not (0 <= chk_b < max_chk) or not (0 <= dat_b < num_l):
                raise RefusalError(
                    "INVALID-SCHEDULE",
                    f"Out-of-range block index ({kind}, {chk_b}, {dat_b}) at tick {t_idx}",
                )
            if dat_b in used_data:
                raise RefusalError(
                    "PARALLEL-TICK-COLLISION",
                    f"Data block {dat_b} touched multiple times in tick {t_idx}",
                )
            used_data.add(dat_b)
            if kind == "X":
                if chk_b in used_x_chk:
                    raise RefusalError(
                        "PARALLEL-TICK-COLLISION",
                        f"X ancilla block {chk_b} touched multiple times in tick {t_idx}",
                    )
                used_x_chk.add(chk_b)
            else:
                if chk_b in used_z_chk:
                    raise RefusalError(
                        "PARALLEL-TICK-COLLISION",
                        f"Z ancilla block {chk_b} touched multiple times in tick {t_idx}",
                    )
                used_z_chk.add(chk_b)

            op = (kind, chk_b, dat_b)
            if op in seen_ops:
                raise RefusalError("INVALID-SCHEDULE", f"Duplicate block-CNOT coupling {op!r}")
            seen_ops.add(op)
            clean_tick.append(op)
        if clean_tick:
            clean_plan.append(clean_tick)

    expected = {("X", i, b) for i in range(jx) for b in range(num_l)} | {
        ("Z", j, b) for j in range(jz) for b in range(num_l)
    }
    if seen_ops != expected:
        missing = sorted(expected - seen_ops)[:5]
        raise RefusalError("INVALID-SCHEDULE", f"Incomplete tick_plan missing couplings e.g. {missing!r}")
    return clean_plan


def _plan_to_round_layers(
    clean_plan: Sequence[Sequence[tuple[str, int, int]]],
    lift_p: int,
    ex: Sequence[Sequence[int]],
    ez: Sequence[Sequence[int]],
    x_anc0: int,
    z_anc0: int,
) -> list[list[tuple[str, int, int]]]:
    round_layers: list[list[tuple[str, int, int]]] = []
    for tick in clean_plan:
        layer: list[tuple[str, int, int]] = []
        for kind, chk_b, dat_b in tick:
            if kind == "X":
                sh = ex[chk_b][dat_b]
                for r in range(lift_p):
                    aq = x_anc0 + chk_b * lift_p + r
                    dq = dat_b * lift_p + ((r - sh) % lift_p)
                    layer.append(("CX", aq, dq))
            else:
                sh = ez[chk_b][dat_b]
                for r in range(lift_p):
                    aq = z_anc0 + chk_b * lift_p + r
                    dq = dat_b * lift_p + ((r - sh) % lift_p)
                    layer.append(("CX", dq, aq))
        round_layers.append(layer)
    return round_layers


def _sequential_plan(jx: int, jz: int, num_l: int, px: Sequence[int], pz: Sequence[int]) -> list[list[tuple[str, int, int]]]:
    plan: list[list[tuple[str, int, int]]] = []
    for t in range(num_l):
        plan.append([("X", i, int(px[(t + i) % num_l])) for i in range(jx)])
    for t in range(num_l):
        plan.append([("Z", j, int(pz[(t + j) % num_l])) for j in range(jz)])
    return plan


def build_interleaved_pp_round_layers(
    code_spec: Any,
    tick_plan: Sequence[Sequence[tuple[str, int, int]]] | None = None,
    *,
    bad_hook: bool = False,
    verify: bool = True,
) -> dict[str, Any]:
    """Build and verify a Z_P-equivariant interleaved CPM-PP CNOT schedule.

    Checks single-tick disjointness (`PARALLEL-TICK-COLLISION`), exact stabilizer pullback
    (`LP-CYCLE-COMMUTATION-FAILED`) when `verify=True and not bad_hook`, and single-round
    hook counts via `audit_single_round_hooks`.
    """
    from ftqc_codes import codes as fc_codes
    from ftqc_decoders import lp_schedules

    from ftqc_codes.uhr_css import load_uhr_css_code

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    lift_p, num_l, ex, ez, jx, jz = _extract_cpm_meta(code)

    n = int(code.n)
    x_anc0 = n
    z_anc0 = n + len(code.hx)
    total_q = n + len(code.hx) + len(code.hz)

    used_source = "explicit_tick_plan"
    if tick_plan is not None:
        clean_plan = _canonicalize_tick_plan(tick_plan, jx, jz, num_l)
    else:
        cname_u = str(getattr(code, "name", "")).upper()
        if not bad_hook and cname_u in INTERLEAVED_PP_SCHEDULES:
            clean_plan = _canonicalize_tick_plan(INTERLEAVED_PP_SCHEDULES[cname_u], jx, jz, num_l)
            used_source = f"registry:{cname_u}"
        elif not bad_hook:
            # Fast bounded search for compact interleaved schedule; fall back to UHR strengthened order if none <= 2*L-2
            cands = search_interleaved_pp_schedules(
                code,
                max_ticks=max(jx + jz, 2 * num_l - 2),
                max_solutions=1,
                max_restarts=16,
                steps_per_restart=1500,
                seed=0,
            )
            if cands:
                clean_plan = cands[0]["tick_plan"]
                used_source = "auto_search"
            else:
                uhr_sp = lp_schedules.UHR_STRENGTHENED_TERM_ORDERS.get(cname_u)
                if uhr_sp and "perm_x" in uhr_sp and "perm_z" in uhr_sp:
                    clean_plan = _sequential_plan(jx, jz, num_l, uhr_sp["perm_x"], uhr_sp["perm_z"])
                    used_source = "fallback_uhr_sequential"
                else:
                    base = list(range(num_l))
                    clean_plan = _sequential_plan(jx, jz, num_l, base, base)
                    used_source = "fallback_sequential"
        else:
            base = list(range(num_l))
            bad_px = [base[(3 * k + 1) % num_l] for k in range(num_l)] if num_l % 3 != 0 else list(reversed(base))
            clean_plan = _sequential_plan(jx, jz, num_l, bad_px, bad_px)
            used_source = "bad_hook_sequential"

    if bad_hook and tick_plan is not None:
        clean_plan = list(reversed(clean_plan))

    round_layers = _plan_to_round_layers(clean_plan, lift_p, ex, ez, x_anc0, z_anc0)
    if verify and not bad_hook:
        lp_schedules.verify_round_pullback(round_layers, code, x_anc0, z_anc0, total_q)

    hook_audit = lp_schedules.audit_single_round_hooks(round_layers, code, x_anc0, z_anc0)
    return {
        "schema": "ftqc_uhr_interleaved_schedule-1",
        "code": code.name,
        "lift_p": lift_p,
        "L": num_l,
        "depth_cnots": len(round_layers),
        "circuit_ticks_per_round": len(round_layers) + 2,
        "schedule_source": used_source,
        "pullback_verified": bool(verify and not bad_hook),
        "hook_audit": hook_audit,
        "tick_plan": clean_plan,
        "round_layers": round_layers,
    }


def search_interleaved_pp_schedules(
    code_spec: Any,
    *,
    max_ticks: int = 14,
    min_ticks: int | None = None,
    max_solutions: int = 8,
    max_restarts: int = 64,
    steps_per_restart: int = 4000,
    seed: int = 0,
) -> list[dict[str, Any]]:
    """Search for collision-free, Z_P-equivariant interleaved CPM-PP schedules of depth <= `max_ticks`.

    Exploits exact Heisenberg pullback equivalence (`sum_{b : t_Z(j,b) < t_X(i,b)} x^{ez[j][b]-ex[i][b]} == 0`)
    to maintain exact zero-bleed feasibility while optimizing `(depth_cnots, max_reduced_hook, max_raw_hook)`.
    """
    from ftqc_decoders import lp_schedules
    from ftqc_codes.uhr_css import load_uhr_css_code

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    lift_p, num_l, ex, ez, jx, jz = _extract_cpm_meta(code)
    n = int(code.n)
    x_anc0 = n
    z_anc0 = n + len(code.hx)
    total_q = n + len(code.hx) + len(code.hz)

    t_lo = max(num_l, jx + jz) if min_ticks is None else max(num_l, int(min_ticks))
    t_hi = max(t_lo, int(max_ticks))
    rng = random.Random(int(seed))

    # Precompute shift-difference bit (1 << delta) for every (X_i, Z_j, b)
    diff_bit = [
        [[1 << ((ez[j][b] - ex[i][b]) % lift_p) for b in range(num_l)] for j in range(jz)]
        for i in range(jx)
    ]

    solutions: list[dict[str, Any]] = []
    seen_plans: set[tuple[tuple[tuple[str, int, int], ...], ...]] = set()

    for n_ticks in range(t_lo, t_hi + 1):
        if len(solutions) >= max_solutions:
            break
        for _restart in range(max_restarts):
            if len(solutions) >= max_solutions:
                break
            # Build random collision-free bipartite schedule over n_ticks via Latin + cyclic shift offset
            # Row r in 0..jx+jz-1 gets distinct ticks [0..num_l-1] shifted modulo n_ticks -> guaranteed collision-free
            # when n_ticks >= num_l and offsets staggered or greedy color assignment!
            t_x = [[-1] * num_l for _ in range(jx)]
            t_z = [[-1] * num_l for _ in range(jz)]
            data_used = [[False] * num_l for _ in range(n_ticks)]
            row_used = [[False] * (jx + jz) for _ in range(n_ticks)]

            # Construct initial collision-free timetable greedily (Hall's marriage / randomized retry)
            edges = [("X", i, b) for i in range(jx) for b in range(num_l)] + [
                ("Z", j, b) for j in range(jz) for b in range(num_l)
            ]
            ok_init = False
            for _att in range(24):
                rng.shuffle(edges)
                for tt in range(n_ticks):
                    for bb in range(num_l):
                        data_used[tt][bb] = False
                    for rr in range(jx + jz):
                        row_used[tt][rr] = False
                placed = True
                for kind, chk_b, dat_b in edges:
                    r_id = chk_b if kind == "X" else (jx + chk_b)
                    cands = [
                        tt
                        for tt in range(n_ticks)
                        if (not data_used[tt][dat_b]) and (not row_used[tt][r_id])
                    ]
                    if not cands:
                        placed = False
                        break
                    # Small load bias encourages spread (pure integer tie-break)
                    tt = min(cands, key=lambda u: (sum(data_used[u]), rng.getrandbits(32)))
                    data_used[tt][dat_b] = True
                    row_used[tt][r_id] = True
                    if kind == "X":
                        t_x[chk_b][dat_b] = tt
                    else:
                        t_z[chk_b][dat_b] = tt
                if placed:
                    ok_init = True
                    break
            if not ok_init:
                continue

            bleed = [[0] * jz for _ in range(jx)]
            for i in range(jx):
                for j in range(jz):
                    acc = 0
                    for b in range(num_l):
                        if t_z[j][b] < t_x[i][b]:
                            acc ^= diff_bit[i][j][b]
                    bleed[i][j] = acc
            cur_cost = sum(bleed[i][j].bit_count() for i in range(jx) for j in range(jz))

            def _move_x(i_idx: int, b_idx: int, new_t: int) -> None:
                nonlocal cur_cost
                old_t = t_x[i_idx][b_idx]
                if old_t == new_t:
                    return
                for j_idx in range(jz):
                    tz = t_z[j_idx][b_idx]
                    was_before = tz < old_t
                    now_before = tz < new_t
                    if was_before != now_before:
                        cur_cost -= bleed[i_idx][j_idx].bit_count()
                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b_idx]
                        cur_cost += bleed[i_idx][j_idx].bit_count()
                data_used[old_t][b_idx] = False
                row_used[old_t][i_idx] = False
                data_used[new_t][b_idx] = True
                row_used[new_t][i_idx] = True
                t_x[i_idx][b_idx] = new_t

            def _move_z(j_idx: int, b_idx: int, new_t: int) -> None:
                nonlocal cur_cost
                old_t = t_z[j_idx][b_idx]
                if old_t == new_t:
                    return
                r_id = jx + j_idx
                for i_idx in range(jx):
                    tx = t_x[i_idx][b_idx]
                    was_before = old_t < tx
                    now_before = new_t < tx
                    if was_before != now_before:
                        cur_cost -= bleed[i_idx][j_idx].bit_count()
                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b_idx]
                        cur_cost += bleed[i_idx][j_idx].bit_count()
                data_used[old_t][b_idx] = False
                row_used[old_t][r_id] = False
                data_used[new_t][b_idx] = True
                row_used[new_t][r_id] = True
                t_z[j_idx][b_idx] = new_t

            for step in range(steps_per_restart):
                if cur_cost == 0:
                    break
                # Pick random op to move to free tick or swap two ticks within same row (preserving row usage!)
                if rng.randrange(2) == 0:
                    is_x = rng.randrange(jx + jz) < jx
                    if is_x:
                        i_idx = rng.randrange(jx)
                        b_idx = rng.randrange(num_l)
                        free_ts = [tt for tt in range(n_ticks) if (not data_used[tt][b_idx]) and (not row_used[tt][i_idx])]
                        if not free_ts:
                            continue
                        old_t = t_x[i_idx][b_idx]
                        old_cost = cur_cost
                        nt = free_ts[rng.randrange(len(free_ts))]
                        _move_x(i_idx, b_idx, nt)
                        if cur_cost > old_cost and rng.randrange(8) != 0:
                            _move_x(i_idx, b_idx, old_t)
                    else:
                        j_idx = rng.randrange(jz)
                        b_idx = rng.randrange(num_l)
                        r_id = jx + j_idx
                        free_ts = [tt for tt in range(n_ticks) if (not data_used[tt][b_idx]) and (not row_used[tt][r_id])]
                        if not free_ts:
                            continue
                        old_t = t_z[j_idx][b_idx]
                        old_cost = cur_cost
                        nt = free_ts[rng.randrange(len(free_ts))]
                        _move_z(j_idx, b_idx, nt)
                        if cur_cost > old_cost and rng.randrange(8) != 0:
                            _move_z(j_idx, b_idx, old_t)
                else:
                    # Swap tick of two ops on the same check row if their data blocks are mutually free at swapped ticks
                    is_x = rng.randrange(jx + jz) < jx
                    b1 = rng.randrange(num_l)
                    b2 = (b1 + 1 + rng.randrange(num_l - 1)) % num_l
                    if is_x:
                        i_idx = rng.randrange(jx)
                        t1, t2 = t_x[i_idx][b1], t_x[i_idx][b2]
                        if (not data_used[t2][b1]) and (not data_used[t1][b2]):
                            old_cost = cur_cost
                            # Swap temporarily via row freeing not needed on same row
                            for j_idx in range(jz):
                                tz1, tz2 = t_z[j_idx][b1], t_z[j_idx][b2]
                                d1 = (tz1 < t1) ^ (tz1 < t2)
                                d2 = (tz2 < t2) ^ (tz2 < t1)
                                if d1 or d2:
                                    cur_cost -= bleed[i_idx][j_idx].bit_count()
                                    if d1:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b1]
                                    if d2:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b2]
                                    cur_cost += bleed[i_idx][j_idx].bit_count()
                            if cur_cost <= old_cost or rng.randrange(12) == 0:
                                data_used[t1][b1] = False
                                data_used[t2][b2] = False
                                data_used[t2][b1] = True
                                data_used[t1][b2] = True
                                t_x[i_idx][b1] = t2
                                t_x[i_idx][b2] = t1
                            else:
                                # Undo bleed
                                for j_idx in range(jz):
                                    tz1, tz2 = t_z[j_idx][b1], t_z[j_idx][b2]
                                    d1 = (tz1 < t1) ^ (tz1 < t2)
                                    d2 = (tz2 < t2) ^ (tz2 < t1)
                                    if d1:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b1]
                                    if d2:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b2]
                                cur_cost = old_cost
                    else:
                        j_idx = rng.randrange(jz)
                        t1, t2 = t_z[j_idx][b1], t_z[j_idx][b2]
                        if (not data_used[t2][b1]) and (not data_used[t1][b2]):
                            old_cost = cur_cost
                            for i_idx in range(jx):
                                tx1, tx2 = t_x[i_idx][b1], t_x[i_idx][b2]
                                d1 = (t1 < tx1) ^ (t2 < tx1)
                                d2 = (t2 < tx2) ^ (t1 < tx2)
                                if d1 or d2:
                                    cur_cost -= bleed[i_idx][j_idx].bit_count()
                                    if d1:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b1]
                                    if d2:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b2]
                                    cur_cost += bleed[i_idx][j_idx].bit_count()
                            if cur_cost <= old_cost or rng.randrange(12) == 0:
                                data_used[t1][b1] = False
                                data_used[t2][b2] = False
                                data_used[t2][b1] = True
                                data_used[t1][b2] = True
                                t_z[j_idx][b1] = t2
                                t_z[j_idx][b2] = t1
                            else:
                                for i_idx in range(jx):
                                    tx1, tx2 = t_x[i_idx][b1], t_x[i_idx][b2]
                                    d1 = (t1 < tx1) ^ (t2 < tx1)
                                    d2 = (t2 < tx2) ^ (t1 < tx2)
                                    if d1:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b1]
                                    if d2:
                                        bleed[i_idx][j_idx] ^= diff_bit[i_idx][j_idx][b2]
                                cur_cost = old_cost

            if cur_cost == 0:
                ticks_out: list[list[tuple[str, int, int]]] = [[] for _ in range(n_ticks)]
                for i_idx in range(jx):
                    for b_idx in range(num_l):
                        ticks_out[t_x[i_idx][b_idx]].append(("X", i_idx, b_idx))
                for j_idx in range(jz):
                    for b_idx in range(num_l):
                        ticks_out[t_z[j_idx][b_idx]].append(("Z", j_idx, b_idx))
                clean = _canonicalize_tick_plan([t for t in ticks_out if t], jx, jz, num_l)
                sig = tuple(tuple(sorted(t)) for t in clean)
                if sig in seen_plans:
                    continue
                seen_plans.add(sig)
                rl = _plan_to_round_layers(clean, lift_p, ex, ez, x_anc0, z_anc0)
                lp_schedules.verify_round_pullback(rl, code, x_anc0, z_anc0, total_q)
                ha = lp_schedules.audit_single_round_hooks(rl, code, x_anc0, z_anc0)
                solutions.append({
                    "code": code.name,
                    "depth_cnots": len(clean),
                    "circuit_ticks_per_round": len(clean) + 2,
                    "max_reduced_hook_weight": max(ha["max_reduced_x_hook_weight"], ha["max_reduced_z_hook_weight"]),
                    "max_raw_hook_weight": max(ha["max_raw_x_hook_weight"], ha["max_raw_z_hook_weight"]),
                    "hook_audit": ha,
                    "tick_plan": clean,
                })

    solutions.sort(
        key=lambda d: (
            d["depth_cnots"],
            d["max_reduced_hook_weight"],
            d["max_raw_hook_weight"],
        )
    )
    return solutions[:max_solutions]


def search_exact_symmetric_pp_schedules(
    code_spec: Any,
    *,
    depth_cnots: int,
    max_solutions: int = 1,
    cadical_bin: str = "cadical",
    timeout_sec: int = 120,
    verify: bool = True,
) -> dict[str, Any]:
    """Exact SAT search for Z_P-equivariant interleaved CPM-PP schedules at fixed `depth_cnots`.

    Uses zero symmetry breaking because layer permutations do NOT preserve the Heisenberg
    commutation ordering predicate `t_Z(j, b) < t_X(i, b)`. Requires an external `cadical`
    binary on PATH (or passed via `cadical_bin`). Returns BootLoops-verified schedules
    with zero IEEE-754 floats.
    """
    import os
    import pathlib
    import shutil
    import subprocess
    import tempfile
    from ftqc_decoders import lp_schedules
    from ftqc_decoders.cluster_cert import RefusalError
    from ftqc_codes.uhr_css import load_uhr_css_code

    resolved_bin = shutil.which(cadical_bin) if "/" not in cadical_bin else cadical_bin
    if not resolved_bin or not os.access(resolved_bin, os.X_OK):
        raise RefusalError("MISSING-SOLVER", f"Executable cadical binary not found: {cadical_bin!r}")

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    lift_p, num_l, ex, ez, jx, jz = _extract_cpm_meta(code)
    t_cnt = int(depth_cnots)
    if t_cnt < max(num_l, jx + jz):
        raise RefusalError("INVALID-SCHEDULE", f"depth_cnots={t_cnt} below degree lower bound {max(num_l, jx + jz)}")

    groups: list[tuple[int, int, int, list[int]]] = []
    for i in range(jx):
        for j in range(jz):
            by_d: dict[int, list[int]] = {}
            for b in range(num_l):
                d = (ez[j][b] - ex[i][b]) % lift_p
                by_d.setdefault(d, []).append(b)
            for d, bs in sorted(by_d.items()):
                if len(bs) % 2 != 0:
                    raise RefusalError("INVALID-SCHEDULE", f"Odd residue multiplicity for ({i},{j}) d={d}")
                groups.append((i, j, d, bs))

    n_vars = 0

    def new_var() -> int:
        nonlocal n_vars
        n_vars += 1
        return n_vars

    x_var = [[[new_var() for _t in range(t_cnt)] for _b in range(num_l)] for _i in range(jx)]
    z_var = [[[new_var() for _t in range(t_cnt)] for _b in range(num_l)] for _j in range(jz)]
    lt_var = [[[new_var() for _b in range(num_l)] for _j in range(jz)] for _i in range(jx)]
    clauses: list[list[int]] = []

    def add_amo(vs: list[int]) -> None:
        for a in range(len(vs)):
            for b in range(a + 1, len(vs)):
                clauses.append([-vs[a], -vs[b]])

    for i in range(jx):
        for b in range(num_l):
            vs = [x_var[i][b][t] for t in range(t_cnt)]
            clauses.append(vs)
            add_amo(vs)
    for j in range(jz):
        for b in range(num_l):
            vs = [z_var[j][b][t] for t in range(t_cnt)]
            clauses.append(vs)
            add_amo(vs)
    for i in range(jx):
        for t in range(t_cnt):
            add_amo([x_var[i][b][t] for b in range(num_l)])
    for j in range(jz):
        for t in range(t_cnt):
            add_amo([z_var[j][b][t] for b in range(num_l)])
    for b in range(num_l):
        for t in range(t_cnt):
            add_amo([x_var[i][b][t] for i in range(jx)] + [z_var[j][b][t] for j in range(jz)])
    for i in range(jx):
        for j in range(jz):
            for b in range(num_l):
                lv = lt_var[i][j][b]
                for tz in range(t_cnt):
                    zv = z_var[j][b][tz]
                    for tx in range(t_cnt):
                        if tz < tx:
                            clauses.append([-zv, -x_var[i][b][tx], lv])
                        elif tx < tz:
                            clauses.append([-zv, -x_var[i][b][tx], -lv])
    for _i, _j, _d, bs in groups:
        vs = [lt_var[_i][_j][b] for b in bs]
        if len(vs) == 2:
            a, b = vs
            clauses.append([-a, b])
            clauses.append([a, -b])
        else:
            cur = vs[0]
            for nxt in vs[1:-1]:
                aux = new_var()
                clauses.append([-cur, -nxt, -aux])
                clauses.append([-cur, nxt, aux])
                clauses.append([cur, -nxt, aux])
                clauses.append([cur, nxt, -aux])
                cur = aux
            last = vs[-1]
            clauses.append([-cur, last])
            clauses.append([cur, -last])

    n = int(code.n)
    x_anc0 = n
    z_anc0 = n + len(code.hx)
    total_q = n + len(code.hx) + len(code.hz)
    extra_blocks: list[list[int]] = []
    solutions: list[dict[str, Any]] = []
    status = "UNSAT"

    with tempfile.TemporaryDirectory(prefix="pp_sat_") as td:
        cnf_path = pathlib.Path(os.path.join(td, "inst.cnf"))
        for _idx in range(max(1, int(max_solutions))):
            tot = len(clauses) + len(extra_blocks)
            with cnf_path.open("w", encoding="utf-8") as fh:
                fh.write(f"p cnf {n_vars} {tot}\n")
                for cl in clauses:
                    fh.write(" ".join(str(x) for x in cl) + " 0\n")
                for cl in extra_blocks:
                    fh.write(" ".join(str(x) for x in cl) + " 0\n")
            proc = subprocess.run(
                [resolved_bin, str(cnf_path)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=int(timeout_sec),
            )
            st_line = ""
            vals = [False] * (n_vars + 1)
            for ln in proc.stdout.splitlines():
                if ln.startswith("s "):
                    st_line = ln[2:].strip()
                elif ln.startswith("v "):
                    for tok in ln[2:].split():
                        lit = int(tok)
                        if lit != 0 and abs(lit) <= n_vars:
                            vals[abs(lit)] = lit > 0
            if st_line == "UNSATISFIABLE":
                status = "SAT" if solutions else "UNSAT"
                break
            if st_line != "SATISFIABLE":
                raise RefusalError("SOLVER-FAILED", f"Unexpected cadical status: {st_line!r}")
            status = "SAT"
            ticks: list[list[tuple[str, int, int]]] = [[] for _ in range(t_cnt)]
            block_cl: list[int] = []
            for i in range(jx):
                for b in range(num_l):
                    for t in range(t_cnt):
                        if vals[x_var[i][b][t]]:
                            ticks[t].append(("X", i, b))
                            block_cl.append(-x_var[i][b][t])
            for j in range(jz):
                for b in range(num_l):
                    for t in range(t_cnt):
                        if vals[z_var[j][b][t]]:
                            ticks[t].append(("Z", j, b))
                            block_cl.append(-z_var[j][b][t])
            clean = _canonicalize_tick_plan([t for t in ticks if t], jx, jz, num_l)
            rl = _plan_to_round_layers(clean, lift_p, ex, ez, x_anc0, z_anc0)
            if verify:
                lp_schedules.verify_round_pullback(rl, code, x_anc0, z_anc0, total_q)
            ha = lp_schedules.audit_single_round_hooks(rl, code, x_anc0, z_anc0)
            solutions.append({
                "code": code.name,
                "depth_cnots": len(clean),
                "circuit_ticks_per_round": len(clean) + 2,
                "max_reduced_hook_weight": max(ha["max_reduced_x_hook_weight"], ha["max_reduced_z_hook_weight"]),
                "max_raw_hook_weight": max(ha["max_raw_x_hook_weight"], ha["max_raw_z_hook_weight"]),
                "hook_audit": ha,
                "tick_plan": clean,
            })
            extra_blocks.append(block_cl)

    return {
        "schema": "ftqc_exact_symmetric_pp_sat-1",
        "code": code.name,
        "depth_cnots": t_cnt,
        "symmetry_breaking": "NONE",
        "n_vars": n_vars,
        "n_clauses": len(clauses),
        "status": status,
        "n_solutions": len(solutions),
        "solutions": solutions,
    }
