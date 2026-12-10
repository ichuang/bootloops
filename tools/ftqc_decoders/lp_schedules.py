"""Group-algebraic, Lifted-Product, and Mitten syndrome-extraction schedules.

Provides collision-free, stabilizer-pullback-verified memory circuits (`schedule="group_lp"`),
hook-weight auditing, and spacetime DEM automorphism lifting for:
  1. Two-Block Group Algebra (`two_block_ga`) codes: Abelian Generalized Bicycle (`gb30`,
     `gb62`, `gb126`, `gb254`, `gb210`) and non-Abelian 2BGA (`na2bga_72`, ...), using
     7-CNOT-tick parallel interleaved layers (`bad_hook=True` aligns naive un-interleaved hooks).
  2. Cyclic Lifted-Product (`lifted_product`) codes: 3x3 single-monomial Radial / LP codes
     (`radial90`, `radial198`, `bb144_lp3x3`, ...) using collision-free 12-tick (6+6)
     Latin-square bipartite scheduling, plus general rectangular block-bijective layers.
  3. Non-Abelian Group Lifted-Product (`group_lifted_product`) Mitten codes (`mitten150`–
     `mitten540`): 24-layer hook-free X-then-Z schedule interleaving `(D1,D2)` and `(D3,D4)`
     pairs before bridge block `D5` (derived from `arXiv:2607.28795` / `a7b/yarn`).

Zero integer/floating-point drift: zero `float` literals or identifiers appear in this module.
"""

from __future__ import annotations

from typing import Any, Sequence

from .decimal_bounds import RefusalError
from .dem import DecodingProblem, bit_positions


PINNACLE_SAFE_TERM_ORDERS: dict[str, dict[str, Any]] = {
    "gb30": {"perm_a": (0, 1, 2), "perm_b": (0, 1, 2), "verified_d_circ": 4},
    "gb62": {"perm_a": (0, 1, 2), "perm_b": (0, 2, 1), "verified_d_circ": 6},
    "gb126": {"perm_a": (0, 1, 2), "perm_b": (0, 2, 1), "verified_d_circ": None},
    "gb210": {"perm_a": (0, 1, 2), "perm_b": (0, 2, 1), "verified_d_circ": None},
    "gb254": {"perm_a": (0, 1, 2), "perm_b": (0, 2, 1), "verified_d_circ": None},
    "na2bga_72": {"perm_a": (1, 0, 2), "perm_b": (2, 1, 0), "verified_d_circ": 5},
    "na2bga_80": {"perm_a": (0, 1, 2, 3), "perm_b": (2, 1, 0, 3), "verified_d_circ": None},
    "na2bga_96": {"perm_a": (3, 2, 1, 0), "perm_b": (0, 1, 3, 2), "verified_d_circ": None},
}

CPM_PP_SAFE_BLOCK_ORDERS: dict[str, dict[str, Any]] = {
    "PP104": {
        "perm_x": (0, 1, 2, 3, 4, 5, 6, 7),
        "perm_z": (0, 1, 2, 3, 4, 5, 6, 7),
        "bad_perm_x": (1, 4, 5, 6, 3, 7, 2, 0),
        "bad_perm_z": (1, 4, 5, 6, 3, 7, 2, 0),
    },
    "PP184": {
        "perm_x": (0, 1, 2, 3, 4, 5, 6, 7),
        "perm_z": (0, 1, 2, 3, 4, 5, 6, 7),
        "bad_perm_x": (1, 4, 5, 6, 3, 7, 2, 0),
        "bad_perm_z": (1, 4, 5, 6, 3, 7, 2, 0),
    },
    "PP232": {
        "perm_x": (0, 1, 2, 3, 4, 5, 6, 7),
        "perm_z": (0, 1, 2, 3, 4, 5, 6, 7),
        "bad_perm_x": (1, 4, 5, 6, 3, 7, 2, 0),
        "bad_perm_z": (1, 4, 5, 6, 3, 7, 2, 0),
    },
    "PP248": {
        "perm_x": (0, 1, 2, 3, 4, 5, 6, 7),
        "perm_z": (0, 1, 2, 3, 4, 5, 6, 7),
        "bad_perm_x": (1, 4, 5, 6, 3, 7, 2, 0),
        "bad_perm_z": (1, 4, 5, 6, 3, 7, 2, 0),
    },
    "PP256": {
        "perm_x": (0, 1, 7, 3, 2, 5, 6, 4),
        "perm_z": (3, 6, 2, 4, 1, 0, 7, 5),
        "bad_perm_x": (4, 6, 5, 0, 3, 7, 2, 1),
        "bad_perm_z": (1, 2, 7, 0, 3, 6, 4, 5),
    },
}

UHR_STRENGTHENED_TERM_ORDERS: dict[str, dict[str, Any]] = {
    "PP104": {
        "perm_x": (5, 7, 0, 4, 1, 3, 2, 6),
        "perm_z": (5, 4, 0, 3, 1, 6, 2, 7),
        "verified_f1": 0,
        "verified_f2": 0,
        "trial": 47,
    },
    "na2bga_60": {
        "perm_a": (0, 3, 2, 1),
        "perm_b": (3, 0, 1, 2),
        "verified_f1": 0,
        "verified_f2_x": 0,
        "verified_f2_z": 15,
        "trial": 138,
    },
}

MITTEN_SAFE_LAYER_ELEMENTS: dict[str, dict[str, Any]] = {
    "mitten150": {
        "a0_x": (23, 14, 0),
        "a1_x": (11, 2, 0),
        "b0_x": (24, 20, 7),
        "b1_x": (0, 29, 2),
        "b0_z": (7, 24, 20),
        "b1_z": (2, 0, 29),
        "a0_z": (0, 14, 23),
        "a1_z": (0, 2, 11),
    },
}


def verify_round_pullback(
    round_cnot_layers: Sequence[Sequence[tuple[str, int, int]]],
    code: Any,
    x_anc0: int,
    z_anc0: int,
    total_q: int,
) -> None:
    """Verify exact single-round Heisenberg pullback of X and Z ancillas onto data checks.

    Refuses with `LP-CYCLE-COMMUTATION-FAILED` if any check pulls back to a different
    data bitmask or bleeds into the opposite ancilla block.
    """
    n = int(code.n)
    cnots_rev = [op for tick in reversed(round_cnot_layers) for op in tick]
    data_mask = (1 << n) - 1
    for is_x, rows, anc0, flo, fhi in (
        (True, code.hx, x_anc0, z_anc0, total_q),
        (False, code.hz, z_anc0, x_anc0, z_anc0),
    ):
        forb_mask = ((1 << fhi) - 1) ^ ((1 << flo) - 1)
        for j, row in enumerate(rows):
            mask = 1 << (anc0 + j)
            for _op, ctrl, targ in cnots_rev:
                src, dst = (ctrl, targ) if is_x else (targ, ctrl)
                if (mask >> src) & 1:
                    mask ^= 1 << dst
            if (mask & data_mask) != int(row) or (mask & forb_mask) != 0:
                kind = "X" if is_x else "Z"
                raise RefusalError(
                    "LP-CYCLE-COMMUTATION-FAILED",
                    f"Group-LP schedule failed stabilizer pullback at {kind} check {j}",
                )


def audit_single_round_hooks(
    round_cnot_layers: Sequence[Sequence[tuple[str, int, int]]],
    code: Any,
    x_anc0: int,
    z_anc0: int,
) -> dict[str, Any]:
    """Propagate every single mid-round ancilla fault to its residual data-qubit hook vector."""
    n = int(code.n)
    nx = len(code.hx)
    nz = len(code.hz)
    data_mask = (1 << n) - 1
    layers = [list(t) for t in round_cnot_layers]
    max_raw_x = 0
    max_red_x = 0
    max_raw_z = 0
    max_red_z = 0
    x_hooks: set[int] = set()
    z_hooks: set[int] = set()

    for cut in range(1, len(layers)):
        tail = [op for t in layers[cut:] for op in t]
        for j, chk in enumerate(code.hx):
            mask = 1 << (x_anc0 + j)
            for _op, ctrl, targ in tail:
                if (mask >> ctrl) & 1:
                    mask ^= 1 << targ
            hook = mask & data_mask
            if hook and hook != chk:
                x_hooks.add(hook)
                w_raw = hook.bit_count()
                w_comp = (hook ^ chk).bit_count()
                w_red = min(w_raw, w_comp)
                if w_raw > max_raw_x:
                    max_raw_x = w_raw
                if w_red > max_red_x:
                    max_red_x = w_red
        for j, chk in enumerate(code.hz):
            mask = 1 << (z_anc0 + j)
            for _op, ctrl, targ in tail:
                if (mask >> targ) & 1:
                    mask ^= 1 << ctrl
            hook = mask & data_mask
            if hook and hook != chk:
                z_hooks.add(hook)
                w_raw = hook.bit_count()
                w_comp = (hook ^ chk).bit_count()
                w_red = min(w_raw, w_comp)
                if w_raw > max_raw_z:
                    max_raw_z = w_raw
                if w_red > max_red_z:
                    max_red_z = w_red

    return {
        "distinct_x_hooks": len(x_hooks),
        "distinct_z_hooks": len(z_hooks),
        "max_raw_x_hook_weight": max_raw_x,
        "max_reduced_x_hook_weight": max_red_x,
        "max_raw_z_hook_weight": max_raw_z,
        "max_reduced_z_hook_weight": max_red_z,
        "depth_cnots": len(layers),
        "num_checks_x": nx,
        "num_checks_z": nz,
    }


def _round_layers_2bga(
    code: Any,
    x_anc0: int,
    z_anc0: int,
    *,
    bad_hook: bool = False,
    term_order: tuple[Sequence[int], Sequence[int]] | None = None,
) -> list[list[tuple[str, int, int]]]:
    from ftqc_codes import constructions

    tb = (getattr(code, "meta", {}) or {})["two_block_ga"]
    G = int(tb["group_size"])
    L, R, _ident, inv, _ab = constructions.validate_group_action(G, tb["left_perms"], tb["right_perms"])
    use_inv = str(tb.get("shift_convention", "row_to_lg_rb")) == "row_to_inv"
    A0 = [int(x) for x in tb["a_elements"]]
    B0 = [int(x) for x in tb["b_elements"]]

    if term_order is not None:
        pa, pb = term_order
        A = [A0[int(i)] for i in pa]
        B = [B0[int(i)] for i in pb]
    elif code.name in PINNACLE_SAFE_TERM_ORDERS:
        spec = PINNACLE_SAFE_TERM_ORDERS[code.name]
        A = [A0[int(i)] for i in spec["perm_a"]]
        B = [B0[int(i)] for i in spec["perm_b"]]
    else:
        A, B = A0, B0

    if bad_hook:
        # Interleaving half-0 and half-1 terms inside X-then-Z leaves mixed cross-block weight-2 hooks (drops d_circ < d)
        k_max = max(len(A), len(B))
        x_seq: list[tuple[int, int] | None] = []
        z_seq: list[tuple[int, int] | None] = []
        for k in range(k_max):
            if k < len(A):
                x_seq.append((0, A[k]))
            if k < len(B):
                x_seq.append((1, B[k]))
        for k in range(k_max):
            if k < len(B):
                z_seq.append((0, B[k]))
            if k < len(A):
                z_seq.append((1, A[k]))
        x_order: list[tuple[int, int] | None] = x_seq + [None] * len(z_seq)
        z_order: list[tuple[int, int] | None] = [None] * len(x_seq) + z_seq
    elif len(A) == 3 and len(B) == 3:
        x_order = [None, (0, A[1]), (1, B[1]), (1, B[0]), (1, B[2]), (0, A[0]), (0, A[2])]
        z_order = [(1, A[0]), (1, A[2]), (0, B[0]), (0, B[1]), (0, B[2]), (1, A[1]), None]
    else:
        a_early = [A[1]] if len(A) >= 2 else []
        a_late = ([A[0]] + A[2:]) if len(A) >= 2 else list(A)
        k_late = len(a_late)
        x_early = [None] * max(0, k_late - len(a_early)) + [(0, t) for t in a_early]
        z_early = [(1, t) for t in a_late]
        b_x = [(1, t) for t in (([B[1], B[0]] + B[2:]) if len(B) >= 2 else B)]
        b_z = [(0, t) for t in B]
        x_late = [(0, t) for t in a_late]
        z_late = [(1, t) for t in a_early] + [None] * max(0, k_late - len(a_early))
        x_order = x_early + b_x + x_late
        z_order = z_early + b_z + z_late

    round_layers: list[list[tuple[str, int, int]]] = []
    for xt, zt in zip(x_order, z_order):
        tick: list[tuple[str, int, int]] = []
        used: set[int] = set()
        if xt is not None:
            half, g = xt
            gg = inv[g] if use_inv else g
            pm = L[gg] if half == 0 else R[gg]
            for idx in range(G):
                dq = half * G + pm[idx]
                aq = x_anc0 + idx
                if dq in used or aq in used:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"2BGA X collision at tick term {xt}")
                used.add(dq)
                used.add(aq)
                tick.append(("CX", aq, dq))
        if zt is not None:
            half, g = zt
            gg = inv[g] if use_inv else g
            pm = R[gg] if half == 0 else L[gg]
            for idx in range(G):
                dq = half * G + idx
                aq = z_anc0 + pm[idx]
                if dq in used or aq in used:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"2BGA Z collision at tick term {zt}")
                used.add(dq)
                used.add(aq)
                tick.append(("CX", dq, aq))
        round_layers.append(tick)
    return round_layers


def _round_layers_cyclic_lp(
    code: Any,
    x_anc0: int,
    z_anc0: int,
    *,
    bad_hook: bool = False,
) -> list[list[tuple[str, int, int]]]:
    con = (getattr(code, "meta", {}) or {})["construction"]
    si = con["seed_inputs"]
    gen = con.get("generator_convention", {})
    if gen.get("coordinate_order", "cell_major") != "cell_major":
        raise RefusalError("UNSUPPORTED-LP-COORDINATES", "group_lp requires cell_major LP layout")

    lift = int(si["lift"])
    m, na = int(si["shape_a"][0]), int(si["shape_a"][1])
    r, kb = int(si["shape_b"][0]), int(si["shape_b"][1])
    a_exps = si["a_reduced_exponents"]
    b_exps = si["b_reduced_exponents"]
    hx_rev = str(gen.get("shift_convention", "hx_neg_hz_pos")) == "hx_neg_hz_pos"
    hz_rev = not hx_rev

    def fib_x(shift: int, exp_v: int) -> int:
        return (shift - exp_v if hx_rev else shift + exp_v) % lift

    def fib_z(shift: int, exp_v: int) -> int:
        return (shift - exp_v if hz_rev else shift + exp_v) % lift

    layers: list[list[tuple[str, int, int]]] = []
    # Check if square single-monomial Latin-square compaction applies cleanly (m==na, r==kb, weights <= 1)
    single_mono = all(len(a_exps[i][u]) <= 1 for i in range(m) for u in range(na)) and all(
        len(b_exps[j][v]) <= 1 for j in range(r) for v in range(kb)
    )
    if single_mono and not bad_hook:
        k_u = max(m, na)
        for k in range(k_u):
            tick: list[tuple[str, int, int]] = []
            for i in range(m):
                u = (i + k) % k_u
                if u >= na:
                    continue
                for e in a_exps[i][u]:
                    for j in range(r):
                        cell = u * r + j
                        for t in range(lift):
                            tick.append(("CX", x_anc0 + (i * r + j) * lift + t, cell * lift + fib_x(t, e)))
            if tick:
                layers.append(tick)
        k_v = max(r, kb)
        for k in range(k_v):
            tick = []
            for j in range(r):
                v = (j + k) % k_v
                if v >= kb:
                    continue
                for e in b_exps[j][v]:
                    for i in range(m):
                        cell = na * r + i * kb + v
                        for t in range(lift):
                            tick.append(("CX", x_anc0 + (i * r + j) * lift + t, cell * lift + fib_x(t, e)))
            if tick:
                layers.append(tick)
        for k in range(k_v):
            tick = []
            for v in range(kb):
                j = (v + k) % k_v
                if j >= r:
                    continue
                for e in b_exps[j][v]:
                    for u in range(na):
                        cell = u * r + j
                        for t in range(lift):
                            tick.append(("CX", cell * lift + fib_z(t, e), z_anc0 + (u * kb + v) * lift + t))
            if tick:
                layers.append(tick)
        for k in range(k_u):
            tick = []
            for u in range(na):
                i = (u + k) % k_u
                if i >= m:
                    continue
                for e in a_exps[i][u]:
                    for v in range(kb):
                        cell = na * r + i * kb + v
                        for t in range(lift):
                            tick.append(("CX", cell * lift + fib_z(t, e), z_anc0 + (u * kb + v) * lift + t))
            if tick:
                layers.append(tick)
        return layers

    # General fallback (or bad_hook sequential grouping): emit per-(block_row, block_col, monomial) bijections
    x_layers: list[list[tuple[str, int, int]]] = []
    z_layers: list[list[tuple[str, int, int]]] = []
    for i in range(m):
        for u in range(na):
            for e in a_exps[i][u]:
                tick = []
                for j in range(r):
                    cell = u * r + j
                    for t in range(lift):
                        tick.append(("CX", x_anc0 + (i * r + j) * lift + t, cell * lift + fib_x(t, e)))
                x_layers.append(tick)
    for j in range(r):
        for v in range(kb):
            for e in b_exps[j][v]:
                tick = []
                for i in range(m):
                    cell = na * r + i * kb + v
                    for t in range(lift):
                        tick.append(("CX", x_anc0 + (i * r + j) * lift + t, cell * lift + fib_x(t, e)))
                x_layers.append(tick)
    for u in range(na):
        for j in range(r):
            for v in range(kb):
                for e in b_exps[j][v]:
                    cell = u * r + j
                    z_layers.append(
                        [("CX", cell * lift + fib_z(t, e), z_anc0 + (u * kb + v) * lift + t) for t in range(lift)]
                    )
    for u in range(na):
        for v in range(kb):
            for i in range(m):
                for e in a_exps[i][u]:
                    cell = na * r + i * kb + v
                    z_layers.append(
                        [("CX", cell * lift + fib_z(t, e), z_anc0 + (u * kb + v) * lift + t) for t in range(lift)]
                    )
    if bad_hook:
        return list(reversed(z_layers)) + list(reversed(x_layers))
    return x_layers + z_layers


def _round_layers_group_lp(
    code: Any,
    x_anc0: int,
    z_anc0: int,
    *,
    bad_hook: bool = False,
) -> list[list[tuple[str, int, int]]]:
    from ftqc_codes import constructions

    con = (getattr(code, "meta", {}) or {})["construction"]
    si = con["seed_inputs"]
    gen = con.get("generator_convention", {})
    G = int(si["group_size"])
    L, R, _ident, inv, _ab = constructions.validate_group_action(G, si["left_perms"], si["right_perms"])
    inv_on_hx = str(gen.get("mult_convention", "hx_inv_left_hz_left")) == "hx_inv_left_hz_left"
    m, na = int(si["shape_a"][0]), int(si["shape_a"][1])
    r, kb = int(si["shape_b"][0]), int(si["shape_b"][1])
    a_supp = si["a_reduced_elements"]
    b_supp = si["b_reduced_elements"]

    layers: list[list[tuple[str, int, int]]] = []
    # Mitten [1, 2] x [2, 1] 24-layer hook-free schedule
    if (m, na, r, kb) == (1, 2, 2, 1) and not bad_hook:
        spec = MITTEN_SAFE_LAYER_ELEMENTS.get(code.name)
        if spec is not None:
            a0_x, a1_x = spec["a0_x"], spec["a1_x"]
            b0_x, b1_x = spec["b0_x"], spec["b1_x"]
            b0_z, b1_z = spec["b0_z"], spec["b1_z"]
            a0_z, a1_z = spec["a0_z"], spec["a1_z"]
        else:
            a0_x, a1_x = list(a_supp[0][0]), list(a_supp[0][1])
            b0_x, b1_x = list(b_supp[0][0]), list(b_supp[1][0])
            b0_z, b1_z = list(b_supp[0][0]), list(b_supp[1][0])
            a0_z, a1_z = list(a_supp[0][0]), list(a_supp[0][1])

        k_a = max(len(a0_x), len(a1_x))
        for k in range(k_a):
            if k < len(a0_x):
                gg = inv[a0_x[k]] if inv_on_hx else a0_x[k]
                pm = L[gg]
                t1: list[tuple[str, int, int]] = []
                for xb, db in ((0, 0), (1, 1)):
                    for t in range(G):
                        t1.append(("CX", x_anc0 + xb * G + t, db * G + pm[t]))
                layers.append(t1)
            if k < len(a1_x):
                gg = inv[a1_x[k]] if inv_on_hx else a1_x[k]
                pm = L[gg]
                t2: list[tuple[str, int, int]] = []
                for xb, db in ((0, 2), (1, 3)):
                    for t in range(G):
                        t2.append(("CX", x_anc0 + xb * G + t, db * G + pm[t]))
                layers.append(t2)
        for xb, bs in ((0, b0_x), (1, b1_x)):
            for g in bs:
                gg = inv[g] if inv_on_hx else g
                pm = R[gg]
                layers.append([("CX", x_anc0 + xb * G + t, 4 * G + pm[t]) for t in range(G)])

        k_b = max(len(b0_z), len(b1_z))
        for k in range(k_b):
            if k < len(b0_z):
                gg = b0_z[k] if inv_on_hx else inv[b0_z[k]]
                pm = R[gg]
                t3: list[tuple[str, int, int]] = []
                for zb, db in ((0, 0), (1, 2)):
                    for t in range(G):
                        t3.append(("CX", db * G + pm[t], z_anc0 + zb * G + t))
                layers.append(t3)
            if k < len(b1_z):
                gg = b1_z[k] if inv_on_hx else inv[b1_z[k]]
                pm = R[gg]
                t4: list[tuple[str, int, int]] = []
                for zb, db in ((0, 1), (1, 3)):
                    for t in range(G):
                        t4.append(("CX", db * G + pm[t], z_anc0 + zb * G + t))
                layers.append(t4)
        for zb, a_s in ((0, a0_z), (1, a1_z)):
            for g in a_s:
                gg = g if inv_on_hx else inv[g]
                pm = L[gg]
                layers.append([("CX", 4 * G + pm[t], z_anc0 + zb * G + t) for t in range(G)])
        return layers

    # Generic Group-LP (or bad_hook un-interleaved sequential layers)
    x_layers_g: list[list[tuple[str, int, int]]] = []
    z_layers_g: list[list[tuple[str, int, int]]] = []
    for i in range(m):
        for j in range(r):
            for u in range(na):
                cell = u * r + j
                for g in a_supp[i][u]:
                    gg = inv[g] if inv_on_hx else g
                    pm = L[gg]
                    x_layers_g.append([("CX", x_anc0 + (i * r + j) * G + t, cell * G + pm[t]) for t in range(G)])
            for v in range(kb):
                cell = na * r + i * kb + v
                for g in b_supp[j][v]:
                    gg = inv[g] if inv_on_hx else g
                    pm = R[gg]
                    x_layers_g.append([("CX", x_anc0 + (i * r + j) * G + t, cell * G + pm[t]) for t in range(G)])
    for u in range(na):
        for v in range(kb):
            for j in range(r):
                cell = u * r + j
                for g in b_supp[j][v]:
                    gg = g if inv_on_hx else inv[g]
                    pm = R[gg]
                    z_layers_g.append([("CX", cell * G + pm[t], z_anc0 + (u * kb + v) * G + t) for t in range(G)])
            for i in range(m):
                cell = na * r + i * kb + v
                for g in a_supp[i][u]:
                    gg = g if inv_on_hx else inv[g]
                    pm = L[gg]
                    z_layers_g.append([("CX", cell * G + pm[t], z_anc0 + (u * kb + v) * G + t) for t in range(G)])
    if bad_hook:
        return list(reversed(z_layers_g)) + list(reversed(x_layers_g))
    return x_layers_g + z_layers_g


def _round_layers_cpm_pp(
    code: Any,
    x_anc0: int,
    z_anc0: int,
    *,
    bad_hook: bool = False,
    term_order: tuple[Sequence[int], Sequence[int]] | None = None,
) -> list[list[tuple[str, int, int]]]:
    """Collision-free, Z_P-equivariant depth-2L X-then-Z syndrome schedule for CPM-PP CSS codes.

    Each tick couples all J_X (or J_Z) ancilla blocks in parallel to J_X (or J_Z) distinct data
    blocks via Latin shift `b = perm[(t + row) % L]`. Preserves the full Z_P cyclic automorphism
    on the spacetime DEM and guarantees zero X-to-Z ancilla kickback for any pair-partition code.
    """
    meta = (getattr(code, "meta", {}) or {}).get("cpm_pp")
    if not isinstance(meta, dict):
        raise RefusalError("UNSUPPORTED-LP-CODE", f"Code {code.name!r} lacks cpm_pp metadata")
    P = int(meta["lift"])
    L = int(meta["L"])
    ex = [[int(s) % P for s in row] for row in meta["ex_shifts"]]
    ez = [[int(s) % P for s in row] for row in meta["ez_shifts"]]
    jx, jz = len(ex), len(ez)

    if term_order is not None:
        px = [int(b) for b in term_order[0]]
        pz = [int(b) for b in term_order[1]]
    elif code.name in CPM_PP_SAFE_BLOCK_ORDERS:
        spec = CPM_PP_SAFE_BLOCK_ORDERS[code.name]
        if bad_hook:
            px = [int(b) for b in spec["bad_perm_x"]]
            pz = [int(b) for b in spec["bad_perm_z"]]
        else:
            px = [int(b) for b in spec["perm_x"]]
            pz = [int(b) for b in spec["perm_z"]]
    else:
        base = list(range(L))
        if bad_hook:
            px = [base[(3 * k + 1) % L] for k in range(L)] if L % 3 != 0 else list(reversed(base))
            pz = list(px)
        else:
            px = base
            pz = list(base)

    if sorted(px) != list(range(L)) or sorted(pz) != list(range(L)):
        raise RefusalError("INVALID-TERM-ORDER", f"CPM-PP block orderings must be permutations of 0..{L-1}")

    round_layers: list[list[tuple[str, int, int]]] = []
    # L parallel X-check ticks
    for t in range(L):
        tick: list[tuple[str, int, int]] = []
        used: set[int] = set()
        for i in range(jx):
            b = px[(t + i) % L]
            s = ex[i][b]
            for r in range(P):
                aq = x_anc0 + i * P + r
                dq = b * P + ((r - s) % P)
                if aq in used or dq in used:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"CPM-PP X tick {t} collision")
                used.add(aq)
                used.add(dq)
                tick.append(("CX", aq, dq))
        round_layers.append(tick)

    # L parallel Z-check ticks
    for t in range(L):
        tick = []
        used = set()
        for j in range(jz):
            b = pz[(t + j) % L]
            s = ez[j][b]
            for r in range(P):
                aq = z_anc0 + j * P + r
                dq = b * P + ((r - s) % P)
                if aq in used or dq in used:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"CPM-PP Z tick {t} collision")
                used.add(aq)
                used.add(dq)
                tick.append(("CX", dq, aq))
        round_layers.append(tick)

    return round_layers


def _round_layers_apm_crt(
    code: Any,
    x_anc0: int,
    z_anc0: int,
    *,
    bad_hook: bool = False,
    term_order: tuple[Sequence[int], Sequence[int]] | None = None,
) -> list[list[tuple[str, int, int]]]:
    """Collision-free, CRT-equivariant depth-24 X-then-Z schedule for 3x12 Kasai APM CSS codes.

    Extracts the exact 1-to-1 permutation blocks directly from `code.hx` and `code.hz` (working
    identically for both CRT-ordered `APM1152` and native-ordered `APM2304`/`APM4608`), so every
    tick is bijective on each block and preserves the full CRT maximal-abelian subgroup B.
    """
    meta = (getattr(code, "meta", {}) or {}).get("apm")
    if not isinstance(meta, dict):
        raise RefusalError("UNSUPPORTED-LP-CODE", f"Code {code.name!r} lacks apm metadata")
    L = 12
    if code.n % L != 0 or len(code.hx) % 3 != 0 or len(code.hz) % 3 != 0:
        raise RefusalError("UNSUPPORTED-LP-CODE", f"Expected 3x12 APM block shape for {code.name!r}")
    P = code.n // L
    if len(code.hx) != 3 * P or len(code.hz) != 3 * P:
        raise RefusalError("UNSUPPORTED-LP-CODE", f"Unexpected APM check counts for {code.name!r}")

    if term_order is not None:
        px = [int(b) for b in term_order[0]]
        pz = [int(b) for b in term_order[1]]
    elif bad_hook:
        px = [0, 6, 1, 7, 2, 8, 3, 9, 4, 10, 5, 11]
        pz = list(px)
    else:
        px = list(range(L))
        pz = list(range(L))

    if sorted(px) != list(range(L)) or sorted(pz) != list(range(L)):
        raise RefusalError("INVALID-TERM-ORDER", "APM block orderings must be permutations of 0..11")

    # Decode block-entry lookup: for each check row (rb, r) and block b, find the unique qubit in [b*P, (b+1)*P)
    bmask = (1 << P) - 1
    x_target = [[[0] * P for _ in range(L)] for _ in range(3)]
    z_target = [[[0] * P for _ in range(L)] for _ in range(3)]
    for rb in range(3):
        for r in range(P):
            rx = int(code.hx[rb * P + r])
            rz = int(code.hz[rb * P + r])
            for b in range(L):
                sx = (rx >> (b * P)) & bmask
                sz = (rz >> (b * P)) & bmask
                if sx == 0 or (sx & (sx - 1)) != 0 or sz == 0 or (sz & (sz - 1)) != 0:
                    raise RefusalError("UNSUPPORTED-LP-CODE", f"APM block ({rb},{b}) is not a permutation matrix")
                x_target[rb][b][r] = b * P + (sx.bit_length() - 1)
                z_target[rb][b][r] = b * P + (sz.bit_length() - 1)

    round_layers: list[list[tuple[str, int, int]]] = []
    for t in range(L):
        tick: list[tuple[str, int, int]] = []
        used: set[int] = set()
        for rb in range(3):
            b = px[(t + rb) % L]
            for r in range(P):
                aq = x_anc0 + rb * P + r
                dq = x_target[rb][b][r]
                if aq in used or dq in used:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"APM X tick {t} collision")
                used.add(aq)
                used.add(dq)
                tick.append(("CX", aq, dq))
        round_layers.append(tick)

    for t in range(L):
        tick = []
        used = set()
        for rb in range(3):
            b = pz[(t + rb) % L]
            for r in range(P):
                aq = z_anc0 + rb * P + r
                dq = z_target[rb][b][r]
                if aq in used or dq in used:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"APM Z tick {t} collision")
                used.add(aq)
                used.add(dq)
                tick.append(("CX", dq, aq))
        round_layers.append(tick)

    return round_layers


def build_group_lp_memory_circuit(
    code_spec: Any,
    *,
    rounds: int = 2,
    basis: str = "Z",
    bad_hook: bool = False,
    term_order: tuple[Sequence[int], Sequence[int]] | None = None,
    schedule_variant: str | None = None,
    custom_round_layers: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> Any:
    """Build a group-algebraic syndrome-extraction memory circuit for BB/GB/2BGA/LP/Mitten codes."""
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles
    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=1, got basis={basis!r}, rounds={rounds}")

    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") == "bb" and "two_block_ga" not in meta and custom_round_layers is None:
        from .cluster_cert import build_bb_parallel_memory_circuit
        return build_bb_parallel_memory_circuit(code, rounds=rounds, basis=b, bad_hook=bad_hook)

    n = int(code.n)
    nx = len(code.hx)
    nz = len(code.hz)
    x_anc0 = n
    z_anc0 = n + nx
    total_q = n + nx + nz

    if custom_round_layers is not None:
        round_layers = [list(tick) for tick in custom_round_layers]
        sched_tag = schedule_variant or f"custom_{len(round_layers)}tick"
    elif "two_block_ga" in meta:
        round_layers = _round_layers_2bga(code, x_anc0, z_anc0, bad_hook=bad_hook, term_order=term_order)
        sched_tag = "2bga_7tick"
    elif (meta.get("construction") or {}).get("kind") == "lifted_product":
        round_layers = _round_layers_cyclic_lp(code, x_anc0, z_anc0, bad_hook=bad_hook)
        sched_tag = "lp_latin"
    elif (meta.get("construction") or {}).get("kind") == "group_lifted_product":
        round_layers = _round_layers_group_lp(code, x_anc0, z_anc0, bad_hook=bad_hook)
        sched_tag = "mitten_24"
    elif "cpm_pp" in meta:
        round_layers = _round_layers_cpm_pp(code, x_anc0, z_anc0, bad_hook=bad_hook, term_order=term_order)
        sched_tag = f"cpm_pp_{len(round_layers)}tick"
    elif "apm" in meta:
        round_layers = _round_layers_apm_crt(code, x_anc0, z_anc0, bad_hook=bad_hook, term_order=term_order)
        sched_tag = f"apm_crt_{len(round_layers)}tick"
    else:
        raise RefusalError(
            "UNSUPPORTED-LP-CODE",
            f"Code {getattr(code, 'name', code_spec)!r} lacks two_block_ga or lifted_product metadata",
        )

    if schedule_variant:
        sched_tag = schedule_variant

    if not bad_hook:
        verify_round_pullback(round_layers, code, x_anc0, z_anc0, total_q)

    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    raw_lx = [v for v in gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(code.hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    logs = lz if b == "Z" else lx

    data_prep, data_meas = ("R", "M") if b == "Z" else ("RX", "MX")
    layers: list[list[tuple[Any, ...]]] = [[(data_prep, q) for q in range(n)]]
    det_records: list[list[int]] = []
    meas_count = 0
    prev_x: list[int] | None = None
    prev_z: list[int] | None = None

    for rnd in range(rounds):
        layers.append([("RX", x_anc0 + i) for i in range(nx)] + [("R", z_anc0 + i) for i in range(nz)])
        for tick in round_layers:
            layers.append(list(tick))
        layers.append([("MX", x_anc0 + i) for i in range(nx)] + [("M", z_anc0 + i) for i in range(nz)])
        xr = [meas_count + i for i in range(nx)]
        zr = [meas_count + nx + i for i in range(nz)]
        meas_count += nx + nz

        if rnd == 0:
            for r in (zr if b == "Z" else xr):
                det_records.append([r])
        else:
            assert prev_x is not None and prev_z is not None
            for i in range(nx):
                det_records.append([prev_x[i], xr[i]])
            for i in range(nz):
                det_records.append([prev_z[i], zr[i]])
        prev_x, prev_z = xr, zr

    layers.append([(data_meas, q) for q in range(n)])
    final_recs = {q: meas_count + q for q in range(n)}
    assert prev_x is not None and prev_z is not None
    final_checks = code.hz if b == "Z" else code.hx
    prev_final = prev_z if b == "Z" else prev_x
    for idx, chk in enumerate(final_checks):
        det_records.append([prev_final[idx]] + [final_recs[q] for q in gf2.supp(chk)])
    obs_records = [[final_recs[q] for q in gf2.supp(l_mask)] for l_mask in logs]
    tag = f"{code.name}_r{rounds}_{b}_{sched_tag}" + ("_bad_hook" if bad_hook else "")
    return Circuit(with_idles(layers, total_q), total_q, detectors=det_records, observables=obs_records, outputs=[], name=tag)


def _permute_bitmask(mask: int, perm: Sequence[int]) -> int:
    out = 0
    cur = mask
    while cur:
        lsb = cur & -cur
        bit = lsb.bit_length() - 1
        out |= 1 << perm[bit]
        cur ^= lsb
    return out


def circuit_automorphism_generators(
    code_spec: Any,
    circuit: Any,
    problem: DecodingProblem,
    *,
    max_group_size: int = 512,
    code_generators: Sequence[Sequence[int]] | None = None,
) -> list[list[int]]:
    """Lift spatial code automorphisms onto spacetime DEM mechanism permutations of `problem`.

    Verifies every lifted generator via `generate_check_automorphism_group(problem, ...)`.
    """
    from ftqc_codes import codes as fc_codes, orbit_minweight
    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code
    from .local_cluster_decoders import generate_check_automorphism_group

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    n = int(code.n)
    nx = len(code.hx)
    nz = len(code.hz)
    x_anc0 = n
    z_anc0 = n + nx

    if code_generators is None:
        raw_gens = orbit_minweight.infer_default_automorphisms(code)
    else:
        raw_gens = [list(g) for g in code_generators]
    if not raw_gens:
        raise RefusalError("NO-AUTOMORPHISMS", f"No automorphism generators available for {code.name}")

    sec = str((problem.source_meta or {}).get("sector", "ALL")).upper()
    if sec == "ALL":
        selected_dets = list(range(len(circuit.detectors)))
    else:
        selected_dets = [
            i for i, det in enumerate(circuit.detectors)
            if det and all(circuit.meas[j][3] == sec for j in det)
        ]
    if len(selected_dets) != problem.num_checks:
        raise RefusalError(
            "DETECTOR-COUNT-MISMATCH",
            f"Expected {len(selected_dets)} selected detectors, got problem.num_checks={problem.num_checks}",
        )

    # Index circuit measurements by (tick_idx, q, basis) -> measurement index
    meas_lookup: dict[tuple[int, int, str], int] = {}
    for m_idx, m_rec in enumerate(circuit.meas):
        t_idx, _slot, q, m_basis = m_rec
        meas_lookup[(int(t_idx), int(q), str(m_basis))] = m_idx

    det_sig_to_sel: dict[tuple[int, ...], int] = {}
    for sel_i, det_i in enumerate(selected_dets):
        det_sig_to_sel[tuple(sorted(circuit.detectors[det_i]))] = sel_i

    # Precompute detector bitmasks for each mechanism in `problem`
    num_m = problem.num_mechanisms
    mech_det = [0] * num_m
    for chk_i, row in enumerate(problem.check_rows):
        cur = row
        bit = 1 << chk_i
        while cur:
            lsb = cur & -cur
            m_idx = lsb.bit_length() - 1
            mech_det[m_idx] |= bit
            cur ^= lsb

    by_det_meta: dict[tuple[int, int, int], list[int]] = {}
    for m_idx in range(num_m):
        key = (mech_det[m_idx], int(problem.priors[m_idx].numerator), int(problem.priors[m_idx].denominator))
        by_det_meta.setdefault(key, []).append(m_idx)

    hx_map = {row: i for i, row in enumerate(code.hx)}
    hz_map = {row: j for j, row in enumerate(code.hz)}

    lifted: list[list[int]] = []
    for d_perm in raw_gens:
        if len(d_perm) != n:
            continue
        x_chk_perm = [hx_map[_permute_bitmask(r, d_perm)] for r in code.hx]
        z_chk_perm = [hz_map[_permute_bitmask(r, d_perm)] for r in code.hz]

        def map_qubit(q: int) -> int:
            if q < n:
                return int(d_perm[q])
            if q < x_anc0 + nx:
                return x_anc0 + x_chk_perm[q - x_anc0]
            return z_anc0 + z_chk_perm[q - z_anc0]

        det_perm = [0] * len(selected_dets)
        valid_det = True
        for sel_i, det_i in enumerate(selected_dets):
            mapped_ms = []
            for m_idx in circuit.detectors[det_i]:
                t_idx, _slot, q, m_basis = circuit.meas[m_idx]
                tgt = meas_lookup.get((int(t_idx), map_qubit(int(q)), str(m_basis)))
                if tgt is None:
                    valid_det = False
                    break
                mapped_ms.append(tgt)
            if not valid_det:
                break
            tgt_sel = det_sig_to_sel.get(tuple(sorted(mapped_ms)))
            if tgt_sel is None:
                valid_det = False
                break
            det_perm[sel_i] = tgt_sel
        if not valid_det:
            continue

        mech_perm = [0] * num_m
        valid_mech = True
        used_targets: set[int] = set()
        for m_idx in range(num_m):
            img_d = _permute_bitmask(mech_det[m_idx], det_perm)
            key = (img_d, int(problem.priors[m_idx].numerator), int(problem.priors[m_idx].denominator))
            cands = by_det_meta.get(key)
            if not cands:
                valid_mech = False
                break
            tgt_m = next((c for c in cands if c not in used_targets), None)
            if tgt_m is None or problem.weights[tgt_m] != problem.weights[m_idx]:
                valid_mech = False
                break
            used_targets.add(tgt_m)
            mech_perm[m_idx] = tgt_m

        if valid_mech:
            try:
                generate_check_automorphism_group(problem, [mech_perm], max_group_size=max_group_size)
                lifted.append(mech_perm)
            except RefusalError:
                continue

    if not lifted:
        raise RefusalError("FORGED-ORBIT-PERMUTATION", "Failed to lift any circuit automorphism generator")
    generate_check_automorphism_group(problem, lifted, max_group_size=max_group_size)
    return lifted
