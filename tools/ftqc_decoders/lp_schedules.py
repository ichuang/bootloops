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
    for i in range(m):
        for u in range(na):
            for e in a_exps[i][u]:
                tick = []
                for j in range(r):
                    cell = u * r + j
                    for t in range(lift):
                        tick.append(("CX", x_anc0 + (i * r + j) * lift + t, cell * lift + fib_x(t, e)))
                layers.append(tick)
    for j in range(r):
        for v in range(kb):
            for e in b_exps[j][v]:
                tick = []
                for i in range(m):
                    cell = na * r + i * kb + v
                    for t in range(lift):
                        tick.append(("CX", x_anc0 + (i * r + j) * lift + t, cell * lift + fib_x(t, e)))
                layers.append(tick)
    for u in range(na):
        for j in range(r):
            for v in range(kb):
                for e in b_exps[j][v]:
                    cell = u * r + j
                    layers.append(
                        [("CX", cell * lift + fib_z(t, e), z_anc0 + (u * kb + v) * lift + t) for t in range(lift)]
                    )
    for u in range(na):
        for v in range(kb):
            for i in range(m):
                for e in a_exps[i][u]:
                    cell = na * r + i * kb + v
                    layers.append(
                        [("CX", cell * lift + fib_z(t, e), z_anc0 + (u * kb + v) * lift + t) for t in range(lift)]
                    )
    return layers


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
    for i in range(m):
        for j in range(r):
            for u in range(na):
                cell = u * r + j
                for g in a_supp[i][u]:
                    gg = inv[g] if inv_on_hx else g
                    pm = L[gg]
                    layers.append([("CX", x_anc0 + (i * r + j) * G + t, cell * G + pm[t]) for t in range(G)])
            for v in range(kb):
                cell = na * r + i * kb + v
                for g in b_supp[j][v]:
                    gg = inv[g] if inv_on_hx else g
                    pm = R[gg]
                    layers.append([("CX", x_anc0 + (i * r + j) * G + t, cell * G + pm[t]) for t in range(G)])
    for u in range(na):
        for v in range(kb):
            for j in range(r):
                cell = u * r + j
                for g in b_supp[j][v]:
                    gg = g if inv_on_hx else inv[g]
                    pm = R[gg]
                    layers.append([("CX", cell * G + pm[t], z_anc0 + (u * kb + v) * G + t) for t in range(G)])
            for i in range(m):
                cell = na * r + i * kb + v
                for g in a_supp[i][u]:
                    gg = g if inv_on_hx else inv[g]
                    pm = L[gg]
                    layers.append([("CX", cell * G + pm[t], z_anc0 + (u * kb + v) * G + t) for t in range(G)])
    return layers


def build_group_lp_memory_circuit(
    code_spec: Any,
    *,
    rounds: int = 2,
    basis: str = "Z",
    bad_hook: bool = False,
    term_order: tuple[Sequence[int], Sequence[int]] | None = None,
    schedule_variant: str | None = None,
) -> Any:
    """Build a group-algebraic syndrome-extraction memory circuit for BB/GB/2BGA/LP/Mitten codes."""
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=1, got basis={basis!r}, rounds={rounds}")

    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") == "bb" and "two_block_ga" not in meta:
        from .cluster_cert import build_bb_parallel_memory_circuit
        return build_bb_parallel_memory_circuit(code, rounds=rounds, basis=b, bad_hook=bad_hook)

    n = int(code.n)
    nx = len(code.hx)
    nz = len(code.hz)
    x_anc0 = n
    z_anc0 = n + nx
    total_q = n + nx + nz

    if "two_block_ga" in meta:
        round_layers = _round_layers_2bga(code, x_anc0, z_anc0, bad_hook=bad_hook, term_order=term_order)
        sched_tag = "2bga_7tick"
    elif (meta.get("construction") or {}).get("kind") == "lifted_product":
        round_layers = _round_layers_cyclic_lp(code, x_anc0, z_anc0, bad_hook=bad_hook)
        sched_tag = "lp_latin"
    elif (meta.get("construction") or {}).get("kind") == "group_lifted_product":
        round_layers = _round_layers_group_lp(code, x_anc0, z_anc0, bad_hook=bad_hook)
        sched_tag = "mitten_24"
    else:
        raise RefusalError(
            "UNSUPPORTED-LP-CODE",
            f"Code {getattr(code, name, code_spec)!r} lacks two_block_ga or lifted_product metadata",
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
    from .local_cluster_decoders import generate_check_automorphism_group

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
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
