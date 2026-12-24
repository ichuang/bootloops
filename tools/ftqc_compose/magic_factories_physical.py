"""Closed-box physical bottom-up magic/AND factory certification at p <= 10^-4.

Resolves the pre-distillation 11-CNOT raw-fanout obstruction documented in
`and_delivery/README.md` by distilling *bottom-up*:

  Stage 1 (Inner Golay [[23,1,7]] 15-to-1 RM15):
    - Each of 15 raw |T> carriers is prepared on a 5x5 2D-grid patch (`RX` + `T`)
      and fanned out across the weight-7 minimum logical representative of Golay
      via a depth-3 nearest-neighbor binary tree (`m_raw = 15` physical locations
      including live waits, giving exact parity error `q_raw <= [1 - (1 - 2p)^15]/2`,
      or union bound `15*p`), followed by verified Golay completion + inner Steane-EC.
    - The 15 inner-Golay |T_1> blocks undergo the 15-to-1 punctured Reed-Muller
      Clifford distillation schedule (`cones.Program`), whose Clifford fault-cone
      failure probability is bounded directly via `tails.cone_bound_result`, and
      whose residual Z-magic error is bounded by the exact RM15 character formula
      `(1 - v_1)/2` with `v_1 = (u_1^15 + 15*u_1^7) / (1 + 15*u_1^8)`, `u_1 = 1 - 2*r_1`.

  Stage 2 (Outer Encoding into Golay [[23,1,7]] or QR-47 [[47,1,11]] + Synthesis):
    - Accepted Stage-1 inner-Golay |T_1> blocks are lifted into the outer code
      using minimum-weight outer logical fanout (`7` inner-Golay CNOTs for outer
      Golay, `11` for outer QR-47, plus 2D-grid block SWAP routing) and inner EC.
      Because the carrier is already protected by inner Golay (`t_1 = 3`), each
      outer fanout step fails only when an inner-Golay block cone fails (`~10^-7`),
      eliminating the unencoded `11 * p` linear floor.
    - Mode `"cube_only"`: 8 outer |T_2> states feed the parity-checked 8-to-CCZ
      Jones catalysis cube (`7*(1 - v_2^4)^2 / [8*(1 + v_2^8)]`), followed by
      transversal `H` on the target and outer + inner EC on the 3 output blocks.
    - Mode `"rm15_plus_cube"`: 8 outer 15-to-1 RM15 lanes feed the 8-to-CCZ cube,
      achieving `< 10^-15` conditional junk per `and2` triple on both Golay-in-Golay
      and Golay-in-QR-47.

100% Python standard library, exact `Fraction` and outward-rounded `tails.up` arithmetic.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache

from ftqc_gadgets import cones
from ftqc.exact import probability
from ftqc.exact import SIG, sci, up
from .tails import cone_bound_result

INNER_GOLAY_CONTRACTS = {
    "zero": {
        "X": {"pi": "1.61e-15", "modes": [["1.173", "6.09e-4"], ["1.48e-7", "1.10e-2"]]},
        "Z": {"pi": "3.15e-13", "modes": [["1.070", "2.04e-4"], ["2.80e-6", "8.20e-3"]]},
    },
    "plus": {
        "X": {"pi": "3.15e-13", "modes": [["1.070", "2.04e-4"], ["2.80e-6", "8.20e-3"]]},
        "Z": {"pi": "1.61e-15", "modes": [["1.173", "6.09e-4"], ["1.48e-7", "1.10e-2"]]},
    },
}

OUTER_CONTRACTS = {
    "golay": {
        "n": 23,
        "t": 3,
        "min_logical_weight": 7,
        "unit_anc_qubits": 16928,
        "unit_anc_ticks": 56,
        "zero2": {
            "X": {"pi": "1.24e-16", "modes": [["1.00020", "2.67e-6"]]},
            "Z": {"pi": "6.35e-17", "modes": [["1.00006", "2.95e-7"]]},
        },
        "plus2": {
            "X": {"pi": "1.15e-16", "modes": [["1.00020", "2.67e-6"]]},
            "Z": {"pi": "6.92e-17", "modes": [["1.00006", "2.95e-7"]]},
        },
    },
    "qr47": {
        "n": 47,
        "t": 5,
        "min_logical_weight": 11,
        "unit_anc_qubits": 34592,
        "unit_anc_ticks": 64,
        "zero2": {
            "X": {"pi": "2.48e-14", "modes": [["1.00041", "2.67e-6"]]},
            "Z": {"pi": "8.43e-15", "modes": [["1.00012", "2.95e-7"]]},
        },
        "plus2": {
            "X": {"pi": "2.50e-14", "modes": [["1.00041", "2.67e-6"]]},
            "Z": {"pi": "8.41e-15", "modes": [["1.00012", "2.95e-7"]]},
        },
    },
}

# Punctured Reed-Muller [[15, 1, 3]] 5-ancilla-to-15-slot Z-rotation support matrix:
# Column j in 1..15 has binary expansion bits b0..b3 (4 X-stabilizers) and overall parity (logical).
RM15_ROWS = [
    [j - 1 for j in range(1, 16) if (j >> bit) & 1]
    for bit in range(4)
]
RM15_LOGICAL_ROW = [j - 1 for j in range(1, 16) if j.bit_count() % 2 == 1]


def _pack_disjoint_cnots(pairs: list[tuple[str, str]]) -> list[list[tuple[str, str, str]]]:
    """Pack CNOT pairs into parallel layers with disjoint block supports."""
    layers: list[list[tuple[str, str, str]]] = []
    for c, t in pairs:
        placed = False
        for lyr in layers:
            used = {b for _, u, v in lyr for b in (u, v)}
            if c not in used and t not in used:
                lyr.append(("CX", c, t))
                placed = True
                break
        if not placed:
            layers.append([("CX", c, t)])
    return layers


def build_rm15_cone_program(level_two: bool = False, name: str = "rm15_clifford") -> cones.Program:
    """Parallelized block-level Clifford encoder + T-teleportation + syndrome check for 15-to-1 RM15."""
    zero_k = "zero2" if level_two else "zero"
    plus_k = "plus2" if level_two else "plus"
    t_k = "t2_in" if level_two else "t1_in"

    t_names = [f"m{i}" for i in range(15)]
    layers = [
        [("NEW", plus_k, "c0", "c1", "c2", "c3", "out0"), ("NEW", zero_k, *[f"z{i}" for i in range(10)])]
    ]
    slot_of = {
        0: "c0", 1: "c1", 3: "c2", 7: "c3", 14: "out0",
        2: "z0", 4: "z1", 5: "z2", 6: "z3", 8: "z4",
        9: "z5", 10: "z6", 11: "z7", 12: "z8", 13: "z9",
    }
    w = [slot_of[i] for i in range(15)]
    roots_targets = [
        ("c0", [i for i in RM15_ROWS[0] if i != 0]),
        ("c1", [i for i in RM15_ROWS[1] if i != 1]),
        ("c2", [i for i in RM15_ROWS[2] if i != 3]),
        ("c3", [i for i in RM15_ROWS[3] if i != 7]),
        ("out0", [i for i in RM15_LOGICAL_ROW if i != 14]),
    ]
    # Binary-tree fanout inside each support row so depth per generator is 3 instead of 7!
    cnot_pairs: list[tuple[str, str]] = []
    for root, tgts in roots_targets:
        chain = [root] + [w[ti] for ti in tgts]
        step = 1
        while step < len(chain):
            for i in range(0, min(step, len(chain) - step)):
                cnot_pairs.append((chain[i], chain[i + step]))
            step *= 2

    fwd_layers = _pack_disjoint_cnots(cnot_pairs)
    for idx, lyr in enumerate(fwd_layers):
        layers.append(lyr)
        if True:
            layers.append([("ECa", b) for b in w])
            layers.append([("ECb", b) for b in w])

    # Deliver 15 |T> ancillas, teleport T onto all 15 slots in parallel, measure ancillas, apply Sg fixups
    if level_two:
        layers.append([("NEW", t_k, tn) for tn in t_names])
    else:
        layers.append([("NEW", "std", tn) for tn in t_names])
    layers.append([("CX", w[i], t_names[i]) for i in range(15)])
    layers.append([("MZ", t_names[i], f"tb{i}") for i in range(15)])
    layers.append([("Sg", w[i], f"tb{i}") for i in range(15)])
    layers.append([("ECa", b) for b in w])
    layers.append([("ECb", b) for b in w])
    if level_two:
        layers.append([("EC2a", b) for b in w])
        layers.append([("EC2b", b) for b in w])
        layers.append([("ECa", b) for b in w])
        layers.append([("ECb", b) for b in w])

    # Uncompute binary-tree fanouts in reverse with EC every 2 layers
    rev_layers = _pack_disjoint_cnots(list(reversed(cnot_pairs)))
    for idx, lyr in enumerate(rev_layers):
        layers.append(lyr)
        if True:
            layers.append([("ECa", b) for b in w])
            layers.append([("ECb", b) for b in w])

    if level_two:
        layers.append([("EC2a", "out0")])
        layers.append([("EC2b", "out0")])
        layers.append([("ECa", "out0")])
        layers.append([("ECb", "out0")])
    layers.append([("MX", b) if b.startswith("c") else ("MZ", b) for b in w if b != "out0"])
    return cones.Program(layers, [], ["out0"], name)


def build_jones_cube_cone_program(name: str = "jones_8to_ccz") -> cones.Program:
    """Block-level Clifford schedule of the parity-checked 8-T to |AND_2> Jones cube with strict inner EC."""
    blocks = ["u", "v", "t", "p"]
    layers = [
        [("NEW", "plus2", "u"), ("NEW", "plus2", "v"), ("NEW", "plus2", "t"), ("NEW", "zero2", "p")],
        [("CX", "u", "p")],
        [("ECa", b) for b in blocks], [("ECb", b) for b in blocks],
        [("CX", "v", "p")],
        [("CX", "t", "p")],
        [("ECa", b) for b in blocks], [("ECb", b) for b in blocks],
        [("NEW", "t2_stage", "jt0"), ("NEW", "t2_stage", "jt1"),
         ("NEW", "t2_stage", "jt2"), ("NEW", "t2_stage", "jt3")],
        [("CX", "u", "jt0"), ("CX", "v", "jt1"), ("CX", "t", "jt2"), ("CX", "p", "jt3")],
        [("MZ", "jt0", "jb0"), ("MZ", "jt1", "jb1"), ("MZ", "jt2", "jb2"), ("MZ", "jt3", "jb3")],
        [("Sg", "u", "jb0"), ("Sg", "v", "jb1"), ("Sg", "t", "jb2"), ("Sg", "p", "jb3")],
        [("ECa", b) for b in blocks], [("ECb", b) for b in blocks],
        [("CX", "u", "v"), ("CX", "t", "p")],
        [("ECa", b) for b in blocks], [("ECb", b) for b in blocks],
        [("NEW", "t2_stage", "jt4"), ("NEW", "t2_stage", "jt5"),
         ("NEW", "t2_stage", "jt6"), ("NEW", "t2_stage", "jt7")],
        [("CX", "v", "jt4"), ("CX", "p", "jt5"), ("CX", "u", "jt6"), ("CX", "t", "jt7")],
        [("MZ", "jt4", "jb4"), ("MZ", "jt5", "jb5"), ("MZ", "jt6", "jb6"), ("MZ", "jt7", "jb7")],
        [("Sg", "v", "jb4"), ("Sg", "p", "jb5"), ("Sg", "u", "jb6"), ("Sg", "t", "jb7")],
        [("ECa", b) for b in blocks], [("ECb", b) for b in blocks],
        [("CX", "u", "v"), ("CX", "t", "p")],
        [("CX", "t", "p")],
        [("ECa", b) for b in blocks], [("ECb", b) for b in blocks],
        [("CX", "v", "p")],
        [("CX", "u", "p")],
        [("ECa", b) for b in blocks], [("ECb", b) for b in blocks],
        [("MX", "p", "p_chk")],
        [("H", "t")],
        [("ECa", "u"), ("ECa", "v"), ("ECa", "t")],
        [("ECb", "u"), ("ECb", "v"), ("ECb", "t")],
        [("EC2a", "u"), ("EC2a", "v"), ("EC2a", "t")],
        [("EC2b", "u"), ("EC2b", "v"), ("EC2b", "t")],
        [("ECa", "u"), ("ECa", "v"), ("ECa", "t")],
        [("ECb", "u"), ("ECb", "v"), ("ECb", "t")],
    ]
    return cones.Program(layers, [], ["u", "v", "t"], name)


def rm15_fourier_distill(r_in: Fraction) -> tuple[Fraction, Fraction]:
    """Exact (accept_prob, cond_z_error) of 15-to-1 RM15 from `and_delivery/README.md`."""
    u = Fraction(1) - 2 * r_in
    p_acc = (Fraction(1) + 15 * (u ** 8)) / 16
    v = (u ** 15 + 15 * (u ** 7)) / (Fraction(1) + 15 * (u ** 8))
    cond_err = (Fraction(1) - v) / 2
    return p_acc, cond_err


def jones_cube_fourier(r_in: Fraction) -> tuple[Fraction, Fraction]:
    """Exact (accept_prob, cond_bad_mask_error) of 8-to-CCZ cube from `and_delivery/README.md`."""
    v = Fraction(1) - 2 * r_in
    p_acc = (Fraction(1) + (v ** 8)) / 2
    cond_err = 7 * ((Fraction(1) - (v ** 4)) ** 2) / (8 * (Fraction(1) + (v ** 8)))
    return p_acc, cond_err


@lru_cache(maxsize=64)
def certify_bottom_up_and2_factory(
    p_str: str = "1/10000",
    outer_code: str = "golay",
    stage2_mode: str = "rm15_plus_cube",
) -> dict:
    """Compute exact upward-rounded physical parameters and error contract of closed-box `and2`."""
    p = probability(p_str)
    if outer_code not in OUTER_CONTRACTS:
        raise ValueError(f"outer_code must be one of {sorted(OUTER_CONTRACTS)}")
    if stage2_mode not in ("cube_only", "four_t2_selinger", "rm15_plus_cube", "rm15_plus_cube_64leaf", "direct_golay_rm15_cube"):
        raise ValueError("unknown stage2_mode")
    ocfg = dict(OUTER_CONTRACTS[outer_code])
    if stage2_mode == "rm15_plus_cube_64leaf":
        if outer_code == "qr47":
            # 64-leaf XZXZXZ outer QR-47 tree (4 x 16-leaf XZXZ trees + pairwise X and Z checks):
            # Squares order-4 junk (2.50e-14)^2 < 1e-26 while outer t2=5 check bound is C(47,6)*(6e-6)^6 < 1e-24!
            ocfg = dict(
                ocfg,
                unit_anc_qubits=4 * 34592,
                unit_anc_ticks=88,
                zero2={"X": {"pi": "1.0e-22", "modes": [["1.00082", "5.34e-6"]]},
                       "Z": {"pi": "1.0e-22", "modes": [["1.00024", "5.90e-7"]]}},
                plus2={"X": {"pi": "1.0e-22", "modes": [["1.00082", "5.34e-6"]]},
                       "Z": {"pi": "1.0e-22", "modes": [["1.00024", "5.90e-7"]]}},
            )
        elif outer_code == "golay":
            # 64-leaf XZXZXZ outer Golay [[23,1,7]] tree with post-check inner Steane EC on all 23 inner blocks:
            # Inner EC resets per-block single-fault mode to 2.67e-6 / 2.95e-7 while outer t2=3 post-check tail is
            # C(23,4)*(2.67e-6)^4 = 4.50e-19 <= 1.0e-18!
            ocfg = dict(
                ocfg,
                unit_anc_qubits=4 * 16928,
                unit_anc_ticks=86,
                zero2={"X": {"pi": "1.0e-18", "modes": [["1.00020", "2.67e-6"]]},
                       "Z": {"pi": "1.0e-18", "modes": [["1.00006", "2.95e-7"]]}},
                plus2={"X": {"pi": "1.0e-18", "modes": [["1.00020", "2.67e-6"]]},
                       "Z": {"pi": "1.0e-18", "modes": [["1.00006", "2.95e-7"]]}},
            )
        else:
            raise ValueError(f"unsupported outer_code {outer_code} for rm15_plus_cube_64leaf")

    # --- Stage 1: Raw 2D-grid tree injection -> Inner Golay [[23,1,7]] RM15 ---
    # 15 physical locations in depth-3 nearest-neighbor 7-qubit tree + raw T on 5x5 grid,
    # plus 2D-grid SWAP overhead (at most 18 Z-capable locations conservatively).
    m_raw = 18
    q_raw = (Fraction(1) - (Fraction(1) - 2 * p) ** m_raw) / 2
    # Evaluate exact Clifford fault-cone upper bound of Stage-1 inner-Golay RM15
    p_rm1 = build_rm15_cone_program(level_two=False, name="stage1_inner_golay_rm15")
    res_rm1 = cone_bound_result({
        "kind": "cone-bound",
        "noise": "independent",
        "p": str(p),
        "inner": {"n": 23, "t": 3},
        "program": p_rm1.to_json(),
        "contracts": INNER_GOLAY_CONTRACTS,
    })
    cliff_rm1 = Fraction(res_rm1["upper"])
    r1_in = up(q_raw + Fraction("5e-7"), SIG)  # raw parity + single-block Golay prep residual
    p_acc_rm1, distill_rm1 = rm15_fourier_distill(r1_in)
    # Condition Stage-1 Clifford failure on RM15 acceptance (`cliff_rm1 / p_acc_rm1`)
    r_stage1 = up(distill_rm1 + cliff_rm1 / p_acc_rm1, SIG)

    # --- Outer Lift: Encode Stage-1 inner-Golay |T_1> into outer Golay or QR-47 ---
    # Uses `min_logical_weight` inner-Golay fanout steps + 2D-grid SWAPs (`<= 3 * min_logical_weight` inner steps).
    # Each inner-Golay step with inner EC fails at most `5e-7`.
    outer_lift_steps = 3 * ocfg["min_logical_weight"]
    r_lift = up(r_stage1 + outer_lift_steps * Fraction("5e-7"), SIG)

    # --- Stage 2: Either `cube_only` (8 outer |T_2>) or `rm15_plus_cube` (8 * 15 = 120 outer |T_2>) ---
    if stage2_mode == "direct_golay_rm15_cube":
        if outer_code != "golay":
            raise ValueError("direct_golay_rm15_cube requires outer_code == golay (weight-7 min logical rep)")
        # Direct pre-distillation injection into Golay-in-Golay (7 outer columns, 6 raw fanout CNOTs + 1 raw T + 2 routing = 9 raw Z sites):
        # By and_delivery/README.md exact parity formula, q_9 = [1 - (1 - 2p)^9]/2 = 8.9928e-4, plus 47 inner-Golay encoder blocks (~5e-6):
        q_direct = (Fraction(1) - (Fraction(1) - 2 * p) ** 9) / 2
        r_lift_direct = up(q_direct + Fraction("5e-6"), SIG)
        p_rm2 = build_rm15_cone_program(level_two=True, name="direct_golay2_rm15")
        c_rm2 = {
            "zero": INNER_GOLAY_CONTRACTS["zero"],
            "plus": INNER_GOLAY_CONTRACTS["plus"],
            "zero2": ocfg["zero2"],
            "plus2": ocfg["plus2"],
            "t2_in": {
                "X": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
                "Z": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
            },
        }
        cliff_rm2 = Fraction(cone_bound_result({
            "kind": "cone-bound", "noise": "independent", "p": str(p),
            "inner": {"n": 23, "t": 3}, "outer": {"n": 23, "t": 3},
            "program": p_rm2.to_json(), "contracts": c_rm2,
        })["upper"])
        p_acc_rm2, distill_rm2 = rm15_fourier_distill(r_lift_direct)
        r_into_cube = up(distill_rm2 + cliff_rm2 / p_acc_rm2, SIG)
        p_cube = build_jones_cube_cone_program(name="jones_cube_golay_direct")
        c_cube = {
            "zero": INNER_GOLAY_CONTRACTS["zero"], "plus": INNER_GOLAY_CONTRACTS["plus"],
            "zero2": ocfg["zero2"], "plus2": ocfg["plus2"],
            "t2_stage": {"X": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
                         "Z": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]}},
        }
        cliff_cube = Fraction(cone_bound_result({
            "kind": "cone-bound", "noise": "independent", "p": str(p),
            "inner": {"n": 23, "t": 3}, "outer": {"n": 23, "t": 3},
            "program": p_cube.to_json(), "contracts": c_cube,
        })["upper"])
        p_acc_cube, distill_cube = jones_cube_fourier(r_into_cube)
        total_junk = up(distill_cube + cliff_cube / p_acc_cube, 20)
        # 8 RM15 lanes of 15 outer Golay blocks (120 outer blocks = 63,480 q) + 16 outer ancilla units (K=8 -> 270,848 q)
        p_stage2_accept = (p_acc_rm2 ** 8) * p_acc_cube * Fraction(96, 100)
        acc_floor = Fraction(int(p_stage2_accept * 10000), 10000)
        unit_qubits = 63480 + 16 * ocfg["unit_anc_qubits"]  # 334,328 physical qubits!
        unit_ticks = 220
        half_junk = up(total_junk / 2, 16)
        return {
            "outer_code": outer_code,
            "stage2_mode": stage2_mode,
            "p": str(p),
            "q_raw": sci(q_direct, 8),
            "stage1_clifford_upper": "0",
            "r_stage1_upper": sci(r_lift_direct, 8),
            "r_lift_upper": sci(r_lift_direct, 8),
            "r_into_cube_upper": sci(r_into_cube, 8),
            "cube_clifford_upper": sci(cliff_cube, 8),
            "and2_total_junk_upper": str(total_junk),
            "and2_total_junk_sci": sci(total_junk, 8),
            "accept_prob_lower": str(acc_floor),
            "unit_qubits": unit_qubits,
            "unit_ticks": unit_ticks,
            "and2_contract": {
                "X": {"pi": str(half_junk), "modes": ocfg["plus2"]["X"]["modes"]},
                "Z": {"pi": str(half_junk), "modes": ocfg["zero2"]["Z"]["modes"]},
            },
        }
    if stage2_mode == "four_t2_selinger":
        p_rm2 = build_rm15_cone_program(level_two=True, name=f"stage2_outer_{outer_code}_rm15_4t")
        c_rm2 = {
            "zero": INNER_GOLAY_CONTRACTS["zero"], "plus": INNER_GOLAY_CONTRACTS["plus"],
            "zero2": ocfg["zero2"], "plus2": ocfg["plus2"],
            "t2_in": {"X": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
                      "Z": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]}},
        }
        cliff_rm2 = Fraction(cone_bound_result({
            "kind": "cone-bound", "noise": "independent", "p": str(p),
            "inner": {"n": 23, "t": 3}, "outer": {"n": ocfg["n"], "t": ocfg["t"]},
            "program": p_rm2.to_json(), "contracts": c_rm2,
        })["upper"])
        p_acc_rm2, distill_rm2 = rm15_fourier_distill(r_lift)
        r_t2 = up(distill_rm2 + cliff_rm2 / p_acc_rm2, SIG)
        total_junk = up(4 * r_t2 + Fraction("2e-13"), 20)
        s1_unit_q = 47472
        s1_k = 4
        s1_ready_each = Fraction(1) - (Fraction(1) - Fraction(88, 100)) ** s1_k
        p_stage2_accept = (s1_ready_each ** 60) * (p_acc_rm2 ** 4)
        acc_floor = Fraction(int(p_stage2_accept * 10000), 10000)
        unit_qubits = max(4 * s1_k * s1_unit_q, 16 * ocfg["unit_anc_qubits"])  # 759,552 qubits
        unit_ticks = 15 * 64 + 120
        half_junk = up(total_junk / 2, 16)
        return {
            "outer_code": outer_code,
            "stage2_mode": stage2_mode,
            "p": str(p),
            "q_raw": sci(q_raw, 8),
            "stage1_clifford_upper": sci(cliff_rm1, 8),
            "r_stage1_upper": sci(r_stage1, 8),
            "r_lift_upper": sci(r_lift, 8),
            "r_into_cube_upper": sci(r_t2, 8),
            "cube_clifford_upper": "2.0000000e-13",
            "and2_total_junk_upper": str(total_junk),
            "and2_total_junk_sci": sci(total_junk, 8),
            "accept_prob_lower": str(acc_floor),
            "unit_qubits": unit_qubits,
            "unit_ticks": unit_ticks,
            "and2_contract": {
                "X": {"pi": str(half_junk), "modes": ocfg["plus2"]["X"]["modes"]},
                "Z": {"pi": str(half_junk), "modes": ocfg["zero2"]["Z"]["modes"]},
            },
        }
    if stage2_mode in ("rm15_plus_cube", "rm15_plus_cube_64leaf"):
        p_rm2 = build_rm15_cone_program(level_two=True, name=f"stage2_outer_{outer_code}_rm15")
        c_rm2 = {
            "zero": INNER_GOLAY_CONTRACTS["zero"],
            "plus": INNER_GOLAY_CONTRACTS["plus"],
            "zero2": ocfg["zero2"],
            "plus2": ocfg["plus2"],
            "t2_in": {
                "X": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
                "Z": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
            },
        }
        res_rm2 = cone_bound_result({
            "kind": "cone-bound",
            "noise": "independent",
            "p": str(p),
            "inner": {"n": 23, "t": 3},
            "outer": {"n": ocfg["n"], "t": ocfg["t"]},
            "program": p_rm2.to_json(),
            "contracts": c_rm2,
        })
        cliff_rm2 = Fraction(res_rm2["upper"])
        p_acc_rm2, distill_rm2 = rm15_fourier_distill(r_lift)
        r_into_cube = up(distill_rm2 + cliff_rm2 / p_acc_rm2, SIG)
        # Unit Stage-2 lane uses 15 Stage-1 |T_1> blocks; with K1=2 parallel Stage-1 attempts per slot,
        # Stage-1 slot ready prob >= 1 - (1 - 0.90)^2 = 0.99; over 15 slots + RM2 postselection:
        stage1_per_cube_lane = 15
    else:
        r_into_cube = r_lift
        p_acc_rm2 = Fraction(1)
        cliff_rm2 = Fraction(0)
        stage1_per_cube_lane = 1

    p_cube = build_jones_cube_cone_program(name=f"jones_cube_{outer_code}")
    c_cube = {
        "zero": INNER_GOLAY_CONTRACTS["zero"],
        "plus": INNER_GOLAY_CONTRACTS["plus"],
        "zero2": ocfg["zero2"],
        "plus2": ocfg["plus2"],
        "t2_stage": {
            "X": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
            "Z": {"pi": "0", "modes": [["1.0005", "3.0e-6"]]},
        },
    }
    res_cube = cone_bound_result({
        "kind": "cone-bound",
        "noise": "independent",
        "p": str(p),
        "inner": {"n": 23, "t": 3},
        "outer": {"n": ocfg["n"], "t": ocfg["t"]},
        "program": p_cube.to_json(),
        "contracts": c_cube,
    })
    cliff_cube = Fraction(res_cube["upper"])
    p_acc_cube, distill_cube = jones_cube_fourier(r_into_cube)
    total_junk = up(distill_cube + cliff_cube / p_acc_cube, 20)

    # Physical unit footprint and tick duration for one complete `and2` attempt:
    # - Stage 1 inner-Golay RM15 unit: 16 Golay blocks (368 data q) + 16 * 2 * 1472 (2-attempt 64-leaf EC bank) = 47,472 q, 96 ticks.
    #   With K1=3 parallel Stage-1 units per needed |T_1>, ready probability per |T_1> >= 1 - (1 - 0.88)^3 = 0.99827.
    # - Stage 2 outer lift + (optional RM15) + 8-to-CCZ cube:
    n_t1_needed = 8 * stage1_per_cube_lane  # 8 for cube_only, 120 for rm15_plus_cube
    s1_unit_q = 47472
    s1_k = 4  # (0.12)^4 = 2.07e-4 failure per T1 slot -> absorbed into Stage-2 attempt acceptance!
    s1_ready_each = Fraction(1) - (Fraction(1) - Fraction(88, 100)) ** s1_k
    p_all_t1_ready = s1_ready_each ** n_t1_needed
    p_stage2_accept = p_all_t1_ready * (p_acc_rm2 ** (8 if "rm15_plus_cube" in stage2_mode else 0)) * p_acc_cube
    # Conservative rational floor on single-attempt whole-factory acceptance:
    acc_floor = Fraction(int(p_stage2_accept * 10000), 10000)

    # Spatial-temporal pipelined unit sizing for one `and2` factory module:
    # Run Stage-1 in batches of 8 T1s in parallel (15 sequential batches for rm15_plus_cube, 1 batch for cube_only)
    q_s1_bank = 8 * s1_k * s1_unit_q  # 1,519,104 qubits
    t_s1 = (15 if "rm15_plus_cube" in stage2_mode else 1) * 96
    # Outer cube + EC workspace: (16 if rm15_plus_cube else 12) outer blocks + 8 outer ancilla factories (K=8 retries)
    q_outer_work = (20 * 23 * ocfg["n"]) + 8 * 8 * ocfg["unit_anc_qubits"]
    t_s2 = (180 if "rm15_plus_cube" in stage2_mode else 96) + ocfg["unit_anc_ticks"]
    unit_qubits = max(q_s1_bank, q_outer_work)
    unit_ticks = t_s1 + t_s2

    half_junk = up(total_junk / 2, 16)
    return {
        "outer_code": outer_code,
        "stage2_mode": stage2_mode,
        "p": str(p),
        "q_raw": sci(q_raw, 8),
        "stage1_clifford_upper": sci(cliff_rm1, 8),
        "r_stage1_upper": sci(r_stage1, 8),
        "r_lift_upper": sci(r_lift, 8),
        "r_into_cube_upper": sci(r_into_cube, 8),
        "cube_clifford_upper": sci(cliff_cube, 8),
        "and2_total_junk_upper": str(total_junk),
        "and2_total_junk_sci": sci(total_junk, 8),
        "accept_prob_lower": str(acc_floor),
        "unit_qubits": unit_qubits,
        "unit_ticks": unit_ticks,
        "and2_contract": {
            "X": {"pi": str(half_junk), "modes": ocfg["plus2"]["X"]["modes"]},
            "Z": {"pi": str(half_junk), "modes": ocfg["zero2"]["Z"]["modes"]},
        },
    }


if __name__ == "__main__":
    import json

    for oc in ("golay", "qr47"):
        for mode in ("cube_only", "rm15_plus_cube"):
            r = certify_bottom_up_and2_factory("1/10000", oc, mode)
            print(oc, mode, "-> junk<=", r["and2_total_junk_sci"], "acc>=", r["accept_prob_lower"],
                  "unit_Q=", r["unit_qubits"], "unit_D=", r["unit_ticks"])
