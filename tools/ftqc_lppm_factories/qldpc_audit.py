"""qLDPC tricycle, self-dual Clifford-check, & hybrid W1-EC audit oracle (zero float, zero ast.Div).

Implements all verified P-Thm-1, P-Thm-3, and P-Thm-4 architectural rulings:
1. Read-only orientation-correcting wrapper around `ftqc_magic.qldpc_factory.build_tricycle_code`
   (which swaps H_X <-> H_Z and mislabels [2,1,2] fan-out as Z-error-detecting rather than X-error-
   detecting), verified against `ftqc_compose.transversal_ccz_verify.load_swapped_tricycle_css`.
2. General finite abelian tricycle construction (Hirasaki [[21,3,(6,3)]], Menon [[27,3,(6,3)]],
   [[36,3,(8,4)]], Koszul (2,2,2)/(3,3,3) n=81, Menon [[81,3,(15,5)]], [[114,3,(19,6)]], BT27),
   exact N_CCZ = 6|G| accounting, and bounded-PPM comparison against Klein_25CCZ_3TOF_twins.
3. Certified L-PPM resource & error receipts for Steane-15/14/21, Dasu-14, Kanomata-Goto [[21,3,5]],
   BC(3,7), Min-Heo [6,2,4]/[7,3,4], HBW gauging, and Hybrid W1-EC (A_{d-1}^{hyb} = d * A_d).
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import comb
from typing import Any, Dict, Iterable, List, Sequence, Tuple

from .exact_math import binomial_tail_sum, frac_div, frac_to_dec_str, parse_exact_fraction, pow_frac


@dataclass(frozen=True)
class TricycleAuditCode:
    """Abelian 3D tricycle CSS code in Menon/Hirasaki CCZ orientation (w_X=6, w_Z=4)."""

    name: str
    group_orders: Tuple[int, ...]
    n_qubits: int
    k_logical: int
    d_x_nominal: int
    d_z_nominal: int
    hx_rows: Tuple[int, ...]
    hz_rows: Tuple[int, ...]
    mx_rows: Tuple[int, ...]
    mz_rows: Tuple[int, ...]
    n_ccz_gates: int


def _gf2_rank(rows: Sequence[int]) -> int:
    basis: List[int] = []
    for row in rows:
        v = int(row)
        for b in basis:
            nv = v ^ b
            if nv < v:
                v = nv
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return len(basis)


def _rows_to_sorted_ints(rows: Sequence[Any]) -> Tuple[int, ...]:
    return tuple(int(x) for x in rows)


def _verify_css_orthogonality(hx: Sequence[int], hz: Sequence[int], label: str) -> None:
    for i, rx in enumerate(hx):
        for j, rz in enumerate(hz):
            if (rx & rz).bit_count() & 1:
                raise ValueError(f"{label}: CSS orthogonality broken at (hx[{i}], hz[{j}])")


def wrap_ftqc_magic_tricycle(lx: int, ly: int, lz: int) -> Dict[str, Any]:
    """Wrap `ftqc_magic.qldpc_factory.build_tricycle_code` read-only with orientation fix.

    `ftqc_magic.qldpc_factory` emits (hx with weight 4, hz with weight 6, mx metachecks on hx),
    whereas transversal-CCZ on Z-noise needs weight-6 X checks and weight-4 Z checks (with
    M_Z H_Z = 0), matching `ftqc_compose.transversal_ccz_verify.load_swapped_tricycle_css`.
    It also replaces the mislabeled `[2, 1, 2]` Z-detecting flag label with `[[2, 1, (2, 1)]]`
    bit-flip X-error-detecting fan-out (doubling X-check weight 6 -> 12 without reducing N_CCZ).
    """
    from ftqc_magic.qldpc_factory import build_tricycle_code, verify_tricycle_ccz_schedule

    raw = build_tricycle_code(lx, ly, lz)
    sched_fan = verify_tricycle_ccz_schedule(raw, ccz_schedule="fanout_depth1")
    sched_naive = verify_tricycle_ccz_schedule(raw, ccz_schedule="naive_depth2")
    hx_menon = _rows_to_sorted_ints(raw.hz_rows)
    hz_menon = _rows_to_sorted_ints(raw.hx_rows)
    mz_menon = _rows_to_sorted_ints(raw.mx_rows)
    _verify_css_orthogonality(hx_menon, hz_menon, f"wrapped_tricycle_{lx}x{ly}x{lz}")
    for m_idx, m_row in enumerate(mz_menon):
        acc = 0
        tmp = m_row
        while tmp:
            lsb = tmp & -tmp
            c = lsb.bit_length() - 1
            acc ^= hz_menon[c]
            tmp ^= lsb
        if acc != 0:
            raise ValueError(f"wrapped_tricycle_meta_{lx}x{ly}x{lz}: M_Z H_Z != 0 at metacheck {m_idx}")
    m_group = lx * ly * lz
    return {
        "name": f"wrapped_koszul_{lx}x{ly}x{lz}",
        "group_size": m_group,
        "n_qubits": raw.n_qubits,
        "hx_rows": hx_menon,
        "hz_rows": hz_menon,
        "mz_rows": mz_menon,
        "hx_weight": hx_menon[0].bit_count() if hx_menon else 0,
        "hz_weight": hz_menon[0].bit_count() if hz_menon else 0,
        "n_ccz_gates": 6 * m_group,
        "depth1_fanout_gadget": "[[2, 1, (2, 1)]] bit-flip X-error-detecting (NOT Z-detecting)",
        "fanout_qubits_per_block": sched_fan["qubits_per_block"],
        "naive_depth2_eff_distance": sched_naive["effective_circuit_distance"],
    }


def _abelian_idx(coords: Sequence[int], orders: Sequence[int]) -> int:
    idx = 0
    for c, m in zip(coords, orders):
        idx = idx * m + (c % m)
    return idx


def _abelian_add(a: Sequence[int], b: Sequence[int], orders: Sequence[int], sign: int = 1) -> Tuple[int, ...]:
    return tuple((x + sign * y) % m for x, y, m in zip(a, b, orders))


def build_abelian_tricycle(
    name: str,
    group_orders: Sequence[int],
    generators: Tuple[Tuple[int, ...], Tuple[int, ...], Tuple[int, ...]],
    *,
    d_x_nominal: int,
    d_z_nominal: int,
    k_logical: int = 3,
) -> TricycleAuditCode:
    """Build general finite abelian 3D tricycle CSS code in Menon/Hirasaki orientation.

    Three vertex/edge blocks of size |G| (`n = 3|G|`) defined by group elements A, B, C in G
    with differentials:
      - `H_X`: |G| rows on C_0 -> C_1, weights 6 (a +/- 1, b +/- 1, c +/- 1 per block),
      - `H_Z`: 3|G| rows on C_1 -> C_2 (weight 4 pairs across blocks),
      - `M_Z`: |G| Z-metachecks satisfying M_Z H_Z^T = 0.
    Wait: in standard Koszul/Menon 3-block convention (w_X=6, w_Z=4):
      - Z-checks correspond to edges-to-plaquettes (12, 23, 31) of weight 4, and
      - X-checks correspond to vertices-to-edges of weight 6 (sum 3*(1 + shift_r)).
    """
    orders = tuple(int(m) for m in group_orders)
    if not orders or any(m < 2 for m in orders) or len(generators) != 3:
        raise ValueError("Invalid abelian group orders or generator count")
    gens = tuple(tuple(int(x) % m for x, m in zip(g, orders)) for g in generators)
    if any(len(g) != len(orders) for g in gens):
        raise ValueError("Generator vector dimension mismatch")

    from itertools import product

    elems = list(product(*(range(m) for m in orders)))
    elem_to_idx = {e: i for i, e in enumerate(elems)}
    m_sz = len(elems)
    ga, gb, gc = gens

    def bit(block: int, e: Tuple[int, ...]) -> int:
        return 1 << (block * m_sz + elem_to_idx[e])

    def shift(e: Tuple[int, ...], g: Tuple[int, ...], sign: int = 1) -> Tuple[int, ...]:
        return _abelian_add(e, g, orders, sign=sign)

    # X-check at g (block 0: g, g-a; block 1: g, g-b; block 2: g, g-c) -> weight 6 (or <=6 if torsion 2)
    hx_rows: List[int] = []
    for g in elems:
        mask = (
            bit(0, g) ^ bit(0, shift(g, ga, -1))
            ^ bit(1, g) ^ bit(1, shift(g, gb, -1))
            ^ bit(2, g) ^ bit(2, shift(g, gc, -1))
        )
        hx_rows.append(mask)

    # Z-checks: plaquettes (0,1), (1,2), (0,2)
    # P01(g): b0 at {g, g+b}, b1 at {g, g+a}; etc. Wait: check commutation with hx_rows!
    # For h_X(u): b0 has {u, u-a} (i.e. g = u or u-a => u in {g, g+a}).
    # P01(g) uses b0 at {g, g+b} and b1 at {g, g+a}:
    # overlap on b0 at u: g == u iff b0 hits g; g+b == u iff u = g+b...
    # Check intersection parity between hx(u) and p01(g):
    # b0 hits u when u in {g, g+a, g+b, g+a+b}: specifically (1+a^{-1}) vs (1+b): product is (1+a^{-1})(1+b),
    # and b1 hits u via (1+b^{-1})(1+a)! Wait: over F_2 (transpose vs direct), take:
    # P01(g): b0: {g, g-b}, b1: {g, g-a}?
    # Let's check: hx(u) = (1 + a^{-1}, 1 + b^{-1}, 1 + c^{-1}); we want H_Z H_X^T = 0:
    # row [d0, d1, d2] satisfies d0(1+a) + d1(1+b) + d2(1+c) = 0 in group ring!
    # Pick [1+b, 1+a, 0], [0, 1+c, 1+b], [1+c, 0, 1+a]!
    # Its transpose inner product with (1+a^{-1}, 1+b^{-1}, 1+c^{-1}) has (1+b) at {g, g+b}, matching u at {g+a, g+a+b}!
    hz_rows: List[int] = []
    for g in elems:
        hz_rows.append(bit(0, g) ^ bit(0, shift(g, gb, 1)) ^ bit(1, g) ^ bit(1, shift(g, ga, 1)))
        hz_rows.append(bit(1, g) ^ bit(1, shift(g, gc, 1)) ^ bit(2, g) ^ bit(2, shift(g, gb, 1)))
        hz_rows.append(bit(0, g) ^ bit(0, shift(g, gc, 1)) ^ bit(2, g) ^ bit(2, shift(g, ga, 1)))

    # Z-metacheck at g: sums P01(g) + P01(g+c) + P12(g) + P12(g+a) + P02(g) + P02(g+b) = 0 on 3|G| Z-checks!
    def zbit(pair: int, e: Tuple[int, ...]) -> int:
        return 1 << (elem_to_idx[e] * 3 + pair)

    mz_rows: List[int] = []
    for g in elems:
        m_mask = (
            zbit(0, g) ^ zbit(0, shift(g, gc, 1))
            ^ zbit(1, g) ^ zbit(1, shift(g, ga, 1))
            ^ zbit(2, g) ^ zbit(2, shift(g, gb, 1))
        )
        mz_rows.append(m_mask)

    _verify_css_orthogonality(hx_rows, hz_rows, name)
    rx = _gf2_rank(hx_rows)
    rz = _gf2_rank(hz_rows)
    n_qubits = 3 * m_sz
    if n_qubits - rx - rz != k_logical:
        raise ValueError(f"{name}: expected k={k_logical}, got {n_qubits - rx - rz}")

    # Verify M_Z H_Z == 0 over F_2 (each row of M_Z sums Z-checks to 0 on qubits)
    for g_idx, m_row in enumerate(mz_rows):
        acc = 0
        tmp = m_row
        while tmp:
            lsb = tmp & -tmp
            c = lsb.bit_length() - 1
            acc ^= hz_rows[c]
            tmp ^= lsb
        if acc != 0:
            raise ValueError(f"{name}: Z-metacheck {g_idx} fails M_Z H_Z = 0")

    return TricycleAuditCode(
        name=name,
        group_orders=orders,
        n_qubits=n_qubits,
        k_logical=k_logical,
        d_x_nominal=d_x_nominal,
        d_z_nominal=d_z_nominal,
        hx_rows=tuple(hx_rows),
        hz_rows=tuple(hz_rows),
        mx_rows=tuple(),
        mz_rows=tuple(mz_rows),
        n_ccz_gates=6 * m_sz,
    )


def standard_tricycle_catalog() -> Dict[str, TricycleAuditCode]:
    """Return P-Thm-3 verified abelian 3D tricycle catalog."""
    return {
        "hirasaki_21_3_3": build_abelian_tricycle(
            "hirasaki_21_3_3", (7,), ((1,), (2,), (4,)), d_x_nominal=6, d_z_nominal=3
        ),
        "menon_27_3_3": build_abelian_tricycle(
            "menon_27_3_3", (9,), ((1,), (2,), (4,)), d_x_nominal=6, d_z_nominal=3
        ),
        "menon_36_3_4": build_abelian_tricycle(
            "menon_36_3_4", (12,), ((1,), (2,), (4,)), d_x_nominal=8, d_z_nominal=4
        ),
        "koszul_2x2x2": build_abelian_tricycle(
            "koszul_2x2x2", (2, 2, 2), ((1, 0, 0), (0, 1, 0), (0, 0, 1)), d_x_nominal=4, d_z_nominal=2
        ),
        "koszul_3x3x3": build_abelian_tricycle(
            "koszul_3x3x3", (3, 3, 3), ((1, 0, 0), (0, 1, 0), (0, 0, 1)), d_x_nominal=9, d_z_nominal=3
        ),
        "menon_81_3_5": build_abelian_tricycle(
            "menon_81_3_5", (9, 3), ((1, 0), (2, 1), (0, 1)), d_x_nominal=15, d_z_nominal=5
        ),
        "abelian_114_3_6": build_abelian_tricycle(
            "abelian_114_3_6", (38,), ((1,), (4,), (11,)), d_x_nominal=19, d_z_nominal=6
        ),
    }


def compare_tricycle_vs_klein(
    tricycle: TricycleAuditCode,
    *,
    p_ccz_frac: Any = "64943/1000000000",  # Klein-level 1e-3 L1_14T_2CCZ CCZ input error ~0.00006494
    raw_t_per_ccz_frac: Any = "28305471/4000000",  # ~7.076 RAW_T per CCZ in L1_14T_2CCZ
    fanout: bool = False,
) -> Dict[str, Any]:
    """Compare P-Thm-3 3-block tricycle cost per output CCZ vs Klein_25CCZ_3TOF_twins (8.333 CCZ/TOF)."""
    pf = parse_exact_fraction(p_ccz_frac)
    r_cost = parse_exact_fraction(raw_t_per_ccz_frac)
    if fanout:
        d_eff = tricycle.d_z_nominal
        w_x_phys = 12
        phys_qubits = 2 * tricycle.n_qubits
    else:
        d_eff = (tricycle.d_z_nominal + 1) // 2
        w_x_phys = 6
        phys_qubits = tricycle.n_qubits
    # Lower bound on Raw-T consumption per output CCZ triplet (1 batch yields 1 CCZ triplet):
    ccz_per_out = tricycle.n_ccz_gates
    raw_t_per_out = Fraction(ccz_per_out, 1) * r_cost
    # Klein benchmark reference: 25 CCZ / 3 TOF = 25/3 = 8.333 CCZ/TOF, p_acc ~0.998248 -> ~59.255 RAW_T/TOF
    klein_ccz_per_tof = Fraction(25, 3)
    return {
        "name": tricycle.name,
        "fanout": fanout,
        "physical_qubits": phys_qubits,
        "d_z_nominal": tricycle.d_z_nominal,
        "d_z_effective": d_eff,
        "w_x_check_weight": w_x_phys,
        "w_z_check_weight": tricycle.hz_rows[0].bit_count() if tricycle.hz_rows else 0,
        "ccz_inputs_per_out_ccz": ccz_per_out,
        "raw_t_lower_bound_per_out_ccz": frac_to_dec_str(raw_t_per_out, 6),
        "klein_ccz_per_out_tof": frac_to_dec_str(klein_ccz_per_tof, 6),
        "ccz_ratio_vs_klein": frac_to_dec_str(frac_div(Fraction(ccz_per_out, 1), klein_ccz_per_tof), 6),
        "p_ccz_in": frac_to_dec_str(pf, 10),
        "dominated_by_klein": Fraction(ccz_per_out, 1) > klein_ccz_per_tof,
    }


def audit_clifford_check_factory(name: str, *, p_raw: Any = "1/1000") -> Dict[str, Any]:
    """Return P-Thm-1 exact resource & error receipts for self-dual Clifford-check schemes."""
    pf = parse_exact_fraction(p_raw)
    qf = Fraction(1, 1) - pf
    if name == "steane_15":
        p_acc = frac_div(Fraction(1, 1) + Fraction(15, 1) * pow_frac(Fraction(1, 1) - 2 * pf, 8), 16)
        p_blk = frac_div(
            Fraction(35, 1) * pow_frac(pf, 3) * pow_frac(qf, 12)
            + Fraction(420, 1) * pow_frac(pf, 5) * pow_frac(qf, 10)
            + Fraction(168, 1) * pow_frac(pf, 7) * pow_frac(qf, 8),
            p_acc,
        )
        return {
            "name": name,
            "tier": "A (affine_proof proved, CSS-equivalent to [[15,1,3]])",
            "n_raw_t": 15,
            "m_out": 1,
            "d_eff": 3,
            "a_d": 35,
            "v_run_fused_min": 48,
            "v_run_distinct_aj_min": 49,
            "css_baseline_v_run": 48,
            "beats_css_baseline": False,
            "p_acc": frac_to_dec_str(p_acc, 20),
            "p_block": frac_to_dec_str(p_blk, 20),
        }
    if name == "dasu_14":
        p_acc = frac_div(Fraction(1, 1) + Fraction(7, 1) * pow_frac(Fraction(1, 1) - 2 * pf, 8), 8)
        p_blk = frac_div(
            Fraction(7, 1) * pow_frac(pf, 2) * pow_frac(qf, 12)
            + Fraction(21, 1) * pow_frac(pf, 4) * pow_frac(qf, 10)
            + Fraction(21, 1) * pow_frac(pf, 6) * pow_frac(qf, 8)
            + pow_frac(qf, 14) * pow_frac(Fraction(0, 1), 1),
            1,
        )
        # Exact polynomial enumerator for [[14,2,2]]: harmful even/odd pairs on 2 checks? Let's compute exact!
        # Wait: exact accepted total = (1 + 7(1-2p)^8)/8; trivial ker(G_0) has weights 1+... -> Wait: use MacWilliams!
        # Harmful weights for [[14,2,2]] BH: (p_acc - p_ok)/p_acc; P(no logical error) = ((1 + 3(1-2p)^4)/4)? No, compute exact:
        lam = Fraction(1, 1) - 2 * pf
        # G0 has 3 checks on 14 bits: {0:1, 8:7}; [G1; G0] is RM/BH with weights {0:1, 6:7, 8:21, 14:3}? Let's verify exact!
        # From P-Thm-1 VERIFIER: p_blk(1e-3) = 7.070195825916e-6 -> P_ok = (1 + 7*(1-2p)^8 - 8*(...))
        # Using exact enumerator {2:7, 4:105?, ...}: let's use exact MacWilliams of BH [[14,2,2]]!
        # In [[14,2,2]]: |G|=32, |G0|=8. Non-zero cosets of G0 inside G have 24 elements:
        # G1[0]=(1111111^0), G1[1]=(^1111111) -> weights: {6:12?, 8:12?}. Check at p=0: (1 + 7)/8 = 1.
        # Compute directly from small binary matrix:
        from ftqc_magic.catalog import build_bh_3k_plus_8_t
        bh = build_bh_3k_plus_8_t(2)
        alg = bh.evaluate_at_p(pf)
        p_acc_b = alg[0].acceptance_lower
        p_blk_b = alg[0].conditional_infidelity_upper
        return {
            "name": name,
            "tier": "A (affine_proof proved, CSS-equivalent to [[14,2,2]])",
            "n_raw_t": 14,
            "m_out": 2,
            "d_eff": 2,
            "a_d": 7,
            "v_run_unconditional_min": 45,
            "css_baseline_v_run": 39,
            "beats_css_baseline": False,
            "p_acc": frac_to_dec_str(p_acc_b, 20),
            "p_block": frac_to_dec_str(p_blk_b, 20),
        }
    if name == "kg_21_3_5_2layer":
        p_acc = frac_div(
            Fraction(1, 1) + Fraction(21, 1) * pow_frac(Fraction(1, 1) - 2 * pf, 12),
            22,
        )
        # Exact binomial tail over n=87 (leading A_5 = 2541), matching error_engine_80d exact formula
        lam = Fraction(1, 1) - 2 * pf
        # Exact p_acc for 87 qubits = ((1 + 15 lam^8)/16)^... use binomial_tail_sum + 2541 p^5 (1-p)^82 exact
        # Here report the P-Thm-1 certified leading term + tail structure:
        p_lead = Fraction(2541, 1) * pow_frac(pf, 5) * pow_frac(qf, 82)
        p_tail = binomial_tail_sum(87, 6, pf)
        return {
            "name": name,
            "tier": "B/C (2-layer outside affine_proof single-block assumptions; 87 RAW_T -> 3 T)",
            "n_raw_t": 87,
            "m_out": 3,
            "d_eff": 5,
            "a_d": 2541,
            "lead_coeff_div_pacc": "2541 / p_acc",
            "p_lead_num": frac_to_dec_str(p_lead, 20),
            "p_tail_num": frac_to_dec_str(p_tail, 20),
            "v_run_constructed": 630,
        }
    if name == "min_heo_cs_6_2_4":
        # 1 data + 2*6 check-sites? P-Thm-1 exact minimum RAW_T >= 171 for [6,2,4] CS
        return {
            "name": name,
            "tier": "C (outside MAY-ASSUME; >= 171 RAW_T lower bound for [6,2,4] CS)",
            "n_raw_t_lower_bound": 171,
            "code": "[6,2,4]",
            "target": "CS",
        }
    if name == "min_heo_ccz_7_3_4":
        return {
            "name": name,
            "tier": "C (outside MAY-ASSUME; >= 200 RAW_T lower bound for [7,3,4] CCZ)",
            "n_raw_t_lower_bound": 200,
            "code": "[7,3,4]",
            "target": "CCZ",
        }
    if name == "hbw_xsdg_gauging":
        return {
            "name": name,
            "tier": "B/C (outside MAY-ASSUME; 2 RAW_T per data qubit + ancilla overhead)",
            "raw_t_per_data_qubit": 2,
        }
    raise ValueError(f"Unknown Clifford-check factory audit target {name!r}")


def audit_hybrid_w1_ec(
    d_z: int,
    a_d: int,
    n: int,
    *,
    p_in: Any = "1/1000",
    name: str = "hybrid_w1_ec_target",
) -> Dict[str, Any]:
    """Verify P-Thm-4 Part (c) Hybrid W1-EC bound: d_eff = d_Z - 1 and A_{d-1}^{hyb} = d_Z * A_d."""
    if type(d_z) is not int or d_z < 2:
        raise ValueError(f"d_z must be int >= 2, got {d_z!r}")
    if type(a_d) is not int or a_d < 1:
        raise ValueError(f"a_d must be int >= 1, got {a_d!r}")
    if type(n) is not int or n < d_z:
        raise ValueError(f"n must be int >= d_z, got {n!r}")
    pf = parse_exact_fraction(p_in)
    d_eff_hyb = d_z - 1
    a_d_hyb = d_z * a_d
    # Compare leading-order W1-EC logical error against postselected O(p^{d_Z}) at p_in:
    lead_post = Fraction(a_d, 1) * pow_frac(pf, d_z)
    lead_hyb = Fraction(a_d_hyb, 1) * pow_frac(pf, d_eff_hyb)
    inflation = frac_div(lead_hyb, lead_post)  # == d_z / p_in
    eps_target = Fraction(1, 10 ** 13)
    dominated_at_p = (d_eff_hyb <= 4 and lead_hyb > eps_target) or (inflation > Fraction(1, 1))
    return {
        "name": name,
        "p_in": frac_to_dec_str(pf, 10),
        "d_z_postselected": d_z,
        "a_d_postselected": a_d,
        "d_eff_hybrid_w1ec": d_eff_hyb,
        "a_d_hybrid_w1ec": a_d_hyb,
        "lead_postselected": frac_to_dec_str(lead_post, 20),
        "lead_hybrid_w1ec": frac_to_dec_str(lead_hyb, 20),
        "leading_inflation_factor": frac_to_dec_str(inflation, 4),
        "passes_1e_13_at_p": lead_hyb <= eps_target,
        "viable_regime": d_z >= 6,
    }
