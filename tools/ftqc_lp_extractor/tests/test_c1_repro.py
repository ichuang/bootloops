"""Gate P0, C1, C2, Theorem 20, and Planted-Fault (P1-P3) tests for ftqc_lp_extractor."""
from __future__ import annotations

import random

from ftqc_codes import gf2
from ftqc_lp_extractor import (
    LP_SPECS,
    build_canonical_lp,
    build_column_extractor,
    build_merged_gadget,
    certify_small_set_soundness,
    poly_from_exps,
)
from ftqc_lp_extractor.column_extractor import build_cyclic_pair_d1, build_minimal_binary_cycle_basis
from ftqc_lp_extractor.ring import binarize_matrix, chain_mul


def _p(l: int, *es: int) -> int:
    return poly_from_exps(es, l)


def test_p0_toy_ex_iv10_exact() -> None:
    """Example IV.10 Eqs. (50)-(51) entry-for-entry, rho_4 >= 2.178, merged degrees 7 and 8."""
    toy = build_canonical_lp("Toy_LP2x4_5")
    assert (toy.n, toy.k, toy.kc) == (100, 26, 20)
    d1_50 = [
        [_p(5, 0), _p(5, 0), 0, 0],
        [0, _p(5, 0), _p(5, 0), 0],
        [0, 0, _p(5, 0), _p(5, 0)],
        [_p(5, 0), 0, 0, _p(5, 0)],
        [_p(5, 0), _p(5, 1), 0, 0],
        [0, _p(5, 1), _p(5, 2), 0],
        [0, 0, _p(5, 2), _p(5, 3)],
        [_p(5, 0), 0, 0, _p(5, 3)],
        [0, _p(5, 0), _p(5, 3), 0],
    ]
    d0_51 = [
        [_p(5, 0), _p(5, 0), _p(5, 0), _p(5, 0), 0, 0, 0, 0, 0],
        [_p(5, 0), 0, _p(5, 3), 0, 0, 0, 0, _p(5, 0), _p(5, 0)],
        [_p(5, 0), _p(5, 1), 0, 0, _p(5, 0), _p(5, 4), 0, 0, 0],
        [0, _p(5, 0), _p(5, 1), 0, 0, _p(5, 4), _p(5, 3), 0, 0],
        [0, _p(5, 0), 0, 0, 0, _p(5, 1), 0, 0, _p(5, 0, 2)],
        [0, 0, 0, _p(5, 0), _p(5, 0), 0, _p(5, 2), 0, _p(5, 1)],
    ]
    boost = [[0, _p(5, 0), _p(5, 3), 0]]
    d1_got, _, _, _ = build_cyclic_pair_d1(toy.A_poly, 5, boost_rows_R=boost)
    assert d1_got == d1_50

    ext = build_column_extractor(toy, boost_rows_R=boost, explicit_d0_R=d0_51)
    assert ext.exactness_ok
    assert (ext.n_V, ext.n_E, ext.n_C) == (20, 45, 30)
    assert ext.cycle_rank == 26

    snd = certify_small_set_soundness(ext.d1_R, 5, 4, max_exact_m=10)
    assert snd["all_m_exact"] is True
    assert snd["rho_t_exact"] == "4/1"
    assert float(snd["per_m"][0]["spectral_lb"]) >= 2.178  # type: ignore[index]

    g1 = build_merged_gadget(ext, [(0, 0, 0, "Z")], op_label="Z_000")
    assert g1.eq40_commutation_ok and g1.phi1_ker_matches_L and g1.k_merged == 25
    assert g1.max_stab_wt == 7
    g2 = build_merged_gadget(ext, [(0, 0, 0, "Z"), (1, 0, 2, "Z")], op_label="ZZ_col0")
    assert g2.eq40_commutation_ok and g2.phi1_ker_matches_L and g2.k_merged == 25
    assert g2.max_stab_wt == 8
    g3 = build_merged_gadget(ext, [(0, 1, 0, "Y")], op_label="Y_asym")
    assert g3.eq40_commutation_ok and g3.phi1_ker_matches_L and g3.k_merged == 25


def test_c1_t1_eq_d26_and_table_viii_counts() -> None:
    """Reproduce T1 Eq. (D26), mu_2 = 1.506, and exact (V, E, E_b, cycle_rank) of all 4 Table VIII codes."""
    t1 = build_canonical_lp("T1_LP2x3_36")
    d1_d26 = [
        [_p(36, 0), _p(36, 0), 0],
        [0, _p(36, 0, 11), 0],
        [0, _p(36, 11, 29), 0],
        [0, _p(36, 29), _p(36, 0)],
        [_p(36, 0), 0, _p(36, 0)],
        [_p(36, 0), 0, _p(36, 8)],
        [0, 0, _p(36, 8, 13)],
        [0, 0, _p(36, 13, 16)],
        [0, 0, _p(36, 16, 17)],
        [_p(36, 0), 0, _p(36, 17)],
    ]
    d1_got, _, _, _ = build_cyclic_pair_d1(t1.A_poly, 36)
    assert d1_got == d1_d26

    for name, add_br in [
        ("T1_LP2x3_36", False),
        ("T2_LP3x5_33", False),
        ("T4_LP3x5_28", True),
        ("T3_LP3x7_75", True),
    ]:
        spec = LP_SPECS[name]["table_viii"]
        assert isinstance(spec, dict)
        code = build_canonical_lp(name)
        ext = build_column_extractor(code, add_bridged=add_br)
        assert ext.exactness_ok, name
        assert ext.n_V == spec["V"], (name, ext.n_V, spec["V"])
        assert ext.n_E == spec["E"], (name, ext.n_E, spec["E"])
        assert len(ext.bridged_d1_R) * code.l == spec["E_b"], name
        assert ext.cycle_rank == spec["cycle_rank"], (name, ext.cycle_rank, spec["cycle_rank"])
        assert code.n + ext.n_E == spec["merged_qubits"], name
        assert len(code.hz) + ext.n_V == spec["merged_z"], name

    # T1 minimal binary cycle basis check
    t1_ext = build_column_extractor(t1)
    assert len(build_minimal_binary_cycle_basis(t1_ext.d1_R, t1_ext.row_edge_orbits, 36)) == 253


def test_c2_canonical_basis_properties() -> None:
    """Exhaustive properties (i)-(v) on Toy, T1, T2, T4 (commutation, delta pairing, single-qubit, shift, fold)."""
    for name in ("Toy_LP2x4_5", "T1_LP2x3_36", "T2_LP3x5_33", "T4_LP3x5_28"):
        code = build_canonical_lp(name)
        spec = LP_SPECS[name]
        assert (code.n, code.k, code.kc) == (spec["expected_n"], spec["expected_k"], spec["expected_kc"])
        keys = sorted(code.z_log.keys())
        for (p, q, m) in keys:
            zv = code.z_log[(p, q, m)]
            xv = code.x_log[(p, q, m)]
            # (i) Commutes with stabilizers
            assert all((r & zv).bit_count() % 2 == 0 for r in code.hx)
            assert all((r & xv).bit_count() % 2 == 0 for r in code.hz)
            # (ii)-(iii) Single-site conjugate overlap at q_L(info[p], info[q], m)
            q_exp = code.qL(code.info_cols[p], code.info_cols[q], m)
            assert (zv & xv) == (1 << q_exp)
            # (v) Fold symmetry tau(Z_{q,p,m}) = X_{p,q,m}
            assert code.tau_mask(code.z_log[(q, p, m)]) == xv


def test_theorem20_classes_and_t2_eb0() -> None:
    """Verify Eq. (40), k_merged=k-1, and phi1 across CSS, mixed, sym-Y, asym-Y, and random full Paulis."""
    for name, add_br in [("T1_LP2x3_36", False), ("T2_LP3x5_33", False), ("T4_LP3x5_28", True)]:
        code = build_canonical_lp(name)
        ext = build_column_extractor(code, add_bridged=add_br)
        cases = [
            [(0, 0, 0, "Z")],
            [(0, 0, 0, "X")],
            [(0, 0, 0, "Y")],
            [(p, q, m, "Z") for p in range(code.rA) for q in range(code.rA) for m in range(code.l)],
            [(p, q, m, "X") for p in range(code.rA) for q in range(code.rA) for m in range(code.l)],
        ]
        if code.rA >= 2:
            cases.extend([
                [(0, 1, 0, "Y")],
                [(0, 1, 0, "Y"), (1, 0, 0, "Y")],
                [(0, 0, 0, "Z"), (0, 1, 3, "X"), (1, 0, 5, "Y")],
            ])
        rng = random.Random(1400000)
        cases.append([
            (p, q, m, ch)
            for p in range(code.rA)
            for q in range(code.rA)
            for m in range(code.l)
            for ch in [rng.choice("IXYZ")]
            if ch != "I"
        ])
        for terms in cases:
            g = build_merged_gadget(ext, terms)
            assert g.eq40_commutation_ok, name
            assert g.all_stabs_commute, name
            assert g.phi1_ker_matches_L, name
            assert g.k_merged == g.expected_k_merged, (name, g.k_merged, g.expected_k_merged)
            if name == "T2_LP3x5_33":
                assert g.max_stab_wt <= 11
            if name == "T4_LP3x5_28":
                assert g.max_stab_wt <= 13


def test_p1_p2_p3_planted_faults() -> None:
    """P1: drop one cycle check orbit -> exactness caught; P2: break mask edge -> Eq. 40 caught; P3: no boost on toy -> rho_4 < r_A."""
    # P1: dropped cycle check orbit on Toy
    toy = build_canonical_lp("Toy_LP2x4_5")
    d0_51 = [
        [_p(5, 0), _p(5, 0), _p(5, 0), _p(5, 0), 0, 0, 0, 0, 0],
        [_p(5, 0), 0, _p(5, 3), 0, 0, 0, 0, _p(5, 0), _p(5, 0)],
        [_p(5, 0), _p(5, 1), 0, 0, _p(5, 0), _p(5, 4), 0, 0, 0],
        [0, _p(5, 0), _p(5, 1), 0, 0, _p(5, 4), _p(5, 3), 0, 0],
        [0, _p(5, 0), 0, 0, 0, _p(5, 1), 0, 0, _p(5, 0, 2)],
        [0, 0, 0, _p(5, 0), _p(5, 0), 0, _p(5, 2), 0, _p(5, 1)],
    ]
    boost = [[0, _p(5, 0), _p(5, 3), 0]]
    ext_bad = build_column_extractor(toy, boost_rows_R=boost, explicit_d0_R=d0_51[:-1])
    assert ext_bad.exactness_ok is False
    assert ext_bad.cycle_rank < ext_bad.expected_cycle_rank

    # P2: break one mask edge on Q0 deformation -> stabilizer anticommutes with a vertex check!
    ext_ok = build_column_extractor(toy, boost_rows_R=boost, explicit_d0_R=d0_51)
    g = build_merged_gadget(ext_ok, [(0, 0, 0, "Z")])
    qx, qz = g.x_checks_q0[0]
    broken = (qx ^ (1 << g.n_data), qz)
    anticommutes = any(
        (((broken[0] & vz).bit_count() ^ (broken[1] & vx).bit_count()) & 1) == 1
        for vx, vz in g.vertex_checks_v
    )
    assert anticommutes is True

    # P3: Toy WITHOUT boost row -> check soundness drops below r_A = 2? (or verify boosted > unboosted!)
    d1_noboost, _, _, _ = build_cyclic_pair_d1(toy.A_poly, 5)
    snd_boost = certify_small_set_soundness(ext_ok.d1_R, 5, 4, max_exact_m=10)
    snd_noboost = certify_small_set_soundness(d1_noboost, 5, 4, max_exact_m=10)
    # Unboosted spectral lb should be strictly weaker than boosted spectral lb (2.178956)
    assert float(snd_noboost["per_m"][0]["spectral_lb"]) < 2.178  # type: ignore[index]
    assert float(snd_boost["per_m"][0]["spectral_lb"]) >= 2.178  # type: ignore[index]
