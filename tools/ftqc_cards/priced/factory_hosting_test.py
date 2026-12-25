"""Unit and planted-truth tests (P1, P2, P3, exact MILP, AST zero-float) for factory_hosting."""
from __future__ import annotations

import ast
import copy
import sys
import unittest
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[1]
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

from ftqc_cards.priced import factory_hosting as fh


def _make_be1_d1_factory() -> dict:
    """Synthetic L-PPM schedule matching BE1 D1 (16 PPM_IN on 5 storage qubits in 1 BB288 block).

    Phase 1 (cycles 1..12): 12 Z-PPR measurements on subsets of 5 storage qubits (q0..q4),
    with 15 raw T states injected in cycle 1 (or across waves). To mirror BE1 D1's 16 PPM_IN
    and 1 adaptive transition (Phase 1 -> Phase 2 with ell=10), cycle 1 does 12 commuting
    in-block PPMs on 12 slots? Wait: in L-PPM same-cycle PPMs must have disjoint qubit supports,
    so BE1 D1's 16 PPM_INs on 5 storage qubits take 12 cycles in Phase 1 (non-adaptive) +
    1 adaptive cycle (cycle 13) with 4 disjoint X-checks on q1..q4!
    """
    cycles = []
    # Cycle 1: allocate q0..q4 (5 storage qubits, plus 15 raw T? Here 5 INIT + 1st PPM)
    # Wait: keep 5 storage qubits q0..q4, 12 Z-PPRs in cycles 1..12 (non-adaptive),
    # then 4 disjoint X checks in cycle 13 (adaptive on cycle 12 outcome -> 1 ell=10 delay!).
    # Total PPMs = 12 + 4 = 16 PPM_INs on 1 BB288 block!
    for c in range(1, 13):
        alloc = [{"op": "INIT", "q": f"q{i}", "basis": "0"} for i in range(5)] if c == 1 else []
        mask = c
        pauli = {f"q{i}": "Z" for i in range(5) if (mask >> i) & 1}
        if len(pauli) == 1:
            # Ensure weight >= 1 (valid PPM)
            pass
        cycles.append({
            "t": c,
            "alloc": alloc,
            "ppms": [{"op": "PPM", "pauli": pauli, "out": f"ppr_{c}"}],
            "meas": [],
        })
    # Cycle 13: 4 disjoint single-qubit X checks adaptive on ppr_12, then free q1..q4
    cycles.append({
        "t": 13,
        "alloc": [],
        "pre_clif": [{"op": "LOCAL_CLIF", "q": "q0", "gate": "Z", "cond": "ppr_12"}],
        "ppms": [
            {"op": "PPM", "pauli": {f"q{i}": "X"}, "out": f"chk_{i}"}
            for i in range(1, 5)
        ],
        "meas": [{"op": "MEAS_1Q", "q": f"q{i}", "basis": "Z", "out": f"m_{i}"} for i in range(1, 5)],
    })
    return {
        "id": "be1_d1_16ppmin",
        "inputs": [],
        "outputs": {"m_F": 1, "states": [{"state_type": "T", "qubits": ["q0"]}]},
        "error_model": {"method": "rm15_exact"},
        "schedule": {"T_run": 13, "W_peak": 5, "cycles": cycles},
    }


def _make_planted_two_cluster_factory() -> dict:
    """24-qubit factory split cleanly into two 12-qubit clusters with 0 cross-block PPMs."""
    alloc1 = [{"op": "RAW_T", "q": f"a{i}"} for i in range(12)] + [{"op": "RAW_T", "q": f"b{i}"} for i in range(12)]
    ppms1 = [
        {"op": "PPM", "pauli": {f"a{2 * j}": "Z", f"a{2 * j + 1}": "Z"}, "out": f"pa_{j}"}
        for j in range(6)
    ] + [
        {"op": "PPM", "pauli": {f"b{2 * j}": "Z", f"b{2 * j + 1}": "Z"}, "out": f"pb_{j}"}
        for j in range(6)
    ]
    ppms2 = [
        {"op": "PPM", "pauli": {f"a{i}": "X" for i in range(0, 6)}, "out": "qa0"},
        {"op": "PPM", "pauli": {f"a{i}": "X" for i in range(6, 12)}, "out": "qa1"},
        {"op": "PPM", "pauli": {f"b{i}": "X" for i in range(0, 6)}, "out": "qb0"},
        {"op": "PPM", "pauli": {f"b{i}": "X" for i in range(6, 12)}, "out": "qb1"},
    ]
    ppms3 = [
        {"op": "PPM", "pauli": {f"a{i}": "Z" for i in range(12)}, "out": "za"},
        {"op": "PPM", "pauli": {f"b{i}": "Z" for i in range(12)}, "out": "zb"},
    ]
    meas3 = [{"op": "MEAS_1Q", "q": f"a{i}", "basis": "X", "out": f"ma{i}"} for i in range(1, 12)]
    meas3 += [{"op": "MEAS_1Q", "q": f"b{i}", "basis": "X", "out": f"mb{i}"} for i in range(1, 12)]
    return {
        "id": "planted_2cluster_24q",
        "inputs": [{"count": 24, "width": 1, "state_type": "T"}],
        "outputs": {"m_F": 2, "states": [{"state_type": "T", "qubits": ["a0"]}, {"state_type": "T", "qubits": ["b0"]}]},
        "error_model": {"method": "test"},
        "schedule": {
            "T_run": 3,
            "W_peak": 24,
            "cycles": [
                {"t": 1, "alloc": alloc1, "ppms": ppms1, "meas": []},
                {"t": 2, "alloc": [], "ppms": ppms2, "meas": []},
                {"t": 3, "alloc": [], "ppms": ppms3, "meas": meas3},
            ],
        },
    }


def _make_three_block_factory() -> dict:
    """Small 6-qubit factory on k=2 blocks (3 blocks) with one 3-block spanning PPM."""
    alloc1 = [{"op": "INIT", "q": f"q{i}", "basis": "+"} for i in range(6)]
    cycles = [
        {
            "t": 1,
            "alloc": alloc1,
            "ppms": [{"op": "PPM", "pauli": {"q0": "Z", "q2": "Z", "q4": "Z"}, "out": "p3"}],
            "meas": [{"op": "MEAS_1Q", "q": f"q{i}", "basis": "X", "out": f"m{i}"} for i in range(1, 6)],
        }
    ]
    return {
        "id": "three_block_6q",
        "inputs": [],
        "outputs": {"m_F": 1, "states": [{"state_type": "T", "qubits": ["q0"]}]},
        "error_model": {"method": "test"},
        "schedule": {"T_run": 1, "W_peak": 6, "cycles": cycles},
    }


class TestFactoryHosting(unittest.TestCase):
    def test_ast_zero_div_and_zero_float_literals(self) -> None:
        src = Path(fh.__file__).read_text(encoding="utf-8")
        tree = ast.parse(src)
        for node in ast.walk(tree):
            if isinstance(node, ast.Div):
                self.fail(f"Forbidden ast.Div at line {node.lineno}")
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                self.fail(f"Forbidden float literal {node.value!r} at line {node.lineno}")

    def test_p2_be1_d1_16_ppmin_serial_ticks(self) -> None:
        """Control P2: 15-to-1 D1 (16 PPM_IN on 1 BB288 block) = 2,336 meas ticks (2,346 w/ ell=10)."""
        fac = _make_be1_d1_factory()
        hg = fh.extract_factory_hypergraph(fac)
        pack = fh.pack_heuristic(hg, k=12)
        self.assertEqual(pack["blocks_used"], 1)
        self.assertEqual(pack["cross_block_ppms"], 0)
        inj_zero = {"footprint_qubits": 0, "duration_ticks": 0, "p_acc_lo": "1", "r_inj": 8, "delta_stored": "0"}
        res = fh.compile_and_price_hosted_factory(
            hg,
            pack["assignment"],
            k=12,
            fp_mem=576,
            d_mem=162,
            d_io=0,  # isolate pure measurement + reaction ticks for P2 check
            d_ppm_in=146,
            d_ppm_x=198,
            e_mem=Fraction(1, 10 ** 6),
            e_io=Fraction(0, 1),
            e_ppm_in=Fraction(18, 10 ** 7),
            e_ppm_x=Fraction(88, 10 ** 7),
            concurrency_c=1,
            max_blocks_m=2,
            extra_q_per_c=63,
            routing_tile_q=159,
            inj_box=inj_zero,
            ell_react=10,
        )
        self.assertEqual(res["counts"]["PPM_IN"], 16)
        self.assertEqual(res["w_peak_phys"], 639)
        self.assertEqual(res["t_run_phys"], 16 * 146 + 10)  # 2336 + 10 = 2346
        # With ell_react=0 -> exact 2,336 serial measurement ticks!
        res0 = fh.compile_and_price_hosted_factory(
            hg,
            pack["assignment"],
            k=12,
            fp_mem=576,
            d_mem=162,
            d_io=0,
            d_ppm_in=146,
            d_ppm_x=198,
            e_mem=Fraction(1, 10 ** 6),
            e_io=Fraction(0, 1),
            e_ppm_in=Fraction(18, 10 ** 7),
            e_ppm_x=Fraction(88, 10 ** 7),
            concurrency_c=1,
            max_blocks_m=2,
            extra_q_per_c=63,
            routing_tile_q=159,
            inj_box=inj_zero,
            ell_react=0,
        )
        self.assertEqual(res0["t_run_phys"], 2336)

    def test_p3_clean_twin_and_four_mutants(self) -> None:
        """Control P3: clean twin passes; all 4 deliberate corruptions fail loudly."""
        clean = _make_three_block_factory()
        dig = fh.canonical_protocol_digest(clean)
        # Clean twin passes extraction & legal decomposition
        hg_clean = fh.extract_factory_hypergraph(clean, expected_protocol_digest=dig, expected_w_peak=6)
        assign = {"q0": 0, "q1": 0, "q2": 1, "q3": 1, "q4": 2, "q5": 2}
        inj_zero = {"footprint_qubits": 50, "duration_ticks": 12, "p_acc_lo": "0.95", "r_inj": 8, "delta_stored": "0"}
        res_clean = fh.compile_and_price_hosted_factory(
            hg_clean,
            assign,
            k=2,
            fp_mem=576,
            d_mem=162,
            d_io=9,
            d_ppm_in=146,
            d_ppm_x=198,
            e_mem=Fraction(1, 10 ** 6),
            e_io=Fraction(4, 10 ** 6),
            e_ppm_in=Fraction(18, 10 ** 7),
            e_ppm_x=Fraction(88, 10 ** 7),
            concurrency_c=1,
            max_blocks_m=2,
            extra_q_per_c=63,
            routing_tile_q=159,
            inj_box=inj_zero,
            allow_multi_block_decomp=True,
        )
        self.assertTrue(res_clean["legal"])
        self.assertEqual(res_clean["n_decomposed_ppms"], 1)

        # Mutant 1: one extra qubit injected into cycle 1 without updating W_peak / outputs
        m1 = copy.deepcopy(clean)
        m1["schedule"]["cycles"][0]["alloc"].append({"op": "INIT", "q": "q_extra", "basis": "0"})
        with self.assertRaises(ValueError):
            fh.extract_factory_hypergraph(m1)

        # Mutant 2: two overlapping PPMs placed in the same cycle without mutually exclusive conds
        m2 = copy.deepcopy(clean)
        m2["schedule"]["cycles"][0]["ppms"].append({"op": "PPM", "pauli": {"q0": "X", "q1": "X"}, "out": "p_overlap"})
        with self.assertRaises(ValueError):
            fh.extract_factory_hypergraph(m2)

        # Mutant 3: 3-block product priced directly as PPM_X with max_blocks_m=2 (allow_multi_block_decomp=False)
        with self.assertRaises(ValueError):
            fh.compile_and_price_hosted_factory(
                hg_clean,
                assign,
                k=2,
                fp_mem=576,
                d_mem=162,
                d_io=9,
                d_ppm_in=146,
                d_ppm_x=198,
                e_mem=Fraction(1, 10 ** 6),
                e_io=Fraction(4, 10 ** 6),
                e_ppm_in=Fraction(18, 10 ** 7),
                e_ppm_x=Fraction(88, 10 ** 7),
                concurrency_c=1,
                max_blocks_m=2,
                extra_q_per_c=63,
                routing_tile_q=159,
                inj_box=inj_zero,
                allow_multi_block_decomp=False,
            )

        # Mutant 4: swapped protocol digest
        with self.assertRaises(ValueError):
            fh.extract_factory_hypergraph(clean, expected_protocol_digest="0" * 64)

    def test_planted_two_cluster_heuristic_and_exact_milp(self) -> None:
        """Both heuristic and exact MILP recover exact 0 cross-block optimum on planted 24q 2-cluster."""
        fac = _make_planted_two_cluster_factory()
        hg = fh.extract_factory_hypergraph(fac)
        h_res = fh.pack_heuristic(hg, k=12, seed=42, n_restarts=8)
        self.assertEqual(h_res["blocks_used"], 2)
        self.assertEqual(h_res["cross_block_ppms"], 0)
        try:
            import scipy.optimize  # noqa: F401
        except ImportError:
            return
        m_res = fh.pack_exact_milp(hg, k=12, time_limit_sec=30)
        self.assertEqual(m_res["status"], "OPTIMAL")
        self.assertEqual(m_res["opt_cross_block_ppms"], 0)
        self.assertEqual(m_res["gap_ppms"], 0)

    def test_breakeven_solver_exact_forward_identity(self) -> None:
        """Closed-form solve_breakeven_ppm_error satisfies both bounds tightly upon forward replay."""
        w_p = 750
        t_p = 1600
        m_f = 1
        n_ppm = 16
        d_non = Fraction(5, 10 ** 6)
        p_d = Fraction(97, 100)
        eps_d = Fraction(1, 10 ** 5)
        surf_qt = Fraction(2_000_000, 1)
        target_ratio = Fraction(9, 10)
        target_eps = Fraction(1, 10 ** 4)
        e_star = fh.solve_breakeven_ppm_error(
            w_peak_phys=w_p,
            t_run_phys=t_p,
            m_f=m_f,
            n_ppm_total=n_ppm,
            delta_non_ppm=d_non,
            p_acc_distill=p_d,
            eps_distill=eps_d,
            surface_qt_per_state=surf_qt,
            target_ratio=target_ratio,
            target_eps=target_eps,
            error_formula="claim03r_inline",
        )
        self.assertIsNotNone(e_star)
        assert e_star is not None
        fwd = fh._apply_error_model(w_p, t_p, m_f, p_d, eps_d, d_non + n_ppm * e_star, "claim03r_inline")
        self.assertLessEqual(fwd["eps_out"], target_eps)
        self.assertLessEqual(fwd["qt_per_state"], target_ratio * surf_qt)
        # Increasing e_star by 1e-12 must violate at least one constraint
        fwd_over = fh._apply_error_model(
            w_p, t_p, m_f, p_d, eps_d, d_non + n_ppm * (e_star + Fraction(1, 10 ** 12)), "claim03r_inline"
        )
        self.assertTrue(fwd_over["eps_out"] > target_eps or fwd_over["qt_per_state"] > target_ratio * surf_qt)

    def test_p9_invariant_guards(self) -> None:
        """Explicit guards for capacity, span>=3, surface k=1, verdict floor, zero-float, decomp counts."""
        # 1. Capacity violation caught by explicit capacity guard (before interval coloring)
        clean = _make_three_block_factory()
        hg = fh.extract_factory_hypergraph(clean)
        bad_cap = {f"q{i}": 0 for i in range(6)}  # 6 > k=2
        with self.assertRaisesRegex(ValueError, "Packing capacity violated"):
            fh.validate_packing(hg, bad_cap, k=2)
        # 1b. Declared W_peak mismatch caught explicitly even when extra qubit is cleanly freed
        m_w = copy.deepcopy(clean)
        m_w["schedule"]["W_peak"] = 5  # observed is 6
        with self.assertRaisesRegex(ValueError, "Declared W_peak"):
            fh.extract_factory_hypergraph(m_w)
        # 2. Exact span>=3 count and decomp PPM_X count
        assign = {"q0": 0, "q1": 0, "q2": 1, "q3": 1, "q4": 2, "q5": 2}
        v = fh.validate_packing(hg, assign, k=2)
        self.assertEqual(v["span_ge3_ppms"], 1)
        inj0 = {"footprint_qubits": 50, "duration_ticks": 12, "p_acc_lo": "0.95", "r_inj": 8, "delta_stored": "0"}
        res_dec = fh.compile_and_price_hosted_factory(
            hg, assign, k=2, fp_mem=576, d_mem=162, d_io=9, d_ppm_in=146, d_ppm_x=198,
            e_mem=Fraction(1, 10**6), e_io=Fraction(4, 10**6), e_ppm_in=Fraction(18, 10**7), e_ppm_x=Fraction(88, 10**7),
            concurrency_c=1, max_blocks_m=2, extra_q_per_c=63, routing_tile_q=159, inj_box=inj0, allow_multi_block_decomp=True,
        )
        self.assertGreaterEqual(res_dec["counts"].get("PPM_X", 0), 2)
        # 3. Surface k=1 control uses d_ppm_x on multi-qubit PPM
        assign_k1 = {f"q{i}": i for i in range(6)}
        res_s = fh.compile_and_price_hosted_factory(
            hg, assign_k1, k=1, fp_mem=721, d_mem=114, d_io=6, d_ppm_in=115, d_ppm_x=115,
            e_mem=Fraction(1, 10**7), e_io=Fraction(1, 10**7), e_ppm_in=Fraction(5, 10**7), e_ppm_x=Fraction(1, 10**7),
            concurrency_c=1, max_blocks_m=None, extra_q_per_c=0, routing_tile_q=721, inj_box=inj0, is_surface_k1_control=True,
        )
        self.assertEqual(res_s["t_run_phys"], 115)
        self.assertEqual(res_s["counts"].get("PPM_X"), 1)
        # 4. Verdict error reach floor (1e-7)
        self.assertEqual(
            fh.classify_verdict(
                f3_legal=True, f3_ratio_d19=Fraction(2, 1),
                f4_best_zero_err_ratio_d19=Fraction(1, 2), f4_best_breakeven_err=Fraction(1, 10 ** 9),
            ),
            fh.VERDICT_ERROR_OUT_OF_REACH,
        )
        self.assertEqual(
            fh.classify_verdict(
                f3_legal=True, f3_ratio_d19=Fraction(2, 1),
                f4_best_zero_err_ratio_d19=Fraction(1, 2), f4_best_breakeven_err=Fraction(1, 10 ** 6),
            ),
            fh.VERDICT_WIN_NEEDS_PRIMITIVE,
        )
        # 5. Zero-float assertion catches floats & sci_str handles exponent 0 cleanly
        with self.assertRaises(TypeError):
            fh.assert_no_floats({"bad": 1.25})
        self.assertEqual(fh.sci_str(Fraction(1, 1), 8), "1.0000000e+0")
        self.assertEqual(Decimal(fh.sci_str(Fraction(1, 1), 8)), Decimal("1"))
        self.assertEqual(fh.sci_str(Fraction(1, 10 ** 5), 6), "1.00000e-5")


if __name__ == "__main__":
    unittest.main()
