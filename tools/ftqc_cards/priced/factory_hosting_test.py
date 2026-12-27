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
    def test_reserve_retries(self):
        graph = fh.extract_factory_hypergraph(_make_planted_two_cluster_factory())
        assignment = {f"{b}{i}":j for j,b in enumerate("ab") for i in range(12)}
        args = dict(k=12, fp_mem=576, d_mem=162, d_io=9, d_ppm_in=146, d_ppm_x=198,
                    e_mem=Fraction(0), e_io=Fraction(0), e_ppm_in=Fraction(0), e_ppm_x=Fraction(0),
                    concurrency_c=1, max_blocks_m=2, extra_q_per_c=0, routing_tile_q=0,
                    inj_box=dict(footprint_qubits=50,duration_ticks=12,r_inj=3,p_acc_lo="0.99"))
        def run(**opts):
            return fh.compile_and_price_hosted_factory(graph, assignment, **args, **opts)
        base = run()
        serial = run(reserve_retries=True)
        pair = run(reserve_retries=True, ports_per_block=2)
        uneven = run(reserve_retries=True, ports_per_block=5)
        self.assertEqual(serial["t_run_phys"] - base["t_run_phys"],288)
        self.assertEqual(serial["t_run_phys"] - pair["t_run_phys"],216)
        self.assertEqual(serial["t_run_phys"] - uneven["t_run_phys"],324)
        self.assertEqual(pair["w_peak_phys"],1352)
        self.assertEqual(pair["delta_clif"],Fraction(24,1000000))
        for opts in [dict(ports_per_block=2),dict(ports_per_block=0),dict(reserve_retries=True,is_surface_k1_control=True)]:
            with self.assertRaises(ValueError):
                run(**opts)

    def test_factory_box(self):
        kw = dict(ceiling_qt=Fraction(1000), target_error=Fraction(1,10), qubits=10,
                  ticks=80, outputs=1, p_distill=Fraction(9,10), eps_distill=Fraction(1,100),
                  other_error=Fraction(1,100), measurements=2, raw_inputs=2, retries=2,
                  injection_acceptance=Fraction(9,10))
        b = fh.required_factory_box(**kw)
        self.assertEqual(b["max_measurement_error"], Fraction(51,2000))
        self.assertEqual(b["max_ticks_at_zero_measurement_error"],87)
        self.assertEqual(b["min_acceptance"],Fraction(4,5))
        self.assertEqual(b["exhaustion"],Fraction(1,50))
        self.assertEqual(b["margin_time"],Fraction(7,100))
        self.assertTrue(b["feasible_at_zero_measurement_error"])
        self.assertFalse(fh.required_factory_box(**dict(kw,ticks=88))["feasible_at_zero_measurement_error"])
        self.assertFalse(fh.required_factory_box(**dict(kw,retries=1))["feasible_at_zero_measurement_error"])
        self.assertIsNone(fh.required_factory_box(**dict(kw,measurements=0))["max_measurement_error"])
        for k in ("qubits","outputs","injection_acceptance","ceiling_qt","measurements"):
            with self.assertRaises(ValueError):
                fh.required_factory_box(**dict(kw, **{k:-1}))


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

    def test_mc1_p3_clean_and_all_five_mutants(self) -> None:
        """MC1 Controls P3a–P3e: clean twin passes; all 5 deliberate corruptions fail loudly."""
        # Clean injection row (pilot) passes validate_injection_row(require_certified=False)
        pilot_row = {
            "status_label": "PILOT_NOT_CERTIFIED",
            "source_status": "PILOT_NOT_CERTIFIED",
            "p_acc_lo": "0.824902",
            "error_upper": "0.0186",
            "r_inj": 8,
            "duration_ticks": 61,
            "footprint_qubits": 110,
        }
        vr = fh.validate_injection_row(pilot_row, require_certified=False)
        self.assertEqual(vr["status_label"], "PILOT_NOT_CERTIFIED")
        self.assertEqual(vr["r_inj"], 8)
        # Clean certified row passes require_certified=True
        cert_row = {
            "status_label": "CERTIFIED",
            "verified_receipt_sha256": "a" * 64,
            "p_acc_lo": "0.83548",
            "error_upper": "0.01401",
            "r_inj": 8,
            "duration_ticks": 12,
            "footprint_qubits": 721,
        }
        vc = fh.validate_injection_row(cert_row, require_certified=True)
        self.assertEqual(vc["status_label"], "CERTIFIED")

        # P3e mutant: pilot row labelled CERTIFIED -> refused loudly!
        m_p3e = dict(pilot_row, status_label="CERTIFIED")
        with self.assertRaisesRegex(ValueError, "Pilot row cannot be labelled CERTIFIED"):
            fh.validate_injection_row(m_p3e)
        m_p3e_no_sha = {**pilot_row, "source_status": None, "status_label": "CERTIFIED"}
        with self.assertRaisesRegex(ValueError, "verified_receipt_sha256"):
            fh.validate_injection_row(m_p3e_no_sha)
        with self.assertRaisesRegex(ValueError, "Certified injection row required"):
            fh.validate_injection_row(pilot_row, require_certified=True)

        # P3c clean & mutant: injection attempts / capacity / exhaustion undercounted
        p_acc = Fraction(8249, 10000)
        att_ok = fh.validate_injection_attempts(
            15, 8, p_acc, available_attempts=120, dur_ticks=1466, d_inj=61, k_inj_channels=5
        )
        self.assertEqual(att_ok["required_attempts"], 120)
        self.assertGreater(att_ok["inj_exhaustion_total"], Fraction(0, 1))
        with self.assertRaisesRegex(ValueError, "Injection attempts undercounted"):
            fh.validate_injection_attempts(15, 8, p_acc, available_attempts=119)
        with self.assertRaisesRegex(ValueError, "Injection window capacity undercounted"):
            fh.validate_injection_attempts(15, 8, p_acc, dur_ticks=1466, d_inj=61, k_inj_channels=4)
        with self.assertRaisesRegex(ValueError, "Injection exhaustion undercounted"):
            fh.validate_injection_attempts(15, 8, p_acc, declared_exhaustion=Fraction(0, 1))

        # P3b clean & mutant: whole-block rule forbids half-block amortization for m_F >= 2
        self.assertEqual(fh.effective_factory_footprint(639, 2, whole_block_only=True, amortize_m_f=False), 639)
        self.assertEqual(fh.effective_factory_footprint(639, 2, whole_block_only=False, amortize_m_f=True), 320)
        with self.assertRaisesRegex(ValueError, "Whole-block rule forbids amortizing"):
            fh.effective_factory_footprint(639, 2, whole_block_only=True, amortize_m_f=True)

        # P3d clean & mutant: causal T supply before Stage-2 consumption
        caus_ok = fh.validate_chain_causality(
            [1000, 1000, 2000, 2000], [1000, 2000], m_f_stage1=4, n_in_per_stage2=8
        )
        self.assertEqual(caus_ok["total_produced"], 16)
        self.assertEqual(caus_ok["total_consumed"], 16)
        self.assertEqual(caus_ok["wasted_outputs"], 0)
        with self.assertRaisesRegex(ValueError, "Causal T-state deficit"):
            fh.validate_chain_causality([1000, 1500], [1000], m_f_stage1=4, n_in_per_stage2=8)

        # P3a clean & mutant: delivery fee dropped on cross-block link
        def eval_ccz(e: Fraction):
            # 8T -> CCZ exact leading model for unit test: p_acc = 1 - 8*e, eps = 28*e^2
            return (Fraction(1, 1) - 8 * e, 28 * e * e)

        clean_deliv = {
            "route_family": "A_co_hosted",
            "mode": "bb288_ppmx_1hop",
            "status_label": "CERTIFIED_BB288_PPMX_DELIVERY",
            "requires_cross_block_link": True,
            "routing_qubits_per_T": 159,
            "duration_ticks_per_T": 216,
            "error_per_T": "0.0000171737",
        }
        s1_spec = {
            "w_peak_phys": 686,
            "t_run_phys": 2000,
            "m_F": 2,
            "p_acc_total": "0.90",
            "eps_out": "0.0001",
        }
        r_ok = fh.price_delivery_into_stage2(
            stage2_w_peak_phys=639,
            stage2_t_run_phys=777,
            stage2_blocks_used=1,
            stage2_m_f=1,
            stage2_n_in_t=8,
            stage2_delta_clif=Fraction(2, 10 ** 5),
            host_fp_mem=576,
            host_d_mem=162,
            host_e_mem=Fraction(1, 10 ** 6),
            eps_t_src=Fraction(1, 10 ** 4),
            delivery_spec=clean_deliv,
            stage2_eval_fn=eval_ccz,
            stage1_spec=s1_spec,
            whole_block_only=True,
        )
        self.assertTrue(r_ok["feasible_p_acc"])
        self.assertEqual(r_ok["deliv_ticks_total"], 8 * 216)
        self.assertEqual(r_ok["w_peak_phys"], 576 + 159)
        self.assertGreater(r_ok["deliv_mem_windows"], 0)
        self.assertEqual(r_ok["stage1_batches_per_stage2"], 4)
        self.assertEqual(r_ok["stage1_wasted_t_per_stage2"], 0)
        self.assertIsNotNone(r_ok["chain_qt_per_out_discrete"])

        # Drop delivery error -> P3a must fire loudly!
        m_p3a_err = dict(clean_deliv, error_per_T="0")
        with self.assertRaisesRegex(ValueError, "Cross-block delivery fee dropped"):
            fh.price_delivery_into_stage2(
                stage2_w_peak_phys=639, stage2_t_run_phys=777, stage2_blocks_used=1,
                stage2_m_f=1, stage2_n_in_t=8, stage2_delta_clif=Fraction(2, 10 ** 5),
                host_fp_mem=576, host_d_mem=162, host_e_mem=Fraction(1, 10 ** 6),
                eps_t_src=Fraction(1, 10 ** 4), delivery_spec=m_p3a_err, stage2_eval_fn=eval_ccz,
            )
        # Drop delivery ticks -> P3a must fire loudly!
        m_p3a_t = dict(clean_deliv, duration_ticks_per_T=0)
        with self.assertRaisesRegex(ValueError, "Cross-block delivery fee dropped"):
            fh.price_delivery_into_stage2(
                stage2_w_peak_phys=639, stage2_t_run_phys=777, stage2_blocks_used=1,
                stage2_m_f=1, stage2_n_in_t=8, stage2_delta_clif=Fraction(2, 10 ** 5),
                host_fp_mem=576, host_d_mem=162, host_e_mem=Fraction(1, 10 ** 6),
                eps_t_src=Fraction(1, 10 ** 4), delivery_spec=m_p3a_t, stage2_eval_fn=eval_ccz,
            )

    def test_mc1_chain_composition_and_breakeven_solvers(self) -> None:
        """Exact forward checks for two-level first stage, inj-error bisection, and delivery frontier."""
        # 1. Exact inj-error bisection on RM15 polynomial (35*p^3 = 1e-4 => p ~ 0.01419)
        def eval_rm15(p: Fraction):
            u = Fraction(1, 1) - 2 * p
            p_acc = (Fraction(1, 1) + 15 * (u ** 8)) * Fraction(1, 16)
            eps = (Fraction(1, 1) - fh._frac_div(u ** 15 + 15 * (u ** 7), Fraction(1, 1) + 15 * (u ** 8))) * Fraction(1, 2)
            qt = fh._frac_div(Fraction(1_500_000, 1), p_acc)
            return True, eps, qt

        target_e = Fraction(1, 10 ** 4)
        sol = fh.solve_breakeven_inj_error(
            eval_rm15, target_eps=target_e, surface_qt_per_state=Fraction(2_000_000, 1)
        )
        e_st = sol["eps_inj_strict"]
        self.assertIsNotNone(e_st)
        assert e_st is not None
        _, eo_at, _ = eval_rm15(e_st)
        _, eo_above, _ = eval_rm15(e_st + Fraction(1, 10 ** 9))
        self.assertLessEqual(eo_at, target_e)
        self.assertGreater(eo_above, target_e)
        self.assertIsNotNone(sol["eps_inj_volume_tie"])

        # 2. Two-level composition check
        l0 = {"w_peak_phys": 686, "t_run_phys": 1500, "m_F": 2, "p_acc_total": "0.80", "eps_out": "0.005"}
        deliv = {
            "route_family": "A_co_hosted", "mode": "bb288_ppmx_1hop",
            "status_label": "CERTIFIED", "requires_cross_block_link": True,
            "routing_qubits_per_T": 159, "duration_ticks_per_T": 216, "error_per_T": "0.0000171737",
        }
        def eval_rm15_pe(p: Fraction):
            u = Fraction(1, 1) - 2 * p
            p_acc = (Fraction(1, 1) + 15 * (u ** 8)) * Fraction(1, 16)
            eps = (Fraction(1, 1) - fh._frac_div(u ** 15 + 15 * (u ** 7), Fraction(1, 1) + 15 * (u ** 8))) * Fraction(1, 2)
            return p_acc, eps

        c2 = fh.compose_two_level_first_stage(
            l0_spec=l0, l1_w_peak_phys=639, l1_t_run_phys=2000, l1_blocks_used=1,
            l1_m_f=1, l1_n_in_t=15, l1_delta_clif=Fraction(3, 10 ** 5),
            host_fp_mem=576, host_d_mem=162, host_e_mem=Fraction(1, 10 ** 6),
            delivery_spec=deliv, l1_eval_fn=eval_rm15_pe,
        )
        self.assertTrue(c2["feasible_p_acc"])
        self.assertEqual(c2["stage1_batches_per_stage2"], 8)
        self.assertEqual(c2["stage1_wasted_t_per_stage2"], 1)
        self.assertEqual(c2["chain_serial_warmup_ticks"], 8 * 1500 + c2["t_run_phys"])
        # Exact delivery error and idle MEM window accounting checks (kills M11 & M12)
        self.assertEqual(c2["eps_t_delivered"], Fraction(5, 1000) + Fraction(Decimal("0.0000171737")))
        exp_mem_w = fh._ceil_div(15 * 216, 162)
        self.assertEqual(c2["deliv_mem_windows"], exp_mem_w)
        self.assertEqual(c2["delta_clif_total"], Fraction(3, 10 ** 5) + Fraction(exp_mem_w, 10 ** 6))

        # 3. Delivery frontier exact forward check (kills M15)
        def eval_ccz(e: Fraction):
            return (Fraction(1, 1) - 8 * e, 28 * e * e)

        front = fh.solve_breakeven_delivery_frontier(
            stage2_w_peak_phys=639, stage2_t_run_phys=777, stage2_blocks_used=1,
            stage2_m_f=1, stage2_n_in_t=8, stage2_delta_clif=Fraction(2, 10 ** 5),
            host_fp_mem=576, host_d_mem=162, host_e_mem=Fraction(1, 10 ** 6),
            eps_t_src=Fraction(1189, 10 ** 7), stage2_eval_fn=eval_ccz,
            surface_stage2_qt_per_out=Fraction(2_650_000, 1), target_eps=Fraction(1189, 10 ** 7),
            ref_rt_q=343, ref_d_deliv=269, ref_e_deliv=Fraction(1145, 10 ** 7),
        )
        d_max = front["max_duration_ticks_per_T"]
        self.assertIsNotNone(d_max)
        self.assertIsNotNone(front["max_error_per_T_at_zero_ovh"])
        assert d_max is not None
        self.assertGreater(d_max, 50)
        self.assertLess(d_max, 250)
        # Verify d_max passes and d_max + 1 fails strictly!
        for d_probe, expect_ok in ((d_max, True), (d_max + 1, False)):
            r_probe = fh.price_delivery_into_stage2(
                stage2_w_peak_phys=639, stage2_t_run_phys=777, stage2_blocks_used=1,
                stage2_m_f=1, stage2_n_in_t=8, stage2_delta_clif=Fraction(2, 10 ** 5),
                host_fp_mem=576, host_d_mem=162, host_e_mem=Fraction(1, 10 ** 6),
                eps_t_src=Fraction(1189, 10 ** 7),
                delivery_spec={
                    "route_family": "B", "mode": "probe", "status_label": "HYPOTHETICAL_BOX",
                    "requires_cross_block_link": True, "routing_qubits_per_T": 343,
                    "duration_ticks_per_T": d_probe, "error_per_T": Fraction(1145, 10 ** 7),
                },
                stage2_eval_fn=eval_ccz, src_patch_qubits=721, allow_zero_fee_probe=True,
            )
            ok = bool(r_probe["feasible_p_acc"] and r_probe["eps_out"] <= Fraction(1189, 10 ** 7)
                      and r_probe["qt_per_state"] <= Fraction(2_650_000, 1))
            self.assertEqual(ok, expect_ok)

        # 4. Zero-length busy interval (t_inj = 0) must not split an idle MEM gap (kills M16)
        fac_zero_inj = {
            "id": "z_inj_test",
            "inputs": [{"source": "RAW_T", "count": 2, "state_type": "T", "width": 1}],
            "outputs": {"m_F": 1, "states": [{"state_type": "T", "qubits": ["q0"]}]},
            "error_model": {"method": "test"},
            "schedule": {
                "T_run": 3,
                "W_peak": 3,
                "cycles": [
                    {"t": 1, "alloc": [{"op": "INIT", "q": "q0"}], "ppms": [], "meas": []},
                    {"t": 2, "alloc": [{"op": "RAW_T", "q": "q1"}], "ppms": [{"pauli": {"q0": "Z"}, "out": "m0"}], "meas": []},
                    {"t": 3, "alloc": [{"op": "RAW_T", "q": "q2"}], "ppms": [{"pauli": {"q0": "Z", "q1": "Z"}, "out": "m1"}], "meas": [{"q": "q1"}, {"q": "q2"}]},
                ],
            },
        }
        hg_z = fh.extract_factory_hypergraph(fac_zero_inj)
        # q0 on block 0, q1/q2 on block 1: block 1 is idle [0, 9+146=155) before PPM_X at cycle 3!
        # With t_inj=0, RAW_T on block 1 at t=9 must NOT split [0, 155) into [0, 9)+[9, 155) (which would charge 2 MEM instead of 1!)
        res_z = fh.compile_and_price_hosted_factory(
            hg_z, {"q0": 0, "q1": 1, "q2": 1}, k=12,
            fp_mem=576, d_mem=162, d_io=9, d_ppm_in=146, d_ppm_x=198,
            e_mem=Fraction(1, 10 ** 6), e_io=Fraction(4, 10 ** 6),
            e_ppm_in=Fraction(2, 10 ** 6), e_ppm_x=Fraction(9, 10 ** 6),
            concurrency_c=1, max_blocks_m=2, extra_q_per_c=63, routing_tile_q=159,
            inj_box={"footprint_qubits": 0, "duration_ticks": 0, "p_acc_lo": "1", "r_inj": 1, "delta_stored": "0"},
        )
        # Block 0 busy: [0,9), [9,155), [155,353), idle [353,362) -> 1 MEM;
        # Block 1 idle [0,155) -> 1 MEM (NOT 2!), busy [155,353), [353,362) -> total 2 MEM!
        self.assertEqual(res_z["counts"]["MEM"], 2)


if __name__ == "__main__":
    unittest.main()
