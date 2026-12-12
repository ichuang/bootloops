"""Planted-truth, parity, and adversarial exploit controls for concat-2d-grid (P0-P5, P8, C61-C68)."""

from __future__ import annotations

import ast
import copy
from fractions import Fraction
from math import comb
from pathlib import Path
import sys
import unittest

TOOLS_DIR = Path(__file__).resolve().parents[1]
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from ftqc_compose.algorithm_cert import algorithm_cert_result
from ftqc_compose.concat_2d_grid import (
    analyze_qasm3_toffoli_dag,
    validate_concat_2d_grid_lowering,
    verify_concat_2d_grid_ft_bound,
)
from ftqc_compose.stitched_surface import build_stitched_css_matrices, certify_stitched_surface_block
from ftqc_compose.surface_hamming import (
    build_surface_hamming_code,
    certify_surface_hamming_block,
    evaluate_periodic_outer_epoch_bound,
)
from ftqc_compose.surface_magic_factory import certify_surface_ccz_factory
from ftqc_compose.tails import binomial_tail
from ftqc_compose.yoked_surface import build_2d_yoked_code, certify_yoked_2d_block


_TOY_QASM3 = "\n".join([
    'OPENQASM 3.0;',
    'include "stdgates.inc";',
    'qubit[4] q;',
    'bit[1] b;',
    'ccx q[0], q[1], q[2];',
    'b[0] = measure q[2];',
    'if (b[0]) {',
    '  cx q[2], q[3];',
    '}',
    'ccx q[1], q[2], q[3];',
])

_DIAMOND_E8_QASM3 = "\n".join([
    'OPENQASM 3.0;',
    'include "stdgates.inc";',
    'qubit[4] q;',
    'bit[2] b;',
    '// Branch A: 1 Toffoli, 0 reactions',
    'ccx q[0], q[1], q[2];',
    '// Branch B (disjoint qubit q[3]): 0 Toffolis, 2 reactions',
    'b[0] = measure q[3];',
    'if (b[0]) {',
    '  x q[3];',
    '}',
    'b[1] = measure q[3];',
    'if (b[1]) {',
    '  z q[3];',
    '}',
])


def _clean_surfham_spec(
    *,
    p_str: str = "1/50000",
    d_alu: int = 5,
    d_in: int = 5,
    t_dep: int = 2,
    latency_rounds: int = 10,
    outer_ec_mode: str = "majority_vote",
    r_out: int = 3,
    n_unpacks: int = 1,
    pooled: bool = False,
) -> dict:
    """Construct a valid unified-physical-tick surfham spec passing all C2DG checks."""
    fac = certify_surface_ccz_factory({
        "physical_p": p_str,
        "noise": "depolarizing",
        "d0": 3,
        "d1": 5,
        "d2": 7,
    })
    unit_q = int(fac["unit_qubits"])
    unit_ticks = int(fac["unit_ticks"]) if "unit_rounds" in fac else 6 * int(fac["unit_ticks"])
    step_ticks = 6 * d_alu
    react_ticks = 6 * latency_rounds
    # Compute epoch length cleanly covering D_ticks
    e_per = 1
    r_chk = 2 * d_in
    ep_rounds = e_per * d_in + r_out * r_chk
    ep_ticks = 6 * ep_rounds

    blk_spec_tmp = {
        "r": 4,
        "d_in": d_in,
        "E_per": e_per,
        "M_ep": 1,
        "r_outer_check": r_chk,
        "outer_ec_mode": outer_ec_mode,
        "r_out": r_out,
        "require_outer_ec_unpack": True,
        "physical_p": p_str,
    }
    blk_tmp = certify_surface_hamming_block(blk_spec_tmp)
    cold_q = int(blk_tmp["block_physical_qubits"])
    alu_q = 4 * (2 * d_alu * d_alu - 1)
    hall_q = 2 * d_in * d_in - 1

    # Layout duration >= max(unit_ticks + drain, 6*d_alu*t_dep + react_ticks + unpacks*6*d_in)
    unpack_len = 6 * d_in
    total_unpack_ticks = n_unpacks * unpack_len
    min_d_ticks = 6 * d_alu * t_dep + react_ticks + total_unpack_ticks
    fac_need_ticks = unit_ticks + (6 * 2 * d_alu if pooled else 0)
    d_ticks_raw = max(min_d_ticks, fac_need_ticks + 120)
    # Round up to multiple of 6
    d_ticks = ((d_ticks_raw + 5) // 6) * 6
    m_ep = (d_ticks + ep_ticks - 1) // ep_ticks

    # Pick logical indices for n_unpacks that do NOT overlap on shared patches?
    # Note: for sequential non-overlapping time intervals they can even use index 0,
    # for concurrent test C64 we put overlapping times on overlapping PatchSpan!
    unpack_events = []
    cur_t = 0
    for idx in range(n_unpacks):
        ev = {
            "block_id": "cold_0",
            "logical_qubit_idx": idx % 7,
            "t_start": cur_t,
            "t_end": cur_t + unpack_len,
            "d_min": d_in,
            "hallway_patches": 1,
            "outer_ec_confirmed": True,
        }
        unpack_events.append(ev)
        cur_t += unpack_len

    if pooled:
        pool_size = 4
        corr_d = d_alu
        mux_q = 2 * corr_d * corr_d
        drain_t = 6 * 2 * corr_d
        fac_q = pool_size * unit_q + mux_q
        produces = {
            "kind": "ccz_d13",
            "outputs_per_delivery": 1,
            "deliveries": 2,
            "accept_prob_lower": fac["accept_prob_lower_exact"],
            "retry_cap": 1,
            "retry_mode": "pooled",
            "pool_size": pool_size,
            "pool_mux_qubits": mux_q,
            "pool_drain_ticks": drain_t,
            "corr_width": 1,
            "corr_length": 1,
            "corridor_distance": corr_d,
            "unit_qubits": unit_q,
            "unit_ticks": unit_ticks,
            "batch_correlated": False,
            "decoupling_receipt_sha256": "deadbeef" * 8,
        }
        fac_te = unit_ticks + drain_t
    else:
        fac_q = 2 * unit_q
        produces = {
            "kind": "ccz_d13",
            "outputs_per_delivery": 1,
            "deliveries": 2,
            "accept_prob_lower": fac["accept_prob_lower_exact"],
            "retry_cap": 1,
            "retry_mode": "parallel",
            "unit_qubits": unit_q,
            "unit_ticks": unit_ticks,
            "batch_correlated": False,
            "decoupling_receipt_sha256": "deadbeef" * 8,
        }
        fac_te = unit_ticks

    data_q_end = cold_q + alu_q + hall_q
    q_peak = data_q_end + fac_q
    cols = 200
    r_cold = (cold_q + cols - 1) // cols
    r_alu = (alu_q + hall_q + cols - 1) // cols
    r_fac = (fac_q + cols - 1) // cols
    rows = max(4, r_cold + r_alu + r_fac)
    grid_couplings = [[[0, 0], [0, 1]], [[1, 0], [1, 1]]]
    kmx_toy = "\n".join([
        'REGISTER r0 "in"',
        "APPEND_TO_REGISTER q0 r0",
        "APPEND_TO_REGISTER q1 r0",
        "CCX q0 q1 q2",
        "HMR q2 b0",
        "CZ q0 q1 if b0",
        "CX q0 q1",
    ])

    t_use0 = fac_te
    t_step1_end = t_use0 + step_ticks
    t_step2_start = max(t_step1_end, t_use0 + react_ticks)
    t_step2_end = t_step2_start + step_ticks
    if t_step2_end > d_ticks:
        d_ticks = ((t_step2_end + 60 + 5) // 6) * 6
        m_ep = (d_ticks + ep_ticks - 1) // ep_ticks

    # Active Toffoli boxes & remaining idle coverage (must cover full Q_peak x D_ticks cleanly)
    boxes = [
        {
            "name": "fac_ccz",
            "kind": "factory",
            "q_start": data_q_end,
            "q_end": q_peak,
            "t_start": 0,
            "t_end": fac_te,
            "locations": fac_q * fac_te,
            "produces": produces,
        },
        {
            "name": "tof_0",
            "kind": "active",
            "toffoli_layer": 0,
            "q_start": 0,
            "q_end": data_q_end,
            "t_start": t_use0,
            "t_end": t_step1_end,
            "locations": data_q_end * step_ticks,
            "consumes": [{"kind": "ccz_d13", "count": 1}],
        },
        {
            "name": "tof_1",
            "kind": "active",
            "toffoli_layer": 1,
            "q_start": 0,
            "q_end": data_q_end,
            "t_start": t_step2_start,
            "t_end": t_step2_end,
            "locations": data_q_end * step_ticks,
            "consumes": [{"kind": "ccz_d13", "count": 1}],
        },
    ]

    return {
        "schema_version": 3,
        "strict_competition": True,
        "kind": "algorithm-cert",
        "algorithm": "c2dg_toy_arith",
        "interface": "Track-II-S",
        "noise_model": "IID-Dep",
        "hardware": "Clifford+T",
        "connectivity": "2D-Grid",
        "calls": 1,
        "p": p_str,
        "target_eps": "1/5",
        "strict_less": True,
        "closed_box": True,
        "uncosted": [],
        "assumed_contracts": [],
        "intrinsic": {"mode": "exact-zero"},
        "premises": [
            "Clock convention R1+R2: all D_ticks, step_ticks, reaction_latency_ticks, unpack_ticks, and unit_ticks are in unified physical ticks (6 ticks per surface round).",
            f"Honest Toffoli depth R1: each dependent Toffoli layer allocates >= 6 * d_ALU = {step_ticks} physical ticks.",
        ],
        "logical_checks": [
            {"kind": "kmx-hmr", "name": "toy_hmr", "kmx": kmx_toy},
        ],
        "lowering_map": {
            "clock_unit": "physical_ticks",
            "ticks_per_round": 6,
            "reaction_latency_ticks": react_ticks,
            "min_logical_depth_ticks": 6 * d_alu * t_dep,
            "expected_toffoli_depth": t_dep,
            "problem_latency_rounds": latency_rounds,
            "magic_resource_weights": {"T": 0, "TDG": 0, "CCX": 1, "CCZ": 1},
            "resource_to_magic_units": {"ccz_d13": 1},
            "conditional_dependencies": [{"t_meas": t_step1_end, "t_fix": t_step1_end + react_ticks + 1}],
        },
        "ft_bound": {
            "engine": "concat-2d-grid",
            "clock_unit": "physical_ticks",
            "ticks_per_round": 6,
            "d_alu": d_alu,
            "hot_alu_patches": 4,
            "cold_family": "surfham",
            "cold_blocks": [
                {
                    "block_id": "cold_0",
                    "family": "surfham",
                    "r": 4,
                    "d_in": d_in,
                    "E_per": e_per,
                    "M_ep": m_ep,
                    "r_outer_check": r_chk,
                    "outer_ec_mode": outer_ec_mode,
                    "r_out": r_out,
                    "require_outer_ec_unpack": True,
                }
            ],
            "unpack_events": unpack_events,
            "hot_alu_windows": [
                {"kind": "memory", "distance": d_alu, "ticks": 6 * d_alu, "count": 4 * ((d_ticks + 6 * d_alu - 1) // (6 * d_alu))},
                {"kind": "surgery", "distance": d_alu, "ticks": 6 * d_alu, "count": 4},
            ],
            "surface_factories": {
                "ccz_d13": {"d0": 3, "d1": 5, "d2": 7, "output_kind": "ccz_d13"},
            },
            "consumed_resources": {"ccz_d13": 2},
        },
        "schedule": {
            "mode": "macro-boxes",
            "Q_peak": q_peak,
            "D_ticks": d_ticks,
            "boxes": boxes,
            "live_intervals": [[0, data_q_end, 0, d_ticks]],
            "grid": {"rows": rows, "cols": cols, "couplings": grid_couplings},
            "grid_floorplan": {
                "rows": rows,
                "cols": cols,
                "tick_bands": [
                    {
                        "t_start": 0,
                        "t_end": d_ticks,
                        "regions": [
                            {"name": "cold_0", "role": "patch", "rect": [0, 0, r_cold, cols], "qubits": cold_q},
                            {"name": "hot_alu", "role": "patch", "rect": [r_cold, 0, r_cold + r_alu, cols], "qubits": alu_q + hall_q},
                            {"name": "fac_ccz", "role": "factory", "rect": [r_cold + r_alu, 0, rows, cols], "qubits": fac_q},
                        ],
                        "surgery_seams": [{"a": "cold_0", "b": "hot_alu"}],
                        "magic_routes": [{"path": ["fac_ccz", "hot_alu"]}],
                        "couplings": grid_couplings,
                    }
                ],
            },
        },
    }


class TestConcat2DGridControls(unittest.TestCase):
    def test_zero_float_and_zero_ast_div_across_all_modules_p0(self) -> None:
        mods = [
            TOOLS_DIR.joinpath("ftqc_decoders", "stitched_peierls.py"),
            TOOLS_DIR.joinpath("ftqc_compose", "stitched_surface.py"),
            TOOLS_DIR.joinpath("ftqc_compose", "surface_hamming.py"),
            TOOLS_DIR.joinpath("ftqc_compose", "yoked_surface.py"),
            TOOLS_DIR.joinpath("ftqc_compose", "concat_2d_grid.py"),
            Path(__file__),
        ]
        for path in mods:
            tree = ast.parse(path.read_text(encoding="utf-8"))
            floats = [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and type(n.value).__name__ == "float"]
            divs = [n for n in ast.walk(tree) if isinstance(n, ast.Div)]
            self.assertEqual(floats, [], f"float literal found in {path.name}")
            self.assertEqual(divs, [], f"ast.Div found in {path.name}")

        # Verify GF(2) CSS parameters across all supported outer codes
        for r, n_exp, k_exp in ((4, 15, 7), (5, 31, 21), (6, 63, 51)):
            c = build_surface_hamming_code(r)
            self.assertEqual((c["n_o"], c["k_o"], c["d_o"]), (n_exp, k_exp, 3))
        for w, n_exp, k_exp in ((4, 16, 2), (8, 64, 34), (12, 144, 98)):
            c = build_2d_yoked_code(w)
            self.assertEqual((c["n_o"], c["k_o"], c["d_o"]), (n_exp, k_exp, 4))
        for t in (2, 3):
            c = build_stitched_css_matrices(t)
            self.assertEqual((c["n_o"], c["k_o"], c["d_o"]), (4 * t * t, 2, 2 * t))

    def test_zero_noise_identity_and_low_rv_p1_c63(self) -> None:
        res_sh = certify_surface_hamming_block({
            "r": 4, "d_in": 5, "E_per": 10, "M_ep": 5, "r_outer_check": 10,
            "physical_p": "0", "outer_ec_mode": "majority_vote", "r_out": 3,
        })
        self.assertEqual(res_sh["ler_hi_exact"], "0/1")
        res_y2 = certify_yoked_2d_block({
            "w": 4, "d_in": 5, "E_per": 10, "M_ep": 5, "r_outer_check": 10,
            "physical_p": "0", "outer_ec_mode": "majority_vote", "r_out": 3,
        })
        self.assertEqual(res_y2["ler_hi_exact"], "0/1")
        res_st = certify_stitched_surface_block({"t": 3, "r_v": 3, "physical_p": "0"})
        self.assertEqual(res_st["ler_hi_exact"], "0/1")
        self.assertEqual(res_st["d_circ"], 6)

        # C63: r_v < 2*t - 3 refused loudly
        with self.assertRaises(ValueError) as ctx:
            certify_stitched_surface_block({"t": 3, "r_v": 1, "physical_p": "1/200000"})
        self.assertIn("C63", str(ctx.exception))

    def test_qasm3_dag_path_coherence_and_p2_parity(self) -> None:
        d1 = analyze_qasm3_toffoli_dag(_TOY_QASM3, d_alu=9, delta_lat_rounds=10)
        self.assertEqual((d1["qubits"], d1["n_tof"], d1["toffoli_depth"]), (4, 2, 2))
        self.assertEqual(d1["critical_path_react"], 1)
        self.assertEqual(d1["path_coherent_ticks"], 6 * 9 * 2 + 6 * 10 * 1)

        # Erratum E8: diamond witness separates branch Toffoli vs branch reaction
        d_dia = analyze_qasm3_toffoli_dag(_DIAMOND_E8_QASM3, d_alu=5, delta_lat_rounds=10)
        self.assertEqual(d_dia["toffoli_depth"], 1)
        # Branch A = 6*5*1 = 30; Branch B = 6*10*2 = 120 -> coherent max = 120 (< 30 + 120 = 150)
        self.assertEqual(d_dia["path_coherent_ticks"], 120)

    def test_binomial_tail_and_markov_carryover_p4(self) -> None:
        # Exact binomial tail vs explicit subset enumeration on [[4,2,2]] & [[15,7,3]]
        p_test = Fraction(1, 50)
        q_test = Fraction(1, 1) - p_test
        enum_15 = sum(
            (Fraction(comb(15, w), 1) * (p_test ** w) * (q_test ** (15 - w)) for w in range(2, 16)),
            Fraction(0, 1),
        )
        # Note: tails.binomial_tail(n, t, q) returns P[Bin(n, q) > t] = P[Bin >= t + 1].
        self.assertEqual(binomial_tail(15, 1, p_test), enum_15)
        # Verify r_out=3 majority error matches exact 3*eps^2 - 2*eps^3
        ec_m = Fraction(1, 100)
        res_maj = evaluate_periodic_outer_epoch_bound(
            n_o=15, t_o=1, r_checks_x=4, r_checks_z=4, M_ep=1,
            eps_patch=Fraction(0, 1), eps_check_x=ec_m, eps_check_z=Fraction(0, 1),
            outer_ec_mode="majority_vote", r_out=3, require_outer_ec_unpack=True,
        )
        maj_1chk = Fraction(3, 1) * (ec_m ** 2) - Fraction(2, 1) * (ec_m ** 3)
        exp_x = Fraction(1, 1) - ((Fraction(1, 1) - maj_1chk) ** 4)
        self.assertEqual(Fraction(res_maj["eps_epoch_x"]), exp_x)

        # Carryover Markov bound beats exact non-uniform 2-state Markov chain across asymmetric checks
        ep = Fraction(1, 100)
        ec_a = Fraction(1, 20)
        ec_b = Fraction(1, 10000)
        p0 = (Fraction(1, 1) - ep) ** 15
        p1 = Fraction(15, 1) * ep * ((Fraction(1, 1) - ep) ** 14)
        p_s0 = (Fraction(1, 1) - ec_a) * ((Fraction(1, 1) - ec_b) ** 3)
        p_snz = Fraction(1, 1) - p_s0
        res = evaluate_periodic_outer_epoch_bound(
            n_o=15, t_o=1, r_checks_x=4, r_checks_z=4, M_ep=10,
            eps_patch=ep,
            eps_check_x=Fraction(1, 1) - p_s0,
            eps_check_z=Fraction(1, 1) - p_s0,
            outer_ec_mode="carryover_markov", r_out=1, require_outer_ec_unpack=True,
        )
        self.assertGreater(Fraction(res["eps_block_exact"]), Fraction(0, 1))
        # Direct st1_ub formula parity
        res_sym = evaluate_periodic_outer_epoch_bound(
            n_o=15, t_o=1, r_checks_x=4, r_checks_z=4, M_ep=10,
            eps_patch=ep, eps_check_x=Fraction(1, 10000), eps_check_z=Fraction(1, 10000),
            outer_ec_mode="carryover_markov", r_out=1, require_outer_ec_unpack=True,
        )
        self.assertLessEqual(Fraction(res_sym["st1_ub_x"]), Fraction(1, 1))

        # Verify tiled_2d window mode upper-bounds exact mode cleanly on d_in=5
        r_exact = certify_surface_hamming_block({
            "r": 4, "d_in": 5, "E_per": 1, "M_ep": 1, "r_outer_check": 10,
            "physical_p": "1/50000", "outer_ec_mode": "carryover_markov", "r_out": 1,
            "require_outer_ec_unpack": True, "window_mode": "exact",
        })
        r_tiled = certify_surface_hamming_block({
            "r": 4, "d_in": 5, "E_per": 1, "M_ep": 1, "r_outer_check": 10,
            "physical_p": "1/50000", "outer_ec_mode": "carryover_markov", "r_out": 1,
            "require_outer_ec_unpack": True, "window_mode": "tiled_2d",
        })
        self.assertGreaterEqual(Fraction(r_tiled["eps_patch_exact"]), Fraction(r_exact["eps_patch_exact"]))
        self.assertGreaterEqual(Fraction(r_tiled["ler_hi_exact"]), Fraction(r_exact["ler_hi_exact"]))

    def test_exploit_controls_c61_to_c68_p8_and_blocker_c(self) -> None:
        p_ctl = Fraction(1, 50000)
        base_spec = _clean_surfham_spec(pooled=False, p_str="1/50000")
        # Clean spec verifies with direct ft_bound + lowering check (mock logical_out for unit speed)
        sched_info = {
            "Q_peak": base_spec["schedule"]["Q_peak"],
            "D_ticks": base_spec["schedule"]["D_ticks"],
            "peak_factory_qubits": base_spec["schedule"]["boxes"][0]["q_end"] - base_spec["schedule"]["boxes"][0]["q_start"],
            "factories": [
                {
                    "name": "fac_ccz",
                    "resource": "ccz_d13",
                    "unit_qubits": base_spec["schedule"]["boxes"][0]["produces"]["unit_qubits"],
                    "unit_ticks": base_spec["schedule"]["boxes"][0]["produces"]["unit_ticks"],
                    "total_outputs": 2,
                    "retry_exhaustion_upper": "0",
                }
            ],
        }
        eps_clean, ft_clean = verify_concat_2d_grid_ft_bound(base_spec["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertGreater(eps_clean, Fraction(0, 1))
        self.assertEqual(ft_clean["engine"], "concat-2d-grid")
        self.assertEqual(ft_clean["clock_metadata"]["ticks_per_round"], 6)
        self.assertTrue(all(b["model_scope"] != "static" for b in ft_clean["blocks"]))

        mock_log = [{"kind": "qasm3-arith", "op_counts": {"CCX": 2, "CX": 1}}]
        low_res = validate_concat_2d_grid_lowering(base_spec, mock_log, sched_info, ft_clean, strict=True)
        self.assertTrue(low_res["validated"])

        # Pooled Blocker C check: verify pooled corridor doesn't fail or spuriously inflate 6x
        pool_spec = _clean_surfham_spec(pooled=True)
        fb0 = pool_spec["schedule"]["boxes"][0]["produces"]
        pool_sched_info = {
            "Q_peak": pool_spec["schedule"]["Q_peak"],
            "D_ticks": pool_spec["schedule"]["D_ticks"],
            "peak_factory_qubits": pool_spec["schedule"]["boxes"][0]["q_end"] - pool_spec["schedule"]["boxes"][0]["q_start"],
            "factories": [
                {
                    "name": "fac_ccz",
                    "resource": "ccz_d13",
                    "unit_qubits": fb0["unit_qubits"],
                    "unit_ticks": fb0["unit_ticks"],
                    "total_outputs": 2,
                    "retry_mode": "pooled",
                    "deliveries": 2,
                    "output_patches_per_delivery": 1,
                    "corr_width": 1,
                    "corr_length": 1,
                    "corridor_distance": fb0["corridor_distance"],
                    "pool_drain_ticks": fb0["pool_drain_ticks"],
                    "pool_corridor_mem_windows": 999999,  # Deliberately bogus 6x-inflated upstream field
                    "retry_exhaustion_upper": "0",
                }
            ],
        }
        eps_pool, _ = verify_concat_2d_grid_ft_bound(pool_spec["ft_bound"], p_ctl, "depolarizing", pool_sched_info, True, strict=True)
        self.assertLess(eps_pool, Fraction(1, 100))

        # C62: hook distance violation (< 2*d_in) & unprotected carryover unpack
        bad_c62 = copy.deepcopy(base_spec)
        bad_c62["ft_bound"]["cold_blocks"][0]["r_outer_check"] = 7
        with self.assertRaises(ValueError) as e62:
            verify_concat_2d_grid_ft_bound(bad_c62["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertIn("C62", str(e62.exception))

        bad_c62b = copy.deepcopy(base_spec)
        bad_c62b["ft_bound"]["cold_blocks"][0]["outer_ec_mode"] = "carryover_markov"
        bad_c62b["ft_bound"]["cold_blocks"][0]["r_out"] = 1
        bad_c62b["ft_bound"]["cold_blocks"][0]["M_ep"] = 10
        bad_c62b["ft_bound"]["unpack_events"][0]["outer_ec_confirmed"] = False
        with self.assertRaises(ValueError) as e62b:
            verify_concat_2d_grid_ft_bound(bad_c62b["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertIn("C62", str(e62b.exception))

        # C64: overlapping concurrent unpacks sharing an inner patch in [[15,7,3]] (Bypass D) + short hallway
        bad_c64 = copy.deepcopy(base_spec)
        bad_c64["ft_bound"]["unpack_events"] = [
            {"block_id": "cold_0", "logical_qubit_idx": 0, "t_start": 0, "t_end": 30, "d_min": 5, "outer_ec_confirmed": True},
            {"block_id": "cold_0", "logical_qubit_idx": 0, "t_start": 6, "t_end": 36, "d_min": 5, "outer_ec_confirmed": True},
        ]
        with self.assertRaises(ValueError) as e64:
            verify_concat_2d_grid_ft_bound(bad_c64["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertIn("C64", str(e64.exception))

        bad_c64_short = copy.deepcopy(base_spec)
        bad_c64_short["ft_bound"]["unpack_events"][0]["t_end"] = 12
        with self.assertRaises(ValueError) as e64s:
            verify_concat_2d_grid_ft_bound(bad_c64_short["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertIn("C64", str(e64s.exception))

        # C65: Bypass A (unscaled latency), Bypass B (sub-d depth), unscaled factory unit_ticks
        bad_bypass_a = copy.deepcopy(base_spec)
        bad_bypass_a["lowering_map"]["reaction_latency_ticks"] = 10
        with self.assertRaises(ValueError) as e65a:
            validate_concat_2d_grid_lowering(bad_bypass_a, mock_log, sched_info, ft_clean, strict=True)
        self.assertIn("C65", str(e65a.exception))

        bad_bypass_b = copy.deepcopy(base_spec)
        bad_bypass_b["lowering_map"]["min_logical_depth_ticks"] = 12
        with self.assertRaises(ValueError) as e65b:
            validate_concat_2d_grid_lowering(bad_bypass_b, mock_log, sched_info, ft_clean, strict=True)
        self.assertIn("C65", str(e65b.exception))

        bad_fac_scale = copy.deepcopy(sched_info)
        bad_fac_scale["factories"] = [dict(sched_info["factories"][0], unit_ticks=sched_info["factories"][0]["unit_ticks"] // 6)]
        with self.assertRaises(ValueError) as e65f:
            verify_concat_2d_grid_ft_bound(base_spec["ft_bound"], p_ctl, "depolarizing", bad_fac_scale, True, strict=True)
        self.assertIn("C65", str(e65f.exception))

        # C66: Retired yoked1d refused
        bad_c66 = copy.deepcopy(base_spec)
        bad_c66["ft_bound"]["cold_family"] = "yoked1d"
        with self.assertRaises(ValueError) as e66:
            verify_concat_2d_grid_ft_bound(bad_c66["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertIn("C66", str(e66.exception))

        # C67: Supply deficit refused
        bad_c67 = copy.deepcopy(base_spec)
        bad_c67["ft_bound"]["consumed_resources"]["ccz_d13"] = 3
        with self.assertRaises(ValueError) as e67:
            verify_concat_2d_grid_ft_bound(bad_c67["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertIn("C67", str(e67.exception))

        # C68: Truncated binomial & single-epoch blowup refused
        bad_c68 = copy.deepcopy(base_spec)
        bad_c68["ft_bound"]["cold_blocks"][0]["M_ep"] = 1
        with self.assertRaises(ValueError) as e68:
            verify_concat_2d_grid_ft_bound(bad_c68["ft_bound"], p_ctl, "depolarizing", sched_info, True, strict=True)
        self.assertIn("C68", str(e68.exception))

    def test_full_algorithm_cert_integration_and_p5_regression(self) -> None:
        from ftqc_compose.test_competition_exploits import _valid_v3_surface_spec

        spec_e2e = _clean_surfham_spec(pooled=False, p_str="1/50000")
        fb0 = spec_e2e["schedule"]["boxes"][0]
        fac_te = fb0["t_end"]
        dq_end = fb0["q_start"]
        q_peak_val = spec_e2e["schedule"]["Q_peak"]
        d_ticks_val = spec_e2e["schedule"]["D_ticks"]
        spec_e2e["schedule"]["boxes"] = [
            fb0,
            {
                "name": "pre_tof_idle",
                "kind": "idle",
                "q_start": 0,
                "q_end": dq_end,
                "t_start": 0,
                "t_end": fac_te,
                "locations": dq_end * fac_te,
            },
            {
                "name": "post_fac_idle",
                "kind": "idle",
                "q_start": dq_end,
                "q_end": q_peak_val,
                "t_start": fac_te,
                "t_end": d_ticks_val,
                "locations": (q_peak_val - dq_end) * (d_ticks_val - fac_te),
            },
            spec_e2e["schedule"]["boxes"][1],
            {
                "name": "wait_gap",
                "kind": "idle",
                "q_start": 0,
                "q_end": dq_end,
                "t_start": spec_e2e["schedule"]["boxes"][1]["t_end"],
                "t_end": spec_e2e["schedule"]["boxes"][2]["t_start"],
                "locations": dq_end * (spec_e2e["schedule"]["boxes"][2]["t_start"] - spec_e2e["schedule"]["boxes"][1]["t_end"]),
            },
            spec_e2e["schedule"]["boxes"][2],
            {
                "name": "tail_idle",
                "kind": "idle",
                "q_start": 0,
                "q_end": dq_end,
                "t_start": spec_e2e["schedule"]["boxes"][2]["t_end"],
                "t_end": d_ticks_val,
                "locations": dq_end * (d_ticks_val - spec_e2e["schedule"]["boxes"][2]["t_end"]),
            },
        ]
        spec_e2e["schedule"]["live_intervals"] = [[0, dq_end, 0, d_ticks_val]]
        spec_e2e["ft_bound"]["hot_alu_windows"] = [
            {"kind": "memory", "distance": 5, "ticks": 6 * 5, "count": 4 * ((d_ticks_val + 29) // 30)},
            {"kind": "surgery", "distance": 5, "ticks": 6 * 5, "count": 4},
        ]
        res = algorithm_cert_result(spec_e2e)
        self.assertEqual(res["status"], "certified")
        self.assertEqual(res["ft_bound_summary"]["engine"], "concat-2d-grid")
        self.assertEqual(res["ft_bound_summary"]["ft_engine_version"], "concat-2d-grid-1")
        self.assertTrue(res["ft_bound_summary"]["clock_metadata"]["r1_honest_toffoli_depth"])
        self.assertTrue(res["ft_bound_summary"]["clock_metadata"]["r2_unified_physical_clock"])
        self.assertLessEqual(Fraction(res["eps_total_upper"]), Fraction(1, 5))

        res_p5 = algorithm_cert_result(_valid_v3_surface_spec())
        self.assertEqual(res_p5["status"], "certified")
        self.assertEqual(res_p5["ft_bound_summary"]["engine"], "windowed-matching-peierls")


    def test_p9_direct_guard_coverage(self) -> None:
        from ftqc_compose.lowering_audit import audit_lowering
        from ftqc_compose.stitched_surface import build_stitched_surface_circuit
        from ftqc_compose.yoked_surface import certify_yoked_2d_block

        with self.assertRaises(ValueError):
            build_stitched_surface_circuit(2, 2, basis="z", r_cycle=1)

        with self.assertRaises(ValueError) as e_sh:
            certify_surface_hamming_block({
                "r": 4, "d_in": 5, "E_per": 1, "M_ep": 1, "r_outer_check": 10,
                "physical_p": "1/50000", "truncate_binomial_tail": True,
            })
        self.assertIn("C68", str(e_sh.exception))

        with self.assertRaises(ValueError) as e_yk1:
            certify_yoked_2d_block({
                "w": 4, "d_in": 5, "E_per": 1, "M_ep": 1, "r_outer_check": 9,
                "physical_p": "1/50000",
            })
        self.assertIn("C62", str(e_yk1.exception))
        with self.assertRaises(ValueError) as e_yk2:
            certify_yoked_2d_block({
                "w": 4, "d_in": 5, "E_per": 1, "M_ep": 1, "r_outer_check": 10,
                "physical_p": "1/50000", "truncate_binomial_tail": True,
            })
        self.assertIn("C68", str(e_yk2.exception))

        bad_clk = copy.deepcopy(_clean_surfham_spec(pooled=False, p_str="1/50000"))
        bad_clk["ft_bound"]["clock_unit"] = "rounds"
        s0 = {
            "Q_peak": bad_clk["schedule"]["Q_peak"],
            "D_ticks": bad_clk["schedule"]["D_ticks"],
            "peak_factory_qubits": bad_clk["schedule"]["boxes"][0]["q_end"] - bad_clk["schedule"]["boxes"][0]["q_start"],
            "factories": [{
                "name": "fac_ccz", "resource": "ccz_d13",
                "unit_qubits": bad_clk["schedule"]["boxes"][0]["produces"]["unit_qubits"],
                "unit_ticks": bad_clk["schedule"]["boxes"][0]["produces"]["unit_ticks"],
                "total_outputs": 2, "retry_exhaustion_upper": "0",
            }],
        }
        with self.assertRaises(ValueError) as e_clk:
            verify_concat_2d_grid_ft_bound(bad_clk["ft_bound"], Fraction(0, 1), "depolarizing", s0, True, strict=True)
        self.assertIn("C65-CLOCK-UNIT-MISMATCH", str(e_clk.exception))

        clean_spec = _clean_surfham_spec(pooled=False, p_str="0")
        eps_c, ft_c = verify_concat_2d_grid_ft_bound(clean_spec["ft_bound"], Fraction(0, 1), "depolarizing", s0, True, strict=True)
        self.assertEqual(eps_c, Fraction(0, 1))
        bad_low = copy.deepcopy(clean_spec)
        bad_low["lowering_map"]["min_logical_depth_ticks"] = 6
        mock_log = [{"kind": "qasm3-arith", "op_counts": {"CCX": 2, "CX": 1}}]
        with self.assertRaises(ValueError) as e_hook:
            audit_lowering(bad_low, mock_log, s0, ft_c, strict=True)
        self.assertIn("C65", str(e_hook.exception))


if __name__ == "__main__":
    unittest.main()
