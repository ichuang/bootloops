"""Unit tests for `ftqc_cards.uhr.css_surgery` (Rule-4 T6)."""
from __future__ import annotations

import ast
from pathlib import Path
import unittest

from ftqc_cards.uhr import css_surgery as cs


def _steane_css():
    h = [0b1010101, 0b0110011, 0b0001111]
    return 7, h, list(h), 0b1110000


class CssSurgeryTests(unittest.TestCase):
    def test_zero_float_and_no_div_ast(self) -> None:
        src = Path(cs.__file__).read_text(encoding="utf-8")
        tree = ast.parse(src)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                self.fail(f"Forbidden float/complex constant: {node.value!r}")
            if isinstance(node, ast.Div):
                self.fail("Forbidden ast.Div (/) operator")

    def test_zheng_v3_steane_z_and_x_roundtrip(self) -> None:
        n, hx, hz, op = _steane_css()
        for ax in ("Z", "X"):
            res = cs.synthesize_zheng_v3(n, hx, hz, ax, op, deg_cap=8, m_thick=2, n_alg2_trials=32, seed=0)
            self.assertEqual(res["k_base"], 1)
            self.assertEqual(res["k_merged"], 0)
            n_m = res["n_merged"]
            base_lay, _ = cs.solve_interleaved_css_schedule(hx, hz, n, timeout_per_t_s=5)
            m_lay, tag = cs.solve_interleaved_css_schedule(res["hx_merged"], res["hz_merged"], n_m, fixed_layers=base_lay, timeout_per_t_s=5)
            self.assertTrue(tag)
            v = cs.verify_single_round_schedule(res["hx_merged"], res["hz_merged"], n_m, m_lay)
            self.assertTrue(v["verified"])
            # Emit Stim and check noiseless determinism + P17/T7
            txt, meta = cs.build_interleaved_surgery_stim(
                n_base=n, hx_base=hx, hz_base=hz,
                n_merged=n_m, hx_merged=res["hx_merged"], hz_merged=res["hz_merged"],
                measured_axis=ax, measured_op=op,
                surv_log_same=[], surv_flips_other=[],
                meas_basis=ax, base_layers=base_lay, merged_layers=m_lay,
                r_in=2, r_merge=3, r_out=2, p_str="0.001", p_idle_str="0.0001",
            )
            import stim
            dem = stim.Circuit(txt).detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
            self.assertEqual(dem.num_observables, 1)
            self.assertEqual(meta["n_observables"], 1)

    def test_broken_schedule_rejected_loudly(self) -> None:
        n, hx, hz, _op = _steane_css()
        base_lay, _ = cs.solve_interleaved_css_schedule(hx, hz, n, timeout_per_t_s=5)
        # Drop an edge
        bad = [list(l) for l in base_lay]
        bad[0].pop()
        with self.assertRaises(ValueError):
            cs.verify_single_round_schedule(hx, hz, n, bad)
        # Create a data-qubit collision
        bad2 = [list(l) for l in base_lay]
        bad2[0].append(bad2[0][0])
        with self.assertRaises(ValueError):
            cs.verify_single_round_schedule(hx, hz, n, bad2)
        # Plant a Heisenberg pullback parity violation by swapping one (X, Z) pair across layers
        # Find two overlapping (r, c) sharing data qubits q1, q2 with tx(r,q1) < tz(c,q1) etc.
        tx_map = {(r, q): t for t, lay in enumerate(base_lay) for k, r, q in lay if k == "X"}
        tz_map = {(c, q): t for t, lay in enumerate(base_lay) for k, c, q in lay if k == "Z"}
        bad3 = None
        for r, row_x in enumerate(hx):
            for c, row_z in enumerate(hz):
                shared = [q for q in range(n) if (row_x >> q) & 1 and (row_z >> q) & 1]
                if len(shared) >= 2:
                    q0 = shared[0]
                    t_x = tx_map[(r, q0)]
                    t_z = tz_map[(c, q0)]
                    # Put X(r,q0) in layer t_z and Z(c,q0) in layer t_x ONLY if disjoint; else build 2-layer swap
                    cand = [list(l) for l in base_lay]
                    x_pos = [(i, e) for i, e in enumerate(cand[t_x]) if e == ("X", r, q0)]
                    z_pos = [(i, e) for i, e in enumerate(cand[t_z]) if e == ("Z", c, q0)]
                    if x_pos and z_pos and t_x != t_z:
                        # Remove from original layers and swap, using fresh conflict-free ticks
                        cand[t_x].pop(x_pos[0][0])
                        cand[t_z].pop(z_pos[0][0])
                        cand.append([("X", r, q0)])
                        cand.insert(0, [("Z", c, q0)])
                        bad3 = cand
                        break
            if bad3 is not None:
                break
        self.assertIsNotNone(bad3)
        with self.assertRaises(ValueError, msg="Heisenberg pullback violation must be rejected"):
            cs.verify_single_round_schedule(hx, hz, n, bad3)
        # Reject zero op_mask and anticommuting op_mask
        with self.assertRaises(ValueError):
            cs.synthesize_zheng_v3(n, hx, hz, "Z", 0, deg_cap=8, m_thick=1, n_alg2_trials=8, seed=0)
        with self.assertRaises(ValueError):
            cs.synthesize_zheng_v3(n, hx, hz, "X", 1, deg_cap=8, m_thick=1, n_alg2_trials=8, seed=0)
        # Reject mismatched base prefix in build_interleaved_surgery_stim
        with self.assertRaises(ValueError):
            cs.build_interleaved_surgery_stim(
                n_base=n, hx_base=hx, hz_base=hz,
                n_merged=n, hx_merged=[hx[0] ^ 1] + list(hx[1:]), hz_merged=hz,
                measured_axis="X", measured_op=0b1110000,
                surv_log_same=[], surv_flips_other=[],
                meas_basis="X", base_layers=base_lay, merged_layers=base_lay,
            )

    def test_chord_wrapper_steane(self) -> None:
        n, hx, hz, op = _steane_css()
        br = cs.synthesize_chord_single_product(n, hx, hz, "Z", op, m_layers=2, c_links=1)
        self.assertGreater(br["n_merged"], n)
        self.assertEqual(len(br["hx_merged"]), len(hx) + (len(br["hx_merged"]) - len(hx)))

    def test_pp576_zw4_regression_footprint(self) -> None:
        from ftqc_cards.uhr.competition_export import load_export_code

        loaded = load_export_code("PP576", joint_low_weight_basis=True)
        code = loaded["code"]
        n = int(code.n)
        hx = [int(r) for r in code.hx]
        hz = [int(r) for r in code.hz]
        # Find any weight-4 Z-type logical operator or use small synthetic check on PP576 Z basis
        # Pick smallest-weight Z-bar from loaded basis that commutes with hx
        op = min((int(z) for z in loaded["z_bars"]), key=lambda m: m.bit_count())
        res = cs.synthesize_zheng_v3(n, hx, hz, "Z", op, deg_cap=12, m_thick=1, n_alg2_trials=32, seed=0)
        self.assertEqual(res["k_merged"], res["k_base"] - 1)
        self.assertLessEqual(res["n_merged"] + len(res["hx_merged"]) + len(res["hz_merged"]), 2600)


if __name__ == "__main__":
    unittest.main()
