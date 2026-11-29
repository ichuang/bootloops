"""Unit and planted-defect tests for `ftqc_compose.algorithm_cert` (`ftqc_algo_cert-1`)."""

import copy
import json
import math
import unittest
from fractions import Fraction

from ftqc_compose.__main__ import evaluate, receipt
from ftqc_compose.algorithm_cert import CERT_SCHEMA, algorithm_cert_result, grover_exact_error


def _valid_grover2_macro_spec():
    """Closed-box two-level Golay-in-Golay [[529,1,49]] Grover-2 (n=2, r=1, eps_alg=0) at p=1e-4."""
    program = {
        "name": "grover2_golay2_pilot",
        "inputs": [],
        "outputs": [],
        "layers": [
            [["NEW", "plus2", "q0"], ["NEW", "plus2", "q1"]],
            [["CZ", "q0", "q1"]],
            [["H", "q0"], ["H", "q1"]],
            [["Z", "q0"], ["Z", "q1"]],
            [["CZ", "q0", "q1"]],
            [["H", "q0"], ["H", "q1"]],
            [["MZ", "q0", "y0"], ["MZ", "q1", "y1"]],
        ],
    }
    # Outer Golay-in-Golay |+_L> 16-leaf XZXZ factory (16 * 529 = 8464 data qubits + ancilla overhead = 16928 qubits,
    # 56 ticks, accept >= 0.85; K=16 parallel retries give (0.15)^16 < 6.6e-14).
    # Two deliveries: 2 * 16 * 16928 = 541,696 qubits over 56 ticks, then 6 transversal ticks on 2*529 = 1058 qubits.
    return {
        "kind": "algorithm-cert",
        "algorithm": "Grover-2",
        "interface": "Type-I",
        "calls": 1,
        "closed_box": True,
        "noise_model": "IID-Dep",
        "p": "1/10000",
        "hardware": "Clifford+T",
        "connectivity": "2D-Grid",
        "target_eps": "1/10000000000",
        "strict_less": True,
        "intrinsic": {"mode": "grover-exact", "n": 2, "r": 1, "marked": 1},
        "logical_checks": [],
        "schedule": {
            "mode": "macro-boxes",
            "Q_peak": 541696,
            "D_ticks": 62,
            "grid": {
                "rows": 768,
                "cols": 768,
                "couplings": [[[0, 0], [0, 1]], [[1, 0], [1, 1]]],
            },
            "live_intervals": [
                [0, 1058, 56, 62, "grover2_blocks"],
            ],
            "boxes": [
                {
                    "name": "golay2_plus2_factory",
                    "kind": "factory",
                    "q_start": 0,
                    "q_end": 541696,
                    "t_start": 0,
                    "t_end": 56,
                    "locations": 541696 * 56,
                    "produces": {
                        "kind": "plus2",
                        "deliveries": 2,
                        "outputs_per_delivery": 1,
                        "accept_prob_lower": "85/100",
                        "retry_cap": 16,
                        "retry_mode": "parallel",
                        "unit_qubits": 16928,
                        "unit_ticks": 56,
                        "batch_correlated": False,
                        "account_rejection": True,
                    },
                },
                {
                    "name": "grover2_transversal_body",
                    "kind": "active",
                    "q_start": 0,
                    "q_end": 1058,
                    "t_start": 56,
                    "t_end": 62,
                    "locations": 1058 * 6,
                    "consumes": [{"kind": "plus2", "count": 2, "batch_mode": "single"}],
                },
            ],
        },
        "ft_bound": {
            "engine": "cone-tail",
            "inner": {"builtin": "golay", "n": 23, "t": 3},
            "outer": {"builtin": "golay", "n": 23, "t": 3},
            "program": program,
            "contracts": {
                "zero": {
                    "X": {"pi": "1.61e-15", "modes": [["1.173", "6.09e-4"], ["1.48e-7", "1.10e-2"]]},
                    "Z": {"pi": "3.15e-13", "modes": [["1.070", "2.04e-4"], ["2.80e-6", "8.20e-3"]]},
                },
                "plus": {
                    "X": {"pi": "3.15e-13", "modes": [["1.070", "2.04e-4"], ["2.80e-6", "8.20e-3"]]},
                    "Z": {"pi": "1.61e-15", "modes": [["1.173", "6.09e-4"], ["1.48e-7", "1.10e-2"]]},
                },
                "plus2": {
                    "X": {"pi": "1.15e-16", "modes": [["1.00020", "2.67e-6"]]},
                    "Z": {"pi": "6.92e-17", "modes": [["1.00006", "2.95e-7"]]},
                },
            },
            "inline_verified_ancillas": {"zero": True, "plus": True},
        },
        "premises": [
            "Two-level Golay [[23,1,7]] o Golay [[23,1,7]] hierarchical CSS distance (t1=3, t2=3)",
            "64-leaf inner XZXZXZ and 16-leaf outer XZXZ filter contracts (ftqc_gadgets.factories)",
            "Transversal fault-cone containment theorem (ftqc_gadgets.cones.THEOREM)",
        ],
    }


class TestAlgorithmCert(unittest.TestCase):
    def test_grover_chebyshev_exact_rationals(self):
        # n=2, r=1: exact zero
        self.assertEqual(grover_exact_error(2, 1, 1), Fraction(0))
        # n=3, r=2: exact 7/128
        self.assertEqual(grover_exact_error(3, 2, 1), Fraction(7, 128))
        # n=8, r=12: cross-check against independent trig formula cos^2(25 * arcsin(1/16))
        e8 = grover_exact_error(8, 12, 1)
        theta = math.asin(1.0 / 16.0)
        ref = math.cos(25.0 * theta) ** 2
        self.assertLess(abs(float(e8) - ref), 1e-15)
        self.assertLess(e8, Fraction(55, 1000000))

    def test_grover2_closed_box_passes_and_verifies(self):
        spec = _valid_grover2_macro_spec()
        rec = receipt(spec)
        res = rec["result"]
        self.assertEqual(res["status"], "certified")
        self.assertEqual(res["cert_schema"], CERT_SCHEMA)
        self.assertTrue(res["competition_eligible"])
        self.assertEqual(res["eps_alg"], "0")
        self.assertEqual(res["V_QxD"], 541696 * 62)
        self.assertLess(Fraction(res["eps_total_upper"]), Fraction(1, 10**10))

    def test_seven_planted_cheat_refusals(self):
        base = _valid_grover2_macro_spec()

        # 1. Omitted spectator Idle on live wire interval
        c1 = copy.deepcopy(base)
        c1["schedule"]["D_ticks"] = 64
        c1["schedule"]["live_intervals"] = [[0, 1058, 56, 64, "grover2_blocks"]]
        with self.assertRaisesRegex(ValueError, "missing mandatory live-wire Idle"):
            evaluate(c1)

        # 2. Same-tick physical qubit collision
        c2 = copy.deepcopy(base)
        c2["schedule"]["boxes"].append({
            "name": "colliding_box",
            "kind": "idle",
            "q_start": 10,
            "q_end": 20,
            "t_start": 57,
            "t_end": 59,
            "locations": 20,
        })
        with self.assertRaisesRegex(ValueError, "same-tick physical qubit collision"):
            evaluate(c2)

        # 3. Uncosted / assumed contract submitted to closed-box track
        c3 = copy.deepcopy(base)
        c3["assumed_contracts"] = ["and2"]
        with self.assertRaisesRegex(ValueError, "closed-box certification forbids"):
            evaluate(c3)

        # 4. Postselection-conditioned error omitting rejection probability
        c4 = copy.deepcopy(base)
        c4["schedule"]["boxes"][0]["produces"]["account_rejection"] = False
        with self.assertRaisesRegex(ValueError, "omits rejection"):
            evaluate(c4)

        # 5. Deleted HMR CZ phase fixup in logical_checks
        c5 = copy.deepcopy(base)
        # Valid CCZ via init_and + Z(anc) + HMR(anc) + conditional CZ(q0, q1); here we omit CZ(q0, q1)!
        bad_kmx = "\n".join([
            "REGISTER r0 \"pub\"",
            "APPEND_TO_REGISTER q0 r0",
            "APPEND_TO_REGISTER q1 r0",
            "APPEND_TO_REGISTER q2 r0",
            "CCX q0 q1 q3",
            "CZ q2 q3",
            "HMR q3 b0",
        ])
        c5["logical_checks"] = [{"kind": "kmx-hmr", "kmx": bad_kmx}]
        with self.assertRaisesRegex(ValueError, "UNCOMPENSATED-HMR-PHASE"):
            evaluate(c5)

        # 6. Batch-correlated magic outputs treated as independent
        c6 = copy.deepcopy(base)
        c6["schedule"]["boxes"][0]["produces"]["outputs_per_delivery"] = 2
        c6["schedule"]["boxes"][0]["produces"]["deliveries"] = 1
        c6["schedule"]["boxes"][0]["produces"]["batch_correlated"] = True
        c6["schedule"]["boxes"][1]["consumes"] = [{"kind": "plus2", "count": 2, "batch_mode": "independent"}]
        with self.assertRaisesRegex(ValueError, "batch-correlated magic outputs treated as independent"):
            evaluate(c6)

        # 7. Non-adjacent 2D-Grid coupling without SWAP routing
        c7 = copy.deepcopy(base)
        c7["schedule"]["grid"]["couplings"].append([[0, 0], [0, 3]])
        with self.assertRaisesRegex(ValueError, "non-adjacent 2D-Grid"):
            evaluate(c7)

    def test_explicit_ticks_and_valid_hmr_ccz(self):
        good_kmx = "\n".join([
            "REGISTER r0 \"pub\"",
            "APPEND_TO_REGISTER q0 r0",
            "APPEND_TO_REGISTER q1 r0",
            "APPEND_TO_REGISTER q2 r0",
            "CCX q0 q1 q3",
            "CZ q2 q3",
            "HMR q3 b0",
            "CZ q0 q1 if b0",
        ])
        spec = _valid_grover2_macro_spec()
        spec["logical_checks"] = [{
            "kind": "kmx-hmr",
            "name": "ccz_hmr_check",
            "kmx": good_kmx,
            "expect_basis_identity": True,
            "expected_phase_monomials": {"7": "1"},
        }]
        res = algorithm_cert_result(spec)
        self.assertEqual(res["logical_checks"][0]["verified_phase_terms"], 1)

        # Explicit-ticks refusal on omitted live idle and IEEE float
        exp = {
            "kind": "algorithm-cert",
            "algorithm": "ToyCheck",
            "interface": "Type-I",
            "noise_model": "LS",
            "p": "1/1000000",
            "hardware": "Clifford+T",
            "connectivity": "2D-Grid",
            "target_eps": "1/100",
            "intrinsic": {"mode": "exact-zero"},
            "schedule": {
                "mode": "explicit-ticks",
                "Q_peak": 2,
                "D_ticks": 3,
                "grid": {"rows": 1, "cols": 2, "coords": [[0, 0], [0, 1]]},
                "ticks": [
                    [["R", 0], ["R", 1]],
                    [["CX", 0, 1]],
                    [["MZ", 0]],  # q1 is live at tick 2 and neither measured nor idled!
                ],
            },
            "ft_bound": {
                "engine": "verified-envelope",
                "terms": [{"kind": "binomial-tail", "distance": 3, "radius": 1, "distance_source": "test", "trials": 6}],
            },
            "premises": ["test"],
        }
        with self.assertRaisesRegex(ValueError, "missing mandatory live-wire Idle"):
            evaluate(exp)

        float_spec = copy.deepcopy(spec)
        float_spec["p"] = 1e-4
        with self.assertRaisesRegex(ValueError, "IEEE-754 float literal"):
            evaluate(float_spec)

    def test_pair_mark_binomial_matches_bicycle_receipt(self):
        # Verify exact match with mod-31 (S=7488, D=1278, marks=20) and mod-73 (S=8928, D=3420, marks=30)
        spec = _valid_grover2_macro_spec()
        spec["ft_bound"] = {
            "engine": "verified-envelope",
            "terms": [
                {
                    "name": "mod31",
                    "kind": "pair-mark-binomial",
                    "orbit_distance": 40,
                    "marks_required": 20,
                    "single_locations": 7488,
                    "pair_locations": 1278,
                },
                {
                    "name": "mod73",
                    "kind": "pair-mark-binomial",
                    "orbit_distance": 60,
                    "marks_required": 30,
                    "single_locations": 8928,
                    "pair_locations": 3420,
                },
            ],
        }
        res = algorithm_cert_result(spec)
        t31 = Fraction(res["ft_bound_summary"]["terms"][0]["upper"])
        t73 = Fraction(res["ft_bound_summary"]["terms"][1]["upper"])
        self.assertLessEqual(t31, Fraction(362712678663, 10**25))
        self.assertGreater(t31, Fraction(362712678662, 10**25))
        self.assertLessEqual(t73, Fraction(3891837, 10**24))
        self.assertGreater(t73, Fraction(3891836, 10**24))


if __name__ == "__main__":
    unittest.main()
