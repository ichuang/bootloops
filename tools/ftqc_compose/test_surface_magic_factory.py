"""Tests for closed-box analytical surface magic factory and Phase 4 algorithm_cert engines."""

import copy
import unittest
from fractions import Fraction

from ftqc_compose.__main__ import evaluate, receipt
from ftqc_compose.surface_magic_factory import (
    audit_msc3_cultivation_gap,
    certify_surface_ccz_factory,
    certify_surface_rm15_factory,
    certify_surface_t_injection,
)
from ftqc_compose.test_algorithm_cert import _valid_grover2_macro_spec


def _surface_pilot_spec():
    fac = certify_surface_rm15_factory(
        {"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "stages": 1}
    )
    spec = {
        "kind": "algorithm-cert",
        "algorithm": "Grover-2-Surface-Pilot",
        "interface": "Type-I",
        "calls": 1,
        "closed_box": True,
        "noise_model": "IID-Dep",
        "p": "1/10000",
        "hardware": "Clifford+T",
        "connectivity": "2D-Grid",
        "target_eps": "1/5",
        "strict_less": True,
        "intrinsic": {"mode": "grover-exact", "n": 2, "r": 1, "marked": 1},
        "logical_checks": [],
        "schedule": {
            "mode": "macro-boxes",
            "Q_peak": 4 * fac["unit_qubits"],
            "D_ticks": fac["unit_ticks"] + 6,
            "grid": {"rows": 128, "cols": 128, "couplings": [[[0, 0], [0, 1]]]},
            "live_intervals": [[0, 36, fac["unit_ticks"], fac["unit_ticks"] + 6, "surf_grover2"]],
            "boxes": [
                {
                    "name": "rm15_t_factory",
                    "kind": "factory",
                    "q_start": 0,
                    "q_end": 4 * fac["unit_qubits"],
                    "t_start": 0,
                    "t_end": fac["unit_ticks"],
                    "locations": 4 * fac["unit_qubits"] * fac["unit_ticks"],
                    "produces": {
                        "kind": "t_d2",
                        "deliveries": 1,
                        "outputs_per_delivery": 1,
                        "accept_prob_lower": fac["accept_prob_lower"],
                        "retry_cap": 4,
                        "retry_mode": "parallel",
                        "unit_qubits": fac["unit_qubits"],
                        "unit_ticks": fac["unit_ticks"],
                        "batch_correlated": False,
                        "account_rejection": True,
                    },
                },
                {
                    "name": "surf_body",
                    "kind": "active",
                    "q_start": 0,
                    "q_end": 36,
                    "t_start": fac["unit_ticks"],
                    "t_end": fac["unit_ticks"] + 6,
                    "locations": 36 * 6,
                    "consumes": [{"kind": "t_d2", "count": 1, "batch_mode": "single"}],
                },
            ],
        },
        "ft_bound": {
            "engine": "windowed-matching-peierls",
            "distance": 3,
            "buffer_rounds": 3,
            "consumed_resources": {"t_d2": 1},
            "surface_factories": {"t_d2": {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 5, "stages": 1}},
            "clifford_windows": [{"name": "zz_step", "kind": "patch_pair", "distance": 3, "rounds": 3, "count": 1}],
        },
        "premises": ["Phase 1 & 3 matching_peierls exact-rational Peierls bounds"],
    }
    return spec


class TestSurfaceMagicFactory(unittest.TestCase):
    def test_t_injection_and_rm15_and_ccz_live_d3_5_7(self):
        inj = certify_surface_t_injection(3, "1/10000", noise="depolarizing")
        self.assertEqual(inj["status"], "proved")
        self.assertGreater(inj["idle_ops_verified"], 0)
        self.assertGreater(inj["two_q_ops_verified"], 0)

        rm1 = certify_surface_rm15_factory(
            {"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "stages": 1}
        )
        self.assertFalse(rm1["heuristic_used"])
        self.assertLess(Fraction(rm1["output_error_exact"]), Fraction(1, 20))

        ccz = certify_surface_ccz_factory(
            {"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "d2": 7}
        )
        self.assertFalse(ccz["heuristic_used"])
        self.assertGreater(Fraction(ccz["accept_prob_lower_exact"]), Fraction(0))

    def test_msc3_cultivation_honest_gap_audit(self):
        audit = audit_msc3_cultivation_gap()
        self.assertFalse(audit["closed_box_eligible"])
        self.assertEqual(audit["refusal_code"], "CULTIVATION-ESCAPE-GAP")
        self.assertEqual(audit["exact_cultivation_fault_distance"], 3)

    def test_windowed_matching_peierls_and_cluster_in_algorithm_cert(self):
        spec = _surface_pilot_spec()
        rec = receipt(spec)
        self.assertEqual(rec["result"]["status"], "certified")
        self.assertTrue(rec["result"]["competition_eligible"])

        # C9..C12 planted cheat controls
        c9 = copy.deepcopy(spec)
        c9["ft_bound"]["verified_component_radius"] = 5
        with self.assertRaisesRegex(ValueError, "UNVERIFIED-RADIUS-FORBIDDEN"):
            evaluate(c9)

        c10 = copy.deepcopy(spec)
        c10["ft_bound"]["buffer_rounds"] = 0
        with self.assertRaisesRegex(ValueError, "INSUFFICIENT-BUFFER"):
            evaluate(c10)

        c11_heur = copy.deepcopy(spec)
        c11_heur["ft_bound"]["magic_formula"] = "0.1*(100*p)^((d+1)/2)"
        with self.assertRaisesRegex(ValueError, "HEURISTIC-SURFACE-FORBIDDEN"):
            evaluate(c11_heur)

        c11_msc = copy.deepcopy(spec)
        c11_msc["ft_bound"]["surface_factories"]["t_d2"] = {"scheme": "msc3_z_flagged"}
        with self.assertRaisesRegex(ValueError, "CULTIVATION-ESCAPE-GAP"):
            evaluate(c11_msc)

        # C12 non-local decoder in windowed-cluster-cert
        c12 = copy.deepcopy(_valid_grover2_macro_spec())
        c12["ft_bound"] = {
            "engine": "windowed-cluster-cert",
            "decoder": "bp_osd",
            "qldpc_study": {"code": "bb18", "model_scope": "static", "max_cluster_size": 2},
        }
        with self.assertRaisesRegex(ValueError, "NON-LOCAL-DECODER-REFUSED"):
            evaluate(c12)

        # Phase 4: phase3_qldpc_cluster_certification-1 + surface-rm15 + Data/Factory breakdown
        p4_spec = copy.deepcopy(spec)
        p4_spec["algorithm"] = "Grover-2-qLDPC-Phase4"
        p4_spec["ft_bound"] = {
            "engine": "windowed-cluster-cert",
            "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "local_mwd"}, "detector_range": 2},
            "surgery_bridge_qubits": 18,
            "consumed_resources": {"t_d2": 1},
            "qldpc_factories": {"t_d2": {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 5, "stages": 1}},
            "certified_cluster_terms": [
                {
                    "source_schema": "phase3_qldpc_cluster_certification-1",
                    "label": "bb144_static_w5",
                    "certified_component_radius": 4,
                    "num_mechanisms": 144,
                    "count": 1,
                    "ler_hi": "12208964232/1000000000000000000000000",
                }
            ],
        }
        p4_res = receipt(p4_spec)
        self.assertEqual(p4_res["result"]["status"], "certified")
        rb = p4_res["result"]["ft_bound_summary"]["resource_breakdown"]
        self.assertEqual(rb["surgery_bridge_qubits"], 18)
        self.assertGreater(rb["factory_qubits"], 0)


    def test_receipt_cache_is_digest_bound_scoped_and_reported(self):
        import hashlib
        import json
        import tempfile
        from pathlib import Path

        from ftqc_compose.surface_magic_factory import get_cached_window_ler

        row = {"distance": 3, "physical_p": "1/10000", "noise": "depolarizing", "ler_hi": "1/1000000"}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "phase3.json"
            path.write_text(json.dumps({"schema": "phase3_windowed_surgery_certification-1", "patch_pair_sweep": [row]}))
            digest = hashlib.sha256(path.read_bytes()).hexdigest()

            unbound = _surface_pilot_spec()
            unbound["ft_bound"]["receipt_cache_paths"] = {"phase3_path": str(path)}
            with self.assertRaisesRegex(ValueError, "UNBOUND-CACHE-RECEIPT"):
                evaluate(unbound)

            wrong = _surface_pilot_spec()
            wrong["ft_bound"]["receipt_cache_paths"] = {"phase3_path": str(path), "phase3_sha256": "0" * 64}
            with self.assertRaisesRegex(ValueError, "CACHE-RECEIPT-DIGEST-MISMATCH"):
                evaluate(wrong)

            bound = _surface_pilot_spec()
            bound["ft_bound"]["receipt_cache_paths"] = {"phase3_path": str(path), "phase3_sha256": digest}
            res = evaluate(bound)
            self.assertEqual(res["status"], "conditional-certified")
            self.assertFalse(res["competition_eligible"])
            ext = res["external_bound_receipts"]
            self.assertEqual(ext["receipts"], [{"receipt": "phase3", "sha256": digest, "rows_loaded": 1}])
            self.assertEqual(ext["cached_bounds_used"], ["patch_pair|3|3|1/10000|depolarizing"])
            self.assertNotIn(tmp, json.dumps(res))

        # The cache does not outlive the certification that loaded it.
        self.assertIsNone(get_cached_window_ler("patch_pair", 3, 3, "1/10000", "depolarizing"))
        self.assertEqual(evaluate(_surface_pilot_spec())["status"], "certified")

if __name__ == "__main__":
    unittest.main()
