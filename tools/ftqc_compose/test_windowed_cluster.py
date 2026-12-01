"""Tests for windowed spacetime composition (`windowed_cluster.py`) and P8-P10 controls."""

import unittest
from fractions import Fraction

from ftqc_compose.__main__ import receipt
from ftqc_compose.windowed_cluster import (
    WindowedRefusalError,
    build_surface_zz_xx_circuit,
    certify_windowed_matching_peierls,
    certify_windowed_qldpc_cluster,
    validate_windowed_schedule,
)
from ftqc_decoders.matching_peierls import extract_matching_graph_from_circuit, shortest_logical_path


class TestWindowedCluster(unittest.TestCase):
    def test_p8_insufficient_buffer_refused_and_hook_caught(self):
        with self.assertRaises(WindowedRefusalError) as ctx:
            certify_windowed_matching_peierls(
                {
                    "circuit_kind": "zz_xx",
                    "distance": 3,
                    "merge_rounds": 3,
                    "buffer_rounds": 0,
                    "physical_p": "1/10000",
                    "require_buffer_ge_d": True,
                }
            )
        self.assertEqual(ctx.exception.code, "INSUFFICIENT-BUFFER")

        # Even if require_buffer_ge_d=False, mr=1, br=1 drops circuit distance < 3 on ZZ & XX readouts
        res = certify_windowed_matching_peierls(
            {
                "circuit_kind": "zz_xx",
                "distance": 3,
                "merge_rounds": 1,
                "buffer_rounds": 1,
                "physical_p": "1/10000",
                "require_buffer_ge_d": False,
            }
        )
        self.assertLess(res["min_d_circ"], 3)

        # Explicitly check buffer_rounds=0 circuit has d_circ < 3 on read_zz with witness
        circ0, _, _ = build_surface_zz_xx_circuit(3, 1, 0, sector="Z")
        mg0 = extract_matching_graph_from_circuit(circ0, "1/10000", sector="Z", obs_index=0)
        d0, wit0 = shortest_logical_path(mg0, has_bulk_odd=False)
        self.assertEqual(d0, 1)
        self.assertTrue(len(wit0) == 1 or len(mg0.undetectable_witness) == 1)

    def test_p9_non_causal_feedforward_refused(self):
        with self.assertRaises(WindowedRefusalError) as ctx:
            validate_windowed_schedule(
                {
                    "reaction_latency": 2,
                    "distance": 3,
                    "windows": [
                        {"name": "w1", "c_start": 0, "c_end": 3, "b_start": 3, "b_end": 6, "buffer_rounds": 3},
                        {
                            "name": "w2",
                            "c_start": 7,
                            "c_end": 10,
                            "b_start": 10,
                            "b_end": 13,
                            "buffer_rounds": 3,
                            "requires_records": [{"source_window": "w1", "use_tick": 7}],
                        },
                    ],
                }
            )
        self.assertEqual(ctx.exception.code, "NON-CAUSAL-FEEDFORWARD")

    def test_p10_missing_live_idle_refused(self):
        with self.assertRaises(WindowedRefusalError) as ctx:
            validate_windowed_schedule(
                {
                    "reaction_latency": 0,
                    "require_buffer_ge_d": False,
                    "windows": [
                        {
                            "name": "w1",
                            "c_start": 0,
                            "c_end": 1,
                            "b_start": 1,
                            "b_end": 1,
                            "buffer_rounds": 0,
                            "qubits": [0],
                            "spectators": [1],
                            # Spectator qubit 1 is omitted from tick 0!
                            "ticks": [[["H", 0]]],
                        }
                    ],
                }
            )
        self.assertEqual(ctx.exception.code, "MISSING-LIVE-IDLE")

        # Also in qLDPC adaptive engine when spectators_covered_by_idles=False
        with self.assertRaises(WindowedRefusalError) as ctx2:
            certify_windowed_qldpc_cluster(
                {
                    "code": "hgp8",
                    "physical_p": "1/10000",
                    "spectators_covered_by_idles": False,
                }
            )
        self.assertEqual(ctx2.exception.code, "MISSING-LIVE-IDLE")

    def test_non_adjacent_2d_grid_refused(self):
        with self.assertRaises(WindowedRefusalError) as ctx:
            validate_windowed_schedule(
                {
                    "connectivity": "2D-Grid",
                    "grid": {"coords": [[0, 0], [1, 1]]},
                    "require_buffer_ge_d": False,
                    "windows": [
                        {
                            "name": "w1",
                            "c_start": 0,
                            "c_end": 1,
                            "b_start": 1,
                            "b_end": 1,
                            "buffer_rounds": 0,
                            "qubits": [0, 1],
                            "ticks": [[["CX", 0, 1]]],
                        }
                    ],
                }
            )
        self.assertEqual(ctx.exception.code, "NON-ADJACENT-2D-GRID")

    def test_surface_patch_pair_and_zz_xx_d3_proved(self):
        r_pp = certify_windowed_matching_peierls(
            {"circuit_kind": "patch_pair", "distance": 3, "rounds": 3, "axis": "Z", "physical_p": "1/10000"}
        )
        self.assertEqual(r_pp["status"], "proved")
        self.assertEqual(r_pp["min_d_circ"], 3)
        self.assertTrue(r_pp["subthreshold_condition_met"])
        self.assertTrue(r_pp["grid_connectivity_verified"])
        self.assertTrue(r_pp["live_idle_verified"])

        r_zzxx = certify_windowed_matching_peierls(
            {
                "circuit_kind": "zz_xx",
                "distance": 3,
                "merge_rounds": 3,
                "buffer_rounds": 3,
                "physical_p": "1/10000",
            }
        )
        self.assertEqual(r_zzxx["status"], "proved")
        self.assertEqual(r_zzxx["min_d_circ"], 3)
        self.assertEqual(len(r_zzxx["observables"]), 5)
        self.assertLess(Fraction(r_zzxx["ler_hi_exact"]), Fraction(1, 10))

    def test_window_sequence_convexity_bound_and_cli_roundtrip(self):
        spec = {
            "kind": "windowed-cluster",
            "engine": "matching-peierls",
            "circuit_kind": "window_sequence",
            "distance": 3,
            "physical_p": "1/10000",
            "reaction_latency": 1,
            "windows": [
                {"name": "w1", "c_start": 0, "c_end": 3, "b_start": 3, "b_end": 6, "buffer_rounds": 3, "axis": "Z"},
                {
                    "name": "w2",
                    "c_start": 7,
                    "c_end": 10,
                    "b_start": 10,
                    "b_end": 13,
                    "buffer_rounds": 3,
                    "requires_records": [{"source_window": "w1", "use_tick": 7}],
                    "branches": [
                        {"branch": "X_0", "axis": "X", "merge_rounds": 3, "buffer_rounds": 3},
                        {"branch": "Z_1", "axis": "Z", "merge_rounds": 3, "buffer_rounds": 3},
                    ],
                },
            ],
        }
        rec = receipt(spec)
        self.assertEqual(rec["result"]["status"], "proved")
        # Convexity bound equals sum of max per window (not sum of all branches)
        w1_hi = Fraction(rec["result"]["windows"][0]["convexity_worst_ler_hi_exact"])
        w2_hi = Fraction(rec["result"]["windows"][1]["convexity_worst_ler_hi_exact"])
        self.assertEqual(Fraction(rec["result"]["ler_hi_exact"]), w1_hi + w2_hi)

    def test_qldpc_adaptive_hgp8_and_bb18(self):
        r8 = certify_windowed_qldpc_cluster(
            {
                "code": "hgp8",
                "physical_p": "1/10000",
                "rounds": 2,
                "buffer_rounds": 2,
                "reaction_latency": 1,
                "max_cluster_size": 1,
                "decoder": {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2},
            }
        )
        self.assertEqual(r8["status"], "proved")
        self.assertEqual(r8["spectator_slots"], [])

        r18 = certify_windowed_qldpc_cluster(
            {
                "code": "bb18",
                "physical_p": "1/10000",
                "rounds": 2,
                "buffer_rounds": 2,
                "reaction_latency": 1,
                "max_cluster_size": 2,
                "decoder": {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2},
            }
        )
        self.assertEqual(r18["status"], "proved")
        self.assertEqual(len(r18["spectator_slots"]), 2)
        self.assertTrue(r18["asymptotic_subthreshold_at_p"])

    def test_phase4_qldpc_parallel_orbits_and_h8_h9_h10(self):
        from ftqc_codes import codes as fc_codes
        from ftqc_codes.automorphisms import basis as fc_basis

        bb18 = fc_codes.load("bb18")
        l_dim, m_dim = int(bb18.meta["l"]), int(bb18.meta["m"])
        half = l_dim * m_dim
        gens18 = []
        for dx, dy in ((1, 0), (0, 1)):
            perm = [0] * (2 * half)
            for h in (0, 1):
                for ix in range(l_dim):
                    for iy in range(m_dim):
                        perm[h * half + ix * m_dim + iy] = h * half + ((ix + dx) % l_dim) * m_dim + ((iy + dy) % m_dim)
            gens18.append(perm)

        # Static equivariant orbit-compressed adaptive surgery with witness export
        res_orb = certify_windowed_qldpc_cluster(
            {
                "code": "bb18",
                "model_scope": "static",
                "physical_p": "1/10000",
                "rounds": 4,
                "buffer_rounds": 4,
                "distance": 4,
                "require_buffer_ge_d": True,
                "reaction_latency": 1,
                "max_cluster_size": 2,
                "linear_ancilla_bridge_qubits": 6,
                "permutations": gens18,
                "use_orbits": True,
                "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "local_mwd"}, "detector_range": 1, "permutations": gens18},
            }
        )
        self.assertEqual(res_orb["status"], "proved")
        self.assertTrue(res_orb["orbit_compressed"])
        self.assertEqual(res_orb["linear_ancilla_bridge_qubits"], 6)
        self.assertTrue(res_orb["window_1_Z"]["kp_witness_verified"])
        self.assertIsNotNone(res_orb["window_1_Z"]["kp_threshold_p"])

        # Parallel circuit-level qLDPC window schedule
        res_cir = certify_windowed_qldpc_cluster(
            {
                "code": "bb18",
                "model_scope": "circuit",
                "schedule": "bb_parallel",
                "physical_p": "1/10000",
                "rounds": 2,
                "buffer_rounds": 2,
                "max_cluster_size": 1,
                "decoder": {"algorithm": "localized", "base": {"algorithm": "local_mwd"}, "detector_range": 2},
            }
        )
        self.assertEqual(res_cir["schedule"], "bb_parallel")
        self.assertTrue(res_cir["window_1_Z"]["kp_witness_verified"])

        # H8: buffer_rounds < d refused when require_buffer_ge_d=True
        with self.assertRaises(WindowedRefusalError) as c_h8:
            certify_windowed_qldpc_cluster(
                {
                    "code": "bb18",
                    "physical_p": "1/10000",
                    "rounds": 2,
                    "buffer_rounds": 2,
                    "distance": 4,
                    "require_buffer_ge_d": True,
                    "decoder": {"algorithm": "localized", "base": {"algorithm": "local_mwd"}, "detector_range": 1},
                }
            )
        self.assertEqual(c_h8.exception.code, "INSUFFICIENT-BUFFER")

        # H9: non-causal feedforward branch_use_tick < w1_b_end + reaction_latency refused
        with self.assertRaises(WindowedRefusalError) as c_h9:
            certify_windowed_qldpc_cluster(
                {
                    "code": "bb18",
                    "physical_p": "1/10000",
                    "rounds": 2,
                    "buffer_rounds": 2,
                    "reaction_latency": 2,
                    "branch_use_tick": 4,
                    "decoder": {"algorithm": "localized", "base": {"algorithm": "local_mwd"}, "detector_range": 1},
                }
            )
        self.assertEqual(c_h9.exception.code, "NON-CAUSAL-FEEDFORWARD")

        # H10: spectator disturbance via anticommuting operation Pauli refused
        slots = [s["name"] for s in fc_basis.derive_paired_basis(bb18)["slots"]]
        spec_slot = [s for s in slots if s not in (slots[0], slots[-1])][0]
        with self.assertRaises(WindowedRefusalError) as c_h10:
            certify_windowed_qldpc_cluster(
                {
                    "code": "bb18",
                    "physical_p": "1/10000",
                    "rounds": 2,
                    "buffer_rounds": 2,
                    "operation_paulis": [[(spec_slot, "X")]],
                    "decoder": {"algorithm": "localized", "base": {"algorithm": "local_mwd"}, "detector_range": 1},
                }
            )
        self.assertEqual(c_h10.exception.code, "SPECTATOR-DISTURBED")


if __name__ == "__main__":
    unittest.main()
