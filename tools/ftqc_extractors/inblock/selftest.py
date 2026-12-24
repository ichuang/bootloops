"""Planted-truth battery P0–P8 and Control C6 for IBG1 (zero-float, no /tmp).

Run on reyk.local with:
    PYTHONPATH=work/ibg1/bootloops/tools work/ibg1/.venv/bin/python -m unittest season0_inblock_gadgets_lpu_genecs_2026_12_22.selftest -v
"""
from __future__ import annotations

import json
import os
import shutil
import unittest
from pathlib import Path
from typing import Optional

from .coverage import (
    analyze_code_coverage,
    john_blue_weight_scaling,
    price_lpu_plus_shifts,
)
from .pipeline import (
    build_card_context_text,
    cross_check_dem_symptom_sets,
    validate_gadget_spec,
)


def _workspace_temp_dir(name: str) -> Path:
    """Create a temp directory inside SLURM_TMPDIR, TMPDIR, or ./tmp (never /tmp)."""
    base_env = os.environ.get("SLURM_TMPDIR") or os.environ.get("TMPDIR")
    if base_env and not base_env.startswith("/tmp") and not base_env.startswith("/private/tmp"):
        base = Path(base_env)
    else:
        base = Path.cwd().joinpath("tmp")
    td = base.joinpath(f"ibg1_selftest_{os.getpid()}_{name}")
    if td.exists():
        shutil.rmtree(td)
    td.mkdir(parents=True, exist_ok=True)
    return td


def _rep3_dem():
    """Minimal 3-qubit repetition-like DEM with distance 3."""
    return 2, 1, [((0,), 1), ((0, 1), 0), ((1,), 0)]


class TestIBG1PlantedTruth(unittest.TestCase):
    def test_p0_zero_input_identity_null(self):
        """P0: Empty error string gives 0 syndrome and 0 logical flips; ideal noiseless circuit gives 0/N."""
        from ftqc_distance.replay import replay_referee_dem

        n_det, n_obs, cols = _rep3_dem()
        ok, msg, _ = replay_referee_dem(cols, n_det, n_obs, [])
        self.assertFalse(ok)
        self.assertIn("empty", msg)

        # Ideal noiseless synthesized context has 0/16 failures under Stim sampler (if stim present).
        spec = {
            "n_data": 3,
            "hx": [],
            "hz": [0b011, 0b110],
            "ports": [0, 1, 2],
            "split_frame": {},
            "cycle_layers": [],
            "logical_op_bits": 0b111,
        }
        ctx = build_card_context_text(spec, "ppm_in_z", r_in=1, r_out=1, r_merged=1, include_zones=False)
        try:
            import stim
        except ImportError:
            self.skipTest("stim not installed")
        circ = stim.Circuit(ctx["stim_text"])
        dets, obs = circ.compile_detector_sampler(seed=42).sample(16, separate_observables=True)
        self.assertFalse(dets.any(), "Noiseless circuit must give zero detector flips")
        self.assertFalse(obs.any(), "Noiseless circuit must give zero observable flips")

    def test_p2_dem_column_symptom_parity(self):
        """P2: Referee DEM columns match Stim DEM symptom sets on a planted noisy circuit."""
        try:
            import stim  # noqa: F401
        except ImportError:
            self.skipTest("stim not installed")

        # 3-qubit bit-flip Z-memory with X_ERROR on each data qubit
        stim_text = "\n".join([
            "R 0 1 2",
            "X_ERROR(0.001) 0 1 2",
            "M 0 1 2",
            "DETECTOR rec[-3] rec[-2]",
            "DETECTOR rec[-2] rec[-1]",
            "OBSERVABLE_INCLUDE(0) rec[-3]",
        ]) + "\n"
        _, n_obs, cols = _rep3_dem()
        res = cross_check_dem_symptom_sets(cols, stim_text, 2, n_obs)
        self.assertEqual(res["status"], "agrees", res)

    def test_p3_missing_and_mismatched_shard_refused(self):
        """P3: Missing, truncated, or hash-mismatched shard is loudly refused on merge."""
        from ftqc_distance.receipts import ReceiptError, dump_json_strict
        from ftqc_distance.shard import emit_shard_plan, merge_shard_receipts

        td = _workspace_temp_dir("p3")
        try:
            bundle = emit_shard_plan(
                instance_id="p3_test",
                instance_sha256="aa",
                dem_sha256="bb",
                sector="Z",
                engine="qedist",
                engine_pin="pin0",
                cutoff=5,
                num_shards=2,
                input_path="dummy.dem",
                results_dir=str(td),
            )
            plan_path = td.joinpath("plan.json")
            dump_json_strict(bundle["plan"], plan_path)

            # Case 1: missing shards must refuse
            with self.assertRaises(ReceiptError):
                merge_shard_receipts(plan_path, td)

            # Case 2: hash-mismatched shard must refuse
            for sid, sh in enumerate(bundle["plan"]["shards"]):
                dump_json_strict(
                    {
                        "plan_id": bundle["plan"]["plan_id"],
                        "shard_id": sid,
                        "num_shards": 2,
                        "frontier_depth": 2,
                        "instance_sha256": "aa",
                        "dem_sha256": "BADHASH" if sid == 1 else "bb",
                        "sector": "Z",
                        "engine": "qedist",
                        "engine_pin": "pin0",
                        "cutoff": 5,
                        "completed": True,
                        "decision": "excluded",
                    },
                    Path(sh["out_file"]),
                )
            with self.assertRaises(ReceiptError):
                merge_shard_receipts(plan_path, td)
        finally:
            shutil.rmtree(td, ignore_errors=True)

    def test_p4_witness_replay_verifier(self):
        """P4: Exact integer XOR witness replay accepts valid weight-3 witness and rejects invalid ones."""
        from ftqc_distance.replay import replay_referee_dem

        n_det, n_obs, cols = _rep3_dem()
        ok, msg, _ = replay_referee_dem(cols, n_det, n_obs, [0, 1, 2])
        self.assertTrue(ok, msg)

        # Subset [0, 1] leaves nonzero syndrome on det 1
        ok_bad, msg_bad, _ = replay_referee_dem(cols, n_det, n_obs, [0, 1])
        self.assertFalse(ok_bad)
        self.assertIn("syndrome", msg_bad)

        # Duplicate index refused
        ok_dup, msg_dup, _ = replay_referee_dem(cols, n_det, n_obs, [0, 0, 1, 2])
        self.assertFalse(ok_dup)
        self.assertIn("duplicate", msg_dup)

    def test_p6_strict_parse_float_rejection(self):
        """P6: Strict JSON loader rejects any IEEE-754 float literal in receipts."""
        from ftqc_distance.receipts import ReceiptError, assert_no_floats, load_json_strict

        td = _workspace_temp_dir("p6")
        try:
            bad = td.joinpath("bad_float.json")
            bad.write_text('{"distance": 12, "error_rate": 0.001}\n', encoding="utf-8")
            with self.assertRaises(ReceiptError):
                load_json_strict(bad)

            bad_sci = td.joinpath("bad_sci.json")
            bad_sci.write_text('{"distance": 12, "error_rate": 1e-3}\n', encoding="utf-8")
            with self.assertRaises(ReceiptError):
                load_json_strict(bad_sci)

            with self.assertRaises(ReceiptError):
                assert_no_floats(json.loads('{"nested": {"x": 2.5}}'))
        finally:
            shutil.rmtree(td, ignore_errors=True)

    def test_p7_incomplete_solver_never_raises_lower_bound(self):
        """P7: Timed-out or incomplete solver never raises proven lower bound."""
        from ftqc_distance.receipts import assemble_certificate, verify_certificate

        rec = assemble_certificate(
            instance_id="p7_test",
            instance_sha256="aa",
            dem_sha256="bb",
            sector="Z",
            thresholds=[
                {
                    "instance_sha256": "aa",
                    "dem_sha256": "bb",
                    "sector": "Z",
                    "engine": "tropidist",
                    "cutoff": 9,
                    "completed": False,
                    "decision": "timeout",
                }
            ],
            witnesses=[],
        )
        self.assertEqual(rec["interval"]["lower_single_engine"], 1)
        self.assertEqual(rec["interval"]["lower_status"], "unbounded")
        ok, msg = verify_certificate(rec)
        self.assertTrue(ok, msg)

    def test_p8_c6_corrupted_dem_and_disagreement_loud_failure(self):
        """P8 / C6: Corrupted DEM triggers loud failure in cross-check and verifier."""
        from ftqc_distance.receipts import ReceiptError, assemble_certificate

        # Disagreement between exclusion and found witness fails loudly
        with self.assertRaises(ReceiptError):
            assemble_certificate(
                instance_id="p8_test",
                instance_sha256="aa",
                dem_sha256="bb",
                sector="FULL",
                thresholds=[
                    {
                        "instance_sha256": "aa",
                        "dem_sha256": "bb",
                        "sector": "FULL",
                        "engine": "tropidist",
                        "cutoff": 6,
                        "completed": True,
                        "decision": "excluded",
                    },
                    {
                        "instance_sha256": "aa",
                        "dem_sha256": "bb",
                        "sector": "FULL",
                        "engine": "qedist",
                        "cutoff": 5,
                        "completed": True,
                        "decision": "found_witness",
                    },
                ],
                witnesses=[],
            )

        # Corrupted gadget spec (anticommuting H_X and H_Z) caught loudly
        bad_spec = {
            "n_data": 3,
            "hx": [0b001],
            "hz": [0b001],
            "ports": [0],
            "cycle_layers": [],
        }
        val = validate_gadget_spec(bad_spec)
        self.assertFalse(val["valid"])
        self.assertTrue(any("anticommutation" in e for e in val["errors"]))

        # Corrupted DEM fails Stim symptom-set cross-check loudly
        try:
            import stim  # noqa: F401
        except ImportError:
            self.skipTest("stim not installed")
        stim_text = "\n".join([
            "R 0 1 2",
            "X_ERROR(0.001) 0 1 2",
            "M 0 1 2",
            "DETECTOR rec[-3] rec[-2]",
            "DETECTOR rec[-2] rec[-1]",
            "OBSERVABLE_INCLUDE(0) rec[-3]",
        ]) + "\n"
        corrupted_cols = [((0,), 1), ((0, 1), 1), ((1,), 0)]  # flipped obs on col 1
        res = cross_check_dem_symptom_sets(corrupted_cols, stim_text, 2, 1)
        self.assertEqual(res["status"], "DISAGREES", res)

    def test_w4_coverage_shift_group_and_pricing(self):
        """W4: Exact 36-element group, A_2 = A_1^T, word lengths 0/1/2, and Table 2 pricing."""
        for cname, total_exp, kern_exp in (("gross", 72, 2), ("two_gross", 144, 4)):
            cov = analyze_code_coverage(cname)
            sg = cov["shift_group"]
            self.assertEqual(sg["total_torus_shifts"], total_exp)
            self.assertEqual(sg["distinct_logical_actions"], 36)
            self.assertEqual(sg["kernel_size"], kern_exp)
            self.assertEqual(sg["a1_oplus_a1T_matches"], total_exp)
            self.assertEqual(sg["mx_mzT_equals_id_matches"], total_exp)
            self.assertEqual(sg["bfs_word_length_histogram"], {"0": 1, "1": 12, "2": 23})
            self.assertEqual(sg["max_word_length"], 2)

        # Check Table 2 pricing helper (zero floats)
        pg = price_lpu_plus_shifts(4, "gross")
        self.assertEqual(pg["total_ticks"], 120 + 4 * 14)
        self.assertEqual(pg["union_bound_rat"], "29/2500000")  # 1e-5 + 4 * 4e-7 = 1.16e-5 = 29/2500000
        pt = price_lpu_plus_shifts(4, "two_gross")
        self.assertEqual(pt["total_ticks"], 216 + 4 * 14)

        jb = john_blue_weight_scaling([
            {"label": "test_row", "logical_weight": 12, "n_edges": 10, "n_vertices": 8, "n_checks": 6, "actual_added_qubits": 24}
        ])
        self.assertEqual(jb["rows"][0]["rule_A_E_plus_V_plus_C"], 24)
        self.assertEqual(jb["rows"][0]["delta_actual_minus_rule_A"], 0)


if __name__ == "__main__":
    unittest.main()
