"""Self-tests and planted-truth controls (P0-P8) for ftqc_distance."""
from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from pathlib import Path

from .lower import triangular_root_bounds
from .receipts import (
    ReceiptError,
    assemble_certificate,
    dump_json_strict,
    load_json_strict,
    verify_certificate,
)
from .replay import replay_referee_dem
from .sectors import check_and_split_css_sectors
from .shard import emit_shard_plan, merge_shard_receipts


def _rep_code_dem(n: int = 3):
    """Minimal CSS repetition-like single-sector DEM with distance n."""
    n_det = n - 1
    n_obs = 1
    cols = []
    for i in range(n):
        ds = []
        if i > 0:
            ds.append(i - 1)
        if i < n - 1:
            ds.append(i)
        cols.append((tuple(ds), 1 if i == 0 else 0))
    return n_det, n_obs, cols


class TestReceiptsAndControls(unittest.TestCase):
    def test_p6_rejects_floats(self):
        td = Path(tempfile.mkdtemp())
        try:
            p = td / "bad.json"
            p.write_text('{"cutoff": 3, "score": 1.5}\n', encoding="utf-8")
            with self.assertRaises(ReceiptError):
                load_json_strict(p)
        finally:
            shutil.rmtree(td)
        # Also directly test assert_no_floats guard (independent of parse_float)
        from .receipts import assert_no_floats
        with self.assertRaises(ReceiptError):
            assert_no_floats({"nested": [1, 2.5]})

    def test_p7_timeout_does_not_raise_lower_bound(self):
        rec = assemble_certificate(
            instance_id="test",
            instance_sha256="aa",
            dem_sha256="bb",
            sector="FULL",
            thresholds=[
                {
                    "instance_sha256": "aa",
                    "dem_sha256": "bb",
                    "sector": "FULL",
                    "engine": "tropidist",
                    "cutoff": 5,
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

    def test_p8_disagreement_refused(self):
        with self.assertRaises(ReceiptError):
            assemble_certificate(
                instance_id="test",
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
        # Also directly test witness-weight <= excluded-cutoff disagreement
        with self.assertRaises(ReceiptError):
            assemble_certificate(
                instance_id="test",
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
                ],
                witnesses=[
                    {
                        "engine": "isd",
                        "weight": 5,
                        "dem_indices": [0, 1, 2, 3, 4],
                        "replay_referee_ok": True,
                        "replay_stim_ok": True,
                    }
                ],
            )

    def test_two_engine_lineage_certification(self):
        rec = assemble_certificate(
            instance_id="rep3",
            instance_sha256="aa",
            dem_sha256="bb",
            sector="FULL",
            thresholds=[
                {
                    "instance_sha256": "aa",
                    "dem_sha256": "bb",
                    "sector": "FULL",
                    "engine": "tropidist",
                    "cutoff": 2,
                    "completed": True,
                    "decision": "excluded",
                },
                {
                    "instance_sha256": "aa",
                    "dem_sha256": "bb",
                    "sector": "FULL",
                    "engine": "qedist",
                    "cutoff": 2,
                    "completed": True,
                    "decision": "excluded",
                },
            ],
            witnesses=[
                {
                    "engine": "isd",
                    "weight": 3,
                    "dem_indices": [0, 1, 2],
                    "replay_referee_ok": True,
                    "replay_stim_ok": True,
                }
            ],
        )
        self.assertTrue(rec["interval"]["exact"])
        self.assertEqual(rec["interval"]["lower_two_engine"], 3)
        self.assertEqual(rec["interval"]["lower_status"], "two_engine_certified")
        ok, msg = verify_certificate(rec, require_two_engine=True)
        self.assertTrue(ok, msg)

        # Single-lineage exclusion must NEVER claim two_engine_certified
        rec_one = assemble_certificate(
            instance_id="rep3",
            instance_sha256="aa",
            dem_sha256="bb",
            sector="FULL",
            thresholds=[
                {
                    "instance_sha256": "aa",
                    "dem_sha256": "bb",
                    "sector": "FULL",
                    "engine": "tropidist",
                    "cutoff": 2,
                    "completed": True,
                    "decision": "excluded",
                },
            ],
            witnesses=[],
        )
        self.assertEqual(rec_one["interval"]["lower_status"], "single_engine")
        self.assertIsNone(rec_one["interval"]["lower_two_engine"])

    def test_p2_sector_lifting_clean_and_corrupted(self):
        # Clean CSS 2-sector example: det 0, obs 0 in X; det 1, obs 1 in Z; plus liftable mixed column.
        cols_clean = [
            ((0,), 1),  # pure X
            ((1,), 2),  # pure Z
            ((0, 1), 3),  # mixed, both projections exist!
        ]
        res = check_and_split_css_sectors(
            2, 2, cols_clean, det_types=["X", "Z"], obs_types=["X", "Z"]
        )
        self.assertTrue(res.valid, res.reason)

        # Corrupted: mixed column whose X projection is NOT present as a pure-X column!
        cols_bad = [
            ((0,), 0),  # pure X (no obs)
            ((1,), 2),  # pure Z
            ((0, 1), 3),  # X proj is ((0,), 1), missing from pure-X!
        ]
        res_bad = check_and_split_css_sectors(
            2, 2, cols_bad, det_types=["X", "Z"], obs_types=["X", "Z"]
        )
        self.assertFalse(res_bad.valid)

        # Explicit non-CSS Y-type coupling flag (P2)
        res_y = check_and_split_css_sectors(
            2, 2, cols_clean,
            provenance=[{}, {}, {"non_css_coupled": True}],
            det_types=["X", "Z"], obs_types=["X", "Z"],
        )
        self.assertFalse(res_y.valid)

    def test_p3_shard_merge_clean_missing_and_tampered(self):
        td = Path(tempfile.mkdtemp())
        try:
            plan_res = emit_shard_plan(
                instance_id="k4",
                instance_sha256="aa",
                dem_sha256="bb",
                sector="Z",
                engine="qedist",
                engine_pin="dd6a78c8",
                cutoff=4,
                num_shards=4,
                frontier_depth=1,
                input_path="in.json",
                results_dir=str(td),
            )
            plan_path = td / "plan.json"
            dump_json_strict(plan_res["plan"], plan_path)
            pid = plan_res["plan"]["plan_id"]
            for sid in range(4):
                rec = {
                    "plan_id": pid,
                    "instance_sha256": "aa",
                    "dem_sha256": "bb",
                    "sector": "Z",
                    "engine": "qedist",
                    "engine_pin": "dd6a78c8",
                    "cutoff": 4,
                    "shard_id": sid,
                    "num_shards": 4,
                    "frontier_depth": 1,
                    "completed": True,
                    "decision": "excluded",
                    "nodes_visited": 100 + sid,
                    "elapsed_ms": 10 + sid,
                }
                dump_json_strict(rec, td / f"shard_{pid}_{sid:04d}_of_0004.json")

            merged = merge_shard_receipts(plan_path, td)
            self.assertEqual(merged["decision"], "excluded")
            self.assertEqual(merged["shard_manifest"]["completed_shards"], 4)

            # Tamper hash on shard 2
            bad_path = td / f"shard_{pid}_0002_of_0004.json"
            bad = load_json_strict(bad_path)
            bad["instance_sha256"] = "DEAD"
            dump_json_strict(bad, bad_path)
            with self.assertRaises(ReceiptError):
                merge_shard_receipts(plan_path, td)

            # Drop shard 2 completely
            bad_path.unlink()
            with self.assertRaises(ReceiptError):
                merge_shard_receipts(plan_path, td)
        finally:
            shutil.rmtree(td)

    def test_p4_replay_rejects_bad_witness(self):
        n_det, n_obs, cols = _rep_code_dem(3)
        ok, msg, _ = replay_referee_dem(cols, n_det, n_obs, [0, 1, 2])
        self.assertTrue(ok, msg)
        ok_bad, _, _ = replay_referee_dem(cols, n_det, n_obs, [0, 1])
        self.assertFalse(ok_bad)
        # Duplicate indices whose XOR still cancels to silent logical flip must be rejected
        cols_dup = list(cols) + [((), 0)]
        ok_dup, _, _ = replay_referee_dem(cols_dup, n_det, n_obs, [0, 1, 2, 3, 3])
        self.assertFalse(ok_dup)

    def test_triangular_root_bounds_exact_partition(self):
        for n in (1, 7, 100, 1001):
            for k in (1, 4, 16, 256):
                covered = []
                for s in range(k):
                    a, b = triangular_root_bounds(n, k, s)
                    self.assertLessEqual(a, b)
                    covered.extend(range(a, b))
                self.assertEqual(covered, list(range(n)))

    def test_verify_tampered_receipt_refused(self):
        rec = assemble_certificate(
            instance_id="t",
            instance_sha256="aa",
            dem_sha256="bb",
            sector="FULL",
            thresholds=[],
            witnesses=[],
        )
        ok, _ = verify_certificate(rec)
        self.assertTrue(ok)
        rec["interval"]["lower_single_engine"] = 99
        ok2, _ = verify_certificate(rec)
        self.assertFalse(ok2)
        # Tampering non-interval metadata must still be caught by receipt_sha256
        rec_meta = assemble_certificate(
            instance_id="t",
            instance_sha256="aa",
            dem_sha256="bb",
            sector="FULL",
            thresholds=[],
            witnesses=[],
        )
        rec_meta["instance_id"] = "tampered"
        ok3, _ = verify_certificate(rec_meta)
        self.assertFalse(ok3)


if __name__ == "__main__":
    unittest.main()
