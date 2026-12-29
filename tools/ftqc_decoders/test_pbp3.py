"""Planted PBP3 controls through the normal sparse-card decoder protocol."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from .test_px1_two_pass import A, B, LABEL, STOCK, TWO, card, linked, mask


RESEARCH = "pbp3_research"


class Pbp3Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory(prefix="pbp3-")
        cls.addClassCleanup(tmp.cleanup)
        cls.path = Path(tmp.name)
        supplied = os.environ.get("PBP3_BINARY")
        if supplied:
            cls.binary = Path(supplied).resolve(strict=True)
        else:
            cls.binary = cls.path / "decoder"
            source = Path(__file__).resolve().parent / "accel" / "hybrid_card_decoder.cpp"
            subprocess.run(["g++", "-O2", "-ffp-contract=off", "-std=c++17", "-pthread",
                            str(source), "-o", str(cls.binary)], check=True)

    def invoke(self, model, syndromes, preset=RESEARCH, **kwargs):
        model_path = self.path / "model.json"
        trace_path = self.path / "trace.jsonl"
        trace_path.unlink(missing_ok=True)
        model_path.write_text(json.dumps(model, sort_keys=True))
        env = {k: v for k, v in os.environ.items() if not k.startswith("UHR_")}
        env["UHR_TELE_PRESET"] = preset
        env["UHR_PBP3_TRACE_PATH"] = str(trace_path)
        env.update({f"UHR_PBP3_{k}": str(v) for k, v in kwargs.items()})
        raw = subprocess.run([str(self.binary), str(model_path)], env=env, capture_output=True,
                             text=True, input="".join(f"{s:x}\n" for s in syndromes), timeout=30)
        rows = [json.loads(line) for line in trace_path.read_text().splitlines()] if trace_path.exists() else []
        return raw, rows

    def decode(self, model, syndromes, preset=RESEARCH, **kwargs):
        proc, rows = self.invoke(model, syndromes, preset, **kwargs)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        answers = [int(x, 16) for x in proc.stdout.splitlines()]
        self.assertEqual(len(answers), len(syndromes))
        if preset == RESEARCH:
            self.assertEqual([x["shot"] for x in rows], list(range(1, len(syndromes) + 1)))
            self.assertEqual([int(x["prediction_hex"], 16) for x in rows], answers)
        return answers, rows

    def verify_joint(self, model, syndrome, label, ids):
        self.assertEqual(ids, sorted(set(ids)))
        checks = 0
        obs = 0
        for i in ids:
            _, detectors, value = model["mechanisms"][i]
            checks ^= mask(detectors)
            obs ^= value
        self.assertEqual((checks, obs), (syndrome, label))

    def test_tiers_off_match_stock(self):
        # Controls P1 and the feature-only O2 path, including invalid syndromes.
        model = linked(label=LABEL | (1 << 267))
        shots = list(range(64))
        stock, _ = self.decode(model, shots, STOCK)
        pred, rows = self.decode(model, shots, TIER1=0, TIER3=0, COST="off")
        self.assertEqual(pred, stock)
        self.assertTrue(all(not r["tier1"] and not r["tier2"] and not r["tier3"] for r in rows))
        # A deferred wide mask has the same truncated stock answer even when
        # PBP3 keeps the complete mask for its conditioned sector.
        _, enabled = self.decode(model, [mask(A+B)])
        self.assertEqual(int(enabled[0]["stock_hex"], 16), stock[-1])

    def test_disabled_tier1_uses_stock_loader_and_needs_no_css_split(self):
        model = dict(num_detectors=1, num_observables=1, mechanisms=[["0.1", "3"]])
        pred, rows = self.decode(model, [0, 1], TIER1=0)
        self.assertEqual(pred, [0, 1])
        self.assertTrue(all(r["stock_target_groups"] is None and not r["tier1"] for r in rows))

    def test_unconditional_two_pass_parity_and_graph_reuse(self):
        # Distinct target supports let the cache update weights and complements
        # in place as helper parity alternates.
        model = card([["0.1", A, LABEL], ["0.125", [0], 0], ["0.1", B, 0],
                      ["0.25", [0] + B, 0]])
        x, y = mask(A), mask(B)
        shots = [0, y, x ^ 1, x ^ y, x, 1 ^ y, 0, y]
        for order in (shots, list(reversed(shots))):
            first, _ = self.decode(model, order, TWO)
            cached, rows = self.decode(model, order, TIER3=0, COST="off")
            self.assertEqual(cached, first)
            self.assertEqual(cached, [int(r["two_pass_hex"], 16) for r in rows])
            self.assertFalse(rows[0]["reused_graph"])
            self.assertTrue(all(r["reused_graph"] for r in rows[1:]))

    def test_joint_cost_keeps_planted_repair_and_rejects_regression(self):
        helper_syndrome = mask(B)
        for p, expected in (("0.25", LABEL), ("0.125", 0)):
            model = linked()
            model["mechanisms"][1][0] = p
            model["mechanisms"][2][0] = p
            pred, rows = self.decode(model, [helper_syndrome], COST="joint", TIER3=0)
            self.assertEqual(pred, [expected])
            row = rows[0]
            self.assertEqual(int(row["stock_hex"], 16), 0)
            self.assertEqual(int(row["two_pass_hex"], 16), LABEL)
            self.assertEqual(row["tier2"], 1)
            for name in ("stock", "two_pass"):
                self.verify_joint(model, helper_syndrome, int(row[f"{name}_hex"], 16),
                                  row[f"{name}_joint_mechs"])
            self.assertEqual(row["stock_joint_cost"] > row["two_pass_joint_cost"],
                             expected == LABEL)

    def test_helper_correction_is_checked_before_conditioning(self):
        # Structurally the helper has a pure lift. Its probability is zero, so
        # the requested helper syndrome cannot be corrected.
        model = card([["0.125", A, LABEL], [0, B, 0]])
        shots = [mask(B), mask(A + B)]
        stock, _ = self.decode(model, shots, STOCK)
        pred, rows = self.decode(model, shots, COST="joint", TIER3=1)
        self.assertEqual(pred, stock)
        self.assertTrue(all(r["tier1"] and not r["helper_valid"] and not r["tier2"] for r in rows))
        self.assertTrue(all(r["helper_groups"] is None and r["two_pass_hex"] is None for r in rows))

    def test_helper_leg_cap_returns_stock(self):
        model = card([["0.125", A, LABEL], ["0.125", B, 0]])
        # The helper has an active triple and no correction for a single bit.
        # Its one BP leg exhausts the cap before OSD or the window can run.
        shots = [mask([B[0]]), mask(A + B)]
        stock, _ = self.decode(model, shots, STOCK)
        pred, rows = self.decode(model, shots, HELPER_LEGS=1)
        self.assertEqual(pred[0], stock[0])
        self.assertEqual((rows[0]["tier1"], rows[0]["helper_capped"], rows[0]["helper_valid"]), (1, 1, 0))
        self.assertEqual((rows[1]["helper_capped"], rows[1]["helper_valid"]), (0, 1))

    def test_easy_rule_and_tier3_activity_on_a_planted_disagreement(self):
        model = linked()
        y = mask(B)
        pred, rows = self.decode(model, [y], EASY_LEGS=0, EASY_CLASSES=0)
        self.assertEqual(pred, [0])
        self.assertEqual(rows[0]["easy"], 1)
        self.assertEqual(rows[0]["tier1"], 0)
        _, rows = self.decode(model, [y], TIER3=1, COST="target", COST_MARGIN=100000000)
        row = rows[0]
        self.assertEqual((row["tier1"], row["tier2"], row["tier3"]), (1, 1, 1))
        self.assertIsNotNone(row["bposd_hex"])
        self.assertIsNotNone(row["telescope_hex"])

    def test_default_tier3_arbitrates_the_verified_wide_label_pool(self):
        model = linked()
        pred, rows = self.decode(model, [mask(B)])
        row = rows[0]
        self.assertEqual((row["easy"], row["tier1"], row["tier2"], row["tier3"]), (0, 1, 0, 1))
        self.assertEqual(row["helper_capped"], 0)
        ordered = ("stock", "two_pass", "bposd", "telescope")
        self.assertTrue(all(row[f"{name}_target_cost"] is not None for name in ordered))
        winner = min(ordered, key=lambda name: row[f"{name}_target_cost"])
        self.assertEqual(pred, [int(row[f"{winner}_hex"], 16)])

    def test_default_small_model_requires_frontier_and_zero_limit_overrides_it(self):
        model = linked(label=1)
        strict, rows = self.invoke(model, [mask(B)])
        self.assertEqual((strict.returncode, strict.stdout, rows), (1, "", []))
        self.assertIn("PBP3_FRONTIER_UNAVAILABLE", strict.stderr)
        _, rows = self.decode(model, [mask(B)], FRONTIER_MAX_DETS=0)
        self.assertEqual((rows[0]["tier2"], rows[0]["tier3"]), (0, 1))
        self.assertIsNotNone(rows[0]["bposd_hex"])
        self.assertIsNotNone(rows[0]["telescope_hex"])

    def test_refuses_incompatible_models_before_reading_shots(self):
        model = card([["0.1", A, LABEL], ["0.1", B, 1]])
        proc, rows = self.invoke(model, [0])
        self.assertEqual(proc.returncode, 1)
        self.assertIn("ERROR: PBP3_SECTOR_UNSUPPORTED: ", proc.stderr)
        self.assertEqual((proc.stdout, rows), ("", []))


if __name__ == "__main__":
    unittest.main()
