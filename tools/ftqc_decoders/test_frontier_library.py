"""Planted same-process native parity and PBP3 proposer controls."""

from fractions import Fraction as F
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from unittest import TestCase, mock, skipUnless

from .frontier_decode import Decoder
from .frontier_library import FrontierLibrary
from .frontier_sectors import _aggregate
from .test_px1_two_pass import A, B, card, linked, mask


GFI_LIBRARY = os.getenv("GFI_LIBRARY")
PBP3_LIBRARY = os.getenv("PBP3_LIBRARY")


@skipUnless(GFI_LIBRARY, "requires the opt-in Frontier library")
class FrontierLibraryTests(TestCase):
    def test_complete_decoder_and_witness_match_standalone(self):
        required = ("GFI_WITNESS", "GFI_BP", "GFI_TRANSFER")
        if any(not os.getenv(name) for name in required):
            self.skipTest("requires the matching standalone Frontier kernels")
        model = linked(label=1)
        columns = [(mask(ds), label, F(p)) for p, ds, label in model["mechanisms"]]
        backend = FrontierLibrary(GFI_LIBRARY)
        cli = Decoder(columns, 6, 1, binary=os.environ["GFI_WITNESS"],
                      bp_binary=os.environ["GFI_BP"], transfer_binary=os.environ["GFI_TRANSFER"])
        embedded = Decoder(columns, 6, 1, binary=backend.sweep, bp_binary=backend.bp,
                           transfer_binary=backend.transfer)
        cli._prepare()
        sector = cli.linked["sectors"][cli.models[0][0]]
        weights = [1] * len(_aggregate(sector, cli.linked["priors"]))
        evidence = {"weights": weights}
        for syndrome in (0, mask(A), mask(B), mask(A+B)):
            expected = cli.decode(syndrome, "fr_guided", evidence=evidence)
            with mock.patch("ftqc_decoders.frontier_native.subprocess.run", side_effect=AssertionError):
                actual = embedded.decode(syndrome, "fr_guided", evidence=evidence)
            self.assertEqual(actual, expected)
            self.assertIsNotNone(actual["evidence"]["witness"])

    @skipUnless(PBP3_LIBRARY, "requires the opt-in PBP3 library")
    def test_pbp3_frontier_and_strict_stock_fallback(self):
        with tempfile.TemporaryDirectory(prefix="pbp3-frontier-") as directory:
            model = Path(directory) / "model.json"
            trace = Path(directory) / "trace.jsonl"
            env = {k: v for k, v in os.environ.items() if not k.startswith("UHR_")}
            env.update(UHR_PBP3_TIER3="1", UHR_PBP3_FRONTIER_MAX_DETS="6",
                       UHR_PBP3_TRACE_PATH=str(trace))
            command = [sys.executable, "-m", "ftqc_decoders.pbp3_frontier", str(model),
                       "--decoder-library", PBP3_LIBRARY, "--frontier-library", GFI_LIBRARY]
            model.write_text(json.dumps(linked(label=1)))
            data = f"0\n{mask(B):x}\n"
            proc = subprocess.run(command, env=env, input=data, text=True, capture_output=True, timeout=30)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(len(proc.stdout.splitlines()), 2)
            quiet, disagreement = map(json.loads, trace.read_text().splitlines())
            self.assertEqual(quiet["tier3"], 0)
            self.assertEqual((disagreement["stock_hex"], disagreement["two_pass_hex"]), ("0", "1"))
            self.assertEqual(disagreement["tier3"], 1)
            self.assertIsNotNone(disagreement["frontier_target_groups"])
            self.assertIsNone(disagreement["bposd_hex"])
            self.assertIsNone(disagreement["telescope_hex"])
            model.write_text(json.dumps(card([["0.1", A, 1], ["0.1", B, 1]], width=1)))
            strict = subprocess.run(command, env=env, input=data, text=True, capture_output=True, timeout=30)
            self.assertEqual(strict.returncode, 3)
            self.assertEqual(strict.stdout, "")
            self.assertIn("PBP3_SECTOR_UNSUPPORTED", strict.stderr)
            fallback = subprocess.run(command + ["--stock-on-unsupported-sector"], env=env, input=data,
                                      text=True, capture_output=True, timeout=30)
            self.assertEqual(fallback.returncode, 0, fallback.stderr)
            self.assertEqual(fallback.stdout.splitlines(), ["0", "1"])
            self.assertIn("using stock PX1", fallback.stderr)
