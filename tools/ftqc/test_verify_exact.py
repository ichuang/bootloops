"""`--mode exact` prints EXACT only after comparing the whole receipt (ftqc_codes, ftqc_magic, ftqc_borrowed_id)."""

import contextlib
import copy
import io
import json
import tempfile
import unittest
from pathlib import Path

from ftqc.verify import verify_receipt
from ftqc_borrowed_id.certify import build_receipt as borrowed_id_receipt
from ftqc_codes.__main__ import main as codes_main
from ftqc_magic.certify import build_receipt as magic_receipt

MAGIC = {"kind": "factory", "catalog": "bk_15_1_3_t", "p_phys": "1/1000"}
BORROWED = {"kind": "borrowed_id", "catalog": "sgj_8_3_2_ccz", "physical_p": "1/1000", "recycle": True}


def codes_receipt(*args):
    import sys
    from unittest import mock

    with tempfile.TemporaryDirectory() as tmp:
        argv = ["certify", "steane", *args, "-o", str(Path(tmp) / "r.json")]
        with mock.patch.object(sys, "argv", ["ftqc_codes", *argv]), contextlib.redirect_stdout(io.StringIO()):
            assert codes_main(argv) == 0
        return json.loads(Path(argv[-1]).read_text())


class ExactMode(unittest.TestCase):
    def exact(self, receipt, spec=None):
        return verify_receipt(receipt, spec_obj_or_path=spec, mode="exact")

    def check(self, receipt, spec, edits):
        good = self.exact(receipt, spec)
        self.assertEqual((good["verified"], good["verdict"]), (True, "EXACT"), good.get("reason"))
        self.assertEqual(verify_receipt(receipt, spec_obj_or_path=spec)["verdict"], "CLAIM-EQUIVALENT")
        for edit in edits:
            bad = copy.deepcopy(receipt)
            edit(bad)
            # The package's own verifier does not read this field, so only the comparison can catch the edit.
            self.assertTrue(verify_receipt(bad, spec_obj_or_path=spec)["verified"])
            rep = self.exact(bad, spec)
            self.assertEqual((rep["verified"], rep["refusal_category"]), (False, "EXACT-MISMATCH"))
            self.assertTrue(rep["diagnostics_diffs"])

    def test_codes(self):
        edits = [
            lambda r: r["tool"].update(version="9.9.9"),
            lambda r: r["evidence"][0].update(combos=123456),
            lambda r: r["bootloops"].update(git_commit="0" * 40),
            lambda r: r.update(note="added"),
        ]
        for args in ((), ("--target", "d=3"), ("--legs", "none"), ("--legs", "A,E,G")):
            with self.subTest(args=args):
                self.check(codes_receipt(*args), None, edits[:1] + edits[2:] if "none" in args else edits)

    def test_codes_with_solver_times_are_refused(self):
        rec = codes_receipt()
        for legs in ("A,B", "A,C"):
            rec["tool"]["argv"] = ["certify", "steane", "--legs", legs]
            rep = self.exact(rec)
            self.assertFalse(rep["verified"])
            self.assertIn("solver times", rep["reason"])

    def test_codes_with_an_unusable_command_are_refused(self):
        rec = codes_receipt()
        for tool in (None, [], {}, {"argv": ["certify"]}, {"argv": ["certify", "--help"]}, {"argv": [1]},
                     {"argv": ["certify", "x", "--legs", "Q"]}, {"argv": ["certify", "x", "--target", "z=1"]}):
            with self.subTest(tool=tool):
                self.assertFalse(self.exact({**rec, "tool": tool})["verified"])

    def test_magic(self):
        edits = [lambda r: r.update(details={"forged": 1}), lambda r: r.update(note="added")]
        for external in (False, True):
            with self.subTest(external=external):
                self.check(magic_receipt(MAGIC, crosscheck_external=external), MAGIC, edits)

    def test_borrowed_id(self):
        for statevector in (False, True):
            with self.subTest(statevector=statevector):
                self.check(borrowed_id_receipt(BORROWED, crosscheck_statevector=statevector), BORROWED,
                           [lambda r: r.update(note="added")])

    def test_another_source_version_is_not_exact(self):
        for build, spec in ((magic_receipt, MAGIC), (borrowed_id_receipt, BORROWED)):
            rec = {**build(spec), "source_sha256": "0" * 64}
            self.assertFalse(self.exact(rec, spec)["verified"])
            self.assertTrue(verify_receipt(rec, spec_obj_or_path=spec)["verified"])


if __name__ == "__main__":
    unittest.main()
