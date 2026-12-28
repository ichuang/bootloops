"""Frontier command contract, including refusal before any output is written."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from .cli import main


class FrontierCommand(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.source = Path(folder.name) / "case.json"
        self.output = self.source.with_name("result.json")
        self.case = dict(columns=[[1, 1, "1/4"], [1, 0, "1/8"]],
                         detector_count=1, observable_count=1, syndrome=1)

    def invoke(self):
        err, out = StringIO(), StringIO()
        with redirect_stderr(err), redirect_stdout(out):
            status = main(["frontier", str(self.source), "--arm", "fr_exact",
                           "--output", str(self.output)])
        self.assertEqual(out.getvalue(), "")
        return status, err.getvalue()

    def test_exact_joint_masses(self):
        self.source.write_text(json.dumps(self.case))
        self.assertEqual(self.invoke(), (0, ""))
        self.assertEqual(json.loads(self.output.read_text())["totals"],
                         {"0": "3/32", "1": "7/32"})

    def test_refuse_missing_input(self):
        self.assertEqual(self.invoke()[0], 2)
        self.assertFalse(self.output.exists())

    def test_refuse_invalid_priors_and_unrelated_float(self):
        for token in ('"1/0"', 'true', '0.25', 'NaN', 'Infinity'):
            with self.subTest(token=token):
                self.source.write_text(json.dumps(self.case).replace('"1/4"', token))
                status, err = self.invoke()
                self.assertEqual(status, 2)
                self.assertTrue(err)
                self.assertFalse(self.output.exists())
        for token in ("0.25", "NaN"):
            self.source.write_text('{"extra":' + token + ',' + json.dumps(self.case)[1:])
            status, err = self.invoke()
            self.assertEqual(status, 2)
            self.assertIn("FLOAT-INPUT-REFUSED", err)
            self.assertFalse(self.output.exists())
