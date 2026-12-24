"""Unit tests for hgp_spec, circuit_diff, and hgp_circuit_profiles (zero-float hygiene)."""

from __future__ import annotations

import ast
import importlib.util
from pathlib import Path
import unittest

from ftqc_cards.uhr.circuit_diff import (
    diff_circuit_reports,
    diff_topology_vs_table6,
    summarize_stim_circuit_text,
)
from ftqc_cards.uhr.hgp_spec import HgpSpecError, load_hgp_extractor_spec


class TestHgp10ToolsStdlib(unittest.TestCase):
    def test_zero_float_and_div_hygiene(self) -> None:
        pkg = Path(__file__).resolve().parent.parent
        for fn in ("hgp_spec.py", "circuit_diff.py"):
            src = (pkg / fn).read_text(encoding="utf-8")
            tree = ast.parse(src, filename=fn)
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                    self.fail(f"{fn}:{getattr(node, "lineno", 0)} float/complex literal forbidden")
                if isinstance(node, ast.Div):
                    self.fail(f"{fn}:{getattr(node, "lineno", 0)} ast.Div forbidden")

    def test_circuit_diff_catches_dropped_cz(self) -> None:
        a = "RX 2\nTICK\nCZ 2 0 2 1\nDEPOLARIZE2(0.001) 2 0 2 1\nDEPOLARIZE1(0.0001) 3\nTICK\nMX 2\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]\n"
        b = "RX 2\nTICK\nCZ 2 1\nDEPOLARIZE2(0.001) 2 1\nDEPOLARIZE1(0.0001) 3\nTICK\nMX 2\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]\n"
        ra = summarize_stim_circuit_text(a, role_ranges={"data": (0, 2), "anc": (2, 4)})
        rb = summarize_stim_circuit_text(b, role_ranges={"data": (0, 2), "anc": (2, 4)})
        d = diff_circuit_reports(ra, rb, label_a="clean", label_b="drop_cz")
        self.assertFalse(d["identical"])
        self.assertEqual(d["deltas_b_minus_a"]["cz_gates"], -1)
        self.assertTrue(diff_circuit_reports(ra, ra)["identical"])

    def test_table6_diff_exact_and_mismatch(self) -> None:
        t6 = {4: 402, 5: 89, 6: 1414}
        self.assertTrue(diff_topology_vs_table6(t6, 1905, t6, 1905)["identical"])
        bad = diff_topology_vs_table6({4: 402, 5: 89, 6: 1418}, 1909, t6, 1905)
        self.assertFalse(bad["identical"])
        self.assertEqual(bad["n_tot_delta"], 4)
        self.assertEqual(bad["degree_deltas"]["6"], 4)

    def test_hgp_spec_rejects_floats(self) -> None:
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "bad.json"
            p.write_text(chr(123)+chr(34)+chr(110)+chr(34)+chr(58)+chr(32)+chr(49)+chr(46)+chr(53)+chr(125)+chr(10), encoding="utf-8")
            with self.assertRaises(HgpSpecError):
                load_hgp_extractor_spec(p)


if __name__ == "__main__":
    unittest.main()
