import json
import unittest
from fractions import Fraction
from pathlib import Path

from ftqc.compat import compare_claims, extract_claim
from .__main__ import canonical, receipt


class PackedFetchTests(unittest.TestCase):
    def test_joint_workload(self):
        directory = Path(__file__).parent / "examples"
        spec = json.loads((directory/"packed-fetch-512.json").read_text())
        evidence = receipt(spec)
        archived = json.loads((directory/"packed-fetch-512.receipt.json").read_text())
        self.assertEqual(canonical(receipt(spec, schema_version=1)), canonical(archived))
        self.assertEqual(compare_claims(extract_claim(archived), extract_claim(evidence))[0], "CLAIM-EQUIVALENT")
        result = evidence["result"]
        self.assertEqual(result["packed_workload_slots"] + 7, 1022)
        self.assertEqual(result["unaddressed_memory_sites"], 1984)
        self.assertEqual(len(result["cases"]), 8)
        self.assertEqual(result["max_physical_qubits"],2112*23**3)
        self.assertTrue(result["target_achieved"])
        self.assertFalse(result["full_adder_certified"])
        for row in result["cases"]:
            self.assertEqual(Fraction(row["upper"]), Fraction(row["active_upper"]) + Fraction(row["idle_upper"]))
            self.assertEqual(row["qubit_ticks"], row["physical_qubits"]*row["depth"])
        with self.assertRaises(ValueError):
            receipt(dict(spec, free_memory=True))
