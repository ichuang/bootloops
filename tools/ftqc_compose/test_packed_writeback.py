import json
from fractions import Fraction
from pathlib import Path
import unittest

from ftqc.compat import compare_claims, extract_claim
from .__main__ import canonical,receipt


class JoinedWritebackTests(unittest.TestCase):
    def test_archived_join_and_limiting_case(self):
        directory = Path(__file__).parent/"examples"
        spec = json.loads((directory/"packed-writeback-512.json").read_text())
        evidence = receipt(spec)
        archived = json.loads((directory/"packed-writeback-512.receipt.json").read_text())
        self.assertEqual(canonical(receipt(spec, schema_version=1)), canonical(archived))
        self.assertEqual(compare_claims(extract_claim(archived), extract_claim(evidence))[0], "CLAIM-EQUIVALENT")
        r=evidence["result"]
        self.assertEqual((r["packed_workload_slots"],r["unaddressed_memory_sites"]),(1015,1984))
        self.assertEqual(len(r["cases"]),8)
        self.assertTrue(r["target_achieved"])
        self.assertFalse(r["internal_recovery"])
        for row in r["cases"]:
            self.assertEqual(Fraction(row["upper"]),Fraction(row["active_upper"])+Fraction(row["idle_upper"]))
            self.assertEqual(row["physical_qubits"],2112*23**3)
            self.assertEqual(row["qubit_ticks"],row["depth"]*row["physical_qubits"])
        upper = Fraction(r["upper"])
        self.assertLess(upper,Fraction("6.564e-16"))
        for change in (dict(cuts=[100,38]),dict(omit_suffix=True),dict(golay_levels=0)):
            with self.assertRaises(ValueError):
                receipt(dict(spec,**change))
