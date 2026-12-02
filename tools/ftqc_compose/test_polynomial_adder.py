import json
import unittest
from fractions import Fraction
from pathlib import Path
from ftqc.compat import compare_claims, extract_claim
from .__main__ import canonical, receipt


class PolynomialAdderTests(unittest.TestCase):
    def test_archived_channel_and_costs(self):
        root = Path(__file__).parent/"examples"
        spec = json.loads((root/"polynomial-adder-512.json").read_text())
        evidence = receipt(spec)
        archived = json.loads((root/"polynomial-adder-512.receipt.json").read_text())
        self.assertEqual(canonical(receipt(spec, schema_version=1)), canonical(archived))
        self.assertEqual(compare_claims(extract_claim(archived), extract_claim(evidence))[0], "CLAIM-EQUIVALENT")
        r = evidence["result"]
        self.assertEqual((r["physical_qubits"],r["deadline"],r["qubit_ticks"]),(264034,135,35644590))
        self.assertTrue(r["target_achieved"])
        self.assertEqual(len(r["digits"]),70)
        self.assertEqual(sum(d["qubits"] for d in r["digits"]),r["physical_qubits"])
        self.assertEqual(sum(d["compiled_locations"] for d in r["digits"]),r["compiled_locations"])
        self.assertEqual(r["compiled_idles"]+2*r["compiled_cx"],r["qubit_ticks"])
        self.assertEqual(sum(Fraction(d["fault"]["upper"]) for d in r["digits"]),Fraction(r["physical_upper"]))
        self.assertEqual(Fraction(r["intrinsic_upper"])+Fraction(r["physical_upper"]),Fraction(r["uniform_half_diamond_upper"]))
        for d in r["digits"]:
            prime=d["code"]["p"]
            self.assertEqual((-d["shift"]*d["code"]["r"])%prime,spec["addend"]%prime)
        self.assertFalse(receipt(dict(spec,target=r["uniform_half_diamond_upper"]))["result"]["target_achieved"])

    def test_public_words_and_corruption(self):
        spec=dict(kind="polynomial-adder",width=4,padding_bits=6,first_prime=3,
                  parity_ceiling="0.001",addend=1,p=0,target=1)
        costs=set()
        for a in range(16):
            r=receipt(dict(spec,addend=a))["result"]
            costs.add((r["physical_qubits"],r["deadline"],r["physical_upper"]))
        self.assertEqual(len(costs),1)
        for bad in (dict(addend=16),dict(first_prime=0),dict(assume_perfect=False)):
            with self.assertRaises(ValueError):
                receipt(dict(spec,**bad))
