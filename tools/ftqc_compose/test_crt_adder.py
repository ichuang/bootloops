import json
import unittest
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb
from pathlib import Path

from ftqc.compat import compare_claims, extract_claim
from .__main__ import canonical, receipt


class CRTAdderTests(unittest.TestCase):
    directory = Path(__file__).parent / "examples"

    def test_archived_and_independent_probability(self):
        spec = json.loads((self.directory/"crt-adder-512.json").read_text())
        report = receipt(spec)
        archived = json.loads((self.directory/"crt-adder-512.receipt.json").read_text())
        self.assertEqual(canonical(receipt(spec, schema_version=1)), canonical(archived))
        self.assertEqual(compare_claims(extract_claim(archived), extract_claim(report))[0], "CLAIM-EQUIVALENT")
        r = report["result"]
        self.assertTrue(r["target_achieved"])
        self.assertEqual((r["rails"], r["deadline"], r["coordinates"]), (17514,189,1175))
        self.assertEqual(r["qubit_ticks"],r["compiled_idles"]+2*r["compiled_cx"])
        self.assertEqual(r["compiled_locations"],r["compiled_idles"]+r["compiled_cx"])
        with localcontext() as ctx:
            ctx.prec = 75
            q = 1 - (1-Decimal("0.0001"))**189
            for n, t in ((5,1),(5,1),(47,5)):
                q = sum(comb(n,k)*q**k*(1-q)**(n-k) for k in range(t+1,n+1))
            physical = Fraction(r["physical_half_diamond_upper"])
            self.assertGreaterEqual(physical,Fraction(q)*17514)
            self.assertLess(physical,Fraction(q)*17514*Fraction(100001,100000))
        self.assertEqual(Fraction(r["uniform_half_diamond_upper"]),
                         physical+Fraction(r["intrinsic_half_diamond_upper"]))
        for d in r["compiled_digits"]:
            self.assertEqual(d["shift"], spec["addend"] % d["modulus"])

    def test_boundaries_and_binding(self):
        spec = dict(kind="crt-adder",width=4,padding_bits=6,addend=1,levels=["five"],p=0,target=1)
        r = receipt(spec)["result"]
        self.assertEqual(Fraction(r["physical_half_diamond_upper"]),0)
        self.assertFalse(receipt(dict(spec,target=r["uniform_half_diamond_upper"]))["result"]["target_achieved"])
        self.assertFalse(receipt(dict(spec,p=1))["result"]["target_achieved"])
        self.assertFalse(receipt(dict(spec,padding_bits=0,target="1e-10"))["result"]["target_achieved"])
        for change in (dict(addend=16),dict(addend=-1),dict(levels=[]),dict(levels=["unknown"]),dict(free_routing=True)):
            with self.assertRaises(ValueError):
                receipt(dict(spec,**change))
