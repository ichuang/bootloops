import json
import unittest
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

from ftqc_gadgets.carry_rails import rails_result
from .__main__ import receipt


class ComparisonTest(unittest.TestCase):
    def test_held_live_width_and_census(self):
        path = Path(__file__).parent / "examples" / "carry-comparison-line-512.json"
        study = receipt(json.loads(path.read_text()))["result"]
        self.assertEqual(study["spectators"], 512+510-5)
        self.assertFalse(study["whole_adder_certified"])
        for design in study["designs"].values():
            self.assertTrue(design["all_pairs_pass"])
            self.assertEqual(len(design["cases"]), 4)
            self.assertEqual(design["worst"]["constants"], [1,1])
        row = study["designs"]["rails"]["worst"]
        self.assertEqual(row["qubit_ticks"], (32+1017)*625*102)
        self.assertEqual(row["physical_locations"], 66311250)
        self.assertLess(Fraction(row["upper"]), Fraction("1.12e-14"))
        alone = rails_result(dict(kind="carry-rails", constants=[1,1], levels=4, p="1e-4", target="1e-10"))
        self.assertEqual(row["physical_locations"]-alone["physical_locations"], 1017*625*102)
        self.assertGreater(Fraction(row["upper"]), 32*Fraction(alone["upper"]))

    def test_packed_idle_and_square_geometry(self):
        path = Path(__file__).parent / "examples" / "carry-comparison-512.json"
        result = receipt(json.loads(path.read_text()))["result"]
        plain = result["designs"]["rails"]["cases"]
        packed = result["designs"]["rails_packed_idle"]
        self.assertEqual({case["depth"] for case in plain}, {6})
        self.assertEqual({case["physical_qubits"] for case in plain}, {1049*125})
        self.assertTrue(packed["all_pairs_pass"])
        memory = packed["memory_by_depth"]["6"]
        self.assertTrue(memory["target_achieved"])
        self.assertGreaterEqual(sum(g["k"]*g["count"] for g in memory["block_groups"]), 1017)
        for case in packed["cases"]:
            self.assertEqual(case["physical_qubits"], 32*125 + memory["physical_qubits"])
            self.assertEqual(case["qubit_ticks"], 6*case["physical_qubits"])
            self.assertEqual(Fraction(case["upper"]),
                             Fraction(case["memory_upper"]) + Fraction(case["active_upper"]))
        # Independent positive-term binomial recurrence, with independent decimal
        # arithmetic. Use it to check containment and quantify upward rounding.
        for digits in (70, 140):
            with localcontext() as ctx:
                ctx.prec = digits
                q = 1 - (1 - Decimal(1)/10000)**6
                def tail(n, t, rate):
                    mass = (1-rate)**n
                    total = Decimal(0)
                    for weight in range(1,n+1):
                        mass *= (n-weight+1)*rate/(weight*(1-rate))
                        if weight > t:
                            total += mass
                    return total
                active = q
                for _ in range(3):
                    active = tail(5,1,active)
                exact = 32*active + sum(g["count"]*tail(g["n"],g["radius"],q)
                                        for g in memory["block_groups"])
                fraction = Fraction(packed["worst"]["upper"])
                claimed = Decimal(fraction.numerator)/fraction.denominator
                self.assertGreaterEqual(claimed,exact)
                self.assertLess(claimed-exact, exact*Decimal("1e-17"))
