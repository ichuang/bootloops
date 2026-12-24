from fractions import Fraction
import unittest

from .concatenated_idle import shift_memory


class ShiftMemoryTests(unittest.TestCase):
    def test_interval_and_outer_rates(self):
        for depth in (31,50):
            row = shift_memory(1014,depth,"1e-4")
            self.assertTrue(row["target_achieved"])
            self.assertEqual(row["physical_locations"], depth * row["physical_qubits"])
            self.assertEqual(row["outer_code"]["capacity"] >= 1014, True)
            q = 1 - (1-Fraction(1,10000))**depth
            for candidate in row["candidates"]:
                upper = Fraction(candidate["outer_site_upper"])
                self.assertGreaterEqual(upper,q)
                q = 1-(1-upper)**4 * (1+4*upper)
            self.assertEqual(row["inner_levels"], int(depth==50))
            self.assertEqual(row["outer_code"]["physical_qubits"] * 5**row["inner_levels"],
                             row["physical_qubits"])

    def test_endpoints(self):
        self.assertEqual(Fraction(shift_memory(40,0,"1e-4")["upper"]),0)
        self.assertEqual(Fraction(shift_memory(40,2,1)["upper"]),1)
        self.assertEqual(shift_memory(0,7,1)["physical_qubits"],0)
