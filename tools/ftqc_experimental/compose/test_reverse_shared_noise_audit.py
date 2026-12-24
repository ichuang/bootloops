from fractions import Fraction
import unittest

from .reverse_shared_noise_audit import audit_case, conjugate, sector


class ReverseNoiseAudit(unittest.TestCase):
    def test_walsh_interference(self):
        gates = [("CCZ",0,1,2),("CCZ",0,1,2)]
        for x in range(8):
            for z in range(8):
                self.assertEqual(conjugate((x,z),gates),{(x,z)})
        self.assertEqual(len(conjugate((1,0),gates[:1])),4)

    def test_three_site_classical_repetition(self):
        q = Fraction(1,10)
        self.assertEqual(sector(2,0,q),3*q*q-2*q**3)
        self.assertEqual(sector(2,1,q),1-(1-q)**3)

    def test_full_bank(self):
        expected = (
            Fraction(2049592322310061623,5*10**34),
            Fraction(4148956057713,25*10**33),
        )
        for flag,bound in enumerate(expected):
            row = audit_case(bool(flag))
            self.assertEqual(Fraction(row["full_bank_upper"]),bound)
            self.assertLess(bound,Fraction(1,10**10))
