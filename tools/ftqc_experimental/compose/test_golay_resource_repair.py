from fractions import Fraction
from itertools import product
import unittest

from .golay_carry_repair import basis, site
from .golay_resource_repair import ResourceCircuit


def cubic(bits):
    return bits[0] & bits[1] & bits[2]


class ResourceTests(unittest.TestCase):
    def test_all_injection_phases_and_measurement_outcomes(self):
        for x in product(range(2),repeat=3):
            for m in product(range(2),repeat=3):
                phase = cubic([a^b for a,b in zip(x,m)])
                for i in range(3):
                    j,k = [a for a in range(3) if a!=i]
                    phase ^= m[i] & x[j] & x[k]
                    phase ^= x[i] & m[j] & m[k]
                self.assertEqual(phase, cubic(x)^cubic(m))

    def test_observable_moves_from_source_to_measured_column(self):
        t=ResourceCircuit(4)
        t.ccx((0,1,2),{0,1})
        w=t.witness
        p = 1 << w["physical_z_pivot"]
        injected=False
        for layer in t.layers[w["tick_one_based"]:]:
            for gate,qs,condition in layer:
                if gate=="CX" and p >> qs[1] & 1:
                    p ^= 1 << qs[0]
                if gate=="H":
                    self.assertFalse(p >> qs[0] & 1)
                if gate=="MZ":
                    injected=True
            if injected:
                break
        support=basis()[1]
        self.assertTrue(injected)
        self.assertEqual(p,sum((1 << site(block,j)) for block in (w["block"],w["source_block"]) for j in support))
        self.assertTrue(all(q//23!=3 for layer in t.layers for g,qs,c in layer for q in qs))
        self.assertEqual(len(t.classical_records),3)
        self.assertEqual((16*Fraction(1,10000)/15)/2,Fraction(1,18750))


if __name__=="__main__":
    unittest.main()
