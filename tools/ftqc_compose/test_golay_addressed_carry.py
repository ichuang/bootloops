from itertools import product
from math import sqrt
import unittest
from .golay_addressed_carry import AddressedCarryConsumer


class AddressedTests(unittest.TestCase):
    def test_every_branch_and_feedback_amplitude(self):
        t=AddressedCarryConsumer(3,1)
        t.ccx((0,1,2),{0,1})
        self.assertEqual(len(t.layers),12)
        for mb in product((0,1),repeat=3):
            bits=dict(zip(["ccz1.m0","ccz1.m1","ccz1.m2"],mb))
            for i in range(3):
                bits[f"ccz1.z{i}"]=mb[(i+1)%3]*mb[(i+2)%3]
            m=sum(v<<i for i,v in enumerate(mb))
            for x in range(8):
                psi=[float(i==x) for i in range(8)]
                for ly in t.layers[3:]:
                    for g,sites,flag in ly:
                        if sites[0]%23:continue
                        if flag is not None and not bits[flag]:continue
                        q=sites[0]//23
                        if g=="H":
                            old=psi;psi=[(old[k&~(1<<q)]+(-1 if (k>>q)&1 else 1)*old[k|(1<<q)])/sqrt(2) for k in range(8)]
                        elif g=="addressed-X":
                            psi=[psi[k^(1<<q)] for k in range(8)]
                        elif g=="addressed-CX":
                            target=sites[1]//23
                            psi=[psi[k^(((k>>q)&1)<<target)] for k in range(8)]
                        else:self.fail(g)
                phase=(-1)**(int(x==7)^int((x^m)==7)^int(m==7))
                for k in range(8):
                    expected=0 if (k&3)!=(x&3) else phase*(-1 if x&k&4 else 1)/sqrt(2)
                    self.assertAlmostEqual(psi[k],expected,places=13)
