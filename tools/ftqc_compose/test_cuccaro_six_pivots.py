"""Independent signed-generator replay of the physical six-pivot converter."""

import unittest
from fractions import Fraction

from .cuccaro_gauge import six_pivots
from .cuccaro_role_bounds import repetition_error
from .cuccaro_six_pivots import (geometry,pivot,check_cosets,memory_witness,toffoli_layer,
                                PATCH_X,PATCH_Z)


def signed_native(x,z,phase,tape):
    for op,q,*args in tape:
        xx=x>>q&1
        zz=z>>q&1
        if op=="H":
            phase+=2*xx*zz
            x^=(xx^zz)<<q
            z^=(xx^zz)<<q
        elif op in ("S","SDG"):
            phase+=xx*(1 if op=="S" else -1)
            z^=xx<<q
        else:
            r,=args
            x^=xx<<r
            z^=(z>>r&1)<<q
    return x,z,phase%4


def signed_ideal(x,z,phase,products):
    for a,b in products:
        if ((a&z).bit_count()+(b&x).bit_count())%2:
            # For Q anticommuting with A=Z^b X^a, conjugation by (I+A)/sqrt2
            # gives AQ exactly, including its phase.
            phase+=2*((a&b).bit_count()+(b&x).bit_count())
            x^=a
            z^=b
    return x,z,phase%4


class SixPivotsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.slots,cls.live=geometry()
        cls.tape=[]
        cls.products=[]
        for row in six_pivots():
            u,v=({j-1 for j in row[k]} for k in ("u","v"))
            piece,_=pivot(cls.slots,cls.live,u,v)
            cls.tape.extend(piece)
            cls.products.append(tuple(sum(1<<q for j,block in enumerate(cls.slots[2]) if j in which
                                          for i,q in enumerate(block) if support>>i&1)
                                      for which,support in ((u,PATCH_X),(v,PATCH_Z))))
        cls.flat=[op for tick in cls.tape for op in tick]

    def test_all_1350_physical_generators(self):
        for q in self.live:
            for x,z in ((1<<q,0),(0,1<<q)):
                self.assertEqual(signed_native(x,z,0,self.flat),signed_ideal(x,z,0,self.products))

    def test_root_phase_mutation(self):
        # Changing a central phase reverses one coherent gauge projection.
        changed=list(self.flat)
        # Every pivot center is the SDG or S on that particular root. Replacing
        # any one nontrivial phase gate changes the Clifford map.
        j=next(j for j,op in enumerate(changed) if op[0] in ("S","SDG"))
        op,q=changed[j]
        changed[j]=("SDG" if op=="S" else "S",q)
        self.assertTrue(any(signed_native(x,z,0,changed)!=signed_ideal(x,z,0,self.products)
                            for wire in sorted(self.live)
                            for x,z in ((1<<wire,0),(0,1<<wire))))

    def test_noisy_idle_string_posterior(self):
        full=toffoli_layer(0)+self.tape+toffoli_layer(1)
        witness=memory_witness(self.slots,full)
        r=Fraction(witness["site_odd_error_lower"])
        e=Fraction(witness["half_diamond_lower"])
        self.assertLessEqual(e,repetition_error(9,r))
        self.assertGreater(e,Fraction(87327,10**9))

    def test_corrupt_gauge(self):
        pivots=six_pivots()
        pivots[0]={**pivots[0],"v":pivots[0]["u"]}
        with self.assertRaisesRegex(ValueError,"stabilizer signs"):
            check_cosets(pivots)


if __name__=="__main__":
    unittest.main()
