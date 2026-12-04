import itertools
import unittest
from fractions import Fraction

from ftqc_codes.codes import rotated_surface
from .grid_carry_repair import GridTape, encoding_rows, idle_floor
from .surface_universal import path_ccz


class OrdinaryPatchTests(unittest.TestCase):
    def test_encoded_zero_basis_and_phase(self):
        patch = rotated_surface(3)
        rows = encoding_rows()
        masks = {0}
        for pivot, row in rows:
            self.assertEqual(sum((mask >> pivot) & 1 for _,mask in rows), 1)
            masks |= {u ^ row for u in masks}
        expect = {0}
        for row in patch.hx:
            expect |= {u ^ row for u in expect}
        self.assertEqual(masks, expect)
        self.assertEqual(len(masks),16)
        self.assertTrue(all((u & 448).bit_count()%2==0 for u in masks))
        self.assertFalse(any((u & z).bit_count()%2 for u in masks for z in patch.hz))

    def test_every_physical_readout_is_a_logical_x_bra(self):
        words = {0}
        for _,row in encoding_rows():
            words |= {u^row for u in words}
        for m in range(512):
            def amplitude(b):
                return sum((-1)**((m & (u ^ (73 if b else 0))).bit_count()) for u in words)
            a,b=amplitude(0),amplitude(1)
            self.assertIn(a,(0,16))
            self.assertEqual(b,a*(-1)**((m&73).bit_count()))

    def test_routing_permutation_restores_bus(self):
        tape=GridTape(3, keep=True)
        a,b=tape.patch(0)[5],tape.patch(2)[1]
        tape.route_cx(a,b)
        self.assertFalse(any(i in tape.patch(1) for i in tape.first))
        # Exact binary linear map, including dirty spectator/bus sites.
        values=[1<<i for i in range(tape.sites)]
        original=values.copy()
        for row in tape.rows:
            for name,(u,v),_ in row:
                self.assertEqual(name,"CX")
                values[v] ^= values[u]
        original[b] ^= original[a]
        self.assertEqual(values,original)
        with self.assertRaisesRegex(ValueError,"nonadjacent"):
            tape.tick([("CX",(a,b),None)])

    def test_polarized_fault_pair_and_exact_cut(self):
        p=Fraction(1,10000)
        weights=[Fraction(1),Fraction(0),Fraction(0),Fraction(0)]
        for n in range(1,19):
            weights=[sum(w*((1-p) if i==j else p/3) for i,w in enumerate(weights)) for j in range(4)]
            lower=0
            for bits in itertools.product((0,1), repeat=3):
                if sum(bits)<2: continue
                prob=other=Fraction(1)
                for bit in bits:
                    prob*=weights[bit]
                    other*=weights[1-bit]
                lower+=min(prob,other)
            self.assertEqual(lower,idle_floor(n))
        self.assertLess(idle_floor(17),Fraction(1,1000000))
        self.assertGreater(idle_floor(18),Fraction(1,1000000))

    def test_phase_network_changed_sign_is_detected(self):
        def phase(tape,initial):
            bits=list(initial); e=0
            for row in tape:
                for name,q,*args in row:
                    if name=="CX": bits[args[0]] ^= bits[q]
                    else: e+=bits[q]*(1 if name=="T" else -1)
            self.assertEqual(bits,list(initial))
            return e%8
        clean=path_ccz(0,1,2)
        changed=[row.copy() for row in clean]
        changed[0][0]=("TDG",0)
        values=list(itertools.product((0,1),repeat=3))
        self.assertEqual([phase(clean,v) for v in values],[4*(a*b*c) for a,b,c in values])
        self.assertNotEqual([phase(clean,v) for v in values],[phase(changed,v) for v in values])
