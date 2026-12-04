from itertools import product
import unittest

from .golay_clocked import Correction, CarryConsumer, encoder_matchings, basis


class ClockedTests(unittest.TestCase):
    def test_every_encoder_column(self):
        pivots,layers=encoder_matchings()
        for layer in layers:
            self.assertEqual(len(set(q for op in layer for q in op)),2*len(layer))
        rows,_=basis()
        for pivot,row in zip(pivots,rows):
            word=1<<pivot
            for layer in layers:
                for a,b in layer:
                    word ^= ((word>>a)&1)<<b
            self.assertEqual(word,row)

    def test_accepted_and_bypassed_coupling(self):
        # Remove the two target Hadamards. The remaining diagonal has phase 4*r*a*b mod 8.
        t=Correction(2)
        t.guarded_cx([(0,1,"k")],{"k":"pass"})
        for a,b,r in product((0,1),repeat=3):
            bits=[a,b]
            phase=0
            for layer in t.layers[1:-1]:
                for g,qs,flag in layer:
                    if g=="CX":
                        bits[qs[1]]^=bits[qs[0]]
                    else:
                        signs={"T":1,"TDG":-1,"T_if_1_else_TDG":2*r-1,"TDG_if_1_else_T":1-2*r}
                        phase+=signs[g]*bits[qs[0]]
            self.assertEqual(bits,[a,b])
            self.assertEqual(phase%8,4*a*b*r)

    def test_sample_ticks_and_retry_policy(self):
        for checked,skip in ((False,False),(True,False),(True,True)):
            t=Correction(115)
            flags=t.cycle([0],1,"c",checked,skip_failed=skip)
            self.assertEqual(len(flags),2 if checked and not skip else 0)
            for rec in t.classical_records:
                if "sites" in rec:
                    at=rec.get("sample_tick",rec["measurement_tick"])
                    measured={q for g,qs,_ in t.layers[at-1] if g=="MZ" for q in qs}
                    self.assertTrue(set(rec["sites"])<=measured)
            for i,layer in enumerate(t.layers,1):
                for _,_,bit in layer:
                    if bit is not None:
                        self.assertTrue(any(rec["bit"]==bit and rec["measurement_tick"]<i
                                            for rec in t.classical_records))

    def test_improper_maps(self):
        t=Correction(115)
        with self.assertRaises(ValueError):
            t.cycle([0,1],1,"c",True)
        with self.assertRaises(ValueError):
            t.cycle([0],1,"c",False,skip_failed=True)

    def test_clean_syndromes_and_leader(self):
        # All correctable bit patterns are distinguishable, all codewords have zero syndrome.
        from itertools import combinations
        rows,_=basis()
        def syn(e):
            return tuple((e&r).bit_count()%2 for r in rows)
        syndromes=set()
        for w in range(4):
            for locs in combinations(range(23),w):
                syndromes.add(syn(sum(1<<i for i in locs)))
        self.assertEqual(len(syndromes),2048)
        for row in (*rows,2**23-1):
            self.assertEqual(syn(row),(0,)*11)

    def test_records_for_measured_carry(self):
        c=CarryConsumer(3,1)
        c.hmr(0,0)
        self.assertEqual(c.classical_records[0]["sites"],list(range(23)))
        self.assertEqual(c.classical_records[0]["measurement_tick"],2)


    def test_physical_address_alternatives(self):
        t=Correction(7*23)
        flags=t.cycle([0],1,"c",True,skip_failed=True,address_bank=5)
        self.assertEqual(flags,[])
        for layer in t.layers:
            for g,qs,c in layer:
                if g.startswith("addressed-"):
                    half=len(qs)//2
                    self.assertEqual(half,2 if g=="addressed-CX" else 1)
                    self.assertTrue(all(q<5*23 for q in qs[:half]))
                    self.assertTrue(all(q>=5*23 for q in qs[half:]))
                    self.assertIsNotNone(c)
