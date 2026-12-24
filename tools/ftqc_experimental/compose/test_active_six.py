import itertools
import json
from fractions import Fraction
from pathlib import Path
import unittest

from .active_six import ambiguity, bridge, checks, embed, extraction, geometry, report


class ActiveTests(unittest.TestCase):
    def test_dirty_bridge_on_entire_basis(self):
        a,b=embed(0),embed(1)
        rows=bridge([("CX",0,1)])
        m=rows[0][0][-1]
        for bits in itertools.product(range(2),repeat=3):
            state=dict(zip((a,m,b),bits))
            for row in rows:
                for _,c,t in row:
                    state[t]^=state[c]
            self.assertEqual(tuple(state[q] for q in (a,m,b)),(bits[0],bits[1],bits[0]^bits[2]))

    def test_every_subround_is_the_projective_instrument(self):
        # Model classical trajectories before the final X readouts with a
        # distinct independent symbol for each data bit and cold X-meter bit.
        # A Z meter must accumulate just its check, and each X meter must
        # add exactly its own check to data. Fourier readout then projects.
        slots,_=geometry()
        local=checks(slots)[:8]
        data=list(map(embed,slots[0][0]))
        for mask in range(1<<8):
            sub=[(c,0) for j,c in enumerate(local) if mask>>j&1]
            state={q:1<<i for i,q in enumerate(data)}
            expected=state.copy()
            for j,c in enumerate(local):
                if mask>>j&1:
                    axis,supp,m=c[2:5]
                    seed=(1<<(9+j)) if axis=="X" else 0
                    state[m]=expected[m]=seed
                    for q in supp:
                        if axis=="X":
                            expected[embed(q)]^=seed
                        else:
                            expected[m]^=state[embed(q)]
            for row in extraction(sub):
                for op,*qs in row:
                    if op=="CX":
                        a,b=qs
                        state[b]^=state[a]
            self.assertEqual(state,expected)

    def test_flagged_complements_direct(self):
        p=Fraction(1,8)
        # Enumerate actual nine-site choices at a single tick. On the event
        # that each row has a nonzero syndrome, the whole logical Z toggles
        # all nine bits. Sum the smaller weights in every such pair.
        mass={}
        for w in range(1<<9):
            if all((w>>s)&7 not in (0,7) for s in (0,3,6)):
                wt=w.bit_count()
                mass.setdefault(min(w,w^511),[]).append(p**wt*(1-p)**(9-wt))
        self.assertEqual(sum(min(a) for a in mass.values()),ambiguity(1,p))
        self.assertGreater(ambiguity(2554),Fraction(4599,10**12))

    def test_receipt_and_counterexample(self):
        r=report()
        archived=Path(__file__).with_name("examples")/"active-six.receipt.json"
        self.assertEqual(r,json.loads(archived.read_text()))
        self.assertEqual(len(r["witness_site_X_checks_by_site"]),9)
        self.assertGreaterEqual(min(r["witness_site_X_checks_by_site"]),163)
        self.assertTrue(r["fails_target"])
