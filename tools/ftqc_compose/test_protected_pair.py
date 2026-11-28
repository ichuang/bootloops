"""Independent checks of the measured surface-boundary checks and leaf count."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
import unittest

from .protected_pair import CHECKS, DATA, PATCHES, active_response, check_rows, count_cover, gate_rows, report
from ftqc_codes.codes import rotated_surface


class ProtectedPairTests(unittest.TestCase):
    def test_raw_measured_instrument(self):
        # In its native Z basis test every computational column, including both
        # zero/one parities. Global Hadamard conjugation gives the X circuit.
        rows=check_rows()
        for axis,a,b,r,s in CHECKS:
            sites={a,b,r,s}
            dual=(axis=="X")
            for aa,bb in product((0,1),repeat=2):
                state={a:aa,b:bb,r:0,s:0}
                for row in rows[:4]:
                    for g,i,*q in row:
                        if i in sites and g=="CX":
                            c,t=(q[0],i) if dual else (i,q[0])
                            state[t]^=state[c]
                self.assertEqual((state[a],state[b],state[r],state[s]),(aa,bb,0,aa^bb))
            self.assertIn(("MX" if dual else "M",s),rows[4])
            self.assertIn(("Z_IF" if dual else "X_IF",a),rows[6])
            # A wrong data sign on a is actively removed; omitting the pulse
            # leaves the fault. The other raw check has disjoint support.
            x,z=(0,1<<a) if dual else (1<<a,0)
            self.assertEqual(active_response(x,z,0,rows),(0,0))
            self.assertEqual(active_response(x,z,0,rows[:-1]),(x,z))

    def test_native_patch_parity_columns(self):
        # Independent computational phase simulation between the H layers.
        for second in (0,1):
            rows=gate_rows(True,second)
            blocks=PATCHES[2*second:2*second+3]
            lines=[blocks[0][6:9],blocks[1][6:9],blocks[2][0:9:3]]
            for v in range(512):
                state=sum(((v>>(3*j+i))&1)<<q for j,line in enumerate(lines) for i,q in enumerate(line))
                before,phase=state,0
                for row in rows[1:-1]:
                    for g,q,*qs in row:
                        if g=="CX":
                            state^=((state>>q)&1)<<qs[0]
                        elif g=="CCZ":
                            phase^=int(all((state>>t)&1 for t in (q,*qs)))
                self.assertEqual(before,state)
                self.assertEqual(phase,int(all(sum((before>>q)&1 for q in line)%2 for line in lines)))
            self.assertTrue(any(g=="CCZ" for row in rows for g,*q in row))

    def test_cover(self):
        sources=[frozenset(x) for x in ([0,1],[0,1],[0,2],[0,3],[0,4])]
        table=[0,0,0,1,0,1,1,1]
        got=count_cover(sources,table)
        singles=[i for i,s in enumerate(sources) if any(table[x] for x in s)]
        pairs=[(i,j) for i,s in enumerate(sources) for j,t in enumerate(sources[:i])
               if i not in singles and j not in singles and any(table[x^y] for x in s for y in t)]
        self.assertEqual(got["single"],len(singles))
        self.assertEqual(got["pair"],len(pairs))
        self.assertEqual(got["triple"],4)

    def test_record(self):
        from pathlib import Path
        import json
        row=report()
        expected=json.loads((Path(__file__).parent/"examples/protected-pair-512.receipt.json").read_text())
        self.assertEqual(json.loads(json.dumps(row)),expected)
        self.assertLess(Fraction(row["half_diamond_upper"]),Fraction(17,10**16))
        self.assertEqual(row["depth"],21)
