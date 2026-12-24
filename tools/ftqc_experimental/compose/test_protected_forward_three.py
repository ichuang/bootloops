from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import unittest

from ftqc_codes.codes import rotated_surface
from .active_six_three import PATCHES, advance
from .protected_forward_three import overlap_circuit, report
from .test_protected_pair_turn import clifford


class ConcurrentForwardTests(unittest.TestCase):
    def test_moved_measurement_and_feedback_commute_with_middle_gate(self):
        _,_,gate,mon,last,_ = overlap_circuit()
        upper,lower = PATCHES[4][0],PATCHES[4][3]
        roots = next(op[1:] for op in gate[3] if op[0]=="CCZ")
        rootmask = sum(1<<q for q in roots)
        self.assertIn(1|8, rotated_surface(3).hz)
        for x,z in ((0,1<<upper|1<<lower), (1<<upper,0)):
            cx,cz,sign = clifford(x,z,gate[:3])
            self.assertEqual(cx & rootmask,0)
            self.assertEqual(clifford(cx,cz,gate[4:]),(x,z,sign))
        # Mutation: an odd Z on the target column does not commute.
        self.assertTrue(clifford(0,1<<upper,gate[:3])[0] & rootmask)
        for m,l in zip(mon,last):
            msites = [q for op in m for q in op[1:]]
            lsites = [q for op in l for q in op[1:]]
            self.assertEqual(len(msites+lsites),len(set(msites+lsites)))
            for g,*qs in m:
                if g=="CX":
                    a,b=qs
                    self.assertEqual(abs(a//12-b//12)+abs(a%12-b%12),1)

    def test_active_check_on_every_local_pauli(self):
        _,_,_,mon,_,feedback = overlap_circuit()
        upper,lower = PATCHES[4][0],PATCHES[4][3]
        for i,j in product(range(4),repeat=2):
            x = ((i&1)<<upper)|((j&1)<<lower)
            z = ((i>>1)<<upper)|((j>>1)<<lower)
            ans = advance({(x,z,0)},mon,feedback)
            want = x ^ (int(bool((i^j)&1))<<upper)
            self.assertEqual({(u,v) for u,v,record in ans},{(want,z)})

    def test_joint_receipt(self):
        row = report()
        path = Path(__file__).parent/'examples/protected-forward-three.receipt.json'
        self.assertEqual(row,json.loads(path.read_text()))
        self.assertEqual((row["physical_ticks"],row["cell_locations"]), (28,1740))
        self.assertEqual(len(row["leaf_covers"]),14)
        self.assertEqual(row["full_bank"]["spectators"],1018)
        self.assertEqual(Fraction(row["full_bank"]["whole_interval_upper"]),
                         Fraction(614201,2*10**34))
