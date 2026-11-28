from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import unittest

from ftqc_faults.audit.library import surface
from ftqc_faults.audit.record_model import RecordModel
from .cuccaro_memory import passive_limit, periodic_edges, report, signatures, walk_bound


class MemoryTests(unittest.TestCase):
    def test_forward_two_rounds(self):
        # The closed-circuit oracle computes actual raw readout flips and
        # includes the noisy product preparation and destructive readout. Only
        # inject at the six interior ticks whose signatures are being tested.
        for axis in ("X","Z"):
            circ = surface(3,2,axis)
            oracle = RecordModel(circ)
            expected,count,_ = signatures(3,axis)
            sector = [j for j,det in enumerate(circ.detectors)
                      if all(circ.meas[k][3] == axis for k in det)]
            for r in range(2):
                actual = Counter()
                for i,(t,_,_) in enumerate(oracle.locations):
                    if not 6*r+1 <= t <= 6*r+6:
                        continue
                    choices = set()
                    for label in oracle.groups[i]:
                        det,bit = oracle.replay([(i,label)])
                        sig = tuple(j-r*count for j,b in enumerate(sector) if det>>b&1)
                        self.assertTrue(all(0<=j<2*count for j in sig))
                        choices.add(((-1,) if bit else ())+sig)
                    actual.update(c for c in choices if c)
                self.assertEqual(actual,expected)

    def test_interior_phase_cycle_rejected(self):
        edges=Counter({(0,0,1,1):1})
        with self.assertRaisesRegex(ValueError,"cycle"):
            walk_bound(edges,1)

    def test_passive_threshold(self):
        tick = passive_limit()
        self.assertLessEqual(3*7499**tick,7500**tick)
        self.assertGreater(3*7499**(tick-1),7500**(tick-1))

    def test_receipt(self):
        row = report(39,10**7,1023)
        self.assertLess(Fraction(row["whole_memory_half_diamond_upper"]),Fraction(51,10**18))
        self.assertEqual(row,json.loads((Path(__file__).parent/"examples/cuccaro-bank-memory.receipt.json").read_text()))
