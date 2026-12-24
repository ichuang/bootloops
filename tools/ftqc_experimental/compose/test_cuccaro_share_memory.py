from fractions import Fraction
from itertools import product
import unittest

from .cuccaro_memory import report as memory
from .cuccaro_share_memory import comparisons, fanout, io, report, vote


class ShareMemoryTests(unittest.TestCase):
    def test_physical_majority_and_corruption(self):
        for bits in product(range(2),repeat=9):
            self.assertEqual(vote(bits),int(sum(bits)>4))
        self.assertEqual(vote([1]*4+[0]*5),0)
        self.assertEqual(vote([1]*5+[0]*4),1)
        for stage in comparisons()+fanout():
            used=[i for pair in stage for i in pair]
            self.assertEqual(len(used),len(set(used)))
        copies={0}
        for stage in fanout():
            self.assertTrue(all(x in copies and y not in copies for x,y in stage))
            copies.update(y for _,y in stage)
        self.assertEqual(copies,set(range(9)))

    def test_timing_and_prior_memory(self):
        for duration in (0,1,5,6,17):
            for shares in (2,3):
                row=report(duration,2,shares,3)
                prior=memory(3,row["surface_rounds"],2*(shares-1))
                self.assertEqual(Fraction(row["memory_half_diamond_upper"]),Fraction(prior["whole_memory_half_diamond_upper"]))
                self.assertEqual(row["total_ticks"]%6,0)
                self.assertLess(row["padding_before_final_fanout"],6)
                self.assertEqual(row["total_ticks"],duration+34+row["padding_before_final_fanout"])

    def test_full_bank_and_both_endpoints(self):
        primary=report()
        extended=report(shares=3)
        self.assertEqual((primary["coherent_patches"],extended["coherent_patches"]),(512,1024))
        self.assertEqual(primary["total_ticks"],160038)
        self.assertEqual(primary["occupied_memory_qubits"],860672)
        self.assertEqual(extended["occupied_memory_qubits"],1721344)
        self.assertEqual(Fraction(extended["memory_half_diamond_upper"]),2*Fraction(primary["memory_half_diamond_upper"]))
        self.assertLess(Fraction(extended["memory_plus_io_error_upper"]),Fraction(9,10**13))
        frame=io(512)
        self.assertEqual(frame["vote_classical_gates"],55296)
        self.assertEqual(frame["fanout_xors"],4096)
