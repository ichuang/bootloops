import unittest
from itertools import product
from .golay_injection_frame import logical_shift, transfer


class InjectionFrameTests(unittest.TestCase):
    def test_all_wrong_readout_diagonals(self):
        full=(1<<23)-1
        for d,m,x in product(product((0,1),repeat=3),repeat=3):
            actual=transfer([full*j for j in d],(0,0,0),m)
            v=tuple(a^b for a,b in zip(m,d))
            def cubic(l):return l[0]*l[1]*l[2]
            def shift(l):return cubic([a^b for a,b in zip(x,l)])^cubic(l)
            phase=sum(a*b for a,b in zip(x,actual["diagonal_z_before_final_h"]))
            phase+=sum(x[i]*x[j]*c for (i,j),c in zip(((0,1),(0,2),(1,2)),actual["diagonal_cz_before_final_h"]))
            self.assertEqual(phase%2,shift(m)^shift(v))

    def test_correctable_phase_remains_on_paid_output(self):
        got=transfer((0,0,0),(1,2,4),(1,0,1))
        self.assertEqual(got["raw_data_x"],(0,0,4))
        self.assertEqual(got["raw_data_z"],(1,2,0))
        self.assertEqual(logical_shift(15),1)
        self.assertEqual(logical_shift(7),0)

    def test_four_mixed_axes(self):
        good=0
        for labels in product((1,2,3),repeat=4):
            x=sum((v&1)<<j for j,v in enumerate(labels))
            z=sum(((v>>1)&1)<<j for j,v in enumerate(labels))
            good+=not (logical_shift(x) or logical_shift(z))
        self.assertEqual(good,50)
