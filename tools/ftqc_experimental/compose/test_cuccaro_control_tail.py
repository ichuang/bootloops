import unittest
from itertools import product

from .cuccaro_control_tail import (
    DATA,
    PACKED,
    STRIPED,
    bookends,
    check_bookend,
    check_cosets,
    projection_counts,
    tick,
)


class ControlTailTests(unittest.TestCase):
    def test_actual_classical_network(self):
        # Direct bit-list simulator does not use the Pauli propagation code.
        for rows,source,destination in [(bookends()[0],STRIPED,PACKED),(bookends()[1],PACKED,STRIPED)]:
            for first,second in product(range(8),repeat=2):
                state = [0]*36
                for row in range(3):
                    for bit in range(3):
                        for b,w in enumerate((first,second)):
                            state[source[b][3*row+bit]] = w>>bit&1
                for layer in rows:
                    self.assertCountEqual([q for op in layer for q in op[1:]], DATA)
                    for op in layer:
                        if op[0] == "CX":
                            state[op[2]] ^= state[op[1]]
                for row in range(3):
                    for b,w in enumerate((first,first^second)):
                        self.assertEqual(sum(state[destination[b][3*row+i]]<<i for i in range(3)),w)

    def test_reverse_control(self):
        pre,post = bookends()
        direction = tick([(j,i) for i,j in zip(*STRIPED)])
        for rows,src,dst in [([direction,*pre[1:]],STRIPED,PACKED),([*post[:-1],direction],PACKED,STRIPED)]:
            with self.assertRaisesRegex(ValueError,"directed CNOT"):
                check_bookend(rows,src,dst)

    def test_pauli_spread(self):
        pre,post = bookends()
        counts,modes = projection_counts(pre,True)
        self.assertEqual(modes,702)
        self.assertEqual([list(c.values()) for c in counts],[[7]*9]*2)
        # A correlated two-site fault within the same logical block violates
        # the one-site-per-block representation and must fail its actual gate.
        extra = tick([(PACKED[0][0],PACKED[0][1])])
        with self.assertRaisesRegex(ValueError,"multiple data sites"):
            projection_counts([*pre,extra],True)
        with self.assertRaisesRegex(ValueError,"multiple data sites"):
            projection_counts([extra,*post],False)

    def test_trivial_css(self):
        self.assertEqual(check_cosets({0},1),4)


if __name__ == "__main__":
    unittest.main()
