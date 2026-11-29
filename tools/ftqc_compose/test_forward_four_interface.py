from pathlib import Path
import json
import unittest

from .forward_four_interface import fourth_tape, report
from .test_protected_pair_turn import clifford


class FourthInterfaceTests(unittest.TestCase):
    def test_parity_first_three_then_alias(self):
        row=report()
        self.assertEqual(row,json.loads((Path(__file__).parent/"examples/forward-four-interface.receipt.json").read_text()))
        # Boolean function at the omitted origin is zero at every stage.
        for length in range(1,5):
            word=[all(x & (1<<j) for j in range(length)) for x in range(16)]
            self.assertFalse(word[0])
            self.assertEqual(sum(word[1:])%2,int(length==4))
        # Removing one input gauge makes the alias disappear.
        self.assertEqual((row["alias"]["intermediate_words"][2] & 0).bit_count()%2,0)

    def test_single_physical_phase_fault(self):
        patches, _, suffix=fourth_tape()
        gate=next(op for op in suffix[3] if op[0]=="CCZ")
        # The meter circuit is disjoint from H throughout this suffix.
        h=set(patches[-2])
        before=[[op for op in row if h.intersection(op[1:])] for row in suffix[:3]]
        after=[[op for op in row if h.intersection(op[1:])] for row in suffix[4:]]
        z=sum(1<<q for q in patches[-2][6:])
        root=1<<gate[2]
        self.assertEqual(clifford(0,z,before),(0,root,0))
        self.assertEqual(clifford(0,root,after),(0,z,0))
