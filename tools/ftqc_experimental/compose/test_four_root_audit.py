from copy import deepcopy
import unittest

from .cuccaro_four_root import circuit, PATCHES, PORTS, T
from .four_root_audit import report, check_command


class FourRootAudit(unittest.TestCase):
    def test_signed_truth_and_cones(self):
        rows = report()
        self.assertEqual(len(rows)*16,256)
        self.assertEqual([max(column) for column in zip(*rows)],
                         [26,84,42,80,47,60,57,27])

    def test_conditional_phase(self):
        rows = deepcopy(circuit(3))
        rows.insert(-3,[("Z",PORTS[0])])
        with self.assertRaisesRegex(ValueError, "wrong signed sum"):
            check_command(rows,PATCHES,PORTS,T,3)

    def test_missing_scratch_undo(self):
        rows = deepcopy(circuit(1))
        gates = [i for i,row in enumerate(rows) if any(op[0]=="CCZ" for op in row)]
        rows.pop(gates[-1])
        with self.assertRaisesRegex(ValueError, "wrong signed sum"):
            check_command(rows,PATCHES,PORTS,T,1)

    def test_wrong_compaction(self):
        rows = deepcopy(circuit(1))
        for row in (rows[0],rows[-1]):
            index = next(i for i,op in enumerate(row) if op[0]=="CX")
            gate,a,b = row[index]
            row[index] = (gate,b,a)
        with self.assertRaisesRegex(ValueError, "signed generator"):
            check_command(rows,PATCHES,PORTS,T,1)
