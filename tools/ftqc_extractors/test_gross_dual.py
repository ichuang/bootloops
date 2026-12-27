import hashlib
import json
import unittest

from . import gross_dual as dual
from .algebra import bits
from .gross import shifted_z


class GrossDualTests(unittest.TestCase):
    def test_round(self):
        layers = dual.cycle((6, 2), (8, 2))
        cnots = [[op[1:] for op in layer if op[0] == "CX"] for layer in layers]
        self.assertEqual(hashlib.sha256(json.dumps(cnots).encode()).hexdigest(),
                         "d997fd5c83eb67d1fa40f57053bb02ff297afe92d5fc77eec27ef5850fc650f2")
        self.assertEqual(len(layers), 14)
        self.assertEqual(sum(map(len, cnots)), 1004)
        for layer in layers:
            self.assertEqual(sorted(q for op in layer for q in op[1:]), list(range(350)))
        for i, labels in [(0, ("RX", "R")), (-1, ("MX", "M"))]:
            for label in labels:
                self.assertEqual(sum(op[0] == label for op in layers[i]), 85)
        sparse = dual.cycle((6, 2), (8, 2), 2, include_idles=False)
        expected = [[op for op in layer if op[0] != "I"] for layer in layers]
        self.assertEqual(sparse, expected * 2)
        self.assertIsNot(sparse[0], sparse[14])

    def test_invalid(self):
        for offset in [(-1, 0), (12, 0), (0, 6), (True, 0), (1,), "bad"]:
            with self.assertRaises(ValueError):
                dual.cycle(offset, (8, 2))
        for rounds in [0, -1, 1.5, True]:
            with self.assertRaises(ValueError):
                dual.cycle((6, 2), (8, 2), rounds)
        target = {dual._place(q, (6, 2), False) for q in bits(shifted_z())}
        x_offset = next((i, j) for i in range(12) for j in range(6)
                        if target & {dual._place(q, (i, j), True) for q in bits(shifted_z())})
        with self.assertRaisesRegex(ValueError, "overlap"):
            dual.cycle((6, 2), x_offset)
        with self.assertRaisesRegex(ValueError, "collision"):
            dual._validate([[("CX", 0, 1), ("CX", 1, 2)]], [[], []])

    def test_direct_cycle(self):
        coords = ((6, 2), (8, 2))
        layers = dual.direct_cycle(*coords)
        self.assertEqual(hashlib.sha256(json.dumps(layers).encode()).hexdigest(),
                         "2a51af153fa5523827de001e55d7e9efcffa4fff050f20fa74a8d17189ae172e")
        self.assertEqual(len(layers), 14)
        for layer in layers:
            self.assertEqual(sorted(q for op in layer for q in op[1:]), list(range(366)))
        self.assertEqual(sum(op[0] == "CX" for layer in layers for op in layer), 1074)
        self.assertEqual(sum(op[0] == "I" for layer in layers for op in layer), 2608)
        sparse = dual.direct_cycle(*coords, 2, include_idles=False)
        self.assertEqual(sparse, [[op for op in layer if op[0] != "I"] for layer in layers] * 2)
        self.assertIsNot(sparse[1], sparse[15])
        for rounds in [0, -1, 1.5, True]:
            with self.assertRaises(ValueError):
                dual.direct_cycle(*coords, rounds)
