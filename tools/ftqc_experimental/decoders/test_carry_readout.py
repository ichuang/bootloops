from copy import deepcopy
from itertools import combinations
import unittest

from ftqc_experimental.decoders.carry_readout import readout_circuit, readout_service, run_readout


def classical_code(m, degree):
    """Full words by (a,a+b), followed by puncturing the origin."""
    def plotkin(dim, d):
        if d < 0:
            return [0]
        if dim == 0:
            return [0, 1]
        return [a | ((a ^ b) << (1 << (dim - 1)))
                for a in plotkin(dim - 1, d) for b in plotkin(dim - 1, d - 1)]
    return {v >> 1: v & 1 for v in plotkin(m, degree)}


def nearest(word, code):
    def ordering(v):
        error = v ^ word
        return error.bit_count(), tuple(q for q in range(error.bit_length()) if error >> q & 1)
    return code[min(code, key=ordering)]


class CarryReadoutTests(unittest.TestCase):
    def test_all_words_with_independent_nearest_word_oracle(self):
        for m, degree in [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)]:
            circuit = readout_circuit(m, degree)
            row = readout_service(m, degree, 1)["sectors"]["bell_Z"]
            self.assertEqual(len(circuit["layers"]), row["ticks"])
            self.assertLessEqual(sum(map(len, circuit["layers"])), row["gate_upper"])
            code = classical_code(m, degree)
            for word in range(1 << circuit["n"]):
                self.assertEqual(run_readout(circuit, word), nearest(word, code))

    def test_corrupted_lookup_and_fanout(self):
        c = readout_circuit(3, 1)
        wrong = deepcopy(c)
        op, parity, _, out = wrong["layers"][-1][0]
        wrong["layers"][-1][0] = op, parity, "0", out
        count = sum(run_readout(wrong, y) != run_readout(c, y) for y in range(128))
        self.assertEqual(count, 112)
        conflict = deepcopy(c)
        op, source, zero, out = conflict["layers"][0][0]
        conflict["layers"][0].append((op, source, zero, 1000000))
        with self.assertRaisesRegex(ValueError, "multiply used"):
            run_readout(conflict, 13)
        missing = deepcopy(c)
        missing["layers"][0].pop()
        with self.assertRaisesRegex(ValueError, "unavailable"):
            run_readout(missing, 42)

    def test_bit_order_and_repetition(self):
        c = readout_circuit(3, 0)
        for weight in range(8):
            for occupied in combinations(range(7), weight):
                self.assertEqual(run_readout(c, sum(1 << q for q in occupied)), int(weight > 3))
        p = readout_circuit(3, 2)
        self.assertEqual(p["table"], [0])
        self.assertEqual(len(p["layers"]), 3)
        for word in range(128):
            self.assertEqual(run_readout(p, word), word.bit_count() % 2)

    def test_timed_teleportation_service(self):
        r = readout_service(9, 6, 2)
        self.assertEqual([r["sectors"][axis]["checks"] for axis in ("bell_Z", "bell_X")],
                         [45, 465])
        self.assertEqual(r["sectors"]["bell_X"]["table_entries"], 2**465)
        self.assertEqual(r["coordinates"], 511**2)
        self.assertEqual(r["nodes_per_sector"], 512)
        self.assertEqual((r["readout_ticks"], r["broadcast_ticks"], r["ticks_with_broadcast"]),
                         (1922, 18, 1940))
        self.assertEqual(r["broadcast_copy_gates"], 2*(511**2 - 1))
        self.assertGreater(r["classical_bit_upper"], 2**465)
        self.assertFalse(r["offline_tables_materialized"])
        with self.assertRaisesRegex(ValueError, "budget"):
            readout_circuit(9, 2)
        with self.assertRaises(ValueError):
            readout_service(9, 6, 0)
        with self.assertRaises(ValueError):
            readout_service(9, 9, 2)


if __name__ == "__main__":
    unittest.main()
