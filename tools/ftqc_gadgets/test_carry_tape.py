import json
import unittest

from .carry_tape import carry_schedule, locations, verify_schedule


class CarryTapeTests(unittest.TestCase):
    def test_01_native_known_answer(self):
        # Hand-entered three-site CCXs plus explicit idle spectators.
        tape = [
            [
                [("H", 2), ("I", 0), ("I", 1), ("I", 3), ("I", 4)],
                [("CCZ", 0, 1, 2), ("I", 3), ("I", 4)],
                [("H", 2), ("I", 0), ("I", 1), ("I", 3), ("I", 4)],
            ],
            [
                [("H", 4), ("I", 0), ("I", 1), ("I", 2), ("I", 3)],
                [("CCZ", 2, 3, 4), ("I", 0), ("I", 1)],
                [("H", 4), ("I", 0), ("I", 1), ("I", 2), ("I", 3)],
            ],
        ]
        self.assertTrue(verify_schedule(tape, 0, 0, "native_ccz"))
        # Omit a target Hadamard. Norm stays one, arithmetic fails.
        tape[0][2][0] = ("I", 2)
        with self.assertRaisesRegex(ValueError, "carry mismatch after stage 0"):
            verify_schedule(tape, 0, 0, "native_ccz")

    def test_02_relative_phase_defect(self):
        tape = carry_schedule(1, 1, "clifford_t")
        # This extra terminal T leaves every measured output distribution intact.
        tape[1].append([("T" if q == 2 else "I", q) for q in range(5)])
        with self.assertRaisesRegex(ValueError, "carry mismatch after stage 1"):
            verify_schedule(tape, 1, 1, "clifford_t")

    def test_all_maps_and_locations(self):
        for primitive, depth, extra in (("native_ccz", 3, 1), ("clifford_t", 11, 3)):
            for a in (0, 1):
                for b in (0, 1):
                    with self.subTest(primitive=primitive, a=a, b=b):
                        tape = carry_schedule(a, b, primitive)
                        self.assertTrue(verify_schedule(json.loads(json.dumps(tape)), a, b, primitive))
                        self.assertEqual(list(map(len, tape)), [depth + extra*a, depth + extra*b])
                        ids = [loc for loc, _ in locations(tape)]
                        self.assertEqual(len(ids), len(set(ids)))
                        self.assertEqual(len(ids), sum(len(tick) for stage in tape for tick in stage))

    def test_native_or_legacy_and_stage_boundary(self):
        # The previous six-tick tape first forms an AND then adds the control parity.
        tape = carry_schedule(0, 0, "native_ccz")
        for s, left in enumerate((0, 2)):
            for c, t in ((left, left + 1), (left + 1, left + 2), (left, left + 1)):
                tape[s].append([("CX", c, t), *(("I", q) for q in range(5) if q not in (c, t))])
        self.assertTrue(verify_schedule(tape, 1, 1, "native_ccz"))
        tape = carry_schedule(1, 1, "native_ccz")
        self.assertEqual([sum(map(len, stage)) for stage in tape], [18, 18])
        # The adjacent Xs on carry site 2 would cancel in the full unitary.
        # Deleting them erases the required exact intermediate carry.
        tape[0].pop()
        tape[1][0] = [("I", 2) if op == ("X", 2) else op for op in tape[1][0]]
        with self.assertRaisesRegex(ValueError, "carry mismatch after stage 0"):
            verify_schedule(tape, 1, 1, "native_ccz")

    def test_physical_defects(self):
        for defect, message in (("idle", "every site"), ("overlap", "every site"),
                                ("bridge", "disconnected"), ("wrong stage", "outside stage"),
                                ("site", "bad operands")):
            tape = carry_schedule(1, 0, "native_ccz")
            if defect == "idle":
                tape[0][0].pop()
            elif defect == "overlap":
                tape[0][0].append(("I", 2))
            elif defect == "bridge":
                tape[0][3] = [("CX", 0, 2), ("I", 1), ("I", 3), ("I", 4)]
            elif defect == "wrong stage":
                tape[1][0][1] = ("X", 0)
            else:
                tape[0][0][0] = ("H", True)
            with self.subTest(defect=defect), self.assertRaisesRegex(ValueError, message):
                verify_schedule(tape, 1, 0, "native_ccz")

    def test_parameters_and_alphabet(self):
        for invalid in (True, -1, 2, "0", 0.0):
            with self.subTest(bit=invalid), self.assertRaises(ValueError):
                carry_schedule(0, invalid, "native_ccz")
        with self.assertRaises(ValueError):
            carry_schedule(0, 1, "ccx")
        with self.assertRaisesRegex(ValueError, "outside the Clifford"):
            verify_schedule(carry_schedule(0, 0, "native_ccz"), 0, 0, "clifford_t")
        with self.assertRaisesRegex(ValueError, "outside the native"):
            verify_schedule(carry_schedule(1, 1, "clifford_t"), 1, 1, "native_ccz")
