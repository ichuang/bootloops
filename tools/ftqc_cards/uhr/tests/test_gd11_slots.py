import unittest
from ftqc_cards.uhr.schedules import schedule_bb_9tick, import_tropidist_bb6_slots
from ftqc_cards.uhr.circuit_ir import CircuitSpecError
from ftqc_decoders.decimal_bounds import RefusalError

class SlotTableTests(unittest.TestCase):
    def test_original_slots_preserve_layers(self):
        args = (12, 6, ['x3', 'y1', 'y2'], ['y3', 'x1', 'x2'])
        default = schedule_bb_9tick(*args)
        explicit = schedule_bb_9tick(*args, slot_table={'A': (0, 1, 5), 'B': (2, 3, 4), 'BT': (2, 3, 4), 'AT': (5, 6, 1)})
        self.assertEqual(default, explicit)
        # Before explicit tables, X ancillas preceded Z ancillas within
        # each layer and both groups were in increasing label order.
        for tick, layer in enumerate(default["round_layers"]):
            ancillas = [c if c >= 144 else t for _, c, t in layer]
            expected = list(range(144, 216)) if tick != 6 else []
            if tick != 0:
                expected.extend(range(216, 288))
            self.assertEqual(ancillas, expected, tick)

    def test_tropidist_standard_builds(self):
        table = import_tropidist_bb6_slots((5, 1, 6, 3, 2, 4), (2, 3, 4, 0, 5, 1))
        result = schedule_bb_9tick(12, 6, ['x3', 'y1', 'y2'], ['y3', 'x1', 'x2'], slot_table=table)
        self.assertTrue(result['pullback_verified'])

    def test_crossing_swap_rejected_without_importer(self):
        # P2. Preserve all per-side slot sets while changing the crossing order.
        args = (12, 6, ['x3', 'y1', 'y2'], ['y3', 'x1', 'x2'])
        table = import_tropidist_bb6_slots((5, 1, 6, 3, 2, 4), (2, 3, 4, 0, 5, 1))
        self.assertTrue(schedule_bb_9tick(*args, slot_table=table)['pullback_verified'])
        swapped = dict(table, AT=(0, 1, 5))
        self.assertEqual(set(table['AT']), set(swapped['AT']))
        with self.assertRaisesRegex(RefusalError, "LP-CYCLE-COMMUTATION-FAILED"):
            schedule_bb_9tick(*args, slot_table=swapped)

    def test_gross_slot_serialization(self):
        from ftqc_cards.priced.gross_card_builder import build_gross_circuit

        original = import_tropidist_bb6_slots((5, 1, 6, 3, 2, 4), (2, 3, 4, 0, 5, 1))
        variant = import_tropidist_bb6_slots((0, 1, 5, 2, 3, 4), (2, 3, 4, 5, 6, 0))
        self.assertEqual(variant, {"A": (0, 1, 5), "B": (2, 3, 4), "BT": (2, 3, 4), "AT": (5, 6, 0)})
        with self.assertRaisesRegex(ValueError, "requires the interleaved schedule"):
            build_gross_circuit(schedule="seq", slot_table=variant)
        for basis in ("X", "Z"):
            for is_io in (False, True):
                with self.subTest(basis=basis, is_io=is_io):
                    args = dict(basis=basis, is_io=is_io)
                    default = build_gross_circuit(**args)
                    self.assertEqual(default, build_gross_circuit(**args, slot_table=original))
                    changed = build_gross_circuit(**args, slot_table=variant)
                    self.assertNotEqual(default, changed)
                    self.assertEqual(default.count("TICK"), changed.count("TICK"))

    def test_direct_table_validation(self):
        args = (12, 6, ["x3", "y1", "y2"], ["y3", "x1", "x2"])
        slots = {"A": (0, 1, 5), "B": (2, 3, 4), "BT": (2, 3, 4), "AT": (5, 6, 1)}
        for invalid in ({}, dict(slots, extra=()), dict(slots, A=(0, 1)),
                        dict(slots, A=(False, 1, 5)), dict(slots, BT=(2, 3, 7))):
            with self.assertRaises(CircuitSpecError):
                schedule_bb_9tick(*args, slot_table=invalid)

    def test_import_refusal_reasons(self):
        tx = (0, 1, 5, 2, 3, 4)
        tz = (2, 3, 4, 5, 6, 0)
        for bad in (tx[:-1], (False,) + tx[1:], (7,) + tx[1:], (1,) + tx[1:]):
            with self.assertRaisesRegex(CircuitSpecError, "six distinct slots"):
                import_tropidist_bb6_slots(bad, tz)
        with self.assertRaisesRegex(CircuitSpecError, "overlap"):
            import_tropidist_bb6_slots(tx, (0, 3, 4, 5, 6, 1))
        with self.assertRaisesRegex(CircuitSpecError, "overlap"):
            import_tropidist_bb6_slots(tx, (6, 3, 4, 5, 2, 0))
        with self.assertRaisesRegex(CircuitSpecError, "commutation ordering"):
            import_tropidist_bb6_slots((5, 1, 6, 3, 2, 4), (2, 3, 4, 0, 1, 5))

    def test_invalid_input_rejected(self):
        for tx, tz in [((0, 0, 1, 2, 3, 4), (0, 1, 2, 3, 4, 5)),
                       ((5, 1, 6, 3, 2, 4), (2, 3, 4, 0, 1, 5))]:
            with self.assertRaises(CircuitSpecError):
                import_tropidist_bb6_slots(tx, tz)

if __name__ == '__main__':
    unittest.main()
