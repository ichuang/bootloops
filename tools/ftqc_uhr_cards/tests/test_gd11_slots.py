import unittest
from ftqc_uhr_cards.schedules import schedule_bb_9tick, import_tropidist_bb6_slots
from ftqc_uhr_cards.circuit_ir import CircuitSpecError
from ftqc_decoders.decimal_bounds import RefusalError

class SlotTableTests(unittest.TestCase):
    def test_original_slots_preserve_layers(self):
        args = (12, 6, ['x3', 'y1', 'y2'], ['y3', 'x1', 'x2'])
        default = schedule_bb_9tick(*args)
        explicit = schedule_bb_9tick(*args, slot_table={'A': (0, 1, 5), 'B': (2, 3, 4), 'BT': (2, 3, 4), 'AT': (5, 6, 1)})
        self.assertEqual(default, explicit)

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

    def test_invalid_input_rejected(self):
        for tx, tz in [((0, 0, 1, 2, 3, 4), (0, 1, 2, 3, 4, 5)),
                       ((5, 1, 6, 3, 2, 4), (2, 3, 4, 0, 1, 5))]:
            with self.assertRaises(CircuitSpecError):
                import_tropidist_bb6_slots(tx, tz)

if __name__ == '__main__':
    unittest.main()
