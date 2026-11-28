import unittest

from ftqc_faults.carry_sources import advance, clean


class CutTests(unittest.TestCase):
    def test_cnot_direction_and_shared_source(self):
        start = advance(clean(3), [[('I', 0), ('I', 1), ('I', 2)]], 'first')
        end = advance(start, [[('CX', 0, 1), ('I', 2)]], 'second')
        self.assertEqual(end[1][0], {('first', 0, 0), ('first', 0, 1), ('second', 0, 0)})
        self.assertNotIn(('first', 0, 1), end[0][0])
        self.assertIn(('first', 0, 1), end[0][1])
        self.assertNotIn(('second', 0, 0), end[2][1])
        self.assertEqual(start[0][0], {('first', 0, 0)})

    def test_nonlinear_phase_reaches_other_legs(self):
        start = [(frozenset({'x'}), frozenset()), *clean(2)]
        end = advance(start, [[('CCZ', 0, 1, 2)]], 'cut')
        self.assertIn('x', end[2][1])
        self.assertIn('x', end[1][1])
        self.assertNotIn('x', end[1][0])
        self.assertNotIn('x', end[0][1])

    def test_h_t_and_source_namespace(self):
        start = [(frozenset(), frozenset({'z'}))]
        end = advance(start, [[('H', 0)], [('T', 0)]], 'service')
        self.assertTrue(all('z' in s for s in end[0]))
        with self.assertRaisesRegex(ValueError, 'source'):
            advance(end, [[('I', 0)]], 'service')

    def test_reject_incomplete_tick_or_unknown_gate(self):
        for tick in [[('I', 0)], [('H', 0), ('CX', 0, 1)], [('CCX', 0, 1, 2)]]:
            with self.assertRaises(ValueError):
                advance(clean(2), [tick], 'bad')
