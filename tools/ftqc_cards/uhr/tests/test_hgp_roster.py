import unittest
from ftqc_codes import gf2
from ftqc_cards.uhr.uhr_cards import _hgp_cyclic_seed, UHR_ROSTER

class HgpRosterTests(unittest.TestCase):
    def test_dimensions_and_commutation(self):
        for name, n, offsets, k in [("HGP450", 15, (0, 3, 4), 32), ("HGP882", 21, (0, 1, 5), 50)]:
            code = _hgp_cyclic_seed(n, offsets, name)
            self.assertEqual(code.n, 2 * n * n)
            self.assertEqual(code.n - gf2.rank(code.hx) - gf2.rank(code.hz), k)
            self.assertEqual(UHR_ROSTER[name]["k"], k)
            self.assertTrue(all((x & z).bit_count() % 2 == 0 for x in code.hx for z in code.hz))
            self.assertFalse(all(((x ^ 1) & z).bit_count() % 2 == 0 for x in code.hx for z in code.hz))

    def test_invalid_seeds(self):
        for n, offsets in [(0, (0,)), (3, ()), (3, (0, 0)), (3, (0, 3)), (3, (-1, 0)), (3, (1, 2))]:
            with self.assertRaisesRegex(ValueError, "invalid cyclic check polynomial"):
                _hgp_cyclic_seed(n, offsets, "invalid")

if __name__ == "__main__":
    unittest.main()
