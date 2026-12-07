"""Unit tests for `ftqc_codes.galois_qudits` (RSBB-1, P0, O1)."""

from __future__ import annotations

import unittest

from ftqc_codes import galois_qudits as gq
from ftqc_codes import gf2


class TestGaloisQudits(unittest.TestCase):
    def test_o1_cross_check_gf2ext(self) -> None:
        for s in (3, 4, 5, 6):
            res = gq.cross_check_gf2ext(s)
            self.assertTrue(res["matched_gf2ext"])

    def test_wills_s11_self_dual_normal_basis(self) -> None:
        f11 = gq.gf2s_field(11)
        self.assertEqual(f11.mod_poly, gq.WILLS_S11_POLY)
        gen, basis = f11.find_self_dual_normal_basis()
        self.assertEqual(gen, gq.WILLS_S11_NORMAL_GEN)
        self.assertEqual(len(basis), 11)
        self.assertTrue(f11.is_self_dual_basis(basis))
        self.assertTrue(f11.is_normal_self_dual(gen))

    def test_four_divides_s_impossibility_and_non_normal_self_dual(self) -> None:
        for s in (4, 8, 12):
            f = gq.gf2s_field(s)
            with self.assertRaisesRegex(ValueError, "SELF-DUAL-NORMAL-IMPOSSIBLE"):
                f.find_self_dual_normal_basis()
            sd = f.build_non_normal_self_dual_basis()
            self.assertEqual(len(sd), s)
            self.assertTrue(f.is_self_dual_basis(sd))

    def test_trace_dual_and_coords_roundtrip(self) -> None:
        f = gq.gf2s_field(6)
        pb = f.poly_basis()
        dual = f.trace_dual_basis(pb)
        for mu in range(6):
            for nu in range(6):
                self.assertEqual(f.trace(f.mul(pb[mu], dual[nu])), 1 if mu == nu else 0)
        for x in (0, 1, 7, 29, 63):
            bits = f.coords(x, pb, dual=dual)
            self.assertEqual(f.from_coords(bits, pb), x)
        vm = f.mul_matrix_V(5, pb, dual)
        self.assertEqual(gf2.rank(vm), 6)


if __name__ == "__main__":
    unittest.main()
