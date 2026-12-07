"""Unit and planted-truth tests (P0-P2, P4, Remark 13/22) for `ftqc_codes.quantum_rs`."""

from __future__ import annotations

import ast
import unittest
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path

from ftqc_codes import galois_qudits as gq
from ftqc_codes import gf2
from ftqc_codes import quantum_rs as qrs


class TestQuantumRS(unittest.TestCase):
    def test_p0_appendix_g_and_gl4_inhomogeneous(self) -> None:
        # 1. Wills Appendix G [[5,1,3]]_{2048} -> [[55,11,>=3]]_2
        res11 = qrs.canonical_rs_code(11, 5, 3, basis_mode="self_dual")
        self.assertEqual(res11["k_binary"], 11)
        self.assertEqual(res11["ranks"], (22, 22))
        self.assertTrue(res11["code"].commutes())

        # 2. s=4 inhomogeneous GL_4(F_2) per-block column bases + distinct global (E, F)
        f4 = gq.gf2s_field(4)
        poly4 = f4.poly_basis()
        ms = [
            [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
            [[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
            [[1, 0, 1, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 0, 0, 1]],
            [[1, 0, 0, 1], [0, 1, 1, 0], [0, 0, 1, 1], [0, 0, 0, 1]],
            [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 1, 0, 0]],
        ]
        b_list = []
        for mat in ms:
            b = []
            for row in mat:
                val = 0
                for j, bit in enumerate(row):
                    if bit:
                        val ^= poly4[j]
                b.append(val)
            b_list.append(b)
        bt_list = [f4.trace_dual_basis(b) for b in b_list]
        lx, lz, _ = qrs.build_grs_check_matrices(f4, [1, 2, 3, 4, 5], [1, 2, 5, 7, 11], 3)
        res4 = qrs.binarize_quantum_rs(f4, lx, lz, b_list, bt_list, b_list[2], b_list[4])
        self.assertEqual(res4["k_binary"], 4)
        self.assertTrue(res4["code"].commutes())
        # Non-dual pairing must fail loudly
        with self.assertRaisesRegex(ValueError, "INVALID-RSBB-BASES"):
            qrs.binarize_quantum_rs(f4, lx, lz, b_list, b_list, b_list[2], b_list[4])

    def test_p1_small_field_mds_exact_match(self) -> None:
        self.assertEqual([qrs.mds_weight_enumerator(w, 5, 3, 8) for w in range(6)], [1, 0, 0, 70, 175, 266])
        self.assertEqual([qrs.mds_weight_enumerator(w, 6, 3, 8) for w in range(7)], [1, 0, 0, 140, 525, 1596, 1834])
        # Theorem 4.4 vs Wills Eq. 103 on [10,2,9]_11 (exhaustive weight-5 witness)
        w9 = qrs.mds_weight_enumerator(9, 10, 9, 11)
        w10 = qrs.mds_weight_enumerator(10, 10, 9, 11)
        self.assertEqual(qrs.mds_collision_numerator(5, 5, 10, 9, 11), (126 + 630 * 9) * w9 + 252 * w10)

    def test_p2_correlated_intrablock_weight_and_ls_vs_ind(self) -> None:
        # Under maximally correlated intra-block weight-11/12 binary errors in <= t=1 blocks of [[5,1,3]]_2048,
        # Tier-1 RS still sees weight-1 qudit error <= t and succeeds deterministically, whileLS >= Ind for t+1=2
        p = Fraction(1, 100)
        e_ind = qrs.rs_tier1_space_failure(5, 3, p, noise_model="IID-Dep")
        e_ls = qrs.rs_tier1_space_failure(5, 3, p, noise_model="LS")
        self.assertEqual(e_ind, Fraction(1225187, 1250000000))
        self.assertEqual(e_ls, Fraction(1, 1000))
        self.assertGreater(e_ls, e_ind)

    def test_p4_all_orders_tails_even_r_and_remark13_22(self) -> None:
        p = Fraction(1, 10)
        exact_ind = qrs.rs_tier1_space_failure(5, 3, p, noise_model="IID-Dep")
        lead_only = comb(5, 2) * (p ** 2) * ((1 - p) ** 3)
        self.assertGreater(exact_ind, lead_only)

        # Even-r tie threshold must be >= ceil(r/2)
        with self.assertRaisesRegex(ValueError, "TIMELIKE-TIE-UNSOUND"):
            qrs.rs_tier1_timelike_failure(2, p, strict_gt_on_even=True)
        self.assertEqual(qrs.rs_tier1_timelike_failure(2, p), Fraction(19, 100))

        # Symmetric Remark 22 per-symbol envelope covers adversarial Check-1 1{mu=nu^-1} on d=2, M=1, q=4
        p_s = Fraction(1, 100)
        env1 = qrs.hardened_per_symbol_env([{1: p_s}, {3: p_s}, {2: p_s}], 4)
        self.assertEqual(env1, 3 * p_s)
        self.assertGreaterEqual(qrs.hardened_tlf3_bound(2, 1, 4, env1), Fraction(1, 10000))

        # Widened Remark 13 strictly dominates old truncated form
        p_cons, p_cat = Fraction(1, 50), Fraction(1, 10)
        widened = qrs.hardened_remark13_bound(3, 1, p_cons, p_cat)
        old = qrs.binom_tail_exact(3, 2, p_cons) + (1 - (1 - p_cons) ** 2) * (1 - (1 - p_cat) ** 2)
        self.assertGreater(widened, old)
        self.assertEqual(qrs.hardened_remark13_bound(3, 1, p_cons, Fraction(0, 1)), qrs.binom_tail_exact(3, 2, p_cons))

    def test_zero_float_ast(self) -> None:
        root = Path(__file__).resolve().parent
        for mod_name in ("galois_qudits.py", "quantum_rs.py"):
            tree = ast.parse((root / mod_name).read_text(encoding="utf-8"), filename=mod_name)
            bad = [
                n.lineno
                for n in ast.walk(tree)
                if (isinstance(n, ast.Constant) and isinstance(n.value, float))
                or (isinstance(n, ast.Name) and n.id == "float")
            ]
            self.assertEqual(bad, [], f"{mod_name} contains float AST nodes at {bad}")


if __name__ == "__main__":
    unittest.main()
