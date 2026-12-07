"""Planted-truth controls, deliberate-break detectors, and catalog tests for lp_mitten."""

import os
import unittest

from ftqc_codes import certify, cnf, codes, gf2, lp_mitten, minweight, orbit_minweight, sat, symmetry


def _d5_direct_perm_matrices():
    """Independent reference builder for D5 multiplication (order 10) without touching lp_mitten."""
    elems = [(s, r) for s in range(2) for r in range(5)]
    idx = {e: i for i, e in enumerate(elems)}

    def mul(g, h):
        return ((g[0] + h[0]) % 2, ((g[1] * (-1 if h[0] else 1)) + h[1]) % 5)

    L = [[idx[mul(g, h)] for h in elems] for g in elems]
    R = [[idx[mul(h, g)] for h in elems] for g in elems]
    return idx, L, R


class LPMittenTests(unittest.TestCase):
    def test_p1a_independent_d5_mitten_plant_and_clean_recovery(self):
        """P1-A: Independently constructed D5 1x2 weight-3 LP matches production lp_mitten."""
        _idx, L, R = _d5_direct_perm_matrices()
        inv = [next(y for y in range(10) if L[x][y] == 0) for x in range(10)]
        a0, a1 = [0, 1, 5], [0, 1, 6]
        b0, b1 = [0, 2, 8], [0, 1, 9]

        # Direct regular permutation convention matching group_lifted_product(hx_inv_left_hz_left):
        # H_X: L[g^{-1}][t] on A, R[g^{-1}][t] on B; H_Z: R[g][t] on B, L[g][t] on A.
        def lmat_row(supp):
            return [sum(1 << L[inv[g]][t] for g in supp) for t in range(10)]

        def lmat_row_star(supp):
            return [sum(1 << L[g][t] for g in supp) for t in range(10)]

        def rmat_row(supp):
            return [sum(1 << R[g][t] for g in supp) for t in range(10)]

        def rmat_row_star(supp):
            return [sum(1 << R[inv[g]][t] for g in supp) for t in range(10)]

        La0, La1 = lmat_row(a0), lmat_row(a1)
        La0s, La1s = lmat_row_star(a0), lmat_row_star(a1)
        Rb0, Rb1 = rmat_row(b0), rmat_row(b1)
        Rb0s, Rb1s = rmat_row_star(b0), rmat_row_star(b1)
        hx_ind = [La0[t] | (La1[t] << 20) | (Rb0s[t] << 40) for t in range(10)] + [
            (La0[t] << 10) | (La1[t] << 30) | (Rb1s[t] << 40) for t in range(10)
        ]
        hz_ind = [Rb0[t] | (Rb1[t] << 10) | (La0s[t] << 40) for t in range(10)] + [
            (Rb0[t] << 20) | (Rb1[t] << 30) | (La1s[t] << 40) for t in range(10)
        ]
        ref = codes.CSSCode("P1A-ref", 50, hx_ind, hz_ind)
        self.assertTrue(ref.commutes())

        prod = lp_mitten.mitten_code(a0, a1, b0, b1, L, R, name="P1A-prod")
        self.assertEqual(prod.n, 50)
        self.assertEqual(prod.hx, ref.hx)
        self.assertEqual(prod.hz, ref.hz)
        k_ref = 50 - gf2.rank(ref.hx) - gf2.rank(ref.hz)
        k_prod = prod.n - gf2.rank(prod.hx) - gf2.rank(prod.hz)
        self.assertEqual(k_prod, k_ref)
        self.assertGreaterEqual(k_prod, 10)

    def test_p1b_independent_cyclic_gb_plant(self):
        """P1-B: Synthetic l=7 cyclic GB code [[14, 6, 3]] exact recovery via Leg A and Leg G."""
        nG, L, R = lp_mitten.cyclic_group(7)
        c = lp_mitten._attach_2bga_perms(
            codes.bb(7, 1, ["x0", "x1", "x3"], ["x0", "x1", "x3"], name="P1B"),
            L, R, {"subfamily": "p1b"},
        )
        c.meta["two_block_ga"].update({"group_size": nG, "abelian": True, "a_elements": [0, 1, 3], "b_elements": [0, 1, 3]})
        self.assertTrue(c.commutes())
        k = c.n - gf2.rank(c.hx) - gf2.rank(c.hz)
        self.assertEqual((c.n, k), (14, 6))
        gens = orbit_minweight.infer_default_automorphisms(c)
        self.assertIsNotNone(gens)
        rx_g = orbit_minweight.orbit_min_weight(c, "d_x", gens, target=14)
        rx_a = minweight.min_weight(gf2.nullspace(c.hz, c.n), c.n, c.hx)
        self.assertEqual(rx_g["lower"], rx_a["lower"])
        self.assertEqual(rx_g["upper"], rx_a["upper"])

    def test_deliberate_break_controls_b1a_to_b1d(self):
        """B1-a..B1-d: Every Phase 1 detector fires loudly on single defects while clean twins pass."""
        _idx, L, R = _d5_direct_perm_matrices()
        clean = lp_mitten.mitten_code([0, 1, 5], [0, 1, 6], [0, 2, 8], [0, 1, 9], L, R, name="clean")
        self.assertTrue(clean.commutes())

        # B1-a: CSS-COMMUTATION-FAIL
        bad_comm = codes.CSSCode("bad_comm", clean.n, [clean.hx[0] ^ 1] + clean.hx[1:], clean.hz)
        self.assertFalse(bad_comm.commutes())

        # B1-b: SQUARE-INVERTIBILITY-FAIL (singular element all-rotations [0, 1, 2, 3, 4] in D5)
        inv_ok = lp_mitten.verify_square_invertible([0, 1, 6], [0, 1, 9], L, R)
        self.assertTrue(inv_ok["invertible"])
        with self.assertRaises(certify.Refusal) as ctx:
            lp_mitten.mitten_code([0, 1, 5], [0, 1, 2, 3, 4], [0, 2, 8], [0, 1, 9], L, R, name="singular")
        self.assertIn("SQUARE-INVERTIBILITY-FAILED", str(ctx.exception))

        # B1-c: GROUP-LAW-CORRUPTION
        bad_L = [list(row) for row in L]
        bad_L[1][2], bad_L[1][3] = bad_L[1][3], bad_L[1][2]
        with self.assertRaises(Exception):
            lp_mitten.mitten_code([0, 1, 5], [0, 1, 6], [0, 2, 8], [0, 1, 9], bad_L, R, name="bad_group")

        # B1-d: PLANTED-LOW-WEIGHT-LOGICAL (keep only 1 Z check -> weight-1 X word survives outside X stabilizers)
        gb30 = codes.load("gb30")
        dx_clean = minweight.min_weight(gf2.nullspace(gb30.hz, gb30.n), gb30.n, gb30.hx, target=4)
        self.assertEqual(dx_clean["lower"], 4)
        # Drop qubit 0 from single check or keep single check supported away from qubit 0:
        z_away = next(r for r in gb30.hz if not (r & 1))
        bad_dist = codes.CSSCode("gb30_low_w", gb30.n, gb30.hx, [z_away])
        self.assertTrue(bad_dist.commutes())
        dx_bad = minweight.min_weight(gf2.nullspace(bad_dist.hz, bad_dist.n), bad_dist.n, bad_dist.hx, target=4)
        self.assertEqual(dx_bad["upper"], 1)

    def test_centralizer_automorphisms_and_disjoint_distances(self):
        """Verify Leg G centralizer automorphisms and SAT/LRAT agreement on small benchmarks."""
        for name, exp_n, exp_k, exp_d in [("gb30", 30, 8, 4), ("gb62", 62, 10, 6), ("na2bga_72", 72, 8, 6)]:
            c = codes.load(name)
            self.assertEqual(c.n, exp_n)
            self.assertEqual(c.n - gf2.rank(c.hx) - gf2.rank(c.hz), exp_k)
            gens = orbit_minweight.infer_default_automorphisms(c)
            self.assertIsNotNone(gens, f"{name} missing inferred automorphisms")
            for g in gens:
                symmetry.verify_code_automorphism(c, g)
            rx = orbit_minweight.orbit_min_weight(c, "d_x", gens, target=exp_d + 1, max_nodes=200_000)
            self.assertEqual((rx["lower"], rx["upper"], rx["exact"]), (exp_d, exp_d, True))

        if sat.find_cadical():
            wdir = os.environ.get("FTQC_SAT_WORKDIR")
            import tempfile
            tmp_ctx = tempfile.TemporaryDirectory() if wdir is None else None
            work = wdir or tmp_ctx.name
            try:
                for cname, exp_d in [("gb30", 4), ("na2bga_72", 6)]:
                    c = codes.load(cname)
                    res_lt = sat.solve(cnf.for_quantity(c, "d_x", exp_d - 1), work, f"test_{cname}_lt", 30)
                    res_eq = sat.solve(cnf.for_quantity(c, "d_x", exp_d), work, f"test_{cname}_eq", 30)
                    self.assertEqual(res_lt[0], "unsat", cname)
                    self.assertEqual(res_eq[0], "sat", cname)
            finally:
                if tmp_ctx is not None:
                    tmp_ctx.cleanup()

    def test_all_named_catalog_codes_construct_and_commute(self):
        """Registered Pinnacle GB, Lifted Surgery, Oratomic LP, and Mitten codes build cleanly."""
        # Small/medium codes run exact (n, k, commutes) in default tier (~2s total);
        # n > 600 codes run exact k/rank only when FTQC_FULL_CATALOG=1 to keep default battery <= 20s.
        full = os.environ.get("FTQC_FULL_CATALOG") == "1"
        specs = [
            ("gb30", 30, 8), ("gb62", 62, 10), ("gb126", 126, 12), ("gb254", 254, 14), ("gb510", 510, 16),
            ("radial198", 198, 8), ("gb210", 210, 10), ("ghp882", 882, 48), ("bb144_lp3x3", 144, 12),
            ("na2bga_60", 60, 12), ("na2bga_72", 72, 8), ("na2bga_80", 80, 8),
            ("na2bga_84", 84, 4), ("na2bga_96", 96, 8), ("na2bga_216", 216, 12),
            ("bb_248", 248, 10), ("lp35_1122", 1122, 148),
            ("lp37_2610", 2610, 744), ("lp37_4350", 4350, 1224), ("lp37_5278", 5278, 1480),
            ("mitten150", 150, 30), ("mitten200", 200, 40), ("mitten300", 300, 60),
            ("mitten500", 500, 100), ("mitten540", 540, 108),
            ("mitten630", 630, 126), ("mitten780", 780, 156), ("mitten975", 975, 195),
            ("mitten_struct_300", 300, 60), ("mitten_struct_330", 330, 66),
            ("mitten_struct_600_14", 600, 120), ("mitten_struct_600_16", 600, 120),
            ("mitten_struct_840", 840, 168), ("abelian_lp560", 560, 112),
        ]
        for name, exp_n, exp_k in specs:
            if not full and exp_n > 600:
                continue
            c = codes.load(name)
            self.assertEqual(c.n, exp_n, name)
            self.assertTrue(c.commutes(), name)
            self.assertEqual(c.n - gf2.rank(c.hx) - gf2.rank(c.hz), exp_k, name)
            if name.startswith("mitten"):
                self.assertTrue(c.meta["mitten"]["square_invertible"]["invertible"], name)

        m150 = codes.load("mitten150")
        m150_gens = orbit_minweight.infer_default_automorphisms(m150)
        self.assertIsNotNone(m150_gens)
        for g in m150_gens:
            symmetry.verify_code_automorphism(m150, g)

    def test_def010_abelian_lp560_uniform_weight9_and_adjoint(self) -> None:
        """DEF-010: Table 13 abelian_lp560 has constant check weight 9 and B = A^*."""
        c = codes.load("abelian_lp560")
        self.assertEqual(c.n, 560)
        self.assertTrue(c.commutes())
        self.assertEqual(c.n - gf2.rank(c.hx) - gf2.rank(c.hz), 112)
        self.assertEqual({r.bit_count() for r in c.hx}, {9})
        self.assertEqual({r.bit_count() for r in c.hz}, {9})


if __name__ == "__main__":
    unittest.main()
