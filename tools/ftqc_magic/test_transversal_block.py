"""Known answers, planted defects and second routes for transversal_block."""

from fractions import Fraction
import random
import unittest
from unittest import mock

from . import catalog
from . import transversal_block as tb

P = Fraction(1, 1000)


def _from_catalog(fac):
    return tb.TBlock(fac.name, fac.n, tuple(fac.output_rows), tuple(fac.check_rows))


class KnownAnswers(unittest.TestCase):
    def test_15_1_3(self):
        b = tb.punctured_rm_15_1_3()
        act = tb.logical_action(b)
        self.assertTrue(act["pure_T"] and act["untwisted_checks"])
        self.assertEqual(tb.verify_action_by_evaluation(b, act)["words_compared"], 32)
        self.assertEqual(tb.z_distance(b)["dZ"], 3)
        zs = tb.z_only_screen(b)
        self.assertEqual(tb.x_distance_from_enumerators(zs["full_span"], zs["check_span"]), 7)
        und = tb.macwilliams(zs["check_span"], 4, 15, 3)
        ok = tb.macwilliams(zs["full_span"], 5, 15, 3)
        self.assertEqual([a - g for a, g in zip(und, ok)], [0, 0, 0, 35])
        x, z = tb.min_max_x_checks(b), tb.min_max_z_checks(b)
        self.assertEqual((len(x), max(v.bit_count() for v in x)), (4, 8))
        self.assertEqual((len(z), max(v.bit_count() for v in z)), (10, 4))

    def test_closed_form_15(self):
        # Bravyi-Kitaev 2005: accepted = (1 + 15 (1-2p)^8) / 16 and
        # error = (1 - 15 (1-2p)^7 + 15 (1-2p)^8 - (1-2p)^15) / (2 (1 + 15 (1-2p)^8)).
        b = tb.punctured_rm_15_1_3()
        zs = tb.z_only_screen(b)
        ds = tb.depolarizing_screen(b, tb.logical_action(b))
        got = tb.evaluate_screen(b, zs, ds, P)["z_only"]
        q = 1 - 2 * P
        self.assertEqual(got["acceptance"], (1 + 15 * q**8) / 16)
        self.assertEqual(got["block_error"], (1 - 15 * q**7 + 15 * q**8 - q**15) / (2 * (1 + 15 * q**8)))

    def test_bravyi_haah_49(self):
        fac = catalog.build_bh_49_1_5_t()
        b = _from_catalog(fac)
        zs = tb.z_only_screen(b)
        und = tb.macwilliams(zs["check_span"], b.r, 49, 5)
        ok = tb.macwilliams(zs["full_span"], b.r + 1, 49, 5)
        self.assertEqual([a - g for a, g in zip(und, ok)], [0, 0, 0, 0, 0, 1411])

    def test_bravyi_haah_family_against_matrix_module(self):
        for k in (2, 4):
            fac = catalog.build_bh_3k_plus_8_t(k)
            b = _from_catalog(fac)
            zs = tb.z_only_screen(b)
            poly = fac.exact_error_polynomials_dp()
            und = tb.macwilliams(zs["check_span"], b.r, b.n, b.n)
            ok = tb.macwilliams(zs["full_span"], b.r + b.k, b.n, b.n)
            self.assertEqual(tuple(und), poly["accepted_weights"])
            self.assertEqual(tuple(ok), poly["trivial_weights"])
            # the Bravyi-Haah law (1 + 3k) p^2 is the error of one output, not of the block
            for w in zs["output_spans"]:
                self.assertEqual(und[2] - tb.macwilliams(w, b.r + 1, b.n, 2)[2], 3 * k + 1)


class SecondRoute(unittest.TestCase):
    def test_depolarizing_against_normalizer(self):
        for b in (tb.cube_8_3_2(), tb.punctured_rm_15_1_3()):
            ds = tb.depolarizing_screen(b, tb.logical_action(b))
            br = tb.normalizer_brute(b)
            for p in (P, Fraction(1, 7), Fraction(3, 4)):
                self.assertEqual(tb.dep_probability(ds["accept"], b.r, b.n, p), tb.poly_from_weights(br["accept"], b.n, p))
                self.assertEqual(tb.dep_probability(ds["good"], b.k + b.r, b.n, p), tb.poly_from_weights(br["good"], b.n, p))
                for t, w in zip(ds["good_output"], br["good_output"]):
                    self.assertEqual(tb.dep_probability(t, b.r + 1, b.n, p), tb.poly_from_weights(w, b.n, p))

    def test_full_depolarization_is_uniform(self):
        # at p = 3/4 every Pauli is equally likely: acceptance 2^(k-n)
        b = tb.punctured_rm_15_1_3()
        ds = tb.depolarizing_screen(b, tb.logical_action(b), marginals=False)
        self.assertEqual(tb.dep_probability(ds["accept"], b.r, b.n, Fraction(3, 4)), Fraction(1, 2**14))
        self.assertEqual(tb.dep_probability(ds["accept"], b.r, b.n, Fraction(0)), 1)

    def test_expansion(self):
        b = tb.cube_8_3_2()
        ds = tb.depolarizing_screen(b, tb.logical_action(b))
        for key, dim in (("accept", b.r), ("good", b.r + b.k)):
            c = tb.expand_in_p(ds[key], dim, b.n, b.n)
            self.assertEqual(sum(x * P**i for i, x in enumerate(c)), tb.dep_probability(ds[key], dim, b.n, P))

    def test_cube_and_rm64_gates(self):
        self.assertEqual(tb.logical_action(tb.cube_8_3_2())["CCZ_triples"], [(0, 1, 2)])
        act = tb.logical_action(tb.reed_muller_64_15_4())
        self.assertEqual(len(act["CCZ_triples"]), 15)  # perfect matchings of six variables
        self.assertEqual((act["T_wires"], act["CS_pairs"]), ([], []))


class LiftedCube(unittest.TestCase):
    """Parameters and weights printed in arXiv:2612.37575, Table III: [[80,3,4]], w_X / w_Z = 32 / 6."""

    def test_80_3_4(self):
        b = tb.lifted_cube_80_3_4()
        act = tb.logical_action(b)
        self.assertEqual((b.n, b.k, act["CCZ_triples"], act["clean_outputs"]), (80, 3, [(0, 1, 2)], True))
        self.assertEqual(tb.z_distance(b)["dZ"], 4)
        self.assertEqual(max(v.bit_count() for v in tb.min_max_x_checks(b, 2)), 32)
        self.assertEqual(max(v.bit_count() for v in tb.min_max_z_checks(b, 8, 2)), 6)

    def test_120_and_160_act_as_ccz(self):
        for f, n in ((tb.lifted_cube_120_3_6, 120), (tb.lifted_cube_160_3_6, 160)):
            b = f()
            act = tb.logical_action(b)
            self.assertEqual((b.n, b.k, act["CCZ_triples"], act["clean_outputs"]), (n, 3, [(0, 1, 2)], True))

    def test_wrong_native_ccz_is_rejected(self):
        with self.assertRaises(tb.BlockRefusal):
            tb.logical_action(tb.lifted_cube("bad", *tb._LIFTED_S1, lambda h: [((0, h), (1, h + 2), (2, h + 1))]))


class TwistedChecks(unittest.TestCase):
    """[[35,3,3]] (row 35.3.3.b of the master catalogue): no T power pattern keeps the X checks."""

    BLOCK = tb.TBlock(
        "35_3_3", 35,
        (0x181fe619, 0x181f98a4, 0x78142),
        (0x355565145,
         0x5c4456596,
         0x666678618,
         0x7878607e0,
         0x7f807f800,
         0x7fff80000),
    )

    def test_twisted_checks_stabilize_the_state(self):
        b = self.BLOCK
        act = tb.logical_action(b)
        self.assertTrue(act["pure_T"])
        self.assertFalse(act["untwisted_checks"])
        words = [0] + tb.words_up_to(b.rows, b.n, b.n)
        self.assertEqual(len(words), 512)
        plain = 0
        for s in tb.min_max_x_checks(b, 5):
            z = tb.twisted_check_zpart(b, act["powers"], s)
            self.assertEqual(z & ~s, 0)  # same support, so same weight
            self.assertTrue(tb.verify_check_stabilizes(b, act["powers"], s, z, words))
            self.assertFalse(tb.verify_check_stabilizes(b, act["powers"], s, z ^ 1, words))
            plain += tb.verify_check_stabilizes(b, act["powers"], s, 0, words)
        self.assertLess(plain, b.r)


class PlantedDefects(unittest.TestCase):
    def test_every_single_bit_flip_is_rejected(self):
        b = tb.punctured_rm_15_1_3()
        seen = 0
        for i in range(5):
            for c in range(15):
                rows = list(b.rows)
                rows[i] ^= 1 << c
                with self.assertRaises(tb.BlockRefusal):
                    tb.logical_action(tb.TBlock("bad", 15, tuple(rows[:1]), tuple(rows[1:])))
                seen += 1
        self.assertEqual(seen, 75)

    def test_wrong_claimed_action_is_rejected(self):
        b = tb.punctured_rm_15_1_3()
        act = tb.logical_action(b)
        act["powers"] = [act["powers"][0] ^ 2] + act["powers"][1:]
        with self.assertRaises(tb.BlockRefusal):
            tb.verify_action_by_evaluation(b, act)

    def test_dependent_rows_are_rejected(self):
        with self.assertRaises(tb.BlockRefusal):
            tb.TBlock("dep", 4, (0b1111,), (0b0011, 0b1100))


class LinearAlgebra(unittest.TestCase):
    def test_solve_and_subcode(self):
        rng = random.Random(3)
        for _ in range(200):
            n = rng.randint(1, 12)
            x = rng.getrandbits(n)
            eqs = [(m, (m & x).bit_count() & 1) for m in (rng.getrandbits(n) for _ in range(rng.randint(1, 14)))]
            y = tb.solve(eqs)
            self.assertTrue(all((m & y).bit_count() & 1 == r for m, r in eqs))
            rows = [rng.getrandbits(n) for _ in range(4)]
            sup = rng.getrandbits(n)
            basis = []
            for v in rows:
                if tb.rank(basis + [v]) > len(basis):
                    basis.append(v)
            want = {v for v in tb.words_up_to(basis, n, n) if not v & sup} if basis else set()
            sub = tb.subcode_vanishing_on(basis, sup)
            got = set(tb.words_up_to(sub, n, n)) if sub else set()
            self.assertEqual(got, want)
        self.assertIsNone(tb.solve([(3, 1), (3, 0)]))


class SmallCases(unittest.TestCase):
    """Small blocks made so that one rule at a time decides."""

    def test_phase_polynomial_on_random_blocks(self):
        rng = random.Random(5)
        for _ in range(60):
            n, m = rng.randint(3, 9), rng.randint(2, 3)
            rows = []
            while len(rows) < m:
                v = rng.getrandbits(n)
                if tb.rank(rows + [v]) > len(rows):
                    rows.append(v)
            powers = [rng.choice((1, 3, 5, 7)) for _ in range(n)]
            pp = tb.phase_polynomial(tb.TBlock("random", n, tuple(rows), ()), powers)
            for x in range(1 << m):
                on = lambda *t: all(x >> i & 1 for i in t)
                word = 0
                for i in range(m):
                    word ^= rows[i] * (x >> i & 1)
                want = sum(w for c, w in enumerate(powers) if word >> c & 1)
                got = sum(a for i, a in enumerate(pp["lin"]) if on(i)) + sum(q for t, q in pp["quad"].items() if on(*t))
                self.assertEqual((got + 4 * sum(on(*t) for t in pp["cubic"]) - want) % 8, 0)

    def test_refusals_name_the_rule(self):
        for g1, g0, words in (((), (0b111,), "odd weight"), ((0b0001,), (0b0011,), "odd overlap"),
                              ((0b0011, 0b0110), (0b1111,), "odd triple overlap")):
            with self.assertRaisesRegex(tb.BlockRefusal, words):
                tb._check_generalized_triorthogonal(tb.TBlock("bad", 4, g1, g0))
        with self.assertRaisesRegex(tb.BlockRefusal, "out of range or non-integer row"):
            tb.TBlock("zero", 4, (0,), (0b1111,))
        with self.assertRaisesRegex(tb.BlockRefusal, "repeated wire"):
            tb.block_from_columns("twice", 1, 1, [[0, 0], [1]])
        with self.assertRaises(tb.BlockRefusal):
            tb.depolarizing_screen(tb.cube_8_3_2(), {"untwisted_checks": False, "CCZ_triples": [(0, 1, 2)]})

    def test_powers_cancel_linear_and_output_terms(self):
        four = tb.TBlock("four", 4, (), (0b1111,))
        self.assertEqual(sum(tb.untwisting_powers(four)) % 8, 0)
        pair = tb.TBlock("pair", 3, (0b011, 0b111), ())
        self.assertEqual(tb.phase_polynomial(pair, tb.untwisting_powers(pair, clean_outputs=True))["quad"], {})
        self.assertNotEqual(tb.phase_polynomial(pair, tb.untwisting_powers(pair))["quad"], {})

    def test_reported_gate(self):
        cs = tb.logical_action(tb.TBlock("cs", 5, (0b00111, 0b11001), ()))
        self.assertEqual((cs["T_wires"], cs["CS_pairs"], cs["pure_T"]), ([0, 1], [(0, 1)], False))
        act = tb.logical_action(tb.punctured_rm_15_1_3())
        self.assertEqual((act["n_T"], act["n_Tdag"]), (15, 0))

    def test_word_by_word_route(self):
        b = tb.punctured_rm_15_1_3()
        act = tb.logical_action(b)
        cols = [sum((row >> c & 1) << i for i, row in enumerate(b.rows)) for c in range(b.n)]
        self.assertEqual(tb._verify_action_python(b, act, range(32), cols)["mismatches"], 0)
        with self.assertRaises(tb.BlockRefusal):
            tb._verify_action_python(b, {**act, "powers": [3] + act["powers"][1:]}, range(32), cols)
        self.assertFalse(tb.verify_check_stabilizes(b, [1] * 15, 1, 0, [0]))  # X alone on a T state is not Hermitian

    def test_shards_partition_the_span(self):
        b = tb.punctured_rm_15_1_3()
        full = tb.weight_enumerator(b.rows, 15)
        with mock.patch.object(tb, "_CHUNK_BITS", 2):
            parts = [tb.weight_enumerator(b.rows, 15, (i, 3)) for i in range(3)]
        self.assertEqual([sum(v) for v in zip(*parts)], full)

    def test_rates_are_conditional_and_ordered(self):
        q = lambda a, b: Fraction(a, b)
        self.assertEqual(tb._rates(q(1, 2), q(1, 4), [q(3, 8)]),
                         {"acceptance": q(1, 2), "block_error": q(1, 2), "output_errors": [q(1, 4)]})
        for acc, good, out in ((q(1, 2), q(3, 4), []), (q(1, 2), q(1, 4), [q(1, 8)])):
            with self.assertRaises(AssertionError):
                tb._rates(acc, good, out)

    def test_distances_skip_stabilizers(self):
        b = tb.punctured_rm_15_1_3()  # a copy of qubit 0 adds a Z stabilizer of weight 2
        two = [tuple(r | (r & 1) << 15 for r in rows) for rows in (b.g1, b.g0)]
        got = tb.z_distance(tb.TBlock("copied", 16, *two))
        self.assertEqual((got["dZ"], sum(two[0][0] >> c & 1 for c in got["witness"]) % 2), (3, 1))
        self.assertEqual(tb.x_distance_from_enumerators([1, 0, 3, 0, 5], [1, 0, 3, 0, 1]), 4)

    def test_check_stats(self):
        got = tb.check_stats([0b0011, 0b1110], 4)
        self.assertEqual((got["count"], got["max_weight"], got["max_qubit_degree"]), (2, 3, 2))
        self.assertEqual((got["weight_distribution"], got["qubit_degree_distribution"]), ({"2": 1, "3": 1}, {"1": 3, "2": 1}))


if __name__ == "__main__":
    unittest.main()
