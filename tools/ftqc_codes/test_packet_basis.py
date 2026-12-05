"""Tests for CSS CPM-PP frontier codes, APM+CRT verifier, packet_basis, and APM orbit inference."""
import unittest

from . import basis, certify, codes, families_highrate, gf2, orbit_minweight, packet_basis, symmetry


class TestUltraHighRateCSS(unittest.TestCase):
    def test_cpm_pp_frontier_codes_commute_and_params(self):
        expected = [
            ("pp104", 104, 30),
            ("pps110a", 110, 8),
            ("pp160", 160, 68),
            ("pp180", 180, 42),
            ("pp184", 184, 50),
            ("pp232", 232, 62),
            ("pp248", 248, 66),
            ("pp256", 256, 68),
            ("pp276", 276, 98),
            ("pp576", 576, 148),
        ]
        for spec, exp_n, exp_k in expected:
            c = codes.load(spec)
            self.assertEqual(c.n, exp_n)
            self.assertTrue(c.commutes())
            k = c.n - gf2.rank(c.hx) - gf2.rank(c.hz)
            self.assertEqual(k, exp_k, f"{spec}: k={k} != {exp_k}")
            gens = orbit_minweight.infer_default_automorphisms(c)
            self.assertIsNotNone(gens)
            for g in gens:
                symmetry.verify_code_automorphism(c, g)

    def test_load_cpm_text_roundtrip_and_refusal(self):
        c104 = families_highrate.pp104_30()
        ex = c104.meta["cpm_pp"]["ex_shifts"]
        ez = c104.meta["cpm_pp"]["ez_shifts"]
        flat = " ".join(str(v) for row in ex + ez for v in row)
        text = f"CPM_CSS_V1 PP104_rt 13 8 3 3\n{flat}\n"
        c_rt = families_highrate.load_cpm_text(text)
        self.assertEqual(c_rt.sha256(), c104.sha256())
        with self.assertRaises(codes.SpecError):
            families_highrate.load_cpm_text("BAD_HEADER 13 8 3 3 0")

    def test_apm_crt_table_e1_and_automorphisms(self):
        cases = [
            ("apm2304_i1", 2304, 1156, "Z_32 x Z_2", 2),
            ("apm2304_i2", 2304, 1156, "Z_64", 1),
        ]
        for spec, exp_n, exp_k, exp_struct, exp_ngens in cases:
            c = codes.load(spec)
            self.assertEqual(c.n, exp_n)
            self.assertTrue(c.commutes())
            k = c.n - gf2.rank(c.hx) - gf2.rank(c.hz)
            self.assertEqual(k, exp_k)
            self.assertEqual(c.meta["apm"]["crt_structure"], exp_struct)
            gens = orbit_minweight.infer_default_automorphisms(c)
            self.assertEqual(len(gens), exp_ngens)
            for g in gens:
                symmetry.verify_code_automorphism(c, g)

        # Verify P=384 CRT structure directly (fast without full 4608 GF(2) rank)
        c4608_1 = families_highrate.apm4608_2308_i1()
        self.assertEqual(c4608_1.meta["apm"]["crt_structure"], "Z_64 x Z_2")
        c4608_2 = families_highrate.apm4608_2308_i2()
        self.assertEqual(c4608_2.meta["apm"]["crt_structure"], "Z_128")

        # Negative control: corrupt claimed_sigma by swapping two entries -> must refuse!
        f_aff = c4608_2.meta["apm"]["f_affine"]
        g_aff = c4608_2.meta["apm"]["g_affine"]
        info = families_highrate.verify_apm_crt_linearization(384, f_aff, g_aff)
        bad_sigma = list(info["sigma"])
        bad_sigma[0], bad_sigma[1] = bad_sigma[1], bad_sigma[0]
        with self.assertRaises(certify.Refusal):
            families_highrate.verify_apm_crt_linearization(384, f_aff, g_aff, claimed_sigma=bad_sigma)

    def test_packet_profile_pp184_matches_paper2_eq39(self):
        c184 = codes.load("pp184")
        prof = packet_basis.cpm_packet_profile(c184)
        self.assertTrue(prof["semisimple"])
        self.assertEqual(prof["k"], 50)
        self.assertEqual(prof["regular_rank"], 2)
        self.assertEqual(prof["regular_logicals"], 46)
        self.assertEqual(prof["residual_logicals"], 4)
        degs = [p["deg"] for p in prof["packets"]]
        mults = [p["logical_multiplicity"] for p in prof["packets"]]
        self.assertEqual(degs, [1, 11, 11])
        self.assertEqual(mults, [6, 2, 2])

    def test_packet_canonical_basis_odd_and_even_p(self):
        for spec in ("pp104", "pps110a", "pp184", "pp248", "pp256"):
            c = codes.load(spec)
            rcpt = packet_basis.cpm_packet_canonical_basis(c, dress=True, max_dress_passes=2)
            basis.verify_basis_receipt(c, rcpt)
            self.assertEqual(rcpt["k"], c.n - gf2.rank(c.hx) - gf2.rank(c.hz))

    def test_systematic_standard_form_valid_and_corrupt_refusal(self):
        c256 = codes.load("pp256")
        sf = packet_basis.cpm_systematic_standard_form(c256)
        self.assertEqual(sf["sx_blocks"], [0, 1, 2])
        self.assertEqual(sf["sz_blocks"], [3, 4, 5])
        self.assertEqual(sf["info_blocks"], [6, 7])
        self.assertEqual(sf["active_logicals"], 64)
        self.assertEqual(sf["residual_logicals"], 4)

        # Corrupt partition: too few X-pivot blocks -> must refuse!
        with self.assertRaises(certify.Refusal):
            packet_basis.cpm_systematic_standard_form(
                c256, sx_blocks=[0, 1], sz_blocks=[2, 3, 4], info_blocks=[5, 6, 7]
            )
        # PPS110A has J_X + J_Z = 10 = L -> no info orbits -> must refuse!
        with self.assertRaises(certify.Refusal):
            packet_basis.cpm_systematic_standard_form(codes.load("pps110a"))


if __name__ == "__main__":
    unittest.main()
