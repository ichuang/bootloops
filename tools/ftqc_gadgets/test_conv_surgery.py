"""Tests for ftqc_gadgets.conv_surgery (Maskara et al. chain-map convolution surgery)."""
import unittest

from ftqc_codes import certify, codes
from ftqc_gadgets import conv_surgery as cs


class TestConvSurgery(unittest.TestCase):
    def test_pp256_matches_table_v_and_addressable_study(self):
        from ftqc_extractors import addressable_surgery as asurg

        study = asurg.build_pp256_orbit_surgery_study()
        c256 = codes.load("pp256")
        st = cs.build_direct_starter(c256, pair_program=[(0, 1, 13)])
        self.assertTrue(st["faithfulness"]["faithful"])
        self.assertEqual(st["faithfulness"]["dim_J"], 34)
        self.assertEqual(st["faithfulness"]["dim_M"], 32)
        self.assertEqual(st["faithfulness"]["dim_M_res"], 2)
        self.assertEqual(st["faithfulness"]["spurious_logicals"], 0)

        cv = cs.spatial_convolve_starter(
            st, m=2, f_exps_list=[(0, 1, 3)], g_exps_list=[(0,)], name="PP256_Merged576"
        )
        self.assertEqual(cv["n_merged"], 576)
        self.assertEqual(cv["k_surviving"], 34)
        self.assertEqual(cv["prop3_dx_upper_witness"], 13)
        self.assertEqual(cv["merged_code"].sha256(), study["merged576_sha256"])

    def test_pp104_spatial_and_temporal_process_distance(self):
        c104 = codes.load("pp104")
        st = cs.build_direct_starter(c104, pair_program=[(0, 1, 5)])
        cv = cs.spatial_convolve_starter(st, m=2, f_exps_list=[(0, 1, 3)], g_exps_list=[(0,)])
        self.assertEqual(cv["n_merged"], 234)
        self.assertEqual(cv["k_surviving"], 15)
        self.assertEqual(cv["prop3_dx_upper_witness"], 13)

        tc_std = cs.build_temporal_fault_complex(cv["merged_code"], P=13, rounds=2, f_time_exps=(0,))
        tc_cnv = cs.build_temporal_fault_complex(cv["merged_code"], P=13, rounds=2, f_time_exps=(0, 1, 3))
        self.assertTrue(tc_std["chain_d1d2_zero_verified"])
        self.assertTrue(tc_cnv["chain_d1d2_zero_verified"])
        self.assertGreater(tc_cnv["single_seed_time_distance"], tc_std["single_seed_time_distance"])

        pd = cs.certify_process_distances(tc_cnv, target=7, max_nodes=80_000)
        self.assertGreaterEqual(pd["d_proc_lower"], 7)

    def test_negative_controls_fail_closed(self):
        c104 = codes.load("pp104")
        st = cs.build_direct_starter(c104, pair_program=[(0, 1, 5)])
        with self.assertRaises(certify.Refusal) as ctx1:
            cs.spatial_convolve_starter(st, m=2, f_exps_list=[(0, 1, 3)], g_exps_list=[(0, 1)])
        self.assertIn("NON-UNIT-CONVOLUTION-MAP", str(ctx1.exception))

        with self.assertRaises(certify.Refusal) as ctx2:
            cs.build_direct_starter(c104, pair_program=[(0, 1, 5)], drop_sz_blocks=[3])
        self.assertIn("DEF2-", str(ctx2.exception))

        with self.assertRaises(certify.Refusal) as ctx3:
            cs.parallel_magic_injection_bridge(c104, num_parallel_states=13, factory_kind="cultivation")
        self.assertIn("CULTIVATION-ESCAPE-GAP", str(ctx3.exception))

    def test_subgroup_tradeoff_and_certified_magic_bridge(self):
        c256 = codes.load("pp256")
        sg = cs.subgroup_programmability_tradeoff(c256)
        self.assertEqual([r["subgroup_index_s"] for r in sg["tradeoff_table"]], [1, 2, 4, 8, 16, 32])
        mb = cs.parallel_magic_injection_bridge(c256, num_parallel_states=16)
        self.assertTrue(mb["certified_exact"])
        self.assertEqual(mb["qubits_per_injected_state_exact"], "31/1")


if __name__ == "__main__":
    unittest.main()
