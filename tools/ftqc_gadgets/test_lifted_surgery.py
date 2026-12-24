"""Tests and frozen Phase 3 /planted-truth controls (B3-b, B3-c) for lifted_surgery."""

import unittest

from ftqc_extractors import lifted_surgery


class LiftedSurgeryTests(unittest.TestCase):
    def test_mitten_interfaces_and_pinnacle_four_seed(self) -> None:
        for cname, exp_k in (("mitten150", 29), ("mitten200", 39)):
            for iface in ("I_B", "I_H", "I_F"):
                res = lifted_surgery.build_mitten_interface_complex(cname, interface=iface, d_rep=3)
                self.assertTrue(res["stats"]["verified"])
                self.assertEqual(res["stats"]["k_merged"], exp_k)
                self.assertLessEqual(res["stats"]["max_check_weight"], lifted_surgery.MITTEN_INTERFACE_CAPS[iface])

        for cname in ("gb62", "gb126"):
            p4 = lifted_surgery.pinnacle_four_seed_schedule(cname)
            self.assertTrue(p4["verified"])
            self.assertTrue(p4["pauli_frame_cleaned"])

    def test_lifted_surgery_cones_o1_metacheck(self) -> None:
        for cname in ("na2bga_72", "radial90", "radial198", "gb210"):
            cone = lifted_surgery.build_lifted_surgery_cone(cname, d_rep=3, target_op="Z")
            self.assertTrue(cone["stats"]["verified"])
            self.assertEqual(cone["k_merged"], cone["k_original"] - 1)
            self.assertGreaterEqual(cone["stats"]["num_mx"], 1)

    def test_b3b_metacheck_closure_fail_and_clean_twin(self) -> None:
        """B3-b (`METACHECK-CLOSURE-FAIL`): flip 1 bit in M_X -> refused; clean twin passes."""
        cone = lifted_surgery.build_lifted_surgery_cone("radial90", d_rep=3, target_op="Z")
        clean_ok = lifted_surgery.verify_merged_surgery_complex(
            cone["n_merged"], cone["hx_merged"], cone["hz_merged"], metachecks_x=cone["metachecks_x"]
        )
        self.assertTrue(clean_ok["verified"])

        corrupted_mx = list(cone["metachecks_x"])
        corrupted_mx[0] ^= 1 << 0
        with self.assertRaises(lifted_surgery.LiftedSurgeryRefusal) as ctx:
            lifted_surgery.verify_merged_surgery_complex(
                cone["n_merged"], cone["hx_merged"], cone["hz_merged"], metachecks_x=corrupted_mx
            )
        self.assertEqual(ctx.exception.code, "METACHECK-CLOSURE-FAIL")

    def test_b3c_check_weight_cap_exceeded_and_clean_twin(self) -> None:
        """B3-c (`CHECK-WEIGHT-CAP-EXCEEDED`): inject extra support past declared cap -> refused; clean twin passes."""
        cone = lifted_surgery.build_lifted_surgery_cone("na2bga_72", d_rep=3, target_op="Z")
        cap = cone["stats"]["max_check_weight"]
        clean_ok = lifted_surgery.verify_merged_surgery_complex(
            cone["n_merged"], cone["hx_merged"], cone["hz_merged"], max_check_weight=cap
        )
        self.assertTrue(clean_ok["verified"])

        hx_bad = list(cone["hx_merged"])
        idx_max = max(range(len(hx_bad)), key=lambda i: hx_bad[i].bit_count())
        for q in range(cone["n_merged"]):
            if not ((hx_bad[idx_max] >> q) & 1):
                hx_bad[idx_max] |= 1 << q
                break
        with self.assertRaises(lifted_surgery.LiftedSurgeryRefusal) as ctx:
            lifted_surgery.verify_merged_surgery_complex(
                cone["n_merged"], hx_bad, cone["hz_merged"], max_check_weight=cap
            )
        self.assertEqual(ctx.exception.code, "CHECK-WEIGHT-CAP-EXCEEDED")


if __name__ == "__main__":
    unittest.main()
