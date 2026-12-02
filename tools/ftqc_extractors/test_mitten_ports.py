"""Tests and frozen Phase 3 /planted-truth controls (P3-A, B3-a) for mitten_ports."""

import unittest

from ftqc_codes import codes, constructions, lp_mitten
from ftqc_extractors import mitten_ports


class MittenPortsTests(unittest.TestCase):
    def test_p3a_synthetic_square_invertible_nonabelian_lp(self) -> None:
        """P3-A: synthetic D_5 (|G|=10) 1x2x2x1 square-invertible LP exact commutation, delta pairing, orbit closure."""
        _g, _mp, L, R = lp_mitten.dihedral_x_cyclic_group(5, 1)
        c50 = constructions.group_lifted_product(
            10, L, R, [[[0, 1], [0, 1, 2]]], [[[0, 5]], [[0, 1, 3]]],
            mult_convention="hx_inv_left_hz_left", name="synth_d5_mitten"
        )
        basis = mitten_ports.canonical_group_logical_basis(c50)
        self.assertEqual(basis["group_size"], 10)
        self.assertTrue(basis["stats"]["verified"])

    def test_mitten_catalog_canonical_bases_and_ports(self) -> None:
        for cname, exp_g in (("mitten150", 30), ("mitten200", 40), ("mitten300", 60)):
            b = mitten_ports.canonical_group_logical_basis(cname)
            self.assertEqual(b["group_size"], exp_g)
            self.assertTrue(b["stats"]["verified"])

        c150 = codes.load("mitten150")
        si = c150.meta["construction"]["seed_inputs"]
        port = mitten_ports.lp_rep_magic_port(
            3, si["b"][0][0], si["group_size"], si["left_perms"], si["right_perms"]
        )
        self.assertTrue(port.commutes())
        self.assertEqual(port.n, 30 * (3 + 2))

        sp = mitten_ports.pinnacle_cyclic_seed_ports("gb62")
        self.assertEqual(sp["k"], 10)
        self.assertGreaterEqual(sp["seed_x_weights"][0], 6)

    def test_b3a_basis_pairing_corrupted_refused_and_clean_twin(self) -> None:
        """B3-a (`BASIS-PAIRING-CORRUPTED`): swap two non-identity Z_h labels -> refused; clean twin passes."""
        c150 = codes.load("mitten150")
        clean = mitten_ports.canonical_group_logical_basis(c150)
        self.assertTrue(mitten_ports.verify_canonical_basis(c150, clean)["verified"])

        corrupted = dict(clean)
        z_swapped = list(clean["z_bars"])
        ident = int(clean["identity"])
        idxs = [i for i in range(len(z_swapped)) if i != ident][:2]
        z_swapped[idxs[0]], z_swapped[idxs[1]] = z_swapped[idxs[1]], z_swapped[idxs[0]]
        corrupted["z_bars"] = z_swapped
        with self.assertRaises(mitten_ports.MittenPortRefusal) as ctx:
            mitten_ports.verify_canonical_basis(c150, corrupted)
        self.assertEqual(ctx.exception.code, "BASIS-PAIRING-CORRUPTED")


if __name__ == "__main__":
    unittest.main()
