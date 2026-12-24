"""Unit tests for `season0_hgp1_rebuild_and_reproduce_2026_12_20`."""

from __future__ import annotations

import ast
import importlib.util
import unittest
from pathlib import Path
from unittest import mock

HAS_NX = importlib.util.find_spec("networkx") is not None
if HAS_NX:
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.canonical_cert import (
        certify_canonical_extractor,
        certify_single_column_thm17_sat,
    )
HAS_STIM = importlib.util.find_spec("stim") is not None
if HAS_STIM:
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.circuit_builder import (
        build_memory_circuit,
        build_surgery_circuit,
        export_three_zone_memory_context,
    )
from season0_hgp1_rebuild_and_reproduce_2026_12_20.codes import (
    CYCLIC_HGP_SPECS,
    P1_EQ89_TERMS,
    build_cyclic_hgp,
    logical_pauli_masks,
    pauli_weight,
)
from ftqc.testing import needs_cadical
if HAS_NX:
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.extractor_builder import (
        MergedCheck,
        _verify_all_commute,
        build_full_extractor,
        build_merged_checks_for_pauli,
    )


def _p1_terms_mapped() -> dict[int, str]:
    perm = [((q % 5) * 5 + (q // 5)) for q in range(25)] + list(range(25, 50))
    return {perm[q]: p for q, p in P1_EQ89_TERMS.items()}


class TestSeason0HGP1(unittest.TestCase):
    @unittest.skipUnless(HAS_NX, "networkx not installed")
    def test_codes_and_table1_dimensions(self) -> None:
        for key, spec in CYCLIC_HGP_SPECS.items():
            c = build_cyclic_hgp(key)
            ext = build_full_extractor(c)
            self.assertTrue(ext.keep_info_z_coupler)
            self.assertEqual(c.n_data, 2 * spec["n_c"] * spec["n_c"])
            self.assertEqual(c.k_log, 2 * spec["k_c"] * spec["k_c"])
            self.assertEqual(ext.n_ext_total_eq88, spec["eq88_extractor_qubits"])
            self.assertEqual(ext.bell_split_count, spec["bell_ancillas"])
            self.assertEqual(ext.n_tot_with_bell, spec["table1_ntot"])
            self.assertEqual(ext.lambda_g, 4)
        c450 = build_cyclic_hgp("hgp450")
        ext_with = build_full_extractor(c450, keep_info_z_coupler=True)
        ext_without = build_full_extractor(c450, keep_info_z_coupler=False)
        self.assertNotEqual(ext_with.degree_hist, ext_without.degree_hist)

    @unittest.skipUnless(HAS_NX, "networkx not installed")
    def test_p1_weight_197_and_commutation(self) -> None:
        c882 = build_cyclic_hgp("hgp882")
        ext = build_full_extractor(c882, keep_info_z_coupler=True)
        terms = _p1_terms_mapped()
        px, pz = logical_pauli_masks(c882, terms)
        self.assertEqual(pauli_weight(px, pz), 197)
        with mock.patch(
            "season0_hgp1_rebuild_and_reproduce_2026_12_20.extractor_builder._verify_all_commute",
            wraps=_verify_all_commute,
        ) as spy_commute:
            build_merged_checks_for_pauli(ext, px, pz, verify=True)
            spy_commute.assert_called_once()
        with self.assertRaises(AssertionError):
            _verify_all_commute([
                MergedCheck(label="X0", kind="VX", x_mask=1, z_mask=0),
                MergedCheck(label="Z0", kind="VZ", x_mask=0, z_mask=1),
            ])
        with self.assertRaises((ValueError, AssertionError)):
            build_merged_checks_for_pauli(ext, px ^ 1, pz, verify=True)

    @unittest.skipUnless(HAS_STIM, "stim not installed")
    def test_memory_and_surgery_stim_determinism_hgp450(self) -> None:
        c450 = build_cyclic_hgp("hgp450")
        ext = build_full_extractor(c450, keep_info_z_coupler=True)
        mem = build_memory_circuit(c450, n_rounds=2, p=0.001, idle_mode="paper", verify_dem=True)
        self.assertEqual(mem.num_observables, 32)
        surg0, _ = build_surgery_circuit(ext, {0: "Y", 1: "X"}, n_rounds=2, p=0.0, verify_dem=True)
        d0, o0 = surg0.compile_detector_sampler().sample(shots=8, separate_observables=True)
        self.assertFalse(d0.any())
        self.assertFalse(o0.any())

    @unittest.skipUnless(HAS_STIM, "stim not installed")
    def test_three_zone_export(self) -> None:
        c450 = build_cyclic_hgp("hgp450")
        tz = export_three_zone_memory_context(c450, r_in=2, r_inst=2, r_out=2)
        self.assertEqual(tz["cnot_ticks_per_round"], 9)
        self.assertEqual(tz["k_log"], 32)

    def test_zero_float_and_div_hygiene(self) -> None:
        pkg_dir = Path(__file__).resolve().parent.parent
        for fn in ("__init__.py", "codes.py", "extractor_builder.py", "canonical_cert.py"):
            src = (pkg_dir / fn).read_text(encoding="utf-8")
            tree = ast.parse(src, filename=fn)
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                    self.fail(f"{fn}:{getattr(node, 'lineno', 0)} float/complex literal forbidden")
                if isinstance(node, ast.Div):
                    self.fail(f"{fn}:{getattr(node, 'lineno', 0)} ast.Div forbidden")

    @unittest.skipUnless(HAS_NX, "networkx not installed")
    @needs_cadical
    def test_canonical_cert_hgp450_and_negative_control(self) -> None:
        c450 = build_cyclic_hgp("hgp450")
        ext = build_full_extractor(c450, keep_info_z_coupler=True)
        cert = certify_canonical_extractor(ext, run_ftqc_extractors_cross_check=True)
        self.assertEqual(cert["status"], "proved")
        self.assertEqual(cert["fault_distance_lower"], 8)
        disc_edges = [e for e in ext.edges if e[0] != 0 and e[1] != 0]
        bad = certify_single_column_thm17_sat(c450, disc_edges, target_d=8)
        self.assertEqual(bad["status"], "counterexample")


if __name__ == "__main__":
    unittest.main()
