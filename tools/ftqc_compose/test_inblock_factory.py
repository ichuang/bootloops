"""Tests and frozen Phase 4 /planted-truth controls (`N4-a`, `B4-a`, `B4-b`) for inblock_factory."""

from __future__ import annotations

import ast
from fractions import Fraction
from pathlib import Path
import unittest

from ftqc_compose import inblock_factory
from ftqc_magic import get_catalog_factory


class InBlockFactoryTests(unittest.TestCase):
    def test_n4a_zero_error_single_unit_and_no_floats(self) -> None:
        """N4-a (`ZERO-ERROR-AND-SINGLE-UNIT`): zero-float AST, p=0 exact zero, 15-to-1 polynomial match."""
        src = Path(inblock_factory.__file__).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=inblock_factory.__file__)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                self.fail(f"Forbidden float/complex literal in inblock_factory.py:{getattr(node, 'lineno', 0)}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                self.fail(f"Forbidden {node.func.id}() call in inblock_factory.py:{getattr(node, 'lineno', 0)}")

        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as flt_ctx:
            inblock_factory.pinnacle_magic_engine_contract("gb62", p_phys=1e-4)  # type: ignore[arg-type]
        self.assertEqual(flt_ctx.exception.code, "FLOAT-INPUT-FORBIDDEN")

        c0 = inblock_factory.pinnacle_magic_engine_contract("gb62", p_phys=0)
        self.assertEqual(c0["output_error_exact"], "0/1")
        self.assertEqual(c0["accept_prob_lower_exact"], "1/1")

        p = Fraction(1, 1000)
        c1 = inblock_factory.pinnacle_magic_engine_contract("gb62", p_phys=p)
        bk15 = get_catalog_factory("bk_15_1_3_t").to_source_contract(p, mode="postselect")
        self.assertEqual(Fraction(c1["output_error_exact"]), bk15.conditional_infidelity_upper)
        self.assertEqual(Fraction(c1["accept_prob_lower_exact"]), bk15.acceptance_lower)
        self.assertEqual(c1["leading_order_coeff"], 35)
        self.assertLess(Fraction(c1["output_error_exact"]), Fraction(1, 10**7))

    def test_b4a_cultivation_escape_gap_refused_in_strict(self) -> None:
        """B4-a (`CULTIVATION-ESCAPE-GAP`): parametric cultivation refused in strict=True; allowed if strict=False."""
        clean = inblock_factory.pinnacle_magic_engine_contract(
            "na2bga_72", p_phys="1/10000", magic_source="certified_distillation", batch_correlated=False, strict=True
        )
        self.assertTrue(clean["certified"])
        self.assertEqual(clean["evidence_kind"], "certified_rational_distillation")

        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as ctx:
            inblock_factory.pinnacle_magic_engine_contract(
                "na2bga_72",
                p_phys="1/10000",
                magic_source="parametric_cultivation",
                batch_correlated=False,
                strict=True,
            )
        self.assertEqual(ctx.exception.code, "CULTIVATION-ESCAPE-GAP")

        para = inblock_factory.pinnacle_magic_engine_contract(
            "na2bga_72",
            p_phys="1/10000",
            magic_source="parametric_cultivation",
            batch_correlated=False,
            strict=False,
        )
        self.assertFalse(para["certified"])
        self.assertEqual(para["evidence_kind"], "parametric_cultivation_estimate")

    def test_b4b_batch_correlation_mismatch(self) -> None:
        """B4-b (`BATCH-CORRELATION-MISMATCH`): mislabeled correlation tag refused cleanly; twin passes."""
        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as ctx1:
            inblock_factory.pinnacle_magic_engine_contract(
                "gb126", p_phys="1/10000", distillation_protocol="15_to_1", batch_correlated=True
            )
        self.assertEqual(ctx1.exception.code, "BATCH-CORRELATION-MISMATCH")

        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as ctx2:
            inblock_factory.oratomic_five_block_ccz_contract(
                "mitten150", p_phys="1/10000", batch_correlated=False
            )
        self.assertEqual(ctx2.exception.code, "BATCH-CORRELATION-MISMATCH")

    def test_oratomic_five_block_and_pinnacle_contracts(self) -> None:
        for cname in ("mitten150", "mitten200", "lp35_1122", "bb_248"):
            r = inblock_factory.oratomic_five_block_ccz_contract(cname, p_phys="1/10000")
            self.assertTrue(r["certified"])
            self.assertEqual(r["num_blocks"], 5)
            self.assertEqual(r["Q_peak"], r["data_qubits"] + r["factory_qubits"])
            self.assertGreater(Fraction(r["factory_share_exact"]), Fraction(1, 2))

        for cname in ("gb62", "gb126", "na2bga_72", "radial90"):
            r = inblock_factory.pinnacle_magic_engine_contract(cname, p_phys="1/10000")
            self.assertTrue(r["certified"])
            self.assertLess(Fraction(r["factory_share_exact"]), Fraction(1, 3))


if __name__ == "__main__":
    unittest.main()
