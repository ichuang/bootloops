"""Unit and planted-truth tests for ftqc_decoders.stitched_peierls (P0, P1, P3, C61, E6)."""

from __future__ import annotations

import ast
from fractions import Fraction
from pathlib import Path
import sys
import unittest

TOOLS_DIR = Path(__file__).resolve().parents[1]
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from ftqc_decoders.dem import DecodingProblem
from ftqc_decoders.stitched_peierls import certify_stitched_peierls, split_dem_by_weight


def _bitmask_rows(matrix: list[list[int]]) -> tuple[int, ...]:
    return tuple(
        sum((1 << j) for j, bit in enumerate(row) if bit)
        for row in matrix
    )


def _x0_case1_dem() -> DecodingProblem:
    """4-det chain (d_graph=5) + degree-4 hyperedge h = e1 ^ e3 (L=0, weight-2 MWPM trap)."""
    hx = [
        [1, 1, 0, 0, 0, 1],
        [0, 1, 1, 0, 0, 1],
        [0, 0, 1, 1, 0, 1],
        [0, 0, 0, 1, 1, 1],
    ]
    lx = [[1, 0, 0, 0, 0, 0]]
    return DecodingProblem.from_matrices(
        _bitmask_rows(hx),
        _bitmask_rows(lx),
        6,
        name="x0_case1",
        priors=[Fraction(1, 1000)] * 6,
    )


def _x0_case2_dem() -> DecodingProblem:
    """6-det chain (d_graph=7) + degree-4 hyperedge h = e1 ^ e2 ^ e4 (MWPM O(p^2) vs MWD O(p^3))."""
    hx = [
        [1, 1, 0, 0, 0, 0, 0, 1],
        [0, 1, 1, 0, 0, 0, 0, 1],
        [0, 0, 1, 1, 0, 0, 0, 0],
        [0, 0, 0, 1, 1, 0, 0, 1],
        [0, 0, 0, 0, 1, 1, 0, 1],
        [0, 0, 0, 0, 0, 1, 1, 0],
    ]
    lx = [[1, 0, 0, 0, 0, 0, 0, 0]]
    return DecodingProblem.from_matrices(
        _bitmask_rows(hx),
        _bitmask_rows(lx),
        8,
        name="x0_case2",
        priors=[Fraction(1, 1000)] * 8,
    )


def _two_obs_dem() -> DecodingProblem:
    """Two-observable DEM with 1 degree-3 hyperedge (E6: charged once, not per-obs)."""
    hx = [
        [1, 1, 0, 0, 1],
        [0, 1, 1, 0, 1],
        [0, 0, 1, 1, 1],
    ]
    lx = [
        [1, 0, 0, 0, 0],
        [0, 0, 0, 1, 0],
    ]
    return DecodingProblem.from_matrices(
        _bitmask_rows(hx),
        _bitmask_rows(lx),
        5,
        name="two_obs",
        priors=[Fraction(1, 1000)] * 5,
    )


class TestStitchedPeierls(unittest.TestCase):
    def test_zero_float_and_zero_ast_div_p0(self) -> None:
        src = Path(__file__).with_name("stitched_peierls.py").read_text(encoding="utf-8")
        tree = ast.parse(src)
        floats = [
            n for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and type(n.value).__name__ == "float"
        ]
        divs = [n for n in ast.walk(tree) if isinstance(n, ast.Div)]
        self.assertEqual(floats, [])
        self.assertEqual(divs, [])

    def test_zero_noise_identity_p1(self) -> None:
        prob = _x0_case1_dem()
        for dec in ("hybrid_mwpm", "hypergraph_mwd"):
            res = certify_stitched_peierls(prob, Fraction(0, 1), decoder=dec, d_circ=4)
            self.assertEqual(res["ler_hi_exact"], "0/1")
            self.assertTrue(res["subthreshold_condition_met"])

    def test_forbid_hyperedge_splitting_c61(self) -> None:
        prob = _x0_case1_dem()
        with self.assertRaises(ValueError) as ctx1:
            certify_stitched_peierls(prob, Fraction(1, 1000), split_hyperedges=True)
        self.assertIn("C61", str(ctx1.exception))
        with self.assertRaises(ValueError) as ctx2:
            certify_stitched_peierls(prob, Fraction(1, 1000), duplicate_hyperedge_probs=True)
        self.assertIn("C61", str(ctx2.exception))

    def test_hybrid_mwpm_bounds_x0_hyperedge_traps_p3(self) -> None:
        c1 = _x0_case1_dem()
        part1 = split_dem_by_weight(c1, [Fraction(1, 1000)] * 6)
        self.assertEqual(len(part1["le2_indices"]), 5)
        self.assertEqual(len(part1["gt2_indices"]), 1)

        res1 = certify_stitched_peierls(c1, None, decoder="hybrid_mwpm")
        self.assertTrue(res1["bound_valid_for_mwpm"])
        self.assertGreaterEqual(Fraction(res1["ler_hi_exact"]), Fraction(3001, 10 ** 9))

        c2 = _x0_case2_dem()
        res2_mwpm = certify_stitched_peierls(c2, Fraction(1, 1000), decoder="hybrid_mwpm")
        res2_mwd = certify_stitched_peierls(c2, Fraction(1, 1000), decoder="hypergraph_mwd", d_circ=5)
        self.assertTrue(res2_mwpm["bound_valid_for_mwpm"])
        self.assertFalse(res2_mwd["bound_valid_for_mwpm"])
        self.assertTrue(res2_mwd["bound_valid_for_mwd"])
        self.assertGreaterEqual(Fraction(res2_mwd["ler_hi_exact"]), Fraction(1, 10 ** 8))
        self.assertGreaterEqual(Fraction(res2_mwpm["ler_hi_exact"]), Fraction(4, 10 ** 6))

    def test_two_observables_charges_hyperedge_tail_once_e6(self) -> None:
        prob = _two_obs_dem()
        res = certify_stitched_peierls(prob, None, decoder="hybrid_mwpm", obs_indices=(0, 1))
        self.assertEqual(res["hyperedge_tail_exact"], "1/1000")
        m_u = Fraction(res["matching_union_exact"])
        h_u = Fraction(res["hyperedge_tail_exact"])
        self.assertEqual(Fraction(res["ler_hi_exact"]), m_u + h_u)

    def test_heterogeneous_5rate_depolarizing_and_local_stochastic(self) -> None:
        c2 = _x0_case2_dem()
        meta = dict(c2.source_meta or {})
        meta["rate_classes"] = ["p_2q", "p_1q", "p_idle", "p_prep", "p_meas", "p_2q", "p_1q", "p_2q"]
        prob_5r = DecodingProblem.from_matrices(
            c2.check_rows,
            c2.observable_rows,
            8,
            name=c2.name,
            priors=c2.priors,
            source_meta=meta,
        )
        rates = {
            "p_2q": Fraction(1, 10000),
            "p_1q": Fraction(1, 100000),
            "p_idle": Fraction(1, 100000),
            "p_prep": Fraction(1, 20000),
            "p_meas": Fraction(1, 20000),
        }
        for nmode in ("depolarizing", "local-stochastic"):
            res = certify_stitched_peierls(
                prob_5r,
                None,
                decoder="hypergraph_mwd",
                d_circ=5,
                noise=nmode,
                noise_rates=rates,
            )
            self.assertEqual(res["status"], "proved")
            self.assertGreater(Fraction(res["ler_hi_exact"]), Fraction(0, 1))


    def test_total_ub_ge_one_marks_non_subthreshold(self) -> None:
        prob = DecodingProblem.from_matrices(
            [0b111, 0b110, 0b110],
            [0b110],
            3,
            name="hyp_heavy",
            priors=[Fraction(1, 10000), Fraction(1, 3), Fraction(1, 3)],
        )
        res = certify_stitched_peierls({"X": prob, "Z": prob}, None, decoder="hybrid_mwpm")
        self.assertEqual(res["ler_hi_exact"], "1/1")
        self.assertFalse(res["subthreshold_condition_met"])


if __name__ == "__main__":
    unittest.main()
