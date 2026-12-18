"""Unit, planted and refusal controls for `ftqc_compose.yoke_bus` and `ftqc_compose.concat_card`."""

from __future__ import annotations

import ast
import sys
import unittest
from fractions import Fraction
from math import comb
from pathlib import Path

from ftqc_codes import gf2
from ftqc_compose import concat_card as cc
from ftqc_compose.yoke_bus import (
    YokeBusError,
    array_yoke_bus,
    audit_yoke_bus,
    block_partitions,
    build_bus_code,
    linear_yoke_bus,
    merged_tuple,
    surgery_layers,
)
from ftqc_uhr_cards.circuit_ir import CircuitSpecError, ContractSpec, compile_contract_circuit, merge_dem
from ftqc_uhr_cards.schedules import surface_layout
from ftqc_uhr_cards.surgery_compiler import compile_three_stage_surgery

GRID = ContractSpec(connectivity="grid", p=Fraction(1, 1000), reaction_latency_ticks=10)
_COMP = Path(__file__).resolve().parents[3] / "uhr_ftqc_arithmetic_competition"
_CONTRACT = _COMP / "contracts" / "grid_sd_p1e-3_l10.json"


def _compile(bc, *, axis, targets=None, ro="Z", r=2):
    sl = surgery_layers(bc)
    return compile_three_stage_surgery(
        n_base=bc["n_base"], hx_base=bc["hx_base"], hz_base=bc["hz_base"],
        x_bars=bc["x_bars"], z_bars=bc["z_bars"],
        n_merged=bc["n_merged"], hx_merged=bc["hx_merged"], hz_merged=bc["hz_merged"],
        target_ops=bc["target_ops"] if targets is None else targets, surgery_axis=axis,
        r_in=r, r_merge=2 * r, r_out=r, readout_basis=ro,
        block_partitions=block_partitions(bc), block_round_layers_override=sl["block_layers"],
        merge_round_layers_override=sl["merge_layers"],
    )


class TestYokeBus(unittest.TestCase):
    def test_single_patch_is_surface_layout(self) -> None:
        for d in (3, 5):
            bc = build_bus_code(d, [(0, 0)], [], "Z")
            lay = surface_layout(d)
            self.assertEqual(bc["hx_merged"], lay["hx"])
            self.assertEqual(bc["hz_merged"], lay["hz"])
            self.assertEqual(bc["z_bars"][0], lay["z_log"])
            self.assertEqual(bc["x_bars"][0], lay["x_log"])
            self.assertEqual(surgery_layers(bc)["merge_layers"], lay["round_layers"])

    def test_linear_product_only(self) -> None:
        for w in (3, 4):
            for axis in ("Z", "X"):
                bc = linear_yoke_bus(w, 3, axis)
                a = audit_yoke_bus(bc, distance=False)
                self.assertEqual(a["k_merged"], w - 1)
                bars = bc["z_bars"] if axis == "Z" else bc["x_bars"]
                same = bc["hz_merged"] if axis == "Z" else bc["hx_merged"]
                ech = gf2.Echelon(list(same))
                self.assertIn(bc["target_ops"][0], ech)
                # Pairwise parity Zbar_1 Zbar_2 is NOT measured (w >= 3): not a merged stabilizer,
                # and not in the span the compiler's HYP2 certifies as measured.
                pair = bars[0] ^ bars[1]
                self.assertNotIn(pair, ech)
                diff_base = bc["hz_base"] if axis == "Z" else bc["hx_base"]
                measured = gf2.Echelon(list(diff_base) + list(bc["target_ops"]))
                self.assertNotIn(pair, measured)

    def test_distance_linear_w4_d3(self) -> None:
        for axis in ("Z", "X"):
            a = audit_yoke_bus(linear_yoke_bus(4, 3, axis))
            self.assertEqual(a["d_merged"], 3)
            self.assertTrue(a["distance_exact"])
            self.assertEqual(a["max_check_weight"], 4)

    def test_array_families_measure_outer_checks(self) -> None:
        for axis, line in (("X", "row"), ("X", "col"), ("Z", "bicol"), ("Z", "birow")):
            for idx in range(4):
                pats = cc.outer_check_patches(4, 3, axis, line, idx)
                self.assertEqual(len(set(pats)), 4)
            a = audit_yoke_bus(array_yoke_bus(4, 3, axis, line, 1), distance=False)
            self.assertEqual(a["k_merged"], 3)

    def test_hyp_checks_accept_product_and_refuse_pair(self) -> None:
        bc = linear_yoke_bus(3, 3, "Z")
        tc = _compile(bc, axis="Z")
        self.assertEqual(tc.meta["m_measured"], 1)
        pair = bc["z_bars"][0] ^ bc["z_bars"][1]
        with self.assertRaises(CircuitSpecError) as ctx:
            _compile(bc, axis="Z", targets=[pair])
        self.assertIn("HYP2", ctx.exception.code)
        n, hx, hz, t = merged_tuple(bc)
        self.assertEqual((n, len(t)), (bc["n_merged"], 1))

    def test_bus_overlap_refused(self) -> None:
        with self.assertRaises(YokeBusError):
            build_bus_code(3, [(0, 0)], [(1, 1)], "Z")
        with self.assertRaises(YokeBusError):
            build_bus_code(3, [(1, 0)], [], "Z")


class TestContexts(unittest.TestCase):
    def test_check_context_deterministic_on_grid(self) -> None:
        tc = cc.build_yoke_check_context(3, 3, "Z", GRID, r_pad=3, r_ext=0, r_merge=6)
        rep = cc.verify_noiseless(tc, GRID)
        self.assertEqual(rep["max_mech_round_span"], 1)
        self.assertEqual(tc.meta["observable_labels"][-1], "product_at_readout")
        self.assertEqual(len(tc.observables), 1 + 2 + 1)

    def test_grid_violation_caught(self) -> None:
        tc = cc.build_yoke_check_context(3, 3, "Z", GRID, r_pad=3, r_ext=0, r_merge=6)
        q = next(q for q in sorted(tc.grid_coords) if q >= tc.meta["bus_code"]["n_merged"])
        x, y = tc.grid_coords[q]
        tc.grid_coords[q] = (x + 7, y)
        with self.assertRaises(CircuitSpecError):
            compile_contract_circuit(tc, GRID)

    def test_c62_and_padding_refusals(self) -> None:
        with self.assertRaises(cc.ConcatCardError) as ctx:
            cc.build_yoke_check_context(3, 3, "Z", GRID, r_merge=5)
        self.assertEqual(ctx.exception.code, "C62-HOOK-DISTANCE-VIOLATION")
        with self.assertRaises(cc.ConcatCardError):
            cc.build_patch_window_context(3, 3, GRID, r_pad=2)

    def test_patch_window_peierls(self) -> None:
        tc = cc.build_patch_window_context(3, 3, GRID)
        pr = cc.peierls_price(tc, GRID)
        self.assertEqual(pr["d_circ_min"], 3)
        self.assertTrue(Fraction(0) < pr["eps_exact"] < Fraction(1))
        with self.assertRaises(Exception) as ctx:
            cc.peierls_price(tc, GRID, noise="local-stochastic", mgf_mode="bernoulli")
        self.assertIn("BERNOULLI-LS-FORBIDDEN", str(ctx.exception))
        ls = cc.peierls_price(tc, GRID, noise="local-stochastic", mgf_mode="legacy")
        self.assertGreaterEqual(ls["eps_exact"], Fraction(0))

    def test_non_graphlike_refused(self) -> None:
        tc = cc.build_patch_window_context(3, 3, GRID)
        # planted: a deterministic detector that is the XOR of two bulk detectors of one sector,
        # so single faults that flip either one now flip three detectors
        rep = cc.verify_noiseless(tc, GRID, tableau=False)
        mt = cc._meas_types(rep["_flat"])
        mid = max(tc.det_rounds) // 2
        cand = [i for i, r in enumerate(tc.det_rounds) if r == mid and mt[tc.detectors[i][0]] == "Z"]
        a, b = cand[0], cand[1]
        tc.detectors.append(sorted(set(tc.detectors[a]) ^ set(tc.detectors[b])))
        tc.det_rounds.append(mid)
        with self.assertRaises(Exception) as ctx:
            cc.peierls_price(tc, GRID)
        self.assertIn("NON-GRAPHLIKE", str(ctx.exception))


class TestOuterBound(unittest.TestCase):
    def test_c2_values(self) -> None:
        self.assertEqual(cc.c2(4), Fraction(90))
        self.assertEqual(cc.c2_enumerated(8), cc.c2_closed_form(8))
        self.assertEqual(cc.c2(8), Fraction(1644))
        self.assertEqual(cc.c2(12), Fraction(8232))
        self.assertEqual(cc.c2(4, tie_coins="fixed"), Fraction(comb(16, 2)))
        with self.assertRaises(cc.ConcatCardError):
            cc.c2(6)

    def test_epoch_bound_formula(self) -> None:
        w, r, M = 4, 3, 2
        ec, eb, ei = Fraction(1, 1000), Fraction(1, 100), Fraction(1, 10000)
        n = 16
        want = (M + 1) * (4 * w * r * ec + 90 * eb**2 + comb(n, 3) * eb**3 + n * (n - 1) * ei * (2 * eb + ei) + n * n * ei**2)
        res = cc.yoked_epoch_bound(w, r, ec, eb, ei, M)
        self.assertEqual(res["bound"], want)
        self.assertNotEqual(cc.yoked_epoch_bound(w, r, ec, eb, ei, M, tie_coins="fixed")["bound"], want)
        with self.assertRaises(cc.ConcatCardError):
            cc.yoked_epoch_bound(w, r, 1e-3, eb, ei, M)  # noqa: float planted on purpose
        with self.assertRaises(cc.ConcatCardError):
            cc.yoked_epoch_bound(w, 2, ec, eb, ei, M)

    def test_schedule(self) -> None:
        s = cc.yoked_epoch_schedule(4, 3, 3, 6, 1)
        self.assertEqual(s["check_instances"], 48)
        self.assertEqual(s["eps_I_stretches"], 0)

    def test_card_digest_binds_files(self) -> None:
        card = {"schema_version": cc.SCHEMA, "x": 1, "certified_error": {"MEM": "1"}}
        d0 = cc.card_digest(card, {"a": "00"}, ["c"])
        self.assertNotEqual(d0, cc.card_digest(card, {"a": "01"}, ["c"]))
        self.assertNotEqual(d0, cc.card_digest(card, {"a": "00"}, ["d"]))
        card2 = dict(card, certified_error={"MEM": "2"})
        self.assertEqual(d0, cc.card_digest(card2, {"a": "00"}, ["c"]))


class TestCompetitionParser(unittest.TestCase):
    """Independent DEM: the competition referee parser and backward sweep on the exported text."""

    @unittest.skipUnless((_COMP / "verifier" / "card_parser.py").is_file(), "competition repository not present")
    def test_referee_dem_matches(self) -> None:
        sys.path.insert(0, str(_COMP))
        try:
            from verifier import backward_sweep as rb
            from verifier import card_parser as cp
        finally:
            sys.path.pop(0)
        import json

        contract = json.loads(_CONTRACT.read_text(encoding="utf-8"))
        tc = cc.build_yoke_check_context(3, 3, "Z", GRID, r_pad=3, r_ext=0, r_merge=6)
        parsed = cp.parse_card_circuit(cc.circuit_card_text(tc), contract)
        _nl, noisy = cp.build_noisy_and_noiseless_ops(parsed, Fraction(contract["p"]))
        nd, mechs = rb.backward_sweep(noisy, parsed.nq, parsed.dets, parsed.obs)
        self.assertEqual(nd, 0)
        theirs = sorted((str(p), m) for p, m in rb.merge_dem(mechs))
        rep = cc.verify_noiseless(tc, GRID, tableau=False)
        ours = sorted((str(p), m) for p, m in merge_dem(rep["_mechs"]))
        self.assertEqual(theirs, ours)


class TestZeroFloat(unittest.TestCase):
    def test_ast_gate(self) -> None:
        root = Path(__file__).resolve().parent
        for name in ("yoke_bus.py", "concat_card.py"):
            tree = ast.parse((root / name).read_text(encoding="utf-8"), filename=name)
            bad = [
                n for n in ast.walk(tree)
                if (isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)))
                or (isinstance(n, ast.Name) and n.id in ("float", "complex"))
                or isinstance(n, ast.Div)
            ]
            self.assertEqual(bad, [], f"{name}: float or '/' found")


if __name__ == "__main__":
    unittest.main()
