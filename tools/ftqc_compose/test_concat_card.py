"""Unit, planted and refusal controls for `ftqc_compose.yoke_bus` and `ftqc_compose.concat_card`."""

from __future__ import annotations

import ast
import json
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


_HAS_REFEREE = (_COMP / "verify_card.py").is_file() and (_COMP / "cards" / "surface_d15_grid_anchored").is_dir()


@unittest.skipUnless(_HAS_REFEREE, "competition repository not present")
class TestYokeCheckCard(unittest.TestCase):
    """`export_yoke_check_card` at w=4, d_in=3: structure, digest, and the referee's own verify."""

    @classmethod
    def setUpClass(cls) -> None:
        import tempfile

        cls._td = tempfile.TemporaryDirectory(prefix="yoke_card_")
        cls.dir = Path(cls._td.name) / "card"
        cls.res = cc.export_yoke_check_card(
            4, 3, "Z", _CONTRACT, cls.dir, anchors=["0.0060", "0.0045", "0.0034"], anchor_shots=[200, 400, 800],
            referee_root=_COMP,
        )

    @classmethod
    def tearDownClass(cls) -> None:
        cls._td.cleanup()

    @staticmethod
    def _referee():
        sys.path.insert(0, str(_COMP))
        try:
            import verify_card as vc
        finally:
            sys.path.pop(0)
        return vc

    def test_structure(self) -> None:
        card = self.res["card"]
        self.assertEqual(card["schema_version"], "uhr-ftqc-card-v1")
        self.assertEqual((card["d_window"], card["block"]["k"], card["block"]["n_physical"]), (3, 4, 36))
        (p,) = card["primitives"]
        self.assertEqual((p["primitive"], p["evidence_tier"], p["n_inst"]), ("PPM_IN", "anchored", 1))
        self.assertNotIn("certified_error", p)
        self.assertEqual(p["duration_ticks"], 12 * 3 + 2)
        got = [(c["context_id"], c["basis"], c["expected_ref_paulis"]) for c in p["contexts"]]
        self.assertEqual(got, [
            ("ppm_in_z", "Z", ["ZIII", "IZII", "IIZI", "IIIZ", "ZIII"]),
            ("ppm_in_z_wit", "Z", ["ZIII", "IIII"]),
            ("ppm_in_x", "X", ["ZIII", "IXII", "IIXI", "IIIX"]),
            ("ppm_in_x_wit", "X", ["ZIII", "IIII"]),
        ])
        for c in p["contexts"]:
            self.assertEqual((c["r_in_rounds"], c["r_out_rounds"], c["k_logical"], c["n_data_out"]), (6, 6, 4, 36))
            self.assertEqual(c["anchor_shots"], 2000 if c["context_id"].endswith("_wit") else [200, 400, 800])
        self.assertTrue(self.dir.joinpath("decoders", "mwpm_decoder.cpp").is_file())

    def test_digest_is_referees(self) -> None:
        vc = self._referee()
        card = json.loads(self.dir.joinpath("card.json").read_text(encoding="utf-8"))
        self.assertTrue(self.res["referee_digest_checked"])
        self.assertEqual(card["card_digest"], vc.compute_card_digest(self.dir, card))
        # provenance is outside the referee digest; a circuit byte is not
        card2 = dict(card, provenance={"x": 1})
        self.assertEqual(vc.compute_card_digest(self.dir, card2), card["card_digest"])
        self.assertEqual(cc._referee_card_digest(card, self.res["files_hashes"]), card["card_digest"])
        fh = dict(self.res["files_hashes"])
        fh["circuits/ppm_in_wit.stim"] = "0" * 64
        self.assertNotEqual(cc._referee_card_digest(card, fh), card["card_digest"])

    def test_referee_verify_passes(self) -> None:
        vc = self._referee()
        rep = vc.verify_card(self.dir)
        self.assertEqual(rep["errors"], [])
        pr = rep["primitives"]["PPM_IN"]
        self.assertEqual(pr["witness_cids"], ["ppm_in_x_wit", "ppm_in_z_wit"])
        self.assertEqual(pr["union_factor"], 2)
        self.assertEqual(pr["min_fault_witness_weight"], 3)

    def test_planted_witness_tamper_refused(self) -> None:
        import shutil
        import tempfile

        vc = self._referee()
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "c"
            shutil.copytree(self.dir, d)
            # planted: the witness reads out the outcome only, so no context is nondeterministic
            p = d.joinpath("circuits", "ppm_in_wit.stim")
            txt = [ln for ln in p.read_text(encoding="utf-8").splitlines() if not ln.startswith("OBSERVABLE_INCLUDE(1)")]
            p.write_text("\n".join(txt) + "\n", encoding="utf-8")
            card = json.loads(d.joinpath("card.json").read_text(encoding="utf-8"))
            for c in card["primitives"][0]["contexts"]:
                if c["context_id"].endswith("_wit"):
                    c["expected_ref_paulis"] = c["expected_ref_paulis"][:1]
                    c["noiseless_obs_pred"] = [0]
            d.joinpath("card.json").write_text(json.dumps(card), encoding="utf-8")
            rep = vc.verify_card(d)
            self.assertTrue(any("card_digest mismatch" in e for e in rep["errors"]))
            self.assertTrue(any(e.startswith("E02") for e in rep["errors"]))

    def test_refusals(self) -> None:
        import tempfile

        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(cc.ConcatCardError):
                cc.export_yoke_check_card(4, 3, "Z", _CONTRACT, td, anchors=["0.006"], anchor_shots=[1, 2])
            with self.assertRaises(cc.ConcatCardError):
                cc.export_yoke_check_card(4, 3, "Y", _CONTRACT, td, anchors=["0.006"], anchor_shots=[1])
            with self.assertRaises(cc.ConcatCardError):
                cc.export_yoke_check_card(4, 3, "Z", _CONTRACT, td, anchors=["6e-3"], anchor_shots=[1])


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
