"""Unit & adversarial verification tests (P0, P2, P5, P7a-P7d) for competition_export.py.

Runs strictly against competition verifier v2 (d09b3b466e).
Zero IEEE-754 float literals, zero GB510 references (cold holdout P8).
"""

from __future__ import annotations

from fractions import Fraction
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

TOOLS_DIR = Path(__file__).resolve().parents[2]
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from ftqc_uhr_cards import competition_export as ce  # noqa: E402
from ftqc_uhr_cards import selftest  # noqa: E402
from ftqc_uhr_cards.circuit_ir import SignedTableau  # noqa: E402
from ftqc_uhr_cards.hybrid_bridge import make_rotated_surface_css  # noqa: E402
from ftqc_uhr_cards.schedules import surface_round_layers  # noqa: E402


def _find_comp_dir() -> Path:
    env = os.environ.get("UHR_COMP_V2_DIR")
    if env:
        return Path(env)
    return Path.home().joinpath("work", "uhr-competition-price-cards-2026-12-18", "comp")


COMP_DIR = _find_comp_dir()
if str(COMP_DIR) not in sys.path:
    sys.path.insert(0, str(COMP_DIR))

if not (COMP_DIR / "verify_card.py").is_file():
    import unittest

    raise unittest.SkipTest("needs the competition checkout (set UHR_COMP_V2_DIR)")
import verify_card  # noqa: E402
from verifier.backward_sweep import backward_sweep  # noqa: E402
from verifier.card_parser import build_noisy_and_noiseless_ops, parse_card_circuit  # noqa: E402
from verifier.forward_crosscheck import forward_dem  # noqa: E402


def _run_verify(card_dir: Path, *extra: str) -> subprocess.CompletedProcess[str]:
    cmd = [sys.executable, "-I", str(COMP_DIR.joinpath("verify_card.py")), "--card", str(card_dir), *extra]
    return subprocess.run(cmd, capture_output=True, text=True)


def _rewrite_digest(card_dir: Path, card: dict) -> dict:
    card["card_digest"] = verify_card.compute_card_digest(card_dir, card)
    ce.dump_json_strict(card, card_dir.joinpath("card.json"))
    return card


def _build_product_state_surf3_card(out_dir: Path) -> Path:
    """Build a minimal valid Surf3 component card with distinct product-state mem_z/mem_x encoders."""
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.joinpath("circuits").mkdir(parents=True, exist_ok=True)
    out_dir.joinpath("decoders").mkdir(parents=True, exist_ok=True)
    out_dir.joinpath("decoders", "run_telescope.py").write_text(
        ce._PLACEHOLDER_RUN_TELESCOPE, encoding="utf-8"
    )
    out_dir.joinpath("decoders", "telescope_decoder.cpp").write_text(
        ce._PLACEHOLDER_TELESCOPE_CPP, encoding="utf-8"
    )
    surf = make_rotated_surface_css(3)
    n, hx, hz = int(surf["n"]), [int(r) for r in surf["hx"]], [int(r) for r in surf["hz"]]
    xb, zb = int(surf["x_log"]), int(surf["z_log"])
    xa_qs = [9, 10, 11, 12]
    za_qs = [13, 14, 15, 16]
    ref_q = 17
    layers = surface_round_layers(3)
    d = 3

    def _bits(m: int) -> list[int]:
        out = []
        cur = m
        while cur:
            lsb = cur & -cur
            out.append(lsb.bit_length() - 1)
            cur ^= lsb
        return out

    def _make_mem(basis: str) -> str:
        if basis == "Z":
            enc = [
                [("R", list(range(n)) + [ref_q])],
                [("H", [ref_q])],
            ] + [[("CX", [ref_q, q])] for q in _bits(xb)]
        else:
            enc = [
                [("RX", list(range(n))), ("R", [ref_q])],
                [("H", [ref_q])],
            ] + [[("CX", [q, ref_q])] for q in _bits(zb)]
        m = 0
        x_hist, z_hist = [], []
        body_tks = []
        for _ in range(3 * d):
            tks, xr, zr, m = ce._emit_css_round_ticks_raw(layers, xa_qs, za_qs, m)
            body_tks.extend(tks)
            x_hist.append(xr)
            z_hist.append(zr)
        tpr = len(layers) + 2
        dets = []
        for t in range(3 * d):
            if t == 0:
                if basis == "Z":
                    dets.extend([z_hist[0][j]] for j in range(len(hz)))
                else:
                    dets.extend([x_hist[0][i]] for i in range(len(hx)))
            else:
                dets.extend([x_hist[t - 1][i], x_hist[t][i]] for i in range(len(hx)))
                dets.extend([z_hist[t - 1][j], z_hist[t][j]] for j in range(len(hz)))
        data_rec = list(range(m, m + n))
        ref_rec = m + n
        m_tot = m + n + 1
        if basis == "Z":
            ro = [("M", list(range(n)) + [ref_q])]
            for j, row in enumerate(hz):
                dets.append(sorted([z_hist[-1][j]] + [data_rec[q] for q in _bits(row)]))
            obs = [sorted([data_rec[q] for q in _bits(zb)] + [ref_rec])]
        else:
            ro = [("MX", list(range(n)) + [ref_q])]
            for i, row in enumerate(hx):
                dets.append(sorted([x_hist[-1][i]] + [data_rec[q] for q in _bits(row)]))
            obs = [sorted([data_rec[q] for q in _bits(xb)] + [ref_rec])]
        return ce._render_stim_zones(
            [ref_q],
            enc,
            body_tks[: d * tpr],
            body_tks[d * tpr : 2 * d * tpr],
            body_tks[2 * d * tpr :],
            ro,
            dets,
            obs,
            m_tot,
        )

    out_dir.joinpath("circuits", "mem_z.stim").write_text(_make_mem("Z"), encoding="utf-8")
    out_dir.joinpath("circuits", "mem_x.stim").write_text(_make_mem("X"), encoding="utf-8")
    card = {
        "schema_version": ce.CARD_SCHEMA,
        "card_id": "surf3_prod_test_free_measured",
        "contract": "free",
        "family": "rotated_surface",
        "d_window": 3,
        "block": {"k": 1, "n_physical": 9, "module_footprint_qubits": 0, "module_permanently_attached": False},
        "decoder": {
            "command": list(ce.DEFAULT_DECODER_COMMAND),
            "deterministic": True,
            "source_files": list(ce.DEFAULT_DECODER_SOURCE_FILES),
        },
        "primitives": [
            {
                "primitive": "MEM",
                "n_inst": 1,
                "evidence_tier": "measured",
                "footprint_qubits": 17,
                "duration_ticks": 18,
                "contexts": [
                    {
                        "context_id": "mem_z",
                        "basis": "Z",
                        "circuit_path": "circuits/mem_z.stim",
                        "k_logical": 1,
                        "n_data_out": 9,
                        "expected_readout_stab_rank": 4,
                        "expected_ref_paulis": ["Z"],
                        "noiseless_obs_pred": [0],
                        "r_in_rounds": 3,
                        "r_out_rounds": 3,
                        "target_shots": 100,
                    },
                    {
                        "context_id": "mem_x",
                        "basis": "X",
                        "circuit_path": "circuits/mem_x.stim",
                        "k_logical": 1,
                        "n_data_out": 9,
                        "expected_readout_stab_rank": 4,
                        "expected_ref_paulis": ["X"],
                        "noiseless_obs_pred": [0],
                        "r_in_rounds": 3,
                        "r_out_rounds": 3,
                        "target_shots": 100,
                    },
                ],
            }
        ],
    }
    _rewrite_digest(out_dir, card)
    return out_dir


class TestCompetitionExport(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp = tempfile.TemporaryDirectory(prefix="uhr_comp_export_test_")
        cls.tmp = Path(cls._tmp.name)
        cls.contract = verify_card.load_contract("free")
        cls.surf3 = cls.tmp.joinpath("surf3")
        cls.steane = cls.tmp.joinpath("steane")
        cls.iface_s3_s3 = cls.tmp.joinpath("iface_s3_s3")
        cls.iface_st_s3 = cls.tmp.joinpath("iface_st_s3")
        cls.surf3_info = ce.export_uhr_component_card(
            "Surf3", cls.surf3, include_ppm_in=True, include_ppm_x=True,
            allow_placeholder_decoder=True, target_shots=100,
        )
        cls.steane_info = ce.export_uhr_component_card(
            "Steane", cls.steane, include_ppm_in=True, include_ppm_x=True,
            allow_placeholder_decoder=True, target_shots=100,
        )
        cls.iface_s3_info = ce.export_uhr_surface_interface_card(
            cls.surf3, cls.surf3, cls.iface_s3_s3,
            allow_placeholder_decoder=True, target_shots=100,
        )
        cls.iface_st_info = ce.export_uhr_surface_interface_card(
            cls.steane, cls.surf3, cls.iface_st_s3,
            allow_placeholder_decoder=True, target_shots=100,
        )

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def _copy(self, src: Path, name: str) -> Path:
        dst = self.tmp.joinpath(name)
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
        return dst

    def test_p0_zero_float_ast_hygiene_and_no_bposd(self) -> None:
        selftest.check_p7_zero_float_ast_hygiene()
        for cdir in (self.surf3, self.steane, self.iface_s3_s3):
            card = ce.load_json_strict(cdir.joinpath("card.json"), allow_floats=False)
            dec = card["decoder"]
            self.assertEqual(dec["command"], ["python3", "decoders/run_telescope.py"])
            self.assertEqual(dec["source_files"], ["decoders/run_telescope.py", "decoders/telescope_decoder.cpp"])
            self.assertTrue(dec["deterministic"])
            for tok in dec["command"] + dec["source_files"]:
                self.assertNotIn("bposd", tok.lower())
            self.assertEqual(ce.compute_card_digest(cdir, card), verify_card.compute_card_digest(cdir, card))
            self.assertEqual(card["card_digest"], verify_card.compute_card_digest(cdir, card))
            prim_names = [p["primitive"] for p in card["primitives"]]
            self.assertNotIn("INJ", prim_names)

    def test_p0_verify_card_passes_and_forward_eq_backward(self) -> None:
        for cdir, extras in (
            (self.surf3, ()),
            (self.steane, ()),
            (self.iface_s3_s3, ("--party-card-a", str(self.surf3), "--party-card-b", str(self.surf3))),
            (self.iface_st_s3, ("--party-card-a", str(self.steane), "--party-card-b", str(self.surf3))),
        ):
            res = _run_verify(cdir, *extras)
            self.assertEqual(res.returncode, 0, msg=res.stdout + res.stderr)
            rep = json.loads(res.stdout)
            self.assertTrue(rep["passed"], msg=rep)
            self.assertEqual(rep["errors"], [])

        card = ce.load_json_strict(self.surf3.joinpath("card.json"), allow_floats=False)
        for prim in card["primitives"]:
            for ctx in prim["contexts"]:
                if ctx["context_id"].endswith("_wit"):
                    continue
                parsed = parse_card_circuit(
                    self.surf3.joinpath(ctx["circuit_path"]).read_text(encoding="utf-8"),
                    self.contract,
                )
                _, noisy = build_noisy_and_noiseless_ops(parsed, Fraction(1, 1000))
                nondet, mechs = backward_sweep(noisy, parsed.nq, parsed.dets, parsed.obs)
                self.assertEqual(nondet, 0, msg=ctx["context_id"])
                fw = forward_dem(noisy, parsed.nq, parsed.dets, parsed.obs)
                self.assertEqual(
                    {(a[0], a[1]): a[3] for a in mechs},
                    {(a[0], a[1]): a[3] for a in fw},
                    msg=ctx["context_id"],
                )

    def test_p0_decoder_missing_refused_and_bad_args_refused(self) -> None:
        with self.assertRaises(FileNotFoundError):
            ce.export_uhr_component_card(
                "Surf3",
                self.tmp.joinpath("no_dec"),
                decoder_src_dir=self.tmp.joinpath("nonexistent_dir"),
                allow_placeholder_decoder=False,
            )
        with self.assertRaises(ValueError):
            ce.export_uhr_component_card("Surf3", self.tmp.joinpath("bad_c"), contract="grid", allow_placeholder_decoder=True)
        with self.assertRaises(ValueError):
            ce.export_uhr_component_card("Surf3", self.tmp.joinpath("bad_m"), r_merge=2, allow_placeholder_decoder=True)
        with self.assertRaises(ValueError):
            ce.export_uhr_component_card("Surf3", self.tmp.joinpath("bad_ml"), ppm_in_m_layers=1, allow_placeholder_decoder=True)

    def test_p2_noiseless_zero_fires_and_zero_obs_errors(self) -> None:
        for cdir in (self.surf3, self.steane, self.iface_s3_s3, self.iface_st_s3):
            card = ce.load_json_strict(cdir.joinpath("card.json"), allow_floats=False)
            for prim in card["primitives"]:
                for ctx in prim["contexts"]:
                    cid = ctx["context_id"]
                    if cid.endswith("_wit"):
                        continue
                    parsed = parse_card_circuit(
                        cdir.joinpath(ctx["circuit_path"]).read_text(encoding="utf-8"),
                        self.contract,
                    )
                    noiseless, _ = build_noisy_and_noiseless_ops(parsed, Fraction(0))
                    st_ops = [("SDG" if op[0] == "Sdg" else op[0], op[1]) for op in noiseless]
                    for seed in (0, 1, 7):
                        tab = SignedTableau(parsed.nq, seed=seed)
                        recs = tab.run(st_ops)
                        for dj, det in enumerate(parsed.dets):
                            val = 0
                            for idx in det:
                                val ^= recs[idx]
                            self.assertEqual(val, 0, msg=f"{cdir.name}/{cid} seed={seed} det={dj}")
                        for oj, obs in enumerate(parsed.obs):
                            val = 0
                            for idx in obs:
                                val ^= recs[idx]
                            self.assertEqual(val, 0, msg=f"{cdir.name}/{cid} seed={seed} obs={oj}")

    def test_p5_seam_lcm_e03_and_fault_witness(self) -> None:
        self.assertEqual(self.iface_s3_info["lcm_w"], 6)
        self.assertEqual(self.iface_s3_info["seam_ticks"], 18)
        res3 = _run_verify(self.iface_s3_s3, "--party-card-a", str(self.surf3), "--party-card-b", str(self.surf3))
        rep3 = json.loads(res3.stdout)
        self.assertTrue(rep3["passed"])
        self.assertGreaterEqual(rep3["primitives"]["PPM_X"]["min_fault_witness_weight"], 3)
        self.assertEqual(rep3["primitives"]["PPM_X"]["witness_weights"], {"zz_z": 3, "zz_x": 3})

        self.assertEqual(self.iface_st_info["lcm_w"], 30)
        self.assertEqual(self.iface_st_info["seam_ticks"], 30)
        self.assertEqual(self.iface_st_info["r_in"], (3, 5))
        res_st = _run_verify(self.iface_st_s3, "--party-card-a", str(self.steane), "--party-card-b", str(self.surf3))
        rep_st = json.loads(res_st.stdout)
        self.assertTrue(rep_st["passed"])
        self.assertGreaterEqual(rep_st["primitives"]["PPM_X"]["min_fault_witness_weight"], 2)

        def _zone(path: Path, start: str, end: str) -> str:
            t = path.read_text(encoding="utf-8")
            return t.split(start, 1)[1].split(end, 1)[0]

        zz_z = self.iface_st_s3.joinpath("circuits", "zz_z.stim")
        zz_x = self.iface_st_s3.joinpath("circuits", "zz_x.stim")
        zz_w = self.iface_st_s3.joinpath("circuits", "zz_x_wit.stim")
        self.assertEqual(_zone(zz_z, "ZONE_BODY", "ZONE_READOUT"), _zone(zz_x, "ZONE_BODY", "ZONE_READOUT"))
        self.assertEqual(_zone(zz_x, "ZONE_BODY", "ZONE_READOUT"), _zone(zz_w, "ZONE_BODY", "ZONE_READOUT"))
        self.assertEqual(_zone(zz_x, "ZONE_ENCODE", "ZONE_BODY"), _zone(zz_w, "ZONE_ENCODE", "ZONE_BODY"))

        for cdir in (self.surf3, self.iface_s3_s3, self.iface_st_s3):
            card = ce.load_json_strict(cdir.joinpath("card.json"), allow_floats=False)
            for prim in card["primitives"]:
                for ctx in prim["contexts"]:
                    if ctx["context_id"].endswith("_wit"):
                        continue
                    parsed = parse_card_circuit(
                        cdir.joinpath(ctx["circuit_path"]).read_text(encoding="utf-8"),
                        self.contract,
                    )
                    _, noisy = build_noisy_and_noiseless_ops(parsed, Fraction(1, 1000))
                    nondet, mechs = backward_sweep(noisy, parsed.nq, parsed.dets, parsed.obs)
                    self.assertEqual(nondet, 0)
                    nd = len(parsed.dets)
                    det_mask = (1 << nd) - 1
                    for _loc, _lab, _p, mk in mechs:
                        if (mk & det_mask) == 0 and (mk >> nd) != 0:
                            self.fail(f"Weight-1 silent fault in {cdir.name}/{ctx['context_id']}")

    def test_p7a_z_mem_encoder_on_zz_x_rejected(self) -> None:
        prod_a = _build_product_state_surf3_card(self.tmp.joinpath("prod_s3_a"))
        prod_b = _build_product_state_surf3_card(self.tmp.joinpath("prod_s3_b"))
        iface = self.tmp.joinpath("iface_prod_p7a")
        ce.export_uhr_surface_interface_card(
            prod_a, prod_b, iface, allow_placeholder_decoder=True, target_shots=100
        )
        ok = _run_verify(iface, "--party-card-a", str(prod_a), "--party-card-b", str(prod_b))
        self.assertEqual(ok.returncode, 0, msg=ok.stdout + ok.stderr)

        zz_z_txt = iface.joinpath("circuits", "zz_z.stim").read_text(encoding="utf-8")
        zz_x_txt = iface.joinpath("circuits", "zz_x.stim").read_text(encoding="utf-8")
        enc_z = zz_z_txt.split("ZONE_ENCODE\n", 1)[1].split("ZONE_BODY\n", 1)[0]
        head, tail = zz_x_txt.split("ZONE_ENCODE\n", 1)
        _old_enc, body_on = tail.split("ZONE_BODY\n", 1)
        iface.joinpath("circuits", "zz_x.stim").write_text(
            head + "ZONE_ENCODE\n" + enc_z + "ZONE_BODY\n" + body_on, encoding="utf-8"
        )
        card = ce.load_json_strict(iface.joinpath("card.json"), allow_floats=False)
        _rewrite_digest(iface, card)
        bad = _run_verify(iface, "--party-card-a", str(prod_a), "--party-card-b", str(prod_b))
        self.assertNotEqual(bad.returncode, 0, msg="Expected P7a rejection for Z-MEM encoder on zz_x")

    def test_p7b_f07_and_f10_rejected(self) -> None:
        c_f07 = self._copy(self.surf3, "bad_f07")
        card = ce.load_json_strict(c_f07.joinpath("card.json"), allow_floats=False)
        card["primitives"][0]["contexts"][0]["k_logical"] = 2
        _rewrite_digest(c_f07, card)
        res = _run_verify(c_f07)
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("F07", res.stdout)

        c_f10 = self._copy(self.surf3, "bad_f10")
        mem_txt = c_f10.joinpath("circuits", "mem_z.stim").read_text(encoding="utf-8")
        inj_txt = "#!SEED_QUBIT 0\n" + mem_txt
        c_f10.joinpath("circuits", "inj_z.stim").write_text(inj_txt, encoding="utf-8")
        card10 = ce.load_json_strict(c_f10.joinpath("card.json"), allow_floats=False)
        card10["primitives"].append(
            {
                "primitive": "INJ",
                "n_inst": 1,
                "evidence_tier": "measured",
                "footprint_qubits": 17,
                "duration_ticks": 18,
                "contexts": [
                    {
                        "context_id": "inj_z",
                        "basis": "Z",
                        "circuit_path": "circuits/inj_z.stim",
                        "k_logical": 1,
                        "n_data_out": 9,
                        "expected_readout_stab_rank": 4,
                        "expected_ref_paulis": ["Z"],
                        "noiseless_obs_pred": [0],
                        "r_in_rounds": 3,
                        "r_out_rounds": 3,
                        "target_shots": 100,
                    }
                ],
            }
        )
        _rewrite_digest(c_f10, card10)
        res10 = _run_verify(c_f10)
        self.assertNotEqual(res10.returncode, 0)
        self.assertIn("F10", res10.stdout)

    def test_p7c_f04_f08_f09_e02_e03_rejected(self) -> None:
        c_f04 = self._copy(self.surf3, "bad_f04")
        mz = c_f04.joinpath("circuits", "mem_z.stim").read_text(encoding="utf-8")
        obs_line = next(ln for ln in mz.splitlines() if ln.startswith("OBSERVABLE_INCLUDE(0)"))
        det_leak = "DETECTOR " + " ".join(t for t in obs_line.split()[1:-1])
        c_f04.joinpath("circuits", "mem_z.stim").write_text(mz + det_leak + "\n", encoding="utf-8")
        _rewrite_digest(c_f04, ce.load_json_strict(c_f04.joinpath("card.json"), allow_floats=False))
        res04 = _run_verify(c_f04)
        self.assertNotEqual(res04.returncode, 0)
        self.assertIn("F04", res04.stdout)

        c_f08 = self._copy(self.surf3, "bad_f08")
        pz = c_f08.joinpath("circuits", "ppm_in_z.stim").read_text(encoding="utf-8")
        lines = []
        for ln in pz.splitlines():
            if ln.startswith("OBSERVABLE_INCLUDE(0)"):
                lines.append("OBSERVABLE_INCLUDE(0) rec[-1]")
            else:
                lines.append(ln)
        c_f08.joinpath("circuits", "ppm_in_z.stim").write_text("\n".join(lines) + "\n", encoding="utf-8")
        _rewrite_digest(c_f08, ce.load_json_strict(c_f08.joinpath("card.json"), allow_floats=False))
        res08 = _run_verify(c_f08)
        self.assertNotEqual(res08.returncode, 0)
        self.assertIn("F08", res08.stdout)

        c_f09 = self._copy(self.surf3, "bad_f09")
        iz = c_f09.joinpath("circuits", "io_z.stim").read_text(encoding="utf-8")
        body_head, rest = iz.split("ZONE_BODY\n", 1)
        r_in_part, inst_on = rest.split("INSTANCE_START\n", 1)
        r_in_padded = "TICK\n" + r_in_part
        c_f09.joinpath("circuits", "io_z.stim").write_text(
            body_head + "ZONE_BODY\n" + r_in_padded + "INSTANCE_START\n" + inst_on, encoding="utf-8"
        )
        _rewrite_digest(c_f09, ce.load_json_strict(c_f09.joinpath("card.json"), allow_floats=False))
        res09 = _run_verify(c_f09)
        self.assertNotEqual(res09.returncode, 0)
        self.assertIn("F09", res09.stdout)

        c_e03 = self._copy(self.surf3, "bad_e03")
        iz2 = c_e03.joinpath("circuits", "io_z.stim").read_text(encoding="utf-8")
        c_e03.joinpath("circuits", "io_z.stim").write_text(
            iz2.replace("ZONE_ENCODE\n", "ZONE_ENCODE\nH 0\nTICK\nH 0\n", 1), encoding="utf-8"
        )
        _rewrite_digest(c_e03, ce.load_json_strict(c_e03.joinpath("card.json"), allow_floats=False))
        res03 = _run_verify(c_e03)
        self.assertNotEqual(res03.returncode, 0)
        self.assertIn("E03", res03.stdout)

        c_e02 = self._copy(self.surf3, "bad_e02")
        shutil.copy2(c_e02.joinpath("circuits", "ppm_in_z.stim"), c_e02.joinpath("circuits", "ppm_in_z_wit.stim"))
        card02 = ce.load_json_strict(c_e02.joinpath("card.json"), allow_floats=False)
        for ctx in card02["primitives"][2]["contexts"]:
            if ctx["context_id"] == "ppm_in_z_wit":
                ctx["expected_ref_paulis"] = ["Z", "Z"]
                ctx["expected_readout_stab_rank"] = 4
        _rewrite_digest(c_e02, card02)
        res02 = _run_verify(c_e02)
        self.assertNotEqual(res02.returncode, 0)
        self.assertIn("E02", res02.stdout)

    def test_p7d_float_stray_symlink_missing_receipt_and_v1_receipt_rejected(self) -> None:
        c_flt = self._copy(self.surf3, "bad_float")
        raw = c_flt.joinpath("card.json").read_text(encoding="utf-8")
        c_flt.joinpath("card.json").write_text(raw.replace('"target_shots": 100', '"target_shots": 100.0', 1), encoding="utf-8")
        res_flt = _run_verify(c_flt)
        self.assertNotEqual(res_flt.returncode, 0)

        c_stray = self._copy(self.surf3, "bad_stray")
        c_stray.joinpath("stray.txt").write_text("oops\n", encoding="utf-8")
        res_stray = _run_verify(c_stray)
        self.assertNotEqual(res_stray.returncode, 0)
        self.assertIn("card_digest mismatch", res_stray.stdout)

        c_sym = self._copy(self.surf3, "bad_symlink")
        os.symlink(str(self.surf3.joinpath("card.json")), str(c_sym.joinpath("link.json")))
        res_sym = _run_verify(c_sym)
        self.assertNotEqual(res_sym.returncode, 0)

        res_norec = _run_verify(self.surf3, "--verify-receipt")
        self.assertNotEqual(res_norec.returncode, 0)

        c_v1 = self._copy(self.surf3, "bad_v1_receipt")
        card_v1 = ce.load_json_strict(c_v1.joinpath("card.json"), allow_floats=False)
        for p_entry in card_v1["primitives"]:
            p_entry["certified_error"] = {"measured_upper": "0.1"}
        ce.dump_json_strict(card_v1, c_v1.joinpath("card.json"))
        receipt_v1 = {
            "schema_version": "uhr-ftqc-card-receipt-v1",
            "card_id": card_v1["card_id"],
            "card_digest": card_v1["card_digest"],
            "contract": "free/sd/p=1e-3/latency=10",
            "alpha_total": "0.001",
            "m_bounds": 4,
            "primitives": {
                p["primitive"]: {"n_shots": 200, "n_acc": 200, "k_fail": 0}
                for p in card_v1["primitives"]
            },
        }
        ce.dump_json_strict(receipt_v1, c_v1.joinpath("receipt.json"))
        res_v1 = _run_verify(c_v1, "--verify-receipt")
        self.assertNotEqual(res_v1.returncode, 0)
        self.assertIn("uhr-ftqc-card-receipt-v1", res_v1.stdout)

    def test_cli_component_and_interface(self) -> None:
        cli_a = self.tmp.joinpath("cli_surf3")
        cli_if = self.tmp.joinpath("cli_iface")
        env = dict(os.environ)
        env["PYTHONPATH"] = str(TOOLS_DIR)
        r1 = subprocess.run(
            [
                sys.executable, "-m", "ftqc_uhr_cards.competition_export",
                "component", "--code", "Surf3", "--out", str(cli_a),
                "--target-shots", "100", "--allow-placeholder-decoder",
            ],
            capture_output=True, text=True, env=env,
        )
        self.assertEqual(r1.returncode, 0, msg=r1.stdout + r1.stderr)
        r2 = subprocess.run(
            [
                sys.executable, "-m", "ftqc_uhr_cards.competition_export",
                "interface", "--party-a", str(cli_a), "--party-b", str(cli_a),
                "--out", str(cli_if), "--target-shots", "100", "--allow-placeholder-decoder",
            ],
            capture_output=True, text=True, env=env,
        )
        self.assertEqual(r2.returncode, 0, msg=r2.stdout + r2.stderr)
        v = _run_verify(cli_if, "--party-card-a", str(cli_a), "--party-card-b", str(cli_a))
        self.assertEqual(v.returncode, 0, msg=v.stdout + v.stderr)


    def test_v21_compact_adapter_and_ppm_in(self) -> None:
        comp_root = Path.home() / "work/uhr-competition-price-cards-2026-12-18/comp"
        gross = comp_root / "cards/gross_144_12_12_interleaved_free_measured"
        surf19 = comp_root / "cards/surface_d19_free_measured"
        c_bb = self.tmp.joinpath("bb144_compact_m3")
        ce.export_uhr_component_card(
            "BB144", c_bb, card_id="bb144_compact_m3",
            ppm_in_m_layers=3, include_ppm_in=True, include_ppm_x=False,
            target_shots=100, allow_placeholder_decoder=True,
        )
        v_bb = _run_verify(c_bb)
        self.assertEqual(v_bb.returncode, 0, msg=v_bb.stdout + v_bb.stderr)
        rep_bb = json.loads(v_bb.stdout)
        self.assertEqual(rep_bb["primitives"]["PPM_IN"]["min_fault_witness_weight"], 12)
        if gross.is_dir() and surf19.is_dir():
            c_ad = self.tmp.joinpath("gross_d19_adapter_c12_m2")
            ce.export_uhr_surface_interface_card(
                gross, surf19, c_ad, card_id="gross_d19_adapter_c12_m2",
                m_layers=2, r_merge=12, c_links=12,
                target_shots=100, allow_placeholder_decoder=True,
            )
            v_ad = _run_verify(c_ad, "--party-card-a", str(gross), "--party-card-b", str(surf19))
            self.assertEqual(v_ad.returncode, 0, msg=v_ad.stdout + v_ad.stderr)
            rep_ad = json.loads(v_ad.stdout)
            self.assertEqual(rep_ad["primitives"]["PPM_X"]["min_fault_witness_weight"], 12)
            self.assertLess(rep_ad["primitives"]["PPM_X"]["footprint_qubits"], 1500)


    def test_multislot_interface_export(self) -> None:
        c_bb = self.tmp.joinpath("bb144_ms_party")
        ce.export_uhr_component_card(
            "BB144", c_bb, card_id="bb144_ms_party",
            d_window=3, ppm_in_m_layers=2, include_ppm_in=True, include_ppm_x=False,
            r_merge=3, target_shots=100, allow_placeholder_decoder=True,
        )
        c_ms = self.tmp.joinpath("iface_bb144_m2_surf3")
        info = ce.export_uhr_surface_multislot_interface_card(
            c_bb, self.surf3, c_ms,
            card_id="iface_bb144_m2_surf3",
            slots_a=(0, 1), slot_b=0,
            m_layers=2, r_merge=3, c_links=2,
            target_shots=100, allow_placeholder_decoder=True,
        )
        self.assertEqual(info["n_contexts"], 6)
        v_ms = _run_verify(c_ms, "--party-card-a", str(c_bb), "--party-card-b", str(self.surf3))
        self.assertEqual(v_ms.returncode, 0, msg=v_ms.stdout + v_ms.stderr)
        card = ce.load_json_strict(c_ms.joinpath("card.json"), allow_floats=False)
        prim = card["primitives"][0]
        self.assertEqual(len(prim["contexts"]), 6)
        self.assertEqual(prim["operator_classes"]["A"][0]["slots"], [0, 1])
        # Negative guard tests (P9): duplicate, out-of-range, and m_layers < 2 must fail loudly.
        with self.assertRaises(ValueError):
            ce.export_uhr_surface_multislot_interface_card(
                c_bb, self.surf3, self.tmp.joinpath("bad_ms_dup"),
                slots_a=(0, 0), slot_b=0, m_layers=2, r_merge=3, allow_placeholder_decoder=True,
            )
        with self.assertRaises(ValueError):
            ce.export_uhr_surface_multislot_interface_card(
                c_bb, self.surf3, self.tmp.joinpath("bad_ms_oob"),
                slots_a=(0, 99), slot_b=0, m_layers=2, r_merge=3, allow_placeholder_decoder=True,
            )
        with self.assertRaises(ValueError):
            ce.export_uhr_surface_multislot_interface_card(
                c_bb, self.surf3, self.tmp.joinpath("bad_ms_ml"),
                slots_a=(0, 1), slot_b=0, m_layers=1, r_merge=3, allow_placeholder_decoder=True,
            )


if __name__ == "__main__":
    unittest.main()
