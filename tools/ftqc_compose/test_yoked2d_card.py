"""Controls for `ftqc_compose.yoked2d_card` (composed 2D-yoked card from sampled component cards).

Fixture: w = 4, d_in = 3, grid.  The X and Z yoke-check PPM_IN cards are real
`concat_card.export_yoke_check_card` exports; their certified prices, the minimal surface MEM card
and the receipts are minted here the way the competition referee's own tests mint component cards
(certified_error is outside the component digest).  The referee is imported only in this test.
"""

from __future__ import annotations

import ast
import hashlib
import json
import os
import shutil
import sys
import tempfile
import unittest
from fractions import Fraction
from math import comb
from pathlib import Path

from ftqc_compose import concat_card as cc
from ftqc_compose import yoked2d_card as yc
from ftqc_compose.rs_concat_card import component_card_digest

_COMP = Path(os.environ.get("UHR_COMPETITION_ROOT", Path(__file__).resolve().parents[3] / "uhr_ftqc_arithmetic_competition"))
_CONTRACT = _COMP / "contracts" / "grid_sd_p1e-3_l10.json"
_HAS_REFEREE = (_COMP / "verifier" / "concat_card.py").is_file() and _CONTRACT.is_file() and \
    (_COMP / "cards" / "surface_d15_grid_anchored" / "decoders").is_dir()

W, D = 4, 3
P_MEM, P_X, P_Z = "1.0E-6", "2.0E-5", "3.0E-5"


def mint_mem_card(root: Path, card_id: str, *, d_in: int, price: str, contract: str = "grid",
                  duration_ticks: int | None = None) -> Path:
    """A minimal certified surface MEM card (placeholder circuit and decoder files, real digest)."""
    d = root.joinpath(card_id)
    d.joinpath("circuits").mkdir(parents=True, exist_ok=True)
    d.joinpath("decoders").mkdir(parents=True, exist_ok=True)
    d.joinpath("decoders", "dec.py").write_text("# decoder\n")
    d.joinpath("circuits", "mem.stim").write_text(f"# {card_id} MEM\n")
    card = {"schema_version": "uhr-ftqc-card-v1", "card_id": card_id, "contract": contract, "family": "test",
            "d_window": d_in, "block": {"k": 1, "n_physical": d_in * d_in, "module_permanently_attached": False,
                                        "module_footprint_qubits": 0},
            "decoder": {"deterministic": True, "command": ["python3", "decoders/dec.py"],
                        "source_files": ["decoders/dec.py"]},
            "primitives": [{"primitive": "MEM", "duration_ticks": duration_ticks or 6 * d_in, "evidence_tier": "anchored",
                            "n_inst": 1, "footprint_qubits": 1, "certified_error": {"anchored_upper": price},
                            "contexts": [{"context_id": "mem", "basis": "Z", "circuit_path": "circuits/mem.stim",
                                          "r_in_rounds": d_in, "r_out_rounds": d_in}]}]}
    fh = {p: hashlib.sha256(d.joinpath(p).read_bytes()).hexdigest() for p in ("circuits/mem.stim", "decoders/dec.py")}
    card["card_digest"] = component_card_digest(card, fh)
    d.joinpath("card.json").write_text(json.dumps(card, indent=1, sort_keys=True) + "\n")
    d.joinpath("receipt.json").write_text(json.dumps({"card_digest": card["card_digest"], "card_id": card_id}) + "\n")
    return d


def certify_in_place(card_dir: Path, price: str) -> None:
    """Mint a certification: write certified_error (outside the digest) and a matching receipt."""
    card = json.loads(card_dir.joinpath("card.json").read_text())
    card["primitives"][0]["certified_error"] = {"anchored_upper": price}
    card_dir.joinpath("card.json").write_text(json.dumps(card, indent=2, sort_keys=True) + "\n")
    card_dir.joinpath("receipt.json").write_text(json.dumps({"card_digest": card["card_digest"],
                                                             "card_id": card["card_id"]}) + "\n")


def mint_fixture_components(root: str | Path, *, w: int = W, d_in: int = D, contract_path: str | Path = _CONTRACT,
                            p_mem: str = P_MEM, p_x: str = P_X, p_z: str = P_Z) -> dict[str, Path]:
    """Write the three component cards under `root` (one directory per card_id = a cards root)."""
    root = Path(root)
    mem = mint_mem_card(root, f"tmem_d{d_in}_grid", d_in=d_in, price=p_mem)
    out = {"MEM": mem}
    for axis, price in (("X", p_x), ("Z", p_z)):
        cid = f"tyoke_w{w}_d{d_in}_{axis.lower()}_grid"
        cc.export_yoke_check_card(w, d_in, axis, contract_path, root.joinpath(cid), anchors=["0.0060"],
                                  anchor_shots=[100], card_id=cid, check_noiseless=False)
        certify_in_place(root.joinpath(cid), price)
        out[axis] = root.joinpath(cid)
    return out


def _referee():
    sys.path.insert(0, str(_COMP))
    try:
        from verifier import concat_card as rcc  # type: ignore[import-not-found]
    finally:
        sys.path.pop(0)
    return rcc


class TestOffline(unittest.TestCase):
    def test_no_floats_no_div(self) -> None:
        tree = ast.parse(Path(yc.__file__).read_text(encoding="utf-8"))
        bad = [n for n in ast.walk(tree)
               if (isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)))
               or (isinstance(n, ast.Name) and n.id in ("float", "complex"))
               or (isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div))]
        self.assertEqual(bad, [])

    def test_epoch_rule_is_global_minimum(self) -> None:
        p, C0, c2, n = Fraction(1, 10**6), Fraction(48, 10**5), Fraction(90), 16

        def br(L: int) -> Fraction:
            eb = L * p
            return C0 + c2 * eb * eb + comb(n, 3) * eb ** 3

        r = yc.choose_memory_windows(br, t_check=152, mem_ticks=18, l_min=1)
        f = [br(L) * Fraction(1, 152 + 18 * L) for L in range(1, 3 * r["L"])]
        self.assertEqual(r["L"], 1 + min(range(len(f)), key=lambda i: (f[i], i)))
        # l_min above the optimum returns l_min
        self.assertEqual(yc.choose_memory_windows(br, t_check=152, mem_ticks=18, l_min=5 * r["L"])["L"], 5 * r["L"])

    def test_schedule_shape(self) -> None:
        s = yc.yoked2d_epoch_schedule(w=4, d_in=3, r_out=3, epochs=2, check_ticks={"X": 38, "Z": 40}, mem_ticks=18,
                                      memory_windows=5, decode_delay_ticks=10)
        self.assertEqual(len(s["check_instances"]), 4 * 4 * 3)
        self.assertEqual(s["epoch_ticks"], 3 * 2 * (38 + 40) + 5 * 18)
        # every patch is in a check of every layer, back to back: one B-stretch, no I-stretch
        for a in range(16):
            iv = sorted((c["t0"], c["t1"]) for c in s["check_instances"] if a in c["patches"])
            self.assertEqual(len(iv), 12)
            self.assertTrue(all(e0 == s1 for (_, e0), (s1, _) in zip(iv, iv[1:])))
        counts = yc.schedule_counts(s)
        self.assertEqual(sorted((c["component"], c["per_block_uses"]) for c in counts), [(0, 5), (1, 6), (2, 6)])
        with self.assertRaises(yc.YokedCardError):
            yc.yoked2d_epoch_schedule(w=4, d_in=3, r_out=1, epochs=1, check_ticks={"X": 38, "Z": 38}, mem_ticks=6,
                                      memory_windows=1, decode_delay_ticks=10)


@unittest.skipUnless(_HAS_REFEREE, "competition referee checkout not available")
class TestComposedFixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._td = tempfile.TemporaryDirectory(prefix="yoked2d_card_")
        cls.root = Path(cls._td.name)
        cls.cards = cls.root.joinpath("cards")
        cls.comp = mint_fixture_components(cls.cards)
        cls.out = cls.root.joinpath("card")
        cls.res = cls._export(cls.out)
        cls.rcc = _referee()

    @classmethod
    def tearDownClass(cls) -> None:
        cls._td.cleanup()

    @classmethod
    def _export(cls, out: Path, **kw):
        return yc.export_yoked2d_composed_card(out, w=W, d_in=D, contract=_CONTRACT, mem_card_dir=cls.comp["MEM"],
                                               check_card_dirs={"X": cls.comp["X"], "Z": cls.comp["Z"]},
                                               bootloops_commit="test", **kw)

    def _copy(self, name: str) -> Path:
        d = self.root.joinpath(name)
        shutil.copytree(self.out, d)
        return d

    def test_referee_accepts_checks_1_to_5(self) -> None:
        rep = self.rcc.verify_concat_card(self.out, self.cards)
        self.assertEqual(rep["checks_passed"], [1, 2, 3, 4, 5])
        self.assertEqual(rep["admissibility"]["tier_label"], "anchored")
        self.assertEqual(rep["schedule"]["n_check_instances"], 16)
        self.assertFalse(rep["schedule"]["has_I_stretches"])

    def test_bound_equals_referee_exactly(self) -> None:
        rep = self.rcc.verify_concat_card(self.out, self.cards)
        ref = Fraction(rep["bound"]["MEM_bound_exact"])
        self.assertEqual(ref, self.res["MEM"])
        self.assertLess(ref, 1)
        # the referee's eps values are the exporter's
        self.assertEqual(Fraction(rep["schedule"]["eps_chk"]), Fraction(P_Z))
        self.assertEqual(Fraction(rep["schedule"]["eps_B"]), self.res["eps_B"])
        self.assertEqual(self.res["eps_B"], self.res["memory_windows"] * Fraction(P_MEM))
        # independent ERR-5 arithmetic
        n, L = 16, self.res["memory_windows"]
        eb = L * Fraction(P_MEM)
        want = 2 * (4 * 4 * Fraction(P_Z) + 90 * eb ** 2 + comb(n, 3) * eb ** 3)
        self.assertEqual(self.res["bound"], want)

    def test_digest_parity(self) -> None:
        card = json.loads(self.out.joinpath("card.json").read_text())
        self.assertEqual(self.rcc.compute_concat_digest(self.out, card), card["card_digest"])
        for c in card["components"]:
            self.assertEqual(c["card_digest"], json.loads(self.cards.joinpath(c["card_id"], "card.json").read_text())["card_digest"])

    def test_export_is_deterministic(self) -> None:
        other = self.root.joinpath("card_again")
        self._export(other)
        a = sorted(p.relative_to(self.out).as_posix() for p in self.out.rglob("*") if p.is_file())
        b = sorted(p.relative_to(other).as_posix() for p in other.rglob("*") if p.is_file())
        self.assertEqual(a, b)
        self.assertEqual(a, ["card.json", "receipt.json", "schedule/epoch.json"])
        for rel in a:
            self.assertEqual(self.out.joinpath(rel).read_bytes(), other.joinpath(rel).read_bytes(), rel)
        raw = self.out.joinpath("schedule", "epoch.json").read_bytes()
        self.assertEqual(raw, yc.canonical_json_bytes(json.loads(raw)))

    def test_epoch_rule_recorded(self) -> None:
        rec = self.res["receipt"]["epoch_rule"]
        probe = {int(k): Fraction(v) for k, v in rec["rate_per_tick_probe"].items()}
        L = self.res["memory_windows"]
        self.assertLessEqual(probe[L], probe[L + 1])
        self.assertLess(probe[L], probe[L - 1])

    def test_planted_eps_chk_understated_refused(self) -> None:
        d = self._copy("plant_chk")
        card = json.loads(d.joinpath("card.json").read_text())
        n, L = 16, self.res["memory_windows"]
        eb = L * Fraction(P_MEM)
        low = 2 * (4 * 4 * (Fraction(P_Z) / 10) + 90 * eb ** 2 + comb(n, 3) * eb ** 3)  # eps_chk / 10
        card["certified_error"]["MEM"] = cc._up(low)
        card["certified_error"]["bound_terms"]["check"] = cc._up(2 * 16 * (Fraction(P_Z) / 10))
        d.joinpath("card.json").write_text(json.dumps(card, indent=1, sort_keys=True) + "\n")
        with self.assertRaises(self.rcc.ConcatCardError) as cm:
            self.rcc.verify_concat_card(d, self.cards)
        self.assertEqual(cm.exception.code, "CONCAT-BOUND-UNDERSTATED")

    def test_planted_component_price_raised_refused(self) -> None:
        cards2 = self.root.joinpath("cards_raised")
        shutil.copytree(self.cards, cards2)
        certify_in_place(cards2.joinpath(self.comp["Z"].name), "3.0E-4")  # the check card certifies 10x worse
        with self.assertRaises(self.rcc.ConcatCardError) as cm:
            self.rcc.verify_concat_card(self.out, cards2)
        self.assertEqual(cm.exception.code, "CONCAT-BOUND-UNDERSTATED")

    def test_planted_schedule_byte_refused(self) -> None:
        d = self._copy("plant_sched")
        p = d.joinpath("schedule", "epoch.json")
        p.write_bytes(p.read_bytes().replace(b'"epochs":1', b'"epochs":2'))
        with self.assertRaises(self.rcc.ConcatCardError) as cm:
            self.rcc.verify_concat_card(d, self.cards)
        self.assertEqual(cm.exception.code, "CONCAT-DIGEST-MISMATCH")

    def test_exporter_refusals(self) -> None:
        with self.assertRaises(yc.YokedCardError) as cm:  # sectors swapped: X card bound as Z
            yc.export_yoked2d_composed_card(self.root.joinpath("x1"), w=W, d_in=D, contract=_CONTRACT,
                                            mem_card_dir=self.comp["MEM"],
                                            check_card_dirs={"X": self.comp["Z"], "Z": self.comp["X"]})
        self.assertEqual(cm.exception.code, "CHECK-CARD-ROLE")
        bad = self.root.joinpath("cards_bad")
        shutil.copytree(self.cards, bad)
        mp = bad.joinpath(self.comp["MEM"].name, "circuits", "mem.stim")
        mp.write_text(mp.read_text() + "# edited\n")
        with self.assertRaises(yc.YokedCardError) as cm:
            yc.export_yoked2d_composed_card(self.root.joinpath("x2"), w=W, d_in=D, contract=_CONTRACT,
                                            mem_card_dir=bad.joinpath(self.comp["MEM"].name),
                                            check_card_dirs={"X": self.comp["X"], "Z": self.comp["Z"]})
        self.assertEqual(cm.exception.code, "COMPONENT-DIGEST")
        unc = self.root.joinpath("cards_unc")
        shutil.copytree(self.cards, unc)
        zc = unc.joinpath(self.comp["Z"].name, "card.json")
        card = json.loads(zc.read_text())
        del card["primitives"][0]["certified_error"]
        zc.write_text(json.dumps(card))
        with self.assertRaises(yc.YokedCardError) as cm:
            yc.export_yoked2d_composed_card(self.root.joinpath("x3"), w=W, d_in=D, contract=_CONTRACT,
                                            mem_card_dir=self.comp["MEM"],
                                            check_card_dirs={"X": self.comp["X"], "Z": unc.joinpath(self.comp["Z"].name)})
        self.assertEqual(cm.exception.code, "COMPONENT-UNCERTIFIED")


    def test_contributed_by_and_no_receipt(self) -> None:
        out_c = self.root.joinpath("card_contrib")
        res_c = self._export(out_c, contributed_by="tester", write_receipt=False)
        self.assertFalse(out_c.joinpath("receipt.json").exists())
        card_c = json.loads(out_c.joinpath("card.json").read_text())
        self.assertEqual(card_c["contributed_by"], "tester")
        self.assertEqual(self.rcc.compute_concat_digest(out_c, card_c), card_c["card_digest"])
        self.assertNotEqual(card_c["card_digest"], self.res["card"]["card_digest"])
        rep = self.rcc.verify_concat_card(out_c, self.cards)
        self.assertEqual(rep["checks_passed"], [1, 2, 3, 4, 5])
        self.assertEqual(Fraction(rep["bound"]["MEM_bound_exact"]), res_c["MEM"])
        # yoke-check card with contributed_by preserves referee digest
        chk_out = self.root.joinpath("chk_contrib")
        r_chk = cc.export_yoke_check_card(
            W, D, "X", _CONTRACT, chk_out, anchors=["0.0060"], anchor_shots=[100],
            card_id="tyoke_contrib_x", check_noiseless=False, contributed_by="tester",
        )
        self.assertTrue(r_chk["referee_digest_checked"])
        self.assertEqual(json.loads(chk_out.joinpath("card.json").read_text())["contributed_by"], "tester")
        chk_plain = self.root.joinpath("chk_plain")
        r_plain = cc.export_yoke_check_card(
            W, D, "X", _CONTRACT, chk_plain, anchors=["0.0060"], anchor_shots=[100],
            card_id="tyoke_contrib_x", check_noiseless=False,
        )
        self.assertEqual(r_chk["card_digest"], r_plain["card_digest"])
        # Invalid contributor guards (empty str and non-str)
        for bad in ("", 123):
            with self.assertRaises(yc.YokedCardError):
                self._export(self.root.joinpath(f"bad_y_{bad!r}"), contributed_by=bad)  # type: ignore[arg-type]
            with self.assertRaises(cc.ConcatCardError):
                cc.export_yoke_check_card(
                    W, D, "X", _CONTRACT, self.root.joinpath(f"bad_c_{bad!r}"),
                    anchors=["0.0060"], anchor_shots=[100],
                    card_id="tyoke_bad", check_noiseless=False, contributed_by=bad,  # type: ignore[arg-type]
                )
        # CLI flags: --contributed-by, --no-write-receipt, --receipt-out
        cli_out = self.root.joinpath("card_cli")
        cli_rec = self.root.joinpath("cli_rec", "assembly_receipt.json")
        rc = yc._main([
            "--out", str(cli_out), "--w", str(W), "--d", str(D), "--contract", str(_CONTRACT),
            "--mem-card", str(self.comp["MEM"]), "--check-x-card", str(self.comp["X"]),
            "--check-z-card", str(self.comp["Z"]), "--contributed-by", "tester",
            "--no-write-receipt", "--receipt-out", str(cli_rec),
        ])
        self.assertEqual(rc, 0)
        self.assertFalse(cli_out.joinpath("receipt.json").exists())
        self.assertTrue(cli_rec.is_file())
        self.assertEqual(json.loads(cli_out.joinpath("card.json").read_text())["contributed_by"], "tester")


if __name__ == "__main__":
    unittest.main()
