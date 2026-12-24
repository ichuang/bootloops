"""P9 edge tests for `yoked2d_card`: loader refusals, component-role refusals, boundary values,
the epoch rule's tie and range edges, and the internal consistency guards (planted by patching
the bound they cross-check).  Component cards are synthetic `uhr-ftqc-card-v1` cards with real
digests, so nothing here needs the competition checkout."""

from __future__ import annotations

import hashlib
import io
import json
import os
import runpy
import sys
import tempfile
import unittest
import warnings
from fractions import Fraction
from pathlib import Path
from unittest import mock

from ftqc_compose import concat_card as cc
from ftqc_compose import yoked2d_card as yc
from ftqc_compose.rs_concat_card import component_card_digest
from ftqc_cards.uhr.circuit_ir import ContractSpec

W, D = 4, 3
SPEC = ContractSpec(connectivity="grid", p=Fraction(1, 1000), reaction_latency_ticks=10)


def contract_dict(**over) -> dict:
    raw = {"schema_version": "uhr-ftqc-contract-v1", "connectivity": "grid", "p": "1/1000",
           "reaction_latency_ticks": 10, "contract_name": "grid",
           "noise_model": {k: {"channel": v, "prob": "p"} for k, v in cc._EXPECTED_NOISE.items()}}
    raw.update(over)
    return {k: v for k, v in raw.items() if v is not None}


def mint(root: Path, cid: str, primitive: str, *, d_window: int = D, k: int = 1, duration: int = 18,
         cert: dict | None = None, contract: str = "grid", provenance: dict | None = None, receipt: bool = True) -> Path:
    d = root.joinpath(cid)
    d.joinpath("circuits").mkdir(parents=True, exist_ok=True)
    d.joinpath("decoders").mkdir(parents=True, exist_ok=True)
    d.joinpath("circuits", "c.stim").write_text(f"# {cid}\n")
    d.joinpath("decoders", "dec.py").write_text("# decoder\n")
    card = {"schema_version": "uhr-ftqc-card-v1", "card_id": cid, "contract": contract, "d_window": d_window,
            "block": {"k": k, "n_physical": k * d_window ** 2, "module_permanently_attached": False,
                      "module_footprint_qubits": 0},
            "decoder": {"deterministic": True, "command": ["python3", "decoders/dec.py"],
                        "source_files": ["decoders/dec.py"]},
            "primitives": [{"primitive": primitive, "duration_ticks": duration, "evidence_tier": "anchored",
                            "certified_error": {"anchored_upper": "1.0E-5"} if cert is None else cert,
                            "contexts": [{"context_id": "c", "basis": "Z", "circuit_path": "circuits/c.stim"}]}],
            "provenance": provenance or {}}
    fh = {p: hashlib.sha256(d.joinpath(p).read_bytes()).hexdigest() for p in ("circuits/c.stim", "decoders/dec.py")}
    card["card_digest"] = component_card_digest(card, fh)
    d.joinpath("card.json").write_text(json.dumps(card, indent=1, sort_keys=True) + "\n")
    if receipt:
        d.joinpath("receipt.json").write_text(json.dumps({"card_digest": card["card_digest"]}) + "\n")
    return d


class _Root(unittest.TestCase):
    def setUp(self) -> None:
        self._td = tempfile.TemporaryDirectory(prefix="p9_yoked2d_")
        self.root = Path(self._td.name)

    def tearDown(self) -> None:
        self._td.cleanup()

    def set3(self, *, mem: dict | None = None, x: dict | None = None, z: dict | None = None, tag: str = "a"):
        m = mint(self.root, f"mem_{tag}", "MEM", **(mem or {}))
        cx = mint(self.root, f"chkx_{tag}", "PPM_IN", **{"k": W, "duration": 40,
                                                       "provenance": {"axis": "X", "w": W, "d_in": D}, **(x or {})})
        cz = mint(self.root, f"chkz_{tag}", "PPM_IN", **{"k": W, "duration": 40,
                                                       "provenance": {"axis": "Z", "w": W, "d_in": D}, **(z or {})})
        return m, {"X": cx, "Z": cz}

    def export(self, comps, contract=SPEC, **kw):
        m, chk = comps
        args = dict(w=W, d_in=D, contract=contract, mem_card_dir=m, check_card_dirs=chk)
        args.update(kw)
        return yc.export_yoked2d_composed_card(self.root.joinpath("out_" + os.urandom(4).hex()), **args)

    def code_of(self, fn, *a, **kw) -> str:
        with self.assertRaises(yc.YokedCardError) as ctx:
            fn(*a, **kw)
        return ctx.exception.code


class TestReadComponent(_Root):
    def test_loader_refusals(self) -> None:
        d = mint(self.root, "m", "MEM")
        p = d.joinpath("card.json")
        good = p.read_text()
        p.write_text(good.replace('"d_window": 3', '"d_window": 3.0'))
        self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "FLOAT-FORBIDDEN")
        p.write_text(good)
        s = mint(self.root, "s", "MEM")
        s.joinpath("card.json").unlink()
        s.joinpath("card.json").symlink_to(p)
        self.assertEqual(self.code_of(yc.read_component_card, s, "MEM", contract="grid"), "SYMLINK")
        with self.assertRaises(yc.YokedCardError) as ctx:
            yc._assert_float_free({"a": [1, {"b": 0.5}]})
        self.assertEqual(ctx.exception.code, "FLOAT-FORBIDDEN")

    def test_inside_refusals(self) -> None:
        d = mint(self.root, "m", "MEM")
        c = d.joinpath("circuits", "c.stim")
        c.unlink()
        self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "COMPONENT-FILE-MISSING")
        c.symlink_to(d.joinpath("decoders", "dec.py"))
        self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "SYMLINK")
        self.root.joinpath("outside.stim").write_text("x\n")
        self.assertEqual(self.code_of(yc._inside, d, "../outside.stim"), "PATH-ESCAPE")

    def test_schema_contract_primitive(self) -> None:
        d = mint(self.root, "m", "MEM")
        p = d.joinpath("card.json")
        good = json.loads(p.read_text())
        p.write_text(json.dumps([good]))
        self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "COMPONENT-SCHEMA")
        p.write_text(json.dumps(dict(good, schema_version="other")))
        self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "COMPONENT-SCHEMA")
        p.write_text(json.dumps(good))
        self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="free"), "COMPONENT-CONTRACT")
        self.assertEqual(self.code_of(yc.read_component_card, d, "PPM_X", contract="grid"), "COMPONENT-PRIMITIVE")

    def test_price_and_duration_ranges(self) -> None:
        for price, ok in (("0", True), ("1", True), ("1.5", False), ("-0.1", False)):
            d = mint(self.root, f"p{price}", "MEM", cert={"anchored_upper": price})
            if ok:
                self.assertEqual(yc.read_component_card(d, "MEM", contract="grid")["price"], Fraction(price))
            else:
                self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "COMPONENT-PRICE-RANGE")
        d = mint(self.root, "pint", "MEM", cert={"anchored_upper": 0})
        self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "FLOAT-FORBIDDEN")
        for dur, ok in ((1, True), (0, False), (-3, False)):
            d = mint(self.root, f"d{dur}", "MEM", duration=dur)
            if ok:
                self.assertEqual(yc.read_component_card(d, "MEM", contract="grid")["duration_ticks"], 1)
            else:
                self.assertEqual(self.code_of(yc.read_component_card, d, "MEM", contract="grid"), "COMPONENT-DURATION")

    def test_tier_and_receipt(self) -> None:
        d = mint(self.root, "meas", "MEM", cert={"measured_upper": "1.0E-6"})
        r = yc.read_component_card(d, "MEM", contract="grid")
        self.assertEqual((r["tier"], r["receipt"]), ("measured", True))
        d = mint(self.root, "norec", "MEM", receipt=False)
        r = yc.read_component_card(d, "MEM", contract="grid")
        self.assertEqual((r["tier"], r["receipt"]), ("anchored", False))


class TestScheduleAndRule(unittest.TestCase):
    def _sched(self, **kw):
        a = dict(w=W, d_in=D, r_out=1, epochs=1, check_ticks={"X": 40, "Z": 40}, mem_ticks=10, memory_windows=1,
                 decode_delay_ticks=10)
        a.update(kw)
        return yc.yoked2d_epoch_schedule(**a)

    def test_decode_delay_equality_accepted(self) -> None:
        self.assertEqual(self._sched()["epoch_ticks"], 2 * 80 + 10)
        with self.assertRaises(yc.YokedCardError) as ctx:
            self._sched(decode_delay_ticks=11)
        self.assertEqual(ctx.exception.code, "DECODE-DELAY")

    def test_planted_layer_defects(self) -> None:
        real = cc._layer_rows

        def overlap(w, sec):
            rows = list(real(w, sec))
            rows[1] = rows[0]
            return rows

        def short(w, sec):
            rows = list(real(w, sec))
            rows[0] = 0
            return rows

        for fake, code in ((overlap, "LAYER-OVERLAP"), (short, "LAYER-COVER")):
            with mock.patch.object(yc, "_layer_rows", fake), self.assertRaises(yc.YokedCardError) as ctx:
                self._sched()
            self.assertEqual(ctx.exception.code, code)

    def test_rule_flat_rate_returns_l_min(self) -> None:
        # bracket proportional to the epoch length: the rate is flat, every L ties; the smallest wins
        r = yc.choose_memory_windows(lambda L: Fraction(7 + 3 * L), t_check=7, mem_ticks=3, l_min=2, l_max=50)
        self.assertEqual(r["L"], 2)
        self.assertEqual(sorted(r["rate_per_tick_probe"]), ["2", "3"])  # L_min itself, then L_min + 1

    def test_rule_reaches_l_max_exactly(self) -> None:
        g = {1: 10, 2: 5, 3: 1}
        br = lambda L: Fraction(L * g.get(L, L))  # rate g(L): 10, 5, 1, 4, 5, ...: minimum at L = 3
        self.assertEqual(yc.choose_memory_windows(br, t_check=0, mem_ticks=1, l_min=1, l_max=3)["L"], 3)
        with self.assertRaises(yc.YokedCardError) as ctx:
            yc.choose_memory_windows(br, t_check=0, mem_ticks=1, l_min=1, l_max=2)
        self.assertEqual(ctx.exception.code, "EPOCH-RULE-UNBOUNDED")


class TestExportRefusals(_Root):
    def test_params(self) -> None:
        comps = self.set3()
        for kw in ({"w": 0}, {"d_in": 0}, {"epochs": 0}, {"r_out": 0}, {"r_out": 1.0}):
            self.assertEqual(self.code_of(self.export, comps, **kw), "INVALID-PARAM", kw)
        for w in (2, 6):
            self.assertEqual(self.code_of(self.export, comps, w=w), "NOT-YOKED2D")
        self.assertEqual(self.code_of(self.export, comps, contract=contract_dict(contract_name="torus")),
                         "INVALID-CONTRACT")
        for delay in (-1, 1.0):
            self.assertEqual(self.code_of(self.export, comps, decode_delay_ticks=delay), "INVALID-PARAM")
        m, chk = comps
        self.assertEqual(self.code_of(self.export, (m, {"X": chk["X"]})), "INVALID-PARAM")

    def test_contract_name_falls_back_to_connectivity(self) -> None:
        # a contract without contract_name is named by its connectivity ("grid"), so it is not refused
        r = self.export(self.set3(), contract=contract_dict(contract_name=None))
        self.assertEqual(r["card"]["contract"], "grid")

    def test_delay_zero_accepted(self) -> None:
        r = self.export(self.set3(), decode_delay_ticks=0)
        self.assertEqual(r["receipt"]["epoch_rule"]["decode_delay_ticks"], 0)

    def test_roles(self) -> None:
        self.assertEqual(self.code_of(self.export, self.set3(mem={"d_window": 5}, tag="b")), "MEM-CARD-ROLE")
        self.assertEqual(self.code_of(self.export, self.set3(mem={"k": 2}, tag="c")), "MEM-CARD-ROLE")
        # first role test (d_window, block k) with the provenance consistent, so only it can fire
        self.assertEqual(self.code_of(self.export, self.set3(x={"d_window": 5}, tag="d")), "CHECK-CARD-ROLE")
        self.assertEqual(self.code_of(self.export, self.set3(z={"k": W - 1}, tag="e")), "CHECK-CARD-ROLE")
        self.assertEqual(self.code_of(self.export, self.set3(x={"duration": 2 * D * 6 - 1}, tag="f")),
                         "YOKE-MERGE-SHORT")
        r = self.export(self.set3(x={"duration": 2 * D * 6}, z={"duration": 2 * D * 6}, tag="g"))
        self.assertEqual(r["card"]["schedule"]["check_block_ticks"], 2 * 2 * D * 6 * 2)

    def test_unpublished_names_the_card(self) -> None:
        comps = self.set3(z={"receipt": False}, tag="h")
        with self.assertRaises(yc.YokedCardError) as ctx:
            self.export(comps)
        self.assertEqual(ctx.exception.code, "COMPONENT-UNPUBLISHED")
        self.assertIn("chkz_h", str(ctx.exception))
        self.assertNotIn("mem_h", str(ctx.exception))

    def test_epoch_rule_inputs(self) -> None:
        self.assertEqual(self.code_of(self.export, self.set3(mem={"cert": {"anchored_upper": "0"}}, tag="i")),
                         "EPOCH-RULE-DEGENERATE")
        comps = self.set3(tag="j")
        l_min = 1  # ceil(10 / 18)
        for mw in (0, 1.0):
            self.assertEqual(self.code_of(self.export, comps, memory_windows=mw), "INVALID-PARAM")
        r = self.export(comps, memory_windows=l_min)
        self.assertEqual(r["memory_windows"], l_min)
        r = self.export(comps, memory_windows=3, decode_delay_ticks=37)  # l_min = ceil(37 / 18) = 3
        self.assertEqual(r["memory_windows"], 3)
        self.assertEqual(self.code_of(self.export, comps, memory_windows=2, decode_delay_ticks=37), "INVALID-PARAM")

    def test_internal_guards(self) -> None:
        comps = self.set3(tag="k")
        real = cc.yoked_epoch_bound

        def off_bracket(*a, **k):
            b = real(*a, **k)
            return dict(b, B_ep=b["B_ep"] + Fraction(1, 10**30))

        def off_total(*a, **k):
            b = real(*a, **k)
            return dict(b, bound=b["bound"] + Fraction(1, 10**30))

        for fake in (off_bracket, off_total):
            with mock.patch.object(yc, "yoked_epoch_bound", fake), self.assertRaises(yc.YokedCardError) as ctx:
                self.export(comps)
            self.assertEqual(ctx.exception.code, "INTERNAL")

    def test_cli(self) -> None:
        m, chk = self.set3(tag="l")
        out = self.root.joinpath("cli")
        cpath = self.root.joinpath("contract.json")
        cpath.write_text(json.dumps(contract_dict()))
        buf = io.StringIO()
        with mock.patch("sys.stdout", buf):
            rc = yc._main(["--w", "4", "--d", "3", "--contract", str(cpath), "--mem-card", str(m), "--check-x-card",
                           str(chk["X"]), "--check-z-card", str(chk["Z"]), "--out", str(out)])
        self.assertEqual(rc, 0)
        self.assertEqual(json.loads(buf.getvalue())["card_id"], "concat_yoked2d_w4_d3_grid")
        self.assertTrue(out.joinpath("card.json").is_file())
        # run as a script: `--help` must reach argparse (SystemExit 0)
        argv = ["yoked2d_card", "--help"]
        with mock.patch.object(sys, "argv", argv), mock.patch("sys.stdout", io.StringIO()), warnings.catch_warnings(), \
                self.assertRaises(SystemExit) as ctx:
            warnings.simplefilter("ignore", RuntimeWarning)
            runpy.run_module("ftqc_compose.yoked2d_card", run_name="__main__")
        self.assertEqual(ctx.exception.code, 0)


if __name__ == "__main__":
    unittest.main()
