"""P9 edge tests for `concat_card`: contract loading, refusals with their tags, exact-text helpers,
planted mechanisms in `peierls_price`, the epoch schedule guards, the legacy `export_yoked2d_card`
control flow (with the heavy pricing replaced by recording fakes), `export_yoke_check_card`
consistency guards (planted by patching the helper each guard cross-checks), and the CLI.
Nothing here needs the competition checkout."""

from __future__ import annotations

import io
import json
import runpy
import sys
import tempfile
import types
import unittest
import warnings
from fractions import Fraction
from pathlib import Path
from unittest import mock

from ftqc_compose import concat_card as cc
from ftqc_cards.uhr.circuit_ir import ContractSpec

SPEC = ContractSpec(connectivity="grid", p=Fraction(1, 1000), reaction_latency_ticks=10)
W, D = 4, 3


def contract_dict(**over) -> dict:
    raw = {"schema_version": "uhr-ftqc-contract-v1", "connectivity": "grid", "p": "1/1000",
           "reaction_latency_ticks": 10, "contract_name": "grid",
           "noise_model": {k: {"channel": v, "prob": "p"} for k, v in cc._EXPECTED_NOISE.items()}}
    raw.update(over)
    return {k: v for k, v in raw.items() if v is not None}


def run_as_script(modname: str) -> int:
    with mock.patch.object(sys, "argv", [modname, "--help"]), mock.patch("sys.stdout", io.StringIO()), \
            warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        try:
            runpy.run_module(modname, run_name="__main__")
        except SystemExit as exc:
            return int(exc.code or 0)
    return -1  # the module did not reach its CLI


class _Tmp(unittest.TestCase):
    def setUp(self) -> None:
        self._td = tempfile.TemporaryDirectory(prefix="p9_concat_")
        self.root = Path(self._td.name)

    def tearDown(self) -> None:
        self._td.cleanup()

    def code_of(self, fn, *a, **kw) -> str:
        with self.assertRaises(cc.ConcatCardError) as ctx:
            fn(*a, **kw)
        return ctx.exception.code


class TestContract(_Tmp):
    def test_load_contract(self) -> None:
        spec, meta = cc.load_contract(contract_dict())
        self.assertEqual((spec.p, spec.reaction_latency_ticks, meta["contract_name"]), (Fraction(1, 1000), 10, "grid"))
        self.assertEqual(self.code_of(cc.load_contract, 42), "INVALID-CONTRACT")
        self.assertEqual(self.code_of(cc.load_contract, contract_dict(schema_version="v0")), "INVALID-CONTRACT")
        key = sorted(cc._EXPECTED_NOISE)[0]
        bad = contract_dict()
        bad["noise_model"][key] = {"channel": cc._EXPECTED_NOISE[key], "prob": "2p"}  # right channel, wrong prob
        self.assertEqual(self.code_of(cc.load_contract, bad), "CONTRACT-NOISE-MISMATCH")
        bad["noise_model"][key] = {"channel": "OTHER", "prob": "p"}
        self.assertEqual(self.code_of(cc.load_contract, bad), "CONTRACT-NOISE-MISMATCH")
        p = self.root.joinpath("c.json")
        p.write_text(json.dumps(contract_dict()).replace('"reaction_latency_ticks": 10', '"reaction_latency_ticks": 10.0'))
        self.assertEqual(self.code_of(cc.load_contract, p), "FLOAT-FORBIDDEN")


class TestContextRefusals(_Tmp):
    def test_refusals(self) -> None:
        self.assertEqual(self.code_of(cc._check_code, W, D, "Z", "hex", "row", 0, None), "INVALID-GEOMETRY")
        self.assertEqual(self.code_of(cc.build_yoke_check_context, 2, D, "Y", SPEC), "INVALID-AXIS")
        self.assertEqual(self.code_of(cc.build_yoke_check_context, 2, D, "Z", SPEC, r_pad=D - 1), "DOWNGRADE-A-PADDING")
        self.assertEqual(self.code_of(cc.build_yoke_check_context, 2, D, "Z", SPEC, r_ext=-1), "INVALID-EXTENSION")
        self.assertEqual(self.code_of(cc.build_patch_window_context, D, 0, SPEC), "INVALID-ROUNDS")
        self.assertEqual(cc.build_patch_window_context(D, 1, SPEC).meta["rounds"], 1)  # one round is accepted
        self.assertEqual(self.code_of(cc._rec_type, [0, 1], ["Z", "X"], "det"), "MIXED-SECTOR")

    def test_obs_types(self) -> None:
        self.assertEqual(cc._obs_types_from_labels(["outcome", "surviving_0"], "Z", "X"), ["Z", "X"])
        self.assertEqual(cc._obs_types_from_labels(["outcome", "surviving_0"], "X", "Z"), ["X", "Z"])

    def test_planted_noiseless_failures(self) -> None:
        tc = cc.build_patch_window_context(D, 1, SPEC)
        with mock.patch.object(cc, "backward_sweep", lambda *a: (0b1, [])):
            self.assertEqual(self.code_of(cc.verify_noiseless, tc, SPEC), "NONDETERMINISTIC")
        with mock.patch.object(cc, "verify_noiseless_tableau", lambda *a: (False, "planted")):
            self.assertEqual(self.code_of(cc.verify_noiseless, tc, SPEC, tableau=True), "TABLEAU-SIGN-FAIL")


class TestPeierlsPlanted(_Tmp):
    @classmethod
    def setUpClass(cls) -> None:
        cls.tc = cc.build_patch_window_context(D, 1, SPEC)
        cls.pre = cc.verify_noiseless(cls.tc, SPEC, tableau=False)
        cls.base = cc.peierls_price(cls.tc, SPEC, precomputed=cls.pre)["eps_exact"]

    def _with(self, extra):
        return cc.peierls_price(self.tc, SPEC, precomputed=dict(self.pre, _mechs=list(self.pre["_mechs"]) + extra))

    def test_undetected_logical_mechanism_is_charged(self) -> None:
        # a mechanism that flips the observable and no detector is a weight-0 failure: priced in full
        nd = len(self.tc.detectors)
        self.assertEqual(self._with([(None, "planted", Fraction(1, 100), 1 << nd)])["eps_exact"] - self.base,
                         Fraction(1, 100))

    def test_edge_prior_half_is_the_limit(self) -> None:
        nd = len(self.tc.detectors)
        far = (1 << 0) | (1 << (nd - 1))
        self.assertLessEqual(self._with([(None, "planted", Fraction(1, 2), far)])["eps_exact"], 1)
        with self.assertRaises(cc.ConcatCardError) as ctx:
            self._with([(None, "planted", Fraction(3, 5), far)])
        self.assertEqual(ctx.exception.code, "EDGE-PRIOR-ABOVE-HALF")

    def test_labels(self) -> None:
        r = cc.peierls_price(self.tc, SPEC, precomputed=self.pre)
        self.assertEqual(r["per_observable"][0]["label"], "logical")
        tc2 = cc.build_patch_window_context(D, 1, SPEC)
        tc2.observables.append(list(tc2.observables[0]))  # two observables, one label
        r = cc.peierls_price(tc2, SPEC, observables=[1])
        self.assertIsNone(r["per_observable"][0]["label"])


class TestOuterHelpers(_Tmp):
    def test_pair_fractions_structure(self) -> None:
        # the pair {0, 1} has a zero syndrome under the single check 0b11
        self.assertEqual(self.code_of(cc._pair_fractions, [0b11], [], 2), "C2-STRUCTURE")

    def test_c2_ranges(self) -> None:
        for w in (4, 6, 10):
            self.assertEqual(self.code_of(cc.c2_closed_form, w), "C2-CLOSED-FORM-RANGE")
        self.assertEqual(cc.c2_closed_form(8), Fraction(3 * 8**4 + 3 * 8**3 - 11 * 64 + 32, 8))
        self.assertEqual(self.code_of(cc.c2, 8, tie_coins="random"), "INVALID-TIE-COINS")

    def test_epoch_bound_refusals(self) -> None:
        self.assertEqual(self.code_of(cc.yoked_epoch_bound, 4, 3, "-1/10", 0, 0, 1), "NEGATIVE-RATE")
        for M in (0, 1.0):
            self.assertEqual(self.code_of(cc.yoked_epoch_bound, 4, 3, 0, 0, 0, M), "INVALID-M")
        self.assertEqual(cc.yoked_epoch_bound(4, 3, 0, 0, 0, 1)["bound"], 0)

    def test_prob_text(self) -> None:
        for p, s in ((Fraction(1, 1000), "0.001"), (Fraction(3, 8), "0.375"), (Fraction(1, 5), "0.2"),
                     (Fraction(1), "1"), (Fraction(7, 20), "0.35"), (Fraction(0), "0")):
            self.assertEqual(cc._prob_text(p), s)
        self.assertEqual(self.code_of(cc._prob_text, Fraction(1, 3)), "NONTERMINATING-PROB")

    def test_stim_noisy_text(self) -> None:
        tc = cc.build_patch_window_context(D, 1, SPEC)
        flat, _m = cc.compile_contract_circuit(tc, SPEC)
        txt = cc.circuit_stim_noisy_text(tc, SPEC)
        heads = [ln.split()[0] for ln in txt.splitlines() if ln]
        self.assertIn("DEPOLARIZE2(0.001)", heads)
        self.assertNotIn("I", heads)
        self.assertNotIn("XE", heads)
        n_sdg = sum(1 for op in flat if op[0] == "SDG")
        self.assertEqual(heads.count("S_DAG"), n_sdg)
        self.assertEqual(heads.count("CX"), sum(1 for op in flat if op[0] == "CX"))
        # an SDG op is rendered as S_DAG on its qubits
        tc2 = types.SimpleNamespace(detectors=[], observables=[], n_meas=lambda: 0)
        with mock.patch.object(cc, "compile_contract_circuit", lambda t, s: ([("SDG", [3, 4]), ("I", [1]), ("H", [2])], {})):
            self.assertEqual(cc.circuit_stim_noisy_text(tc2, SPEC), "S_DAG 3 4\nH 2\n")

    def test_ref_paulis(self) -> None:
        mk = lambda ops, obs: types.SimpleNamespace(noiseless_qubits={0}, ticks=[("READOUT", ops)], observables=obs)
        self.assertEqual(cc._ref_paulis(mk([("M", [0]), ("M", [0])], [[0, 1], [0]])), ["I", "Z"])
        self.assertEqual(self.code_of(cc._ref_paulis, mk([("M", [0]), ("MX", [0])], [[0, 1]])), "REF-PAULI-MIXED")


class TestEpochSchedule(_Tmp):
    def test_values(self) -> None:
        s = cc.yoked_epoch_schedule(W, D, 3, 2 * D, 1)
        layers = [st for st in s["steps"] if st["kind"] == "check_layer"]
        self.assertEqual(len(layers), 12)
        self.assertTrue(all(st["checks"] == list(range(W)) for st in layers))
        self.assertEqual(s["check_instances"], 4 * W * 3)
        self.assertEqual(s["epoch_ticks"], D * cc.TICKS_PER_ROUND + 12 * (2 * D * cc.TICKS_PER_ROUND + 2))

    def test_planted_guards(self) -> None:
        real = cc._layer_rows

        def overlap(w, axis):
            rows = list(real(w, axis))
            rows[1] = rows[0]
            return rows

        def short(w, axis):
            rows = list(real(w, axis))
            rows[0] = 0
            return rows

        for fake, code in ((overlap, "LAYER-OVERLAP"), (short, "LAYER-COVER")):
            with mock.patch.object(cc, "_layer_rows", fake):
                self.assertEqual(self.code_of(cc.yoked_epoch_schedule, W, D, 1, 2 * D, 1), code)
        realc = cc.build_2d_yoked_code

        def x_only(w):  # X family differs from the code, Z family agrees
            c = dict(realc(w))
            c["hx_rows"] = list(c["hx_rows"])[1:]
            return c

        with mock.patch.object(cc, "build_2d_yoked_code", x_only):
            self.assertEqual(self.code_of(cc.yoked_epoch_schedule, W, D, 1, 2 * D, 1), "LAYER-CODE-MISMATCH")


class TestLegacyExport(_Tmp):
    """`export_yoked2d_card` control flow; verification and Peierls pricing are recording fakes."""

    def _run(self, contract=SPEC, sched=None, **kw):
        calls = {"price": [], "verify": []}

        def verify(tc, spec, *, tableau=True):
            calls["verify"].append(tableau)
            return {"mechanisms": 0, "max_mech_round_span": 0, "ns_sweep": 0, "ns_tableau": 0}

        def price(tc, spec, *, observables=None, noise=None, mgf_mode=None, precomputed=None):
            obs = list(range(len(tc.observables))) if observables is None else list(observables)
            calls["price"].append((tc.meta["kind"], tc.meta.get("axis"), tc.meta["observable_labels"], obs))
            eps = Fraction(len(obs), 10**6)
            return {"per_observable": [{"observable": o, "sector": "Z", "ns": 1, "kept": True} for o in obs],
                    "eps_exact": eps, "eps_exact_str": str(eps), "eps_upward": "1", "d_circ_min": 3}

        patches = [mock.patch.object(cc, "verify_noiseless", verify), mock.patch.object(cc, "peierls_price", price),
                   mock.patch.object(cc, "audit_yoke_bus", lambda bc: {"planted": True})]
        if sched is not None:
            patches.append(mock.patch.object(cc, "yoked_epoch_schedule", sched))
        for p in patches:
            p.start()
        try:
            out = self.root.joinpath("legacy")
            res = cc.export_yoked2d_card(out, w=W, d_in=D, contract=contract, **kw)
        finally:
            for p in patches:
                p.stop()
        return res, calls, out

    def test_flow(self) -> None:
        res, calls, out = self._run(contract=contract_dict(contract_name=None))
        prm = res["receipt"]["parameters"]
        self.assertEqual((prm["r_pad"], prm["r_ext"], prm["r_merge"]), (D, D, 2 * D))
        self.assertEqual(res["card"]["contract"], "grid")
        self.assertTrue(res["card"]["card_id"].endswith("_grid"))
        checks = [c for c in calls["price"] if c[0] == "surface_yoke_check"]
        self.assertEqual(len(checks), 8)
        for kind, axis, labels, obs in checks:
            n = len(labels)
            if "product_at_readout" in labels:  # readout = axis: every observable
                self.assertEqual(obs, list(range(n)))
            else:  # the outcome is priced in the other context
                self.assertEqual(obs, list(range(1, n)))
        self.assertTrue(all(calls["verify"]))
        wit = json.loads(next(out.joinpath("witnesses").glob("check_x_row*roz.json")).read_text())
        self.assertTrue(all("ns" not in r and r["kept"] for r in wit["per_observable"]))
        json.loads(out.joinpath("receipt.json").read_text())

    def test_explicit_rounds(self) -> None:
        res, _c, _o = self._run(r_pad=4, r_ext=5, r_merge=7, tableau=False)
        prm = res["receipt"]["parameters"]
        self.assertEqual((prm["r_pad"], prm["r_ext"], prm["r_merge"]), (4, 5, 7))

    def test_schedule_count_guard(self) -> None:
        real = cc.yoked_epoch_schedule

        def short(*a):
            s = real(*a)
            return dict(s, check_instances=s["check_instances"] - 1)

        with self.assertRaises(cc.ConcatCardError) as ctx:
            self._run(sched=short)
        self.assertEqual(ctx.exception.code, "SCHEDULE-COUNT")


class TestYokeCheckCard(_Tmp):
    """`export_yoke_check_card` at w = 2 (linear bus), no competition checkout: a local contract
    file, placeholder decoder files, and (where a referee is needed) an in-memory fake referee."""

    def setUp(self) -> None:
        super().setUp()
        self.dec = self.root.joinpath("dec")
        self.dec.mkdir()
        self.dec.joinpath("run_mwpm.py").write_text("# placeholder\n")
        self.dec.joinpath("mwpm_decoder.cpp").write_text("// placeholder\n")
        self.cpath = self._contract(contract_dict())

    def _contract(self, raw) -> Path:
        d = self.root.joinpath("contracts")
        d.mkdir(exist_ok=True)
        p = d.joinpath(f"c{len(list(d.iterdir()))}.json")
        p.write_text(json.dumps(raw))
        return p

    def _export(self, w=2, axis="Z", cpath=None, **kw):
        args = dict(anchors=["0.0060"], anchor_shots=[100], decoder_dir=self.dec, check_noiseless=False)
        args.update(kw)
        out = self.root.joinpath("out", f"{len(list(self.root.glob('out/*')))}")
        return cc.export_yoke_check_card(w, D, axis, cpath or self.cpath, out, **args)

    def test_input_refusals(self) -> None:
        self.assertEqual(self.code_of(self._export, axis="Y"), "INVALID-AXIS")
        self.assertEqual(self.code_of(self._export, axis="Y", anchors=["1"]), "INVALID-AXIS")  # axis first
        for a in (["1"], ["1.0E-3"]):
            self.assertEqual(self.code_of(self._export, anchors=a), "ANCHOR-FORMAT")
        self.assertEqual(self.code_of(self._export, cpath=self._contract(contract_dict(contract_name="torus"))),
                         "INVALID-CONTRACT")

    def test_names_and_witness(self) -> None:
        r = self._export(cpath=self._contract(contract_dict(contract_name=None)))
        card = r["card"]
        self.assertEqual(card["contract"], "grid")
        self.assertEqual(card["card_id"], "yoke_check_w2_d3_z_linear_grid")
        self.assertEqual(card["provenance"]["witness"], "data-only X-logical of patch 0, readout X")
        self.assertFalse(r["referee_digest_checked"])
        # observable 1 of the witness is the X logical of patch 0 on the data
        bc = cc.linear_yoke_bus(2, D, "Z")
        want = {q - bc["n_base"] - 2 for q in range(bc["n_base"]) if (bc["x_bars"][0] >> q) & 1}
        txt = Path(r["card_dir"]).joinpath("circuits", "ppm_in_wit.stim").read_text().splitlines()
        line = next(ln for ln in txt if ln.startswith("OBSERVABLE_INCLUDE(1)"))
        self.assertEqual({int(t[4:-1]) for t in line.split()[1:]}, want)
        r = self._export(axis="X")
        self.assertEqual(r["card"]["provenance"]["witness"], "data-only Z-logical of patch 0, readout Z")
        r = self._export(w=4, geometry="array", line="row", index=0)
        self.assertEqual(r["card"]["card_id"], "yoke_check_w4_d3_z_array-row0_grid")

    def test_noiseless_checks_pass(self) -> None:
        self.assertIn("noiseless_ns", self._export(check_noiseless=True)["timings_ns"])

    def _third_call(self, name, change):
        real = getattr(cc, name)
        n = {"k": 0}

        def wrap(*a, **k):
            n["k"] += 1
            v = real(*a, **k)
            return change(v) if n["k"] == 3 else v

        return mock.patch.object(cc, name, wrap)

    def test_planted_guards(self) -> None:
        with self._third_call("_check_code", lambda bc: dict(bc, target_ops=[0])):  # export's own bus code
            self.assertEqual(self.code_of(self._export), "WITNESS-COMMUTES")
        with self._third_call("_check_code", lambda bc: dict(bc, n_base=bc["n_base"] + 1)):
            self.assertEqual(self.code_of(self._export), "N-BASE")
        with self._third_call("_ref_paulis", lambda ps: [ps[0], "Z" + ps[1][1:]]):  # witness Paulis only
            self.assertEqual(self.code_of(self._export), "REF-PAULI-SHAPE")
        realb = cc.build_yoke_check_context

        def differ(*a, **k):
            tc = realb(*a, **k)
            if k.get("readout_basis") == "X":
                tc.ticks = [("ENCODE", [("R", [0])])] + list(tc.ticks)
            return tc

        with mock.patch.object(cc, "build_yoke_check_context", differ):
            self.assertEqual(self.code_of(self._export), "ENCODE-BODY-DIFFER")
        with mock.patch.object(cc, "backward_sweep", lambda *a: (0, [])):
            self.assertEqual(self.code_of(self._export, check_noiseless=True), "WITNESS-NOT-NONDET")
        it = iter([10, 10, 11])
        with mock.patch.object(cc, "_text_instance_ticks", lambda t: next(it)):
            self.assertEqual(self.code_of(self._export), "FOOTPRINT-DURATION")
        with mock.patch.object(cc, "_text_instance_ticks", lambda t: 999):
            self.assertEqual(self.code_of(self._export), "DURATION-MISMATCH")

    def test_referee_paths(self) -> None:
        empty = self.root.joinpath("noref")
        empty.mkdir()
        self.assertEqual(self.code_of(self._export, referee_root=empty), "REFEREE-MISSING")
        ref = self.root.joinpath("fakeref")
        ref.mkdir()
        ref.joinpath("verify_card.py").write_text("# stands in for the referee\n")
        answer = {"v": None}

        def compute(out, card):
            if answer["v"] is not None:
                return answer["v"]
            import hashlib
            paths = sorted({c["circuit_path"] for c in card["primitives"][0]["contexts"]}) + card["decoder"]["source_files"]
            return cc._referee_card_digest(card, {p: hashlib.sha256(Path(out, p).read_bytes()).hexdigest() for p in paths})

        vc = types.ModuleType("verify_card")
        vc.compute_card_digest = compute
        vio = types.ModuleType("verifier.io_utils")
        vio.load_json_strict = lambda p, allow_floats=False: json.loads(Path(p).read_text())
        vpkg = types.ModuleType("verifier")
        vpkg.io_utils = vio
        with mock.patch.dict(sys.modules, {"verify_card": vc, "verifier": vpkg, "verifier.io_utils": vio}):
            self.assertTrue(self._export(referee_root=ref)["referee_digest_checked"])
            answer["v"] = "0" * 64
            self.assertEqual(self.code_of(self._export, referee_root=ref), "DIGEST-MISMATCH")


class TestCli(_Tmp):
    def test_export(self) -> None:
        seen = []

        def fake(out, **kw):
            seen.append(kw)
            return {"card": {"card_id": "cid", "card_digest": "dg"}, "eps_chk": Fraction(1, 2), "eps_B": Fraction(1, 4),
                    "bound": {"bound_upward": "1", "terms": {"check": "1/8"}}, "receipt": {"timings_ns": {}}}

        for extra, tab in (([], True), (["--no-tableau"], False)):
            buf = io.StringIO()
            with mock.patch.object(cc, "export_yoked2d_card", fake), mock.patch("sys.stdout", buf):
                self.assertEqual(cc._main(["export", "--w", "4", "--d", "3", "--contract", "c", "--out", "o", *extra]), 0)
            self.assertEqual(json.loads(buf.getvalue())["card_id"], "cid")
            self.assertIs(seen[-1]["tableau"], tab)

    def test_time_stages(self) -> None:
        cpath = self.root.joinpath("c.json")
        cpath.write_text(json.dumps(contract_dict()))
        rec = {}

        def verify(tc, spec, *, tableau=True):
            rec.setdefault("tableau", []).append(tableau)
            return {"ns_sweep": 1, "ns_tableau": 2, "mechanisms": 3}

        def price(tc, spec, *, observables=None, precomputed=None):
            rec.setdefault("obs", []).append(observables)
            return {"per_observable": [0], "d_circ_min": 3, "eps_upward": "0.1"}

        fake_tc = types.SimpleNamespace(nq=1, detectors=[0, 1])
        pats = [mock.patch.object(cc, "array_yoke_bus", lambda *a, **k: {"n_merged": 7}),
                mock.patch.object(cc, "build_yoke_check_context", lambda *a, **k: fake_tc),
                mock.patch.object(cc, "build_patch_window_context", lambda *a, **k: fake_tc),
                mock.patch.object(cc, "verify_noiseless", verify), mock.patch.object(cc, "peierls_price", price)]

        def run(stages):
            rec.clear()
            buf = io.StringIO()
            for p in pats:
                p.start()
            try:
                with mock.patch("sys.stdout", buf):
                    cc._main(["time", "--w", "4", "--d", "3", "--contract", str(cpath), "--stages", stages])
            finally:
                for p in pats:
                    p.stop()
            return json.loads(buf.getvalue().splitlines()[-1])

        last = run("compile")
        self.assertNotIn("n_merged", last)
        self.assertNotIn("sweep_ns", last)
        last = run("code,sweep,tableau,peierls,peierls1")
        self.assertEqual(last["n_merged"], 7)
        self.assertEqual(rec["tableau"], [True, False])  # the check context, then the window (always False)
        self.assertEqual(rec["obs"][0], [0])
        self.assertIn("peierls_obs", last)
        last = run("code,sweep,peierls")
        self.assertEqual(rec["tableau"], [False, False])
        self.assertIsNone(rec["obs"][0])
        last = run("code,sweep")
        self.assertNotIn("peierls_obs", last)

    def test_script_entry(self) -> None:
        self.assertEqual(run_as_script("ftqc_compose.concat_card"), 0)


if __name__ == "__main__":
    unittest.main()


class TestCircuitCardTextInstanceMarkers(unittest.TestCase):
    """INSTANCE_END is written exactly once, also when the instance ends on the last ZONE_BODY tick."""

    def _ctx(self):
        from ftqc_compose import concat_card as cc
        from ftqc_compose.test_concat_card import GRID

        return cc, cc.build_yoke_check_context(3, 3, "Z", GRID, r_pad=3, r_ext=0, r_merge=6)

    def _body_ticks(self, tc) -> int:
        return sum(1 for z, _ops in tc.ticks if z == "BODY")

    def test_instance_ending_on_last_body_tick(self) -> None:
        cc, tc = self._ctx()
        start = int(tc.meta["instance_start_tick"])
        tc.meta["instance_body_ticks"] = self._body_ticks(tc) - start
        lines = cc.circuit_card_text(tc).splitlines()
        self.assertEqual(lines.count("INSTANCE_START"), 1)
        self.assertEqual(lines.count("INSTANCE_END"), 1)
        i = lines.index("INSTANCE_END")
        self.assertEqual(lines[i - 1], "TICK")
        self.assertEqual(lines[i + 1], "ZONE_READOUT")

    def test_padded_instance_single_end(self) -> None:
        cc, tc = self._ctx()
        lines = cc.circuit_card_text(tc).splitlines()
        self.assertEqual(lines.count("INSTANCE_END"), 1)
        self.assertLess(lines.index("INSTANCE_END"), lines.index("ZONE_READOUT"))

    def test_instance_past_body_refused(self) -> None:
        cc, tc = self._ctx()
        start = int(tc.meta["instance_start_tick"])
        tc.meta["instance_body_ticks"] = self._body_ticks(tc) - start + 1
        with self.assertRaisesRegex(cc.ConcatCardError, "INSTANCE-UNCLOSED"):
            cc.circuit_card_text(tc)
