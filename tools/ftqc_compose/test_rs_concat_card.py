"""Unit, planted and refusal controls for `ftqc_compose.rs_concat_card` (RS-over-gross concat cards)."""

from __future__ import annotations

import ast
import hashlib
import json
import os
import sys
import tempfile
import unittest
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

from ftqc_codes.galois_qudits import gf2s_field
from ftqc_compose import rs_concat_card as rc

N, M_ROWS, D, M, R = 7, 4, 4, 1, 2
ALPHA = [3, 17, 101, 250, 777, 1500, 2047]
ARCH = rc.wills_arch()
DURS = [6, rc.zz_ticks(ARCH), rc.cat_try_ticks(ARCH, R)]
ROLES = {"idle": 0, "zz": [(1, 1)], "teleport": [(1, 6)], "cat": (2, 1)}
PRICES = [Fraction("1.585E-9"), Fraction("5.578E-5"), Fraction("1.0E-3")]
COMPS = [{"source": "published_placeholder", "rate": str(p), "citation": "test", "duration_ticks": d}
         for p, d in zip(["1.585E-9", "5.578E-5", "1.0E-3"], DURS)]


def _sched(T=2, R_cap=2, m=M_ROWS):
    return rc.rs_round_schedule(n=N, m=m, d=D, M=M, R=R, T=T, R_cap=R_cap, arch=ARCH, roles=ROLES, durations=DURS)


class TestStatic(unittest.TestCase):
    def test_zero_floats_in_module(self) -> None:
        tree = ast.parse(Path(rc.__file__).read_text(encoding="utf-8"))
        floats = [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)]
        calls = [n for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id == "float"]
        self.assertEqual(floats, [])
        self.assertEqual(calls, [])

    def test_parse_float_refused(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "x.json"
            p.write_text('{"rate": 1.5e-6}')
            with self.assertRaises(rc.RsCardError) as cm:
                rc.load_json_exact(p)
            self.assertEqual(cm.exception.code, "FLOAT-FORBIDDEN")
            p.write_text('{"rate": "1.5E-6", "n": 3}')
            self.assertEqual(rc.load_json_exact(p)["n"], 3)
        with self.assertRaises(rc.RsCardError):
            rc.dec(0.5)  # noqa: the refusal path itself

    def test_logical_and_physical_qubits(self) -> None:
        self.assertEqual(rc.logical_qubits(31, 6, 5), 1012)       # DESIGN §8 ruling 1
        self.assertEqual(rc.wills_physical_qubits(31, 6), 378 * 186 + 44 * 30 * 5 + 22 * 30 + 22 * 5)


class TestOuter(unittest.TestCase):
    def test_cauchy_beta_hat_all_minors_nonzero(self) -> None:
        f = gf2s_field(11)
        for (Mm, d) in ((1, 3), (2, 5), (2, 8), (3, 9)):
            bh = rc.cauchy_beta_hat(Mm, d)
            self.assertEqual((len(bh), len(bh[0])), (Mm, d - 1))
            for k in range(1, Mm + 1):
                for rows in combinations(range(Mm), k):
                    for cols in combinations(range(d - 1), k):
                        sub = [[bh[r][c] for c in cols] for r in rows]
                        self.assertNotEqual(_det(f, sub), 0, (Mm, d, rows, cols))
        with self.assertRaises(rc.RsCardError):
            rc.cauchy_beta_hat(3, 4)

    def test_grs_spec_dual_multipliers(self) -> None:
        f = gf2s_field(11)
        spec = rc.grs_outer_spec(N, D, M, R, ALPHA)
        for j, a in enumerate(ALPHA):
            prod = 1
            for i, b in enumerate(ALPHA):
                if i != j:
                    prod = f.mul(prod, a ^ b)
            self.assertEqual(f.mul(spec["column_multipliers_z"][j], prod), 1)
        with self.assertRaises(rc.RsCardError):
            rc.grs_outer_spec(N, D, M, R, ALPHA[:-1] + [ALPHA[0]])   # repeated point (planted)
        with self.assertRaises(rc.RsCardError):
            rc.grs_outer_spec(N, D, M, R, [0] + ALPHA[1:])           # zero point

    def test_mds_full_weight_against_enumeration(self) -> None:
        """D_s(M') by brute force over GF(8): the code with parity check (Cauchy | I)."""
        f = gf2s_field(3)
        for s, mr in ((2, 1), (3, 1), (3, 2), (4, 2), (4, 1)):
            k = s - mr
            xs, ys = list(range(1, mr + 1)), list(range(mr + 1, mr + 1 + k))
            h = [[f.inv(x ^ y) for y in ys] + [1 if r == i else 0 for r in range(mr)] for i, x in enumerate(xs)]
            full = 0
            for v in product(range(8), repeat=s):
                if all(v) and all(_dot(f, row, v) == 0 for row in h):
                    full += 1
            self.assertEqual(rc.mds_full_weight(s, mr, 8), full, (s, mr))
        self.assertEqual(rc.c_max(0, 5, 2048), 1)
        self.assertTrue(0 < rc.c_max(2, 5, 2048) < 3)


class TestSchedule(unittest.TestCase):
    def test_invariants(self) -> None:
        for T, Rc, m in ((1, 1, 3), (2, 3, 4), (3, 2, 6)):
            s = _sched(T, Rc, m)
            L = D - 1 + M
            st = s["static"]
            _covered(self, st["events"], N, st["ticks"])
            for sec in ("X", "Z"):
                at = s["sectors"][sec]
                _covered(self, at["events"], N, at["ticks"])
                cons = {c["index"]: c["consume"] for c in at["checks"]}
                self.assertEqual(sorted(cons), list(range(L)))
                y_end = max(cons[j][1] for j in range(D - 1))
                for ev in at["events"]:
                    self.assertFalse(ev["t0"] < y_end < ev["t1"], "H-sep straddle")
                    if ev["nu_dependent"]:
                        self.assertGreaterEqual(ev["t0"], y_end, "H-late")
                    self.assertGreaterEqual(ev["windows"] * DURS[ev["component"]] * (1 if ev["kind"] != "cat" else 1),
                                            (ev["t1"] - ev["t0"]) if ev["kind"] != "cat" else ev["try_ticks"])
                for j in range(L):
                    self.assertEqual(sum(1 for e in at["events"] if e["kind"] == "cat" and e["check"] == j), 1)
                    self.assertEqual(sorted(b for e in at["events"] if e["kind"] == "consume" and e["check"] == j
                                            for b in e["blocks"]), list(range(N)))
            A = s["sectors"]["X"]["ticks"]
            self.assertEqual(s["duration_ticks"], (m - 2) * (6 * rc.zz_ticks(ARCH) + Rc * 2 * A))
            self.assertEqual(A, L * (T * rc.cat_try_ticks(ARCH, R) + rc.zz_ticks(ARCH)))

    def test_counts(self) -> None:
        s = _sched(2, 3)
        cnt = {(c["component"], c["support"]): c["per_block_uses"] for c in rc.schedule_counts(s)}
        L = D - 1 + M
        self.assertEqual(cnt[(2, "row")], 2 * 3 * L * 2)                 # T * R_cap * L per sector, 2 sectors
        self.assertEqual(cnt[(1, "single")], 6 + 2 * 3 * L)              # teleports + consumptions
        with self.assertRaises(rc.RsCardError):
            rc.rs_round_schedule(n=N, m=M_ROWS, d=D, M=M, R=R, T=1, R_cap=1, arch=ARCH,
                                 roles=dict(ROLES, zz=[(1, 0)]), durations=DURS)   # uncovered consumption


class TestBound(unittest.TestCase):
    def test_planted_single_static_instance(self) -> None:
        """Planted truth: every price 0 except one idle window; tau = 2 at d = 4, so a support-1
        instance cannot fail the block alone and the bound is exactly 0; with support n >= tau
        (one multi-block static instance, the support fix) it is exactly eps."""
        s = _sched(1, 1)
        zero = [Fraction(0)] * 3
        b = rc.rs_fallback_bound(s, [Fraction(1, 1000), 0, 0], d=D, M=M, q=2048)
        self.assertGreater(b["space"], 0)       # many idle instances: second order
        s["static"]["events"] = [dict(s["static"]["events"][0], blocks=list(range(N)), support="row", component=0,
                                      windows=1)]
        for sec in ("X", "Z"):
            s["sectors"][sec]["events"] = [e for e in s["sectors"][sec]["events"] if e["kind"] != "idle"]
        b = rc.rs_fallback_bound(s, [Fraction(1, 1000)] + zero[1:], d=D, M=M, q=2048)
        self.assertEqual(b["space"], Fraction(1, 1000))
        self.assertEqual(b["time_like"] + b["round_exhaustion"], 0)

    def test_monotone_and_tiers(self) -> None:
        s = _sched(2, 2)
        base = rc.rs_fallback_bound(s, PRICES, d=D, M=M, q=2048)
        for i in range(3):
            pr = list(PRICES)
            pr[i] = pr[i] * 2
            self.assertGreater(rc.rs_fallback_bound(s, pr, d=D, M=M, q=2048)["uncapped"], base["uncapped"])
        tier1 = rc.rs_fallback_bound(s, PRICES, d=D, M=M, q=2048, mixing=False)
        self.assertGreater(tier1["time_like"], base["time_like"])
        c4 = rc.rs_fallback_bound(s, PRICES, d=D, M=M, q=2048, cat_tail="claim4", R=R)
        self.assertLess(c4["space"], base["space"])
        self.assertEqual(c4["time_like"], base["time_like"])

    def test_cat_try_certain_refused(self) -> None:
        with self.assertRaises(rc.RsCardError) as cm:
            rc.rs_fallback_bound(_sched(), [PRICES[0], PRICES[1], Fraction(1)], d=D, M=M, q=2048)
        self.assertEqual(cm.exception.code, "CAT-TRY-CERTAIN")

    def test_choose_caps_rule(self) -> None:
        T, Rc, rows = rc.choose_caps(lambda T, Rc: (Fraction(1, T * Rc), 10 * T + Rc), T_grid=(1, 2), R_grid=(1, 2))
        self.assertEqual((T, Rc), (2, 2))    # scores eps*D: (1,1) 11, (1,2) 6, (2,1) 21/2, (2,2) 11/2
        self.assertEqual(len(rows), 4)


class TestExport(unittest.TestCase):
    def test_bundle_digest_and_float_free(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = rc.export_rs_card(td, card_id="t_rs", contract="free", n=N, m=M_ROWS, d=D, M=M, R=R, alpha=ALPHA,
                                    components=COMPS, prices=PRICES, durations=DURS, roles=ROLES, arch=ARCH,
                                    admissibility="exhibition", label="published_placeholder",
                                    cap_grid=((1, 2), (1, 2)))
            card = rc.load_json_exact(Path(td) / "card.json")
            fh = {"schedule/round.json": hashlib.sha256((Path(td) / "schedule/round.json").read_bytes()).hexdigest()}
            self.assertEqual(rc.concat_card_digest(card, fh, []), card["card_digest"])
            mem = Fraction(card["certified_error"]["MEM"])
            self.assertGreaterEqual(mem, min(Fraction(1), (M_ROWS - 2) * res["bound"]["total"]))
            self.assertEqual(card["certified_error"]["IO"], "1")
            self.assertEqual(card["module"]["logical_qubits"], 11 * (M_ROWS - 2) * (N - 2 * (D - 1)))
            self.assertNotIn("time", card["certified_error"]["bound_terms"])        # dead terms never claimed
            self.assertNotIn("cat_uncaught", card["certified_error"]["bound_terms"])
            rc.load_json_exact(Path(td) / "receipt.json")
        with self.assertRaises(rc.RsCardError):
            with tempfile.TemporaryDirectory() as td:
                rc.export_rs_card(td, card_id="t_rs", contract="free", n=N, m=M_ROWS, d=D, M=M, R=R, alpha=ALPHA,
                                  components=[dict(COMPS[0], rate=1.5e-9)] + COMPS[1:], prices=PRICES, durations=DURS,
                                  roles=ROLES, arch=ARCH, admissibility="exhibition", label="x", T=1, R_cap=1)

    def test_missing_prices_need_caps(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(rc.RsCardError):
                rc.export_rs_card(td, card_id="t_rs", contract="free", n=N, m=M_ROWS, d=D, M=M, R=R, alpha=ALPHA,
                                  components=COMPS, prices=[None, None, None], durations=DURS, roles=ROLES, arch=ARCH,
                                  admissibility="admissible", label="x")
            res = rc.export_rs_card(td, card_id="t_rs", contract="free", n=N, m=M_ROWS, d=D, M=M, R=R, alpha=ALPHA,
                                    components=COMPS, prices=[None, None, None], durations=DURS, roles=ROLES, arch=ARCH,
                                    admissibility="admissible", label="x", T=1, R_cap=1)
            self.assertEqual(res["card"]["certified_error"]["MEM"], "1")
            self.assertIsNone(res["bound"])

    def test_stub_digest_is_referee_form(self) -> None:
        stub = rc.stub_component_card("x_ppm_in", "PPM_IN", contract="free", duration_ticks=90, contexts=[], note="n")
        from ftqc_compose.concat_card import _referee_card_digest
        self.assertEqual(stub["card_digest"], _referee_card_digest(stub, {}))


_COMP = Path(os.environ.get("UHR_COMPETITION_ROOT", Path(__file__).resolve().parents[3] / "uhr_ftqc_arithmetic_competition"))


@unittest.skipUnless((_COMP / "verifier" / "concat_card.py").exists(), "competition referee checkout not available")
class TestRefereeAgreement(unittest.TestCase):
    def test_exhibition_card_accepted_with_equal_bound(self) -> None:
        sys.path.insert(0, str(_COMP))
        from verifier.concat_card import verify_concat_card
        with tempfile.TemporaryDirectory() as td:
            res = rc.export_rs_card(td, card_id="t_rs_ref", contract="free", n=N, m=M_ROWS, d=D, M=M, R=R,
                                    alpha=ALPHA, components=COMPS, prices=PRICES, durations=DURS, roles=ROLES,
                                    arch=ARCH, admissibility="exhibition", label="published_placeholder", T=2, R_cap=2)
            rep = verify_concat_card(td, _COMP / "cards")
            self.assertEqual(rep["admissibility"]["tier_label"], "published_placeholder")
            ref = Fraction(rep["bound"]["MEM_bound_exact"])
            self.assertEqual(ref, min(Fraction(1), (M_ROWS - 2) * res["bound"]["total"]))


def _det(f, mat):
    """Determinant over GF(2^s) by elimination (char 2: no signs)."""
    a = [list(r) for r in mat]
    n = len(a)
    det = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if a[r][c]), None)
        if piv is None:
            return 0
        a[c], a[piv] = a[piv], a[c]
        det = f.mul(det, a[c][c])
        inv = f.inv(a[c][c])
        for r in range(c + 1, n):
            if a[r][c]:
                fac = f.mul(a[r][c], inv)
                a[r] = [x ^ f.mul(fac, y) for x, y in zip(a[r], a[c])]
    return det


def _dot(f, row, v):
    acc = 0
    for x, y in zip(row, v):
        acc ^= f.mul(x, y)
    return acc


def _covered(t, events, n, horizon):
    for b in range(n):
        iv = sorted((e["t0"], e["t1"]) for e in events if e["kind"] != "cat" and b in e["blocks"])
        cur = 0
        for s, e in iv:
            t.assertLessEqual(s, cur, f"gap on block {b} at {cur}")
            cur = max(cur, e)
        t.assertGreaterEqual(cur, horizon)


if __name__ == "__main__":
    unittest.main()
