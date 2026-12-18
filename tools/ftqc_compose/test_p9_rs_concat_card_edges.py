"""P9 edge tests for `rs_concat_card`: outer-parameter boundaries, schedule edges (first
combination check, m = 3, caps), the outcome charge of an event that starts when a check has
finished consuming, the Claim-4 tail at w = R, and the exporter's cap selection."""

from __future__ import annotations

import tempfile
import unittest
from fractions import Fraction
from unittest import mock

from ftqc_compose import rs_concat_card as rc
from ftqc_compose.test_rs_concat_card import ALPHA, ARCH, COMPS, D, DURS, M, N, PRICES, R, ROLES, M_ROWS


def sched(**kw):
    a = dict(n=N, m=M_ROWS, d=D, M=M, R=R, T=1, R_cap=1, arch=ARCH, roles=ROLES, durations=DURS)
    a.update(kw)
    return rc.rs_round_schedule(**a)


class _Codes(unittest.TestCase):
    def code_of(self, fn, *a, **kw) -> str:
        with self.assertRaises(rc.RsCardError) as ctx:
            fn(*a, **kw)
        return ctx.exception.code


class TestOuterSpec(_Codes):
    def test_boundaries(self) -> None:
        self.assertEqual(self.code_of(rc.grs_outer_spec, N, D, M, R, [0] + ALPHA[1:]), "OUTER-PARAMS")
        self.assertEqual(self.code_of(rc.grs_outer_spec, N, D, M, R, ALPHA[:-1] + [2048]), "OUTER-PARAMS")  # = q
        self.assertEqual(rc.grs_outer_spec(N, D, M, R, ALPHA[:-1] + [2047])["n"], N)  # q - 1 accepted
        self.assertEqual(self.code_of(rc.grs_outer_spec, N, 2, M, R, ALPHA), "OUTER-PARAMS")    # d < 3
        self.assertEqual(rc.grs_outer_spec(N, 3, M, R, ALPHA)["d"], 3)                           # d = 3 accepted
        self.assertEqual(self.code_of(rc.grs_outer_spec, 6, 4, M, R, ALPHA[:6]), "OUTER-PARAMS")  # k = n - 2(d-1) = 0
        self.assertEqual(rc.grs_outer_spec(7, 4, M, R, ALPHA)["n"], 7)                            # k = 1 accepted

    def test_planted_basis_refused(self) -> None:
        real = rc.gf2s_field

        class Proxy:
            def __init__(self, f):
                self._f = f

            def __getattr__(self, k):
                return getattr(self._f, k)

            def is_normal_self_dual(self, g):
                return False

        with mock.patch.object(rc, "gf2s_field", lambda *a: Proxy(real(*a))):
            self.assertEqual(self.code_of(rc.grs_outer_spec, N, D, M, R, ALPHA), "OUTER-PARAMS")


class TestScheduleEdges(_Codes):
    def test_refusals(self) -> None:
        self.assertEqual(self.code_of(sched, m=2), "MODULE")
        self.assertEqual(self.code_of(sched, T=0), "CAPS")
        self.assertEqual(self.code_of(sched, R_cap=0), "CAPS")

    def test_first_combination_check_is_nu_dependent(self) -> None:
        at = sched()["sectors"]["X"]
        for ev in at["events"]:
            if ev["kind"] in ("cat", "consume"):
                self.assertEqual(ev["nu_dependent"], ev["check"] >= D - 1, ev)

    def test_m3_has_no_static_idle(self) -> None:
        s = sched(m=3)
        self.assertEqual(s["static"]["ticks"], ARCH["teleport_zz"] * rc.zz_ticks(ARCH))
        self.assertNotIn("idle", {ev["kind"] for ev in s["static"]["events"]})
        self.assertIn("idle", {ev["kind"] for ev in sched(m=4)["static"]["events"]})

    def test_outcome_charge_starts_after_consumption(self) -> None:
        # an event of attempt-check j (t0 in [c1_{j-1}, c1_j)) outside the y-window is charged to the
        # combination checks r >= j only: h = L - j (a check whose consumption ended at t0 is not charged)
        for M_ in (1, 2):
            s = sched(M=M_)
            L = D - 1 + M_
            ins = rc._instances(s, PRICES, D, M_)
            for sec in ("X", "Z"):
                at = s["sectors"][sec]
                ends = [c["consume"][1] for c in sorted(at["checks"], key=lambda c: c["index"])]
                for ev, rec in zip(at["events"], ins["sectors"][sec]["inst"]):
                    if rec["in_y"]:
                        continue
                    j = next(i for i in range(L) if ev["t0"] < ends[i])
                    self.assertEqual(rec["h"], L - j, (sec, ev["kind"], j))

    def test_straddle_refused(self) -> None:
        s = sched()
        at = s["sectors"]["X"]
        y_end = max(c["consume"][1] for c in at["checks"] if c["index"] < D - 1)
        at["events"][0] = dict(at["events"][0], t0=y_end - 1, t1=y_end + 1)
        self.assertEqual(self.code_of(rc.rs_fallback_bound, s, PRICES, d=D, M=M, q=2048), "H-SEP")


class TestBoundEdges(_Codes):
    def test_claim4_tail_at_w_equal_R(self) -> None:
        e = Fraction(1, 10)
        # eps_any = 1/9; w = 1: (1/10)/(9/10); w = 2 = R: (1/200)/(9/10); w = 3 > R: (1/6000)/(9/10)
        self.assertEqual(rc._cat_claim4_poly(e, 2, 3), [1, Fraction(1, 9), Fraction(1, 180), Fraction(1, 5400)])

    def test_M_range(self) -> None:
        s2 = sched(M=2)
        self.assertGreater(rc.rs_fallback_bound(s2, PRICES, d=D, M=2, q=2048)["total"], 0)  # M = d - 2 accepted
        self.assertEqual(self.code_of(rc.rs_fallback_bound, sched(), PRICES, d=D, M=0, q=2048), "OUTER-PARAMS")
        self.assertEqual(self.code_of(rc.rs_fallback_bound, sched(), PRICES, d=D, M=M, q=2048, cat_tail="steep"),
                         "CAT-TAIL")


    def test_claim4_with_free_cat_needs_no_R(self) -> None:
        # zero-price cat tries are not instances at all: claim4 tails are never formed, so R is unused
        pr = [PRICES[0], PRICES[1], Fraction(0)]
        s = sched()
        flat = rc.rs_fallback_bound(s, pr, d=D, M=M, q=2048)
        self.assertEqual(rc.rs_fallback_bound(s, pr, d=D, M=M, q=2048, cat_tail="claim4", R=None), flat)


class TestExportEdges(_Codes):
    def _export(self, **kw):
        a = dict(card_id="t_rs", contract="free", n=N, m=M_ROWS, d=D, M=M, R=R, alpha=ALPHA, components=COMPS,
                 prices=PRICES, durations=DURS, roles=ROLES, arch=ARCH, admissibility="exhibition", label="x")
        a.update(kw)
        with tempfile.TemporaryDirectory() as td:
            return rc.export_rs_card(td, **a)

    def test_mixing_refused(self) -> None:
        self.assertEqual(self.code_of(self._export, mixing="some", T=1, R_cap=1), "MIXING")

    def test_caps_from_the_given_grid(self) -> None:
        res = self._export(cap_grid=((2,), (3,)))
        sch = res["schedule"]
        self.assertEqual((sch["T"], sch["R_cap"]), (2, 3))
        self.assertEqual(len(res["receipt"]["caps"]["grid"]), 1)
        # one cap given is not enough: both are chosen from the grid
        res = self._export(T=5, cap_grid=((1,), (2,)))
        self.assertEqual((res["schedule"]["T"], res["schedule"]["R_cap"]), (1, 2))


if __name__ == "__main__":
    unittest.main()
