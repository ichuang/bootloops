"""Tests of `stim_oracle_yoked` (the uncertified Stim Monte Carlo oracle, plan E9 / P6).

The oracle needs numpy, stim and pymatching; without them every test here skips.  The GF(2) solver
and the minimum-weight tables are checked against independent brute force.  The pool builders and
the patch-level epoch are checked with planted component pools and a scripted generator, so every
expected count below is worked out by hand from the ERR-5 decoder's rules (majority over r_out,
abstain on an unreachable voted syndrome, lowest-index minimum-weight correction when the tie coin
reads 0, then a noiseless flush).

Run: `uv run --with stim --with pymatching --with numpy python3 -m unittest ftqc_compose.test_stim_oracle_yoked`
"""

from __future__ import annotations

import importlib.util
import io
import runpy
import sys
import unittest
import warnings
from fractions import Fraction
from itertools import combinations
from unittest import mock

_HAVE = all(importlib.util.find_spec(m) is not None for m in ("numpy", "stim", "pymatching"))

if _HAVE:
    import numpy as np

    from ftqc_codes import gf2
    from ftqc_compose import concat_card as cc
    from ftqc_compose import stim_oracle_yoked as so
    from ftqc_compose.yoke_bus import array_yoke_bus
    from ftqc_compose.yoked_surface import build_2d_yoked_code
    from ftqc_cards.uhr.circuit_ir import ContractSpec
    from ftqc_cards.uhr.surgery_compiler import _align_surviving_logicals

W = 4
FAMS = (("X", "row"), ("X", "col"), ("Z", "bicol"), ("Z", "birow"))


def _bit(r: int, c: int) -> int:
    return 1 << (r * W + c)


@unittest.skipUnless(_HAVE, "numpy, stim and pymatching not installed")
class TestSolveRows(unittest.TestCase):
    def _check(self, rows, e):
        rhs = np.array([[sum(a * b for a, b in zip(row, ee)) % 2 for row in rows] for ee in e], dtype=np.uint8)
        sol = so._solve_rows(rows, rhs, len(rows[0]))
        back = (sol.astype(int) @ np.array(rows, dtype=int).T) % 2
        self.assertTrue(np.array_equal(back, rhs))
        return sol

    def test_full_rank_recovers_planted(self) -> None:
        rows = [[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [1, 0, 0, 0]]
        e = [[a, b, c, d] for a in (0, 1) for b in (0, 1) for c in (0, 1) for d in (0, 1)]
        self.assertEqual(self._check(rows, e).tolist(), e)

    def test_rank_deficient_consistent(self) -> None:
        # a repeated row: consistent right-hand sides must solve, free variables read 0
        rows = [[1, 1, 0], [1, 1, 0], [0, 0, 1]]
        sol = self._check(rows, [[1, 0, 1], [0, 1, 0], [1, 1, 1]])
        self.assertEqual(sol.tolist(), [[1, 0, 1], [1, 0, 0], [0, 0, 1]])

    def test_inconsistent_refused(self) -> None:
        with self.assertRaises(RuntimeError):
            so._solve_rows([[1, 0], [1, 0]], np.array([[1, 0]], dtype=np.uint8), 2)


@unittest.skipUnless(_HAVE, "numpy, stim and pymatching not installed")
class TestMinWeightTables(unittest.TestCase):
    def test_against_brute_force(self) -> None:
        h = [0b1111000, 0b1100110, 0b1010101, 0b0000011]  # n = 7, four independent checks
        n = 7
        tab, m = so._minweight_tables(h, n)
        self.assertEqual(m, len(h))
        want: dict[int, set[int]] = {}
        for wt in range(n + 1):  # by increasing weight: the first weight to reach a syndrome is its minimum
            for sup in combinations(range(n), wt):
                e = sum(1 << q for q in sup)
                s = sum((bin(r & e).count("1") % 2) << j for j, r in enumerate(h))
                if s not in want:
                    want[s] = {e}
                elif bin(min(want[s])).count("1") == wt:
                    want[s].add(e)
        self.assertEqual(set(tab), set(want))
        for s, v in tab.items():
            self.assertEqual(sorted(v.tolist()), sorted(want[s]))
            self.assertEqual(v.tolist(), sorted(v.tolist()))  # enumeration order: lowest pattern first


def _fake_ctx(w, d, axis, spec, *, readout_basis, geometry, line):
    return ("ctx", axis, line, readout_basis)


@unittest.skipUnless(_HAVE, "numpy, stim and pymatching not installed")
class TestPools(unittest.TestCase):
    """Pool builders, with the Stim sampler replaced by planted observable flips."""

    def _check(self, axis, line, bc) -> None:
        """`_check_pool` on bus code `bc`, with Stim replaced by flips planted from the physics: a
        Z readout reads Z-type logicals, flipped by X deposits (Xbar_i); an X readout the reverse."""
        rng = np.random.default_rng(7)
        shots = 64
        spec = ContractSpec(connectivity="grid", p=Fraction(1, 1000), reaction_latency_ticks=10)
        _t, sx, sz = _align_surviving_logicals(bc["n_base"], bc["hx_base"], bc["hz_base"], bc["x_bars"],
                                               bc["z_bars"], bc["target_ops"], axis)
        planted = {}
        calls = []

        def sample(tc, spec_, shots_, seed):
            ro = tc[3]
            calls.append((ro, seed))
            obs = list(sz if ro == "Z" else sx) + ([bc["target_ops"][0]] if ro == axis else [])
            partner = bc["x_bars"] if ro == "Z" else bc["z_bars"]
            dep = rng.integers(0, 2, size=(shots_, W)).astype(np.uint8)
            out0 = rng.integers(0, 2, size=shots_).astype(np.uint8)
            fl = np.zeros((shots_, 1 + len(obs)), dtype=np.uint8)
            fl[:, 0] = out0
            for k, P in enumerate(obs):
                for i in range(W):
                    if bin(P & partner[i]).count("1") % 2:
                        fl[:, 1 + k] ^= dep[:, i]
            planted[ro] = (dep, out0, obs, partner)
            return fl

        with mock.patch.object(cc, "build_yoke_check_context", _fake_ctx), \
                mock.patch.object(so, "array_yoke_bus", lambda *a, **k: bc), \
                mock.patch.object(so, "_sample_context", sample):
            out = so._check_pool(W, 3, axis, line, spec, shots, 1000)
        self.assertEqual(calls, [("Z", 1000), ("X", 1001)])
        self.assertEqual(set(out), {"dep_X", "dep_Z", "outcome"})
        self.assertTrue(np.array_equal(out["outcome"], planted[axis][1]))
        for ro, key in (("Z", "dep_X"), ("X", "dep_Z")):
            dep, _o, obs, partner = planted[ro]
            rows = np.array([[bin(P & partner[i]).count("1") % 2 for i in range(W)] for P in obs], dtype=int)
            # the solved deposits reproduce every planted observable flip
            self.assertTrue(np.array_equal((out[key].astype(int) @ rows.T) % 2, (dep.astype(int) @ rows.T) % 2))
            if ro == axis:  # surviving logicals plus the measured product fix all w deposits
                self.assertEqual(len(obs), W)
                self.assertTrue(np.array_equal(out[key], dep))

    def test_check_pool_recovers_planted_deposits(self) -> None:
        for axis, line in FAMS:
            self._check(axis, line, array_yoke_bus(W, 3, axis, line, 0))

    def test_check_pool_invariant_under_logical_representatives(self) -> None:
        # Zbar_0 times a Z stabilizer is the same logical; the deposit rows must not change.  The
        # representative is chosen so that pairing Z-type observables with Zbar (instead of Xbar)
        # would give different rows: the test then pins which partner each readout uses.
        par = lambda a, b: bin(a & b).count("1") % 2
        bc = array_yoke_bus(W, 3, "X", "row", 0)
        for s in bc["hz_base"]:
            zb = [bc["z_bars"][0] ^ s] + list(bc["z_bars"][1:])
            bc2 = dict(bc, z_bars=zb)
            _t, _sx, sz = _align_surviving_logicals(bc2["n_base"], bc2["hx_base"], bc2["hz_base"], bc2["x_bars"],
                                                    zb, bc2["target_ops"], "X")
            if [[par(P, bc2["x_bars"][i]) for i in range(W)] for P in sz] != [[par(P, zb[i]) for i in range(W)] for P in sz]:
                break
        else:
            self.fail("no separating representative found")
        self._check("X", "row", bc2)

    def test_window_pool_basis_and_seeds(self) -> None:
        calls = []

        def ctx(d, rounds, spec, *, readout_basis):
            return ("win", readout_basis)

        def sample(tc, spec, shots, seed):
            calls.append((tc[1], seed))
            return np.full((shots, 1), 1 if tc[1] == "Z" else 0, dtype=np.uint8)

        with mock.patch.object(cc, "build_patch_window_context", ctx), mock.patch.object(so, "_sample_context", sample):
            out = so._window_pool(3, 3, None, 5, 100)
        self.assertEqual(calls, [("Z", 107), ("X", 108)])
        self.assertEqual(out["dep_X"].tolist(), [1] * 5)  # Z readout of the window: its X deposits
        self.assertEqual(out["dep_Z"].tolist(), [0] * 5)


class _ScriptedRng:
    """Stands in for numpy's Generator inside `run_oracle`.

    Draw order of `run_oracle`: call 0 picks window X deposits per (shot, patch), call 1 window Z
    deposits; then for each repetition, family (FAMS order) and check i, call j (outcome, and the
    deposit of the same readout context) then jz (the other context's deposit).  Unscripted calls,
    and every tie coin, read 0."""

    def __init__(self, script: dict[int, "np.ndarray"]):
        self.script = script
        self.calls = 0

    def integers(self, lo, hi, size):
        k = self.calls
        self.calls += 1
        if k in self.script:
            return np.asarray(self.script[k], dtype=np.int64).reshape(size)
        return np.zeros(size, dtype=np.int64)


def _call(rep: int, fam: int, i: int, which: int) -> int:
    return 2 + rep * (len(FAMS) * W * 2) + fam * (W * 2) + i * 2 + which


@unittest.skipUnless(_HAVE, "numpy, stim and pymatching not installed")
class TestRunOracleDecoder(unittest.TestCase):
    """The patch-level ERR-5 epoch on planted pools (pool entry 0 is clean, entry 1 planted)."""

    SPEC = None

    def _run(self, *, shots, r_out, script, win=None, fams=None):
        win = win or {"dep_X": np.zeros(2, np.uint8), "dep_Z": np.zeros(2, np.uint8)}
        clean = {"outcome": np.zeros(2, np.uint8), "dep_X": np.zeros((2, W), np.uint8), "dep_Z": np.zeros((2, W), np.uint8)}
        fams = fams or {}
        spec = ContractSpec(connectivity="grid", p=Fraction(1, 1000), reaction_latency_ticks=10)

        def check_pool(w, d, axis, line, spec_, pool, seed):
            return fams.get((axis, line), clean)

        rng = _ScriptedRng(script)
        with mock.patch.object(so, "_window_pool", lambda d, rounds, spec_, pool, seed: win), \
                mock.patch.object(so, "_check_pool", check_pool), \
                mock.patch.object(so.np.random, "default_rng", lambda seed: rng):
            return so.run_oracle(W, 3, spec, shots=shots, pool=2, r_out=r_out, seed=1)

    def _counts(self, r):
        return (r["fails"], r["fails_Z"], r["fails_X"], r["abstain_X_checks"], r["abstain_Z_checks"])

    def test_clean_pools_never_fail(self) -> None:
        r = self._run(shots=3, r_out=3, script={})
        self.assertEqual(self._counts(r), (0, 0, 0, 0, 0))
        self.assertEqual(r["rounds_B"], 3)

    def test_distinct_syndromes_corrected_per_shot(self) -> None:
        # shot 0: window Z on patch (0,0); shot 1: Z on (1,1).  Each is caught by its row and column
        # X checks and has a unique weight-1 correction, so neither shot fails.  Applying one shot's
        # correction to the other leaves Z(0,0)Z(1,1) on both, whose lowest min-weight flush
        # correction Z(0,1)Z(1,0) completes a logical.
        pidx = np.zeros((2, W * W), np.int64)
        pidx[0, 0] = 1
        pidx[1, W + 1] = 1
        win = {"dep_X": np.zeros(2, np.uint8), "dep_Z": np.array([0, 1], np.uint8)}
        r = self._run(shots=2, r_out=3, script={1: pidx}, win=win)
        self.assertEqual(self._counts(r), (0, 0, 0, 0, 0))

    def test_abstain_then_flush(self) -> None:
        # window Z on (0,0) and the row-0 X check misreports at every repetition: the voted X
        # syndrome is {col 0} alone, unreachable (rows and columns of the yoke sum to the same
        # vector), so the decoder abstains; the flush then sees {row 0, col 0} and removes Z(0,0).
        pidx = np.zeros((1, W * W), np.int64)
        pidx[0, 0] = 1
        win = {"dep_X": np.zeros(2, np.uint8), "dep_Z": np.array([0, 1], np.uint8)}
        row = {"outcome": np.array([0, 1], np.uint8), "dep_X": np.zeros((2, W), np.uint8),
               "dep_Z": np.zeros((2, W), np.uint8)}
        script = {1: pidx, **{_call(rep, 0, 0, 0): [1] for rep in range(3)}}
        r = self._run(shots=1, r_out=3, script=script, win=win, fams={("X", "row"): row})
        self.assertEqual(self._counts(r), (0, 0, 0, 1, 0))

    def test_even_r_out_tie_is_no_majority(self) -> None:
        # r_out = 2: one misreport of X check row 0 and one of Z check bicol 0 (repetition 0 only)
        # are ties, not majorities, so the voted syndromes are empty and nothing abstains.
        flip = {"outcome": np.array([0, 1], np.uint8), "dep_X": np.zeros((2, W), np.uint8),
                "dep_Z": np.zeros((2, W), np.uint8)}
        script = {_call(0, 0, 0, 0): [1], _call(0, 2, 0, 0): [1]}
        r = self._run(shots=1, r_out=2, script=script, fams={("X", "row"): flip, ("Z", "bicol"): flip})
        self.assertEqual(self._counts(r), (0, 0, 0, 0, 0))

    def test_outcome_and_deposit_share_a_shot(self) -> None:
        # X check row 0, entry 1: outcome flipped AND a Z deposit on (0,0), drawn together (index j)
        # at all three repetitions.  Votes: row 0 reads 1,0,1 and column 0 reads 1,0,1, so the voted
        # syndrome {row 0, col 0} matches the final Z(0,0) and is corrected: no abstain, no failure.
        # Drawing the deposit from the other index (jz) would leave the outcome flips alone: an
        # unreachable {row 0} and an abstain.
        ent = {"outcome": np.array([0, 1], np.uint8), "dep_X": np.zeros((2, W), np.uint8),
               "dep_Z": np.array([[0] * W, [1] + [0] * (W - 1)], np.uint8)}
        script = {_call(rep, 0, 0, 0): [1] for rep in range(3)}
        r = self._run(shots=1, r_out=3, script=script, fams={("X", "row"): ent})
        self.assertEqual(self._counts(r), (0, 0, 0, 0, 0))

    def test_other_context_deposit_uses_jz(self) -> None:
        # X check row 1: its X deposit comes from the Z-readout context, index jz.  Planted at jz
        # (r_out = 1): X on (1,0),(1,1).  The Z checks read {birow 0, birow 1} (bicol 1 holds both
        # patches); the weight-2 patterns with that syndrome are X(r,c)X(r,c+1) for r in {0,1},
        # c in {0,2}, and the lowest, X(0,0)X(0,1), leaves the 2x2 block (0..1, 0..1), which is not in
        # the span of the row and column X checks: one X-sector failure.  The same entry at index j
        # deposits nothing.
        ent = {"outcome": np.zeros(2, np.uint8), "dep_Z": np.zeros((2, W), np.uint8),
               "dep_X": np.array([[0] * W, [1, 1, 0, 0]], np.uint8)}
        r1 = self._run(shots=1, r_out=1, script={_call(0, 0, 1, 1): [1]}, fams={("X", "row"): ent})
        r0 = self._run(shots=1, r_out=1, script={_call(0, 0, 1, 0): [1]}, fams={("X", "row"): ent})
        self.assertEqual(self._counts(r1), (1, 0, 1, 0, 0))
        self.assertEqual(self._counts(r0), (0, 0, 0, 0, 0))


@unittest.skipUnless(_HAVE, "numpy, stim and pymatching not installed")
class TestRunOracleStim(unittest.TestCase):
    """A small real run: Stim and PyMatching on the contract-noise contexts."""

    def test_small_run_is_seeded_and_consistent(self) -> None:
        spec = ContractSpec(connectivity="grid", p=Fraction(1, 1000), reaction_latency_ticks=10)
        a = so.run_oracle(W, 3, spec, shots=300, pool=100, r_out=3, seed=11)
        b = so.run_oracle(W, 3, spec, shots=300, pool=100, r_out=3, seed=11)
        for k in ("fails", "fails_Z", "fails_X", "abstain_X_checks", "abstain_Z_checks", "ucb99"):
            self.assertEqual(a[k], b[k])
        self.assertLessEqual(max(a["fails_Z"], a["fails_X"]), a["fails"])
        self.assertLessEqual(a["fails"], a["fails_Z"] + a["fails_X"])
        self.assertLessEqual(a["fails"], 300)
        self.assertGreaterEqual(Fraction(a["ucb99"]), Fraction(a["fails"], 300))


@unittest.skipUnless(_HAVE, "numpy, stim and pymatching not installed")
class TestScriptEntry(unittest.TestCase):
    def test_help_reaches_argparse(self) -> None:
        with mock.patch.object(sys, "argv", ["stim_oracle_yoked", "--help"]), mock.patch("sys.stdout", io.StringIO()), \
                warnings.catch_warnings(), self.assertRaises(SystemExit) as ctx:
            warnings.simplefilter("ignore", RuntimeWarning)
            runpy.run_module("ftqc_compose.stim_oracle_yoked", run_name="__main__")
        self.assertEqual(ctx.exception.code, 0)


if __name__ == "__main__":
    unittest.main()
