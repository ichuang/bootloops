"""Tests of merge_gap: exact small cases, a stim surface-code memory, and planted defects."""
from __future__ import annotations

import itertools
import pickle
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

try:
    import pymatching
    import stim
except ImportError:
    pymatching = stim = None

from ftqc_magic.merge_gap import MergeDecoder, mechanisms_of, relay_binary


def exact(dec: MergeDecoder, s: np.ndarray, proposals: list) -> list:
    """Least cost in each class over every correction that agrees with some proposal outside the seam graph, by enumeration."""
    best = [np.inf, np.inf]
    cols = [sum(1 << d for d in x) for x in dec.det]
    want = sum(1 << i for i, b in enumerate(s) if b)
    outside = {tuple(v for v in e if not dec.free[v]) for _, _, e in proposals}
    inside = [v for v in range(dec.nv) if dec.free[v]]
    for out in outside:
        for r in range(len(inside) + 1):
            for e in itertools.combinations(inside, r):
                m = o = 0
                for v in e + out:
                    m ^= cols[v]
                    o ^= int(dec.obs[v]) & 1
                if m == want:
                    best[o] = min(best[o], sum(dec.llr[v] for v in e + out))
    return best


def reference_relay(dec: MergeDecoder, fired: set, legs: int, stop: int) -> tuple:
    """The message passing of merge_relay.cpp written again from its description, in single precision: (legs run, corrections)."""
    f4, M64 = np.float32, (1 << 64) - 1

    def mix(x):
        x = (x + 0x9E3779B97F4A7C15) & M64
        x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M64
        x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & M64
        return x ^ (x >> 31)

    if not fired:
        return 0, [(0, 1, [])]
    H = np.zeros((dec.nc, dec.nv), dtype=bool)
    for v, s in enumerate(dec.det):
        H[list(s), v] = True
    llr = dec.llr.astype(f4)
    want = np.array([c in fired for c in range(dec.nc)])
    prev, found, valid, r = llr.copy(), {}, 0, 0
    while r < legs and valid < stop:
        if r == 0:
            g = np.full(dec.nv, f4(0.10))
        else:
            word = 0x517CC1B727220A95 ^ (r * 0x9E3779B97F4A7C15 & M64)
            g = np.array([f4(-0.14) + (f4(0.76) - f4(-0.14)) * f4((mix(word ^ (v + 1)) >> 11) / 2 ** 53) for v in range(dec.nv)], dtype=f4)
        msg, prior, post = np.zeros(H.shape, dtype=f4), np.zeros(dec.nv, dtype=f4), np.zeros(dec.nv, dtype=f4)
        for _ in range(80 if r == 0 else 60):
            lam = (f4(1) - g) * llr + g * prev
            post, prior = post + (lam - prior), lam
            for c in range(dec.nc):
                vs = np.flatnonzero(H[c])
                inc = post[vs] - msg[c, vs]
                for i, v in enumerate(vs):
                    rest = np.delete(inc, i)
                    size = min(np.abs(rest).min(), f4(1000)) if len(rest) else f4(1000)
                    new = f4(size * (-1) ** (int(want[c]) + int((rest < 0).sum())))
                    post[v] = post[v] + (new - msg[c, v])
                    msg[c, v] = new
            prev = post.copy()
            on = post < 0
            if np.array_equal(H[:, on].sum(axis=1) % 2 == 1, want):
                e = [int(v) for v in np.flatnonzero(on)]
                key, cost = tuple(v for v in e if not dec.free[v]), float(sum(float(llr[v]) for v in e))
                leg, times, low, best = found.get(key, (r, 0, np.inf, None))
                found[key] = (leg, times + 1, min(low, cost), e if cost < low else best)
                valid += 1
                break
        r += 1
    return r, [(found[k][0], found[k][1], found[k][3]) for k in sorted(found)]


# a chain of four seam checks 0..3 with one block check 4: faults on 4 also touch the seam
TOY = [(0.01, (0,), 1), (0.02, (0, 1), 0), (0.01, (1, 2), 0), (0.03, (2, 3), 0), (0.01, (3,), 0), (0.004, (1, 4), 0), (0.003, (2, 4), 1), (0.005, (4,), 0)]


@unittest.skipIf(pymatching is None or not (shutil.which("g++") or shutil.which("clang++")), "needs stim, pymatching and a C++ compiler")
class MergeGap(unittest.TestCase):
    def test_toy_equals_enumeration(self):
        d = MergeDecoder(TOY, range(5), range(4))
        S = np.array(list(itertools.product([0, 1], repeat=5)), dtype=bool)
        sols = d.relay(S, 400, 400)
        cost, _, _ = d.classes(S, sols)
        for s, c, (_, prop) in zip(S, cost, sols):
            self.assertTrue(prop)
            for x, y in zip(c, exact(d, s, prop)):
                self.assertAlmostEqual(x, y, places=3)

    def test_random_cases_equal_enumeration(self):
        """Random seam graphs with parallel edges and odd loops, block checks attached, two observables."""
        loops = differ = 0
        for seed in range(12):
            rng = np.random.default_rng(seed)
            mech = [(float(rng.uniform(0.002, 0.2)), (i,), int(rng.integers(4))) for i in (0, 3) for _ in range(2)] + [(0.01, (0,), 0), (0.02, (0,), 1)]
            mech += [(float(rng.uniform(0.002, 0.2)), (i, j), int(rng.integers(4))) for i, j in ((0, 1), (1, 2), (2, 3), (0, 3), (1, 3)) for _ in range(2)]
            mech += [(float(rng.uniform(0.002, 0.05)), (i, 4 + i % 2), int(rng.integers(4))) for i in range(4)] + [(0.01, (4, 5), 1), (0.02, (4,), 0), (0.01, (5,), 2)]
            d = MergeDecoder(mech, range(6), range(4), dedupe=False)
            for v in range(d.nv):                                      # what matching may use: seam checks only, at most two
                self.assertTrue(not d.free[v] or (len(d.det[v]) <= 2 and max(d.det[v]) < 4))
            self.assertEqual(sum(len(s) <= 2 and max(s) < 4 for s in d.det) - int(d.free.sum()), d.odd_loops)
            loops += d.odd_loops
            S = np.array([[b >> i & 1 for i in range(6)] for b in range(0, 64, 5)], dtype=bool)
            sols = d.relay(S, 60, 12)
            cost, first, raw = d.classes(S, sols)
            for i, (s, (_, prop)) in enumerate(zip(S, sols)):
                np.testing.assert_allclose(cost[i], exact(d, s, prop), atol=2e-3)
                seen = [[sum(d.llr[v] for v in e) for _, _, e in prop if sum(int(d.obs[v]) & 1 for v in e) % 2 == k] for k in (0, 1)]
                np.testing.assert_allclose(raw[i], [min(x, default=np.inf) for x in seen])
                early = min(prop)[2] if prop else []
                mask = 0
                for v in early:
                    mask ^= int(d.obs[v])
                self.assertEqual(first[i], mask & 1 if prop else -1)
                want = (mask & ~1) | (int(cost[i][1] < cost[i][0]) if np.isfinite(cost[i]).any() else mask & 1)
                self.assertEqual(int(d.predict(cost[i:i + 1], sols[i:i + 1])[0]), want)
                differ += len(prop) > 1 and max(prop)[2] != early
        self.assertGreater(loops, 5)
        self.assertGreater(differ, 20)

    def test_relay_equals_a_second_implementation(self):
        rng = np.random.default_rng(3)
        mixed = [(float(rng.uniform(0.002, 0.05)), tuple(sorted(int(x) for x in rng.choice(8, int(rng.integers(1, 5)), replace=False))), int(rng.integers(4)))
                 for _ in range(24)]
        # noisy loops: the same block part is found again with a cheaper seam part
        loops = [(float(rng.uniform(0.01, 0.3)), (i,), int(i == 0)) for i in (0, 3)] + [(0.02, (1, 4), 0), (0.03, (2, 4), 1)] + [
            (float(rng.uniform(0.01, 0.3)), e, 0) for e in itertools.combinations(range(4), 2)]
        for mech, k, step in ((TOY, 5, 1), (mixed, 8, 7), (loops, 5, 1)):
            d = MergeDecoder(mech, range(k), range(4), dedupe=False)
            S = np.array([[b >> i & 1 for i in range(k)] for b in range(0, 1 << k, step)], dtype=bool)
            for s, got in zip(S, d.relay(S, 12, 6)):
                self.assertEqual(got, reference_relay(d, set(np.flatnonzero(s).tolist()), 12, 6))
                for _, _, e in got[1]:
                    self.assertTrue(np.array_equal(np.bincount([c for v in e for c in d.det[v]], minlength=k) % 2 == 1, s))

    def test_relay_refuses_a_short_matrix(self):
        with tempfile.TemporaryDirectory() as t:
            (Path(t) / "m").write_text("2 2\n3.0 1 1 0\n")
            r = subprocess.run([str(relay_binary()), str(Path(t) / "m"), "5", "1"], input="0\n", text=True, capture_output=True)
        self.assertEqual((r.returncode, r.stdout), (2, ""))

    def test_shots_without_an_answer(self):
        s = np.array([[1, 0, 0, 0, 0]], dtype=bool)
        d = MergeDecoder(TOY, range(5), range(4))
        pred, gap = d.decode(s, legs=0)                                 # no leg, so no correction
        self.assertEqual((pred.tolist(), gap.tolist()), ([0], [-1.0]))
        one = MergeDecoder([(p, x, 0) for p, x, _ in TOY], range(5), range(4))
        self.assertFalse(one.closed_class)
        self.assertEqual(one.decode(s)[1].tolist(), [-1.0])

    def test_gap_is_the_cost_difference_and_survives_pickling(self):
        d = MergeDecoder(TOY, range(5), range(4))
        S = np.array(list(itertools.product([0, 1], repeat=5)), dtype=bool)
        pred, gap = d.decode(S)
        cost = d.classes(S, d.relay(S, 1200, 1))[0]
        np.testing.assert_allclose(gap, np.abs(cost[:, 0] - cost[:, 1]))
        self.assertTrue((gap > 0).all() and 0 < pred.sum() < len(pred))
        again = pickle.loads(pickle.dumps(d)).decode(S)
        self.assertTrue(np.array_equal(again[0], pred) and np.array_equal(again[1], gap))

    def test_a_correction_that_misses_the_block_is_refused(self):
        d = MergeDecoder(TOY, range(5), range(4))
        with self.assertRaises(AssertionError):
            d.classes(np.array([[0, 0, 0, 0, 1]], dtype=bool), [(1, [(0, 1, [])])])

    def test_error_model(self):
        c = stim.Circuit("R 0 1\nX_ERROR(0.1) 0\nX_ERROR(0.2) 1\nM 0 1\nDETECTOR rec[-2]\nDETECTOR rec[-1]\n"
                         "OBSERVABLE_INCLUDE(0) rec[-2]\nOBSERVABLE_INCLUDE(2) rec[-2]\nOBSERVABLE_INCLUDE(1) rec[-1]")
        self.assertEqual(sorted((round(p, 12), d, o) for p, d, o in mechanisms_of(c)), [(0.1, (0,), 5), (0.2, (1,), 2)])
        d = MergeDecoder([(0.1, (0,), 1), (0.2, (0,), 1), (0.3, (0,), 3), (0.1, (0, 1), 0)], range(2), range(2))
        got = {(s, int(o)): p for s, o, p in zip(d.det, d.obs, d.p)}
        self.assertEqual(set(got), {((0,), 1), ((0,), 3), ((0, 1), 0)})
        self.assertAlmostEqual(got[(0,), 1], 0.26)
        self.assertAlmostEqual(float(d.llr[d.det.index((0, 1))]), float(np.log(9)))

    def test_surface_memory_equals_pymatching(self):
        c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=3, after_clifford_depolarization=0.004,
                                   before_measure_flip_probability=0.004, after_reset_flip_probability=0.004)
        ref = pymatching.Matching(c.detector_error_model(decompose_errors=True))
        at = c.get_detector_coordinates()
        place = {tuple(x[:2]) for x in at.values() if x[2] == 0}          # round-1 detectors of a Z memory are the Z checks
        keep = [i for i, x in at.items() if tuple(x[:2]) in place]
        det, obs = c.compile_detector_sampler(seed=5).sample(3000, separate_observables=True)
        mech = mechanisms_of(c)
        d = MergeDecoder(mech, keep, keep)
        self.assertEqual(d.odd_loops, 0)
        pred, gap = d.decode(det)
        self.assertLess(abs(int((pred != obs[:, 0]).sum()) - int((ref.decode_batch(det)[:, 0] != obs[:, 0]).sum())), 12)
        hi = gap >= np.quantile(gap, 0.3)
        self.assertLessEqual(int((pred != obs[:, 0])[hi].sum()), 1)

    def test_repeated_detector_removed(self):
        m = [(p, tuple(s) + ((5,) if 1 in s else ()), o) for p, s, o in TOY]
        d = MergeDecoder(m, range(6), [0, 1, 2, 3, 5])
        self.assertEqual((d.duplicates, d.nc), (1, 5))
        self.assertEqual(MergeDecoder(m, range(6), [0, 1, 2, 3, 5], dedupe=False).nc, 6)
        # the repeated detector comes first in the list, so that every later column moves
        m = [(p, tuple(x + 1 for x in s) + ((0,) if 1 in s else ()), o) for p, s, o in TOY]
        a, b = MergeDecoder(m, range(6), range(5)), MergeDecoder(TOY, range(5), range(4))
        self.assertEqual((a.cols.tolist(), a.kinds, a.duplicates), ([0, 1, 3, 4, 5], [True] * 4 + [False], 1))
        back = lambda d, m: sorted((sorted(m[int(d.cols[c])] for c in s), int(o), p) for s, o, p in zip(d.det, d.obs, d.p))        # noqa: E731
        self.assertEqual(back(a, {0: 1, 1: 0, 3: 2, 4: 3, 5: 4}), back(b, dict(enumerate(range(5)))))

    def test_odd_loop_goes_to_relay(self):
        d = MergeDecoder(TOY + [(0.001, (0, 1), 1)], range(5), range(4))
        self.assertEqual(d.odd_loops, 1)
        v = d.det.index((0, 1)) if int(d.obs[d.det.index((0, 1))]) else d.det.index((0, 1)) + 1
        self.assertFalse(d.free[v])

    def test_the_least_likely_edge_of_an_odd_loop_is_handed_back(self):
        prob = lambda llr: float(1 / (1 + np.exp(llr)))                 # noqa: E731
        for heavy in ((0, 1), (1, 2), (0, 2)):                          # weights 3, 3, 5: the tree is not the one of shortest paths
            loop = [(prob(5 if e == heavy else 3), e, int(e == (0, 1))) for e in ((0, 1), (1, 2), (0, 2))]
            d = MergeDecoder(loop + [(0.01, (0,), 0), (0.01, (3,), 0)], range(4), range(4), dedupe=False)
            self.assertEqual([d.det[v] for v in np.flatnonzero(~d.free)], [heavy])
            self.assertEqual((d.odd_loops, d.n_comp), (1, 2))

    def test_window_hides_detectors(self):
        d = MergeDecoder(TOY, range(5), range(4), window=[0, 1, 2, 3])
        self.assertEqual(d.nc, 4)
        a = np.array([[1, 0, 0, 0, 0], [1, 0, 0, 0, 1]], dtype=bool)
        _, g = d.decode(a)
        self.assertEqual(g[0], g[1])
        d = MergeDecoder(TOY, range(5), range(4), window=[1, 2, 3, 4])   # the block check keeps its kind when columns move
        self.assertEqual((d.cols.tolist(), d.kinds), ([1, 2, 3, 4], [True, True, True, False]))

    def test_planted_wrong_observable_is_seen(self):
        S = np.array([[1, 0, 0, 0, 0]], dtype=bool)
        good, _ = MergeDecoder(TOY, range(5), range(4)).decode(S)
        bad, _ = MergeDecoder([(p, s, o ^ (s == (0,))) for p, s, o in TOY[:5]] + TOY[5:], range(5), range(4)).decode(S)
        self.assertEqual((int(good[0]), int(bad[0])), (1, 0))

    def test_outside_observable_refused(self):
        with self.assertRaises(ValueError):
            MergeDecoder(TOY + [(0.1, (9,), 1)], range(5), range(4))


if __name__ == "__main__":
    unittest.main()
