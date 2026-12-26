"""Tests of merge_gap: exact small cases, a stim surface-code memory, and planted defects."""
from __future__ import annotations

import itertools
import shutil
import unittest

import numpy as np

try:
    import pymatching
    import stim
except ImportError:
    pymatching = stim = None

from ftqc_magic.merge_gap import MergeDecoder, mechanisms_of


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

    def test_odd_loop_goes_to_relay(self):
        d = MergeDecoder(TOY + [(0.001, (0, 1), 1)], range(5), range(4))
        self.assertEqual(d.odd_loops, 1)
        v = d.det.index((0, 1)) if int(d.obs[d.det.index((0, 1))]) else d.det.index((0, 1)) + 1
        self.assertFalse(d.free[v])

    def test_window_hides_detectors(self):
        d = MergeDecoder(TOY, range(5), range(4), window=[0, 1, 2, 3])
        self.assertEqual(d.nc, 4)
        a = np.array([[1, 0, 0, 0, 0], [1, 0, 0, 0, 1]], dtype=bool)
        _, g = d.decode(a)
        self.assertEqual(g[0], g[1])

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
