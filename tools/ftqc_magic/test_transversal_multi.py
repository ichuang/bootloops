"""Known-answer, cross-tool and planted-fault tests for transversal_multi and the gated start.

Run: python -m unittest ftqc_magic.test_transversal_multi   (about 1 min; needs NumPy, Stim, PyMatching)
"""

import importlib.util
import random
import unittest
from collections import Counter
from dataclasses import replace
from fractions import Fraction as Fr

import numpy as np

from . import transversal_delivery as td
from . import transversal_multi as tm
from .test_support_trajectory import reorder, simulate
from .transversal_encoders import load_design, to_block_spec
from .transversal_source import SourceCircuitError, _Span, compile_source, fault_locations

PAR = td.Params(5, wait=2, latency=2)


def block28():
    return to_block_spec(load_design("28_2_3", "cover"))


needs_matching = unittest.skipUnless(all(map(importlib.util.find_spec, ("stim", "pymatching"))), "needs Stim and PyMatching")


class Checks(unittest.TestCase):
    def test_low_degree_sets_generate_the_same_group(self):
        for name, deg in (("15_1_3", 4), ("28_2_3", 3)):
            s = to_block_spec(load_design(name, "full_flagged"))
            z = tm.low_degree_checks(s)
            a, b = _Span(), _Span()
            self.assertTrue(all(a.add(x, 0) for x in z))
            self.assertEqual(len(z), sum(b.add(x, 0) for x in s.hz))
            self.assertFalse(any(a.reduce(x)[0] for x in s.hz))
            self.assertLessEqual(max(sum(x >> q & 1 for x in z) for q in range(s.n)), deg)
            replace(s, post_z=z).validate()

    def test_light_words_are_stabilizers(self):
        s = block28()
        for w in (4, 6):
            words = tm.light_z_words(s, w)
            self.assertTrue(words and all(x.bit_count() == w for x in words[:200]))
            self.assertFalse(any((x & h).bit_count() & 1 for x in words[:200] for h in s.hx + s.lx))


@needs_matching
class TwoStage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spec = block28()
        cls.old = td.DeliveryEngine(cls.spec, PAR)
        cls.new = tm.MultiEngine(cls.spec, PAR, small_d=5)

    def test_mechanisms_are_split_without_loss(self):
        e = self.new
        self.assertEqual(sorted(e.side + e.plain), sorted(e.rates))
        self.assertEqual(e.rates, self.old.rates)
        pm = sum(1 << e.n + j for j in e.post) | (1 << e.n) - 1
        self.assertFalse(any(l & pm for l in e.plain))
        self.assertTrue(all(l & pm for l in e.side))
        for dem, labs in ((e.dem1, e.side), (e.dem2, e.plain)):
            got = [i.args_copy()[0] for i in dem.flattened() if i.type == "error"]
            self.assertEqual(got, [e.rates[l] for l in labs])

    def test_scores_equal_the_one_stage_engine(self):
        e, o = self.new, self.old
        raw = td.stim_sampler(o.dem, 5).sample(3000)[0]
        raw = raw[o.survivors(raw)]
        w = e.n + e.nd
        raw[:60, w] ^= True
        raw[30:90, w + 3] ^= True
        labs = [l for l in e.side if l & (1 << e.n) - 1 and not l & sum(1 << e.n + j for j in e.rigid)]
        raw[100:100 + len(labs)] ^= e.label_rows(labs)[:len(raw) - 100]
        a, b = o.score(raw), e.score(raw, np.random.default_rng(0))
        self.assertTrue(np.array_equal(a["acc"], b["acc"]))
        m = a["acc"] > 0
        self.assertTrue(np.array_equal(a["per"][m], b["gerr"][m]))
        self.assertTrue(np.array_equal(a["err"][m], b["any"][m]))
        self.assertTrue(np.array_equal(np.minimum(a["gap"][:, :2], a["gap"][:, 2:]), b["gap"]))
        self.assertGreater(len({*b["gerr"][m].ravel()}), 2)

    def test_stage_one_rows_and_cost(self):
        """Packed rows, survivors and live cost against the bits that stage 1 itself drew."""
        e, o = self.new, self.old
        det, _, err = e.dem1.compile_sampler(seed=9).sample(4000, return_errors=True)
        rows = np.zeros((4000, e.width), dtype=bool)
        side = e.label_rows(e.side)
        for s, i in zip(*np.nonzero(err)):
            rows[s] ^= side[i]
        keep = o.survivors(rows)
        cost, packed = e.stage1(e.dem1.compile_sampler(seed=9), 4000)
        self.assertTrue(np.array_equal(cost, o.abort_cost(rows[:, e.n:e.n + e.nd])))
        self.assertTrue(np.array_equal(tm.unpack(packed, e.width), rows[keep]))
        self.assertLess(cost.min(), cost.max())

    def test_two_stage_statistics_equal_one_stage(self):
        e, o = self.new, self.old
        n = 60000
        r = o.run(n, 3)
        s1, s2 = e.samplers(4)
        cost, rows = e.stage1(s1, n)
        q = e.score(e.stage2(s2, rows))
        ga = np.minimum(r["gap"][:, :2], r["gap"][:, 2:]) >= 10
        for x, y in ((r["acc"].sum(), q["acc"].sum()), ((r["acc"][:, None] * ga).sum() / 2, (q["acc"][:, None] * (q["gap"] >= 10)).sum() / 2)):
            self.assertLess(abs(x - y), 5 * (2 * n * 0.25) ** 0.5)
            self.assertGreater(x, 0.2 * n)
        self.assertLess(abs(r["cost"].mean() - cost.mean()), 5 * r["cost"].std() * (2 / n) ** 0.5)
        plain = e.stage2(s2, np.zeros((4000, rows.shape[1]), dtype=np.uint64))
        want = sum(e.rates[l] * td._odd(l >> e.n) for l in e.plain)  # mean number of fired bits, first order
        bits = sum(e.rates[l] * l.bit_count() for l in e.plain)
        self.assertLess(abs(plain.sum(axis=1).mean() / bits - 1), 0.05)
        self.assertGreater(want, 0)

    def test_class_draws_follow_the_exact_law(self):
        e = self.new
        w = e.n + e.nd
        raw = np.zeros((4000, e.width), dtype=bool)
        raw[:2000, w] = raw[:2000, w + 1] = True  # Zbar flips of both outputs: each wrong with 1/2, independent
        raw[2000:, w + 2] = True  # Z on output 0
        r = e.score(raw, np.random.default_rng(1))
        self.assertEqual(r["gerr"][0].tolist(), [0.5, 0.5])
        self.assertEqual((r["any"][0], r["any"][-1]), (0.75, 1.0))
        f = r["wrong"][:2000].mean(axis=0)
        self.assertLess(abs(f - 0.5).max(), 0.06)
        self.assertLess(abs((r["wrong"][:2000].all(axis=1)).mean() - 0.25), 0.05)
        self.assertTrue((r["wrong"][2000:] == [True, False]).all())


@needs_matching
class Transfer(unittest.TestCase):
    def test_small_patch_evaluator_equals_the_full_one(self):
        """Random labels (block errors, soft bits, output flips) at patch distances 5 and 9."""
        s, rng = block28(), random.Random(2)
        big = td.build_delivery(s, td.Params(9, wait=1, latency=1))
        comp, tab = compile_source(big.circuit), td.fault_table(big.circuit)
        small = tm.SmallEvaluator(s, td.Params(9, wait=1, latency=1), 5)
        kinds = big.det_kind
        rigid = sum(1 << tab.n + j for j, kd in enumerate(kinds) if kd[0] == "post" and not kd[1].startswith("hx"))
        block = [l for l in set(tab.labels) if l & (1 << tab.n) - 1]
        seen = Counter()
        for _ in range(4000):
            lab = 0
            for l in rng.sample(block, rng.choice((1, 2, 3))):
                lab ^= l
            lab &= ~rigid
            lab ^= rng.getrandbits(4) << tab.n + tab.nd if rng.random() < 0.5 else 0
            for j, kd in enumerate(kinds):  # drop patch syndromes: the decoder has used them
                if kd[0] != "post":
                    lab &= ~(1 << tab.n + j)
            a = comp.evaluate_label(lab)
            b = small.comp.evaluate_label(small.label(*tm.label_part(big, tab, lab)))
            self.assertEqual(a.acceptance, b.acceptance)
            seen[a.acceptance] += 1
            if a.acceptance:
                self.assertEqual([a.class_probability(c) for c in range(4)], [b.class_probability(c) for c in range(4)])
        self.assertGreater(len(seen), 2)

    def test_block_labels_do_not_depend_on_the_patch(self):
        s, got = block28(), []
        for d in (5, 9):
            dl = td.build_delivery(s, td.Params(d, wait=1, latency=1))
            tab, c = td.fault_table(dl.circuit), Counter()
            for lab, li in zip(tab.labels, tab.loc):
                if all(dl.qubit_names[q][0] not in "psm" for q in tab.qubits[li]):
                    A, ds, e, f = tm.label_part(dl, tab, lab)
                    c[A, ds, e, f, tab.kinds[li]] += 1
            got.append(c)
        self.assertEqual(got[0], got[1])
        self.assertGreater(len(got[0]), 500)


@needs_matching
class Entangled(unittest.TestCase):
    def test_ccz_group_errors(self):
        d = load_design("64_6_4_gprw", "cover")
        s = to_block_spec(d)
        e = tm.MultiEngine(s, td.Params(7, wait=1, latency=0), d.code.groups)
        w = e.n + e.nd
        raw = np.zeros((4, e.width), dtype=bool)
        raw[1, w] = raw[2, w + 6 + 4] = raw[3, w + 1] = raw[3, w + 6 + 5] = True
        r = e.score(raw)
        self.assertEqual(r["gerr"].tolist(), [[0, 0], [0.75, 0], [0, 1], [0.75, 1]])  # X on CCZ has infidelity 3/4
        self.assertEqual((r["gap"].shape, r["any"].tolist()), ((4, 2), [0, 0.75, 1, 1]))
        noisy = e.stage2(e.samplers(3)[1], np.zeros((150, e.side_rows.shape[1]), dtype=np.uint64))
        g = e.score(noisy)["gap"]
        det = noisy[:, e.n:e.n + e.nd].astype(np.uint8)  # latency 0: the decision circuit is the full one
        det[:, [j for j, kd in enumerate(e.full.det_kind) if kd[0] != "post" and kd[4] == e.full.params.rounds]] = 0
        one = e.vis_matcher.gap(det)
        want = [[min(min(row[i], row[6 + i]) for i in grp) for grp in ((0, 1, 2), (3, 4, 5))] for row in one]
        self.assertTrue(np.allclose(g, want))
        self.assertGreater(len(np.unique(g.round(6))), 20)
        with self.assertRaises(SourceCircuitError):
            tm.MultiEngine(block28(), td.Params(3), [(0,)])

    def test_trajectories_agree_on_whole_circuits(self):
        """Second simulator, two T outputs and one CCZ: acceptance and joint class law of planted pairs."""
        for spec, ccz in ((block28(), False), (tm.cube_spec(), True)):
            c = td.build_delivery(spec, td.Params(3, merge_rounds=2, wait=1, latency=0)).circuit
            comp, (ser, move) = compile_source(c), reorder(c)
            fl = [f for l in fault_locations(c) for f in l.faults]
            rng, g, k = random.Random(4), np.random.default_rng(4), len(spec.lx)
            lab = [comp.fault_label(f) for f in fl]
            quiet = [i for i, l in enumerate(lab) if not l & comp.rigid_mask]
            hits, tried = [], 0
            while len(hits) < 6:
                tried += 1
                p = rng.sample(quiet, 2)
                r = comp.evaluate_label(lab[p[0]] ^ lab[p[1]])
                if r.acceptance == 1 and r.infidelity:
                    hits.append((p, r))
            for p, r in [((), comp.evaluate(()))] + hits:
                acc, law, _, _ = simulate(ser, [x for i in p for x in move(fl[i])], g, ccz)
                self.assertAlmostEqual(acc, 1.0, 9)
                for cl, v in law.items():
                    self.assertAlmostEqual(v, float(r.class_probability(sum(b << i for i, b in enumerate(cl)))), 9)


@needs_matching
class Gate(unittest.TestCase):
    def test_patches_wait_for_the_decision_and_idles_are_noisy(self):
        s = block28()
        dl = td.build_delivery(s, replace(PAR, gate=10))
        gate = [t for t, kd in zip(dl.det_tick, dl.det_kind) if str(kd[1]).startswith("zgate")]
        self.assertEqual(len(gate), 2 * len(s.post_z))
        self.assertGreaterEqual(dl.merge_start - max(gate), td.LATENCY_TICKS + 1)
        self.assertEqual(max(dl.live_patch[:dl.merge_start]), 0)
        self.assertGreater(min(dl.live_patch[dl.merge_start:]), 0)
        self.assertEqual(dl.stage.count("gate"), dl.merge_start - dl.t_tick - 1)
        tab = td.fault_table(dl.circuit)
        idle = Counter(t for kd, t in zip(tab.kinds, tab.ticks) if kd == "IDLE")
        for t in range(max(gate) + 1, dl.merge_start - 2):
            self.assertEqual(idle[t], dl.live_block[t])  # qubits without further use are read at once
            self.assertGreaterEqual(idle[t], 12)
        c = compile_source(td.build_delivery(s, td.Params(5, wait=1, latency=0, gate=10)).circuit)
        self.assertEqual(c.evaluate([]).infidelity, 0)
        with self.assertRaises(SourceCircuitError):
            td.build_delivery(replace(s, post_z=()), replace(PAR, gate=10))

    def test_rejection_at_the_gate_starts_no_patch(self):
        e = tm.MultiEngine(block28(), replace(PAR, gate=10), small_d=5)
        cost, _ = e.stage1(e.samplers(1)[0], 20000)
        early = ~e.started(cost)
        self.assertGreater(early.mean(), 0.05)
        self.assertLess(early.mean(), 0.6)
        self.assertLessEqual(cost[early].max(), sum(e.full.live_block[:e.full.merge_start]))
        pk = e.peak_cost()
        self.assertLess(pk["before"] + pk["after"], pk["full"])
        self.assertEqual(pk["full"], e.full.peak_qubits * e.full.ticks)
        live, m = [x + y for x, y in zip(e.full.live_block, e.full.live_patch)], e.full.merge_start
        self.assertEqual((pk["before"], pk["after"]), (max(live[:m]) * m, max(live[m:]) * (len(live) - m)))

    def test_ungated_patches_always_start(self):
        e = tm.MultiEngine(block28(), PAR, small_d=5)
        cost, _ = e.stage1(e.samplers(1)[0], 5000)
        self.assertTrue(e.started(cost).all())


@needs_matching
class LocalSeam(unittest.TestCase):
    def test_only_its_own_output_is_dropped(self):
        s = block28()
        e = tm.MultiEngine(s, PAR, small_d=5, local_seam=True)
        b = tm.MultiEngine(s, PAR, small_d=5)
        col = {e.full.det_kind[j][1]: e.n + j for j in e.post}
        raw = np.zeros((3, e.width), dtype=bool)
        raw[1, col["m1_0_1"]] = True
        raw[2, col["hx0"]] = True
        r = e.score(raw)
        self.assertEqual(r["acc"].tolist(), [1, 1, 0])
        self.assertEqual((r["gap"][1] >= 0).tolist(), [True, False])
        self.assertEqual(set(b.rigid) - set(e.rigid), set(e.local))
        n = 20000
        (ce, re), (cb, rb) = (x.stage1(x.samplers(1)[0], n) for x in (e, b))
        self.assertGreater(len(re), 1.05 * len(rb))
        self.assertGreater(ce.mean(), cb.mean())

    def test_rejection_rates_add_up(self):
        e = tm.MultiEngine(block28(), PAR, small_d=5)
        pm = sum(1 << e.n + j for j in e.post)
        got = tm.side_rejection(e)
        self.assertAlmostEqual(sum(got.values()), sum(q for l, q in e.rates.items() if l & pm), 12)
        self.assertEqual(set(got), {"z", "m", "hx"})


@needs_matching
class Planted(unittest.TestCase):
    def test_wrong_T_is_refused(self):
        s = block28()
        for q in (0, s.reps[0].bit_length() - 1):
            with self.assertRaises(SourceCircuitError):
                tm.MultiEngine(replace(s, tdg=s.tdg ^ 1 << q), PAR, small_d=5)

    def test_dropped_patch_disc_is_refused(self):
        """A block X check without its patch discs is random, and the compiler says so."""
        dl = td.build_delivery(block28(), td.Params(3, wait=1, latency=0))
        c = dl.circuit
        j = next(j for j, kd in enumerate(dl.det_kind) if str(kd[1]).startswith("hx") and
                 len(c.detectors[j].records) > dl.spec.hx[int(kd[1][2:])].bit_count())
        n = dl.spec.hx[int(dl.det_kind[j][1][2:])].bit_count()
        d = c.detectors[j]
        bad = replace(c, detectors=c.detectors[:j] + (replace(d, records=d.records[:n]),) + c.detectors[j + 1:])
        with self.assertRaises(SourceCircuitError):
            compile_source(bad)
        compile_source(c)


if __name__ == "__main__":
    unittest.main()
