"""Tests for transversal_joint: label composition against whole circuits, exact scores, planted mistakes.

Run: python -m unittest ftqc_magic.test_transversal_joint   (needs NumPy, Stim, PyMatching)
"""

import unittest
from dataclasses import replace
from unittest import mock

import numpy as np

from . import transversal_delivery as td
from . import transversal_handoff as th
from . import transversal_joint as tj
from .test_transversal_delivery import needs_matching
from .transversal_joint import SourcePort, port_columns, realize
from .transversal_source import SourceCircuitError, compile_source

RM = td.rm15_spec(pre_z=False)
PAR = td.Params(3, wait=1, latency=2)


@needs_matching
class Composition(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.port = SourcePort(RM, PAR)

    def whole(self, onward):
        """(whole circuit, its fault labels, joint columns of the port in the whole circuit's own detector list)"""
        dl, cut = th.build_handoff(RM, PAR, onward)
        P, where = self.port, {kd: j for j, kd in enumerate(dl.det_kind)}
        first = lambda t, a, b: where.get((t, 0, a, b, P.R), where.get((t, 0, "seam", b, P.R)))            # noqa: E731
        cols = port_columns(P, first, 10_000)
        cols.update({j: where[P.kinds[j]] for j in P.visible})
        return dl, cut, td.fault_table(dl.circuit), cols

    def test_source_labels_equal_those_of_the_whole_circuit(self):
        P, n = self.port, self.port.n
        mine = {}
        tab = P.eng.tab
        for x, li in enumerate(tab.loc):
            mine[tab.ticks[li], tab.kinds[li], tab.qubits[li], tab.paulis[x]] = tab.labels[x]
        for on in (th.Onward("memory", 2, 0), th.Onward("merge", 2, 3)):
            dl, cut, full, cols = self.whole(on)
            nd, post = len(dl.det_kind), {kd: j for j, kd in enumerate(dl.det_kind) if kd[0] == "post"}
            to = {**{j: post[P.kinds[j]] for j in P.eng.post}, **cols}
            seen = 0
            for x, li in enumerate(full.loc):
                key = (full.ticks[li], full.kinds[li], full.qubits[li], full.paulis[x])
                if full.ticks[li] >= cut:
                    continue
                lab = mine[key]
                want = lab & (1 << n) - 1
                for j in range(P.nd):
                    if lab >> (n + j) & 1:
                        want ^= 1 << (n + to[j])
                want |= (lab >> (n + P.nd)) << (n + nd)
                self.assertEqual(want, full.labels[x], (on.kind, key))
                seen += 1
            self.assertEqual(seen, len(mine))

    def test_dropping_the_closing_round_is_seen(self):
        _, cut, full, cols = self.whole(th.Onward("memory", 2, 0))
        closing = sum(1 << (self.port.n + cols[j]) for j in self.port.closing)
        self.assertTrue(any(l & closing for l, li in zip(full.labels, full.loc) if full.ticks[li] < cut))

    def test_refused(self):
        for spec, par, word in ((replace(RM, lx=RM.lx * 2), PAR, "one output only"), (RM, replace(PAR, latency=0), "latency")):
            with self.assertRaisesRegex(SourceCircuitError, word):
                SourcePort(spec, par)

    def test_columns_and_detectors(self):
        """Visible detectors get new columns in order; a closing one lands on the comparison of its own check."""
        P = self.port
        asked = []
        cols = port_columns(P, lambda t, a, b: asked.append((t, a, b)) or 500 + len(asked), 100)
        self.assertEqual([cols[j] for j in P.visible], list(range(100, 100 + len(P.visible))))
        self.assertEqual(asked, [(P.kinds[j][0], P.kinds[j][2], P.kinds[j][3]) for j in P.closing])
        self.assertEqual({P.kinds[j][4] for j in P.closing}, {P.R})
        self.assertEqual({P.kinds[j][4] for j in P.visible}, set(range(P.R)))
        self.assertEqual(len(P.visible) + len(P.closing) + len(P.eng.post), P.nd)
        self.assertEqual(P.stage1_ends, max(P.eng.full.det_tick[j] for j in P.eng.post))
        self.assertLess(min(P.eng.full.det_tick[j] for j in P.eng.post), P.stage1_ends)
        rows = np.random.default_rng(1).random((5, P.eng.width)) < 0.3
        out = P.detectors(rows, cols, 700)
        for j, c in cols.items():
            self.assertTrue(np.array_equal(out[:, c], rows[:, P.n + j]))
        self.assertEqual(out.sum(), sum(rows[:, P.n + j].sum() for j in cols))

    def test_columns_must_be_distinct(self):
        with self.assertRaises(SourceCircuitError):
            port_columns(self.port, lambda t, a, b: 0, 100)


@needs_matching
class Scores(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.port = SourcePort(RM, PAR)
        cls.comp = compile_source(cls.port.eng.full.circuit)

    def test_plain_rows(self):
        P = self.port
        row = np.zeros(P.eng.width, bool)
        self.assertEqual([P.residual(row, e, f) for e, f in ((0, 0), (0, 1), (1, 0), (1, 1))], [0.0, 1.0, 0.5, 0.5])
        self.assertEqual(P.acceptance(row[None]).tolist(), [1.0])

    def test_coherent_rows_equal_the_evaluator_on_the_source_circuit(self):
        P, n = self.port, self.port.n
        labs = [l for l in set(P.eng.tab.labels) if l & (1 << n) - 1]
        rows = P.eng.label_rows(labs)
        ok = P.eng.survivors(rows)
        rows, labs = rows[ok], [labs[i] for i in ok]
        acc = P.acceptance(rows)
        self.assertTrue(((acc == 0) | (acc == 0.5) | (acc == 1) | (acc == 0.25)).all() and 0 < (acc > 0).sum())
        for i in np.flatnonzero(acc > 0)[:200]:
            r = self.comp.evaluate_label(labs[i])
            e, f = (bool(v[i]) for v in P.flips(rows))
            self.assertEqual((acc[i], P.residual(rows[i], e, f)), (float(r.acceptance), float(r.infidelity)))

    def test_soft_detectors_reject(self):
        P = self.port
        rows = np.zeros((2, P.eng.width), bool)
        rows[1, P.n + min(P.eng.soft)] = True
        self.assertEqual(P.acceptance(rows).tolist(), [1.0, 0.0])

    def test_label_that_is_never_accepted_is_refused(self):
        P, n = self.port, self.port.n
        rows = P.eng.label_rows([l for l in set(P.eng.tab.labels) if l & (1 << n) - 1])
        rows = rows[P.acceptance(rows) == 0]
        self.assertGreater(len(rows), 0)
        with self.assertRaisesRegex(SourceCircuitError, "never accepted"):
            P.residual(rows[0], 0, 0)

    def test_sampling_step_by_step(self):
        """The batch is the draw with the block rule, the acceptance weight and the threshold applied in turn."""
        P, m, seed = SourcePort(RM, PAR, 8e-3), 120000, 5             # noisy enough to have many weights between 0 and 1
        e, n, nd = P.eng, P.n, P.nd
        raw = td.stim_sampler(e.dem, seed).sample(m)[0]
        rows = raw[e.survivors(raw)]
        w = P.acceptance(rows)
        self.assertTrue(((w > 0) & (w < 1)).sum() > 20)
        b = P.sample(m, seed)
        self.assertEqual((b.attempts, b.cost), (m, int(e.abort_cost(raw[:, n:n + nd]).sum())))
        self.assertEqual((b.kept, len(b.rows), len(b.gap)), (b.block_kept,) * 3)
        sure, drawn = {r.tobytes() for r in rows[w == 1]}, {r.tobytes() for r in b.rows}
        self.assertTrue(sure <= drawn and not {r.tobytes() for r in rows[w == 0]} & drawn)
        part = rows[(w > 0) & (w < 1)]
        kept = len(b.rows) - int((w == 1).sum())
        self.assertLess(abs(kept - w[(w > 0) & (w < 1)].sum()), 4 * len(part) ** 0.5 / 2)
        gap = e.score(b.rows)["gap"].min(axis=1)
        self.assertTrue(np.array_equal(b.gap, gap))
        cut = float(np.quantile(gap, 0.4))                             # a value that occurs: the threshold keeps equality
        c = P.sample(m, seed, cut)
        self.assertEqual((c.block_kept, c.kept, len(c.rows)), (b.block_kept, int((gap >= cut).sum()), int((gap >= cut).sum())))
        self.assertTrue(np.array_equal(c.rows, b.rows[gap >= cut]) and np.array_equal(c.gap, gap[gap >= cut]))

    def test_acceptance_is_drawn_afresh_for_each_seed(self):
        """Numbered rows with acceptance 1/2: which ones are kept depends on the seed, and on nothing else."""
        P, m = self.port, 400
        raw = np.zeros((m, P.eng.width), bool)
        raw[:, :9] = np.arange(m)[:, None] >> np.arange(9) & 1
        fake = mock.Mock()
        fake.sample.side_effect = lambda shots: (raw,)
        with mock.patch.object(tj, "stim_sampler", return_value=fake), mock.patch.object(P, "acceptance", lambda rows: np.full(len(rows), 0.5)):
            kept = [(P.sample(m, s).rows[:, :9] @ (1 << np.arange(9))).tolist() for s in (1, 1, 2, 3)]
        self.assertEqual(kept[0], kept[1])
        for a, b in ((0, 2), (0, 3), (2, 3)):
            self.assertTrue(60 < len(set(kept[a]) & set(kept[b])) < 140)

    def test_realize_uses_the_flips_of_the_whole_route(self):
        P = self.port
        b = P.sample(20000, 8)
        rng = np.random.default_rng(2)
        e, f = rng.random((2, len(b.rows))) < 0.5
        half, full = realize(P, b.rows, e, f)
        for i in range(len(b.rows)):
            q = P.residual(b.rows[i], bool(e[i]), bool(f[i]))
            self.assertEqual((bool(half[i]), bool(full[i])), (q == 0.5, q == 1.0))

    def test_handing_over_the_class_only_is_wrong(self):
        """S2's witness: X on a logical Z before and after T, then a logical X, leaves the ideal state; the flips alone say it is wrong."""
        P = self.port
        row = np.zeros(P.eng.width, bool)
        row[[0, 1, 2]] = True
        self.assertEqual([P.residual(row, e, f) for e, f in ((1, 0), (1, 1), (0, 0))], [0.0, 1.0, 0.5])
        bare = np.zeros(P.eng.width, bool)
        self.assertEqual([P.residual(bare, e, f) for e, f in ((1, 0), (1, 1), (0, 0))], [0.5, 0.5, 0.0])
        self.assertEqual([x.tolist() for x in realize(P, np.array([row, row, bare]), [1, 1, 1], [0, 1, 0])], [[False, False, True], [False, True, False]])

    def test_sampling_reproduces_the_engine(self):
        P = self.port
        b, r = P.sample(40000, 11), P.eng.run(40000, 11)
        self.assertLess(abs(b.block_kept - r["acc"].sum()), 5)
        self.assertEqual(b.cost, int(r["cost"].sum()))
        self.assertGreater(b.kept, P.sample(40000, 11, 6.0).kept)
        e, f = P.flips(b.rows)
        z, ph = realize(P, b.rows, e, f)
        self.assertFalse((z & ph).any())
        plain = ~b.rows[:, :P.n].any(axis=1)
        self.assertTrue((z == e)[plain].all() and not plain.all())

    def test_the_decoder_model_leaves_out_rejected_and_coherent_faults(self):
        P = self.port
        cols = {j: j for j in P.visible + P.closing}
        m = P.mechanisms(cols, 0, 1)
        self.assertTrue(m and all(set(d) <= set(cols) for _, d, _ in m))
        self.assertLess(len(m), len(P.eng.rates))
        self.assertTrue(all(not o for _, _, o in P.mechanisms(cols, None, None)))
        # against the fault table: every mechanism without a T part and without a post-selected detector, bit by bit
        n, nd = P.n, P.nd
        post = {n + j for j in P.eng.post}
        cols = {j: 1000 - j for j in cols}
        want = {}
        for lab, q in P.eng.rates.items():
            on = {b for b in range(lab.bit_length()) if lab >> b & 1}
            if min(on) >= n and not on & post:
                want[tuple(sorted(1000 - (b - n) for b in on if b < n + nd)), (n + nd in on) * 4 + (n + nd + 1 in on) * 2] = q
        self.assertEqual({(d, o): q for q, d, o in P.mechanisms(cols, 2, 1)}, want)
        self.assertEqual({o for _, o in want}, {0, 2, 4, 6})
        with mock.patch.object(P.eng, "rates", {1 << (n + nd): 0.1, 1 << (n + min(P.eng.post)): 0.2}):    # a flip that no detector sees is reported
            self.assertEqual((P.mechanisms(cols, 2, 1), P.mechanisms(cols, None, 1)), ([(0.1, (), 4)], []))


if __name__ == "__main__":
    unittest.main()
