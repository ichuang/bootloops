"""Tests for transversal_joint: label composition against whole circuits, exact scores, planted mistakes.

Run: python -m unittest ftqc_magic.test_transversal_joint   (needs NumPy, Stim, PyMatching)
"""

import unittest

import numpy as np

from . import transversal_delivery as td
from . import transversal_handoff as th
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


if __name__ == "__main__":
    unittest.main()
