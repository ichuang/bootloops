"""Tests for transversal_handoff: known answers, a sparse state-vector oracle, Stim's error model, planted faults.

Run: python -m unittest ftqc_magic.test_transversal_handoff   (needs NumPy; Stim and PyMatching for the engine)
"""

import random
import unittest
from collections import Counter
from dataclasses import replace
from fractions import Fraction as Fr

import numpy as np

from . import transversal_delivery as td
from . import transversal_handoff as th
from .rings import QSqrt2
from .test_support_trajectory import reorder, simulate
from .test_transversal_delivery import needs_matching, standin_rates, stim_rates
from .transversal_source import SourceCircuitError, compile_source, fault_locations

HALF = QSqrt2(Fr(0), Fr(1, 2))
RM = td.rm15_spec(pre_z=False)
STAGES = (th.Onward("memory", 2, 6), th.Onward("merge", 2, 6), th.Onward("merge", 1, 0))


def silent(dl):
    """Accepted single faults with an error and no patch syndrome."""
    comp, tab = compile_source(dl.circuit), td.fault_table(dl.circuit)
    patch = sum(1 << tab.n + j for j, kd in enumerate(dl.det_kind) if kd[0] != "post")
    res = [comp.evaluate_label(l) for l in set(tab.labels) if l and not l & patch]
    return sum(bool(r.acceptance and r.infidelity) for r in res)


class Circuits(unittest.TestCase):
    def test_output_is_the_T_state_and_no_silent_single_fault(self):
        for on in STAGES:
            for d in (3, 5):
                dl, cut = th.build_handoff(RM, td.Params(d, wait=1, latency=2), on)
                c = compile_source(dl.circuit)
                self.assertEqual((c.logical_expectation(1, 0), c.logical_expectation(1, 1)), (HALF, HALF))
                self.assertEqual((c.evaluate([]).infidelity, c.ideal_acceptance), (0, 1))
                # one onward merge round reads each seam check once, so its flip is invisible
                (self.assertEqual if on.rounds > 1 else self.assertLess)(0, silent(dl))

    def test_the_source_part_is_the_delivery_circuit(self):
        par = td.Params(5, wait=2, latency=2)
        base = td.build_delivery(RM, par)
        for on in STAGES:
            dl, cut = th.build_handoff(RM, par, on)
            self.assertEqual(cut, base.ticks)
            self.assertEqual(dl.circuit.ticks[:cut], base.circuit.ticks[:cut])
            self.assertEqual((dl.live_block[:cut], dl.live_patch[:cut]), (base.live_block, base.live_patch))
            self.assertEqual(dl.ticks, cut + on.rounds * (6 + on.pad) + (on.kind == "merge"))
            self.assertEqual([t.noisy for t in dl.circuit.ticks], [True] * dl.ticks + [False] * 6)
            self.assertTrue(len(dl.stage) == len(dl.live_patch) == dl.ticks)
            for t in range(cut, cut + on.rounds * (6 + on.pad)):           # six ticks of the round, then the padding
                self.assertEqual(bool(dl.circuit.ticks[t].ops), (t - cut) % (6 + on.pad) < 6)

    def test_noise_locations_match_the_charged_qubits(self):
        for on in STAGES:
            dl, cut = th.build_handoff(RM, td.Params(3, wait=1, latency=1), on)
            tab, per = td.fault_table(dl.circuit), Counter()
            for li, (t, qs) in enumerate(zip(tab.ticks, tab.qubits)):
                per[t] += sum(dl.qubit_names[q][0] not in ("rp", "rs") for q in qs)
            self.assertEqual([per[t] for t in range(dl.ticks)], [a + b for a, b in zip(dl.live_block, dl.live_patch)])
            self.assertEqual(sum(dl.live_block[cut:]), 0)
            self.assertEqual(set(dl.stage[cut:]), {"onward"})
            self.assertNotIn("onward", dl.stage[:cut])

    def test_a_detector_is_known_at_its_last_record(self):
        for on in STAGES:
            dl, _ = th.build_handoff(RM, td.Params(3, wait=1, latency=1), on)
            when = [(t, tick.noisy) for t, tick in enumerate(dl.circuit.ticks) for o in tick.ops if o[0] in ("M", "MX")]
            end = max(t for t, noisy in when if noisy)                  # the ideal round counts as the last noisy readout
            when = [t if noisy else end for t, noisy in when]
            self.assertEqual(dl.det_tick, [max(when[r] for r in d.records) for d in dl.circuit.detectors])

    def test_hook_errors_lie_across_the_logical_operators(self):
        """The last two contacts of an X check share a row and those of a Z check a column, in both patches."""
        d = 5
        dl, cut = th.build_handoff(RM, td.Params(d, wait=1, latency=2), th.Onward("merge", 1, 0))
        row = lambda key: d - 1 - key[2] // d if key[0] == "p" else d + key[1] // d
        contacts = {}
        for t in range(cut, cut + 6):
            for o in dl.circuit.ticks[t].ops:
                if o[0] == "CX":
                    a, b = dl.qubit_names[o[1]], dl.qubit_names[o[2]]
                    typ, anc, dat = ("X", a, b) if a[0] in ("s", "seam", "rs") else ("Z", b, a)
                    contacts.setdefault((typ, anc), []).append((row(dat), dat[-1] % d))
        full = [(typ, c) for (typ, _), c in contacts.items() if len(c) == 4]
        self.assertEqual(len(full), (2 * d - 1) * (d - 1))
        for typ, c in full:
            axis = 0 if typ == "X" else 1
            self.assertEqual(c[2][axis], c[3][axis], (typ, c))

    @needs_matching
    def test_the_onward_stage_has_the_full_distance(self):
        """Fewest onward faults that flip an output unseen: d with d rounds, and 2 when the seam is read twice only."""
        for on, want in ((th.Onward("merge", 5, 0), {"Z": 5, "X": 5}), (th.Onward("merge", 2, 0), {"Z": 2, "X": 5}), (th.Onward("memory", 2, 0), {"Z": 5, "X": 5})):
            dl, cut = th.build_handoff(RM, td.Params(5, wait=1, latency=2), on)
            tab = td.fault_table(dl.circuit)
            pick = [x for x, li in enumerate(tab.loc) if tab.ticks[li] >= cut and th.location_side(li, tab, dl) != "receiver"]
            tab = replace(tab, labels=[tab.labels[x] for x in pick], loc=[tab.loc[x] for x in pick], paulis=[tab.paulis[x] for x in pick])
            got = {}
            for (typ, _), g in td.PatchMatcher(dl, td.merged_rates(tab, 1e-3), tab).graphs.items():
                near, reach, steps = {}, {"flip"}, 0
                for ds, fl in g["edges"]:
                    a, b = ds if len(ds) == 2 else (ds[0], "flip" if fl else "edge")
                    near.setdefault(a, set()).add(b)
                    near.setdefault(b, set()).add(a)
                while "edge" not in reach:
                    reach, steps = reach | {v for u in reach for v in near.get(u, ())}, steps + 1
                got[typ] = steps
            self.assertEqual(got, want, on)

    def test_sides_of_the_locations(self):
        dl, cut = th.build_handoff(RM, td.Params(3, wait=1, latency=1), STAGES[1])
        tab, seen = td.fault_table(dl.circuit), Counter()
        for li, qs in enumerate(tab.qubits):
            names = [dl.qubit_names[q][0] for q in qs]
            side = th.location_side(li, tab, dl)
            seen[side] += 1
            if all(x in ("rp", "rs") for x in names):
                self.assertEqual(side, "receiver")
            else:
                self.assertEqual(side, "block" if any(x not in ("p", "s", "seam", "rp", "rs") for x in names) else "patch")
        self.assertEqual(len(seen), 3)

    @needs_matching
    def test_standin_rates_equal_stim(self):
        for on in STAGES:
            dl, _ = th.build_handoff(RM, td.Params(3, wait=1, latency=1), on)
            mine, theirs = standin_rates(dl, 1e-3), stim_rates(dl, 1e-3)
            self.assertEqual(set(mine), set(theirs))
            self.assertLess(max(abs(mine[x] - theirs[x]) for x in mine), 1e-12)

    def test_refused(self):
        for par, on in ((td.Params(3), th.Onward("other")), (td.Params(3), th.Onward("merge", 0)),
                        (td.Params(3), th.Onward("memory", 2, -1)), (td.Params(3, wait=0, latency=0), th.Onward("merge", 2))):
            with self.assertRaises(SourceCircuitError):
                th.build_handoff(RM, par, on)
        two = replace(RM, lx=RM.lx * 2)
        with self.assertRaisesRegex(SourceCircuitError, "one output only"):
            th.build_handoff(two, td.Params(3), th.Onward())


@needs_matching
class Engine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.eng = th.HandoffEngine(RM, td.Params(5, wait=2, latency=2), th.Onward("merge", 3, 6))

    def test_needs_a_latency_round(self):
        with self.assertRaisesRegex(SourceCircuitError, "latency"):
            th.HandoffEngine(RM, td.Params(3, wait=1, latency=0), th.Onward("merge", 2))

    def test_the_two_error_models_compose_to_the_whole_one(self):
        eng, p = th.HandoffEngine(RM, td.Params(3, wait=1, latency=1), th.Onward("merge", 2, 0), p=3e-3), 3e-3
        tab, part = eng.tab, {}
        for name, dem in eng.dems.items():
            part[name] = {sum(1 << t.val for t in i.targets_copy()): i.args_copy()[0] for i in dem if i.type == "error"}
        whole = td.merged_rates(tab, p)
        self.assertEqual(eng.rates, whole)
        self.assertEqual(set(part["pre"]) | set(part["post"]), set(whole))
        for lab, q in whole.items():
            a, b = part["pre"].get(lab, 0.0), part["post"].get(lab, 0.0)
            self.assertAlmostEqual(a + b - 2 * a * b, q, 12)
        late = [x for x, li in enumerate(tab.loc) if tab.ticks[li] >= eng.cut]
        self.assertEqual(part["post"], td.merged_rates(replace(tab, labels=[tab.labels[x] for x in late], loc=[tab.loc[x] for x in late]), p))
        self.assertFalse(any(th.location_side(li, tab, eng.full) == "receiver" for li in tab.loc))

    def test_the_decision_is_that_of_the_source_alone(self):
        """Decision graph, visible detectors and cost are those of the delivery engine without an onward stage."""
        par, p = td.Params(3, wait=1, latency=1), 3e-3
        eng, base = th.HandoffEngine(RM, par, th.Onward("merge", 2, 3), p=p), td.DeliveryEngine(RM, par, p)
        for key, g in base.vis_matcher.graphs.items():
            self.assertEqual(eng.vis_matcher.graphs[key]["edges"], g["edges"])
        self.assertEqual([eng.vis.det_kind[a] for a, _ in eng.vis_cols], [base.vis.det_kind[a] for a, _ in base.vis_cols])
        self.assertTrue(all(eng.vis.det_kind[a] == eng.full.det_kind[b] for a, b in eng.vis_cols))
        self.assertEqual(eng.cum[:eng.cut + 1].tolist(), base.cum[:eng.cut + 1].tolist())
        self.assertEqual(eng.cum[-1], eng.cum[eng.cut])
        self.assertEqual([eng.full.det_kind[j] for j in eng.rigid], [base.full.det_kind[j] for j in base.rigid])

    def test_run_scores_the_three_sets_of_faults(self):
        """run() against its parts: independent draws before and after the cut, one shot kept or dropped as a whole."""
        eng, m = self.eng, 3000
        r = eng.run(m, 21)
        n, nd = eng.tab.n, eng.tab.nd
        a = td.stim_sampler(eng.dems["pre"], 42).sample(m)[0]
        b = td.stim_sampler(eng.dems["post"], 43).sample(m)[0]
        self.assertTrue(np.array_equal(r["keep"], eng.survivors(a)))
        self.assertEqual((len(r["cost"]), r["cost"].tolist()), (m, eng.abort_cost(a[:, n:n + nd]).tolist()))
        for name, rows in (("joint", a ^ b), ("pre", a), ("post", b)):
            want = eng.score(rows[r["keep"]])
            for key in ("e", "f", "err"):
                self.assertTrue(np.array_equal(r["parts"][name][key], want[key]), (name, key))

    def test_decision_ignores_the_next_stage(self):
        eng = self.eng
        n, nd = eng.tab.n, eng.tab.nd
        raw = td.stim_sampler(eng.dems["pre"], 4).sample(300)[0]
        a = eng.score(raw)["gap"]
        for seed in range(40):
            raw ^= td.stim_sampler(eng.dems["post"], 100 + seed).sample(300)[0]
        self.assertGreater(raw[:, n:n + nd].sum(axis=1).mean(), 10)
        self.assertTrue(np.array_equal(a, eng.score(raw)["gap"]))

    def test_no_single_fault_is_an_accepted_error(self):
        eng = self.eng
        raw = eng.label_rows(sorted(eng.rates))
        r = eng.score(raw[eng.survivors(raw)])
        self.assertEqual(float((r["acc"] * r["err"]).sum()), 0.0)

    def test_parts_and_planted_flips(self):
        eng = self.eng
        r = eng.run(4000, 3)
        p = r["parts"]
        self.assertGreater((p["post"]["err"] == 0).sum(), 1000)
        self.assertGreater(p["post"]["err"].sum(), 0)
        w = eng.tab.n + eng.tab.nd
        bad = np.zeros((2, eng.width), dtype=bool)
        bad[0, w] = bad[1, w + 1] = True
        self.assertEqual(eng.score(bad)["err"].tolist(), [0.5, 1.0])

    def test_noise_off_after_the_cut_gives_the_source_error(self):
        par, on = td.Params(3, wait=1, latency=2), th.Onward("memory", 2, 6)
        cut = th.build_handoff(RM, par, on)[1]
        eng = th.HandoffEngine(RM, par, on, noisy=lambda li, tab, dl: tab.ticks[li] < cut)
        r = eng.run(3000, 5)["parts"]
        self.assertTrue(np.array_equal(r["joint"]["err"], r["pre"]["err"]))
        self.assertFalse(r["post"]["err"].any())
        eng = th.HandoffEngine(RM, par, on, noisy=lambda li, tab, dl: tab.ticks[li] >= cut)
        self.assertEqual([sum(i.type == "error" for i in eng.dems[x]) > 0 for x in ("pre", "post")], [False, True])


class Oracle(unittest.TestCase):
    def test_state_vector_trajectories_on_whole_circuits(self):
        """[[15,1,3]] through both patches (d = 3): acceptance and class law of planted fault pairs."""
        for on in (th.Onward("merge", 2, 0), th.Onward("memory", 1, 0)):
            c = th.build_handoff(RM, td.Params(3, merge_rounds=2, wait=1, latency=0), on)[0].circuit
            comp, (ser, move) = compile_source(c), reorder(c)
            fl = [f for l in fault_locations(c) for f in l.faults]
            rng, g = random.Random(4), np.random.default_rng(4)
            lab = [comp.fault_label(f) for f in fl]
            quiet = [i for i, l in enumerate(lab) if not l & comp.rigid_mask]
            hits = []
            while len(hits) < 6:
                p = rng.sample(quiet, 2)
                r = comp.evaluate_label(lab[p[0]] ^ lab[p[1]])
                if r.acceptance == 1 and r.infidelity:
                    hits.append((p, r))
            for p, r in [((), comp.evaluate(()))] + hits:
                acc, law, _, _ = simulate(ser, [x for i in p for x in move(fl[i])], g)
                self.assertAlmostEqual(acc, 1.0, 9)
                for cl, v in law.items():
                    self.assertAlmostEqual(v, float(r.class_probability(cl[0])), 9)


class Planted(unittest.TestCase):
    def test_wrong_T_is_refused(self):
        with self.assertRaises(SourceCircuitError):
            compile_source(th.build_handoff(replace(RM, tdg=RM.tdg ^ 1), td.Params(3, wait=1, latency=1), STAGES[1])[0].circuit)

    def test_missing_frame_bits_are_seen(self):
        dl, _ = th.build_handoff(RM, td.Params(3, wait=1, latency=1), STAGES[1])
        o = dl.circuit.outputs[0]
        for bad in [replace(o, z_records=o.z_records[:i] + o.z_records[i + 1:]) for i in range(len(o.z_records))] + [
                replace(o, x_records=o.x_records[:-1])]:
            try:
                c = compile_source(replace(dl.circuit, outputs=(bad,)))
            except SourceCircuitError:
                continue
            self.assertNotEqual((c.logical_expectation(1, 0), c.logical_expectation(1, 1)), (HALF, HALF))

    @needs_matching
    def test_ignoring_the_threshold_raises_the_error(self):
        eng = th.HandoffEngine(RM, td.Params(3, wait=1, latency=2), th.Onward("merge", 2, 6))
        r = eng.run(60000, 9)
        w, e, g = r["acc"], r["parts"]["pre"]["err"], r["gap"].min(axis=1) >= 6
        self.assertGreater((w * e).sum() / w.sum(), 1.5 * (w * e)[g].sum() / w[g].sum())


if __name__ == "__main__":
    unittest.main()
