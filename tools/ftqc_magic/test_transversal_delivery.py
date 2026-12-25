"""Known-answer, oracle, cross-tool and planted-fault tests for transversal_delivery.

Run: python -m unittest ftqc_magic.test_transversal_delivery   (about 1 min; needs NumPy, Stim, PyMatching)
"""

import importlib.util
import random
import unittest
from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction as Fr

import numpy as np

from . import transversal_delivery as td
from .rings import QSqrt2
from .test_support_statevector import simulate
from .transversal_multi import cube_spec
from .transversal_source import SourceCircuit, SourceCircuitError, Tick, compile_source, fault_locations, op_qubits


def rep3_spec():
    """Three-qubit block |000>+|111>, T T^dagger T = logical T; no X checks. Small enough for dense runs."""
    return td.BlockSpec("rep3", 3, (), (0b011, 0b110), (0b111,), (0b001,), 0b010, 0b001, (((0, 1),), ((0, 2),)),
                        post_z=(0b011, 0b110))


def serialize(c: SourceCircuit) -> SourceCircuit:
    """Same circuit with operations reordered to keep few qubits live, and qubits renamed to few wires.

    Only operations on disjoint qubits are exchanged; records are renumbered."""
    ops = c.flat_ops()
    noisy = [t.noisy for t in c.ticks for _ in t.ops]
    prev, last = defaultdict(set), {}
    for i, o in enumerate(ops):
        for q in op_qubits(o):
            if q in last:
                prev[i].add(last[q])
            last[q] = i
    tset = {i for i, o in enumerate(ops) if o[0] in ("T", "TDG")}
    for i in tset:  # keep the T gates in one tick: everything before them on any T wire comes first
        for j in tset:
            prev[i] |= {x for x in prev[j] if x not in tset}
    done, order = set(), []

    def need(i, acc):
        for j in prev[i]:
            if j not in done and j not in acc:
                acc.add(j)
                need(j, acc)
        return acc
    recno, rec_of = 0, {}
    for i, o in enumerate(ops):
        if o[0] in ("M", "MX"):
            rec_of[i] = recno
            recno += 1
    targets = sorted(rec_of) + [i for i in range(len(ops)) if i not in rec_of]
    while targets:
        best = min((t for t in targets if t in rec_of) or targets, key=lambda t: (len(need(t, set())), t)) \
            if any(t in rec_of for t in targets) else targets[0]
        todo = sorted(need(best, set()) | {best})
        if any(j in tset for j in todo):  # run the whole T tick at once
            extra = set(todo) | tset
            for t in tset:
                extra |= need(t, set())
            todo = sorted(j for j in extra if j not in done)
            body = [j for j in todo if j not in tset and all(x not in need(j, set()) for x in tset)]
            rest = [j for j in todo if j not in tset and j not in body]
            todo = body + sorted(tset - done) + rest
        for j in todo:
            if j not in done:
                order.append(j)
                done.add(j)
        targets = [t for t in targets if t not in done]
    wire, free, count, ticks, newrec = {}, [], 0, [], {}
    tdone = False
    for j in order:
        o = ops[j]
        if o[0] in ("R", "RX"):
            if free:
                wire[o[1]] = free.pop()
            else:
                wire[o[1]] = count
                count += 1
        new = (o[0], *(wire[q] for q in o[1:]))
        if j in tset:
            if not tdone:
                ticks.append(Tick(tuple((ops[t][0], wire[ops[t][1]]) for t in sorted(tset)), noisy[j]))
                tdone = True
            continue
        ticks.append(Tick((new,), noisy[j]))
        if o[0] in ("M", "MX"):
            newrec[rec_of[j]] = len(newrec)
            free.append(wire[o[1]])
    dets = tuple(replace(d, records=tuple(newrec[r] for r in d.records)) for d in c.detectors)
    outs = tuple(replace(o, x=tuple((wire[q], p) for q, p in o.x), z=tuple((wire[q], p) for q, p in o.z),
                         x_records=tuple(newrec[r] for r in o.x_records),
                         z_records=tuple(newrec[r] for r in o.z_records)) for o in c.outputs)
    return SourceCircuit(count, tuple(ticks), dets, outs, c.name + "_serial")


def small_delivery(**kw):
    kw = {"merge_rounds": 2, "wait": 0, "latency": 0, "singles": True, **kw}
    return td.build_delivery(rep3_spec(), td.Params(3, **kw))


def to_stim(c, p, t_as):
    """Stim circuit with S or I in place of T, scoring Ybar; noise written with Stim's own channels."""
    import stim
    out, live = stim.Circuit(), set()
    for t in c.ticks:
        busy = {q for o in t.ops for q in op_qubits(o)}
        live |= {o[1] for o in t.ops if o[0] in ("R", "RX")}
        for o in t.ops:
            kd = o[0]
            if kd in ("M", "MX") and t.noisy:
                out.append("X_ERROR" if kd == "M" else "Z_ERROR", [o[1]], p)
            out.append({"T": t_as, "TDG": t_as + "_DAG" if t_as == "S" else "I"}.get(kd, kd), list(o[1:]))
            if t.noisy and kd not in ("M", "MX"):
                ch = {"R": "X_ERROR", "RX": "Z_ERROR"}.get(kd, "DEPOLARIZE2" if len(o) == 3 else "DEPOLARIZE1")
                out.append(ch, list(o[1:]), p)
        if t.noisy and live - busy:
            out.append("DEPOLARIZE1", sorted(live - busy), p)
        live -= {o[1] for o in t.ops if o[0] in ("M", "MX")}
    for o in c.outputs:
        pl = {}
        for q, s in o.x + o.z:
            pl[q] = "Y" if q in pl else s
        tg = []
        for q, s in pl.items():
            tg += [getattr(stim, "target_" + s.lower())(q), stim.target_combiner()]
        out.append("MPP", tg[:-1])
    n = out.num_measurements
    for d in c.detectors:
        out.append("DETECTOR", [stim.target_rec(r - n) for r in d.records])
    for i, o in enumerate(c.outputs):
        out.append("OBSERVABLE_INCLUDE", [stim.target_rec(r - n) for r in o.x_records + o.z_records]
                   + [stim.target_rec(i - len(c.outputs))], i)
    return out


def standin_rates(dl, p):
    """{(detector flips, Ybar flips): rate} of the S stand-in, from the labels of `fault_table`."""
    tab = td.fault_table(dl.circuit)
    n, nd, k = tab.n, tab.nd, tab.k
    hx = [(j, dl.spec.hx[int(kd[1][2:])]) for j, kd in enumerate(dl.det_kind) if kd[0] == "post" and kd[1][:2] == "hx"]
    out = {}
    for lab, li in zip(tab.labels, tab.loc):
        A, d = lab & (1 << n) - 1, lab >> n & (1 << nd) - 1
        o = (lab >> n + nd & (1 << k) - 1) ^ lab >> n + nd + k
        for j, h in hx:
            d ^= ((A & h).bit_count() & 1) << j
        for i, l in enumerate(dl.spec.lx):
            o ^= ((A & l).bit_count() & 1) << i
        if d or o:
            q, r = td.independent_rates(tab.kinds[li], p), out.get((d, o), 0.0)
            out[d, o] = q + r - 2 * q * r
    return out


def stim_rates(dl, p):
    dem = to_stim(dl.circuit, p, "S").detector_error_model()  # raises on non-deterministic detectors
    out = {}
    for inst in dem.flattened():
        if inst.type == "error":
            d = o = 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    d ^= 1 << t.val
                elif t.is_logical_observable_id():
                    o ^= 1 << t.val
            out[d, o] = inst.args_copy()[0]
    return out


def silent_singles(dl):
    """Accepted single faults with nonzero exact infidelity and no patch syndrome (undetectable)."""
    comp, tab, out = compile_source(dl.circuit), td.fault_table(dl.circuit), 0
    patch = sum(1 << tab.n + j for j, kd in enumerate(dl.det_kind) if kd[0] != "post")
    for lab in set(tab.labels):
        if lab and not lab & patch:
            r = comp.evaluate_label(lab)
            out += bool(r.acceptance and r.infidelity)
    return out


needs_matching = unittest.skipUnless(all(map(importlib.util.find_spec, ("stim", "pymatching"))), "needs Stim and PyMatching")


class Circuits(unittest.TestCase):
    def test_encoders_and_published_figure(self):
        for enc, gates, depth in (("doubling", 24, 4), ("fig5", 25, 11)):
            s = td.rm15_spec(encoder=enc)
            self.assertEqual((sum(map(len, s.layers)), len(s.layers)), (gates, depth))
        s = td.rm15_spec()
        with self.assertRaises(SourceCircuitError):
            replace(s, layers=s.layers[:-1] + (s.layers[-1][:-1],)).validate()
        with self.assertRaises(SourceCircuitError):
            replace(s, reps=(0b1011,)).validate()
        with self.assertRaises(SourceCircuitError):  # a Z stabilizer is not a logical
            replace(s, reps=(s.hz[0],)).validate()
        with self.assertRaises(SourceCircuitError):  # right rank, wrong state
            replace(s, verify_x=(), layers=s.layers[:-1] + (s.layers[-1][:-1],)).validate()

    def test_fault_free_output_is_T_state(self):
        for d in (3, 5, 7):
            c = compile_source(td.build_delivery(td.rm15_spec(), td.Params(d, wait=1, latency=1)).circuit)
            half = QSqrt2(Fr(0), Fr(1, 2))
            self.assertEqual((c.logical_expectation(1, 0), c.logical_expectation(1, 1)), (half, half))
            self.assertEqual(c.evaluate([]).infidelity, 0)
            self.assertEqual(c.ideal_acceptance, 1)

    def test_no_silent_single_fault(self):
        for d in (3, 5):
            self.assertEqual(silent_singles(td.build_delivery(td.rm15_spec(), td.Params(d, wait=1, latency=0))), 0)

    @needs_matching
    def test_two_outputs_on_two_blocks(self):
        s = td.rm15_spec()
        up = lambda ms: tuple(m << 15 for m in ms)
        two = td.BlockSpec("rm15x2", 30, s.hx + up(s.hx), s.hz + up(s.hz), s.lx + up(s.lx), s.reps + up(s.reps),
                           s.tdg | s.tdg << 15, s.plus | s.plus << 15,
                           tuple(l + tuple((a + 15, b + 15) for a, b in l) for l in s.layers),
                           verify_x=s.verify_x + up(s.verify_x), pre_z=s.pre_z + up(s.pre_z), post_z=s.post_z + up(s.post_z))
        dl = td.build_delivery(two, td.Params(3, wait=1, latency=0))
        c = compile_source(dl.circuit)
        half = QSqrt2(Fr(0), Fr(1, 2))
        self.assertEqual([c.logical_expectation(1 << i, 0) for i in (0, 1)], [half, half])
        self.assertEqual(silent_singles(dl), 0)
        eng = td.DeliveryEngine(two, td.Params(3, wait=1, latency=1))
        r = eng.run(4000, 1)
        self.assertEqual((r["gap"].shape[1], r["per"].shape[1]), (4, 2))
        bad = np.zeros((4, eng.width), dtype=bool)  # logical flips planted on one patch, then on both
        w = eng.tab.n + eng.tab.nd
        bad[0, w] = bad[1, w + 3] = bad[2, w] = bad[2, w + 1] = True
        q = eng.score(bad)
        self.assertEqual(q["per"].tolist(), [[0.5, 0], [0, 1], [0.5, 0.5], [0, 0]])
        self.assertEqual(q["err"].tolist(), [0.5, 1, 0.75, 0])


class CrossChecks(unittest.TestCase):
    def test_labels_equal_the_evaluator(self):
        dl = td.build_delivery(td.rm15_spec(), td.Params(3, pre_rounds=1, wait=1, latency=1))
        c, tab = compile_source(dl.circuit), td.fault_table(dl.circuit)
        locs = fault_locations(dl.circuit)
        self.assertEqual(Counter(tab.labels), Counter(c.fault_label(f) for l in locs for f in l.faults))
        self.assertEqual(Counter(tab.kinds), Counter(l.kind for l in locs))

    @needs_matching
    def test_standin_rates_equal_stim(self):
        for par in (td.Params(3), td.Params(5, pre_rounds=1, wait=1)):
            dl = td.build_delivery(td.rm15_spec(), par)
            mine, theirs = standin_rates(dl, 1e-3), stim_rates(dl, 1e-3)
            self.assertEqual(set(mine), set(theirs))
            self.assertLess(max(abs(mine[x] - theirs[x]) for x in mine), 1e-12)

    def test_dense_oracle_merge_and_readout(self):
        dl = small_delivery()
        c = serialize(dl.circuit)
        self.assertLessEqual(c.num_qubits, 17)
        comp, orig = compile_source(c), compile_source(dl.circuit)
        self.assertEqual(comp.logical_expectation(1, 0), orig.logical_expectation(1, 0))
        rng = random.Random(5)
        locs = [l for l in fault_locations(c) if l.kind != "IDLE"]
        live = [(rng.choice(l.faults),) for l in rng.sample(locs, 3)]
        soft = [F for F in ((rng.choice(a.faults), rng.choice(b.faults)) for a, b in
                            (rng.sample(locs, 2) for _ in range(4000))) if not comp.label(F) & comp.rigid_mask]
        for F in [()] + live + soft[:4]:
            r, o = comp.evaluate(F), simulate(c, F, {(0,): 1})
            self.assertAlmostEqual(float(r.acceptance), o["acceptance"], 9)
            for x in (0, 1):
                self.assertAlmostEqual(float(r.acceptance * r.class_probability(x)) if r.acceptance else 0.0,
                                       float(o["joint_classes"][x]), 9)


@needs_matching
class Engine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.eng = td.DeliveryEngine(td.rm15_spec(), td.Params(5, wait=2, latency=2))

    def test_scores_equal_the_evaluator_shot_by_shot(self):
        """Rejection, acceptance and infidelity of sampled shots, recomputed one by one."""
        eng, comp = self.eng, compile_source(self.eng.full.circuit)
        raw = td.stim_sampler(eng.dem, 3).sample(4000)[0]
        rng = np.random.default_rng(1)
        extra = raw[rng.integers(0, len(raw), 300)].copy()  # plant logical flips and soft flips
        w = eng.tab.n + eng.tab.nd
        extra[:100, w] ^= True
        extra[100:200, w + 1] ^= True
        extra[200:, eng.tab.n + list(eng.soft)[0]] ^= True
        raw = np.concatenate([extra, raw[:700]])
        self.assertFalse(set(eng.survivors(raw)) >= set(range(len(raw))))
        keep = np.flatnonzero(~raw[:, [eng.tab.n + j for j in eng.rigid]].any(axis=1))
        got = eng.score(raw[keep])
        dz, dx = eng.matcher.decode(raw[:, eng.tab.n:w])
        pos = {s: i for i, s in enumerate(keep)}
        seen = Counter()
        for s in range(len(raw)):
            lab = sum(1 << int(j) for j in np.flatnonzero(raw[s]))
            r = comp.evaluate_label(lab, decoder=lambda fl: (int(dz[s, 0]), int(dx[s, 0])))
            if s in pos:
                self.assertEqual(got["acc"][pos[s]], float(r.acceptance))
                if r.acceptance:
                    self.assertEqual(got["err"][pos[s]], float(r.infidelity))
                    seen[float(r.infidelity)] += 1
            else:
                self.assertEqual(r.acceptance, 0)
        self.assertGreater(min(seen[0.0], seen[0.5], seen[1.0]), 5)
        alive = set(eng.survivors(raw))
        self.assertTrue(all(s in alive for s, i in pos.items() if got["acc"][i] > 0))

    def test_gap_ignores_data_after_the_decision(self):
        eng = self.eng
        raw = td.stim_sampler(eng.dem, 4).sample(300)[0]
        a = eng.score(raw)["gap"]
        late = [eng.tab.n + j for j, kd in enumerate(eng.full.det_kind) if kd[0] != "post" and kd[4] >= eng.vis.params.rounds]
        raw[:, late] ^= np.random.default_rng(2).random((300, len(late))) < 0.5
        self.assertTrue(np.array_equal(a, eng.score(raw)["gap"]))
        self.assertGreater(a.max() - a.min(), 5)
        vis = np.random.default_rng(3).random((50, len(eng.vis.det_kind))) < 0.02
        flip = vis.copy()
        hid = [j for j, kd in enumerate(eng.vis.det_kind) if kd[0] != "post" and kd[4] == eng.vis.params.rounds]
        flip[:, hid] ^= True
        self.assertTrue(np.array_equal(eng.vis_matcher.gap(vis.astype(np.uint8)), eng.vis_matcher.gap(flip.astype(np.uint8))))

    def test_merged_rates_and_quiet_single_faults(self):
        eng = self.eng
        exact = {}
        for lab, li in zip(eng.tab.labels, eng.tab.loc):
            exact[lab] = exact.get(lab, 1.0) * (1 - 2 * td.independent_rates(eng.tab.kinds[li], 1e-3))
        for lab, q in eng.rates.items():
            self.assertAlmostEqual(q, (1 - exact[lab]) / 2, 14)
        labs = sorted(eng.rates)  # no single fault is an accepted error, before any gap cut
        raw = eng.label_rows(labs)
        r = eng.score(raw[eng.survivors(raw)])
        self.assertEqual(float((r["acc"] * r["err"]).sum()), 0.0)


class Planted(unittest.TestCase):
    def test_wrong_T_is_refused(self):
        s = td.rm15_spec()
        with self.assertRaises(SourceCircuitError):
            compile_source(td.build_delivery(replace(s, tdg=s.tdg ^ 1), td.Params(3, wait=1)).circuit)

    def test_dropped_flag_raises_malignant_pairs(self):
        dl = td.build_delivery(td.rm15_spec(), td.Params(3, wait=1, latency=0))
        flags = {j for j, kd in enumerate(dl.det_kind) if kd[1] == "v0" or str(kd[1]).startswith("z") and kd[1][-1] == "f"}
        self.assertEqual(len(flags), 21)
        cut = replace(dl.circuit, detectors=tuple(d for j, d in enumerate(dl.circuit.detectors) if j not in flags))

        def z_pairs(c, kinds):  # pairs of pure-Z-class labels with no detector and one Xbar flip
            tab = td.fault_table(c)
            n, cnt = tab.n, Counter(l for l in tab.labels if l)
            top = 1 << tab.n + tab.nd + 1
            return sum(v * cnt.get(l ^ top, 0) for l, v in cnt.items()) // 2
        self.assertGreater(z_pairs(cut, None), 2 * z_pairs(dl.circuit, None))

    def test_frame_sign_error_is_seen(self):
        dl = td.build_delivery(td.rm15_spec(), td.Params(5, wait=1, latency=0))
        o = dl.circuit.outputs[0]
        for bad in (replace(o, z_records=o.z_records[1:]), replace(o, x_records=o.x_records[1:])):
            try:
                c = compile_source(replace(dl.circuit, outputs=(bad,)))
            except SourceCircuitError:
                continue
            half = QSqrt2(Fr(0), Fr(1, 2))  # compiles, but the output is no longer the T state
            self.assertNotEqual((c.logical_expectation(1, 0), c.logical_expectation(1, 1)), (half, half))
        flipped = replace(dl.circuit.detectors[-1], constant=1)
        with self.assertRaises(SourceCircuitError):
            compile_source(replace(dl.circuit, detectors=dl.circuit.detectors[:-1] + (flipped,)))

    def test_missing_post_T_check_gives_silent_faults(self):
        s = replace(td.rm15_spec(), post_z=())
        self.assertGreater(silent_singles(td.build_delivery(s, td.Params(3, wait=1, latency=0))), 0)

    def test_cost_accounting(self):
        dl = td.build_delivery(td.rm15_spec(), td.Params(5, wait=2, latency=2))
        pr = dl.params
        self.assertEqual(dl.ticks, dl.merge_start + td.ROUND * pr.rounds)
        self.assertGreaterEqual(td.ROUND * pr.latency, td.LATENCY_TICKS)
        tab = td.fault_table(dl.circuit)  # every live qubit of a noisy tick carries exactly one location
        per = Counter()
        for kd, t, qs in zip(tab.kinds, tab.ticks, tab.qubits):
            per[t] += len(qs)
        self.assertEqual([per[t] for t in range(dl.ticks)], [a + b for a, b in zip(dl.live_block, dl.live_patch)])
        self.assertGreater(min(dl.live_patch[dl.merge_start:]), 0)  # a zero-tick delivery cannot pass

    @needs_matching
    def test_abort_cost(self):
        eng = td.DeliveryEngine(td.rm15_spec(), td.Params(3, wait=1, latency=2))
        det = np.zeros((2, eng.tab.nd), dtype=bool)
        first = int(np.argmin(eng.post_tick))
        det[1, eng.post[first]] = True
        a, b = eng.abort_cost(det)
        total = sum(eng.full.live_block) + sum(eng.full.live_patch)
        self.assertEqual(a, total)
        live = [x + y for x, y in zip(eng.full.live_block, eng.full.live_patch)]
        self.assertLess(b, total)  # stops 10 ticks after the tick of the detector
        self.assertEqual(b, sum(live[:int(eng.post_tick[first]) + 11]))


class Interface(unittest.TestCase):
    def test_refused_inputs(self):
        s = td.rm15_spec()
        for bad, words in ((replace(s, post_z=(0b11,)), "not a stabilizer"), (replace(s, verify_x=(1,)), "does not stabilize")):
            with self.assertRaisesRegex(SourceCircuitError, words):
                bad.validate()
        cube = cube_spec()
        z = next(z for z in cube.hz if (cube.reps[1] ^ z) & cube.reps[0])
        with self.assertRaisesRegex(SourceCircuitError, "overlap"):
            replace(cube, reps=(cube.reps[0], cube.reps[1] ^ z, cube.reps[2])).validate()
        with self.assertRaisesRegex(SourceCircuitError, "bad parameters"):
            td.build_delivery(s, td.Params(4))

    def test_rounds_readout_and_peak(self):
        self.assertEqual(td.Params(3, pre_rounds=1, merge_rounds=3, wait=2, latency=2).rounds, 8)
        early, late = (td.build_delivery(td.rm15_spec(), td.Params(3, wait=1, early_readout=e)) for e in (True, False))
        self.assertLess(sum(early.live_block), sum(late.live_block))
        self.assertEqual(early.peak_qubits, max(a + b for a, b in zip(early.live_block, early.live_patch)))
        self.assertGreater(early.peak_qubits, max(early.live_block))

    def test_software_z_flips_the_output(self):
        s = td.rm15_spec()
        c = compile_source(td.build_delivery(replace(s, zfix=s.reps[0]), td.Params(3, wait=0, latency=0)).circuit)
        self.assertEqual(c.logical_expectation(1, 0), QSqrt2(Fr(0), Fr(-1, 2)))

    def test_fault_units_share_the_rate(self):
        for l in fault_locations(small_delivery().circuit):
            self.assertEqual(td.fault_unit(l.kind) * len(l.faults), td.UNIT)


@needs_matching
class Pairs(unittest.TestCase):
    """The pair enumeration against direct scoring of XOR labels."""

    @classmethod
    def setUpClass(cls):
        cls.eng = td.DeliveryEngine(td.rm15_spec(pre_z=False), td.Params(3, wait=1, latency=0))
        cls.jobs = td.pair_jobs(cls.eng)

    def test_buckets(self):
        n, full = self.eng.tab.n, {frozenset(p) for p in self.jobs["full"]}
        coherent = [l for l in self.jobs["weights"] if l & (1 << n) - 1 and not l & self.eng.comp.rigid_mask]
        self.assertTrue(coherent)
        for a in coherent:
            for b in self.jobs["plain"]:
                self.assertIn(frozenset((a, b)), full)

    def test_screen_finds_the_matching_failures(self):
        eng, plain = self.eng, self.jobs["plain"]
        for typ in "ZX":
            red = td.reduced_labels(eng, plain, typ, 0)
            rows = range(0, len(red), 7)
            bad = set(td.screen_edges(eng, plain, typ, 0, rows))
            pairs = [(u, v) for u in rows for v in range(u, len(red))]
            wrong = eng.score(eng.label_rows([red[u] ^ red[v] for u, v in pairs]), gaps=False)["err"] > 0
            self.assertEqual({p for p, w in zip(pairs, wrong) if w}, bad)
            self.assertTrue(bad)


if __name__ == "__main__":
    unittest.main()
