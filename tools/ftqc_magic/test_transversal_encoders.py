"""Controls for `transversal_encoders`: planted faults, brute-force pair sums, a second exact simulator.

Run: python -m unittest ftqc_magic.test_transversal_encoders   (NumPy)
"""

import random
import unittest
from dataclasses import replace
from fractions import Fraction
from itertools import combinations

from . import transversal_encoders as te
from .test_support_sparse import simulate
from .transversal_source import (NondeterministicDetectorError, SourceCircuit, SourceCircuitError, Tick, compile_source,
                                 fault_locations)

ALL = [(c, v) for c, vs in te.available().items() for v in vs]
MAIN = [c for c in te.available()]


class Encoders(unittest.TestCase):
    def test_no_malignant_single(self):
        for name, variant in ALL:
            with self.subTest(case=(name, variant,)):
                d = te.load_design(name, variant)
                for end in ("xz", "deliver"):
                    c = te.build_circuit(d, end)
                    comp = compile_source(c)
                    assert comp.evaluate([]).infidelity == 0
                    s = te.enumerate_faults(c, d.code, 1, detail=False, comp=comp)
                    assert s.any_err[1] == 0 and s.acc[1] > 0

    def test_ideal_state_second_simulator(self):
        for name in [m for m in MAIN if m[:2] in ("15", "28", "64")]:
            with self.subTest(case=(name,)):
                d = te.load_design(name)
                c = te.build_circuit(d, "xz")
                acc, bad = simulate(c, [], d.code.phase, d.code.groups)
                assert abs(acc - 1) < 1e-12 and max(map(abs, bad)) < 1e-12
                wrong = [((g), 1 + e) for g, e in d.code.phase]  # planted: wrong target state must not match
                assert max(simulate(c, [], wrong, d.code.groups)[1]) > 0.05

    def test_x_end_has_malignant_singles(self):
        d = te.load_design("15_1_3")
        s = te.enumerate_faults(te.build_circuit(d, "x"), d.code, 1, detail=False)
        assert s.any_err[1] >= 1  # X part of the T-layer noise on a weight-3 representative

    def test_pairs_brute_force(self):
        for end in ["xz", "deliver"]:
            with self.subTest(case=(end,)):
                d = te.load_design("15_1_3")
                c = te.build_circuit(d, end)
                comp = compile_source(c)
                locs = [[(w, comp.fault_label(f)) for w, f in lst] for _, _, lst in te.locations(c, [15])]
                locs = [l + [(15 - sum(w for w, _ in l), 0)] for l in locs]
                acc = err = Fraction(0)
                memo = {}
                for a, b in combinations(locs, 2):
                    for w, x in a:
                        for u, y in b:
                            if w * u:
                                if x ^ y not in memo:
                                    r = comp.evaluate_label(x ^ y)
                                    memo[x ^ y] = (r.acceptance, r.acceptance * (r.infidelity or 0))
                                acc += w * u * memo[x ^ y][0]
                                err += w * u * memo[x ^ y][1]
                s = te.enumerate_faults(c, d.code, 2, comp=comp)
                assert (acc / 225, err / 225) == (s.acc[2], s.any_err[2])
                assert sum(s.classes.values()) == s.any_err[2]
                assert s.group[2][0] == s.any_err[2]

    def test_second_simulator_on_accepted_pairs(self):
        d = te.load_design("15_1_3")
        c = te.build_circuit(d, "deliver")
        comp = compile_source(c)
        fl = [f for _, _, lst in te.locations(c, [15]) for _, f in lst]
        lab = [comp.fault_label(f) for f in fl]
        rng = random.Random(4)
        good = [(i, j) for i, j in combinations(rng.sample(range(len(fl)), 250), 2) if not (lab[i] ^ lab[j]) & comp.rigid_mask]
        seen = 0
        for i, j in rng.sample(good, 60):
            r = comp.evaluate([fl[i], fl[j]])
            acc, bad = simulate(c, [fl[i], fl[j]], d.code.phase, d.code.groups)
            assert abs(acc - r.acceptance) < 1e-10
            if r.acceptance:
                seen += 1
                assert abs(bad[0] - r.acceptance * r.infidelity) < 1e-10
        assert seen > 5

    def test_planted_wrong_t(self):
        d = te.load_design("28_2_3")
        with self.assertRaises(NondeterministicDetectorError):
            compile_source(te.build_circuit(d, "xz", tpattern=d.code.tdg ^ 1))

    def test_planted_wrong_sign(self):
        d = te.load_design("80_3_4") if "80_3_4" in MAIN else te.load_design("28_2_3")
        q = te.supp(d.code.hx[0])[0]
        bad = replace(d, code=replace(d.code, zfix=d.code.zfix ^ 1 << q))
        with self.assertRaises(SourceCircuitError):
            compile_source(te.build_circuit(bad, "xz"))

    def test_planted_twisted_check_unsigned(self):
        """T on every qubit of [[28,2,3]] twists the X checks; bare X checks must be refused."""
        d = te.load_design("28_2_3")
        with self.assertRaises(NondeterministicDetectorError):
            compile_source(te.build_circuit(d, "xz", tpattern=0))

    def test_planted_dropped_flag(self):
        d = te.load_design("15_1_3")
        zl = [z for z in (te.mask_of(t) for t in combinations(range(15), 3)) if d.code.z_class(z) == 1]
        a, b = next((a, b) for a, b in combinations(zl, 2) if not a & b)
        chk = te.Check(tuple(te.supp(a) + te.supp(b)), True)  # half of it is a logical Z: a bad hook
        e = replace(d, post=d.post + (chk,), post_seq=(), zz=())
        f = lambda drop: te.enumerate_faults(te.build_circuit(e, "deliver", drop_flags=drop), d.code, 1, detail=False).any_err[1]
        assert f(False) == 0 < f(True)

    def test_planted_encoder_and_reps(self):
        d = te.load_design("15_1_3")
        with self.assertRaises(SourceCircuitError):
            te.check_encoder(replace(d, layers=d.layers[:-1]))
        d2 = te.load_design("28_2_3")
        with self.assertRaises(SourceCircuitError):
            te.frame_rule(replace(d2, reps=d2.reps[::-1]))
        with self.assertRaises(SourceCircuitError):
            te.frame_rule(replace(d2, reps=(d2.reps[0], d2.reps[0])))

    def test_missing_check_gives_malignant_single(self):
        d = te.load_design("15_1_3")
        worst = []
        for j in range(len(d.post)):
            e = replace(d, post=d.post[:j] + d.post[j + 1:], post_seq=(), zz=())
            worst.append(te.enumerate_faults(te.build_circuit(e, "deliver"), d.code, 1, detail=False).any_err[1])
        assert min(worst) > 0  # the cover is minimal

    def test_merge_keeps_distance(self):
        for name in MAIN:
            with self.subTest(case=(name,)):
                d = te.load_design(name)
                m = te.merged_code(d.code, d.reps, 5)
                assert te.min_undetected(m.hx, m.lx, m.n, d.code.dz)["distance"] == d.code.dz
                gone = m.hx[1:] if name == "15_1_3" else None
                if gone:  # planted: losing an X check must show
                    assert te.min_undetected(gone, m.lx, m.n, 3)["distance"] < 3
                assert len(te.frame_rule(d)) == d.code.k

    def test_sampled_third_order_and_monte_carlo(self):
        d = te.load_design("15_1_3")
        c = te.build_circuit(d, "deliver")
        s = te.enumerate_faults(c, d.code, 2, detail=False)
        p, shots = 3e-3, 30000
        m = te.monte_carlo(c, d.code, p, shots, 7)
        t = te.sample_triples(c, d.code, 4000, 8)
        x = p / (1 - p)
        want = (1 - p) ** s.locations * (sum(float(a) * x ** i for i, a in enumerate(s.acc)) + t["acc3"][0] * x ** 3)
        assert abs(m["accepted"] / shots - want) < 5 * (want * (1 - want) / shots) ** 0.5 + 1e-3

    def test_first_order_brute_force(self):
        d = te.load_design("15_1_3")
        c = te.build_circuit(d, "deliver")
        comp = compile_source(c)
        acc = Fraction(0)
        for _, _, lst in te.locations(c, [15]):
            acc += Fraction(15 - sum(w for w, _ in lst), 15)
            acc += sum(Fraction(w, 15) * comp.evaluate([f]).acceptance for w, f in lst)
        self.assertEqual(acc, te.enumerate_faults(c, d.code, 1, detail=False).acc[1])

    def test_patch_half_of_two_qubit_faults(self):
        d = te.load_design("15_1_3")
        c = te.build_circuit(d, "deliver")
        got = []
        for kind, tick, lst in te.locations(c, [15]):
            pair = [op for op in c.ticks[tick].ops if op[0] == "CX" and 15 in op[1:]]
            anc = {q for op in pair for q in op[1:] if q != 15}
            if kind == "D2" and all(q in anc for _, f in lst for q, _ in f[1]):
                got.append(sum(w for w, _ in lst))
        self.assertEqual(got, [12, 12])  # 12 of 15 Paulis act on the ancilla

    def test_accepted_by_delivery_module(self):
        for name in MAIN:
            with self.subTest(case=name):
                self.assertEqual(te.to_block_spec(te.load_design(name)).n, te.load_design(name).code.n)

    def test_refusals(self):
        d = te.load_design("15_1_3")
        a, b = d.layers[0][0]
        with self.assertRaises(SourceCircuitError):  # a CNOT done twice in one layer, and undone in the next
            te.check_encoder(replace(d, layers=(((a, b), (a, b), (a, b)),) + (d.layers[0][1:],) + d.layers[1:]))
        d2 = te.load_design("63_11_3")
        zs = {}
        for v in (te.mask_of(t) for t in combinations(range(63), 3)):
            zs.setdefault(d2.code.z_class(v), []).append(v)
        i, j, x, y = next((i, j, x, y) for i, j in combinations(range(11), 2) for x in zs[1 << i] for y in zs[1 << j] if x & y)
        reps = list(d2.reps)
        reps[i], reps[j] = x, y
        with self.assertRaises(SourceCircuitError):
            te.frame_rule(replace(d2, reps=tuple(reps)))
        with self.assertRaises(SourceCircuitError):  # software Z that is a logical Z
            te.build_circuit(replace(d, code=replace(d.code, zfix=d.reps[0])), "xz")

    def test_sampled_third_order_against_exact(self):
        """Exact third order by inclusion-exclusion over location collisions, on the small circuit."""
        d = te.load_design("15_1_3")
        c = te.build_circuit(d, "xz")
        comp = compile_source(c)
        P, Q, R = {}, {}, {}
        for _, _, lst in te.locations(c, [15]):
            own = {}
            for w, f in lst + [(15 - sum(w for w, _ in lst), None)]:
                lab = comp.fault_label(f) if f else 0
                own[lab] = own.get(lab, 0) + w
            for tab, r in ((P, 1), (Q, 2), (R, 3)):
                cur = {0: 1}
                for _ in range(r):
                    nxt = {}
                    for x, u in cur.items():
                        for y, w in own.items():
                            nxt[x ^ y] = nxt.get(x ^ y, 0) + u * w
                    cur = nxt
                for x, u in cur.items():
                    tab[x] = tab.get(x, 0) + u
        by = {}
        for x, u in P.items():
            by.setdefault(x & comp.rigid_mask, []).append((x, u))
        left = {}
        for x, u in P.items():
            for y, v in P.items():
                left[x ^ y] = left.get(x ^ y, 0) + u * v
        for x, u in Q.items():
            left[x] = left.get(x, 0) - 3 * u
        tot = {}
        for x, u in left.items():
            for y, v in by.get(x & comp.rigid_mask, ()):
                tot[x ^ y] = tot.get(x ^ y, 0) + u * v
        for x, u in R.items():
            tot[x] = tot.get(x, 0) + 2 * u
        want = sum(u * comp.acceptance(x) for x, u in tot.items() if u) / 6 / 15 ** 3
        got, err = te.sample_triples(c, d.code, 6000, 8)["acc3"]
        self.assertLess(abs(got - float(want)), 5 * err)
        self.assertLess(err, 0.1 * float(want))


class Accounting(unittest.TestCase):
    def test_rates_of_a_binomial(self):
        s = te.FaultSums(2, [1, 2, 1], [0, 2, 1], [[0], [2], [1]])  # every fault accepted and wrong
        r = s.rates(0.3)
        self.assertAlmostEqual(r["acceptance"], 1, 12)
        self.assertAlmostEqual(r["any_output_error"], 1 - 0.7 ** 2, 12)

    def test_joint_error_is_inclusion_exclusion(self):
        d = te.load_design("28_2_3")
        s = te.enumerate_faults(te.build_circuit(d, "deliver"), d.code)
        self.assertGreater(s.joint[0][1], 0)
        self.assertEqual(s.joint[0][1], sum(s.group[2]) - s.any_err[2])

    def test_cost(self):
        d = te.load_design("15_1_3")
        c = te.build_circuit(d, "deliver")
        noisy, life = [t for t in c.ticks if t.noisy], {}
        for i, t in enumerate(noisy):
            for o in t.ops:
                for q in o[1:]:
                    if q != 15:  # the patch wire
                        life.setdefault(q, []).append(i)
        got = te.cost(c, d, "deliver")
        self.assertEqual((got["peak_qubits"], got["ticks"], got["cnots"], got["qubit_ticks"]), (19, 15, 41, 285))
        self.assertEqual(got["live_qubit_ticks"], sum(v[-1] - v[0] + 1 for v in life.values()))
        one = SourceCircuit(18, (Tick((("R", 16),)), Tick((("R", 17),))), (), ())
        got = te.cost(one, d, "deliver")  # two lives of one tick each, on one qubit
        self.assertEqual((got["peak_qubits"], got["ancilla_lives"], got["qubit_ticks"]), (16, 2, 32))

    def test_location_classes(self):
        d = te.load_design("15_1_3")
        c = te.build_circuit(d, "deliver")
        f = te.classify(c, 15)
        got = {(l.qubits[0] < 15, f(l.kind, l.tick, l.faults[0])) for l in fault_locations(c) if l.kind == "MEAS"}
        self.assertEqual(got, {(True, "readout"), (False, "post_check")})

    def test_first_contact_comes_first(self):
        for seed in range(5):
            d = te.schedule_post(te.load_design("28_2_3", "full"), random.Random(seed))
            k, seen = d.code.k, {}
            orders = [*d.zz[:k], *(x.order for x in d.post)]
            self.assertFalse(any(x.flag for x in d.post))
            for j, s in d.post_seq:
                if j < len(orders):
                    seen.setdefault(orders[j][s], j)
            for i, r in enumerate(d.reps):
                self.assertEqual({seen[q] for q in te.supp(r)}, {i})

    def test_x_verification_is_a_detector(self):
        d = te.load_design("15_1_3")
        v = replace(d, verify_x=(tuple(te.supp(d.code.hx[0])),))
        c = te.build_circuit(v, "xz")
        self.assertIn("v0", [x.name for x in c.detectors])
        self.assertEqual(compile_source(c).evaluate([]).infidelity, 0)

    def test_software_z_reaches_the_delivery_module(self):
        d = te.load_design("15_1_3")
        s = te.to_block_spec(replace(d, code=replace(d.code, zfix=d.reps[0])))
        self.assertEqual(s.zfix, d.reps[0])


if __name__ == "__main__":
    unittest.main()
