"""Known-answer, oracle and refusal tests for transversal_source.

Run: python -m unittest ftqc_magic.test_transversal_source   (about 10 s; needs NumPy)
"""

import random
import unittest
from collections import Counter
from dataclasses import replace
from fractions import Fraction as Fr
from itertools import product

from . import cultivate as cu
from .rings import QSqrt2
from .test_support_statevector import simulate
from .transversal_delivery import fault_table
from .transversal_source import (Detector, EncodedPhaseBlock, IncompleteSectorError, NondeterministicDetectorError,
                                 Output, SourceCircuit, SourceCircuitError, Tick, compile_source,
                                 evaluate_fault_configuration, fault_locations, z4_gauss_sum)
from .transversal_source_examples import Builder, _check, css_source, cube_code, rm15_code, standard_cases

CASES = standard_cases()
FACE = [v for v in range(8) if v & 1]


def t_positions(c):
    ops = c.flat_ops()
    idx = [i for i, o in enumerate(ops) if o[0] in ("T", "TDG")]
    return idx[0], idx[-1] + 1


def xs(pos, qs):
    return (pos, tuple((q, "X") for q in qs))


class Known(unittest.TestCase):
    """T1 table of the campaign's S2_SPEC.md, computed by hand before the code existed."""

    def check(self, name, faults, acc, inf):
        got = evaluate_fault_configuration(CASES[name][0], faults)
        self.assertEqual(got[:2], (acc, inf))

    def test_t1(self):
        for name in ("cube832_r1", "cube832_r2", "rm15_r1", "rm15_r1_sfix"):
            a, b = t_positions(CASES[name][0])
            self.check(name, [], 1, 0)
            for q in (0, 3, 7):
                self.check(name, [xs(a, [q])], 0, None)
                self.check(name, [xs(b, [q])], 0, None)
                self.check(name, [xs(a, [q]), xs(b, [q])], Fr(1, 2), 0)
        a, b = t_positions(CASES["cube832_r1"][0])
        self.check("cube832_r1", [xs(a, FACE)], 1, 0)
        self.check("cube832_r1", [xs(b, FACE)], 1, Fr(3, 4))
        self.check("cube832_r1", [xs(a, FACE), xs(b, FACE)], 1, Fr(3, 4))
        a, b = t_positions(CASES["rm15_r1"][0])
        self.check("rm15_r1", [xs(b, range(15))], 1, Fr(1, 2))
        self.check("rm15_r1", [xs(b, range(7, 15))], 1, 0)  # an X stabilizer
        self.check("rm15_r1", [xs(b, range(7))], 1, Fr(1, 2))

    def test_proxy(self):
        c = CASES["cube832_r1"][0]
        a, b = t_positions(c)
        cc = compile_source(c)
        p = cc.proxy_label(cc.label([xs(a, FACE), xs(b, FACE)]))
        self.assertEqual((p.acceptance, p.error_any_pauli, p.radical_dim), (Fr(1, 2), Fr(3, 4), 1))
        p = cc.proxy_label(cc.label([xs(b, FACE)]))
        self.assertEqual((p.error_any_pauli, p.error_z_only), (1, 0))

    def test_proxy_is_the_average_over_z_patterns(self):
        c = CASES["cube832_r1_sector"][0]  # an output Zbar times the X check: Z patterns flip it
        z = tuple((q, "Y" if q < 2 else "X") for q in range(8))
        mixed = replace(c, outputs=(replace(c.outputs[0], z=z),) + c.outputs[1:])
        for c in (mixed, *(CASES[x][0] for x in ("cube832_r1_sector", "cube832_delivery", "rm15_r1"))):
            cc = compile_source(c)
            rng = random.Random(4)
            fl = [f for l in fault_locations(c) for f in l.faults]
            seen = 0
            while seen < 40:
                lab = cc.label(rng.sample(fl, 2))
                A, d, e, f = cc.split(lab)
                if not A or A.bit_count() > 8:
                    continue
                seen += 1
                qs = [i for i in range(cc.n) if A >> i & 1]
                acc = bad = badz = 0
                for w in product((0, 1), repeat=len(qs)):
                    l2 = lab
                    for q, y in zip(qs, w):
                        if y:
                            l2 ^= cc.label_of_cut_pauli(0, 1 << cc._cut["dqubits"][q], True)
                    _, d2, e2, f2 = cc.split(l2)
                    if not d2 & cc._cut["post"]:
                        acc += 1
                        bad += bool(e2 or f2)
                        badz += bool(f2)
                p = cc.proxy_label(lab)
                self.assertEqual(p.acceptance, Fr(acc, 1 << len(qs)))
                if acc:
                    self.assertEqual((p.error_any_pauli, p.error_z_only), (Fr(bad, acc), Fr(badz, acc)))

    def test_logical_state(self):
        r = QSqrt2(Fr(0), Fr(1, 2))
        cc = compile_source(CASES["rm15_r1"][0])
        self.assertEqual([cc.logical_expectation(*p) for p in ((1, 0), (1, 1), (0, 1))], [r, r, QSqrt2.from_int(0)])
        cc = compile_source(CASES["rm15_r1_sfix"][0])  # omega^5: -(X+Y)/sqrt2
        self.assertEqual([cc.logical_expectation(*p) for p in ((1, 0), (1, 1))], [-r, -r])
        cc = compile_source(CASES["cube832_r1"][0])  # X1 CZ23 stabilizes |CCZ>
        got = [cc.logical_expectation(1, z) for z in (0, 2, 4, 6, 1)]
        self.assertEqual(got, [QSqrt2(Fr(1, 2)), QSqrt2(Fr(1, 2)), QSqrt2(Fr(1, 2)), QSqrt2(Fr(-1, 2)), QSqrt2(Fr(0))])

    def test_gauss_sum(self):
        rng = random.Random(0)
        for _ in range(400):
            m = rng.randrange(6)
            l = [rng.randrange(4) for _ in range(m)]
            q = [0] * m
            for i in range(m):
                for j in range(i):
                    if rng.random() < 0.5:
                        q[i] |= 1 << j
                        q[j] |= 1 << i
            s = sum(1j ** ((sum(a * b for a, b in zip(l, y)) + 2 * sum(y[i] * y[j] for i in range(m) for j in range(i)
                                                                      if q[i] >> j & 1)) % 4) for y in product((0, 1), repeat=m))
            g = z4_gauss_sum(l, q)
            v = 0 if g is None else 2 ** (g[0] / 2) * complex(2 ** -0.5, 2 ** -0.5) ** g[1]
            self.assertLess(abs(s - v), 1e-9)


class Oracle(unittest.TestCase):
    def compare(self, c, ph, cc, F):
        r, o, ideal = cc.evaluate(F), simulate(c, F, ph), float(cc.ideal_acceptance)
        self.assertLess(abs(float(r.acceptance) * ideal - o["acceptance"]), 1e-9, F)
        mine = {s.flips: s for s in r.sectors}
        for fl in set(mine) | set(o["joint_sectors"]):
            for k in range(1 << cc.k):
                a = float(mine[fl].class_probability(k)) * ideal if fl in mine else 0.0
                b = o["joint_sectors"][fl][k] if fl in o["joint_sectors"] else 0.0
                self.assertLess(abs(a - b), 1e-9, (F, fl, k))
        if r.acceptance:
            cls = o["joint_classes"] / o["acceptance"]
            self.assertLess(abs(float(r.infidelity) - 1 + cls[0]), 1e-9)
            for i, p in enumerate(r.per_output):
                self.assertLess(abs(float(p) - sum(cls[x] for x in range(1 << cc.k) if x >> i & 1)), 1e-9)
        return r

    def test_sampled_faults(self):
        for name, (c, ph) in CASES.items():
            cc, rng = compile_source(c), random.Random(name)
            locs = fault_locations(c)
            got = 0
            while got < (12 if name == "cube832_delivery" else 60):
                F = tuple(rng.choice(l.faults) for l in rng.sample(locs, rng.randrange(1, 4)))
                if cc.label(F) & cc.rigid_mask == 0:
                    got += 1
                    self.compare(c, ph, cc, F)

    def test_large_coherent_errors(self):
        """X on a random subset before T and the same subset (times X stabilizers and logicals) after."""
        for name, count in (("cube832_r1", 150), ("cube832_r1_sector", 100), ("cube832_r1_feedforward", 25), ("rm15_r1", 60),
                            ("rm15_r1_sfix", 60)):
            c, ph = CASES[name]
            code = cube_code() if name.startswith("cube") else rm15_code()
            cc, rng = compile_source(c), random.Random(name + "c")
            a, b = t_positions(c)
            accepted = 0
            for _ in range(count):
                x = rng.getrandbits(code["n"]) & (rng.getrandbits(code["n"]) | rng.getrandbits(code["n"]))
                y = x
                for h in code["hx"] + code["lx"]:
                    y ^= h * rng.getrandbits(1)
                z = rng.getrandbits(code["n"]) & rng.getrandbits(code["n"]) & rng.getrandbits(code["n"])
                bits = lambda m, p: tuple((q, p) for q in range(code["n"]) if m >> q & 1)
                r = self.compare(c, ph, cc, [(a, bits(x, "X")), (b, bits(y, "X")), (b, bits(z, "Z"))])
                accepted += r.acceptance > 0
            self.assertGreater(accepted, count // 10)

    def test_signs_in_the_radical(self):
        """Bell pair beside the output: |01>+|10> under T T (negative ZZ) and |00>+|11> under T TDG."""
        for flip, second in ((1, "T"), (0, "TDG")):
            t = [Tick((("RX", 0), ("R", 1), ("RX", 2))), Tick((("CX", 0, 1),)), Tick((("X" if flip else "I", 1),)),
                 Tick((("T", 0), (second, 1), ("T", 2)))]
            for kind, reset, meas in (("X", "RX", "MX"), ("Z", "R", "M")):
                t.append(Tick(((reset, 3),)))
                t += [Tick((("CX", 3, q) if kind == "X" else ("CX", q, 3),)) for q in (0, 1)]
                t.append(Tick(((meas, 3),)))
            c = SourceCircuit(4, tuple(t), (Detector((0,)), Detector((1,), constant=flip)), (Output(((2, "X"),), ((2, "Z"),)),))
            cc = compile_source(c)
            a, b = t_positions(c)
            r = self.compare(c, {(0,): 1}, cc, [xs(a, (0, 1)), xs(b, (0, 1))])
            self.assertEqual((r.acceptance, r.infidelity), (1, 0))
            for p, q in product("IXYZ", repeat=2):
                for u, v in product("IXYZ", repeat=2):
                    w = lambda s: tuple((i, x) for i, x in enumerate(s) if x != "I")
                    self.compare(c, {(0,): 1}, cc, [(a, w(p + q)), (b, w(u + v))])

    def test_projective_parity_flips(self):
        c, ph = CASES["cube832_r1_projective"]
        cc = compile_source(c)
        first = [i for i, o in enumerate(c.flat_ops()) if o[0] == "RX"]
        self.assertEqual(cc.evaluate([xs(first[0] + 1, [0])]).acceptance, 1)  # |+> does not see X
        fl = [f for l in fault_locations(c) for f in l.faults if l.tick < 20]
        for f in random.Random(2).sample(fl, 150):
            self.compare(c, ph, cc, [f])

    def test_decoder_is_a_logical_correction(self):
        c, _ = CASES["cube832_r1"]
        cc = compile_source(c)
        _, b = t_positions(c)
        r = cc.evaluate([xs(b, FACE)], decoder=lambda s: (1, 0))
        self.assertEqual((r.acceptance, r.infidelity), (1, 0))
        r = cc.evaluate([], decoder=lambda s: (0, 0b100))
        self.assertEqual(r.per_output, (0, 0, 1))

    def test_encoded_block_is_algorithm_1(self):
        code = cu.colour_code_7_1_3_data()
        m = lambda qs: sum(1 << q for q in qs)
        blk = EncodedPhaseBlock(7, code["hx"], code["hz"], code["lx"], code["lz"], m(code["L_part"]), m(code["S_part"]), (1,))
        for p in range(0, 1 << 14, 5):
            x, z = p & 127, p >> 7
            e = cu.propagate_pauli_across_t_layer(7, x, z, code["L_part"], code["S_part"])
            k = cu.clifford_error_acceptance_prob(code["encoder"], code["encoder_dag"], e, 1, code["t_logical_alpha"])
            r = blk.evaluate((x, z))
            self.assertEqual((k.a, k.b), (r.acceptance, 0))
            if r.acceptance:
                self.assertEqual(1 - r.infidelity, cu.colour_code_t_conditional_fidelity(e))
        lx = (127, 0)
        self.assertEqual(blk.evaluate((0, 0), lx).infidelity, Fr(1, 2))


class Refusals(unittest.TestCase):
    def test_wrong_t_and_wrong_fix(self):
        for name, frm, to in (("rm15_r1", "TDG", "T"), ("rm15_r1_sfix", "S", "SDG"), ("cube832_r1", "T", "TDG")):
            c = CASES[name][0]
            done = False
            ticks = []
            for t in c.ticks:
                ops = []
                for o in t.ops:
                    if o[0] == frm and not done:
                        o, done = (to, o[1]), True
                    ops.append(o)
                ticks.append(Tick(tuple(ops), t.noisy))
            with self.assertRaises(NondeterministicDetectorError):
                compile_source(replace(c, ticks=tuple(ticks)))

    def test_wrong_constant(self):
        c = CASES["cube832_r1"][0]
        d = (replace(c.detectors[0], constant=1),) + c.detectors[1:]
        with self.assertRaises(NondeterministicDetectorError):
            compile_source(replace(c, detectors=d))

    def test_incomplete(self):
        c = CASES["cube832_r1"][0]
        cc = compile_source(replace(c, detectors=()))  # nothing fixes X^8
        self.assertEqual(cc.acceptance(0), 1)
        with self.assertRaises(IncompleteSectorError):
            cc.evaluate([])

    def test_two_t_ticks_and_eigenstate_output(self):
        two = SourceCircuit(1, (Tick((("RX", 0),)), Tick((("T", 0),)), Tick((("T", 0),))), (), (Output(((0, "X"),), ((0, "Z"),)),))
        with self.assertRaises(SourceCircuitError):
            compile_source(two)
        zero = SourceCircuit(2, (Tick((("R", 0), ("RX", 1))), Tick((("T", 0), ("T", 1)))), (), (Output(((0, "X"),), ((0, "Z"),)),))
        with self.assertRaises(SourceCircuitError):
            compile_source(zero)

    def test_conditional_pauli_on_a_t_qubit_in_the_t_tick(self):
        t = (Tick((("RX", 0), ("RX", 1))), Tick((("M", 1),)), Tick((("T", 0), ("CX_REC", 0, 0))))
        with self.assertRaisesRegex(SourceCircuitError, "overlap"):
            compile_source(SourceCircuit(2, t, (), (Output(((0, "X"),), ((0, "Z"),)),)))

    def test_completeness_counts_products(self):
        t = (Tick((("RX", 0), ("RX", 1), ("RX", 2))), Tick((("CX", 1, 2),)), Tick((("T", 0),)))
        o = tuple(Output(((q, "X"),), ((q, "Z"),)) for q in (0, 2))
        cc = compile_source(SourceCircuit(3, t, (), o))
        self.assertEqual((cc.evaluate([]).infidelity, cc.evaluate([(3, ((2, "Z"),))]).per_output), (0, (0, 1)))

    def test_bad_inputs(self):
        c = CASES["cube832_r1"][0]
        with self.assertRaises(SourceCircuitError):
            compile_source(replace(c, detectors=(Detector((-1,)),)))
        with self.assertRaises(SourceCircuitError):
            compile_source(c).label([(3, ((99, "X"),))])
        for pos in (-3, 99999, 3.5):
            with self.assertRaises(SourceCircuitError):
                compile_source(c).label([(pos, ((0, "X"),))])
        q = cube_code()
        good = (8, tuple(q["hx"]), tuple(q["hz"][:4]), tuple(q["lx"]), tuple(q["lz"]), 0b10010110, 0b01101001, (1, 0, -1))
        with self.assertRaises(SourceCircuitError):
            EncodedPhaseBlock(*good).evaluate((1 << 8, 0))
        for i, v in ((4, good[4][::-1]), (1, ()), (6, 1 << 1), (6, 1 << 9), (7, (1,))):
            with self.assertRaises(SourceCircuitError):
                EncodedPhaseBlock(*good[:i], v, *good[i + 1:])

    def test_projective_rate(self):
        self.assertEqual(evaluate_fault_configuration(CASES["cube832_r1_projective"][0], [])[:2], (Fr(1, 16), 0))

    def test_dropped_flag_is_seen(self):
        c = CASES["cube832_r1_flag"][0]
        d = tuple(x for x in c.detectors if not x.name.endswith("f"))
        full, less = compile_source(c), compile_source(replace(c, detectors=d + (Detector(c.detectors[0].records, False),)))
        mal = lambda cc: sum(bool(cc.evaluate([f]).infidelity) for l in fault_locations(c) for f in l.faults)
        self.assertGreater(mal(less), mal(full))

    def test_locations(self):
        c = CASES["cube832_r1"][0]
        live, want, busy_total = set(), 0, 0
        for t in c.ticks:
            for o in t.ops:
                if o[0] in ("R", "RX"):
                    live.add(o[1])
            if t.noisy:
                want += len(live)
            busy_total += t.noisy * sum(o[0] in ("CX", "CZ") for o in t.ops)
            for o in t.ops:
                if o[0] in ("M", "MX"):
                    live.discard(o[1])
        locs = fault_locations(c)
        self.assertEqual(sum(len(l.qubits) for l in locs), want)
        self.assertEqual(sum(l.kind == "D2" for l in locs), busy_total)
        self.assertTrue(all(len(l.faults) == {"D1": 3, "IDLE": 3, "D2": 15, "RESET": 1, "MEAS": 1}[l.kind] for l in locs))


class Interface(unittest.TestCase):
    """Rules of the circuit container that the oracle cases do not reach."""

    def test_y_output(self):
        t = (Tick((("RX", 0),)), Tick((("T", 0),)))
        c = compile_source(SourceCircuit(1, t, (), (Output(((0, "Y"),), ((0, "Z"),)),)))
        self.assertEqual(c.logical_expectation(1, 0), QSqrt2(Fr(0), Fr(1, 2)))  # <Y> of T|+>

    def test_refused_circuits(self):
        z = Output(((0, "X"),), ((0, "Z"),))
        prep = Tick((("RX", 0), ("RX", 1)))
        for r in (-1, 1):  # only record 0 exists
            t = (prep, Tick((("M", 1),)), Tick((("CX_REC", r, 0),)), Tick((("T", 0),)))
            with self.assertRaisesRegex(SourceCircuitError, "not yet measured"):
                compile_source(SourceCircuit(2, t, (), (z,)))
        t = (prep, Tick((("T", 0), ("T", 1))))
        with self.assertRaisesRegex(SourceCircuitError, "Pauli relations"):
            compile_source(SourceCircuit(2, t, (), (Output(((0, "X"),), ((1, "Z"),)),)))
        t += (Tick((("MX", 1),)),)
        with self.assertRaisesRegex(SourceCircuitError, "pre-T"):
            compile_source(SourceCircuit(2, t, (Detector((0,), projective=True),), (z,)))

    def test_sector_cap(self):
        c = CASES["cube832_r1_sector"][0]
        cc, (a, _) = compile_source(replace(c, detectors=tuple(replace(d, postselect=False) for d in c.detectors))), t_positions(c)
        lab = cc.label([xs(a, [0])])
        self.assertGreater(len(cc.evaluate_label(lab).sectors), 1)
        with self.assertRaisesRegex(SourceCircuitError, "exceed the cap"):
            cc.evaluate_label(lab, decoder=lambda flips: (0, 0), max_sectors=1)

    def test_labels_of_both_modules_agree_on_every_gate(self):
        t = (Tick((("RX", 0), ("RX", 1), ("RX", 2))), Tick((("CZ", 0, 1), ("S", 2))), Tick((("CX", 1, 2), ("H", 0))),
             Tick((("H", 0),)), Tick((("T", 0), ("T", 1), ("TDG", 2))), Tick((("SDG", 0), ("H", 1))),
             Tick((("CZ", 0, 2),)), Tick((("H", 1), ("S", 2))), Tick((("CZ", 1, 2), ("S", 0))))
        c = SourceCircuit(3, t, (), tuple(Output(((q, "X"),), ((q, "Z"),)) for q in range(3)))
        cc, tab = compile_source(c), fault_table(c)
        self.assertEqual(Counter(tab.labels), Counter(cc.fault_label(f) for l in fault_locations(c) for f in l.faults))


class Examples(unittest.TestCase):
    def test_rounds_flags_and_ideal_round(self):
        for rounds in (1, 2):
            c = css_source(cube_code(), rounds)[0]
            self.assertEqual(len(c.detectors), 5 * (rounds + 1))
            self.assertFalse(c.ticks[-1].noisy)
        b = Builder()
        _check(b, "X", 0b1111, 4, "x", flag=5)
        cx = [o[2] for ops, _ in b.ticks for o in ops if o[0] == "CX"]
        self.assertEqual(cx, [0, 5, 1, 2, 5, 3])  # the flag brackets all but the first and last contact

    def test_feed_forward_waits_for_its_record(self):
        c, rec, seen = CASES["cube832_r1_feedforward"][0], [], 0
        for i, t in enumerate(c.ticks):
            for o in t.ops:
                if o[0] in ("CX_REC", "CZ_REC"):
                    self.assertLess(rec[o[1]], i)
                    seen += 1
            rec += [i for o in t.ops if o[0] in ("M", "MX")]
        self.assertGreater(seen, 0)


if __name__ == "__main__":
    unittest.main()
