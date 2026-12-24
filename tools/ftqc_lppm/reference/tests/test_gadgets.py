"""Gadget correctness against the independent sparse simulator (control P1-gadget).

Each test builds a tiny program, runs it on a random complex superposition of
I/O basis states under many random measurement records, and checks the output
equals the classical permutation applied coherently, up to a global phase.
A deliberately corrupted gadget must fail (planted corruption).
"""
from __future__ import annotations

import cmath
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from ftqc_lppm.reference.prog import P, Prog  # noqa: E402
from ftqc_lppm.reference.sim import Sim, fidelity_up_to_phase  # noqa: E402


def run_check(build, names, fn, trials=40, seed=1, corrupt=None):
    rng = random.Random(seed)
    worst = 1.0
    for _ in range(trials):
        io = {"R": list(names)}
        prog = Prog(io)
        qs = [prog.io[n] for n in names]
        build(prog, qs)
        comp = prog.finish("test", "test")
        if corrupt:
            corrupt(comp)
        n = len(names)
        keys = rng.sample(range(2 ** n), min(2 ** n, 5))
        amps = {k: complex(rng.gauss(0, 1), rng.gauss(0, 1)) for k in keys}
        nrm = sum(abs(a) ** 2 for a in amps.values()) ** 0.5
        amps = {k: a / nrm for k, a in amps.items()}
        sim = Sim(random.Random(rng.random()))
        sim.set_io_state(list(names), amps)
        sim.run(comp)
        out = sim.io_state(list(names))
        exp = {}
        for k, a in amps.items():
            r = fn(k)
            kk, ph = r if isinstance(r, tuple) else (r, 1)
            exp[kk] = exp.get(kk, 0) + a * ph
        worst = min(worst, fidelity_up_to_phase(exp, out))
    return worst


def bits(k, i):
    return (k >> i) & 1


def test_copy_and_uncopy():
    def build(p, q):
        t = p.copy_new(P(q[0], q[1], const=1))
        p.xor_into(q[2], P(t))
        p.uncopy(t, P(q[0], q[1], const=1))
    f = lambda k: k ^ ((bits(k, 0) ^ bits(k, 1) ^ 1) << 2)
    assert run_check(build, ["a", "b", "y"], f) > 1 - 1e-9


def test_xor_into():
    def build(p, q):
        p.xor_into(q[2], P(q[0], q[1]))
        p.xor_into(q[0], P(q[2], const=1))
    def f(k):
        k ^= (bits(k, 0) ^ bits(k, 1)) << 2
        k ^= (bits(k, 2) ^ 1) << 0
        return k
    assert run_check(build, ["a", "b", "y"], f) > 1 - 1e-9


def test_toffoli_into_with_parities_and_consts():
    def build(p, q):
        p.toffoli_into(q[3], P(q[0], q[1]), P(q[2], const=1))
        p.toffoli_into(q[0], P(q[3]), P(q[1], q[2]))
    def f(k):
        k ^= (((bits(k, 0) ^ bits(k, 1)) & (bits(k, 2) ^ 1)) << 3)
        k ^= ((bits(k, 3) & (bits(k, 1) ^ bits(k, 2))) << 0)
        return k
    assert run_check(build, ["a", "b", "c", "y"], f) > 1 - 1e-9


def test_overlapping_parities():
    def build(p, q):
        p.toffoli_into(q[2], P(q[0], q[1]), P(q[0]))
    f = lambda k: k ^ (((bits(k, 0) ^ bits(k, 1)) & bits(k, 0)) << 2)
    assert run_check(build, ["a", "b", "y"], f) > 1 - 1e-9


def test_and_chain_held_then_uncomputed():
    def build(p, q):
        w1 = p.and_new(P(q[0]), P(q[1]))
        w2 = p.and_new(P(w1), P(q[2]))
        p.xor_into(q[3], P(w2))
        p.unand(w2, P(w1), P(q[2]))
        p.unand(w1, P(q[0]), P(q[1]))
    f = lambda k: k ^ ((bits(k, 0) & bits(k, 1) & bits(k, 2)) << 3)
    assert run_check(build, ["a", "b", "c", "y"], f) > 1 - 1e-9


def test_controlled_pauli_string_with_phase():
    # c = a&b controls  (-1) * i^1 * X_y0 Y_y1 Z_y2  ==  -i * i * X_y0 X_y1 Z_y1 Z_y2 (Y = i X Z)
    def build(p, q):
        w = p.and_new(P(q[0]), P(q[1]))
        p.cz_multi(P(w), [q[3], q[4]])
        p.cx_multi(P(w), [q[2], q[3]])
        p.local(w, "Z")
        p.local(w, "S")
        p.unand(w, P(q[0]), P(q[1]))

    def f(k):
        if bits(k, 0) & bits(k, 1):
            ph = (-1) * 1j * ((-1) ** (bits(k, 3) ^ bits(k, 4)) if (bits(k, 3) + bits(k, 4)) else 1)
            ph = (-1) * 1j * ((-1) ** (bits(k, 3) + bits(k, 4)))
            return (k ^ (1 << 2) ^ (1 << 3), ph)
        return (k, 1)
    assert run_check(build, ["a", "b", "y0", "y1", "y2"], f) > 1 - 1e-9


def test_cx_multi_parity_const():
    def build(p, q):
        p.cx_multi(P(q[0], q[1], const=1), [q[2], q[3]])
    def f(k):
        c = bits(k, 0) ^ bits(k, 1) ^ 1
        return k ^ (c << 2) ^ (c << 3)
    assert run_check(build, ["a", "b", "y0", "y1"], f) > 1 - 1e-9


def test_planted_corruption_detected():
    def build(p, q):
        p.toffoli_into(q[2], P(q[0]), P(q[1]))
    f = lambda k: k ^ ((bits(k, 0) & bits(k, 1)) << 2)

    def corrupt(comp):  # drop every conditional Z fix-up
        for c in comp["cycles"]:
            c["pre_clif"] = [o for o in c.get("pre_clif", []) if o["gate"] != "Z"]
        for fr in comp["final_pauli_frame"].values():
            fr.pop("Z", None)
    assert run_check(build, ["a", "b", "y"], f, corrupt=corrupt) < 0.99


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
