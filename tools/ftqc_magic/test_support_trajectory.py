"""Third exact method, for multi-output deliveries: sparse state vector with immediate measurement.

The state is a sorted list of basis keys (one bit per wire) and complex amplitudes. X measurements merge
keys at once, so patches of distance 3 stay small. Free outcomes are drawn at random; the outcome that completes a
post-selected detector is forced to pass and its probability is multiplied into the acceptance. At the
end the logical Paulis of every output, with their recorded frame signs, give the joint law of the logical
classes. No stabilizer algebra and no labels; it shares the circuit container and the meaning of a
fault position with the engine. Tests only. Outputs: separate T states, or one CCZ state (k = 3).
"""

from __future__ import annotations

import heapq
from collections import defaultdict
from dataclasses import replace
from itertools import product

import numpy as np

from .transversal_source import SourceCircuit, Tick, op_qubits

_W = np.exp(1j * np.pi / 4)
MAX_TERMS = 1 << 24


def reorder(c: SourceCircuit):
    """Same circuit in an order that completes one measurement at a time, on reused wires, and a function that
    moves a fault to it: each Pauli goes right before the next operation on its qubit."""
    ops = c.flat_ops()
    prev, last, cut = [set() for _ in ops], {}, []
    for i, o in enumerate(ops):
        for q in op_qubits(o):
            if q in last:
                prev[i].add(last[q])
            last[q] = i
        if o[0] in ("T", "TDG"):
            cut.append(i)
    order, done = [], set()

    def need(target):
        stack, todo = [target], set()
        while stack:
            i = stack.pop()
            if i in todo or i in done:
                continue
            todo.add(i)
            stack += prev[i]
        return todo

    def finish(target):
        for i in sorted(need(target)):
            done.add(i)
            order.append(i)
    before = set()
    for i in cut:
        finish(max(prev[i]))
        before |= prev[i]
    for i in cut:
        finish(i)
    assert max(order.index(i) for i in cut) - min(order.index(i) for i in cut) == len(cut) - 1
    left = {i for i, o in enumerate(ops) if o[0] in ("M", "MX")} - done
    while left:  # next the measurement that opens the fewest |+> qubits, then the one with the fewest operations
        cost = {i: (sum(ops[j][0] == "RX" for j in n), len(n), i) for i in left for n in (need(i),)}
        best = min(left, key=cost.get)
        finish(best)
        left -= done
    for i in range(len(ops)):
        finish(i)
    recs = [i for i, o in enumerate(ops) if o[0] in ("M", "MX")]
    old = {i: r for r, i in enumerate(recs)}
    new, wire, free, count, ticks, where = {}, {}, [], 0, [], {}
    on = defaultdict(list)  # qubit -> its operations, original order
    for i, o in enumerate(ops):
        for q in op_qubits(o):
            on[q].append(i)
    at_op = {}
    run = []
    for pos, i in enumerate(order):
        o = ops[i]
        where[i] = pos
        if o[0] in ("R", "RX"):
            if not free:
                heapq.heappush(free, count)
                count += 1
            wire[o[1]] = heapq.heappop(free)
        w = (o[0], *(wire[q] for q in op_qubits(o)))
        at_op[i] = {q: wire[q] for q in op_qubits(o)}
        if i in cut:
            run.append(w)
            if len(run) == len(cut):
                ticks.append(Tick(tuple(run), True))
            continue
        ticks.append(Tick((w,), True))
        if o[0] in ("M", "MX"):
            new[old[i]] = len(new)
            heapq.heappush(free, wire[o[1]])
    fix = lambda rs: tuple(new[r] for r in rs)
    dets = tuple(replace(d, records=fix(d.records)) for d in c.detectors)
    outs = tuple(replace(o, x=tuple((wire[q], p) for q, p in o.x), z=tuple((wire[q], p) for q, p in o.z),
                         x_records=fix(o.x_records), z_records=fix(o.z_records)) for o in c.outputs)

    def move(fault):
        pos, out = fault[0], []
        for q, p in fault[1]:
            nxt = next((i for i in on[q] if i >= pos), None)
            if nxt is None:
                if ops[on[q][-1]][0] not in ("M", "MX"):
                    out.append((len(ops), ((wire[q], p),)))
            elif ops[nxt][0] not in ("R", "RX"):
                out.append((where[nxt], ((at_op[nxt][q], p),)))
        return out
    return SourceCircuit(count, tuple(ticks), dets, outs, c.name + "_reordered"), move


def simulate(c: SourceCircuit, faults, rng: np.random.Generator, ccz: bool = False):
    """(acceptance, {class tuple: P(accept and class)}, fired recorded detectors, largest number of terms)."""
    ops = c.flat_ops()
    at = defaultdict(list)
    for pos, paulis in faults:
        at[pos] += list(paulis)
    ends = defaultdict(list)
    for j, d in enumerate(c.detectors):
        if d.postselect:
            ends[max(d.records)].append(j)
    key, amp = np.zeros(1, dtype=np.uint64), np.ones(1, dtype=complex)
    one, rec, prob, big = np.uint64(1), [], 1.0, 1
    bit = lambda q: (key >> np.uint64(q)) & one
    for i in range(len(ops) + 1):
        for q, p in at.get(i, ()):
            if p in "ZY":
                amp = amp * (1 - 2.0 * bit(q))
            if p in "XY":
                key = key ^ (one << np.uint64(q))
        if i == len(ops):
            break
        kd, q = ops[i][0], ops[i][1]
        if kd == "RX":
            key, amp = np.concatenate([key, key | one << np.uint64(q)]), np.concatenate([amp, amp]) / np.sqrt(2)
        elif kd == "CX":
            key = key ^ bit(q) << np.uint64(ops[i][2])
        elif kd in ("T", "TDG"):
            amp = amp * np.where(bit(q) == one, _W if kd == "T" else _W.conjugate(), 1)
        elif kd in ("M", "MX"):
            b = bit(q)
            if kd == "MX":
                low = key & ~(one << np.uint64(q))
                u, inv = np.unique(low, return_inverse=True)
                parts = [np.bincount(inv, (amp * s).real, len(u)) + 1j * np.bincount(inv, (amp * s).imag, len(u))
                         for s in (1.0, 1 - 2.0 * b)]
                cand = [(u, v / np.sqrt(2)) for v in parts]
            else:
                cand = [(key[b == m] & ~(one << np.uint64(q)), amp[b == m]) for m in (0, 1)]
            w = [float((abs(a) ** 2).sum()) for _, a in cand]
            want = {(sum(rec[r] for r in c.detectors[j].records if r < len(rec)) + c.detectors[j].constant) % 2 for j in ends.get(len(rec), ())}
            if len(want) == 2:
                return 0.0, {}, None, big
            m = want.pop() if want else int(rng.random() * (w[0] + w[1]) > w[0])
            if ends.get(len(rec)):
                prob *= w[m]
            if w[m] < 1e-12:
                return 0.0, {}, None, big
            key, amp = cand[m]
            keep = abs(amp) > 1e-10
            key, amp = key[keep], amp[keep] / np.sqrt(w[m])
            rec.append(m)
        elif kd != "R":
            raise ValueError(kd)
        big = max(big, len(key))
        if big > MAX_TERMS:
            raise MemoryError(f"{big} terms")
    k = len(c.outputs)
    sx = [(-1) ** sum(rec[r] for r in o.x_records) for o in c.outputs]
    sz = [(-1) ** sum(rec[r] for r in o.z_records) for o in c.outputs]
    xm = [np.uint64(sum(1 << q for q, _ in o.x)) for o in c.outputs]
    zq = [[q for q, _ in o.z] for o in c.outputs]

    def zbar(st, i):
        v = st[1] * sz[i]
        for q in zq[i]:
            v = v * (1 - 2.0 * ((st[0] >> np.uint64(q)) & one))
        return st[0], v

    def stab(st, i):
        """Clifford stabilizer of the ideal output: (X + iXZ)/sqrt 2 for T, X_i CZ_jl for CCZ."""
        if ccz:
            a, b = (x for x in range(3) if x != i)
            za, zb = zbar(st, a), zbar(st, b)
            v = (st[1] + za[1] + zb[1] - zbar(za, b)[1]) / 2
        else:
            v = (st[1] + 1j * zbar(st, i)[1]) / np.sqrt(2)
        return st[0] ^ xm[i], v * sx[i]

    o = np.argsort(key)
    key, amp = key[o], amp[o]
    vals = {}
    for s in product((0, 1), repeat=k):
        st = (key, amp)
        for i in range(k):
            st = stab(st, i) if s[i] else st
        pos = np.minimum(np.searchsorted(key, st[0]), len(key) - 1)
        v = (np.conj(amp[pos]) * st[1] * (key[pos] == st[0])).sum()
        assert abs(v.imag) < 1e-9
        vals[s] = float(v.real)
    law = {cl: prob * sum((-1) ** sum(a & b for a, b in zip(cl, s)) * v for s, v in vals.items()) / 2 ** k
           for cl in product((0, 1), repeat=k)}
    fired = frozenset(j for j, d in enumerate(c.detectors) if not d.postselect and (sum(rec[r] for r in d.records) + d.constant) % 2)
    return prob, law, fired, big
