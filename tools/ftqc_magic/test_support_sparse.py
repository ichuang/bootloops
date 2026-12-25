"""Second exact method for `transversal_encoders` circuits: sparse state vector, phases kept as integers mod 8.

Every gate in these circuits (reset, CNOT, T, T^dagger, Pauli) maps a uniform superposition of basis states
with phases omega^e to another one, so the state is a list of bit strings and integer phases. X-basis
measurements are deferred to the end, where acceptance and fidelity are sums of overlaps. No stabilizer
algebra, no labels, nothing imported from the engine; it shares only the circuit container and the
meaning of a fault position. Works for all block sizes used (2^17 terms for [[63,11,3]]). Tests only.
"""

from __future__ import annotations

from itertools import product

import numpy as np

_W = np.exp(1j * np.pi / 4 * np.arange(8))


def _final(bits, ex, live_ids):
    """Information wires and an index table for the support."""
    M = bits.shape[1]
    r = int(np.log2(M))
    assert 1 << r == M
    piv, key, size = [], np.zeros(M, dtype=np.int64), 1
    for w in range(bits.shape[0]):
        if size == M:
            break
        k2 = key | bits[w].astype(np.int64) << len(piv)
        s2 = len(np.unique(k2))
        if s2 > size:
            piv.append(w)
            key, size = k2, s2
    assert size == M
    table = np.full(1 << len(piv), -1, dtype=np.int64)
    table[key] = np.arange(M)
    return piv, table


def simulate(circuit, faults, phase, groups):
    """(acceptance, [P(accept and group wrong)]). phase: monomial -> exponent of omega_8 of the output state."""
    ops = []
    for t in circuit.ticks:
        ops += [o for o in t.ops if o[0] not in ("T", "TDG")] + [o for o in t.ops if o[0] in ("T", "TDG")]
    at = {}
    for pos, paulis in faults:
        at.setdefault(pos, []).extend(paulis)
    # branch: (weight, bits list per wire id, ex, z-record dict)
    row: dict[int, int] = {}
    branches = [(1.0, np.zeros((0, 1), dtype=np.uint8), np.zeros(1, dtype=np.int64), {})]
    dead: set[int] = set()
    xrec: dict[int, int] = {}
    rec = 0

    def pauli(b, e, r, p):
        if p in "ZY":
            e = e + 4 * b[r]
        if p in "XY":
            b = b.copy()
            b[r] ^= 1
        return b, e

    for i in range(len(ops) + 1):
        for q, p in at.get(i, ()):
            if q in row and q not in dead:
                branches = [(w, *pauli(b, e, row[q], p), z) for w, b, e, z in branches]
        if i == len(ops):
            break
        op = ops[i]
        kd, q = op[0], op[1]
        new = []
        if kd in ("R", "RX"):
            assert q not in row
            row[q] = branches[0][1].shape[0]
        for w, b, e, z in branches:
            if kd == "R":
                new.append((w, np.vstack([b, np.zeros((1, b.shape[1]), np.uint8)]), e, z))
            elif kd == "RX":
                m = b.shape[1]
                b2 = np.hstack([b, b])
                new.append((w, np.vstack([b2, np.repeat(np.array([0, 1], np.uint8), m)[None]]), np.concatenate([e, e]), z))
            elif kd == "CX":
                b[row[op[2]]] ^= b[row[q]]
                new.append((w, b, e, z))
            elif kd in ("T", "TDG"):
                new.append((w, b, e + (1 if kd == "T" else -1) * b[row[q]].astype(np.int64), z))
            elif kd == "M":
                v = b[row[q]]
                for m in (0, 1):
                    s = v == m
                    c = int(s.sum())
                    if c:
                        new.append((w * c / len(v), b[:, s].copy(), e[s], {**z, rec: m}))
            elif kd == "MX":
                new.append((w, b, e, z))
            else:
                raise ValueError(kd)
        if kd == "MX":
            xrec[rec] = row[q]
        if kd in ("M", "MX"):
            rec += 1
            dead.add(q)
        branches = new
    acc, bad = 0.0, [0.0] * len(groups)
    k = len(circuit.outputs)
    for w, b, e, z in branches:
        proj, ok = [], True
        for d in circuit.detectors:
            zs = [r for r in d.records if r in z]
            xs = [xrec[r] for r in d.records if r not in z]
            assert not (zs and xs)
            if zs or not xs:
                ok &= (sum(z[r] for r in zs) + d.constant) % 2 == 0
            else:
                proj.append((xs, d.constant))
        if not ok:
            continue
        W, M = b.shape
        piv, table = _final(b, e, row)
        ref = b[:, 0].copy()

        def overlap(v, diag):
            """<psi| X^v D |psi>, D diagonal given as a complex array over the support."""
            tgt = b ^ v[:, None]
            key = np.zeros(M, dtype=np.int64)
            for j, r in enumerate(piv):
                key |= tgt[r].astype(np.int64) << j
            ix = table[key]
            if ix[0] < 0 or not np.array_equal(b[:, ix[0]], tgt[:, 0]):
                return 0.0
            return np.sum(diag * _W[(e - e[ix]) % 8]) / M
        elems = []
        for pick in product((0, 1), repeat=len(proj)):
            v, s = np.zeros(W, np.uint8), 0
            for on, (xs, c) in zip(pick, proj):
                if on:
                    v[xs] ^= 1
                    s ^= c
            elems.append((v, -1.0 if s else 1.0))
        one = np.ones(M)
        pa = sum(s * overlap(v, one) for v, s in elems).real / len(elems)
        acc += w * pa
        if pa < 1e-12:
            continue
        xl, zl = [], []
        for o in circuit.outputs:
            v = np.zeros(W, np.uint8)
            for q, p in o.x:
                assert p == "X"
                v[row[q]] ^= 1
            for r in o.x_records:
                v[xrec[r]] ^= 1
            xl.append(v)
            u = np.zeros(M, np.uint8)
            for q, p in o.z:
                assert p == "Z"
                u ^= b[row[q]]
            for r in o.z_records:
                u ^= z[r]
            zl.append(u)
        for gi, g in enumerate(groups):
            f = {}
            for y in product((0, 1), repeat=len(g)):
                val = dict(zip(g, y))
                f[y] = _W[sum(c for mono, c in phase if all(val.get(i, 0) for i in mono)) % 8]
            fid = 0.0
            for sh in product((0, 1), repeat=len(g)):
                tabl = np.array([f[tuple(a ^ s for a, s in zip(y, sh))] * np.conj(f[y])
                                 for y in product((0, 1), repeat=len(g))])
                idx = np.zeros(M, dtype=np.int64)
                for i in g:
                    idx = idx * 2 + zl[i]
                v0 = np.zeros(W, np.uint8)
                for i, s in zip(g, sh):
                    if s:
                        v0 ^= xl[i]
                diag = tabl[idx]
                fid += sum(s * overlap(v ^ v0, diag) for v, s in elems).real / len(elems)
            bad[gi] += w * (pa - fid / (1 << len(g)))
    return acc, bad
