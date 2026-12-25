"""Independent dense oracle for `transversal_source` (complex128; tests only, never a certificate).

Shares with the engine only the circuit container (ticks, fault positions, detector and output
fields). It applies every gate, T gate, fault and measurement to a state vector, branches on every
measurement outcome, and reads the output through logical Pauli expectations against a target
state written as an explicit vector. It does no stabilizer algebra and imports nothing from the engine.
"""

from __future__ import annotations

from itertools import product

import numpy as np

_W = np.exp(1j * np.pi / 4)
_PRUNE = 1e-13
_DIAG = {"Z": -1, "S": 1j, "SDG": -1j, "T": _W, "TDG": _W.conjugate()}


def _view(psi: np.ndarray, q: int) -> np.ndarray:
    return psi.reshape(-1, 2, 1 << q)


def _gate1(psi: np.ndarray, kind: str, q: int) -> np.ndarray:
    v = _view(psi, q)
    if kind in _DIAG:
        out = v.copy()
        out[:, 1] *= _DIAG[kind]
    elif kind == "X":
        out = v[:, ::-1].copy()
    elif kind == "Y":
        out = np.stack([-1j * v[:, 1], 1j * v[:, 0]], axis=1)
    elif kind == "H":
        out = np.stack([v[:, 0] + v[:, 1], v[:, 0] - v[:, 1]], axis=1) * np.sqrt(0.5)
    elif kind == "I":
        return psi
    else:
        raise ValueError(kind)
    return out.reshape(-1)


def _gate2(psi: np.ndarray, kind: str, a: int, b: int) -> np.ndarray:
    hi, lo = max(a, b), min(a, b)
    out = psi.copy()
    v = out.reshape(-1, 2, 1 << (hi - lo - 1), 2, 1 << lo)
    if kind == "CZ":
        v[:, 1, :, 1] *= -1
    elif kind == "CX" and a == hi:
        v[:, 1] = v[:, 1][:, :, ::-1].copy()
    elif kind == "CX":
        v[:, :, :, 1] = v[:, ::-1, :, 1].copy()
    else:
        raise ValueError(kind)
    return out


def target_vector(k: int, phase: dict) -> np.ndarray:
    """sum_x omega^(phase polynomial at x) |x> / sqrt(2^k), x_i = bit i."""
    v = np.zeros(1 << k, dtype=complex)
    for x in range(1 << k):
        v[x] = _W ** (sum(c for mono, c in phase.items() if all(x >> i & 1 for i in mono)) % 8)
    return v / np.sqrt(1 << k)


def simulate(circuit, faults, phase: dict) -> dict:
    """acceptance, joint class probabilities (accept and class c) and joint sector law."""
    ops = []
    for t in circuit.ticks:
        ops += [o for o in t.ops if o[0] not in ("T", "TDG")] + [o for o in t.ops if o[0] in ("T", "TDG")]
    at: dict[int, list] = {}
    for pos, paulis in faults:
        at.setdefault(pos, []).extend(paulis)
    det_done: dict[int, list[int]] = {}
    for j, d in enumerate(circuit.detectors):
        det_done.setdefault(max(d.records), []).append(j)
    psi0 = np.zeros(1 << circuit.num_qubits, dtype=complex)
    psi0[0] = 1
    branches = [(psi0, ())]
    live: set[int] = set()
    for i in range(len(ops) + 1):
        for q, p in at.get(i, ()):
            if q in live:
                branches = [(_gate1(s, p, q), r) for s, r in branches]
        if i == len(ops):
            break
        op = ops[i]
        kind = op[0]
        if kind in ("R", "RX"):
            if op[1] in live:
                raise ValueError("oracle needs a measurement before a reset")
            live.add(op[1])
            if kind == "RX":
                branches = [(_gate1(s, "H", op[1]), r) for s, r in branches]
        elif kind in ("M", "MX"):
            q = op[1]
            new = []
            for s, r in branches:
                if kind == "MX":
                    s = _gate1(s, "H", q)
                v = _view(s, q)
                for m in (0, 1):
                    if np.vdot(v[:, m], v[:, m]).real < _PRUNE:
                        continue
                    rec = r + (m,)
                    if any(circuit.detectors[j].postselect and
                           (sum(rec[a] for a in circuit.detectors[j].records) + circuit.detectors[j].constant) % 2
                           for j in det_done.get(len(rec) - 1, ())):
                        continue
                    out = np.zeros_like(v)
                    out[:, 0] = v[:, m]
                    new.append((out.reshape(-1), rec))
            branches = new
            live.discard(q)
        elif kind in ("CX_REC", "CZ_REC"):
            p = "X" if kind == "CX_REC" else "Z"
            branches = [(_gate1(s, p, op[2]) if r[op[1]] else s, r) for s, r in branches]
        elif len(op) == 3:
            branches = [(_gate2(s, *op), r) for s, r in branches]
        else:
            branches = [(_gate1(s, *op), r) for s, r in branches]

    k = len(circuit.outputs)
    psi_t = target_vector(k, phase)
    twisted = [psi_t * np.array([(-1) ** (x & c).bit_count() for x in range(1 << k)]) for c in range(1 << k)]
    acc = 0.0
    joint: dict[int, np.ndarray] = {}
    for s, r in branches:
        acc += np.vdot(s, s).real
        rho = np.zeros((1 << k, 1 << k), dtype=complex)
        for word in product("IXYZ", repeat=k):
            t, small, sign = s, np.eye(1), 1
            for i, w in enumerate(word):  # Y = i X Z
                o = circuit.outputs[i]
                m = np.eye(2)
                if w in "ZY":
                    for q, p in o.z:
                        t = _gate1(t, p, q)
                    sign *= (-1) ** sum(r[a] for a in o.z_records)
                    m = np.diag([1, -1])
                if w in "XY":
                    for q, p in o.x:
                        t = _gate1(t, p, q)
                    sign *= (-1) ** sum(r[a] for a in o.x_records)
                    m = np.array([[0, 1], [1, 0]]) @ m
                if w == "Y":
                    m = 1j * m
                    sign = sign * 1j
                small = np.kron(m, small)
            rho += sign * np.vdot(s, t) * small / (1 << k)
        flips = sum(((sum(r[a] for a in d.records) + d.constant) % 2) << j
                    for j, d in enumerate(circuit.detectors) if not d.postselect)
        pc = np.array([np.vdot(v, rho @ v).real for v in twisted])
        joint[flips] = joint.get(flips, 0) + pc
    total = sum(joint.values()) if joint else np.zeros(1 << k)
    return {"acceptance": acc, "joint_classes": total, "joint_sectors": joint}
