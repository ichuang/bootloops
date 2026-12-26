"""Delivery of transversal-T block outputs into rotated surface patches, with exact T evaluation.

Protocol (TS1 step S3a, after the direct surgery route of arXiv:2606.16199):
  1. encoder of |+>^k on the block; optional cat-state reads of X operators; optional flagged Z checks;
  2. one tick of physical T / T^dagger;
  3. one round of flagged Z checks after T;
  4. per output, a rotated patch of distance d started in |+>^(d*d). For `merge_rounds` rounds the Z
     checks missing on its top edge are measured with block qubits attached. Their product is
     Z(representative) Z(patch row 0);
  5. every block qubit is read in X as soon as it has no further use. This gives all X checks and the
     logical X outcomes, which go into the Pauli frame;
  6. `wait` further patch rounds, then `latency` rounds whose data the accept decision does not use.

Everything that touches the block is post-selected. The patch syndrome is decoded by matching, and
the shot is kept if the complementary gap, computed from data up to the decision round only, is large.

Inputs are plain masks, so any CSS block with a transversal T pattern and disjoint logical-Z
representatives can be used, one patch per output (`BlockSpec`, `build_delivery`).
"""

from __future__ import annotations

import math
import random
from collections import defaultdict
from dataclasses import dataclass, field, replace
from fractions import Fraction
from typing import Any, Iterable, Sequence

import numpy as np

from .transversal_source import (Detector, Output, SourceCircuit, SourceCircuitError, Tick, _solve, _Span,
                                 compile_source, op_qubits)

LATENCY_TICKS = 10
ROUND = 6  # ticks of a patch round: reset, four CNOT ticks, measure


def supp(mask: int) -> list[int]:
    out = []
    while mask:
        low = mask & -mask
        out.append(low.bit_length() - 1)
        mask ^= low
    return out


def mask_of(qs: Iterable[int]) -> int:
    return sum(1 << q for q in qs)


def _odd(x: int) -> int:
    return x.bit_count() & 1


# ------------------------------------------------------------------------------------- inputs


@dataclass(frozen=True)
class BlockSpec:
    """Block code, its encoder and its check sets. All operators are bit masks over the n qubits."""

    name: str
    n: int
    hx: tuple[int, ...]
    hz: tuple[int, ...]
    lx: tuple[int, ...]
    reps: tuple[int, ...]  # disjoint logical-Z representatives, rep i dual to lx[i]
    tdg: int  # T^dagger on these qubits, T on the others
    plus: int  # encoder: qubits reset in |+>
    layers: tuple[tuple[tuple[int, int], ...], ...]  # encoder: CNOT layers (control, target)
    zfix: int = 0  # software Z after the layer (T^3 = Z T^dagger)
    verify_x: tuple[int, ...] = ()  # X operators (stabilizers of |+>^k) read by cat states before T
    pre_z: tuple[int, ...] = ()  # Z checks read before T
    post_z: tuple[int, ...] = ()  # Z checks read after T

    def validate(self) -> None:
        """Check the CSS relations, the encoder and the representatives."""
        full = (1 << self.n) - 1
        if any(m & ~full for m in self.hx + self.hz + self.lx + self.reps + self.verify_x + self.pre_z + self.post_z):
            raise SourceCircuitError("mask outside the block")
        for x in self.hx + self.lx:
            if any(_odd(x & z) for z in self.hz):
                raise SourceCircuitError("an X operator anticommutes with a Z check")
        for i, r in enumerate(self.reps):
            if any(_odd(r & h) for h in self.hx) or any(_odd(r & l) != (i == j) for j, l in enumerate(self.lx)):
                raise SourceCircuitError("representatives are not dual to the X logicals")
            if any(r & s for s in self.reps[:i]):
                raise SourceCircuitError("representatives overlap")
        if len(self.reps) != len(self.lx):
            raise SourceCircuitError("one representative per output is needed")
        cols = [0] * self.n
        for i, q in enumerate(supp(self.plus)):
            cols[q] = 1 << i
        for layer in self.layers:
            qs = [q for ct in layer for q in ct]
            if len(qs) != len(set(qs)):
                raise SourceCircuitError("CNOTs of a layer overlap")
            for c, t in layer:
                cols[t] ^= cols[c]
        k = self.plus.bit_count()
        rows = [mask_of(q for q in range(self.n) if cols[q] >> i & 1) for i in range(k)]
        sp = _Span()
        if not all(sp.add(r, 0) for r in rows) or k != len(self.hx) + len(self.lx):
            raise SourceCircuitError("encoder has the wrong rank")
        if any(sp.add(v, 0) for v in self.hx + self.lx):
            raise SourceCircuitError("encoder does not make the encoded plus state")
        sz = _Span()
        for z in self.hz:
            sz.add(z, 0)
        if any(sz.reduce(z)[0] for z in self.pre_z + self.post_z):
            raise SourceCircuitError("a listed Z check is not a stabilizer")
        if any(sp.reduce(x)[0] for x in self.verify_x):
            raise SourceCircuitError("a verified X operator does not stabilize the state")


@dataclass(frozen=True)
class Params:
    d: int
    pre_rounds: int = 0  # patch rounds before the merge
    merge_rounds: int = 3
    wait: int = 2  # rounds after the merge that the accept decision uses
    latency: int = 2  # further rounds, not used by the decision
    window: int = 3  # CNOT ticks of a block Z-check round
    early_readout: bool = True  # read block qubits as soon as they are free
    singles: bool = True  # one block qubit per boundary check where the edge is long enough
    seed: int = 0
    gate: int = 0  # > 0: an extra Z-check round after T, then this many idle ticks before the patches start

    @property
    def rounds(self) -> int:
        return self.pre_rounds + self.merge_rounds + self.wait + self.latency


# ----------------------------------------------------------------------------------- schedules


def schedule_bell_checks(checks: Sequence[int], window: int, busy: dict[int, set[int]], seed: int = 0,
                         tries: int = 3000) -> list[tuple[list, list]]:
    """Contacts of flagged Z checks. Each check has a Bell pair; its two halves take the data qubits
    in `window` ticks, one per tick each. Returns, per check, two lists (tick -> data qubit or None).
    busy[q] = ticks at which data qubit q is taken."""
    rng = random.Random(seed)
    for _ in range(tries):
        used = {q: set(s) for q, s in busy.items()}
        out: list[tuple[list, list]] = [([None] * window, [None] * window) for _ in checks]
        todo = [(c, q) for c, m in enumerate(checks) for q in supp(m)]
        rng.shuffle(todo)
        ok = True
        while todo:
            best = None
            for idx, (c, q) in enumerate(todo):  # most constrained contact first
                opts = [(h, t) for t in range(window) if t not in used.get(q, ())
                        for h in (0, 1) if out[c][h][t] is None]
                slots = {t for _, t in opts}
                if best is None or len(slots) < best[0]:
                    best = (len(slots), idx, opts)
                if not slots:
                    break
            if not best[0]:
                ok = False
                break
            c, q = todo.pop(best[1])
            h, t = rng.choice(best[2])
            out[c][h][t] = q
            used.setdefault(q, set()).add(t)
        if ok:
            return out
    raise SourceCircuitError("no schedule for the flagged Z checks; use a larger window")


def patch_checks(d: int) -> list[tuple[str, int, int, list[tuple[int, int]]]]:
    """Checks of the rotated patch as (type, i, j, [(slot, data index)]), slot in 1..4.
    Rows run from the merge edge (row 0). X(column 0) and Z(row 0) are the logical operators."""
    out = []
    for i in range(d + 1):
        for j in range(d + 1):
            typ = "X" if (i + j) % 2 else "Z"
            edge_row, edge_col = i in (0, d), j in (0, d)
            if edge_row and edge_col or edge_row and typ == "Z" or edge_col and typ == "X":
                continue
            out.append((typ, i, j, _corners(d, i, j, typ)))
    return out


def _corners(d: int, i: int, j: int, typ: str) -> list[tuple[int, int]]:
    order = [(-1, -1), (-1, 0), (0, -1), (0, 0)] if typ == "X" else [(-1, -1), (0, -1), (-1, 0), (0, 0)]
    return [(s + 1, (i + a) * d + j + b) for s, (a, b) in enumerate(order) if 0 <= i + a < d and 0 <= j + b < d]


def split_rep(rep: int, d: int, singles: bool) -> list[list[int]]:
    """Block qubits attached to each of the (d+1)/2 boundary checks."""
    qs, m = supp(rep), (d + 1) // 2
    if singles and len(qs) <= m:
        parts = [[q] for q in qs]
    else:
        parts = [qs[:1]] + [qs[1 + 2 * i:3 + 2 * i] for i in range((len(qs)) // 2)]
    parts = [p for p in parts if p]
    if len(parts) > m:
        raise SourceCircuitError("patch edge too short for this representative")
    return parts + [[] for _ in range(m - len(parts))]


# ------------------------------------------------------------------------------------- builder


class _TL:
    """Operations at explicit ticks, with named qubits and records."""

    def __init__(self) -> None:
        self.ops: dict[int, list[tuple[Any, ...]]] = defaultdict(list)
        self.names: dict[Any, int] = {}
        self.busy: set[tuple[int, int]] = set()
        self.last: dict[int, int] = {}

    def q(self, key: Any) -> int:
        return self.names.setdefault(key, len(self.names))

    def put(self, t: int, kind: str, *keys: Any, rec: str | None = None) -> None:
        qs = [self.q(k) for k in keys]
        for q in qs:
            if (t, q) in self.busy:
                raise SourceCircuitError(f"tick {t}: qubit {q} used twice")
            self.busy.add((t, q))
            self.last[q] = max(self.last.get(q, t), t)
        self.ops[t].append((kind, *qs, rec) if rec is not None else (kind, *qs))


@dataclass
class Delivery:
    circuit: SourceCircuit
    spec: BlockSpec
    params: Params
    det_kind: list[tuple]  # ("post", name) or ("Z"|"X", output, i, j, round); round == rounds is ideal
    det_tick: list[int]  # tick (noisy ticks numbered from 0) at which the detector is known
    live_block: list[int]  # live qubits per tick
    live_patch: list[int]
    ticks: int
    t_tick: int
    merge_start: int
    stage: list[str]  # stage name per tick
    qubit_names: dict[int, Any] = field(default_factory=dict)

    @property
    def peak_qubits(self) -> int:
        return max(a + b for a, b in zip(self.live_block, self.live_patch))


def build_delivery(spec: BlockSpec, params: Params) -> Delivery:
    """The full noisy circuit of the protocol, ended by one noiseless round of all patch checks."""
    spec.validate()
    p, n, k = params, spec.n, len(spec.lx)
    if p.d < 3 or p.d % 2 == 0 or p.merge_rounds < 1 or min(p.pre_rounds, p.wait, p.latency) < 0:
        raise SourceCircuitError("bad parameters")
    tl = _TL()
    for q in range(n):
        tl.q(("b", q))
    dets: list[tuple[list[str], bool, tuple]] = []

    # --- encoder, resets as late as possible
    depth = len(spec.layers)
    first = {}
    for li, layer in enumerate(spec.layers):
        for c, t in layer:
            tl.put(li + 1, "CX", ("b", c), ("b", t))
            first.setdefault(c, li + 1)
            first.setdefault(t, li + 1)
    # cat reads of X operators
    t0 = depth + 1
    for v, op in enumerate(spec.verify_x):
        qs = supp(op)
        m = (len(qs) + 1) // 2
        size, prep, have = 1, [], 1
        while have < m:
            step = [(a, have + a) for a in range(min(have, m - have))]
            prep.append(step)
            have += len(step)
        start = t0 - len(prep) - 1
        if start < 0:
            raise SourceCircuitError("cat preparation is longer than the encoder")
        seen = {0}
        tl.put(start, "RX", ("cat", v, 0))
        for s, step in enumerate(prep):
            for a, b in step:
                tl.put(start + s, "R", ("cat", v, b)) if b not in seen else None
                seen.add(b)
                tl.put(start + s + 1, "CX", ("cat", v, a), ("cat", v, b))
        order = qs[0::2] + qs[1::2]
        for idx, q in enumerate(order):
            tl.put(t0 + idx // m, "CX", ("cat", v, idx % m), ("b", q))
            first.setdefault(q, t0 + idx // m)
        for a in range(m):
            tl.put(max(tl.last[tl.q(("cat", v, a))] + 1, t0 + 2), "MX", ("cat", v, a), rec=f"v{v}_{a}")
        dets.append(([f"v{v}_{a}" for a in range(m)], True, ("post", f"v{v}")))
        t0 += 2
    for q in range(n):
        tl.put(first.get(q, 1) - 1, "RX" if spec.plus >> q & 1 else "R", ("b", q))

    def z_round(checks: Sequence[int], start: int, tag: str, busy: dict[int, set[int]], w: int) -> None:
        for w in range(w, w + 6):  # smallest window that works
            try:
                plan = schedule_bell_checks(checks, w, busy, p.seed)
                break
            except SourceCircuitError:
                continue
        else:
            raise SourceCircuitError("no schedule for the flagged Z checks")
        for c, halves in enumerate(plan):
            a, f = (tag, c, "a"), (tag, c, "f")
            tl.put(start - 2, "R", a)
            tl.put(start - 2, "RX", f)
            tl.put(start - 1, "CX", f, a)
            for key, half in zip((a, f), halves):
                for s, q in enumerate(half):
                    if q is not None:
                        tl.put(start + s, "CX", ("b", q), key)
            end = start + max(s for half in halves for s, q in enumerate(half) if q is not None) + 1
            tl.put(end, "CX", f, a)
            tl.put(end + 1, "M", a, rec=f"{tag}{c}")
            tl.put(end + 1, "MX", f, rec=f"{tag}{c}f")
            dets.append(([f"{tag}{c}"], True, ("post", f"{tag}{c}")))
            dets.append(([f"{tag}{c}f"], True, ("post", f"{tag}{c}f")))

    if spec.pre_z:
        t0 = max(t0, 2)
        z_round(spec.pre_z, t0, "zpre", {}, p.window)
        t0 += p.window
    t_tick = t0
    for q in range(n):
        tl.put(t_tick, "TDG" if spec.tdg >> q & 1 else "T", ("b", q))
    # --- patches. The first block contact (slot 1 of the first merge round) is right after T. The Z checks
    # must touch a representative qubit after that contact: an X error in between flips every ZZ outcome.
    merge_start = t_tick
    if p.gate:
        if not spec.post_z or p.pre_rounds:
            raise SourceCircuitError("a gated start needs Z checks after T and no earlier patch rounds")
        z_round(spec.post_z, t_tick + 1, "zgate", {}, p.window)
        merge_start = max(tl.ops) + p.gate + 1
    parts = [split_rep(r, p.d, p.singles) for r in spec.reps]
    if spec.post_z:
        first_contact = {part[0]: {0} for pp in parts for part in pp if part}
        second = {part[1]: {0, 1, 2} for pp in parts for part in pp if len(part) > 1}
        z_round(spec.post_z, merge_start + 1, "zpost", {**first_contact, **second}, p.window)
    s0 = merge_start - ROUND * p.pre_rounds
    shift = max(0, -s0)
    d, R = p.d, p.rounds
    merge = range(p.pre_rounds, p.pre_rounds + p.merge_rounds)
    after = p.pre_rounds + p.merge_rounds  # first round after the merge
    if shift:
        raise SourceCircuitError("patch would start before tick 0; lower pre_rounds")
    checks = patch_checks(d)
    for i in range(k):
        for q in range(d * d):
            tl.put(s0, "RX", ("p", i, q))
        for r in range(R):
            s = s0 + ROUND * r
            for typ, a, b, cor in checks:
                if a == 0 and r in merge:
                    continue  # top X discs are off during the merge
                anc = ("s", i, a, b)
                tl.put(s, "RX" if typ == "X" else "R", anc)
                for slot, q in cor:
                    tl.put(s + slot, "CX", *((anc, ("p", i, q)) if typ == "X" else (("p", i, q), anc)))
                tl.put(s + 5, "MX" if typ == "X" else "M", anc, rec=f"p{i}_{a}_{b}_{r}")
            if r in merge:
                for j, part in enumerate(parts[i]):
                    anc = ("m", i, j)
                    tl.put(s, "R", anc)
                    for slot, q in _corners(d, 0, 2 * j, "Z"):
                        tl.put(s + slot, "CX", ("p", i, q), anc)
                    for slot, q in zip((1, 3), part):
                        tl.put(s + slot, "CX", ("b", q), anc)
                    tl.put(s + 5, "M", anc, rec=f"m{i}_{j}_{r}")
    for i in range(k):
        for j in range(len(parts[i])):
            for r in list(merge)[1:]:
                dets.append(([f"m{i}_{j}_{r - 1}", f"m{i}_{j}_{r}"], True, ("post", f"m{i}_{j}_{r}")))

    # --- block readout
    last_all = max(tl.last[tl.q(("b", q))] for q in range(n))
    for q in range(n):
        tl.put((tl.last[tl.q(("b", q))] if p.early_readout else last_all) + 1, "MX", ("b", q), rec=f"x{q}")

    def discs(x: int, i: int, column: bool) -> list[str]:
        """First outcomes after the merge of the top X discs that make block operator X(x), times
        X(column 0) when `column`, commute with the boundary checks of patch i."""
        acc, out = int(column), []
        for j, part in enumerate(parts[i]):
            acc ^= _odd(x & mask_of(part))
            if acc and j < len(parts[i]) - 1:
                out.append(f"p{i}_0_{2 * j + 1}_{after}")
        if acc:
            raise SourceCircuitError("X operator anticommutes with a merged logical")
        return out

    final = {}
    for i in range(k):
        for typ, a, b, _ in checks:
            final[(i, a, b)] = f"i{i}_{a}_{b}"
    name_of = lambda i, a, b, r: f"p{i}_{a}_{b}_{r}" if r < R else final[(i, a, b)]
    if after == R:  # the ideal round is the first after the merge
        discs_final = lambda names: [nm if int(nm.rsplit("_", 1)[1]) < R else "i" + nm[1:].rsplit("_", 1)[0] for nm in names]
    else:
        discs_final = lambda names: names
    for h, x in enumerate(spec.hx):
        recs = [f"x{q}" for q in supp(x)]
        for i in range(k):
            recs += discs_final(discs(x, i, False))
        dets.append((recs, True, ("post", f"hx{h}")))
    for i in range(k):
        for typ, a, b, _ in checks:
            for r in range(R + 1):
                if a == 0 and (r in merge or r == after):
                    continue
                if r == 0:
                    if typ == "X":
                        dets.append(([name_of(i, a, b, 0)], False, (typ, i, a, b, 0)))
                    continue
                dets.append(([name_of(i, a, b, r - 1), name_of(i, a, b, r)], False, (typ, i, a, b, r)))

    # --- assemble
    nticks = max(tl.ops) + 1
    ideal: list[list[tuple]] = [[] for _ in range(6)]
    for i in range(k):
        for typ, a, b, cor in checks:
            anc = tl.q(("s", i, a, b))
            ideal[0].append(("RX" if typ == "X" else "R", anc))
            for slot, q in cor:
                dq = tl.q(("p", i, q))
                ideal[slot].append(("CX", anc, dq) if typ == "X" else ("CX", dq, anc))
            ideal[5].append(("MX" if typ == "X" else "M", anc, final[(i, a, b)]))
    index: dict[str, int] = {}
    rec_tick: dict[str, int] = {}
    ticks: list[Tick] = []
    rows = []
    for t in range(nticks):
        rows.append((tl.ops.get(t, []), True, t))
        if t == t_tick and spec.zfix:
            rows.append(([("Z", tl.q(("b", q))) for q in supp(spec.zfix)], False, t))
    rows += [(o, False, nticks - 1) for o in ideal]
    for ops, noisy, t in rows:
        out = []
        for op in ops:
            if op[0] in ("M", "MX"):
                index[op[2]] = len(index)
                rec_tick[op[2]] = t
                out.append(op[:2])
            else:
                out.append(op)
        ticks.append(Tick(tuple(out), noisy))
    outs = []
    for i in range(k):
        xr = [f"x{q}" for q in supp(spec.lx[i])]
        for i2 in range(k):
            xr += discs_final(discs(spec.lx[i], i2, i2 == i))
        zr = [f"m{i}_{j}_{after - 1}" for j in range(len(parts[i]))]
        outs.append(Output(tuple((tl.q(("p", i, r * d)), "X") for r in range(d)),
                           tuple((tl.q(("p", i, c)), "Z") for c in range(d)),
                           tuple(index[r] for r in xr), tuple(index[r] for r in zr)))
    detectors = tuple(Detector(tuple(index[m] for m in ms), ps, 0, False, "_".join(map(str, kd)))
                      for ms, ps, kd in dets)
    circ = SourceCircuit(len(tl.names), tuple(ticks), detectors, tuple(outs), f"{spec.name}_d{d}")

    names = {v: key for key, v in tl.names.items()}
    live = {"block": [0] * nticks, "patch": [0] * nticks}
    birth: dict[int, int] = {}
    for t in range(nticks):
        for op in tl.ops.get(t, []):
            q = op[1]
            if op[0] in ("R", "RX"):
                birth[q] = t
            elif op[0] in ("M", "MX"):
                key = "patch" if names[q][0] in ("p", "s", "m") else "block"
                for u in range(birth.pop(q), t + 1):
                    live[key][u] += 1
    for q, b in birth.items():
        for u in range(b, nticks):
            live["patch" if names[q][0] in ("p", "s", "m") else "block"][u] += 1
    m_end = merge_start + ROUND * p.merge_rounds
    stage = []
    for t in range(nticks):
        stage.append("encode" if t <= depth else "check" if t < t_tick else "T" if t == t_tick else
                     "gate" if t < merge_start else "merge" if t < m_end
                     else "wait" if t < m_end + ROUND * p.wait else "latency")
    return Delivery(circ, spec, p, [kd for _, _, kd in dets], [max(rec_tick[m] for m in ms) for ms, _, _ in dets],
                    live["block"], live["patch"], nticks, t_tick, merge_start, stage, names)


# ------------------------------------------------------------------------------- fault labels


@dataclass
class FaultTable:
    """All elementary faults of a circuit with their labels (layout of `CompiledSource`)."""

    n: int
    nd: int
    k: int
    labels: list[int]
    loc: list[int]  # location index of each fault
    kinds: list[str]  # per location
    ticks: list[int]  # per location, index into circuit.ticks
    qubits: list[tuple[int, ...]]  # per location
    paulis: list[tuple[str, ...]]  # per fault, on the qubits of its location

    @property
    def post_shift(self) -> int:
        return self.n


def fault_table(circuit: SourceCircuit) -> FaultTable:
    """Backward pass over the circuit: labels of every fault of the TS1 noise contract.

    Noise: D1 after one-qubit gates and on idle live qubits, D2 after two-qubit gates, a flip after
    reset and before measurement. Same locations as `transversal_source.fault_locations`."""
    ops = circuit.flat_ops()
    nd, k = len(circuit.detectors), len(circuit.outputs)
    n = sum(o[0] in ("T", "TDG") for o in ops)
    bit: dict[int, int] = {}
    for o in ops:
        if o[0] in ("T", "TDG"):
            bit[o[1]] = 1 << len(bit)
    nrec = sum(o[0] in ("M", "MX") for o in ops)
    rec = [0] * nrec
    for j, dt in enumerate(circuit.detectors):
        for r in dt.records:
            rec[r] ^= 1 << (n + j)
    N = circuit.num_qubits
    xs, zs = [0] * N, [0] * N  # label of X (Z) on the qubit at the current time
    for i, o in enumerate(circuit.outputs):
        e, f = 1 << (n + nd + i), 1 << (n + nd + k + i)
        for r in o.z_records:
            rec[r] ^= e
        for r in o.x_records:
            rec[r] ^= f
        for lab, pauli in ((e, o.z), (f, o.x)):
            for q, p in pauli:
                if p in "ZY":
                    xs[q] ^= lab
                if p in "XY":
                    zs[q] ^= lab
    # liveness, forward
    live_after: list[set[int]] = []
    live: set[int] = set()
    for t in circuit.ticks:
        for o in t.ops:
            if o[0] in ("R", "RX"):
                live.add(o[1])
        live_after.append(set(live))
        for o in t.ops:
            if o[0] in ("M", "MX"):
                live.discard(o[1])
    tab = FaultTable(n, nd, k, [], [], [], [], [], [])

    def add(kind: str, ti: int, qs: tuple[int, ...], faults: list[tuple[tuple[str, ...], int]]) -> None:
        li = len(tab.kinds)
        tab.kinds.append(kind)
        tab.ticks.append(ti)
        tab.qubits.append(qs)
        for ps, lab in faults:
            tab.labels.append(lab)
            tab.loc.append(li)
            tab.paulis.append(ps)

    single = lambda q: (("X", xs[q]), ("Y", xs[q] ^ zs[q]), ("Z", zs[q]))
    r = nrec
    for ti in range(len(circuit.ticks) - 1, -1, -1):
        tick = circuit.ticks[ti]
        busy = set()
        for o in tick.ops:
            if o[0] in ("CX_REC", "CZ_REC"):
                raise SourceCircuitError("record-controlled Paulis are not supported here; use output records")
            busy.update(op_qubits(o))
        if tick.noisy:
            for q in live_after[ti] - busy:
                add("IDLE", ti, (q,), [((s,), l) for s, l in single(q)])
            for o in tick.ops:
                qs = op_qubits(o)
                if o[0] in ("R", "RX"):
                    add("RESET", ti, qs, [(("X",), xs[qs[0]]) if o[0] == "R" else (("Z",), zs[qs[0]])])
                elif len(qs) == 2:
                    a = (("I", 0),) + single(qs[0])
                    b = (("I", 0),) + single(qs[1])
                    add("D2", ti, qs, [((s, u), l ^ m) for s, l in a for u, m in b if s + u != "II"])
                elif o[0] not in ("M", "MX"):
                    add("D1", ti, qs, [((s,), l) for s, l in single(qs[0])])
        for o in reversed(tick.ops):
            kd, q = o[0], o[1]
            if kd in ("T", "TDG"):
                xs[q] ^= bit[q]
            elif kd == "H":
                xs[q], zs[q] = zs[q], xs[q]
            elif kd in ("S", "SDG"):
                xs[q] ^= zs[q]
            elif kd == "CX":
                xs[q] ^= xs[o[2]]
                zs[o[2]] ^= zs[q]
            elif kd == "CZ":
                xs[q], xs[o[2]] = xs[q] ^ zs[o[2]], xs[o[2]] ^ zs[q]
            elif kd in ("R", "RX"):
                xs[q] = zs[q] = 0
            elif kd in ("M", "MX"):
                r -= 1
                xs[q], zs[q] = (rec[r], 0) if kd == "M" else (0, rec[r])
                if tick.noisy:
                    add("MEAS", ti, (q,), [(("X",), rec[r]) if kd == "M" else (("Z",), rec[r])])
    if r:
        raise AssertionError("record count mismatch")
    return tab


def independent_rates(kind: str, p: float) -> float:
    """Rate of each Pauli when the channel is written as independent flips (exact for D1 and D2)."""
    if kind in ("RESET", "MEAS"):
        return p
    if kind == "D2":
        return (1 - (1 - 16 * p / 15) ** 0.125) / 2
    return (1 - math.sqrt(1 - 4 * p / 3)) / 2


def merged_rates(tab: FaultTable, p: float, *, idle_ratio: float = 1.0) -> dict[int, float]:
    """label -> probability that an odd number of its independent mechanisms occur."""
    out: dict[int, float] = {}
    rate = {kd: independent_rates(kd, p) for kd in ("RESET", "MEAS", "D1", "D2", "IDLE")}
    if not 0 <= idle_ratio <= 1:
        raise ValueError("idle_ratio must be in [0, 1]")
    rate["IDLE"] = independent_rates("IDLE", p * idle_ratio)
    for lab, li in zip(tab.labels, tab.loc):
        if lab and (idle_ratio or tab.kinds[li] != "IDLE"):
            q, o = rate[tab.kinds[li]], out.get(lab, 0.0)
            out[lab] = o + q - 2 * o * q
    return out


# ------------------------------------------------------------------------------------ matching


class PatchMatcher:
    """Matching decoder and complementary gap for the patches of a delivery circuit.

    Two graphs per patch: "Z" (Z checks, flips e of Zbar) and "X" (X checks, flips f of Xbar). Only faults
    that flip no post-selected detector enter. `gap` takes a circuit that ends at the decision round:
    its last (ideal) layer is hidden; it is first predicted from the visible data with the future open,
    then held fixed while the two logical classes are compared.
    """

    def __init__(self, delivery: Delivery, rates: dict[int, float], tab: FaultTable) -> None:
        import pymatching
        self.dl = delivery
        n, nd, k = tab.n, tab.nd, tab.k
        kinds = delivery.det_kind
        self.R = delivery.params.rounds
        post = sum(1 << (n + j) for j, kd in enumerate(kinds) if kd[0] == "post")
        amask = (1 << n) - 1
        self.graphs: dict[tuple[str, int], dict] = {}
        self.dropped = 0  # mechanisms with an A part or a non-graphlike patch syndrome
        for typ in "ZX":
            for i in range(k):
                idx = [j for j, kd in enumerate(kinds) if kd[0] == typ and kd[1] == i]
                self.graphs[(typ, i)] = {"cols": idx, "node": {j: u for u, j in enumerate(idx)}, "edges": {}}
        groups = []
        for (typ, i), g in self.graphs.items():
            groups.append((g, sum(1 << (n + j) for j in g["cols"]),
                           1 << (n + nd + (0 if typ == "Z" else k) + i)))
        for lab, q in rates.items():
            if lab & post:
                continue
            if lab & amask:
                self.dropped += 1
                continue
            for g, m, obs in groups:
                s = lab & m
                fl = bool(lab & obs)
                if not s and not fl:
                    continue
                ds = tuple(sorted(g["node"][b - n] for b in supp(s)))
                if len(ds) > 2 or len(ds) == 0 or (len(ds) == 2 and fl):
                    raise SourceCircuitError(f"mechanism is not a boundary-separable edge: {ds} obs={fl}")
                key = (ds, fl)
                o = g["edges"].get(key, 0.0)
                g["edges"][key] = o + q - 2 * o * q
        for (typ, i), g in self.graphs.items():
            m = len(g["cols"])
            w = lambda q: math.log((1 - q) / q)
            hidden = [u for u, j in enumerate(g["cols"]) if kinds[j][4] == self.R]
            obs, bd = m, m + 1  # observable node, plain boundary node
            dec, gap, vis = pymatching.Matching(), pymatching.Matching(), pymatching.Matching()
            hid = {u: h + 1 for h, u in enumerate(hidden)}
            for (ds, fl), q in g["edges"].items():
                a, b = ds if len(ds) == 2 else (ds[0], bd)
                kw = dict(weight=w(q), merge_strategy="disallow")
                fid = {0} if fl else set()
                if len(ds) == 2:
                    dec.add_edge(a, b, fault_ids=fid, **kw)
                    vis.add_edge(a, b, fault_ids=fid, **kw)
                    gap.add_edge(a, b, **kw)
                else:
                    end = obs if fl else bd
                    dec.add_edge(a, end, fault_ids=fid, **kw)
                    vis.add_edge(a, end, fault_ids=fid, **kw)
                    gap.add_edge(a, end, **kw)
            for u in hidden:  # open future: free edge to the boundary
                vis.add_edge(u, m + 2, weight=0.0, fault_ids={hid[u]})
            dec.set_boundary_nodes({obs, bd})
            vis.set_boundary_nodes({obs, bd, m + 2})
            gap.set_boundary_nodes({bd})
            g.update(dec=dec, gap=gap, vis=vis, hidden=np.array(hidden, dtype=int), m=m)

    def decode(self, dets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Corrections (flips of Zbar, flips of Xbar), shape (shots, k), for the full syndrome."""
        k = len(self.dl.spec.lx)
        out = {t: np.zeros((len(dets), k), dtype=np.uint8) for t in "ZX"}
        for (typ, i), g in self.graphs.items():
            s = np.zeros((len(dets), g["dec"].num_detectors + len(g["dec"].boundary)), dtype=np.uint8)
            s[:, :g["m"]] = dets[:, g["cols"]]
            pred = g["dec"].decode_batch(s[:, :g["dec"].num_nodes])
            out[typ][:, i] = pred[:, 0]
        return out["Z"], out["X"]

    def gap(self, dets: np.ndarray, closed: bool = False) -> np.ndarray:
        """Complementary gap, shape (shots, 2k): Z graphs then X graphs. closed=True uses the true
        last layer (information a real machine does not have; for comparison only)."""
        k = len(self.dl.spec.lx)
        out = np.zeros((len(dets), 2 * k))
        for (typ, i), g in self.graphs.items():
            m = g["m"]
            s = np.zeros((len(dets), m + 3), dtype=np.uint8)
            s[:, :m] = dets[:, g["cols"]]
            if not closed:
                s[:, g["hidden"]] = 0
                pred = g["vis"].decode_batch(s)
                s[:, g["hidden"]] = pred[:, 1:]
            s = s[:, :m + 2]
            _, w0 = g["gap"].decode_batch(s, return_weights=True)
            s[:, m] = 1
            _, w1 = g["gap"].decode_batch(s, return_weights=True)
            out[:, i + (0 if typ == "Z" else k)] = np.abs(w1 - w0)
        return out


# ------------------------------------------------------------------------------------ sampling


def stim_sampler(dem: Any, seed: int) -> Any:
    return dem.compile_sampler(seed=seed)


class DeliveryEngine:
    """Samples Pauli fault configurations of a delivery circuit and scores each one exactly.

    Per shot kept by the block post-selection it returns the acceptance weight and joint error of the
    exact T evaluator, the same for the S-for-T stand-in, the open gap and the closed gap."""

    def __init__(self, spec: BlockSpec, params: Params, p: float = 1e-3, evaluator: bool = True,
                 noisy: Any = None, *, idle_ratio: float = 1.0) -> None:
        """noisy(location index, fault table, delivery) -> bool restricts the sampled noise to a subset of
        locations (error budgets). The decoder and the gap keep the full noise model."""
        import stim
        self.full = build_delivery(spec, params)
        self.tab = fault_table(self.full.circuit)
        self.rates = merged_rates(self.tab, p, idle_ratio=idle_ratio)
        self.matcher = PatchMatcher(self.full, self.rates, self.tab)
        if params.latency:
            self.vis = build_delivery(spec, replace(params, latency=0))
            vt = fault_table(self.vis.circuit)
            self.vis_matcher = PatchMatcher(self.vis, merged_rates(vt, p, idle_ratio=idle_ratio), vt)
        else:
            self.vis, self.vis_matcher = self.full, self.matcher
        where = {kd: j for j, kd in enumerate(self.full.det_kind)}
        last = self.vis.params.rounds
        self.vis_cols = [(j, where[kd]) for j, kd in enumerate(self.vis.det_kind)
                         if kd[0] != "post" and (kd[4] < last or not params.latency)]
        dem = stim.DetectorErrorModel()
        rates = self.rates
        if noisy is not None:
            pick = [i for i, li in enumerate(self.tab.loc) if noisy(li, self.tab, self.full)]
            rates = merged_rates(replace(self.tab, labels=[self.tab.labels[i] for i in pick],
                                         loc=[self.tab.loc[i] for i in pick]), p, idle_ratio=idle_ratio)
        for lab, q in rates.items():
            dem.append("error", q, [stim.target_relative_detector_id(b) for b in supp(lab)])
        self.width = self.tab.n + self.tab.nd + 2 * self.tab.k
        dem.append("detector", [], [stim.target_relative_detector_id(self.width - 1)])
        self.dem = dem
        self.comp = compile_source(self.full.circuit) if evaluator else None
        ops = [o for o in self.full.circuit.flat_ops() if o[0] in ("T", "TDG")]
        self.tq = [o[1] for o in ops]
        # block X checks: detector column and support, for the parts of a label that a Z pattern can flip
        names = {kd[1]: j for j, kd in enumerate(self.full.det_kind) if kd[0] == "post"}
        n = spec.n
        self.soft = {names[f"hx{h}"]: np.array([x >> q & 1 for q in range(n)]) for h, x in enumerate(spec.hx)}
        self.lx = np.array([[x >> q & 1 for q in range(n)] for x in spec.lx])
        self.post = [j for j, kd in enumerate(self.full.det_kind) if kd[0] == "post"]
        self.rigid = [j for j in self.post if j not in self.soft]
        self.post_tick = np.array([self.full.det_tick[j] for j in self.post])
        live = np.array(self.full.live_block) + np.array(self.full.live_patch)
        self.cum = np.concatenate([[0], np.cumsum(live)])

    def abort_cost(self, det: np.ndarray) -> np.ndarray:
        """Qubit-ticks spent per shot: the attempt stops LATENCY_TICKS after the tick in which the first
        fired post-selected detector is known, or runs to the end."""
        fired = det[:, self.post]
        T = self.full.ticks
        first = np.where(fired, self.post_tick[None, :], T).min(axis=1)
        return self.cum[np.minimum(first + 1 + LATENCY_TICKS, T)]

    def survivors(self, raw: np.ndarray) -> np.ndarray:
        """Indices of label rows that the block post-selection does not reject with certainty."""
        n, nd = self.tab.n, self.tab.nd
        det = raw[:, n:n + nd]
        ok = ~det[:, self.rigid].any(axis=1)
        return np.flatnonzero(ok & (raw[:, :n].any(axis=1) | ~det[:, list(self.soft)].any(axis=1)))

    def score(self, raw: np.ndarray, gaps: bool = True) -> dict[str, Any]:
        """Exact acceptance weight and conditional infidelity of label rows (rigid bits zero).

        err is the infidelity of all outputs together; per[:, i] is the error of output i alone (the
        twirled Z-error rate when outputs are entangled). gap columns: Z graphs of patches 0..k-1, then X graphs,
        so output i is kept when gap[:, i] and gap[:, k + i] both pass. s_acc and s_err are the S-for-T stand-in and
        are meaningful only for blocks whose outputs are separate T states."""
        n, nd, k = self.tab.n, self.tab.nd, self.tab.k
        m = len(raw)
        A, det, obs = raw[:, :n], raw[:, n:n + nd], raw[:, n + nd:]
        e, f = obs[:, :k].astype(np.uint8), obs[:, k:].astype(np.uint8)
        dz, dx = self.matcher.decode(det) if m else (np.zeros((0, k), np.uint8),) * 2
        out: dict[str, Any] = {}
        if gaps:
            vis = np.zeros((m, len(self.vis.det_kind)), dtype=np.uint8)
            a, b = zip(*self.vis_cols)
            vis[:, list(a)] = det[:, list(b)]
            out["gap"] = self.vis_matcher.gap(vis) if m else np.zeros((0, 2 * k))
            out["closed"] = self.matcher.gap(det, closed=True) if m else np.zeros((0, 2 * k))
        e2, f2 = e ^ dz, f ^ dx
        coherent = A.any(axis=1)
        acc = (~det[:, list(self.soft)].any(axis=1)).astype(float)
        # T outputs: an undetected X or Y has infidelity 1/2 and Z has 1 (k = 1). Every row with an A part, and
        # every Zbar flip when k > 1, goes through the exact evaluator.
        err = np.where(e2.any(axis=1), 0.5, f2.any(axis=1).astype(float))
        per = np.where(e2 > 0, 0.5, f2.astype(float))
        for s in np.flatnonzero(coherent | (e2.any(axis=1) if k > 1 else False)):
            lab = sum(1 << int(j) for j in np.flatnonzero(raw[s]))
            mz = sum(int(v) << i for i, v in enumerate(dz[s]))
            mx = sum(int(v) << i for i, v in enumerate(dx[s]))
            r = self.comp.evaluate_label(lab, decoder=lambda fl: (mz, mx))
            acc[s] = float(r.acceptance)
            err[s] = float(r.infidelity) if r.acceptance else 0.0
            per[s] = [float(x) for x in r.per_output] if r.acceptance else 0.0
        # stand-in: S on the same qubits. X before the layer leaves an extra Z; the output is a Y eigenstate.
        Ai = A.astype(np.int64)
        s_ok = np.ones(m, dtype=bool)
        for j, h in self.soft.items():
            s_ok &= ((det[:, j] + Ai @ h) % 2) == 0
        fs = (f2 + (Ai @ self.lx.T)) % 2
        s_err = (e2 ^ fs.astype(np.uint8)).any(axis=1)
        out.update(acc=acc, err=err, per=per, s_acc=s_ok, s_err=s_err & s_ok, e=e2, f=f2, coherent=coherent)
        return out

    def run(self, shots: int, seed: int) -> dict[str, Any]:
        n, nd = self.tab.n, self.tab.nd
        raw = stim_sampler(self.dem, seed).sample(shots)[0]
        cost = self.abort_cost(raw[:, n:n + nd])
        keep = self.survivors(raw)
        return {"shots": shots, "keep": keep, "cost": cost, **self.score(raw[keep])}

    # ---- exact pairs
    def label_rows(self, labels: Sequence[int]) -> np.ndarray:
        nb = (self.width + 7) // 8
        buf = np.frombuffer(b"".join(l.to_bytes(nb, "little") for l in labels), dtype=np.uint8).reshape(-1, nb)
        return np.unpackbits(buf, axis=1, bitorder="little")[:, :self.width].astype(bool)


UNIT = 15  # weights of elementary faults are integers over UNIT, in units of p


def fault_unit(kind: str) -> int:
    return {"RESET": 15, "MEAS": 15, "D1": 5, "IDLE": 5, "D2": 1}[kind]


def pair_jobs(eng: DeliveryEngine) -> dict[str, Any]:
    """Labels, integer weights and the label-pair buckets that can contain accepted failures.

    Labels with equal rigid bits form a bucket. In the zero bucket, pairs without an A part and with zero soft
    bits differ from two harmless singles only through matching, so they are first screened per graph on
    reduced labels (`screen_edges`); all other pairs are evaluated in full."""
    tab = eng.tab
    w: dict[int, int] = defaultdict(int)
    for lab, li in zip(tab.labels, tab.loc):
        if lab:
            w[lab] += fault_unit(tab.kinds[li])
    n = tab.n
    rigid = sum(1 << (n + j) for j in eng.rigid)
    soft = sum(1 << (n + j) for j in eng.soft)
    amask = (1 << n) - 1
    buckets: dict[int, list[int]] = defaultdict(list)
    for lab in w:
        buckets[lab & rigid].append(lab)
    plain = [l for l in buckets[0] if not l & (amask | soft)]
    other = [l for l in buckets[0] if l & (amask | soft)]
    full = []
    for key, ls in buckets.items():
        if key:
            full += [(ls[a], ls[b]) for a in range(len(ls)) for b in range(a, len(ls))]
    full += [(other[a], other[b]) for a in range(len(other)) for b in range(a, len(other))]
    full += [(a, b) for a in other if a & amask for b in plain]  # a soft-only label needs a soft partner
    return {"weights": dict(w), "plain": plain, "full": full}


def screen_edges(eng: DeliveryEngine, plain: Sequence[int], typ: str, i: int, rows: range) -> list[tuple[int, int]]:
    """Pairs (u, v), u in rows, u <= v, of reduced labels of one graph that matching decodes wrongly."""
    g = eng.matcher.graphs[(typ, i)]
    tab = eng.tab
    red = reduced_labels(eng, plain, typ, i)
    obs = 1 << (tab.n + tab.nd + (0 if typ == "Z" else tab.k) + i)
    cols = np.array([tab.n + j for j in g["cols"]])
    M = eng.label_rows(red)
    S, o = M[:, cols].astype(np.uint8), np.array([bool(r & obs) for r in red])
    pad = g["dec"].num_nodes - S.shape[1]
    S = np.hstack([S, np.zeros((len(S), pad), np.uint8)])
    bad = []
    for u in rows:
        pred = g["dec"].decode_batch(S[u:] ^ S[u])[:, 0].astype(bool)
        bad += [(u, u + int(v)) for v in np.flatnonzero(pred ^ o[u:] ^ o[u])]
    return bad


def reduced_labels(eng: DeliveryEngine, plain: Sequence[int], typ: str, i: int) -> list[int]:
    tab = eng.tab
    m = sum(1 << (tab.n + j) for j in eng.matcher.graphs[(typ, i)]["cols"])
    m |= 1 << (tab.n + tab.nd + (0 if typ == "Z" else tab.k) + i)
    return sorted({l & m for l in plain} - {0})


# -------------------------------------------------------------------------------- [[15,1,3]]


def doubling_encoder() -> tuple[int, tuple]:
    """(plus mask, CNOT layers): depth-4 encoder of the [[15,1,3]] plus state, 24 CNOTs.

    Qubit q has the vector v = q+1 in F_2^4. Built backwards: layer 4 makes the pairs (v, v^1), layer 3 the
    pairs (v, v^2), and so on. Every qubit holds at all times either a point v or one of the directions
    1, 2, 4, 8, so no single fault makes a logical Z."""
    layers = []
    points = set(range(1, 16))
    copies: dict[int, list[int]] = {}
    for dl in (1, 2, 4, 8):
        layer = []
        for d, qs in copies.items():  # equal directions: undo the copies pairwise
            layer += [(a, b) for a, b in zip(qs[0::2], qs[1::2])]
            copies[d] = qs[0::2]
        low = [v for v in sorted(points) if not v & dl]
        layer += [((v | dl) - 1, v - 1) for v in low]  # qubit v now holds the direction dl
        copies[dl] = [v - 1 for v in low]
        points -= set(low)
        layers.append(tuple(layer))
    return mask_of([v - 1 for v in points] + [q for qs in copies.values() for q in qs]), tuple(reversed(layers))


FIG5 = ("7-4 11-12 7-2 11-10 13-12 14-7 14-11 13-8 4-3 14-8 8-1 12-15 9-8 11-15 14-6 9-2 11-4 7-6 9-10 "
        "2-1 12-5 6-5 10-15 10-3 13-6")  # arXiv:2410.07327v3 Fig. 5, qubits from 1


def fig5_encoder() -> tuple[int, tuple]:
    """(plus mask, as-soon-as-possible CNOT layers) of the published encoder, in its own qubit labels."""
    free: dict[int, int] = {}
    layers: dict[int, list] = defaultdict(list)
    for tok in FIG5.split():
        c, t = (int(x) - 1 for x in tok.split("-"))
        l = max(free.get(c, 0), free.get(t, 0))
        layers[l].append((c, t))
        free[c] = free[t] = l + 1
    return mask_of(q - 1 for q in (7, 9, 11, 13, 14)), tuple(tuple(layers[l]) for l in sorted(layers))


def _fig5_vectors() -> list[int]:
    """Vector v in F_2^4 (nonzero, distinct) of each qubit of the published encoder."""
    plus, layers = fig5_encoder()
    cols = [0] * 15
    for i, q in enumerate(supp(plus)):
        cols[q] = 1 << i
    for layer in layers:
        for c, t in layer:
            cols[t] ^= cols[c]
    sp, hx = _Span(), []
    for h in range(1, 32):
        r = mask_of(q for q in range(15) if _odd(cols[q] & h))
        if r.bit_count() == 8 and sp.add(r, 0):
            hx.append(r)
    return [sum((h >> q & 1) << i for i, h in enumerate(hx)) for q in range(15)]


def rm15_z_checks(max_degree: int, seed: int = 0, light: Sequence[int] = ()) -> list[tuple[int, ...]]:
    """Ten independent planes {a, b, c, a^b^c} of F_2^4 without 0, at most `max_degree` per point and one
    less on the points `light`."""
    words = [(a, b, c, a ^ b ^ c) for a in range(1, 16) for b in range(a + 1, 16)
             for c in range(b + 1, 16) if a ^ b ^ c > c]
    rng = random.Random(seed)
    for _ in range(100000):
        rng.shuffle(words)
        sp, deg, out = _Span(), [0] * 16, []
        for w in words:
            if all(deg[v] < max_degree - (v in light) for v in w) and sp.add(mask_of(w), 0):
                out.append(w)
                for v in w:
                    deg[v] += 1
                if len(out) == 10:
                    return out
    raise SourceCircuitError("no such check set")


def rm15_spec(*, verify: bool = True, pre_z: bool = True, post_z: bool = True, rep: Sequence[int] = (1, 2, 3),
              encoder: str = "doubling", seed: int = 0) -> BlockSpec:
    """The k = 1 control. Qubits carry the nonzero vectors v of F_2^4; X checks are the coordinate
    functions, logical X is all ones, logical Z any line (a, b, a^b). T^dagger everywhere is logical T."""
    if encoder == "doubling":
        (plus, layers), vec = doubling_encoder(), list(range(1, 16))
        ver = mask_of(q for q in range(15) if not _odd(vec[q] & 15))  # odd on all directions and on logical Z
    elif encoder == "fig5":
        (plus, layers), vec = fig5_encoder(), _fig5_vectors()
        ver = mask_of(q - 1 for q in (2, 4, 6, 8, 10, 12, 14))
    else:
        raise ValueError(encoder)
    at = {v: q for q, v in enumerate(vec)}
    lift = lambda vs: mask_of(at[v] for v in vs)
    hx = tuple(mask_of(q for q in range(15) if vec[q] >> i & 1) for i in range(4))
    zs = tuple(lift(w) for w in rm15_z_checks(3, seed, rep))
    lx = ((1 << 15) - 1,)
    spec = BlockSpec("rm15_" + encoder, 15, hx, zs, lx, (lift(rep),), lx[0], plus, layers, 0,
                     (ver,) if verify else (), zs if pre_z else (), zs if post_z else ())
    spec.validate()
    return spec
