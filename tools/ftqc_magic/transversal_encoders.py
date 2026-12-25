"""Block stage of a transversal-T source: encoder of |+>^k, Z-check schedules, T layer, delivery model.

A `BlockDesign` holds a CSS code, a layered CNOT encoder, optional Z-check rounds before and after the
T layer, the T pattern and k disjoint logical-Z representatives (one per output). `build_circuit` writes
it in the IR of `transversal_source`, with one of three ends:

  "x"        noiseless: each representative is copied to a bare output wire, then every block qubit is
             read in X. No Z information after the T layer. An X fault of the T layer on a representative
             is then a malignant single fault, whatever the preparation.
  "xz"       the same after one noiseless round of all Z checks. This isolates the block stage.
  "deliver"  noisy: ZZ(representative, patch) measured with an ancilla, the post-T Z checks, ZZ again
             (the two must agree), transversal X readout. The patch is one ideal wire: no noise on it, and
             the patch half of a two-qubit fault is dropped.

`enumerate_faults` sums all single faults and all pairs exactly (integers over 15^w and dyadic
fractions). Rates are returned as coefficients of x^w, x = p/(1-p), with the factor (1-p)^N removed.

All checks are post-selected. One T tick, Pauli noise only (limits of `transversal_source`).
"""

from __future__ import annotations

import json
import random
from collections import defaultdict
from dataclasses import dataclass, field, replace
from fractions import Fraction
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

from .transversal_source import (CompiledSource, Detector, FaultResult, Location, Output, SourceCircuit,
                                 SourceCircuitError, Tick, _solve, _Span, compile_source, fault_locations)

DATA = Path(__file__).with_name("transversal_encoders_data.json")
UNIT = 15  # weights of elementary faults are integers over UNIT, in units of p


def supp(mask: int) -> list[int]:
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


def mask_of(qubits: Iterable[int]) -> int:
    return sum(1 << q for q in qubits)


def parity(x: int) -> int:
    return x.bit_count() & 1


# ------------------------------------------------------------------------------------ design


@dataclass(frozen=True)
class Code:
    """CSS code with a transversal T layer. groups: outputs that form one magic state."""

    name: str
    n: int
    hx: tuple[int, ...]
    hz: tuple[int, ...]
    lx: tuple[int, ...]
    tdg: int  # qubits that get T^dagger; the others get T
    zfix: int  # qubits with a software Z after the layer (T^3 = Z T^dagger); free, noiseless
    groups: tuple[tuple[int, ...], ...]
    phase: tuple[tuple[tuple[int, ...], int], ...]  # monomial -> exponent of omega_8 of the output
    dz: int

    @property
    def k(self) -> int:
        return len(self.lx)

    def z_class(self, z: int) -> int | None:
        """Logical class of a Z-type operator (bit i: overlap with X_i), None if an X check sees it."""
        if any(parity(z & h) for h in self.hx):
            return None
        return sum(parity(z & x) << i for i, x in enumerate(self.lx))


@dataclass(frozen=True)
class Check:
    """Z-type check read by one ancilla. `order` is the CNOT order; a flag brackets all but the ends."""

    order: tuple[int, ...]
    flag: bool = False

    @property
    def mask(self) -> int:
        return mask_of(self.order)


@dataclass(frozen=True)
class BlockDesign:
    code: Code
    plus: int  # qubits reset in |+>; the others in |0>
    layers: tuple[tuple[tuple[int, int], ...], ...]  # encoder CNOT layers (control, target), in time order
    reps: tuple[int, ...]  # disjoint logical-Z representatives, one per output
    pre: tuple[Check, ...] = ()
    post: tuple[Check, ...] = ()
    verify_x: tuple[tuple[int, ...], ...] = ()  # X-type stabilizers of |+>^k read before T
    zz: tuple[tuple[int, ...], ...] = ()  # CNOT orders of the ZZ checks: round 1 for each output, then round 2
    pre_seq: tuple[tuple[int, int], ...] = ()  # global CNOT sequence (check, slot) of the pre stage
    post_seq: tuple[tuple[int, int], ...] = ()  # same for [ZZ round 1, post checks, ZZ round 2]

    @property
    def cnots(self) -> int:
        return sum(map(len, self.layers))


# ---------------------------------------------------------------------------- encoder synthesis


def check_encoder(design: BlockDesign) -> None:
    """The encoder maps |+>/|0> inputs to the state fixed by hx, lx (X type) and hz (Z type)."""
    code = design.code
    cols = [0] * code.n
    pl = supp(design.plus)
    if len(pl) != len(code.hx) + code.k:
        raise SourceCircuitError("wrong number of |+> inputs")
    for i, q in enumerate(pl):
        cols[q] = 1 << i
    for layer in design.layers:
        used = [q for ct in layer for q in ct]
        if len(used) != len(set(used)):
            raise SourceCircuitError("CNOTs of a layer overlap")
        for c, t in layer:
            cols[t] ^= cols[c]
    rows = [mask_of(q for q in range(code.n) if cols[q] >> i & 1) for i in range(len(pl))]
    sp = _Span()
    if not all(sp.add(r, 0) for r in rows):
        raise SourceCircuitError("encoder rows are dependent")
    if any(sp.add(v, 0) for v in code.hx + code.lx):
        raise SourceCircuitError("encoder output misses an X stabilizer or logical")


def random_encoder(code: Code, rng: random.Random, noise: float = 1.0) -> tuple[int, tuple]:
    """Greedy layered synthesis, run backwards from the code state: each layer is a matching of
    CNOTs that lowers the weight of the generator matrix in the basis of the current pivots."""
    n = code.n
    rows = list(code.hx + code.lx)
    perm = list(range(n))
    rng.shuffle(perm)
    piv: list[int] = []
    for q in perm:  # random information set, reduced row echelon form
        i = next((i for i in range(len(piv), len(rows)) if rows[i] >> q & 1), None)
        if i is None:
            continue
        j = len(piv)
        rows[i], rows[j] = rows[j], rows[i]
        rows = [r ^ rows[j] if a != j and r >> q & 1 else r for a, r in enumerate(rows)]
        piv.append(q)
        if len(piv) == len(rows):
            break
    # pivot exchanges that lower the total weight
    best = sum(r.bit_count() for r in rows)
    for _ in range(3 * n):
        q = rng.randrange(n)
        if q in piv:
            continue
        cand = [i for i, r in enumerate(rows) if r >> q & 1]
        if not cand:
            continue
        i = rng.choice(cand)
        new = [r ^ rows[i] if a != i and r >> q & 1 else r for a, r in enumerate(rows)]
        w = sum(r.bit_count() for r in new)
        if w <= best:
            rows, best = new, w
            piv[i] = q
    col = np.array([sum((r >> q & 1) << i for i, r in enumerate(rows)) for q in range(n)], dtype=np.uint64)
    is_piv = np.zeros(n, dtype=bool)
    is_piv[piv] = True
    npr = np.random.default_rng(rng.getrandbits(32))
    back = []
    while np.any(col[~is_piv]):
        w = np.bitwise_count(col).astype(int)
        gain = w[None, :] - np.bitwise_count(col[:, None] ^ col[None, :]).astype(int)  # gain[c, t]
        gain[:, is_piv] = 0
        gain[col == 0, :] = 0
        np.fill_diagonal(gain, 0)
        c, t = np.nonzero(gain > 0)
        score = gain[c, t] + noise * npr.random(len(c)) + 0.5 * (w[t] == gain[c, t])
        used = np.zeros(n, dtype=bool)
        layer = []
        for a in np.argsort(-score):
            if used[c[a]] or used[t[a]]:
                continue
            used[c[a]] = used[t[a]] = True
            layer.append((int(c[a]), int(t[a])))
        for a, b in layer:
            col[b] ^= col[a]
        back.append(tuple(layer))
    return mask_of(piv), tuple(reversed(back))


# --------------------------------------------------------------------------------- schedules


def schedule_checks(checks: Sequence[Check], rng: random.Random, first: dict[int, int] | None = None,
                    ) -> tuple[list[Check], list[tuple[int, int]], int]:
    """Random greedy layer-by-layer schedule. Returns the checks with their CNOT orders, the global
    CNOT sequence as (check, slot) and its depth. first[q] = j: check j must touch q before others."""
    first = first or {}
    left = [set(c.order) for c in checks]
    nslots = [len(c.order) + 2 * c.flag for c in checks]
    order: list[list[int]] = [[] for _ in checks]
    slot = [0] * len(checks)
    seq, depth = [], 0
    deg = defaultdict(int)
    for c in checks:
        for q in c.order:
            deg[q] += 1
    blocked = dict(first)
    while any(s < m for s, m in zip(slot, nslots)):
        busy: set[int] = set()
        depth += 1
        todo = [j for j in range(len(checks)) if slot[j] < nslots[j]]
        todo.sort(key=lambda j: (-(nslots[j] - slot[j]), rng.random()))
        placed = []
        for j in todo:
            if checks[j].flag and slot[j] in (1, nslots[j] - 2):
                placed.append((j, None))
                continue
            free = [q for q in left[j] if q not in busy and blocked.get(q, j) == j]
            if not free:
                continue
            q = max(free, key=lambda q: (deg[q], rng.random()))
            busy.add(q)
            placed.append((j, q))
        for j, q in placed:
            if q is not None:
                left[j].discard(q)
                order[j].append(q)
                deg[q] -= 1
                blocked.pop(q, None)
            seq.append((j, slot[j]))
            slot[j] += 1
        if not placed:
            raise SourceCircuitError("schedule is stuck")
    return [Check(tuple(o), c.flag) for o, c in zip(order, checks)], seq, depth


# --------------------------------------------------------------------------------- circuits


class _Timeline:
    """Operations in per-qubit order, packed as early (forward) or as late (backward) as possible."""

    def __init__(self) -> None:
        self.ops: list[tuple[Any, ...]] = []

    def add(self, *op: Any) -> None:
        self.ops.append(op)

    def pack(self, backward: bool) -> dict[int, list[tuple[Any, ...]]]:
        """Tick -> operations. Backward: ticks -1, -2, ... ending just before tick 0; forward: 1, 2, ..."""
        out: dict[int, list[tuple[Any, ...]]] = defaultdict(list)
        free: dict[Any, int] = defaultdict(lambda: 1)
        for op in (reversed(self.ops) if backward else self.ops):
            if op[0] == "BARRIER":
                top = max(free.values(), default=1)
                free = defaultdict(lambda top=top: top)
                continue
            qs = op[1:3] if op[0] == "CX" else op[1:2]
            t = max(free[q] for q in qs)
            for q in qs:
                free[q] = t + 1
            out[-t if backward else t].append(op)
        # start lives late (forward packing puts resets too early)
        if not backward:
            for t in sorted(out):
                for op in [o for o in out[t] if o[0] in ("R", "RX")]:
                    nxt = min(s for s in out if s > t and any(op[1] in o[1:3] for o in out[s] if o[0] != op[0]))
                    if nxt - 1 > t:
                        out[t].remove(op)
                        out[nxt - 1].append(op)
        else:  # end measured lives early
            for t in sorted(out, reverse=True):
                for op in [o for o in out[t] if o[0] in ("M", "MX")]:
                    prv = max(s for s in out if s < t and any(op[1] in o[1:3] for o in out[s] if o[0] not in ("M", "MX")))
                    if prv + 1 < t:
                        out[t].remove(op)
                        out[prv + 1].append(op)
        return {t: v for t, v in out.items() if v}


def _emit_checks(tl: _Timeline, checks: Sequence[Check], seq: Sequence[tuple[int, int]], anc: list, tag: str,
                 zz: dict[int, Any] | None = None) -> None:
    """zz: check index -> patch wire. The patch is touched in the middle of the check: touched first or last,
    one phase fault of the ancilla would be a logical Z of the patch."""
    zz = zz or {}
    begun: set[int] = set()
    for j, s in seq:
        c = checks[j]
        a, f = anc[j]
        slots: list[Any] = list(c.order)
        if c.flag:
            slots = [slots[0], "F", *slots[1:-1], "F", slots[-1]]
        if j not in begun:
            begun.add(j)
            tl.add("R", a)
            if c.flag:
                tl.add("RX", f)
        if j in zz and s == (len(slots) + 1) // 2:
            tl.add("CX", zz[j], a)
        tl.add("CX", f, a) if slots[s] == "F" else tl.add("CX", slots[s], a)
        if s == len(slots) - 1:
            tl.add("M", a, f"{tag}{j}")
            if c.flag:
                tl.add("MX", f, f"{tag}{j}f")


def default_seq(checks: Sequence[Check]) -> list[tuple[int, int]]:
    m = [len(c.order) + 2 * c.flag for c in checks]
    return [(j, s) for s in range(max(m, default=0)) for j in range(len(checks)) if s < m[j]]


def build_circuit(d: BlockDesign, end: str = "xz", *, tpattern: int | None = None,
                  drop_flags: bool = False, serial_pre: bool = False) -> SourceCircuit:
    """Wires: block 0..n-1, patches n..n+k-1, then ancillas (one wire per ancilla life)."""
    code = d.code
    n, k = code.n, code.k
    if end not in ("x", "xz", "deliver"):
        raise ValueError(end)
    nxt = [n + k]

    def new(c: Check) -> tuple[int, int]:
        nxt[0] += 1 + c.flag
        return nxt[0] - 1 - c.flag, nxt[0] - 1

    dets: list[tuple[list[str], str, int]] = []
    pre = _Timeline()
    for q in range(n):
        pre.add("RX" if d.plus >> q & 1 else "R", q)
    for layer in d.layers:
        for c, t in layer:
            pre.add("CX", c, t)
    for j, v in enumerate(d.verify_x):
        a = nxt[0]
        nxt[0] += 1
        pre.add("RX", a)
        for q in v:
            pre.add("CX", a, q)
        pre.add("MX", a, f"v{j}")
        dets.append(([f"v{j}"], f"v{j}", 0))
    if d.pre:
        if serial_pre:  # encoder first, then one ancilla (and flag) for all checks, one check at a time
            pre.add("BARRIER")
            _emit_checks(pre, d.pre, [(j, s) for j, c in enumerate(d.pre) for _, s in default_seq([c])],
                         [new(d.pre[0])] * len(d.pre), "a")
        else:
            _emit_checks(pre, d.pre, d.pre_seq or default_seq(d.pre), [new(c) for c in d.pre], "a")
    ticks = pre.pack(True)
    tdg = code.tdg if tpattern is None else tpattern
    ticks[0] = [("TDG" if tdg >> q & 1 else "T", q) for q in range(n)]
    ideal: list[list[tuple[Any, ...]]] = []
    fix = code.zfix
    patches = list(range(n, n + k))
    if end == "deliver":
        post = _Timeline()
        orders = d.zz or tuple(tuple(supp(r)) for r in d.reps) * 2
        checks = [*map(Check, orders[:k]), *d.post, *map(Check, orders[k:])]
        seq = d.post_seq
        if not seq:
            cut = k + len(d.post)
            seq = [(j + o, s) for o, part in ((0, checks[:k]), (k, d.post), (cut, checks[cut:]))
                   for j, s in default_seq(part)]
        m0 = k + len(d.post)
        zz = {j: patches[j] for j in range(k)} | {m0 + j: patches[j] for j in range(k)}
        _emit_checks(post, checks, seq, [new(c) for c in checks], "b", zz)
        for q in range(n):
            post.add("MX", q, f"d{q}")
        ticks |= post.pack(False)
        for j in range(len(d.post)):
            dets.append(([f"b{k + j}"], f"b{k + j}", 0))
            if d.post[j].flag:
                dets.append(([f"b{k + j}f"], f"b{k + j}f", 0))
        dets += [([f"b{i}", f"b{m0 + i}"], f"zz{i}", 0) for i in range(k)]
    else:
        if end == "xz":
            for j, h in enumerate(code.hz):
                a = nxt[0]
                nxt[0] += 1
                ideal += [[("R", a)], *([("CX", q, a)] for q in supp(h)), [("M", a, f"i{j}")]]
                dets.append(([f"i{j}"], f"i{j}", 0))
        ideal.append([("R", p) for p in patches])
        ideal += [[("CX", q, patches[i])] for i, r in enumerate(d.reps) for q in supp(r)]
        ideal.append([("MX", q, f"d{q}") for q in range(n)])
    for j, c in enumerate(d.pre):
        dets.append(([f"a{j}"], f"a{j}", 0))
        if c.flag:
            dets.append(([f"a{j}f"], f"a{j}f", 0))
    for j, h in enumerate(code.hx):
        dets.append(([f"d{q}" for q in supp(h)], f"x{j}", parity(fix & h)))
    if drop_flags:
        dets = [x for x in dets if not x[1].endswith("f")]
    seqs: list[tuple[list, bool]] = [(ticks[t], True) for t in sorted(ticks)]
    if end == "deliver":
        first = next(i for i, t in enumerate(sorted(ticks)) if t == 0)
        seqs.insert(first, ([("RX", p) for p in patches], False))
    seqs += [(o, False) for o in ideal]
    index: dict[str, int] = {}
    out_ticks = []
    for ops, noisy in seqs:
        lst = []
        for op in ops:
            if op[0] in ("M", "MX"):
                index[op[2]] = len(index)
                op = op[:2]
            lst.append(op)
        out_ticks.append(Tick(tuple(lst), noisy))
    outs = []
    for i, x in enumerate(code.lx):
        xr = tuple(index[f"d{q}"] for q in supp(x))
        zr = (index[f"b{i}"],) if end == "deliver" else ()
        outs.append(Output(((patches[i], "X"),), ((patches[i], "Z"),), xr, zr))
    # the software Z layer flips the X frame of output i by |zfix & X_i|
    for i, x in enumerate(code.lx):
        if parity(fix & x):
            raise SourceCircuitError("zfix acts on an output; choose another logical X or T pattern")
    return SourceCircuit(nxt[0], tuple(out_ticks), tuple(Detector(tuple(index[m] for m in ms), True, c, False, nm)
                                                         for ms, nm, c in dets), tuple(outs), f"{code.name}_{end}")


def schedule_post(d: BlockDesign, rng: random.Random) -> BlockDesign:
    """Random schedule of the post stage: ZZ round 1 touches a representative before anything else does."""
    k = d.code.k
    zz = [Check(tuple(supp(r))) for r in d.reps]
    checks = [*zz, *d.post, *zz]
    first = {q: j for j, r in enumerate(d.reps) for q in supp(r)}
    done, seq, _ = schedule_checks(checks, rng, first)
    m0 = k + len(d.post)
    return replace(d, post=tuple(done[k:m0]), zz=tuple(c.order for c in done[:k] + done[m0:]), post_seq=tuple(seq))


def schedule_pre(d: BlockDesign, rng: random.Random) -> BlockDesign:
    done, seq, _ = schedule_checks(d.pre, rng)
    return replace(d, pre=tuple(done), pre_seq=tuple(seq))


# ------------------------------------------------------------------------------- fault sums


def locations(circuit: SourceCircuit, ideal_wires: Iterable[int]) -> list[tuple[str, int, list[tuple[int, tuple]]]]:
    """(kind, tick, [(weight in units of p/15, fault)]). Faults on ideal wires are removed; the rest of a
    two-qubit fault that touches one is kept."""
    bad = set(ideal_wires)
    out = []
    for loc in fault_locations(circuit):
        w = UNIT // len(loc.faults)
        lst = []
        for pos, paulis in loc.faults:
            keep = tuple(x for x in paulis if x[0] not in bad)
            if keep:
                lst.append((w, (pos, keep)))
        if lst:
            out.append((loc.kind, loc.tick, lst))
    return out


def group_ok(res: FaultResult, mask: int) -> Fraction:
    """P(accept and every class bit in mask is 0)."""
    tot = Fraction(0)
    for s in res.sectors:
        basis: list[int] = []
        for b in s.basis:
            v = b & mask
            for u in basis:
                v = min(v, v ^ u)
            if v:
                basis.append(v)
        v = s.c0 & mask
        for u in sorted(basis, reverse=True):
            v = min(v, v ^ u)
        if v == 0:
            tot += s.probability / (1 << len(basis))
    return tot


@dataclass
class FaultSums:
    """Coefficients of x^w (x = p/(1-p)), common factor (1-p)^locations removed. acc[0] = 1."""

    locations: int
    acc: list[Fraction]
    any_err: list[Fraction]
    group: list[list[Fraction]]  # [order][group]
    joint: list[list[Fraction]] = field(default_factory=list)  # pairs, [g][h] for g < h, accept and both wrong
    classes: dict[str, Fraction] = field(default_factory=dict)  # malignant pairs (any output) by class pair
    malignant_configurations: list[int] = field(default_factory=list)
    distinct_labels: int = 0

    def rates(self, p: float) -> dict[str, Any]:
        x = p / (1 - p)
        s = lambda c: sum(float(v) * x ** i for i, v in enumerate(c))
        a = s(self.acc)
        g = [s([o[i] for o in self.group]) / a for i in range(len(self.group[0]))]
        return {"acceptance": (1 - p) ** self.locations * a, "any_output_error": s(self.any_err) / a,
                "group_error": g, "mean_group_error": sum(g) / len(g), "max_group_error": max(g)}


def _values(comp: CompiledSource, lab: int, gm: Sequence[int], cache: dict):
    v = cache.get(lab)
    if v is None:
        r = comp.evaluate_label(lab)
        if r.acceptance == 0:
            v = (Fraction(0), Fraction(0), (Fraction(0),) * len(gm), r)
        else:
            v = (r.acceptance, r.acceptance * r.infidelity, tuple(r.acceptance - group_ok(r, m) for m in gm), r)
        cache[lab] = v
    return v


def classify(circuit: SourceCircuit, n: int) -> Any:
    """Location class from the tick of the T layer and the wires: encoder, pre_check, t_layer, post_check,
    readout; idles of block qubits are split by stage."""
    tt = next(i for i, t in enumerate(circuit.ticks) if t.ops and t.ops[0][0] in ("T", "TDG"))

    def f(kind: str, tick: int, fault) -> str:
        qs = [q for q, _ in fault[1]]
        block = all(q < n for q in qs)
        if tick == tt:
            return "t_layer"
        side = "pre" if tick < tt else "post"
        if kind == "IDLE" and block:
            return f"idle_{side}"
        if side == "pre":
            return "encoder" if block and kind != "D2A" else "pre_check"
        return "readout" if kind == "MEAS" and block else "post_check"
    return f


def enumerate_faults(circuit: SourceCircuit, code: Code, order: int = 2, ideal_wires: Iterable[int] | None = None,
                     detail: bool = True, comp: CompiledSource | None = None) -> FaultSums:
    n, k = code.n, code.k
    comp = comp or compile_source(circuit)
    ideal_wires = range(n, n + k) if ideal_wires is None else ideal_wires
    locs = locations(circuit, ideal_wires)
    gm = [mask_of(g) for g in code.groups]
    G = range(len(gm))
    cache: dict = {}
    cls = classify(circuit, n)
    names: dict[str, int] = {}
    anc2 = {(i, op[1:]) for i, t in enumerate(circuit.ticks) for op in t.ops if op[0] == "CX" and max(op[1:]) >= n}
    anc_at = {(i, q) for i, pair in anc2 for q in pair}
    by_label: dict[int, dict[int, int]] = {}
    per_loc = []
    for kind, tick, lst in locs:
        fl: dict[tuple[int, int], int] = defaultdict(int)
        for w, fault in lst:
            lab = comp.fault_label(fault)
            if lab == 0:
                continue
            kd = "D2A" if kind == "D2" and any((tick, q) in anc_at for q, _ in fault[1]) else kind
            c = names.setdefault(cls(kd, tick, fault), len(names)) if detail else 0
            fl[(lab, c)] += w
        for (lab, c), w in fl.items():
            d = by_label.setdefault(lab, {})
            d[c] = d.get(c, 0) + w
        per_loc.append(list(fl.items()))
    inv = {v: a for a, v in names.items()}
    N = len(locs)
    out = FaultSums(N, [Fraction(1)], [Fraction(0)], [[Fraction(0)] * len(gm)], distinct_labels=len(by_label))
    # singles: the weight of faults with label 0 (no effect) is N*UNIT minus the rest
    tot = {lab: sum(d.values()) for lab, d in by_label.items()}
    dropped = N * UNIT - sum(tot.values())
    a1, e1, g1, m1 = Fraction(dropped), Fraction(0), [Fraction(0)] * len(gm), 0
    for lab, w in tot.items():
        a, e, g, _ = _values(comp, lab, gm, cache)
        if a:
            a1 += w * a
            e1 += w * e
            m1 += e > 0
            for i in G:
                g1[i] += w * g[i]
    out.acc.append(a1 / UNIT)
    out.any_err.append(e1 / UNIT)
    out.group.append([v / UNIT for v in g1])
    out.malignant_configurations.append(m1)
    if order < 2:
        return out
    # pairs of distinct locations; label 0 is kept as an ordinary label
    tot[0] = tot.get(0, 0) + dropped
    zero_loc = [UNIT - sum(w for _, w in fl) for fl in per_loc]
    rigid, n_ = comp.rigid_mask, comp.n
    low = (1 << n_) - 1
    post = comp._cut["post"] << n_
    buckets: dict[int, list[int]] = defaultdict(list)
    for lab in tot:
        buckets[lab & rigid].append(lab)
    xor_w: dict[int, int] = defaultdict(int)  # 2 * (sum over ordered-free pairs) by XOR label
    pair_cls: dict[int, dict[tuple[int, int], int]] = defaultdict(lambda: defaultdict(int))

    def alive(x: int) -> bool:
        return not (x & rigid) and (bool(x & low) or not x & post)

    for lst in buckets.values():
        groups: dict[int, list[int]] = defaultdict(list)
        for lab in lst:
            groups[lab & low].append(lab)
        keys = list(groups)
        for i, ka in enumerate(keys):
            for kb in keys[i:]:
                if ka == kb:  # A cancels: the rest of the detector flips must cancel too
                    sub: dict[int, list[int]] = defaultdict(list)
                    for lab in groups[ka]:
                        sub[lab & post].append(lab)
                    for s in sub.values():
                        for u, x in enumerate(s):
                            for y in s[u:]:
                                xor_w[x ^ y] += tot[x] * tot[y] * (1 if x == y else 2)
                else:
                    for x in groups[ka]:
                        for y in groups[kb]:
                            xor_w[x ^ y] += 2 * tot[x] * tot[y]
    # remove pairs inside one location (each location: total weight squared, ordered pairs incl. equal)
    for fl, z in zip(per_loc, zero_loc):
        items = [(lab, w) for (lab, _), w in fl]
        if z:
            items.append((0, z))
        for x, wx in items:
            for y, wy in items:
                if alive(x ^ y):
                    xor_w[x ^ y] -= wx * wy
    a2, e2, g2, m2 = Fraction(0), Fraction(0), [Fraction(0)] * len(gm), 0
    joint = [[Fraction(0)] * len(gm) for _ in G]
    bad: dict[int, Fraction] = {}
    for x, w in xor_w.items():
        if not w:
            continue
        a, e, g, r = _values(comp, x, gm, cache)
        if not a:
            continue
        a2 += w * a
        if e:
            bad[x] = e
            e2 += w * e
            for i in G:
                g2[i] += w * g[i]
            if detail and len(gm) > 1:
                for i in G:
                    if g[i]:
                        for j in range(i + 1, len(gm)):
                            if g[j]:
                                joint[i][j] += w * (g[i] + g[j] - (a - group_ok(r, gm[i] | gm[j])))
    sc = 2 * UNIT * UNIT
    out.acc.append(a2 / sc)
    out.any_err.append(e2 / sc)
    out.group.append([v / sc for v in g2])
    out.joint = [[v / sc for v in row] for row in joint]
    if detail and not e1:  # two faults of one location multiply to a third, so no such pair is malignant here
        res: dict[str, Fraction] = defaultdict(Fraction)
        cnt = 0
        for lst in buckets.values():
            for i, x in enumerate(lst):
                for y in lst[i + 1:]:
                    e = bad.get(x ^ y)
                    if e is None:
                        continue
                    cnt += 1
                    for cx, wx in by_label.get(x, {}).items():
                        for cy, wy in by_label.get(y, {}).items():
                            res["+".join(sorted((inv[cx], inv[cy])))] += wx * wy * e
        out.classes = {a: v / UNIT ** 2 for a, v in sorted(res.items(), key=lambda t: -t[1]) if v}
        out.malignant_configurations.append(cnt)
        if sum(out.classes.values()) != out.any_err[2]:
            raise AssertionError("class breakdown does not add up")
    return out


def sample_triples(circuit: SourceCircuit, code: Code, shots: int, seed: int) -> dict[str, Any]:
    """Unbiased estimate of the third-order coefficients (of x^3, as in `FaultSums`). Ordered triples of
    elementary faults are drawn in proportion to weight among those whose rigid detector flips cancel;
    triples that repeat a location score 0."""
    comp = compile_source(circuit)
    rng = np.random.default_rng(seed)
    rigid = comp.rigid_mask
    buckets: dict[int, list[tuple[int, int, int]]] = defaultdict(list)  # key -> (label, weight, location)
    for i, (_, _, lst) in enumerate(locations(circuit, range(code.n, code.n + code.k))):
        null = UNIT
        for w, fault in lst:
            lab = comp.fault_label(fault)
            buckets[lab & rigid].append((lab, w, i))
            null -= w
        if null:
            buckets[0].append((0, null, i))
    keys = sorted(buckets)
    index = {v: i for i, v in enumerate(keys)}
    wk = np.array([sum(w for _, w, _ in buckets[v]) for v in keys], dtype=float)
    ia, ib, ic = [], [], []
    for a, u in enumerate(keys):
        for b, v in enumerate(keys):
            c = index.get(u ^ v)
            if c is not None:
                ia.append(a), ib.append(b), ic.append(c)
    tri = np.array([ia, ib, ic])
    prob = wk[tri[0]] * wk[tri[1]] * wk[tri[2]]
    total = prob.sum()
    pick = rng.choice(len(prob), size=shots, p=prob / total)
    inner = [np.cumsum([w for _, w, _ in buckets[v]]) for v in keys]
    gm = [mask_of(g) for g in code.groups]
    sums = np.zeros((2 + len(gm), 2))
    cache: dict = {}
    u = rng.random((shots, 3))
    for s in range(shots):
        fs = []
        for j in range(3):
            b = tri[j][pick[s]]
            fs.append(buckets[keys[b]][int(np.searchsorted(inner[b], u[s, j] * inner[b][-1], side="right"))])
        if len({f[2] for f in fs}) < 3:
            continue
        a, e, g, _ = _values(comp, fs[0][0] ^ fs[1][0] ^ fs[2][0], gm, cache)
        if a:
            v = np.array([float(a), float(e), *map(float, g)])
            sums[:, 0] += v
            sums[:, 1] += v * v
    sc = total / 6 / UNIT ** 3
    mean = sums[:, 0] / shots
    err = np.sqrt(np.maximum(sums[:, 1] / shots - mean ** 2, 0) / shots)
    return {"shots": shots, "seed": seed, "acc3": (mean[0] * sc, err[0] * sc), "any3": (mean[1] * sc, err[1] * sc),
            "group3": [(m * sc, r * sc) for m, r in zip(mean[2:], err[2:])]}


def monte_carlo(circuit: SourceCircuit, code: Code, p: float, shots: int, seed: int) -> dict[str, Any]:
    """Direct sampling at rate p, all orders: sums over shots of acceptance and of accepted error (exact per shot)."""
    comp = compile_source(circuit)
    rng = np.random.default_rng(seed)
    locs = [([comp.fault_label(f) for _, f in lst], np.cumsum([w for w, _ in lst]) / UNIT)
            for _, _, lst in locations(circuit, range(code.n, code.n + code.k))]
    gm = [mask_of(g) for g in code.groups]
    cache: dict = {}
    counts = rng.binomial(len(locs), p, size=shots)
    acc, any_, sq = 0.0, 0.0, 0.0
    grp = [0.0] * len(gm)
    both = 0.0
    for c in counts:
        lab = 0
        if c:
            for i in rng.choice(len(locs), size=c, replace=False):
                labs, cum = locs[i]
                j = int(np.searchsorted(cum, rng.random(), side="right"))
                if j < len(labs):
                    lab ^= labs[j]
        if lab & comp.rigid_mask:
            continue
        a, e, g, _ = _values(comp, lab, gm, cache)
        if a:
            acc += float(a)
            any_ += float(e)
            sq += float(e) ** 2
            grp = [x + float(y) for x, y in zip(grp, g)]
            both += sum(y > 0 for y in g) > 1
    return {"p": p, "shots": shots, "seed": seed, "accepted": acc, "any_error": any_, "any_error_sq": sq,
            "group_error": grp, "shots_with_two_or_more_wrong_outputs_possible": both}


# --------------------------------------------------------------------------------- stored designs


def _tup(v: Any) -> Any:
    return tuple(_tup(a) for a in v) if isinstance(v, (list, tuple)) else v


def code_to_json(c: Code) -> dict[str, Any]:
    h = lambda v: [hex(x) for x in v]
    return {"name": c.name, "n": c.n, "hx": h(c.hx), "hz": h(c.hz), "lx": h(c.lx), "tdg": hex(c.tdg), "zfix": hex(c.zfix),
            "groups": c.groups, "phase": c.phase, "dz": c.dz}


def code_from_json(j: dict[str, Any]) -> Code:
    h = lambda v: tuple(int(x, 16) for x in v)
    return Code(j["name"], j["n"], h(j["hx"]), h(j["hz"]), h(j["lx"]), int(j["tdg"], 16), int(j["zfix"], 16),
                _tup(j["groups"]), _tup(j["phase"]), j["dz"])


def design_to_json(d: BlockDesign) -> dict[str, Any]:
    return {"plus": supp(d.plus), "layers": d.layers, "reps": [supp(r) for r in d.reps],
            "pre": [[c.order, c.flag] for c in d.pre], "post": [[c.order, c.flag] for c in d.post],
            "verify_x": d.verify_x, "zz": d.zz, "pre_seq": d.pre_seq, "post_seq": d.post_seq}


def design_from_json(code: Code, j: dict[str, Any]) -> BlockDesign:
    ch = lambda v: tuple(Check(tuple(o), f) for o, f in v)
    return BlockDesign(code, mask_of(j["plus"]), _tup(j["layers"]), tuple(mask_of(r) for r in j["reps"]), ch(j["pre"]),
                       ch(j["post"]), _tup(j["verify_x"]), _tup(j["zz"]), _tup(j["pre_seq"]), _tup(j["post_seq"]))


def available() -> dict[str, list[str]]:
    return {k: sorted(v["designs"]) for k, v in json.loads(DATA.read_text()).items()}


def load_design(name: str, variant: str = "cover") -> BlockDesign:
    j = json.loads(DATA.read_text())[name]
    d = design_from_json(code_from_json(j["code"]), j["designs"][variant])
    check_encoder(d)
    return d


def block_interface(name: str, variant: str = "cover") -> dict[str, Any]:
    """What a delivery circuit needs. `ticks`: resets, encoder, any pre-T checks and the T layer (IR ticks on
    wires 0..n-1). `z_checks`: Z checks to measure after the first ZZ round has touched the representatives."""
    d = load_design(name, variant)
    c = build_circuit(d, "x")
    tt = next(i for i, t in enumerate(c.ticks) if t.ops[0][0] in ("T", "TDG"))
    return {"design": d, "code": d.code, "ticks": c.ticks[: tt + 1], "pre_checks": d.pre, "z_checks": d.post,
            "zz_orders": d.zz, "t_pattern": ["TDG" if d.code.tdg >> q & 1 else "T" for q in range(d.code.n)],
            "software_z": supp(d.code.zfix), "representatives": [supp(r) for r in d.reps], "frame_rule": frame_rule(d),
            "x_checks": [supp(h) for h in d.code.hx], "outputs": d.code.groups}


def to_block_spec(d: BlockDesign) -> Any:
    """The same design as input for `transversal_delivery.build_delivery` (CNOT orders are not carried over)."""
    from .transversal_delivery import BlockSpec

    c = d.code
    spec = BlockSpec(c.name, c.n, c.hx, c.hz, c.lx, d.reps, c.tdg, d.plus, d.layers, c.zfix,
                     tuple(mask_of(v) for v in d.verify_x), tuple(x.mask for x in d.pre), tuple(x.mask for x in d.post))
    spec.validate()
    return spec


def cost(circuit: SourceCircuit, d: BlockDesign, end: str) -> dict[str, int]:
    """Qubits, ticks and qubit-ticks of the noisy part. `qubits` reuses ancillas (peak of live wires,
    counting every block qubit from the first tick); `wires` gives one physical qubit to every ancilla life."""
    n, k = d.code.n, d.code.k
    noisy = [t for t in circuit.ticks if t.noisy]
    live: dict[int, list[int]] = {}
    for i, t in enumerate(noisy):
        for op in t.ops:
            for q in op[1:]:
                if q >= n + k or q < n:
                    live.setdefault(q, [i, i])[1] = i
    anc = [sum(a <= i <= b for q, (a, b) in live.items() if q >= n) for i in range(len(noisy))]
    ticks = len(noisy)
    qubits = n + max(anc, default=0)
    cx = sum(op[0] == "CX" for t in noisy for op in t.ops)
    return {"block_qubits": n, "ancilla_lives": sum(q >= n for q in live), "peak_qubits": qubits, "ticks": ticks,
            "cnots": cx, "encoder_cnots": d.cnots, "qubit_ticks": qubits * ticks,
            "live_qubit_ticks": sum(b - a + 1 for a, b in live.values())}


# ---------------------------------------------------------------------- delivery design checks


def frame_rule(d: BlockDesign) -> list[dict[str, Any]]:
    """Per output i: apply X^m to patch i, m = outcome of Z(rep_i) Z(patch_i); apply Z^s, s = parity of the
    block's X readout on X_i. X_i may be changed by any X check, whose parity is even when accepted."""
    rows = []
    for i, (x, r) in enumerate(zip(d.code.lx, d.reps)):
        if [parity(r & y) for y in d.code.lx] != [int(i == j) for j in range(d.code.k)]:
            raise SourceCircuitError(f"representative {i} is not Z of output {i} alone")
        if any(parity(r & h) for h in d.code.hx) or any(r & q for q in d.reps[:i]):
            raise SourceCircuitError(f"representative {i} is not a logical Z disjoint from the others")
        rows.append({"output": i, "zz_block_qubits": supp(r), "patch_X_from": f"zz{i}", "patch_Z_from_readout_of": supp(x)})
    return rows


def surface_patch(d: int) -> dict[str, list[int]]:
    """Rotated patch, qubit r*d + c, d odd. Row 0 is a logical Z, column 0 a logical X. The X discs of the top
    edge sit on columns (0,1), (2,3), ..."""
    if d % 2 == 0:
        raise ValueError("odd distance only")
    xs, zs = [], []
    for r in range(-1, d):
        for c in range(-1, d):
            qs = [a * d + b for a in (r, r + 1) for b in (c, c + 1) if 0 <= a < d and 0 <= b < d]
            is_x = (r + c) % 2 == 1 if d % 2 else False
            if len(qs) == 4 or (len(qs) == 2 and ((r in (-1, d - 1)) == is_x)):
                (xs if is_x else zs).append(mask_of(qs))
    out = {"x": xs, "z": zs, "lz": mask_of(range(d)), "lx": mask_of(range(0, d * d, d))}
    if len(xs) + len(zs) != d * d - 1 or any(parity(a & b) for a in xs for b in zs + [out["lz"]]) \
            or any(parity(out["lx"] & b) for b in zs):
        raise AssertionError("bad patch")
    return out


@dataclass(frozen=True)
class MergedCode:
    n: int
    hx: tuple[int, ...]
    hz: tuple[int, ...]
    boundary: tuple[int, ...]
    lx: tuple[int, ...]  # X_i(block) X(patch i), dressed so that it commutes with the boundary checks
    lz: tuple[int, ...]  # Z(patch i)
    dressed: int  # X checks of the block that survive only in products with patch discs


def merged_code(code: Code, reps: Sequence[int], patch_d: int, mode: str = "pairs") -> MergedCode:
    """Block and k patches while the ZZ checks are on. The boundary checks Z1, Z2 Z3, Z4 Z5, ... of a patch
    carry the block qubits of the representative, so that their product is Z(rep) Z(row). mode "pairs": 1, 2, 1
    block qubits (arXiv:2606.16199); "singles": one per check; "product": only the product is measured."""
    if mode not in ("pairs", "singles", "product"):
        raise ValueError(mode)
    n, k = code.n, code.k
    P = surface_patch(patch_d)
    hx, hz, bd, lx, lz = list(code.hx), list(code.hz), [], [], []
    for i, rep in enumerate(reps):
        off = n + i * patch_d ** 2
        hx += [v << off for v in P["x"]]
        hz += [v << off for v in P["z"]]
        lx.append(code.lx[i] | P["lx"] << off)
        lz.append(P["lz"] << off)
        q = supp(rep)
        cells = [[0]] + [[c, c + 1] for c in range(1, patch_d, 2)]
        parts = [[a] for a in q] if mode == "singles" else [q[:1], q[1:3]] + [[a] for a in q[3:]]
        if len(parts) > len(cells):
            raise ValueError("patch too small for the representative")
        parts += [[]] * (len(cells) - len(parts))
        checks = [mask_of(a) | mask_of(off + c for c in b) for a, b in zip(parts, cells)]
        bd += [rep | P["lz"] << off] if mode == "product" else checks
    # X checks that commute with every boundary check
    eqs = [(sum(parity(h & b) << j for j, h in enumerate(hx)), 0) for b in bd]
    ker = _solve(eqs, (1 << len(hx)) - 1)[1]
    keep = []
    for v in ker:
        acc = 0
        for j in supp(v):
            acc ^= hx[j]
        keep.append(acc)
    # logical X of an output, multiplied by X checks until it commutes with every boundary check
    lfix = []
    for x in lx:
        sol = _solve([(e, parity(x & b)) for (e, _), b in zip(eqs, bd)], (1 << len(hx)) - 1)
        if sol is None:
            raise AssertionError("a logical X is lost in the merge")
        for j in supp(sol[0]):
            x ^= hx[j]
        lfix.append(x)
    lx = lfix
    total = n + k * patch_d ** 2
    dressed = sum(any(parity(h & b) for b in bd) for h in code.hx)
    sp = _Span()
    rz = sum(sp.add(v, 0) for v in hz + bd)
    if total - rz - len(keep) != k:
        raise AssertionError("merged code does not have k logical qubits")
    return MergedCode(total, tuple(keep), tuple(hz + bd), tuple(bd), tuple(lx), tuple(lz), dressed)


def min_undetected(checks: Sequence[int], logicals: Sequence[int], n: int, wmax: int = 4,
                   restrict: int | None = None) -> dict[str, Any]:
    """Least weight of an error (support mask) that no check sees and some logical does, up to weight wmax <= 4,
    by meeting syndromes of half weight. restrict: only these qubits can fail."""
    qs = supp(restrict) if restrict is not None else list(range(n))
    m = len(checks)
    syn = {q: sum((h >> q & 1) << j for j, h in enumerate(checks)) for q in qs}
    log = {q: sum((h >> q & 1) << j for j, h in enumerate(logicals)) for q in qs}
    half: dict[int, dict[int, list[tuple[int, ...]]]] = {0: {0: [()]}, 1: defaultdict(list), 2: defaultdict(list)}
    for q in qs:
        half[1][syn[q]].append((q,))
    if wmax > 2:
        for i, a in enumerate(qs):
            for b in qs[i + 1:]:
                half[2][syn[a] ^ syn[b]].append((a, b))
    for w in range(1, wmax + 1):
        a, b = w // 2, w - w // 2
        found = set()
        for s, left in half[a].items():
            right = half[b].get(s)
            if not right:
                continue
            for u in left:
                for v in right:
                    if len({*u, *v}) == w:
                        lg = 0
                        for q in (*u, *v):
                            lg ^= log[q]
                        if lg:
                            found.add(tuple(sorted((*u, *v))))
        if found:
            ex = min(found)
            return {"distance": w, "count": len(found), "example": list(ex)}
    return {"distance_at_least": wmax + 1, "checks": m}
