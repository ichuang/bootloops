"""Compile reversible classical logic into a competition L-PPM compute schedule.

Model (custom_msd_arithmetic_competition SPECIFICATION.md §1, §2):
  * cycles t = 1..T, phases alloc -> pre_clif -> ppms -> post_clif -> meas;
  * measurement bits produced in cycle t are usable from cycle t+1;
  * every non-I/O qubit is freed by MEAS_1Q at a fixed cycle;
  * no free multi-qubit Cliffords: CNOT/CZ are built from PPMs and ancillas.

Every logical qubit carries a Pauli frame (physical = X^fx Z^fz |logical>).
Frames are cleared with free conditional single-qubit Paulis (pre_clif) as soon
as their bits exist; otherwise they are folded into measurement outcomes.

Gadgets (each verified against the independent `sim.py` in tests):
  copy_new(P)            fresh t = P                 1 cycle, no magic
  xor_into(t, P)         t ^= P                      2 cycles, 1 ancilla
  and_new(A, B)          fresh w = A*B               3 cycles, 1 TOF state + 1 ancilla
  unand(w, A, B)         measure-based uncompute     X measurement + conditional CZ (2 cycles)
  uncopy(t, P)           measure-based uncompute of a linear copy (X measurement, free fix)
where A, B, P are Parities: XOR of qubits plus a constant bit.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .expr import ONE, ZERO, Expr


class Q:
    """A live logical qubit."""

    __slots__ = ("name", "free_at", "fx", "fz", "io", "alive", "last_ppm")

    def __init__(self, name: str, free_at: int, io: bool = False) -> None:
        self.name = name
        self.free_at = free_at
        self.fx = ZERO
        self.fz = ZERO
        self.io = io
        self.alive = True
        self.last_ppm = 0

    def __repr__(self) -> str:
        return f"Q({self.name})"


@dataclass(frozen=True)
class Parity:
    qubits: Tuple[Q, ...]
    const: int = 0

    @staticmethod
    def of(*qs: Q, const: int = 0) -> "Parity":
        # cancel duplicates mod 2
        cnt: Dict[int, Q] = {}
        for q in qs:
            if id(q) in cnt:
                del cnt[id(q)]
            else:
                cnt[id(q)] = q
        return Parity(tuple(cnt.values()), const & 1)

    def __xor__(self, other: "Parity") -> "Parity":
        return Parity.of(*(self.qubits + other.qubits), const=self.const ^ other.const)

    def neg(self) -> "Parity":
        return Parity(self.qubits, self.const ^ 1)


def P(*qs: Q, const: int = 0) -> Parity:
    return Parity.of(*qs, const=const)


class Prog:
    def __init__(self, io_qubits: Dict[str, object], prefix: str = "_") -> None:
        self.io_spec = io_qubits
        self.cycles: Dict[int, Dict[str, list]] = {}
        self.bit_cycle: Dict[str, int] = {}
        self.ctr = 0
        self.prefix = prefix
        self.magic_events: List[Tuple[int, List[str], dict]] = []
        self.T = 0
        self.io: Dict[str, Q] = {}
        self.n_and = 0
        for v in io_qubits.values():
            for item in v:  # type: ignore[union-attr]
                for qn in (item if isinstance(item, list) else [item]):
                    self.io[qn] = Q(qn, 1, io=True)
        self.live: Dict[str, Q] = dict(self.io)

    # --- low level -------------------------------------------------------------
    def _c(self, t: int) -> Dict[str, list]:
        assert t >= 1
        if t > self.T:
            self.T = t
        return self.cycles.setdefault(t, {"alloc": [], "pre_clif": [], "ppms": [], "post_clif": [], "meas": []})

    def _name(self, kind: str) -> str:
        self.ctr += 1
        return f"{self.prefix}{kind}{self.ctr}"

    def _new_bit(self, t: int) -> str:
        b = self._name("m")
        self.bit_cycle[b] = t
        return b

    def _ready(self, e: Expr, t: int) -> bool:
        return all(self.bit_cycle[b] <= t - 1 for b in e.bits())

    def settle(self, q: Q, t: int) -> None:
        """Apply any frame whose bits exist as free conditional Paulis in pre_clif of cycle t."""
        if t <= q.last_ppm:  # pre_clif(t) would act before a PPM already folded at t
            return
        if not q.fx.is_zero() and self._ready(q.fx, t):
            op = {"op": "LOCAL_CLIF", "q": q.name, "gate": "X"}
            if not q.fx.is_one():
                op["cond"] = q.fx.render()
            self._c(t)["pre_clif"].append(op)
            q.fx = ZERO
        if not q.fz.is_zero() and self._ready(q.fz, t):
            op = {"op": "LOCAL_CLIF", "q": q.name, "gate": "Z"}
            if not q.fz.is_one():
                op["cond"] = q.fz.render()
            self._c(t)["pre_clif"].append(op)
            q.fz = ZERO

    def _fold(self, q: Q, p: str) -> Expr:
        if p == "Z":
            return q.fx
        if p == "X":
            return q.fz
        return q.fx ^ q.fz

    def new_qubit(self, t: int, basis: str, kind: str = "a") -> Q:
        q = Q(self._name(kind), t)
        self._c(t)["alloc"].append({"op": "INIT", "q": q.name, "basis": basis})
        self.live[q.name] = q
        return q

    def ppm(self, t: int, pauli: Dict[Q, str], cond: Optional[Expr] = None,
            cond_pauli: Optional[Dict[Q, Tuple[str, Expr]]] = None) -> Expr:
        """Measure a Pauli product at cycle t; return the logical outcome expression."""
        cond_pauli = cond_pauli or {}
        fold = ZERO
        for q, p in pauli.items():
            assert q.alive and q.free_at <= t, (q, t, q.free_at)
            self.settle(q, t)
            fold = fold ^ self._fold(q, p)
        for q, (p, ce) in cond_pauli.items():
            assert q.alive and q.free_at <= t, (q, t, q.free_at)
            assert q not in pauli
            self.settle(q, t)
            fold = fold ^ (ce & self._fold(q, p))
        out = self._new_bit(t)
        op: dict = {"op": "PPM", "pauli": {q.name: p for q, p in pauli.items()}, "out": out}
        live_cp = {q: (p, ce) for q, (p, ce) in cond_pauli.items() if not ce.is_zero()}
        if live_cp:
            op["cond_pauli"] = {q.name: ({"pauli": p, "cond": ce.render()}) for q, (p, ce) in live_cp.items()}
        if cond is not None:
            assert self._ready(cond, t)
            op["cond"] = cond.render()
            fold = cond & fold
        for _, (_, ce) in live_cp.items():
            assert self._ready(ce, t)
        self._c(t)["ppms"].append(op)
        for q in list(pauli) + list(cond_pauli):
            q.free_at = t + 1
            q.last_ppm = t
        return Expr.bit(out) ^ fold

    def meas(self, t: int, q: Q, basis: str) -> Expr:
        assert q.alive and not q.io and q.free_at <= t + 1 and q.last_ppm <= t, (q, t, q.free_at)
        self.settle(q, t)
        fold = self._fold(q, basis)
        out = self._new_bit(t)
        self._c(t)["meas"].append({"op": "MEAS_1Q", "q": q.name, "basis": basis, "out": out})
        q.alive = False
        del self.live[q.name]
        return Expr.bit(out) ^ fold

    # --- gadgets -----------------------------------------------------------------
    def copy_new(self, p: Parity, t_min: int = 1) -> Q:
        assert p.qubits
        t = max([t_min] + [q.free_at for q in p.qubits])
        tq = self.new_qubit(t, "+", "c")
        m = self.ppm(t, {tq: "Z", **{q: "Z" for q in p.qubits}})
        tq.fx = tq.fx ^ m ^ Expr.const(p.const)
        tq.free_at = t + 1
        return tq

    def xor_into(self, tgt: Q, p: Parity) -> None:
        if not p.qubits:
            if p.const:
                tgt.fx = tgt.fx ^ ONE
            return
        assert all(q is not tgt for q in p.qubits)
        t = max([q.free_at for q in p.qubits] + [tgt.free_at - 1, 1])
        anc = self.new_qubit(t, "+", "x")
        m1 = self.ppm(t, {anc: "Z", **{q: "Z" for q in p.qubits}})
        m2 = self.ppm(t + 1, {anc: "X", tgt: "X"})
        m3 = self.meas(t + 1, anc, "Z")
        tgt.fx = tgt.fx ^ m1 ^ m3 ^ Expr.const(p.const)
        for q in p.qubits:
            q.fz = q.fz ^ m2

    def and_new(self, a: Parity, b: Parity) -> Q:
        """Fresh w = a*b from one TOF state (gate teleportation of the controls)."""
        assert a.qubits and b.qubits
        self.n_and += 1
        ta = max([1] + [q.free_at for q in a.qubits])
        tb = max([1] + [q.free_at for q in b.qubits])
        overlap = {id(q) for q in a.qubits} & {id(q) for q in b.qubits}
        if overlap and tb <= ta:  # shared qubit: second PPM strictly after the first
            tb = ta + 1
        t0 = min(ta, tb)
        u, v, w = Q(self._name("u"), t0), Q(self._name("v"), t0), Q(self._name("w"), t0)
        op = {"op": "MAGIC_IN", "qubits": [u.name, v.name, w.name], "state_type": "TOF",
              "batch_id": None, "state_idx": None}
        self._c(t0)["alloc"].append(op)
        self.magic_events.append((t0, [u.name, v.name, w.name], op))
        for q in (u, v, w):
            self.live[q.name] = q
        s1 = self.ppm(ta, {u: "Z", **{q: "Z" for q in a.qubits}}) ^ Expr.const(a.const)
        r1 = self.meas(ta, u, "X")
        s2 = self.ppm(tb, {v: "Z", **{q: "Z" for q in b.qubits}}) ^ Expr.const(b.const)
        r2 = self.meas(tb, v, "X")
        for q in a.qubits:
            q.fz = q.fz ^ r1
        for q in b.qubits:
            q.fz = q.fz ^ r2
        w.fx = w.fx ^ (s1 & s2)
        c = s1 | s2
        tf = max([ta, tb]) + 1
        tf = max([tf] + [q.free_at for q in a.qubits + b.qubits])
        anc = self.new_qubit(tf, "+", "f")
        cp: Dict[Q, Tuple[str, Expr]] = {}
        for q in a.qubits:
            cp[q] = ("Z", s2)
        for q in b.qubits:
            if q in cp:
                cp[q] = ("Z", cp[q][1] ^ s1)
            else:
                cp[q] = ("Z", s1)
        m1 = self.ppm(tf, {anc: "Z"}, cond=c, cond_pauli=cp)
        w.free_at = max(w.free_at, tf + 1)
        m2 = self.ppm(tf + 1, {anc: "X", w: "X"}, cond=c)
        m3 = self.meas(tf + 1, anc, "Z")
        w.fx = w.fx ^ (c & (m1 ^ m3)) ^ (s2 & Expr.const(a.const)) ^ (s1 & Expr.const(b.const))
        for q, (_, ce) in cp.items():
            q.fz = q.fz ^ (ce & m2)
        return w

    def unand(self, w: Q, a: Parity, b: Parity) -> None:
        """Uncompute w = a*b: X-measure w, then a conditional CZ(a', b') with constant fix-ups."""
        t = w.free_at
        r = self.meas(t, w, "X")
        ka, kb = Expr.const(a.const), Expr.const(b.const)
        for q in b.qubits:
            q.fz = q.fz ^ (r & ka)
            q.free_at = max(q.free_at, t + 1)
        for q in a.qubits:
            q.fz = q.fz ^ (r & kb)
            q.free_at = max(q.free_at, t + 1)
        rb = [self.bit_cycle[x] + 1 for x in r.bits()]  # r folds w's Z frame: wait for those bits
        t1 = max([t + 1] + rb + [q.free_at for q in a.qubits])
        anc = self.new_qubit(t1, "+", "z")
        m1 = self.ppm(t1, {anc: "Z", **{q: "Z" for q in a.qubits}}, cond=r)
        t2 = max([t1 + 1] + [q.free_at for q in b.qubits])
        anc.free_at = t2
        m2 = self.ppm(t2, {anc: "X", **{q: "Z" for q in b.qubits}}, cond=r)
        m3 = self.meas(t2, anc, "Z")
        for q in a.qubits:
            q.fz = q.fz ^ m2
        for q in b.qubits:
            q.fz = q.fz ^ (r & (m1 ^ m3))

    def uncopy(self, tq: Q, p: Parity) -> None:
        """tq == p (linear copy): X-measure and push the phase onto p's qubits."""
        t = tq.free_at
        r = self.meas(t, tq, "X")
        for q in p.qubits:
            q.fz = q.fz ^ r
            q.free_at = max(q.free_at, t + 1)  # frame now depends on r: no earlier use

    def cx_multi(self, ctrl: Parity, targets: Sequence[Q]) -> None:
        """Every target ^= ctrl (one ancilla, 2 cycles)."""
        if not targets:
            return
        if not ctrl.qubits:
            if ctrl.const:
                for q in targets:
                    q.fx = q.fx ^ ONE
            return
        t = max([q.free_at for q in ctrl.qubits] + [q.free_at - 1 for q in targets] + [1])
        anc = self.new_qubit(t, "+", "x")
        m1 = self.ppm(t, {anc: "Z", **{q: "Z" for q in ctrl.qubits}})
        m2 = self.ppm(t + 1, {anc: "X", **{q: "X" for q in targets}})
        m3 = self.meas(t + 1, anc, "Z")
        for q in targets:
            q.fx = q.fx ^ m1 ^ m3 ^ Expr.const(ctrl.const)
        for q in ctrl.qubits:
            q.fz = q.fz ^ m2

    def cz_multi(self, ctrl: Parity, targets: Sequence[Q]) -> None:
        """Phase (-1)^(ctrl * t) for every target t (one ancilla, 2 cycles)."""
        if not targets:
            return
        if ctrl.const:
            for q in targets:
                q.fz = q.fz ^ ONE
        if not ctrl.qubits:
            return
        t = max([q.free_at for q in ctrl.qubits] + [q.free_at - 1 for q in targets] + [1])
        anc = self.new_qubit(t, "+", "z")
        m1 = self.ppm(t, {anc: "Z", **{q: "Z" for q in ctrl.qubits}})
        m2 = self.ppm(t + 1, {anc: "X", **{q: "Z" for q in targets}})
        m3 = self.meas(t + 1, anc, "Z")
        for q in targets:
            q.fz = q.fz ^ m1 ^ m3
        for q in ctrl.qubits:
            q.fz = q.fz ^ m2

    def local(self, q: Q, gate: str) -> None:
        """Diagonal single-qubit Clifford (Z, S, Sdg) on a live qubit, frame-aware."""
        assert gate in ("Z", "S", "Sdg")
        t = max(q.free_at, q.last_ppm + 1, 1)
        self._c(t)["pre_clif"].append({"op": "LOCAL_CLIF", "q": q.name, "gate": gate})
        if gate in ("S", "Sdg"):
            q.fz = q.fz ^ q.fx

    def toffoli_into(self, tgt: Q, a: Parity, b: Parity) -> None:
        w = self.and_new(a, b)
        self.xor_into(tgt, P(w))
        self.unand(w, a, b)

    # --- output -----------------------------------------------------------------
    def finish(self, benchmark_id: str, benchmark: str) -> dict:
        leaked = [q for q in self.live.values() if not q.io]
        assert not leaked, f"unfreed ancillas: {leaked[:5]}"
        T = max(self.T, 1)
        cycles = []
        for t in range(1, T + 1):
            c = self.cycles.get(t, {"alloc": [], "pre_clif": [], "ppms": [], "post_clif": [], "meas": []})
            d = {"t": t}
            d.update({k: c[k] for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas") if c[k]})
            cycles.append(d)
        fpf: Dict[str, Dict[str, str]] = {}
        for q in self.io.values():
            fr: Dict[str, str] = {}
            if not q.fx.is_zero():
                fr["X"] = q.fx.render()
            if not q.fz.is_zero():
                fr["Z"] = q.fz.render()
            if fr:
                fpf[q.name] = fr
        return {
            "schema_version": "lppm-compute-v1",
            "benchmark_id": benchmark_id,
            "benchmark": benchmark,
            "T_comp": T,
            "io_qubits": self.io_spec,
            "cycles": cycles,
            "final_pauli_frame": fpf,
        }
