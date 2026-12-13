"""Independent sparse statevector interpreter for small L-PPM compute schedules.

Used only as a test oracle for the gadget compiler. It shares no code with the
compiler (`prog.py`) or with the competition verifier. Expression parsing is
re-implemented here from the competition's stated grammar: literals 0/1, bit
names, parentheses, NOT (~ or !), AND (&), XOR (^), OR (|), in that precedence.
"""
from __future__ import annotations

import cmath
import math
import random
import re
from typing import Dict, List, Optional

_TOK = re.compile(r"\s*([A-Za-z_][A-Za-z0-9_]*|[01]|[~!&^|()])")


def eval_expr(s: str, env: Dict[str, int]) -> int:
    toks = _TOK.findall(s)
    pos = 0

    def peek():
        return toks[pos] if pos < len(toks) else None

    def take():
        nonlocal pos
        t = toks[pos]
        pos += 1
        return t

    def p_or():
        v = p_xor()
        while peek() == "|":
            take()
            v = v | p_xor()
        return v

    def p_xor():
        v = p_and()
        while peek() == "^":
            take()
            v = v ^ p_and()
        return v

    def p_and():
        v = p_not()
        while peek() == "&":
            take()
            v = v & p_not()
        return v

    def p_not():
        if peek() in ("~", "!"):
            take()
            return 1 - p_not()
        return p_atom()

    def p_atom():
        t = take()
        if t == "(":
            v = p_or()
            assert take() == ")"
            return v
        if t in ("0", "1"):
            return int(t)
        if t not in env:
            raise KeyError(f"unknown bit {t}")
        return env[t]

    v = p_or()
    assert pos == len(toks), f"trailing tokens in {s!r}"
    return v


class Sim:
    def __init__(self, rng: random.Random) -> None:
        self.pos: Dict[str, int] = {}
        self.state: Dict[int, complex] = {0: 1.0}
        self.env: Dict[str, int] = {}
        self.rng = rng
        self.next_slot = 0

    def _slot(self, q: str) -> int:
        if q not in self.pos:
            self.pos[q] = self.next_slot
            self.next_slot += 1
        return self.pos[q]

    # --- state preparation -------------------------------------------------
    def set_io_state(self, names: List[str], amps: Dict[int, complex]) -> None:
        """amps keyed by integer whose bit i is the value of names[i]."""
        slots = [self._slot(q) for q in names]
        st: Dict[int, complex] = {}
        for k, a in amps.items():
            b = 0
            for i, s in enumerate(slots):
                if (k >> i) & 1:
                    b |= 1 << s
            st[b] = a
        self.state = st

    def alloc(self, q: str, basis: str) -> None:
        s = self._slot(q)
        if basis == "0":
            return
        if basis == "1":
            self.state = {b | (1 << s): a for b, a in self.state.items()}
            return
        if basis == "+":
            new: Dict[int, complex] = {}
            for b, a in self.state.items():
                new[b] = new.get(b, 0) + a / math.sqrt(2)
                new[b | (1 << s)] = new.get(b | (1 << s), 0) + a / math.sqrt(2)
            self.state = new
            return
        raise ValueError(basis)

    def alloc_tof(self, qs: List[str]) -> None:
        su, sv, sw = (self._slot(q) for q in qs)
        new: Dict[int, complex] = {}
        for b, a in self.state.items():
            for u in (0, 1):
                for v in (0, 1):
                    nb = b | (u << su) | (v << sv) | ((u & v) << sw)
                    new[nb] = new.get(nb, 0) + a / 2
        self.state = new

    # --- gates ---------------------------------------------------------------
    def clif(self, q: str, g: str) -> None:
        s = self.pos[q]
        m = 1 << s
        new: Dict[int, complex] = {}
        for b, a in self.state.items():
            bit = (b >> s) & 1
            if g == "X":
                new[b ^ m] = new.get(b ^ m, 0) + a
            elif g == "Z":
                new[b] = new.get(b, 0) + (-a if bit else a)
            elif g == "Y":
                new[b ^ m] = new.get(b ^ m, 0) + (a * (-1j) if bit else a * 1j)
            elif g == "S":
                new[b] = new.get(b, 0) + (a * 1j if bit else a)
            elif g == "Sdg":
                new[b] = new.get(b, 0) + (a * -1j if bit else a)
            elif g == "H":
                r = a / math.sqrt(2)
                b0, b1 = b & ~m, b | m
                new[b0] = new.get(b0, 0) + r
                new[b1] = new.get(b1, 0) + (-r if bit else r)
            elif g == "I":
                new[b] = new.get(b, 0) + a
            else:
                raise ValueError(g)
        self.state = {k: v for k, v in new.items() if abs(v) > 1e-13}

    def _apply_pauli(self, pauli: Dict[str, str]) -> Dict[int, complex]:
        out: Dict[int, complex] = {}
        for b, a in self.state.items():
            nb, ph = b, a
            for q, p in pauli.items():
                s = self.pos[q]
                bit = (b >> s) & 1
                if p == "X":
                    nb ^= 1 << s
                elif p == "Z":
                    ph = -ph if bit else ph
                elif p == "Y":
                    nb ^= 1 << s
                    ph = ph * (-1j if bit else 1j)
            out[nb] = out.get(nb, 0) + ph
        return out

    def measure(self, pauli: Dict[str, str], forced: Optional[int] = None) -> int:
        pp = self._apply_pauli(pauli)
        ev = sum((self.state[b].conjugate() * pp.get(b, 0)) for b in self.state).real
        p0 = max(0.0, min(1.0, (1 + ev) / 2))
        if forced is not None:
            m = forced
        else:
            m = 0 if self.rng.random() < p0 else 1
        prob = p0 if m == 0 else 1 - p0
        if prob < 1e-12:
            m = 1 - m
            prob = 1 - prob
        sgn = 1 if m == 0 else -1
        new: Dict[int, complex] = {}
        for b in set(self.state) | set(pp):
            v = (self.state.get(b, 0) + sgn * pp.get(b, 0)) / 2
            if abs(v) > 1e-13:
                new[b] = v
        nrm = math.sqrt(sum(abs(v) ** 2 for v in new.values()))
        self.state = {b: v / nrm for b, v in new.items()}
        return m

    def measure_1q(self, q: str, basis: str) -> int:
        if basis == "X":
            self.clif(q, "H")
        elif basis == "Y":
            self.clif(q, "Sdg")
            self.clif(q, "H")
        m = self.measure({q: "Z"})
        s = self.pos[q]
        # reset to |0> and drop the slot (state is now a product in this slot)
        self.state = {(b & ~(1 << s)): a for b, a in self.state.items()}
        del self.pos[q]
        return m

    # --- schedule interpreter ------------------------------------------------
    def run(self, comp: dict, forced: Optional[Dict[str, int]] = None) -> None:
        forced = forced or {}
        for cyc in comp["cycles"]:
            for op in cyc.get("alloc", []):
                if op["op"] == "INIT":
                    self.alloc(op["q"], op["basis"])
                elif op["op"] == "MAGIC_IN":
                    assert op["state_type"] in ("TOF",), op
                    self.alloc_tof(op["qubits"])
                else:
                    raise ValueError(op)
            for ph in ("pre_clif",):
                for op in cyc.get(ph, []):
                    if op.get("cond") is None or eval_expr(op["cond"], self.env):
                        self.clif(op["q"], op["gate"])
            pend = {}
            for op in cyc.get("ppms", []):
                active = op.get("cond") is None or eval_expr(op["cond"], self.env)
                if not active:
                    pend[op["out"]] = 0
                    continue
                pauli = dict(op["pauli"])
                for q, cp in (op.get("cond_pauli") or {}).items():
                    if eval_expr(cp["cond"], self.env):
                        pauli[q] = cp["pauli"]
                pend[op["out"]] = self.measure(pauli, forced.get(op["out"]))
            for op in cyc.get("post_clif", []):
                if op.get("cond") is None or eval_expr(op["cond"], self.env):
                    self.clif(op["q"], op["gate"])
            for op in cyc.get("meas", []):
                pend[op["out"]] = self.measure_1q(op["q"], op["basis"])
            self.env.update(pend)
        for q, fr in comp.get("final_pauli_frame", {}).items():
            if "X" in fr and eval_expr(fr["X"], self.env):
                self.clif(q, "X")
            if "Z" in fr and eval_expr(fr["Z"], self.env):
                self.clif(q, "Z")

    def io_state(self, names: List[str]) -> Dict[int, complex]:
        assert set(self.pos) == set(names), f"leaked qubits: {set(self.pos) - set(names)}"
        slots = [self.pos[q] for q in names]
        out: Dict[int, complex] = {}
        for b, a in self.state.items():
            k = 0
            for i, s in enumerate(slots):
                if (b >> s) & 1:
                    k |= 1 << i
            out[k] = out.get(k, 0) + a
        return out


def fidelity_up_to_phase(a: Dict[int, complex], b: Dict[int, complex]) -> float:
    ov = sum(a.get(k, 0).conjugate() * v for k, v in b.items())
    na = math.sqrt(sum(abs(v) ** 2 for v in a.values()))
    nb = math.sqrt(sum(abs(v) ** 2 for v in b.values()))
    return abs(ov) / (na * nb)
