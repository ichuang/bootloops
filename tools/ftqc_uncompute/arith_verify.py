"""Zero-trust arithmetic functional verifier for competition OpenQASM 3.0 circuits.

Verifies two independent obligations on a dynamic KickMix / OpenQASM 3.0 circuit:
  1. **Cleanliness & HMR branch-injectivity** (no dirty resets, no uncleaned
     scratch qubits, outcome-independent basis outputs, and cancelled HMR
     kickback phase), either unconditionally via `cuts.verify_with_cuts` or under
     domain constraints `0 <= reg < M` via a linear-size Tseitin CNF + CaDiCaL
     `--lrat` proof checked by `ftqc_codes.lrat.check`.
  2. **All-input arithmetic equivalence** against canonical specifications for
     `CQ-Add`, `QQ-Add`, `CQ-Mul`, `QQ-Mul`, `CQ-ModMul`, and `QQ-ModMul`, via
     `cuts.prove_relation` (algebraic multilinear elimination with `@cut`/`@probe`)
     and/or a Tseitin SAT miter discharged by CaDiCaL `--lrat` (with a small-width
     pure-Python exhaustive fallback when `cadical` is absent).
"""

from __future__ import annotations

from fractions import Fraction
import math
import os
import re
import tempfile
import time
from typing import Any, Sequence

from .adapters.qiskit_qasm3 import parse_qasm3_with_metadata
from .cuts import CutResult, prove_relation, verify_with_cuts
from .gf2 import ANF_ONE, ANF_ZERO, anf_var
from .ir_kickmix import ANNOTATION_OPS, KickMixCircuit


SUPPORTED_ARITH_TASKS = frozenset(
    {"CQ-Add", "QQ-Add", "CQ-Mul", "QQ-Mul", "CQ-ModMul", "QQ-ModMul"}
)


def _circuit_op_counts(circuit: KickMixCircuit) -> dict[str, int]:
    """Summarize gate counts matching `algorithm_cert._kmx_op_counts`."""
    counts: dict[str, int] = {
        "T": 0,
        "CCX": 0,
        "CCZ": 0,
        "CSWAP": 0,
        "HMR": 0,
        "CX": 0,
        "CZ": 0,
        "SWAP": 0,
        "X": 0,
        "Z": 0,
        "S": 0,
        "R": 0,
        "NEG": 0,
        "ROT": 0,
        "COND_FIXUP": 0,
    }
    for op in circuit.ops:
        k = op.kind
        if k in ("PUSH_CONDITION", "POP_CONDITION", "INFO_TAG", "DEBUG_PRINT"):
            continue
        if k == "Z_POW":
            assert op.angle is not None
            red = op.angle % Fraction(2, 1)
            if red in (Fraction(1, 4), Fraction(7, 4)):
                counts["T"] += 1
            elif red in (Fraction(1, 2), Fraction(3, 2)):
                counts["S"] += 1
            elif red == Fraction(1, 1):
                counts["Z"] += 1
            elif red != 0:
                counts["ROT"] += 1
        elif k in counts:
            counts[k] += 1
        else:
            counts[k] = counts.get(k, 0) + 1
        if op.condition is not None:
            counts["COND_FIXUP"] += 1
    return counts


class _CNFBuilder:
    """Linear-size Tseitin CNF builder compatible with `ftqc_codes.sat.solve`."""

    def __init__(self, primary_inputs: int, eval_fn: Any) -> None:
        self.n = int(primary_inputs)
        self.nvars = max(0, int(primary_inputs))
        self.clauses: list[list[int]] = []
        self._eval_fn = eval_fn
        # Allocate fixed constant variables `false_lit` and `true_lit` once.
        self._false_var = self.new_var()
        self.clauses.append([-self._false_var])
        self._true_var = self.new_var()
        self.clauses.append([self._true_var])

    @property
    def false_lit(self) -> int:
        return self._false_var

    @property
    def true_lit(self) -> int:
        return self._true_var

    def new_var(self) -> int:
        self.nvars += 1
        return self.nvars

    def add_clause(self, lits: Sequence[int]) -> None:
        self.clauses.append([int(x) for x in lits])

    def lit_not(self, a: int) -> int:
        if a == self.false_lit:
            return self.true_lit
        if a == self.true_lit:
            return self.false_lit
        return -a

    def lit_and(self, a: int, b: int) -> int:
        if a == self.false_lit or b == self.false_lit:
            return self.false_lit
        if a == self.true_lit:
            return b
        if b == self.true_lit:
            return a
        if a == b:
            return a
        if a == -b:
            return self.false_lit
        z = self.new_var()
        self.clauses.append([-a, -b, z])
        self.clauses.append([a, -z])
        self.clauses.append([b, -z])
        return z

    def lit_or(self, a: int, b: int) -> int:
        if a == self.true_lit or b == self.true_lit:
            return self.true_lit
        if a == self.false_lit:
            return b
        if b == self.false_lit:
            return a
        if a == b:
            return a
        if a == -b:
            return self.true_lit
        z = self.new_var()
        self.clauses.append([a, b, -z])
        self.clauses.append([-a, z])
        self.clauses.append([-b, z])
        return z

    def lit_xor(self, a: int, b: int) -> int:
        if a == self.false_lit:
            return b
        if b == self.false_lit:
            return a
        if a == self.true_lit:
            return -b if abs(b) != self.true_lit and abs(b) != self.false_lit else self.lit_not(b)
        if b == self.true_lit:
            return self.lit_not(a)
        if a == b:
            return self.false_lit
        if a == -b:
            return self.true_lit
        z = self.new_var()
        self.clauses.append([-a, -b, -z])
        self.clauses.append([a, b, -z])
        self.clauses.append([a, -b, z])
        self.clauses.append([-a, b, z])
        return z

    def lit_ite(self, sel: int, t_val: int, f_val: int) -> int:
        if sel == self.true_lit:
            return t_val
        if sel == self.false_lit:
            return f_val
        if t_val == f_val:
            return t_val
        # z == ((sel & t_val) | (~sel & f_val))
        return self.lit_or(self.lit_and(sel, t_val), self.lit_and(self.lit_not(sel), f_val))

    def lit_maj3(self, a: int, b: int, c: int) -> int:
        ab = self.lit_and(a, b)
        ac = self.lit_and(a, c)
        bc = self.lit_and(b, c)
        return self.lit_or(ab, self.lit_or(ac, bc))

    def assert_all_true(self, lits: Sequence[int]) -> None:
        for l in lits:
            self.clauses.append([int(l)])

    def assert_any_true(self, lits: Sequence[int]) -> None:
        filtered = [int(l) for l in lits if int(l) != self.false_lit]
        if any(l == self.true_lit for l in filtered):
            return
        if not filtered:
            # Force contradiction.
            self.clauses.append([self.false_lit])
            return
        self.clauses.append(filtered)

    def add_lt_const(self, reg_lits: Sequence[int], bound: int) -> int:
        """Return a literal that is TRUE iff unsigned little-endian `reg_lits < bound`."""
        n = len(reg_lits)
        if bound <= 0:
            return self.false_lit
        if bound >= (1 << n):
            return self.true_lit
        # Prefix comparison MSB down to LSB.
        strict_lt = self.false_lit
        eq_prefix = self.true_lit
        for k in range(n - 1, -1, -1):
            b_k = (bound >> k) & 1
            x_k = reg_lits[k]
            if b_k == 1:
                strict_lt = self.lit_or(strict_lt, self.lit_and(eq_prefix, self.lit_not(x_k)))
                eq_prefix = self.lit_and(eq_prefix, x_k)
            else:
                eq_prefix = self.lit_and(eq_prefix, self.lit_not(x_k))
        return strict_lt

    def add_ripple_add(self, xs: Sequence[int], ys: Sequence[int], carry_in: int | None = None) -> tuple[list[int], int]:
        """Linear-size ripple-carry adder on same-length little-endian vectors."""
        assert len(xs) == len(ys)
        c = self.false_lit if carry_in is None else carry_in
        out: list[int] = []
        for x, y in zip(xs, ys):
            s = self.lit_xor(self.lit_xor(x, y), c)
            c = self.lit_maj3(x, y, c)
            out.append(s)
        return out, c

    def add_const_bits(self, width: int, value: int) -> list[int]:
        return [self.true_lit if ((value >> i) & 1) else self.false_lit for i in range(width)]

    def add_eq_vec(self, xs: Sequence[int], ys: Sequence[int]) -> int:
        eq = self.true_lit
        for x, y in zip(xs, ys):
            same = self.lit_not(self.lit_xor(x, y))
            eq = self.lit_and(eq, same)
        return eq

    def add_mul(self, xs: Sequence[int], ys: Sequence[int], out_width: int) -> list[int]:
        """Schoolbook bit-level multiplier truncated to `out_width` LSBs."""
        acc = [self.false_lit] * out_width
        for j, yj in enumerate(ys):
            if j >= out_width:
                break
            row = [self.false_lit] * out_width
            for i, xi in enumerate(xs):
                if i + j >= out_width:
                    break
                row[i + j] = self.lit_and(xi, yj)
            acc, _ = self.add_ripple_add(acc, row)
        return acc

    def add_mod_const(self, val_lits: Sequence[int], modulus: int, out_width: int) -> list[int]:
        """Compute `val % modulus` cleanly via MSB-first shift-and-conditional-subtract."""
        # Working register needs enough bits to hold (2 * modulus - 1) without overflow.
        work_w = max(len(val_lits), modulus.bit_length()) + 1
        rem = [self.false_lit] * work_w
        mod_bits = self.add_const_bits(work_w, modulus)
        inv_mod_bits = [self.lit_not(b) for b in mod_bits]
        for bit_idx in range(len(val_lits) - 1, -1, -1):
            shifted = [val_lits[bit_idx]] + rem[:-1]
            # shifted_ge_mod <=> shifted + (~mod + 1) has carry_out == 1
            diff, borrow_not = self.add_ripple_add(shifted, inv_mod_bits, carry_in=self.true_lit)
            rem = [self.lit_ite(borrow_not, diff[k], shifted[k]) for k in range(work_w)]
        return rem[:out_width]

    def dimacs(self) -> str:
        lines = [f"p cnf {self.nvars} {len(self.clauses)}"]
        for cl in self.clauses:
            lines.append(" ".join(str(x) for x in cl) + " 0")
        return "\n".join(lines) + "\n"

    def holds(self, word: int) -> bool:
        return bool(self._eval_fn(word))


def _simulate_circuit_symbolic_cnf(
    cnf: _CNFBuilder,
    circuit: KickMixCircuit,
    input_vars: dict[int, int],
    *,
    outcome_vars: list[int] | None = None,
) -> dict[str, Any]:
    """Compile a `KickMixCircuit` linearly into Tseitin literals over `cnf`.

    Returns output qubit literals, classical bit literals, reset hazard literals,
    HMR pi-phase parity literal, and indicator of whether any non-pi Z_POW occurred.
    """
    q_lits = [input_vars.get(q, cnf.false_lit) for q in range(circuit.num_qubits)]
    c_lits = [cnf.false_lit for _ in range(circuit.num_bits)]
    cond_stack: list[int] = []
    reset_hazards: list[tuple[int, int, int]] = []  # (op_index, qubit, cond_lit)
    phase_pi_lit = cnf.false_lit
    non_pi_phase = False
    probes: dict[str, list[int]] = {}
    out_outcomes: list[int] = []
    out_idx = 0

    for op_idx, op in enumerate(circuit.ops):
        kind = op.kind
        if kind == "INFO_TAG":
            tag = op.info_tag or ""
            if tag.startswith("@probe:"):
                probes[tag[7:]] = list(q_lits)
            continue
        if kind in ANNOTATION_OPS:
            continue
        if kind == "PUSH_CONDITION":
            top = cond_stack[-1] if cond_stack else cnf.true_lit
            cond_stack.append(cnf.lit_and(top, c_lits[op.condition]))
            continue
        if kind == "POP_CONDITION":
            if cond_stack:
                cond_stack.pop()
            continue

        active = cond_stack[-1] if cond_stack else cnf.true_lit
        if op.condition is not None:
            active = cnf.lit_and(active, c_lits[op.condition])

        if kind == "X":
            q = op.qubits[0]
            q_lits[q] = cnf.lit_xor(q_lits[q], active)
        elif kind == "CX":
            c, t = op.qubits
            q_lits[t] = cnf.lit_xor(q_lits[t], cnf.lit_and(active, q_lits[c]))
        elif kind == "CCX":
            c1, c2, t = op.qubits
            trig = cnf.lit_and(active, cnf.lit_and(q_lits[c1], q_lits[c2]))
            q_lits[t] = cnf.lit_xor(q_lits[t], trig)
        elif kind == "SWAP":
            q1, q2 = op.qubits
            diff = cnf.lit_and(active, cnf.lit_xor(q_lits[q1], q_lits[q2]))
            q_lits[q1] = cnf.lit_xor(q_lits[q1], diff)
            q_lits[q2] = cnf.lit_xor(q_lits[q2], diff)
        elif kind == "CSWAP":
            c, q1, q2 = op.qubits
            diff = cnf.lit_and(cnf.lit_and(active, q_lits[c]), cnf.lit_xor(q_lits[q1], q_lits[q2]))
            q_lits[q1] = cnf.lit_xor(q_lits[q1], diff)
            q_lits[q2] = cnf.lit_xor(q_lits[q2], diff)
        elif kind == "NEG":
            phase_pi_lit = cnf.lit_xor(phase_pi_lit, active)
        elif kind == "Z":
            phase_pi_lit = cnf.lit_xor(phase_pi_lit, cnf.lit_and(active, q_lits[op.qubits[0]]))
        elif kind == "CZ":
            c1, c2 = op.qubits
            phase_pi_lit = cnf.lit_xor(
                phase_pi_lit, cnf.lit_and(active, cnf.lit_and(q_lits[c1], q_lits[c2]))
            )
        elif kind == "CCZ":
            c1, c2, c3 = op.qubits
            trig = cnf.lit_and(active, cnf.lit_and(q_lits[c1], cnf.lit_and(q_lits[c2], q_lits[c3])))
            phase_pi_lit = cnf.lit_xor(phase_pi_lit, trig)
        elif kind == "Z_POW":
            assert op.angle is not None
            red = op.angle % Fraction(2, 1)
            if red == Fraction(1, 1):
                phase_pi_lit = cnf.lit_xor(phase_pi_lit, cnf.lit_and(active, q_lits[op.qubits[0]]))
            elif red != 0:
                non_pi_phase = True
        elif kind == "R":
            q = op.qubits[0]
            reset_hazards.append((op_idx, q, cnf.lit_and(active, q_lits[q])))
            q_lits[q] = cnf.lit_and(q_lits[q], cnf.lit_not(active))
        elif kind == "HMR":
            q, b = op.qubits[0], op.bits[0]
            if outcome_vars is not None and out_idx < len(outcome_vars):
                r_lit = outcome_vars[out_idx]
            else:
                r_lit = cnf.new_var()
            out_outcomes.append(r_lit)
            out_idx += 1
            phase_pi_lit = cnf.lit_xor(
                phase_pi_lit, cnf.lit_and(active, cnf.lit_and(r_lit, q_lits[q]))
            )
            not_act = cnf.lit_not(active)
            c_lits[b] = cnf.lit_xor(cnf.lit_and(c_lits[b], not_act), cnf.lit_and(active, r_lit))
            q_lits[q] = cnf.lit_and(q_lits[q], not_act)
        elif kind == "BIT_STORE0":
            b = op.bits[0]
            c_lits[b] = cnf.lit_and(c_lits[b], cnf.lit_not(active))
        elif kind == "BIT_STORE1":
            b = op.bits[0]
            c_lits[b] = cnf.lit_xor(cnf.lit_and(c_lits[b], cnf.lit_not(active)), active)
        elif kind == "BIT_INVERT":
            b = op.bits[0]
            c_lits[b] = cnf.lit_xor(c_lits[b], active)

    return {
        "q_lits": q_lits,
        "c_lits": c_lits,
        "reset_hazards": reset_hazards,
        "phase_pi_lit": phase_pi_lit,
        "non_pi_phase": non_pi_phase,
        "probes": probes,
        "outcome_vars": out_outcomes,
    }


def _concrete_eval_circuit(
    circuit: KickMixCircuit,
    input_vals: dict[int, int],
    outcomes: Sequence[int] = (),
) -> dict[str, Any]:
    """Exact Boolean simulation for one concrete `(input_vals, outcomes)` assignment."""
    q = [input_vals.get(i, 0) & 1 for i in range(circuit.num_qubits)]
    c = [0 for _ in range(circuit.num_bits)]
    cond_stack: list[int] = []
    dirty_resets: list[tuple[int, int]] = []
    phase_mod2 = 0
    non_pi_phase = False
    out_idx = 0
    probes: dict[str, list[int]] = {}

    for op_idx, op in enumerate(circuit.ops):
        kind = op.kind
        if kind == "INFO_TAG":
            tag = op.info_tag or ""
            if tag.startswith("@probe:"):
                probes[tag[7:]] = list(q)
            continue
        if kind in ANNOTATION_OPS:
            continue
        if kind == "PUSH_CONDITION":
            top = cond_stack[-1] if cond_stack else 1
            cond_stack.append(top & c[op.condition])
            continue
        if kind == "POP_CONDITION":
            if cond_stack:
                cond_stack.pop()
            continue
        active = cond_stack[-1] if cond_stack else 1
        if op.condition is not None:
            active &= c[op.condition]
        if not active:
            continue

        if kind == "X":
            q[op.qubits[0]] ^= 1
        elif kind == "CX":
            q[op.qubits[1]] ^= q[op.qubits[0]]
        elif kind == "CCX":
            q[op.qubits[2]] ^= q[op.qubits[0]] & q[op.qubits[1]]
        elif kind == "SWAP":
            q1, q2 = op.qubits
            q[q1], q[q2] = q[q2], q[q1]
        elif kind == "CSWAP":
            ctrl, q1, q2 = op.qubits
            if q[ctrl]:
                q[q1], q[q2] = q[q2], q[q1]
        elif kind == "NEG":
            phase_mod2 ^= 1
        elif kind == "Z":
            phase_mod2 ^= q[op.qubits[0]]
        elif kind == "CZ":
            phase_mod2 ^= q[op.qubits[0]] & q[op.qubits[1]]
        elif kind == "CCZ":
            phase_mod2 ^= q[op.qubits[0]] & q[op.qubits[1]] & q[op.qubits[2]]
        elif kind == "Z_POW":
            assert op.angle is not None
            red = op.angle % Fraction(2, 1)
            if red == Fraction(1, 1):
                phase_mod2 ^= q[op.qubits[0]]
            elif red != 0:
                non_pi_phase = True
        elif kind == "R":
            if q[op.qubits[0]] != 0:
                dirty_resets.append((op_idx, op.qubits[0]))
            q[op.qubits[0]] = 0
        elif kind == "HMR":
            r = outcomes[out_idx] & 1 if out_idx < len(outcomes) else 0
            out_idx += 1
            phase_mod2 ^= r & q[op.qubits[0]]
            c[op.bits[0]] = r
            q[op.qubits[0]] = 0
        elif kind == "BIT_STORE0":
            c[op.bits[0]] = 0
        elif kind == "BIT_STORE1":
            c[op.bits[0]] = 1
        elif kind == "BIT_INVERT":
            c[op.bits[0]] ^= 1

    return {
        "q": q,
        "c": c,
        "dirty_resets": dirty_resets,
        "phase_mod2": phase_mod2,
        "non_pi_phase": non_pi_phase,
        "num_hmr": out_idx,
        "probes": probes,
    }


def _resolve_layout(
    circuit: KickMixCircuit,
    metadata: dict[str, Any],
    problem_spec: dict[str, Any],
) -> dict[str, Any]:
    """Resolve authoritative input/output/scratch/domain register bindings."""
    task = str(problem_spec.get("task", ""))
    if task not in SUPPORTED_ARITH_TASKS:
        raise ValueError(f"Unsupported arithmetic task {task!r}")

    regs = dict(metadata.get("registers", {}))
    roles = dict(metadata.get("roles", {}))
    n = int(problem_spec.get("width", problem_spec.get("n", 0)))
    if n <= 0:
        raise ValueError("problem_spec must specify positive integer 'width' (or 'n')")

    a_wires = list(regs.get("a", []))
    b_wires = list(regs.get("b", []))
    out_wires = list(regs.get("out", []))
    cout_wires = list(regs.get("cout", []))

    if not a_wires:
        raise ValueError("OpenQASM circuit must declare `// @register ... q a ...`")
    if len(a_wires) != n:
        raise ValueError(f"Register `a` width mismatch: expected {n}, got {len(a_wires)}")

    if task.startswith("QQ-"):
        if not b_wires:
            raise ValueError(f"Task {task} requires `// @register ... q b ...`")
        if len(b_wires) != n:
            raise ValueError(f"Register `b` width mismatch: expected {n}, got {len(b_wires)}")

    in_place = bool(problem_spec.get("in_place", task in ("CQ-Add", "QQ-Add") and not out_wires))
    preserve_inputs = bool(problem_spec.get("preserve_inputs", True))

    if task == "CQ-Add":
        if "constant" not in problem_spec:
            raise ValueError("CQ-Add requires integer 'constant' in problem_spec")
        sum_wires = out_wires if (out_wires and not in_place) else (a_wires + cout_wires)
        in_wires = list(a_wires)
    elif task == "QQ-Add":
        sum_wires = out_wires if (out_wires and not in_place) else (b_wires + cout_wires)
        in_wires = list(a_wires) + list(b_wires)
    elif task == "CQ-Mul":
        if "constant" not in problem_spec:
            raise ValueError("CQ-Mul requires integer 'constant' in problem_spec")
        if not out_wires:
            raise ValueError("CQ-Mul requires an explicit `out` register")
        sum_wires = out_wires
        in_wires = list(a_wires)
    elif task == "QQ-Mul":
        if not out_wires:
            raise ValueError("QQ-Mul requires an explicit `out` register")
        sum_wires = out_wires
        in_wires = list(a_wires) + list(b_wires)
    elif task == "CQ-ModMul":
        if "constant" not in problem_spec or "modulus" not in problem_spec:
            raise ValueError("CQ-ModMul requires 'constant' and 'modulus' in problem_spec")
        sum_wires = out_wires if out_wires else a_wires
        in_wires = list(a_wires)
    else:  # QQ-ModMul
        if "modulus" not in problem_spec:
            raise ValueError("QQ-ModMul requires 'modulus' in problem_spec")
        if not out_wires:
            raise ValueError("QQ-ModMul requires an explicit `out` register")
        sum_wires = out_wires
        in_wires = list(a_wires) + list(b_wires)

    expected_out_width = problem_spec.get("out_width")
    if expected_out_width is not None and len(sum_wires) != int(expected_out_width):
        raise ValueError(f"Output register width mismatch: expected {expected_out_width}, got {len(sum_wires)}")

    # Authoritative exit outputs: preserved inputs (where applicable) + arithmetic output register.
    role_in = roles.get("inputs")
    if role_in is not None and sorted(role_in) != sorted(in_wires):
        raise ValueError(f"// @role inputs {role_in} does not match expected input wires {in_wires}")

    out_set: list[int] = list(sum_wires)
    if preserve_inputs:
        if task in ("CQ-Mul", "QQ-Mul", "QQ-ModMul") or (task == "CQ-ModMul" and out_wires) or (task == "CQ-Add" and out_wires):
            out_set = list(dict.fromkeys(in_wires + sum_wires))
        elif task == "QQ-Add":
            # In-place QQ-Add preserves `a`; out-of-place QQ-Add preserves both `a` and `b`.
            kept = in_wires if (out_wires and not in_place) else a_wires
            out_set = list(dict.fromkeys(kept + sum_wires))

    # Enforce authoritative modulus domain from problem_spec (cannot be narrowed by entrant comments!).
    domains: list[tuple[str, list[int], int]] = []
    if task in ("CQ-ModMul", "QQ-ModMul"):
        M = int(problem_spec["modulus"])
        if M <= 1 or M > (1 << n):
            raise ValueError(f"Invalid modulus M={M} for {n}-bit {task}")
        domains.append(("a", a_wires, M))
        if task == "QQ-ModMul":
            domains.append(("b", b_wires, M))
        # Reject entrant @domain tags that claim a strictly tighter domain than [0, M).
        for dom in metadata.get("domains", ()):
            if dom.get("reg") in ("a", "b") and int(dom["max_exclusive"]) < M:
                raise ValueError(
                    f"DOMAIN-CHEAT: entrant @domain constrains {dom['reg']} < {dom['max_exclusive']} < problem modulus {M}"
                )

    return {
        "task": task,
        "width": n,
        "a_wires": a_wires,
        "b_wires": b_wires,
        "out_wires": out_wires,
        "cout_wires": cout_wires,
        "sum_wires": sum_wires,
        "in_wires": in_wires,
        "out_set": out_set,
        "in_place": in_place,
        "preserve_inputs": preserve_inputs,
        "domains": domains,
    }


def _words_to_inputs(word: int, in_wires: Sequence[int]) -> dict[int, int]:
    return {q: (word >> idx) & 1 for idx, q in enumerate(in_wires)}


def _bits_to_int(bits: Sequence[int]) -> int:
    val = 0
    for k, b in enumerate(bits):
        if b:
            val |= 1 << k
    return val


def _expected_spec_value(
    task: str,
    a_val: int,
    b_val: int,
    out_width: int,
    problem_spec: dict[str, Any],
) -> int:
    mask = (1 << out_width) - 1
    if task == "CQ-Add":
        return (a_val + int(problem_spec["constant"])) & mask
    if task == "QQ-Add":
        return (a_val + b_val) & mask
    if task == "CQ-Mul":
        return (a_val * int(problem_spec["constant"])) & mask
    if task == "QQ-Mul":
        return (a_val * b_val) & mask
    if task == "CQ-ModMul":
        return (a_val * int(problem_spec["constant"])) % int(problem_spec["modulus"])
    return (a_val * b_val) % int(problem_spec["modulus"])


def _run_sat_miter(
    cnf: _CNFBuilder,
    workdir: str | None,
    tag: str,
    timeout: int,
    solver: str | None,
) -> tuple[str, Any]:
    from ftqc_codes.sat import find_cadical, solve

    if solver or find_cadical():
        if workdir is None:
            # Workspace-local temp parent when caller uses TMPDIR.
            with tempfile.TemporaryDirectory() as td:
                return solve(cnf, td, tag, timeout, solver=solver)
        os.makedirs(workdir, exist_ok=True)
        return solve(cnf, workdir, tag, timeout, solver=solver)
    # Pure-Python exhaustive fallback only for tiny primary-input formulas (<= 12 inputs).
    if cnf.n <= 12:
        for word in range(1 << cnf.n):
            if cnf.holds(word):
                return ("sat", word, {"solver": "python_exhaustive_tiny", "checked": 1 << cnf.n})
        return ("unsat", {"solver": "python_exhaustive_tiny", "checked": 1 << cnf.n})
    return ("unknown", "cadical not found and primary inputs > 12 bits")


def _try_prove_relation_eq(
    cut_res: CutResult,
    layout: dict[str, Any],
    problem_spec: dict[str, Any],
    metadata: dict[str, Any],
    max_monomials: int,
) -> dict[str, Any] | None:
    """Attempt an exact multilinear `cuts.prove_relation` equivalence proof."""
    if not cut_res.valid:
        return None
    task = layout["task"]
    a_wires = layout["a_wires"]
    b_wires = layout["b_wires"]
    sum_wires = layout["sum_wires"]
    out_w = len(sum_wires)

    def _input_terms(coef: int, wires: Sequence[int]) -> list[tuple[int, tuple[Any, ...]]]:
        return [(coef * (1 << k), (anf_var(cut_res.input_var[q]),)) for k, q in enumerate(wires)]

    def _output_terms(coef: int, wires: Sequence[int]) -> list[tuple[int, tuple[Any, ...]]]:
        return [(coef * (1 << k), (cut_res.outputs[q],)) for k, q in enumerate(wires)]

    # Verify preserved input registers first whenever required.
    preserved_checks: list[tuple[str, Sequence[int]]] = []
    if layout["preserve_inputs"]:
        if set(a_wires).issubset(cut_res.outputs.keys()) and not set(a_wires).issubset(sum_wires):
            preserved_checks.append(("a", a_wires))
        if task.startswith("QQ-") and set(b_wires).issubset(cut_res.outputs.keys()) and not set(b_wires).issubset(sum_wires):
            preserved_checks.append(("b", b_wires))

    for nm, wires in preserved_checks:
        rel_p = prove_relation(
            cut_res,
            _output_terms(1, wires) + _input_terms(-1, wires),
            max_monomials=max_monomials,
        )
        if not rel_p.proved:
            return {"proved": False, "stage": f"preserve_{nm}", "detail": rel_p.to_dict()}

    terms: list[tuple[int, tuple[Any, ...]]] = []
    if task == "CQ-Add":
        c_val = int(problem_spec["constant"])
        if len(sum_wires) < layout["width"] + 1 and (1 << layout["width"]) - 1 + c_val >= (1 << len(sum_wires)):
            # Modulo-2^n wrap without explicit carry bit needs SAT or @probe:cout.
            cout_probe = cut_res.probes.get("cout")
            regs = metadata.get("registers", {})
            cout_q = regs.get("cout", [])
            if cout_probe and cout_q:
                terms.extend(_output_terms(1, sum_wires))
                terms.append((1 << len(sum_wires), (cout_probe[cout_q[0]],)))
                terms.extend(_input_terms(-1, a_wires))
                terms.append((-c_val, ()))
            else:
                return None
        else:
            terms.extend(_output_terms(1, sum_wires))
            terms.extend(_input_terms(-1, a_wires))
            terms.append((-c_val, ()))
    elif task == "QQ-Add":
        if len(sum_wires) < layout["width"] + 1:
            cout_probe = cut_res.probes.get("cout")
            regs = metadata.get("registers", {})
            cout_q = regs.get("cout", [])
            if cout_probe and cout_q:
                terms.extend(_output_terms(1, sum_wires))
                terms.append((1 << len(sum_wires), (cout_probe[cout_q[0]],)))
                terms.extend(_input_terms(-1, a_wires))
                terms.extend(_input_terms(-1, b_wires))
            else:
                return None
        else:
            terms.extend(_output_terms(1, sum_wires))
            terms.extend(_input_terms(-1, a_wires))
            terms.extend(_input_terms(-1, b_wires))
    elif task == "CQ-Mul":
        c_val = int(problem_spec["constant"])
        max_prod = ((1 << layout["width"]) - 1) * c_val
        if max_prod >= (1 << out_w):
            return None
        terms.extend(_output_terms(1, sum_wires))
        for k, q in enumerate(a_wires):
            terms.append((-(c_val * (1 << k)), (anf_var(cut_res.input_var[q]),)))
    elif task == "QQ-Mul":
        max_prod = ((1 << layout["width"]) - 1) ** 2
        if max_prod >= (1 << out_w):
            return None
        terms.extend(_output_terms(1, sum_wires))
        for i, qa in enumerate(a_wires):
            va = anf_var(cut_res.input_var[qa])
            for j, qb in enumerate(b_wires):
                vb = anf_var(cut_res.input_var[qb])
                terms.append((-(1 << (i + j)), (va, vb)))
    elif task in ("CQ-ModMul", "QQ-ModMul"):
        # Unconditional algebraic part: out + M * q == a*c or a*b when @probe:quotient is present.
        regs = metadata.get("registers", {})
        q_reg = regs.get("quotient", [])
        qa_reg = regs.get("quotient_a", [])
        qb_reg = regs.get("quotient_b", [])
        q_probe = cut_res.probes.get("quotient")
        if not q_probe or (not q_reg and not (qa_reg or qb_reg)):
            return None
        M = int(problem_spec["modulus"])
        terms.extend(_output_terms(1, sum_wires))
        acc_reg = regs.get("acc", [])
        if len(acc_reg) > out_w:
            for k in range(out_w, len(acc_reg)):
                terms.append((1 << k, (q_probe.get(acc_reg[k], ANF_ZERO),)))
        for k, q in enumerate(q_reg):
            terms.append((M * (1 << k), (q_probe.get(q, ANF_ZERO),)))
        for k, q in enumerate(qa_reg):
            terms.append((M * (1 << k), (q_probe.get(q, ANF_ZERO),)))
        for k, q in enumerate(qb_reg):
            terms.append((M * (1 << k), (q_probe.get(q, ANF_ZERO),)))
        if task == "CQ-ModMul":
            c_val = int(problem_spec["constant"])
            for k, q in enumerate(a_wires):
                terms.append((-(c_val * (1 << k)), (anf_var(cut_res.input_var[q]),)))
        else:
            for i, qa in enumerate(a_wires):
                va = anf_var(cut_res.input_var[qa])
                for j, qb in enumerate(b_wires):
                    vb = anf_var(cut_res.input_var[qb])
                    terms.append((-(1 << (i + j)), (va, vb)))
        rel = prove_relation(cut_res, terms, max_monomials=max_monomials)
        return {
            "proved": rel.proved,
            "quotient_identity_only": True,
            "detail": rel.to_dict(),
        }

    rel = prove_relation(cut_res, terms, max_monomials=max_monomials)
    return {
        "proved": rel.proved,
        "quotient_identity_only": False,
        "detail": rel.to_dict(),
    }


def _verify_domain_cleanliness_sat(
    circuit: KickMixCircuit,
    layout: dict[str, Any],
    *,
    cut_res: CutResult | None,
    solver: str | None,
    workdir: str | None,
    timeout: int,
) -> dict[str, Any]:
    """Verify cleanliness + HMR branch-injectivity under domain `0 <= reg < M` using Tseitin SAT + LRAT."""
    in_wires = layout["in_wires"]
    out_set = set(layout["out_set"])
    n_in = len(in_wires)
    has_domains = bool(layout["domains"])

    def eval_bug(word: int) -> bool:
        in_vals = _words_to_inputs(word, in_wires)
        a_v = _bits_to_int([in_vals[q] for q in layout["a_wires"]])
        b_v = _bits_to_int([in_vals[q] for q in layout["b_wires"]])
        for dom_nm, _, M in layout["domains"]:
            if dom_nm == "a" and a_v >= M:
                return False
            if dom_nm == "b" and b_v >= M:
                return False
        sim = _concrete_eval_circuit(circuit, in_vals, outcomes=())
        if sim["dirty_resets"]:
            return True
        if any(sim["q"][q] != 0 for q in range(circuit.num_qubits) if q not in out_set):
            return True
        return False

    # Note: for circuits with HMR, include HMR outcome vars in the CNF cleanly.
    num_hmr = sum(1 for op in circuit.ops if op.kind == "HMR")
    cnf = _CNFBuilder(n_in + num_hmr, eval_fn=lambda w: False)
    in_vars = {q: idx + 1 for idx, q in enumerate(in_wires)}
    r_vars = [n_in + 1 + k for k in range(num_hmr)]
    sim = _simulate_circuit_symbolic_cnf(cnf, circuit, in_vars, outcome_vars=r_vars)

    if num_hmr > 0 and sim["non_pi_phase"] and (cut_res is None or not cut_res.phase_cancelled):
        return {
            "clean": False,
            "reason": "non-pi Z_POW phase with unverified HMR cancellation under restricted domain",
            "lrat_verified": False,
        }

    # Assert domain guard.
    for dom_nm, wires, M in layout["domains"]:
        w_lits = [in_vars[q] for q in wires]
        cnf.assert_all_true([cnf.add_lt_const(w_lits, M)])

    # Condition: any reset hazard OR any uncleaned scratch OR uncancelled phase (when all pi)
    bug_lits: list[int] = [h_lit for (_, _, h_lit) in sim["reset_hazards"]]
    for q in range(circuit.num_qubits):
        if q not in out_set:
            bug_lits.append(sim["q_lits"][q])
    if num_hmr > 0 and (cut_res is None or not cut_res.phase_cancelled):
        bug_lits.append(sim["phase_pi_lit"])

    # Also test outcome-independence of outputs by comparing r vs r' when HMR exists.
    if num_hmr > 0 and (cut_res is None or not cut_res.basis_outcome_independent):
        r2_vars = [cnf.new_var() for _ in range(num_hmr)]
        sim2 = _simulate_circuit_symbolic_cnf(cnf, circuit, in_vars, outcome_vars=r2_vars)
        for q in sorted(out_set):
            bug_lits.append(cnf.lit_xor(sim["q_lits"][q], sim2["q_lits"][q]))

    if not bug_lits:
        return {"clean": True, "proof_method": "trivial_empty", "lrat_verified": True}

    cnf.assert_any_true(bug_lits)

    def _eval_with_outcomes(word: int) -> bool:
        in_vals = _words_to_inputs(word, in_wires)
        a_v = _bits_to_int([in_vals[q] for q in layout["a_wires"]])
        b_v = _bits_to_int([in_vals[q] for q in layout["b_wires"]])
        for dom_nm, _, M in layout["domains"]:
            if dom_nm == "a" and a_v >= M:
                return False
            if dom_nm == "b" and b_v >= M:
                return False
        outs = [(word >> (n_in + k)) & 1 for k in range(num_hmr)]
        res = _concrete_eval_circuit(circuit, in_vals, outcomes=outs)
        if res["dirty_resets"]:
            return True
        if any(res["q"][q] != 0 for q in range(circuit.num_qubits) if q not in out_set):
            return True
        if num_hmr > 0 and (cut_res is None or not cut_res.phase_cancelled) and res["phase_mod2"]:
            return True
        if num_hmr > 0 and (cut_res is None or not cut_res.basis_outcome_independent):
            # Flip outcomes to check outcome dependence directly.
            alt_outs = [o ^ 1 for o in outs]
            res2 = _concrete_eval_circuit(circuit, in_vals, outcomes=alt_outs)
            if any(res["q"][q] != res2["q"][q] for q in out_set):
                return True
        return False

    cnf._eval_fn = _eval_with_outcomes
    status, *rest = _run_sat_miter(cnf, workdir, "cleanliness", timeout, solver)
    if status == "unsat":
        info = rest[0]
        return {
            "clean": True,
            "proof_method": info.get("solver", "cadical_lrat"),
            "lrat_verified": "lrat_sha256" in info,
            "sat_info": info,
            "domain_restricted": has_domains,
        }
    if status == "sat":
        word, info = rest
        return {
            "clean": False,
            "reason": "cleanliness_violation_in_domain",
            "counterexample_word": hex(word),
            "sat_info": info,
            "lrat_verified": False,
        }
    return {
        "clean": False,
        "reason": str(rest[0]),
        "lrat_verified": False,
    }


def _verify_equiv_sat(
    circuit: KickMixCircuit,
    layout: dict[str, Any],
    problem_spec: dict[str, Any],
    *,
    range_only: bool,
    solver: str | None,
    workdir: str | None,
    timeout: int,
) -> dict[str, Any]:
    """Verify arithmetic equivalence (or range `0 <= out < M`) using Tseitin SAT + LRAT."""
    task = layout["task"]
    in_wires = layout["in_wires"]
    a_wires = layout["a_wires"]
    b_wires = layout["b_wires"]
    sum_wires = layout["sum_wires"]
    out_w = len(sum_wires)
    n_in = len(in_wires)
    num_hmr = sum(1 for op in circuit.ops if op.kind == "HMR")

    cnf = _CNFBuilder(n_in + num_hmr, eval_fn=lambda w: False)
    in_vars = {q: idx + 1 for idx, q in enumerate(in_wires)}
    r_vars = [n_in + 1 + k for k in range(num_hmr)]
    sim = _simulate_circuit_symbolic_cnf(cnf, circuit, in_vars, outcome_vars=r_vars)

    for dom_nm, wires, M in layout["domains"]:
        w_lits = [in_vars[q] for q in wires]
        cnf.assert_all_true([cnf.add_lt_const(w_lits, M)])

    mismatch_lits: list[int] = []
    if layout["preserve_inputs"]:
        if not set(a_wires).issubset(sum_wires):
            a_eq = cnf.add_eq_vec([sim["q_lits"][q] for q in a_wires], [in_vars[q] for q in a_wires])
            mismatch_lits.append(cnf.lit_not(a_eq))
        if task.startswith("QQ-") and not set(b_wires).issubset(sum_wires):
            b_eq = cnf.add_eq_vec([sim["q_lits"][q] for q in b_wires], [in_vars[q] for q in b_wires])
            mismatch_lits.append(cnf.lit_not(b_eq))

    actual_sum = [sim["q_lits"][q] for q in sum_wires]
    a_lits = [in_vars[q] for q in a_wires]
    b_lits = [in_vars[q] for q in b_wires]

    if range_only:
        M = int(problem_spec["modulus"])
        in_range = cnf.add_lt_const(actual_sum, M)
        mismatch_lits.append(cnf.lit_not(in_range))
        # Also prove any high-order accumulator wires used in quotient decomposition are 0 on [0, M).
        acc_wires = problem_spec.get("_acc_wires", ())
        q_probe_lits = sim["probes"].get("quotient")
        if q_probe_lits and len(acc_wires) > out_w:
            for q in acc_wires[out_w:]:
                mismatch_lits.append(q_probe_lits[q])
    else:
        if task == "CQ-Add":
            c_bits = cnf.add_const_bits(out_w, int(problem_spec["constant"]))
            a_ext = a_lits + [cnf.false_lit] * max(0, out_w - len(a_lits))
            spec_lits, _ = cnf.add_ripple_add(a_ext[:out_w], c_bits)
        elif task == "QQ-Add":
            a_ext = a_lits + [cnf.false_lit] * max(0, out_w - len(a_lits))
            b_ext = b_lits + [cnf.false_lit] * max(0, out_w - len(b_lits))
            spec_lits, _ = cnf.add_ripple_add(a_ext[:out_w], b_ext[:out_w])
        elif task == "CQ-Mul":
            c_val = int(problem_spec["constant"])
            c_w = max(layout["width"], c_val.bit_length())
            spec_lits = cnf.add_mul(a_lits, cnf.add_const_bits(c_w, c_val), out_w)
        elif task == "QQ-Mul":
            spec_lits = cnf.add_mul(a_lits, b_lits, out_w)
        elif task == "CQ-ModMul":
            c_val = int(problem_spec["constant"])
            M = int(problem_spec["modulus"])
            prod_w = layout["width"] + max(1, c_val.bit_length())
            prod = cnf.add_mul(a_lits, cnf.add_const_bits(max(1, c_val.bit_length()), c_val), prod_w)
            spec_lits = cnf.add_mod_const(prod, M, out_w)
        else:  # QQ-ModMul
            M = int(problem_spec["modulus"])
            prod = cnf.add_mul(a_lits, b_lits, 2 * layout["width"])
            spec_lits = cnf.add_mod_const(prod, M, out_w)
        mismatch_lits.append(cnf.lit_not(cnf.add_eq_vec(actual_sum, spec_lits)))

    cnf.assert_any_true(mismatch_lits)

    def _eval_mismatch(word: int) -> bool:
        in_vals = _words_to_inputs(word, in_wires)
        a_v = _bits_to_int([in_vals[q] for q in a_wires])
        b_v = _bits_to_int([in_vals[q] for q in b_wires])
        for dom_nm, _, M in layout["domains"]:
            if dom_nm == "a" and a_v >= M:
                return False
            if dom_nm == "b" and b_v >= M:
                return False
        outs = [(word >> (n_in + k)) & 1 for k in range(num_hmr)]
        res = _concrete_eval_circuit(circuit, in_vals, outcomes=outs)
        if layout["preserve_inputs"]:
            if not set(a_wires).issubset(sum_wires) and _bits_to_int([res["q"][q] for q in a_wires]) != a_v:
                return True
            if task.startswith("QQ-") and not set(b_wires).issubset(sum_wires) and _bits_to_int([res["q"][q] for q in b_wires]) != b_v:
                return True
        got = _bits_to_int([res["q"][q] for q in sum_wires])
        if range_only:
            if not (0 <= got < int(problem_spec["modulus"])):
                return True
            acc_wires = problem_spec.get("_acc_wires", ())
            qp = res["probes"].get("quotient")
            if qp and len(acc_wires) > out_w:
                if any(qp[q] != 0 for q in acc_wires[out_w:]):
                    return True
            return False
        exp = _expected_spec_value(task, a_v, b_v, out_w, problem_spec)
        return got != exp

    cnf._eval_fn = _eval_mismatch
    tag = "mod_range" if range_only else "arith_miter"
    status, *rest = _run_sat_miter(cnf, workdir, tag, timeout, solver)
    if status == "unsat":
        info = rest[0]
        return {
            "proved": True,
            "proof_method": info.get("solver", "cadical_lrat"),
            "lrat_verified": "lrat_sha256" in info,
            "range_only": range_only,
            "sat_info": info,
        }
    if status == "sat":
        word, info = rest
        in_vals = _words_to_inputs(word, in_wires)
        a_v = _bits_to_int([in_vals[q] for q in a_wires])
        b_v = _bits_to_int([in_vals[q] for q in b_wires])
        return {
            "proved": False,
            "reason": "arithmetic_counterexample",
            "counterexample": {"a": a_v, "b": b_v if task.startswith("QQ-") else None},
            "sat_info": info,
            "lrat_verified": False,
        }
    return {"proved": False, "reason": str(rest[0]), "lrat_verified": False}


def _try_verify_staged_modmul(
    circuit: KickMixCircuit,
    metadata: dict[str, Any],
    layout: dict[str, Any],
    problem_spec: dict[str, Any],
    *,
    solver: str | None,
    workdir: str | None,
    timeout: int,
    max_monomials: int,
) -> dict[str, Any] | None:
    """Three-stage exact verifier for `@probe product` / `@probe out_ready` ModMul circuits.

    Decomposes verification cleanly without ANF or multiplier-miter blowup:
      - Stage 1 (entry -> @probe product): `cuts.verify_with_cuts` + `cuts.prove_relation`
        proves `product == a * b` (or `a * c`), inputs preserved, and Stage-1 scratch clean.
      - Stage 2 (@probe product -> @probe out_ready): CaDiCaL `--lrat` over free `P = product`
        proves Stage-2 scratch clean and `out + M * quotient == P` with `0 <= out < M`
        (uniquely forcing `out == P % M` for every `2n`-bit `P`, in particular `P = a * b`).
      - Stage 3 (@probe out_ready -> exit): `cuts.verify_with_cuts` + `cuts.prove_relation`
        over free `(a, b, P)` proves `prod_exit - 2^(2n)*sum(ov) == P - a*b` and inputs/other
        scratch preserved, which with Stage 1 (`P == a*b`) forces `prod_exit == 0` & `ov == 0`.
    """
    task = layout["task"]
    if task not in ("CQ-ModMul", "QQ-ModMul"):
        return None
    regs = metadata.get("registers", {})
    prod_wires = list(regs.get("product", []))
    q_reg = list(regs.get("quotient", []))
    out_wires = list(layout["sum_wires"])
    in_wires = list(layout["in_wires"])
    a_wires = list(layout["a_wires"])
    b_wires = list(layout["b_wires"])
    n = layout["width"]
    M = int(problem_spec["modulus"])
    if not prod_wires or len(prod_wires) != 2 * n or not q_reg:
        return None

    prod_idxs = [
        idx
        for idx, op in enumerate(circuit.ops)
        if op.kind == "INFO_TAG" and op.info_tag == "@probe:product"
    ]
    out_idxs = [
        idx
        for idx, op in enumerate(circuit.ops)
        if op.kind == "INFO_TAG" and op.info_tag == "@probe:out_ready"
    ]
    if len(prod_idxs) != 1 or len(out_idxs) != 1:
        return None
    idx_prod, idx_out = prod_idxs[0], out_idxs[0]
    if not (0 < idx_prod < idx_out < len(circuit.ops) - 1):
        return None

    # Static stage isolation & condition-bit ownership checks (zero trust).
    stage_slices = (
        ("stage1", circuit.ops[:idx_prod]),
        ("stage2", circuit.ops[idx_prod + 1 : idx_out]),
        ("stage3", circuit.ops[idx_out + 1 :]),
    )

    def _op_written_qubits(op: Any) -> set[int]:
        k = op.kind
        if k in ("X", "R", "HMR"):
            return {op.qubits[0]}
        if k == "CX":
            return {op.qubits[1]}
        if k == "CCX":
            return {op.qubits[2]}
        if k == "SWAP":
            return {op.qubits[0], op.qubits[1]}
        if k == "CSWAP":
            return {op.qubits[1], op.qubits[2]}
        return set()

    def _op_all_qubits(op: Any) -> set[int]:
        return set(op.qubits)

    stage_q_written: dict[str, set[int]] = {}
    stage_q_touched: dict[str, set[int]] = {}
    stage_bits_written: dict[str, set[int]] = {}
    for sname, sops in stage_slices:
        cond_depth = 0
        qw: set[int] = set()
        qt: set[int] = set()
        bw: set[int] = set()
        for op in sops:
            if op.kind == "PUSH_CONDITION":
                cond_depth += 1
                if op.condition not in bw:
                    return {"valid": False, "findings": [{"code": "STAGE-COND-LEAK", "stage": sname}]}
            elif op.kind == "POP_CONDITION":
                cond_depth -= 1
                if cond_depth < 0:
                    return {"valid": False, "findings": [{"code": "STAGE-COND-IMBALANCE", "stage": sname}]}
            else:
                if op.condition is not None and op.condition not in bw:
                    return {"valid": False, "findings": [{"code": "STAGE-COND-LEAK", "stage": sname}]}
                bw.update(op.bits)
                qw.update(_op_written_qubits(op))
                qt.update(_op_all_qubits(op))
        if cond_depth != 0:
            return {"valid": False, "findings": [{"code": "STAGE-COND-IMBALANCE", "stage": sname}]}
        stage_q_written[sname] = qw
        stage_q_touched[sname] = qt
        stage_bits_written[sname] = bw

    if set(out_wires) & stage_q_touched["stage1"]:
        return {"valid": False, "findings": [{"code": "STAGE1-TOUCHED-OUT"}]}
    if (set(in_wires) | set(prod_wires)) & stage_q_written["stage2"]:
        return {"valid": False, "findings": [{"code": "STAGE2-WROTE-IN-OR-PROD"}]}
    if set(in_wires) & stage_q_touched["stage2"]:
        return {"valid": False, "findings": [{"code": "STAGE2-READ-IN"}]}
    if set(out_wires) & stage_q_touched["stage3"]:
        return {"valid": False, "findings": [{"code": "STAGE3-TOUCHED-OUT"}]}
    # Stage-2 scratch wires (outside in, prod, out) must stay disjoint from Stage-1/3 non-clean outputs.
    stage2_only = stage_q_written["stage2"] - set(out_wires) - set(q_reg)
    if stage2_only & (stage_q_touched["stage1"] | stage_q_touched["stage3"]):
        pass  # Allowed only if Stage 2 cleans them cleanly before idx_out, verified below!

    # Lemma A: Stage 1 proves product == a * b (or a * c) + cleanliness.
    s1_circ = KickMixCircuit(
        ops=circuit.ops[:idx_prod], num_qubits=circuit.num_qubits, num_bits=circuit.num_bits
    )
    try:
        cut1 = verify_with_cuts(
            s1_circ,
            inputs=in_wires,
            outputs=in_wires + prod_wires,
            max_monomials=max_monomials,
        )
    except Exception as exc:
        return {"valid": False, "findings": [{"code": "STAGE1-CUTS-ERROR", "message": str(exc)}]}
    if not cut1.valid:
        return {"valid": False, "findings": [{"code": "STAGE1-UNCLEAN", "detail": cut1.to_dict()}]}

    # Check preserved inputs + product relation on Stage 1.
    for nm, wires in (("a", a_wires), ("b", b_wires if task == "QQ-ModMul" else ())):
        if not wires:
            continue
        rel_p = prove_relation(
            cut1,
            [(1 << k, (cut1.outputs[q],)) for k, q in enumerate(wires)]
            + [(-(1 << k), (anf_var(cut1.input_var[q]),)) for k, q in enumerate(wires)],
            max_monomials=max_monomials,
        )
        if not rel_p.proved:
            return {"valid": False, "findings": [{"code": f"STAGE1-INPUT-NOT-PRESERVED-{nm}"}]}

    terms1: list[tuple[int, tuple[Any, ...]]] = [
        (1 << k, (cut1.outputs[q],)) for k, q in enumerate(prod_wires)
    ]
    if task == "CQ-ModMul":
        c_val = int(problem_spec["constant"])
        if c_val >= (1 << n) or ((1 << n) - 1) * c_val >= (1 << (2 * n)):
            return None
        for k, q in enumerate(a_wires):
            terms1.append((-(c_val * (1 << k)), (anf_var(cut1.input_var[q]),)))
    else:
        for i, qa in enumerate(a_wires):
            va = anf_var(cut1.input_var[qa])
            for j, qb in enumerate(b_wires):
                vb = anf_var(cut1.input_var[qb])
                terms1.append((-(1 << (i + j)), (va, vb)))
    rel1 = prove_relation(cut1, terms1, max_monomials=max_monomials)
    if not rel1.proved:
        return {"valid": False, "findings": [{"code": "STAGE1-PRODUCT-MISMATCH", "detail": rel1.to_dict()}]}

    # Lemma B: Stage 2 (inputs = prod_wires) cleanly uncomputes scratch + satisfies out == P % M.
    # Fast inductive path when @probe:modfwd_i / @probe:copyout / @probe:modrev_i exist;
    # otherwise falls back to single-shot monolithic CaDiCaL LRAT over Stage 2.
    s2_ops = circuit.ops[idx_prod + 1 : idx_out]
    s2_circ = KickMixCircuit(
        ops=s2_ops, num_qubits=circuit.num_qubits, num_bits=circuit.num_bits
    )
    rem_wires = list(regs.get("rem", []))
    probe_pos_s2: dict[str, int] = {}
    for pos, op in enumerate(s2_ops):
        if op.kind == "INFO_TAG" and (op.info_tag or "").startswith("@probe:"):
            probe_pos_s2[(op.info_tag or "")[7:]] = pos

    inductive_ok = (
        len(rem_wires) == n + 1
        and len(q_reg) == 2 * n
        and "quotient" in probe_pos_s2
        and "copyout" in probe_pos_s2
        and all(f"modfwd_{i}" in probe_pos_s2 and f"modrev_{i}" in probe_pos_s2 for i in range(2 * n))
    )

    if inductive_ok:
        fwd_segs: dict[int, list[Any]] = {}
        rev_segs: dict[int, list[Any]] = {}
        prev = 0
        for i in range(2 * n - 1, -1, -1):
            cur = probe_pos_s2[f"modfwd_{i}"]
            fwd_segs[i] = list(s2_ops[prev:cur])
            prev = cur + 1
        q_pos = probe_pos_s2["quotient"]
        c_pos = probe_pos_s2["copyout"]
        if any(op.kind not in ("INFO_TAG", "DEBUG_PRINT") for op in s2_ops[prev:q_pos]):
            return {"valid": False, "findings": [{"code": "STAGE2-UNPROBED-GAP"}]}
        copyout_ops = list(s2_ops[q_pos + 1 : c_pos])
        prev = c_pos + 1
        for i in range(2 * n):
            cur = probe_pos_s2[f"modrev_{i}"]
            rev_segs[i] = list(s2_ops[prev:cur])
            prev = cur + 1
        if any(op.kind not in ("INFO_TAG", "DEBUG_PRINT") for op in s2_ops[prev:]):
            return {"valid": False, "findings": [{"code": "STAGE2-UNPROBED-TAIL"}]}

        # Check copyout cleanly sets out == rem[:n] without writing (rem, prod, q_reg).
        for op in copyout_ops:
            if _op_written_qubits(op) - set(out_wires):
                return {"valid": False, "findings": [{"code": "STAGE2-COPYOUT-WROTE-NONOUT"}]}
            if _op_all_qubits(op) - set(rem_wires[:n]) - set(out_wires):
                return {"valid": False, "findings": [{"code": "STAGE2-COPYOUT-ILLEGAL-WIRE"}]}
        copy_circ = KickMixCircuit(ops=tuple(copyout_ops), num_qubits=circuit.num_qubits, num_bits=circuit.num_bits)
        # Verify copyout_circ computes out == rem[:n] via cuts.prove_relation (fast!) or LRAT.
        cnf_cp = _CNFBuilder(n, eval_fn=lambda w: False)
        cp_in = {q: idx + 1 for idx, q in enumerate(rem_wires[:n])}
        sim_cp = _simulate_circuit_symbolic_cnf(cnf_cp, copy_circ, cp_in)
        eq_cp = cnf_cp.add_eq_vec([sim_cp["q_lits"][q] for q in out_wires], [cp_in[q] for q in rem_wires[:n]])
        bad_cp = [cnf_cp.lit_not(eq_cp)] + [h for (_, _, h) in sim_cp["reset_hazards"]]
        cnf_cp.assert_any_true(bad_cp)

        def _eval_cp(w: int) -> bool:
            iv = _words_to_inputs(w, rem_wires[:n])
            r = _concrete_eval_circuit(copy_circ, iv)
            return bool(r["dirty_resets"]) or _bits_to_int([r["q"][q] for q in out_wires]) != _bits_to_int([iv[q] for q in rem_wires[:n]])

        cnf_cp._eval_fn = _eval_cp
        st_cp, *rest_cp = _run_sat_miter(cnf_cp, workdir, "s2_copyout", timeout, solver)
        if st_cp != "unsat":
            return {"valid": False, "findings": [{"code": "STAGE2-COPYOUT-FAILED", "detail": str(rest_cp)}]}

        lrat_steps_total = 0
        lrat_bytes_total = 0
        any_lrat = "lrat_sha256" in rest_cp[0]
        if any_lrat:
            lrat_steps_total += int(rest_cp[0].get("lrat_steps", 0))
            lrat_bytes_total += int(rest_cp[0].get("lrat_bytes", 0))

        # Check all 2n forward + mirror-reverse steps inductively.
        allowed_other_s2 = set(rem_wires) | set(prod_wires) | set(out_wires)
        for i in range(2 * n):
            fi_ops = fwd_segs[i]
            ri_ops = rev_segs[i]
            # Static isolation for step i: may read prod[i] only, write/modify rem & q_reg[i] & local scratch, never touch out or q_reg[j != i].
            forbidden_other_q = (set(q_reg) - {q_reg[i]}) | set(out_wires) | set(in_wires)
            for op in fi_ops + ri_ops:
                if op.kind in ("HMR", "PUSH_CONDITION", "POP_CONDITION") or op.condition is not None:
                    return {"valid": False, "findings": [{"code": "STAGE2-STEP-UNSUPPORTED-CTRL", "step": i}]}
                if _op_all_qubits(op) & forbidden_other_q:
                    return {"valid": False, "findings": [{"code": "STAGE2-STEP-FORBIDDEN-WIRE", "step": i}]}
                if _op_written_qubits(op) & set(prod_wires):
                    return {"valid": False, "findings": [{"code": "STAGE2-STEP-WROTE-PROD", "step": i}]}
                if (_op_all_qubits(op) & set(prod_wires)) - {prod_wires[i]}:
                    return {"valid": False, "findings": [{"code": "STAGE2-STEP-WRONG-PROD-BIT", "step": i}]}

            # Forward step proof: (0 <= rem_in < M) => (0 <= rem_out < M AND rem_out + M*q_i == 2*rem_in + p_i AND local_scratch==0)
            fi_circ = KickMixCircuit(ops=tuple(fi_ops), num_qubits=circuit.num_qubits, num_bits=circuit.num_bits)
            step_inputs = list(rem_wires) + [prod_wires[i]]
            cnf_f = _CNFBuilder(len(step_inputs), eval_fn=lambda w: False)
            fin = {q: idx + 1 for idx, q in enumerate(step_inputs)}
            sim_f = _simulate_circuit_symbolic_cnf(cnf_f, fi_circ, fin)
            cnf_f.assert_all_true([cnf_f.add_lt_const([fin[q] for q in rem_wires], M)])
            rem_out_l = [sim_f["q_lits"][q] for q in rem_wires]
            qi_l = sim_f["q_lits"][q_reg[i]]
            pi_l = fin[prod_wires[i]]
            # rhs = 2 * rem_in + pi (n + 2 bits: rem_in < M <= 2^n => rhs <= 2M - 1 < 2^{n+1})
            ext = n + 2
            rhs_l = [pi_l] + [fin[q] for q in rem_wires]
            # m_if_q = (qi ? M : 0)
            m_bits = cnf_f.add_const_bits(ext, M)
            mq_vec = [cnf_f.lit_and(qi_l, mb) for mb in m_bits]
            rem_ext = rem_out_l + [cnf_f.false_lit]
            lhs_l, _ = cnf_f.add_ripple_add(rem_ext, mq_vec)
            bad_f = [
                cnf_f.lit_not(cnf_f.add_lt_const(rem_out_l, M)),
                cnf_f.lit_not(cnf_f.add_eq_vec(lhs_l, rhs_l)),
                cnf_f.lit_not(cnf_f.add_eq_vec([sim_f["q_lits"][prod_wires[i]]], [pi_l])),
            ]
            bad_f.extend(h for (_, _, h) in sim_f["reset_hazards"])
            step_keep = set(rem_wires) | {q_reg[i], prod_wires[i]}
            for q in range(circuit.num_qubits):
                if q not in step_keep:
                    bad_f.append(sim_f["q_lits"][q])
            cnf_f.assert_any_true(bad_f)

            def _eval_f(w: int, circ_ref=fi_circ, s_in=step_inputs, p_q=prod_wires[i], q_idx=q_reg[i], s_keep=step_keep) -> bool:
                iv = _words_to_inputs(w, s_in)
                rem_in_v = _bits_to_int([iv[q] for q in rem_wires])
                if not (0 <= rem_in_v < M):
                    return False
                r = _concrete_eval_circuit(circ_ref, iv)
                if r["dirty_resets"] or any(r["q"][q] != 0 for q in range(circuit.num_qubits) if q not in s_keep):
                    return True
                rem_out_v = _bits_to_int([r["q"][q] for q in rem_wires])
                qi_v = r["q"][q_idx]
                pi_v = iv[p_q]
                return not (0 <= rem_out_v < M and rem_out_v + M * qi_v == 2 * rem_in_v + pi_v)

            cnf_f._eval_fn = _eval_f
            st_f, *rest_f = _run_sat_miter(cnf_f, workdir, f"s2_fwd_{i}", timeout, solver)
            if st_f != "unsat":
                return {"valid": False, "findings": [{"code": "STAGE2-FWD-STEP-FAILED", "step": i, "detail": str(rest_f)}]}
            if "lrat_sha256" in rest_f[0]:
                any_lrat = True
                lrat_steps_total += int(rest_f[0].get("lrat_steps", 0))
                lrat_bytes_total += int(rest_f[0].get("lrat_bytes", 0))

            # Mirror pair (F_i followed by R_i) restores (rem, q_reg[i], prod[i]) & leaves scratch == 0.
            pair_circ = KickMixCircuit(ops=tuple(fi_ops + ri_ops), num_qubits=circuit.num_qubits, num_bits=circuit.num_bits)
            pair_in_wires = list(rem_wires) + [q_reg[i], prod_wires[i]]
            cnf_m = _CNFBuilder(len(pair_in_wires), eval_fn=lambda w: False)
            min_v = {q: idx + 1 for idx, q in enumerate(pair_in_wires)}
            sim_m = _simulate_circuit_symbolic_cnf(cnf_m, pair_circ, min_v)
            bad_m = [
                cnf_m.lit_not(cnf_m.add_eq_vec([sim_m["q_lits"][q] for q in pair_in_wires], [min_v[q] for q in pair_in_wires]))
            ]
            bad_m.extend(h for (_, _, h) in sim_m["reset_hazards"])
            pair_keep = set(pair_in_wires)
            for q in range(circuit.num_qubits):
                if q not in pair_keep:
                    bad_m.append(sim_m["q_lits"][q])
            cnf_m.assert_any_true(bad_m)

            def _eval_m(w: int, circ_ref=pair_circ, p_in=pair_in_wires, p_keep=pair_keep) -> bool:
                iv = _words_to_inputs(w, p_in)
                r = _concrete_eval_circuit(circ_ref, iv)
                if r["dirty_resets"] or any(r["q"][q] != 0 for q in range(circuit.num_qubits) if q not in p_keep):
                    return True
                return any(r["q"][q] != iv[q] for q in p_in)

            cnf_m._eval_fn = _eval_m
            st_m, *rest_m = _run_sat_miter(cnf_m, workdir, f"s2_rev_{i}", timeout, solver)
            if st_m != "unsat":
                return {"valid": False, "findings": [{"code": "STAGE2-MIRROR-FAILED", "step": i, "detail": str(rest_m)}]}
            if "lrat_sha256" in rest_m[0]:
                any_lrat = True
                lrat_steps_total += int(rest_m[0].get("lrat_steps", 0))
                lrat_bytes_total += int(rest_m[0].get("lrat_bytes", 0))

        b1_info = {
            "clean": True,
            "mode": "inductive_step_mirror_lrat",
            "steps": 2 * n,
            "lrat_verified": any_lrat,
            "lrat_steps_total": lrat_steps_total,
            "lrat_bytes_total": lrat_bytes_total,
        }
        b2_info = {
            "proved": True,
            "mode": "inductive_euclidean_lrat",
            "steps": 2 * n,
            "lrat_verified": any_lrat,
            "lrat_steps": lrat_steps_total,
            "lrat_bytes": lrat_bytes_total,
        }
    else:
        s2_out_set = set(prod_wires) | set(out_wires)
        num_hmr_2 = sum(1 for op in s2_circ.ops if op.kind == "HMR")

        # Stage 2 Cleanliness SAT/LRAT (no domain needed, works for all 2^(2n) inputs P!)
        cnf_b1 = _CNFBuilder(len(prod_wires) + num_hmr_2, eval_fn=lambda w: False)
        p_vars1 = {q: idx + 1 for idx, q in enumerate(prod_wires)}
        r_vars1 = [len(prod_wires) + 1 + k for k in range(num_hmr_2)]
        sim_b1 = _simulate_circuit_symbolic_cnf(cnf_b1, s2_circ, p_vars1, outcome_vars=r_vars1)
        if num_hmr_2 > 0 and sim_b1["non_pi_phase"]:
            return {"valid": False, "findings": [{"code": "STAGE2-NONPI-HMR"}]}
        bug_b1 = [h_lit for (_, _, h_lit) in sim_b1["reset_hazards"]]
        for q in range(circuit.num_qubits):
            if q not in s2_out_set:
                bug_b1.append(sim_b1["q_lits"][q])
        if num_hmr_2 > 0:
            bug_b1.append(sim_b1["phase_pi_lit"])
            r2_vars1 = [cnf_b1.new_var() for _ in range(num_hmr_2)]
            sim_b1_alt = _simulate_circuit_symbolic_cnf(cnf_b1, s2_circ, p_vars1, outcome_vars=r2_vars1)
            for q in sorted(s2_out_set):
                bug_b1.append(cnf_b1.lit_xor(sim_b1["q_lits"][q], sim_b1_alt["q_lits"][q]))
        cnf_b1.assert_any_true(bug_b1)

        def _eval_b1(word: int) -> bool:
            in_v = _words_to_inputs(word, prod_wires)
            outs = [(word >> (len(prod_wires) + k)) & 1 for k in range(num_hmr_2)]
            res = _concrete_eval_circuit(s2_circ, in_v, outcomes=outs)
            if res["dirty_resets"] or any(res["q"][q] != 0 for q in range(circuit.num_qubits) if q not in s2_out_set):
                return True
            if num_hmr_2 > 0:
                if res["phase_mod2"]:
                    return True
                res2 = _concrete_eval_circuit(s2_circ, in_v, outcomes=[o ^ 1 for o in outs])
                if any(res["q"][q] != res2["q"][q] for q in s2_out_set):
                    return True
            return False

        cnf_b1._eval_fn = _eval_b1
        st_b1, *rest_b1 = _run_sat_miter(cnf_b1, workdir, "stage2_clean", timeout, solver)
        if st_b1 != "unsat":
            return {"valid": False, "findings": [{"code": "STAGE2-CLEANLINESS-FAILED", "detail": str(rest_b1)}]}
        b1_info = rest_b1[0]

        # Stage 2 Arithmetic Witness SAT/LRAT: out + M * quotient == P AND 0 <= out < M
        cnf_b2 = _CNFBuilder(len(prod_wires) + num_hmr_2, eval_fn=lambda w: False)
        p_vars2 = {q: idx + 1 for idx, q in enumerate(prod_wires)}
        r_vars2 = [len(prod_wires) + 1 + k for k in range(num_hmr_2)]
        sim_b2 = _simulate_circuit_symbolic_cnf(cnf_b2, s2_circ, p_vars2, outcome_vars=r_vars2)
        q_probe_lits = sim_b2["probes"].get("quotient")
        if not q_probe_lits:
            return {"valid": False, "findings": [{"code": "STAGE2-NO-QUOTIENT-PROBE"}]}
        out_lits = [sim_b2["q_lits"][q] for q in out_wires]
        quot_lits = [q_probe_lits[q] for q in q_reg]
        ext_w = 2 * n + n + 1
        m_lits = cnf_b2.add_const_bits(n + 1, M)
        mq_lits = cnf_b2.add_mul(quot_lits, m_lits, ext_w)
        out_ext = out_lits + [cnf_b2.false_lit] * (ext_w - len(out_lits))
        lhs_sum, _ = cnf_b2.add_ripple_add(out_ext, mq_lits)
        p_ext = [p_vars2[q] for q in prod_wires] + [cnf_b2.false_lit] * (ext_w - len(prod_wires))
        eq_euclid = cnf_b2.add_eq_vec(lhs_sum, p_ext)
        in_rng = cnf_b2.add_lt_const(out_lits, M)
        cnf_b2.assert_any_true([cnf_b2.lit_not(eq_euclid), cnf_b2.lit_not(in_rng)])

        def _eval_b2(word: int) -> bool:
            in_v = _words_to_inputs(word, prod_wires)
            outs = [(word >> (len(prod_wires) + k)) & 1 for k in range(num_hmr_2)]
            res = _concrete_eval_circuit(s2_circ, in_v, outcomes=outs)
            p_val = _bits_to_int([in_v[q] for q in prod_wires])
            out_val = _bits_to_int([res["q"][q] for q in out_wires])
            qp = res["probes"].get("quotient")
            if not qp:
                return True
            q_val = _bits_to_int([qp[q] for q in q_reg])
            return not (0 <= out_val < M and out_val + M * q_val == p_val)

        cnf_b2._eval_fn = _eval_b2
        st_b2, *rest_b2 = _run_sat_miter(cnf_b2, workdir, "stage2_euclid", timeout, solver)
        if st_b2 != "unsat":
            return {"valid": False, "findings": [{"code": "STAGE2-EUCLID-FAILED", "detail": str(rest_b2)}]}
        b2_info = rest_b2[0]

    # Lemma C: Stage 3 uncomputes (a, b, P) -> (a, b, 0, ov=0) cleanly whenever P == a*b (or a*c).
    s3_circ = KickMixCircuit(
        ops=circuit.ops[idx_out + 1 :], num_qubits=circuit.num_qubits, num_bits=circuit.num_bits
    )
    ov_wires = list(q_reg)
    try:
        cut3 = verify_with_cuts(
            s3_circ,
            inputs=in_wires + prod_wires,
            outputs=in_wires + prod_wires + ov_wires,
            max_monomials=max_monomials,
        )
    except Exception as exc:
        return {"valid": False, "findings": [{"code": "STAGE3-CUTS-ERROR", "message": str(exc)}]}
    if not cut3.valid:
        return {"valid": False, "findings": [{"code": "STAGE3-UNCLEAN", "detail": cut3.to_dict()}]}

    for nm, wires in (("a", a_wires), ("b", b_wires if task == "QQ-ModMul" else ())):
        if not wires:
            continue
        rel_p3 = prove_relation(
            cut3,
            [(1 << k, (cut3.outputs[q],)) for k, q in enumerate(wires)]
            + [(-(1 << k), (anf_var(cut3.input_var[q]),)) for k, q in enumerate(wires)],
            max_monomials=max_monomials,
        )
        if not rel_p3.proved:
            return {"valid": False, "findings": [{"code": f"STAGE3-INPUT-NOT-PRESERVED-{nm}"}]}

    # Prove prod_exit - 2^(2n)*sum(ov) - P + a*b (or a*c) == 0 unconditionally for free (a, b, P)
    terms3: list[tuple[int, tuple[Any, ...]]] = [
        (1 << k, (cut3.outputs[q],)) for k, q in enumerate(prod_wires)
    ]
    for q in ov_wires:
        terms3.append((-(1 << (2 * n)), (cut3.outputs[q],)))
    for k, q in enumerate(prod_wires):
        terms3.append((-(1 << k), (anf_var(cut3.input_var[q]),)))
    if task == "CQ-ModMul":
        c_val = int(problem_spec["constant"])
        for k, q in enumerate(a_wires):
            terms3.append((c_val * (1 << k), (anf_var(cut3.input_var[q]),)))
    else:
        for i, qa in enumerate(a_wires):
            va = anf_var(cut3.input_var[qa])
            for j, qb in enumerate(b_wires):
                vb = anf_var(cut3.input_var[qb])
                terms3.append((1 << (i + j), (va, vb)))
    rel3 = prove_relation(cut3, terms3, max_monomials=max_monomials)
    if not rel3.proved:
        return {"valid": False, "findings": [{"code": "STAGE3-UNCOMP-MISMATCH", "detail": rel3.to_dict()}]}

    lrat_ok = bool(
        b1_info.get("lrat_verified")
        or b2_info.get("lrat_verified")
        or ("lrat_sha256" in b1_info)
        or ("lrat_sha256" in b2_info)
    )
    return {
        "valid": True,
        "task": task,
        "width": n,
        "proof_method": "staged_cuts_plus_cadical_lrat",
        "lrat_verified": lrat_ok,
        "cleanliness": {
            "clean": True,
            "stage1": cut1.to_dict(),
            "stage2": b1_info,
            "stage3": cut3.to_dict(),
        },
        "equivalence": {
            "proved": True,
            "stage1_product": rel1.to_dict(),
            "stage2_euclid": b2_info,
            "stage3_uncompute": rel3.to_dict(),
        },
        "op_counts": _circuit_op_counts(circuit),
        "circuit_sha256": circuit.sha256(),
        "findings": [],
    }


def verify_arithmetic_kmx(
    circuit: KickMixCircuit,
    metadata: dict[str, Any],
    problem_spec: dict[str, Any],
    *,
    solver: str | None = None,
    workdir: str | None = None,
    timeout: int = 600,
    max_monomials: int = 8192,
) -> dict[str, Any]:
    """Verify cleanliness + all-input arithmetic equivalence of a parsed `KickMixCircuit`."""
    t0 = time.monotonic()
    findings: list[dict[str, Any]] = []
    try:
        layout = _resolve_layout(circuit, metadata, problem_spec)
    except ValueError as exc:
        return {
            "valid": False,
            "task": problem_spec.get("task"),
            "findings": [{"code": "SPEC-LAYOUT-ERROR", "message": str(exc)}],
            "timing_ms": int((time.monotonic() - t0) * 1000),
        }

    # Fast compositional staged verification when `@probe:product` & `@probe:out_ready` exist.
    staged = _try_verify_staged_modmul(
        circuit,
        metadata,
        layout,
        problem_spec,
        solver=solver,
        workdir=workdir,
        timeout=timeout,
        max_monomials=max_monomials,
    )
    if staged is not None:
        staged["timing_ms"] = int((time.monotonic() - t0) * 1000)
        return staged

    # Step 1: Try compositional cuts.verify_with_cuts first.
    cut_res: CutResult | None = None
    try:
        cut_res = verify_with_cuts(
            circuit,
            inputs=layout["in_wires"],
            outputs=layout["out_set"],
            max_monomials=max_monomials,
        )
    except Exception as exc:
        findings.append({"code": "CUTS-OVERFLOW-OR-ERROR", "message": str(exc)})

    if cut_res is not None and cut_res.valid and cut_res.dirty_reset_free and cut_res.scratch_cleaned and cut_res.basis_outcome_independent and cut_res.phase_cancelled:
        clean_info: dict[str, Any] = {
            "clean": True,
            "proof_method": cut_res.proof_method,
            "lrat_verified": False,
            "unconditional": True,
            "cuts": cut_res.to_dict(),
        }
    else:
        # Either domain-restricted circuit (ModMul) or ANF overflow: verify via Tseitin SAT/LRAT.
        clean_info = _verify_domain_cleanliness_sat(
            circuit,
            layout,
            cut_res=cut_res,
            solver=solver,
            workdir=workdir,
            timeout=timeout,
        )
        if not clean_info["clean"]:
            findings.append({"code": "CLEANLINESS-FAILED", "detail": clean_info})
            return {
                "valid": False,
                "task": layout["task"],
                "width": layout["width"],
                "proof_method": clean_info.get("proof_method", "failed"),
                "lrat_verified": bool(clean_info.get("lrat_verified", False)),
                "cleanliness": clean_info,
                "equivalence": {"proved": False, "skipped": True},
                "op_counts": _circuit_op_counts(circuit),
                "circuit_sha256": circuit.sha256(),
                "findings": findings,
                "timing_ms": int((time.monotonic() - t0) * 1000),
            }

    # Step 2: Arithmetic equivalence check.
    eq_info: dict[str, Any] | None = None
    lrat_verified = bool(clean_info.get("lrat_verified", False))
    proof_method = str(clean_info.get("proof_method", "symbolic"))

    if cut_res is not None and cut_res.valid:
        rel_try = _try_prove_relation_eq(cut_res, layout, problem_spec, metadata, max_monomials)
        if rel_try is not None:
            detail_reason = str((rel_try.get("detail") or {}).get("reason", ""))
            if not rel_try["proved"] and detail_reason == "symbolic budget exceeded":
                rel_try = None
        if rel_try is not None:
            if not rel_try["proved"]:
                eq_info = {
                    "proved": False,
                    "proof_method": "cuts.prove_relation",
                    "detail": rel_try,
                }
            elif not rel_try.get("quotient_identity_only", False):
                eq_info = {
                    "proved": True,
                    "proof_method": "cuts.prove_relation",
                    "detail": rel_try,
                }
                proof_method = "cuts.prove_relation"
            else:
                # ModMul Euclidean decomposition: out + M*q == prod proved unconditionally,
                # now prove (0 <= a,b < M) => (0 <= out < M and acc_high == 0) via CaDiCaL LRAT!
                pspec_rng = dict(problem_spec)
                pspec_rng["_acc_wires"] = metadata.get("registers", {}).get("acc", ())
                rng_check = _verify_equiv_sat(
                    circuit,
                    layout,
                    pspec_rng,
                    range_only=True,
                    solver=solver,
                    workdir=workdir,
                    timeout=timeout,
                )
                eq_info = {
                    "proved": bool(rng_check["proved"]),
                    "proof_method": f"euclidean_decompose({rng_check.get('proof_method')})",
                    "quotient_relation": rel_try,
                    "range_check": rng_check,
                }
                proof_method = eq_info["proof_method"]
                lrat_verified = lrat_verified or bool(rng_check.get("lrat_verified", False))

    if eq_info is None:
        sat_eq = _verify_equiv_sat(
            circuit,
            layout,
            problem_spec,
            range_only=False,
            solver=solver,
            workdir=workdir,
            timeout=timeout,
        )
        eq_info = sat_eq
        proof_method = str(sat_eq.get("proof_method", proof_method))
        lrat_verified = lrat_verified or bool(sat_eq.get("lrat_verified", False))

    valid = bool(clean_info.get("clean", False) and eq_info.get("proved", False))
    if not eq_info.get("proved", False):
        findings.append({"code": "ARITHMETIC-MISMATCH", "detail": eq_info})

    return {
        "valid": valid,
        "task": layout["task"],
        "width": layout["width"],
        "proof_method": proof_method,
        "lrat_verified": lrat_verified,
        "cleanliness": clean_info,
        "equivalence": eq_info,
        "op_counts": _circuit_op_counts(circuit),
        "circuit_sha256": circuit.sha256(),
        "findings": findings,
        "timing_ms": int((time.monotonic() - t0) * 1000),
    }


def verify_arithmetic_qasm3(
    qasm_text: str,
    problem_spec: dict[str, Any],
    *,
    solver: str | None = None,
    workdir: str | None = None,
    timeout: int = 600,
    max_monomials: int = 8192,
    include_dag_summary: bool = False,
) -> dict[str, Any]:
    """Parse OpenQASM 3.0 submission text and verify cleanliness + arithmetic equivalence."""
    try:
        circuit, metadata = parse_qasm3_with_metadata(qasm_text)
    except Exception as exc:
        return {
            "valid": False,
            "task": problem_spec.get("task"),
            "findings": [{"code": "QASM3-PARSE-ERROR", "message": str(exc)}],
            "timing_ms": 0,
        }
    res = verify_arithmetic_kmx(
        circuit,
        metadata,
        problem_spec,
        solver=solver,
        workdir=workdir,
        timeout=timeout,
        max_monomials=max_monomials,
    )
    if include_dag_summary and res.get("valid", False):
        from ftqc_uncompute.qasm_dag import analyze_qasm3_dag

        dag = analyze_qasm3_dag(qasm_text)
        res["dag_summary"] = dag
        op_counts = dict(res.get("op_counts", {}))
        op_counts["COND_FIXUP"] = int(dag["op_counts"]["COND_FIXUP"])
        res["op_counts"] = op_counts
    return res


CHANNEL_PROFILE = "ftqc-arithmetic-channel-1"


def _channel_source_lines(text: str) -> list[list[str]]:
    """Compare executable statements and semantic annotations token for token."""
    lines = []
    for line in text.splitlines():
        code, _, comment = line.partition("//")
        if code.strip():
            lines.append(re.findall(r"[\w.]+|[^\w\s]", code))
        elif comment.strip().startswith("@"):
            lines.append(["//", *re.findall(r"[\w.]+|[^\w\s]", comment)])
    return lines


def verify_arithmetic_channel_qasm3(qasm_text: str, problem_spec: dict[str, Any]) -> dict[str, Any]:
    """Prove the exact pilot isometry on arbitrary quantum inputs and references.

    The season caller selects the authoritative task. This entry point accepts
    the canonical carry-output adder and full-width out-of-place multiplier
    profiles. Archived arithmetic receipts and solver results have separate
    semantics and cannot stand in for the cut proof below.
    """
    import hashlib
    import json
    from .adapters.qiskit_qasm3 import kmx_to_qasm3

    result = {
        "profile": CHANNEL_PROFILE,
        "qasm_sha256": hashlib.sha256(qasm_text.encode("utf-8")).hexdigest(),
        "problem_spec_sha256": hashlib.sha256(json.dumps(
            problem_spec, sort_keys=True, separators=(",", ":")
        ).encode("utf-8")).hexdigest(),
    }

    def refusal(status: str, code: str, detail: str) -> dict[str, Any]:
        return dict(result, status=status, code=code, detail=detail, exact_channel=False)

    task = problem_spec.get("task")
    if task not in ("CQ-Add", "QQ-Add", "CQ-Mul", "QQ-Mul"):
        return refusal("unsupported", "TASK-PROFILE", "No exact channel proof registered for this task")
    width = problem_spec.get("width")
    classical = task.startswith("CQ-")
    addition = task.endswith("-Add")
    if type(width) is not int or width <= 0:
        return refusal("invalid", "TASK-WIDTH", "Expected a positive integer width")
    required = {"task", "width", "out_width"}
    if addition:
        required.add("carry_out")
    if classical:
        required.add("constant")
    extras = set(problem_spec) - required - {"requires_qasm_arith_binding"}
    if extras or not required.issubset(problem_spec):
        return refusal("unsupported", "TASK-PROFILE", "Unrecognized fields or incomplete task contract")
    if problem_spec.get("requires_qasm_arith_binding", True) is not True:
        return refusal("unsupported", "TASK-PROFILE", "QASM binding is required")
    expected_width = width + 1 if addition else 2 * width
    if type(problem_spec["out_width"]) is not int or problem_spec["out_width"] != expected_width:
        return refusal("unsupported", "TASK-PROFILE", "Output width differs from the registered profile")
    if addition and problem_spec["carry_out"] is not True:
        return refusal("unsupported", "TASK-PROFILE", "Addition requires an overflow port")
    if classical and (type(problem_spec["constant"]) is not int or
                      problem_spec["constant"] < 0 or problem_spec["constant"].bit_length() > width):
        return refusal("invalid", "TASK-CONSTANT", "Classical constant is outside the input word")

    try:
        circuit, meta = parse_qasm3_with_metadata(qasm_text)
        roles = meta["roles"]
        emitted = kmx_to_qasm3(circuit, {**roles, "domains": meta["domains"]})
        if _channel_source_lines(qasm_text) != _channel_source_lines(emitted):
            return refusal("unsupported", "QASM-DIALECT", "Input is outside canonical annotated OpenQASM")
        depth = 0
        conditional_ops = 0
        for op in circuit.ops:
            if op.kind == "PUSH_CONDITION":
                depth += 1
            elif op.kind == "POP_CONDITION":
                depth -= 1
                if depth < 0:
                    raise ValueError("Closing brace has no open condition")
            elif depth and op.kind not in ANNOTATION_OPS:
                conditional_ops += 1
        if depth or any(q >= circuit.num_qubits for q in meta["cuts"]):
            raise ValueError("Invalid condition stack or cut wire")
        regs = meta["registers"]
        wire_a = regs.get("a", [])
        wire_b = regs.get("b", [])
        carry = regs.get("cout", [])
        out = regs.get("out", [])
        if meta["domains"] or len(wire_a) != width or len(wire_b) != (0 if classical else width):
            raise ValueError("Input ports do not match the unrestricted problem domain")
        if len(carry) != int(addition) or len(out) != (0 if addition else 2 * width):
            raise ValueError("Incorrect result register or carry port")
        inputs = wire_a + wire_b
        outputs = inputs + carry + out
        scratch = sorted(set(range(circuit.num_qubits)) - set(outputs))
        expected_roles = {"inputs": inputs, "outputs": outputs, "scratch": scratch}
        if any(wires != expected_roles[role] for role, wires in roles.items()):
            raise ValueError("Declared role disagrees with implied ordered input/output ports")
        layout = _resolve_layout(circuit, meta, problem_spec)
    except (ValueError, IndexError, TypeError, ZeroDivisionError) as exc:
        return refusal("invalid", "CIRCUIT-OR-PORTS", str(exc))

    cut = verify_with_cuts(circuit, inputs=inputs, outputs=outputs,
                           allow_branch_global_phase=True, require_input_independent_phase=True)
    if not cut.valid:
        finding = cut.findings[0]
        status = "unsupported" if finding.code == "SYMBOLIC-BUDGET-EXCEEDED" else "invalid"
        return refusal(status, finding.code, finding.message)
    relation = _try_prove_relation_eq(cut, layout, problem_spec, meta, 8192)
    if relation is None or not relation["proved"]:
        detail = (relation or {}).get("detail", {}).get("reason", "no applicable integer relation")
        if relation is None or detail == "symbolic budget exceeded":
            return refusal("unsupported", "PROOF-INCOMPLETE", detail)
        return refusal("invalid", "ARITHMETIC-MISMATCH", detail)

    preserved = inputs if not addition else wire_a if not classical else []
    counts = _circuit_op_counts(circuit)
    counts["COND_FIXUP"] = conditional_ops
    return dict(result, status="proved", code="PROVED", exact_channel=True,
                proof_method="monomial-cuts/integer-relation", circuit_sha256=circuit.sha256(),
                ports=dict(expected_roles, sum=layout["sum_wires"], preserved=preserved),
                op_counts=counts)
