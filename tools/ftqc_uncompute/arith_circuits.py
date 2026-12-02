"""Competition-grade OpenQASM 3.0 & KickMix generators for all 6 arithmetic tasks.

Generates clean, reversible, zero-dirty-reset circuits for:
  - `CQ-Add`  (Gidney-style temporary logical-AND constant addition + optional HMR)
  - `QQ-Add`  (Gidney ripple-carry quantum-quantum addition + optional HMR)
  - `CQ-Mul`  (clean shift-and-add constant multiplier)
  - `QQ-Mul`  (schoolbook clean reversible multiplier with `@cut` boundaries)
  - `CQ-ModMul` (compute-copy-uncompute double-and-add modular multiplier w/ `@probe:quotient`)
  - `QQ-ModMul` (compute-copy-uncompute double-and-add modular multiplier w/ `@probe:quotient`)
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from .adapters.qiskit_qasm3 import kmx_to_qasm3
from .ir_kickmix import Bit, KickMixCircuit, KickMixOp, Qubit, RegisterSpec


class _CircuitBuilder:
    def __init__(self) -> None:
        self.num_qubits = 0
        self.num_bits = 0
        self.ops: list[KickMixOp] = []
        self.registers: list[RegisterSpec] = []
        self._reg_counter = 0

    def alloc_reg(self, name: str, width: int, kind: str = "q") -> tuple[int, ...]:
        if kind == "q":
            ids = tuple(range(self.num_qubits, self.num_qubits + width))
            self.num_qubits += width
            wires = tuple(Qubit(i) for i in ids)
        else:
            ids = tuple(range(self.num_bits, self.num_bits + width))
            self.num_bits += width
            wires = tuple(Bit(i) for i in ids)
        self.registers.append(
            RegisterSpec(reg_id=self._reg_counter, name=name, kind=kind, wires=wires)
        )
        self._reg_counter += 1
        return ids

    def alloc_bit(self) -> int:
        b = self.num_bits
        self.num_bits += 1
        return b

    def emit(self, op: KickMixOp) -> None:
        self.ops.append(op)

    def x(self, q: int, cond: int | None = None) -> None:
        self.emit(KickMixOp("X", qubits=(q,), condition=cond))

    def cx(self, c: int, t: int, cond: int | None = None) -> None:
        self.emit(KickMixOp("CX", qubits=(c, t), condition=cond))

    def ccx(self, c1: int, c2: int, t: int, cond: int | None = None) -> None:
        self.emit(KickMixOp("CCX", qubits=(c1, c2, t), condition=cond))

    def cz(self, c1: int, c2: int, cond: int | None = None) -> None:
        self.emit(KickMixOp("CZ", qubits=(c1, c2), condition=cond))

    def swap(self, q1: int, q2: int, cond: int | None = None) -> None:
        self.emit(KickMixOp("SWAP", qubits=(q1, q2), condition=cond))

    def cswap(self, ctrl: int, q1: int, q2: int, cond: int | None = None) -> None:
        self.emit(KickMixOp("CSWAP", qubits=(ctrl, q1, q2), condition=cond))

    def hmr_uncompute_and(self, c1: int, c2: int, tgt: int) -> None:
        b = self.alloc_bit()
        self.emit(KickMixOp("HMR", qubits=(tgt,), bits=(b,)))
        self.cz(c1, c2, cond=b)

    def cut(self, *qs: int) -> None:
        for q in qs:
            self.emit(KickMixOp("INFO_TAG", info_tag=f"@cut:q{q}"))

    def probe(self, name: str) -> None:
        self.emit(KickMixOp("INFO_TAG", info_tag=f"@probe:{name}"))

    def record_segment(self, fn: Any) -> list[KickMixOp]:
        start = len(self.ops)
        fn()
        return list(self.ops[start:])

    def replay_reverse(self, ops: list[KickMixOp]) -> None:
        """Invert a pure self-inverse gate segment (`X, CX, CCX, SWAP, CSWAP`)."""
        for op in reversed(ops):
            if op.kind in ("INFO_TAG", "DEBUG_PRINT"):
                continue
            if op.kind not in ("X", "CX", "CCX", "SWAP", "CSWAP"):
                raise ValueError(f"Cannot naively invert non-self-inverse op {op.kind!r}")
            self.emit(op)

    def build(self) -> KickMixCircuit:
        return KickMixCircuit(
            ops=tuple(self.ops),
            registers=tuple(self.registers),
            num_qubits=self.num_qubits,
            num_bits=self.num_bits,
        )


def _emit_qq_add(
    b: _CircuitBuilder,
    a: tuple[int, ...],
    t: tuple[int, ...],
    carry_scratch: tuple[int, ...],
    *,
    cout: int | None = None,
    use_hmr: bool = True,
    emit_cuts: bool = True,
) -> None:
    """In-place Gidney ripple-carry addition `t <- (t + a)` (plus optional `cout`), preserving `a`."""
    n = len(a)
    assert len(t) == n
    if n == 1:
        if cout is not None:
            b.ccx(a[0], t[0], cout)
        b.cx(a[0], t[0])
        return

    assert len(carry_scratch) >= n - 1
    b.ccx(a[0], t[0], carry_scratch[0])
    if emit_cuts:
        b.cut(carry_scratch[0])

    for i in range(1, n - 1):
        b.cx(carry_scratch[i - 1], a[i])
        b.cx(carry_scratch[i - 1], t[i])
        b.ccx(a[i], t[i], carry_scratch[i])
        b.cx(carry_scratch[i - 1], carry_scratch[i])
        if emit_cuts:
            b.cut(carry_scratch[i])

    if cout is not None:
        b.cx(carry_scratch[n - 2], a[n - 1])
        b.cx(carry_scratch[n - 2], t[n - 1])
        b.ccx(a[n - 1], t[n - 1], cout)
        b.cx(carry_scratch[n - 2], cout)
        b.cx(carry_scratch[n - 2], a[n - 1])
        b.cx(a[n - 1], t[n - 1])
    else:
        b.cx(carry_scratch[n - 2], t[n - 1])
        b.cx(a[n - 1], t[n - 1])

    for i in range(n - 2, 0, -1):
        b.cx(carry_scratch[i - 1], carry_scratch[i])
        if use_hmr:
            b.hmr_uncompute_and(a[i], t[i], carry_scratch[i])
        else:
            b.ccx(a[i], t[i], carry_scratch[i])
        b.cx(carry_scratch[i - 1], a[i])
        b.cx(a[i], t[i])
        if emit_cuts:
            b.cut(t[i])

    if use_hmr:
        b.hmr_uncompute_and(a[0], t[0], carry_scratch[0])
    else:
        b.ccx(a[0], t[0], carry_scratch[0])
    b.cx(a[0], t[0])
    if emit_cuts:
        b.cut(t[0])


def _emit_cq_add_inplace(
    b: _CircuitBuilder,
    a: tuple[int, ...],
    constant: int,
    carry_scratch: tuple[int, ...],
    *,
    cout: int | None = None,
    use_hmr: bool = True,
    emit_cuts: bool = True,
) -> None:
    """In-place constant addition `a <- (a + constant)` (plus optional `cout`)."""
    n = len(a)
    c = constant & ((1 << n) - 1)
    if c == 0:
        return
    k0 = (c & -c).bit_length() - 1
    if k0 == n - 1:
        if cout is not None:
            b.cx(a[n - 1], cout)
        b.x(a[n - 1])
        return

    # Copy a[k0] into carry[0] as incoming carry into k0 + 1.
    assert len(carry_scratch) >= (n - 1 - k0)
    b.cx(a[k0], carry_scratch[0])
    if emit_cuts:
        b.cut(carry_scratch[0])

    # Forward carry chain for bits i = k0+1 .. n-2.
    # For c_i == 0: next = cin & a[i]
    # For c_i == 1: next = cin | a[i] = ~((~cin) & (~a[i]))
    for idx, i in enumerate(range(k0 + 1, n - 1), start=1):
        cin = carry_scratch[idx - 1]
        cnext = carry_scratch[idx]
        cbit = (c >> i) & 1
        if cbit == 1:
            b.x(cin)
            b.x(a[i])
            b.ccx(cin, a[i], cnext)
            b.x(cin)
            b.x(a[i])
            b.x(cnext)
        else:
            b.ccx(cin, a[i], cnext)
        if emit_cuts:
            b.cut(cnext)

    top_cin = carry_scratch[n - 2 - k0]
    top_cbit = (c >> (n - 1)) & 1
    if cout is not None:
        if top_cbit == 1:
            b.x(top_cin)
            b.x(a[n - 1])
            b.ccx(top_cin, a[n - 1], cout)
            b.x(top_cin)
            b.x(a[n - 1])
            b.x(cout)
        else:
            b.ccx(top_cin, a[n - 1], cout)
    # Sum at top bit n - 1.
    b.cx(top_cin, a[n - 1])
    if top_cbit == 1:
        b.x(a[n - 1])

    # Reverse sweep to uncompute carry_scratch and update sum bits i = n-2 .. k0+1.
    for idx in range(n - 2 - k0, 0, -1):
        i = k0 + idx
        cin = carry_scratch[idx - 1]
        cnext = carry_scratch[idx]
        cbit = (c >> i) & 1
        if cbit == 1:
            b.x(cnext)
            b.x(cin)
            b.x(a[i])
            if use_hmr:
                b.hmr_uncompute_and(cin, a[i], cnext)
            else:
                b.ccx(cin, a[i], cnext)
            b.x(cin)
            b.x(a[i])
        else:
            if use_hmr:
                b.hmr_uncompute_and(cin, a[i], cnext)
            else:
                b.ccx(cin, a[i], cnext)
        b.cx(cin, a[i])
        if cbit == 1:
            b.x(a[i])
        if emit_cuts:
            b.cut(a[i])

    # Uncompute carry_scratch[0] == a[k0] via CX(a[k0], carry[0]), then toggle a[k0].
    b.cx(a[k0], carry_scratch[0])
    b.x(a[k0])
    if emit_cuts:
        b.cut(a[k0])


def _emit_add_n_into_wide(
    b: _CircuitBuilder,
    a: tuple[int, ...],
    tgt: tuple[int, ...],
    carry_scratch: tuple[int, ...],
    *,
    cout: int | None = None,
    use_hmr: bool = True,
    emit_cuts: bool = True,
) -> None:
    """In-place addition `tgt[0..m-1] <- (tgt + a)` for `1 <= n <= m` preserving `a`."""
    n = len(a)
    m = len(tgt)
    assert 1 <= n <= m
    if m == n:
        _emit_qq_add(b, a, tgt, carry_scratch, cout=cout, use_hmr=use_hmr, emit_cuts=emit_cuts)
        return
    assert len(carry_scratch) >= m - 1

    # Step 0
    b.ccx(a[0], tgt[0], carry_scratch[0])
    if emit_cuts:
        b.cut(carry_scratch[0])

    # Steps 1 .. n - 1 (both a[i] and tgt[i] active)
    for i in range(1, n):
        b.cx(carry_scratch[i - 1], a[i])
        b.cx(carry_scratch[i - 1], tgt[i])
        b.ccx(a[i], tgt[i], carry_scratch[i])
        b.cx(carry_scratch[i - 1], carry_scratch[i])
        if emit_cuts:
            b.cut(carry_scratch[i])

    # Steps n .. m - 2 (a[i] == 0)
    for i in range(n, m - 1):
        b.ccx(carry_scratch[i - 1], tgt[i], carry_scratch[i])
        if emit_cuts:
            b.cut(carry_scratch[i])

    # Top bit m - 1 (a[m-1] == 0)
    if cout is not None:
        b.ccx(carry_scratch[m - 2], tgt[m - 1], cout)
    b.cx(carry_scratch[m - 2], tgt[m - 1])

    # Reverse tail m - 2 .. n
    for i in range(m - 2, n - 1, -1):
        if use_hmr:
            b.hmr_uncompute_and(carry_scratch[i - 1], tgt[i], carry_scratch[i])
        else:
            b.ccx(carry_scratch[i - 1], tgt[i], carry_scratch[i])
        b.cx(carry_scratch[i - 1], tgt[i])
        if emit_cuts:
            b.cut(tgt[i])

    # Reverse n - 1 .. 1
    for i in range(n - 1, 0, -1):
        b.cx(carry_scratch[i - 1], carry_scratch[i])
        if use_hmr:
            b.hmr_uncompute_and(a[i], tgt[i], carry_scratch[i])
        else:
            b.ccx(a[i], tgt[i], carry_scratch[i])
        b.cx(carry_scratch[i - 1], a[i])
        b.cx(a[i], tgt[i])
        if emit_cuts:
            b.cut(tgt[i])

    # Reverse step 0
    if use_hmr:
        b.hmr_uncompute_and(a[0], tgt[0], carry_scratch[0])
    else:
        b.ccx(a[0], tgt[0], carry_scratch[0])
    b.cx(a[0], tgt[0])
    if emit_cuts:
        b.cut(tgt[0])


def _emit_ctrl_cq_add_const(
    b: _CircuitBuilder,
    ctrl: int,
    target: tuple[int, ...],
    constant: int,
    temp_row: tuple[int, ...],
    carry_scratch: tuple[int, ...],
    *,
    use_hmr: bool = False,
    emit_cuts: bool = True,
) -> None:
    """Reversibly add `(ctrl ? constant : 0)` into `target` mod `2^len(target)`."""
    w = len(target)
    c = constant & ((1 << w) - 1)
    if c == 0:
        return
    for i in range(w):
        if (c >> i) & 1:
            b.cx(ctrl, temp_row[i])
    _emit_qq_add(
        b,
        temp_row[:w],
        target,
        carry_scratch,
        cout=None,
        use_hmr=use_hmr,
        emit_cuts=emit_cuts,
    )
    for i in range(w):
        if (c >> i) & 1:
            b.cx(ctrl, temp_row[i])


def build_arithmetic_circuit(
    task: str,
    params: dict[str, Any],
    *,
    use_hmr: bool = True,
    emit_cuts: bool = True,
    emit_probes: bool = True,
) -> tuple[KickMixCircuit, dict[str, Any]]:
    """Construct a `(KickMixCircuit, metadata)` pair for one of the 6 competition tasks."""
    n = int(params.get("width", params.get("n", 0)))
    if n <= 0:
        raise ValueError("width/n must be positive")
    b = _CircuitBuilder()
    metadata: dict[str, Any] = {}

    if task == "CQ-Add":
        c = int(params["constant"])
        with_cout = bool(params.get("carry_out", False)) or (int(params.get("out_width", n)) > n)
        a = b.alloc_reg("a", n)
        cout = b.alloc_reg("cout", 1) if with_cout else None
        carry = b.alloc_reg("carry", max(1, n)) if n >= 2 else ()
        _emit_cq_add_inplace(
            b,
            a,
            c,
            carry,
            cout=cout[0] if cout else None,
            use_hmr=use_hmr,
            emit_cuts=emit_cuts,
        )
        metadata["inputs"] = list(a)
        metadata["outputs"] = list(a) + (list(cout) if cout else [])

    elif task == "QQ-Add":
        with_cout = bool(params.get("carry_out", False)) or (int(params.get("out_width", n)) > n)
        a = b.alloc_reg("a", n)
        t = b.alloc_reg("b", n)
        cout = b.alloc_reg("cout", 1) if with_cout else None
        carry = b.alloc_reg("carry", max(1, n - 1)) if n >= 2 else ()
        _emit_qq_add(
            b,
            a,
            t,
            carry,
            cout=cout[0] if cout else None,
            use_hmr=use_hmr,
            emit_cuts=emit_cuts,
        )
        metadata["inputs"] = list(a) + list(t)
        metadata["outputs"] = list(a) + list(t) + (list(cout) if cout else [])

    elif task == "CQ-Mul":
        c = int(params["constant"])
        out_w = int(params.get("out_width", 2 * n))
        a = b.alloc_reg("a", n)
        out = b.alloc_reg("out", out_w)
        # Schoolbook shift-and-add controlled on constant bits of c using temp = (c_j ? a : 0) or direct.
        # Add (a << j) into out[j : j + n] whenever bit j of c is 1, with carry out[j + n].
        carry = b.alloc_reg("carry", max(1, n))
        for j in range(out_w):
            if (c >> j) & 1:
                width_slice = min(n, out_w - j)
                cout_w = out[j + n] if (j + n < out_w) else None
                _emit_qq_add(
                    b,
                    a[:width_slice],
                    out[j : j + width_slice],
                    carry[: max(1, width_slice - 1)],
                    cout=cout_w,
                    use_hmr=use_hmr,
                    emit_cuts=emit_cuts,
                )
                if emit_cuts:
                    b.cut(*out[j : min(out_w, j + n + 1)])
        metadata["inputs"] = list(a)
        metadata["outputs"] = list(a) + list(out)

    elif task == "QQ-Mul":
        out_w = int(params.get("out_width", 2 * n))
        a = b.alloc_reg("a", n)
        b_reg = b.alloc_reg("b", n)
        out = b.alloc_reg("out", out_w)
        row = b.alloc_reg("row", n)
        carry = b.alloc_reg("carry", max(1, n - 1)) if n >= 2 else ()
        for i in range(min(n, out_w)):
            width_slice = min(n, out_w - i)
            for k in range(width_slice):
                b.ccx(a[i], b_reg[k], row[k])
            cout_w = out[i + n] if (i + n < out_w) else None
            _emit_qq_add(
                b,
                row[:width_slice],
                out[i : i + width_slice],
                carry,
                cout=cout_w,
                use_hmr=use_hmr,
                emit_cuts=emit_cuts,
            )
            if emit_cuts:
                b.cut(*out[i : min(out_w, i + n + 1)])
            for k in range(width_slice):
                if use_hmr:
                    b.hmr_uncompute_and(a[i], b_reg[k], row[k])
                else:
                    b.ccx(a[i], b_reg[k], row[k])
        metadata["inputs"] = list(a) + list(b_reg)
        metadata["outputs"] = list(a) + list(b_reg) + list(out)

    elif task in ("CQ-ModMul", "QQ-ModMul"):
        M = int(params["modulus"])
        c = int(params["constant"]) if task == "CQ-ModMul" else 0
        is_qq = task == "QQ-ModMul"
        a = b.alloc_reg("a", n)
        b_reg = b.alloc_reg("b", n) if is_qq else ()
        out = b.alloc_reg("out", n)
        prod = b.alloc_reg("product", 2 * n)
        rem = b.alloc_reg("rem", n + 1)
        q_reg = b.alloc_reg("quotient", 2 * n)
        row = b.alloc_reg("row", n + 1)
        carry = b.alloc_reg("carry", 2 * n)

        # Stage 1: prod[0..2n-1] = a * b (or a * c)
        if is_qq:
            for i in range(n):
                for k in range(n):
                    b.ccx(a[i], b_reg[k], row[k])
                _emit_qq_add(
                    b,
                    row[:n],
                    prod[i : i + n],
                    carry[: max(1, n - 1)],
                    cout=prod[i + n],
                    use_hmr=use_hmr,
                    emit_cuts=emit_cuts,
                )
                if emit_cuts:
                    b.cut(*prod[i : min(2 * n, i + n + 1)])
                for k in range(n):
                    if use_hmr:
                        b.hmr_uncompute_and(a[i], b_reg[k], row[k])
                    else:
                        b.ccx(a[i], b_reg[k], row[k])
        else:
            for j in range(2 * n):
                if (c >> j) & 1:
                    width_slice = min(n, 2 * n - j)
                    cout_w = prod[j + n] if (j + n < 2 * n) else None
                    _emit_qq_add(
                        b,
                        a[:width_slice],
                        prod[j : j + width_slice],
                        carry[: max(1, width_slice - 1)],
                        cout=cout_w,
                        use_hmr=use_hmr,
                        emit_cuts=emit_cuts,
                    )
                    if emit_cuts:
                        b.cut(*prod[j : min(2 * n, j + n + 1)])

        if emit_probes:
            b.probe("product")

        # Stage 2: (rem, q_reg) = divmod(prod, M) via shift-and-subtract on (n+1)-bit rem
        twos_m = (1 << (n + 1)) - M
        step_segments: list[tuple[int, list[KickMixOp]]] = []
        for i in range(2 * n - 1, -1, -1):
            def _one_mod_step(bit_idx: int = i) -> None:
                for k in range(n, 0, -1):
                    b.swap(rem[k], rem[k - 1])
                b.cx(prod[bit_idx], rem[0])
                # Subtract M unconditionally; rem[n] becomes borrow bit (1 iff rem_before < M).
                _emit_cq_add_inplace(b, rem, twos_m, carry[: n + 1], cout=None, use_hmr=False, emit_cuts=False)
                b.cx(rem[n], q_reg[bit_idx])
                _emit_ctrl_cq_add_const(b, q_reg[bit_idx], rem, M, row, carry[:n], use_hmr=False, emit_cuts=False)
                b.x(q_reg[bit_idx])

            seg = b.record_segment(_one_mod_step)
            step_segments.append((i, seg))
            if emit_probes:
                b.probe(f"modfwd_{i}")

        if emit_probes:
            b.probe("quotient")
        for k in range(n):
            b.cx(rem[k], out[k])
        if emit_probes:
            b.probe("copyout")
        for i, seg in reversed(step_segments):
            b.replay_reverse(seg)
            if emit_probes:
                b.probe(f"modrev_{i}")
        if emit_probes:
            b.probe("out_ready")

        # Stage 3: Uncompute prod cleanly via X(prod); +mul_into_2n; X(prod)
        for q in prod:
            b.x(q)
        ov = q_reg  # Reuse now-clean quotient scratch wires for stage-3 overflow witnesses (== 0 on P==a*b).
        if is_qq:
            for i in range(n):
                for k in range(n):
                    b.ccx(a[i], b_reg[k], row[k])
                _emit_add_n_into_wide(
                    b,
                    row[:n],
                    prod[i : 2 * n],
                    carry[: 2 * n - 1],
                    cout=ov[i],
                    use_hmr=use_hmr,
                    emit_cuts=emit_cuts,
                )
                if emit_cuts:
                    b.cut(*prod[i : 2 * n])
                for k in range(n):
                    if use_hmr:
                        b.hmr_uncompute_and(a[i], b_reg[k], row[k])
                    else:
                        b.ccx(a[i], b_reg[k], row[k])
        else:
            # Classical-quantum Stage 3: subtract c << j cleanly from ~prod via _emit_add_n_into_wide
            c_idx = 0
            for j in range(2 * n):
                if (c >> j) & 1:
                    width_slice = min(n, 2 * n - j)
                    _emit_add_n_into_wide(
                        b,
                        a[:width_slice],
                        prod[j : 2 * n],
                        carry[: 2 * n - 1],
                        cout=ov[c_idx],
                        use_hmr=use_hmr,
                        emit_cuts=emit_cuts,
                    )
                    if emit_cuts:
                        b.cut(*prod[j : 2 * n])
                    c_idx += 1
        for q in prod:
            b.x(q)

        metadata["inputs"] = list(a) + list(b_reg)
        metadata["outputs"] = list(a) + list(b_reg) + list(out)
        doms = [{"reg": "a", "max_exclusive": M}]
        if is_qq:
            doms.append({"reg": "b", "max_exclusive": M})
        metadata["domains"] = doms
    else:
        raise ValueError(f"Unsupported task {task!r}")

    return b.build(), metadata


def build_arithmetic_qasm3(
    task: str,
    params: dict[str, Any],
    *,
    use_hmr: bool = True,
    emit_cuts: bool = True,
    emit_probes: bool = True,
    extra_metadata: dict[str, Any] | None = None,
) -> str:
    """Build OpenQASM 3.0 submission string for a given arithmetic task."""
    circ, meta = build_arithmetic_circuit(
        task,
        params,
        use_hmr=use_hmr,
        emit_cuts=emit_cuts,
        emit_probes=emit_probes,
    )
    if extra_metadata:
        meta = dict(meta)
        meta.update(extra_metadata)
    return kmx_to_qasm3(circ, metadata=meta)
