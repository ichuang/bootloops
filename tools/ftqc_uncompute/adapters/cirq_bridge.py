"""Optional Cirq `Circuit` bridge (`skip-by-name` when `cirq` is absent)."""

from __future__ import annotations

from fractions import Fraction
import importlib.util
from typing import Any

from ..ir_kickmix import ANNOTATION_OPS, KickMixCircuit, KickMixOp


def cirq_available() -> bool:
    return importlib.util.find_spec("cirq") is not None


def to_cirq_circuit(circuit: KickMixCircuit) -> Any:
    """Convert an unconditioned or 1-level classically-controlled `KickMixCircuit` to `cirq.Circuit`."""
    if not cirq_available():
        raise ImportError("Optional dependency `cirq` is not installed")
    import cirq  # type: ignore[import-not-found]

    qs = cirq.LineQubit.range(circuit.num_qubits)
    cirq_ops: list[Any] = []
    for op in circuit.ops:
        if op.kind in ANNOTATION_OPS:
            continue
        k = op.kind
        gate_op: Any = None
        if k == "X":
            gate_op = cirq.X(qs[op.qubits[0]])
        elif k == "CX":
            gate_op = cirq.CNOT(qs[op.qubits[0]], qs[op.qubits[1]])
        elif k == "CCX":
            gate_op = cirq.TOFFOLI(qs[op.qubits[0]], qs[op.qubits[1]], qs[op.qubits[2]])
        elif k == "SWAP":
            gate_op = cirq.SWAP(qs[op.qubits[0]], qs[op.qubits[1]])
        elif k == "CSWAP":
            gate_op = cirq.CSWAP(qs[op.qubits[0]], qs[op.qubits[1]], qs[op.qubits[2]])
        elif k == "Z":
            gate_op = cirq.Z(qs[op.qubits[0]])
        elif k == "CZ":
            gate_op = cirq.CZ(qs[op.qubits[0]], qs[op.qubits[1]])
        elif k == "CCZ":
            gate_op = cirq.CCZ(qs[op.qubits[0]], qs[op.qubits[1]], qs[op.qubits[2]])
        elif k == "R":
            gate_op = cirq.reset(qs[op.qubits[0]])
        elif k == "HMR":
            q = qs[op.qubits[0]]
            key = f"b{op.bits[0]}"
            cirq_ops.append(cirq.H(q))
            cirq_ops.append(cirq.measure(q, key=key))
            cirq_ops.append(cirq.reset(q))
            continue
        if gate_op is not None:
            if op.condition is not None:
                gate_op = gate_op.with_classical_controls(f"b{op.condition}")
            cirq_ops.append(gate_op)
    return cirq.Circuit(cirq_ops)


def _emit_cirq_single_op(g: Any, qids: tuple[int, ...], cirq: Any) -> KickMixOp:
    if g == cirq.X:
        return KickMixOp("X", qubits=qids)
    if g == cirq.CNOT:
        return KickMixOp("CX", qubits=qids)
    if g == cirq.TOFFOLI:
        return KickMixOp("CCX", qubits=qids)
    if g == cirq.SWAP:
        return KickMixOp("SWAP", qubits=qids)
    if g == cirq.CSWAP:
        return KickMixOp("CSWAP", qubits=qids)
    if g == cirq.Z:
        return KickMixOp("Z", qubits=qids)
    if g == cirq.CZ:
        return KickMixOp("CZ", qubits=qids)
    if g == cirq.CCZ:
        return KickMixOp("CCZ", qubits=qids)
    if g == cirq.S:
        return KickMixOp("Z_POW", qubits=qids, angle=Fraction(1, 2))
    if g == cirq.S ** -1:
        return KickMixOp("Z_POW", qubits=qids, angle=Fraction(-1, 2))
    if g == cirq.T:
        return KickMixOp("Z_POW", qubits=qids, angle=Fraction(1, 4))
    if g == cirq.T ** -1:
        return KickMixOp("Z_POW", qubits=qids, angle=Fraction(-1, 4))
    if isinstance(g, cirq.ResetChannel):
        return KickMixOp("R", qubits=qids)
    raise ValueError(f"Unsupported Cirq gate {g!r}")


def from_cirq_circuit(cirq_circ: Any) -> KickMixCircuit:
    """Convert a Cirq `Circuit` (including `SWAP`, `CSWAP`, `reset`, `HMR` triples, `CCZ` triples,
    and single-key `with_classical_controls`) into `KickMixCircuit`.
    """
    if not cirq_available():
        raise ImportError("Optional dependency `cirq` is not installed")
    import cirq  # type: ignore[import-not-found]

    q_list = sorted(cirq_circ.all_qubits())
    q_map = {q: idx for idx, q in enumerate(q_list)}
    all_ops = list(cirq_circ.all_operations())
    ops: list[KickMixOp] = []
    bit_map: dict[str, int] = {}

    def bit_id(key: Any) -> int:
        s = str(key)
        if s.startswith("b") and s[1:].isdigit():
            idx = int(s[1:])
        else:
            idx = bit_map.setdefault(s, len(bit_map))
        return idx

    i = 0
    while i < len(all_ops):
        cop = all_ops[i]
        # Pattern 1: H(q); measure(q, key=k); reset(q) -> HMR
        if i + 2 < len(all_ops):
            c0, c1, c2 = all_ops[i], all_ops[i + 1], all_ops[i + 2]
            if (
                c0.gate == cirq.H
                and isinstance(c1.gate, cirq.MeasurementGate)
                and len(c1.qubits) == 1
                and isinstance(c2.gate, cirq.ResetChannel)
                and c0.qubits == c1.qubits == c2.qubits
            ):
                b_idx = bit_id(c1.gate.key)
                ops.append(KickMixOp("HMR", qubits=(q_map[c0.qubits[0]],), bits=(b_idx,)))
                i += 3
                continue
            # Pattern 2: H(z); TOFFOLI(x, y, z); H(z) -> CCZ(x, y, z)
            if (
                c0.gate == cirq.H
                and c1.gate == cirq.TOFFOLI
                and c2.gate == cirq.H
                and len(c0.qubits) == 1
                and c0.qubits[0] == c1.qubits[2] == c2.qubits[0]
            ):
                qids = tuple(q_map[q] for q in c1.qubits)
                ops.append(KickMixOp("CCZ", qubits=qids))
                i += 3
                continue

        cond: int | None = None
        sub = cop
        if hasattr(cop, "classical_controls") and cop.classical_controls:
            ctrls = list(cop.classical_controls)
            if len(ctrls) != 1:
                raise ValueError(f"Multiple classical controls not supported: {cop!r}")
            ctrl = ctrls[0]
            keys = list(getattr(ctrl, "keys", ()))
            if len(keys) != 1:
                raise ValueError(f"Unsupported classical control {ctrl!r}")
            cond = bit_id(keys[0])
            sub = cop.without_classical_controls()
        qids = tuple(q_map[q] for q in sub.qubits)
        kmx_op = _emit_cirq_single_op(sub.gate, qids, cirq)
        if cond is not None:
            kmx_op = KickMixOp(
                kmx_op.kind,
                qubits=kmx_op.qubits,
                bits=kmx_op.bits,
                angle=kmx_op.angle,
                condition=cond,
                info_tag=kmx_op.info_tag,
            )
        ops.append(kmx_op)
        i += 1

    nb = max([b for op in ops for b in op.bits] + [op.condition for op in ops if op.condition is not None], default=-1) + 1
    return KickMixCircuit(ops=tuple(ops), num_qubits=len(q_list), num_bits=nb)


def cirq_to_qasm3(cirq_circ: Any, metadata: dict[str, Any] | None = None) -> str:
    """Export a Cirq `Circuit` directly to competition OpenQASM 3.0."""
    from .qiskit_qasm3 import kmx_to_qasm3

    return kmx_to_qasm3(from_cirq_circuit(cirq_circ), metadata=metadata)
