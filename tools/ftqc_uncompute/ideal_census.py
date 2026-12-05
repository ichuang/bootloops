"""Full-reservation, zero-latency ideal circuit costs on the arithmetic QASM dialect."""
from collections import Counter
from fractions import Fraction
import re

from .adapters.qiskit_qasm3 import parse_qasm3_with_metadata


def _toffoli(a, b, c):
    """Ancilla-free Clifford+T Toffoli with controls a,b and target c."""
    return [
        ("H", c), ("CX", b, c), ("TDG", c), ("CX", a, c), ("T", c),
        ("CX", b, c), ("TDG", c), ("CX", a, c), ("T", b), ("T", c),
        ("H", c), ("CX", a, b), ("T", a), ("TDG", b), ("CX", a, b),
    ]


def _expand(op):
    wires = op.qubits
    if op.kind in ("CCX", "CCZ", "CSWAP"):
        a, b, c = wires
        core = _toffoli(a, b, c)
        if op.kind == "CCZ":
            return [("H", c), *core, ("H", c)]
        if op.kind == "CSWAP":
            return [("CX", c, b), *core, ("CX", c, b)]
        return core
    if op.kind == "SWAP":
        a, b = wires
        return [("CX", a, b), ("CX", b, a), ("CX", a, b)]
    if op.kind == "HMR":
        return [("H", *wires), ("MEAS", *wires), ("RESET", *wires)]
    if op.kind == "Z_POW":
        angles = {Fraction(0): (), Fraction(1): ("Z",), Fraction(1, 2): ("S",),
                  Fraction(3, 2): ("SDG",), Fraction(1, 4): ("T",),
                  Fraction(7, 4): ("TDG",), Fraction(3, 4): ("S","T"),
                  Fraction(5, 4): ("SDG","TDG")}
        phase = op.angle % 2
        if phase not in angles:
            raise ValueError(f"Z phase {phase} needs an explicit synthesis")
        return [(gate, *wires) for gate in angles[phase]]
    if op.kind in ("X", "CX", "Z", "CZ", "R"):
        return [("RESET" if op.kind == "R" else op.kind, *wires)]
    raise ValueError(f"unsupported census operation {op.kind}")


# Only complete single-line statements may be consumed by the arithmetic importer.
# In particular a valid first operation before a semicolon must never hide a second.
_Q = r"q\[\d+\]"
_B = r"b\[\d+\]"
_STATEMENT = re.compile("|".join((
    r'OPENQASM 3(?:\.0)?;', r'include "stdgates\.inc";',
    r'qubit\[\d+\]\s+q;', r'bit\[\d+\]\s+b;',
    rf'if\s*\(\s*{_B}\s*\)\s*\{{', r'\}', r'gphase\(pi\);',
    rf'{_B}\s*=\s*measure\s+{_Q};',
    rf'(?:h|x|z|s|sdg|t|tdg|reset)\s+{_Q};',
    rf'(?:cx|cz|swap)\s+{_Q}\s*,\s*{_Q};',
    rf'(?:ccx|ccz|cswap)\s+{_Q}\s*,\s*{_Q}\s*,\s*{_Q};',
    rf'p\(\s*pi\s*\*\s*-?\d+\s*/\s*\d+\s*\)\s+{_Q};',
)))


def ideal_census(qasm: str) -> dict:
    """Schedule an already verified BootLoops arithmetic QASM program on its declared wires.

    All guarded slots are reserved. Gates use one tick; the classical measurement
    result is ready at the end of its tick. Read-after-write and write-after-read
    dependencies on a classical bit are respected. Metadata and global phase
    have zero resource cost. This accounting routine does not certify a channel.
    """
    # The generic importer allows inferred sizes. The reserved reference requires
    # fixed register declarations, including qubits never acted on.
    body = "\n".join(line.partition("//")[0].strip() for line in qasm.splitlines())
    for number, line in enumerate(body.splitlines(), 1):
        if line and not _STATEMENT.fullmatch(line):
            raise ValueError(f"unsupported or malformed arithmetic QASM on line {number}")
    try:
        circuit, _ = parse_qasm3_with_metadata(qasm)
    except ZeroDivisionError as exc:
        raise ValueError("zero phase denominator") from exc
    for decl, register, count in (("qubit", "q", circuit.num_qubits), ("bit", "b", circuit.num_bits)):
        widths = re.findall(rf"^{decl}\[(\d+)\]\s+{register};$", body, re.MULTILINE)
        if len(widths) > 1 or (int(widths[0]) if widths else 0) != count:
            raise ValueError(f"inconsistent declared {decl} width")

    clocks = [0] * circuit.num_qubits
    written = [0] * circuit.num_bits
    read = [0] * circuit.num_bits
    predicates = []
    counts = Counter()
    ccx_count = active = 0
    for op in circuit.ops:
        if op.kind == "PUSH_CONDITION":
            predicates.append(op.condition)
            continue
        if op.kind == "POP_CONDITION":
            if not predicates:
                raise ValueError("unmatched end of conditional")
            predicates.pop()
            continue
        if op.kind in ("INFO_TAG", "NEG"):
            continue
        conditions = set(predicates)
        if op.condition is not None:
            conditions.add(op.condition)
        if conditions.intersection(op.bits):
            raise ValueError("assignment inside its own condition requires a saved predicate")
        start = max((written[i] for i in conditions), default=0)
        ccx_count += op.kind in ("CCX","CCZ","CSWAP")
        for kind, *wires in _expand(op):
            last = max(start, *(clocks[i] for i in wires))
            if kind == "MEAS":
                bit = op.bits[0]
                last = max(last, written[bit], read[bit])
                written[bit] = last + 1
            finish = last + 1
            for i in wires:
                clocks[i] = finish
            for i in conditions:
                read[i] = max(read[i], finish)
            counts[kind] += 1
            active += len(wires)
    if predicates:
        raise ValueError("unterminated conditional")
    depth, width = max(clocks, default=0), len(clocks)
    volume = width * depth
    idles = volume - active
    gates = sum(n for k, n in counts.items() if k not in ("MEAS", "RESET"))
    return dict(Q0=width, D0=depth, G0=gates, L0=sum(counts.values()) + idles,
                V0=volume, active=active, idle=idles, CCX=ccx_count,
                counts=dict(sorted(counts.items())))
