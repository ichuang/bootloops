"""Local five-site tape for two consecutive constant-bit carry updates."""

from ftqc_magic.rings import ZOmega8

_PRIMITIVES = ("native_ccz", "clifford_t")
_ARITY = {"I": 1, "X": 1, "H": 1, "T": 1, "TDG": 1, "CX": 2, "CCZ": 3}
_SITES = range(5)
_SQRT2 = ZOmega8.omega_pow(1) - ZOmega8.omega_pow(3)


def _parameters(a, b, primitive):
    if any(type(k) is not int or k not in (0, 1) for k in (a, b)):
        raise ValueError("each known bit must be the integer 0 or 1")
    if primitive not in _PRIMITIVES:
        raise ValueError(f"unknown carry primitive {primitive!r}")


def _tick(*gates):
    occupied = {q for gate in gates for q in gate[1:]}
    return [*gates, *(("I", q) for q in _SITES if q not in occupied)]


def _stage(left, bit, primitive):
    x, y, z = left, left + 1, left + 2
    xy, yz = ("CX", x, y), ("CX", y, z)
    if primitive == "native_ccz":
        # x OR y = 1 XOR ((1 XOR x) AND (1 XOR y)). Both control
        # complements can share each target-H tick; the final X has its own tick.
        controls = (("X", x), ("X", y)) if bit else ()
        stage = [_tick(("H", z), *controls), _tick(("CCZ", x, y, z)),
                 _tick(("H", z), *controls)]
        if bit:
            stage.append(_tick(("X", z)))
        return stage
    # CCZ phase: +x+y+z -(x^y)-(x^z)-(y^z) +(x^y^z) modulo 8.
    # The eight alternating neighbor CXs restore all three parity wires.
    stage = [
        _tick(("H", z), ("T", x), ("T", y)),
        _tick(("T", z), xy),
        _tick(("TDG", y)),
        _tick(yz),
        _tick(("T", z), xy),
        _tick(yz),
        _tick(("TDG", z), xy),
        _tick(yz),
        _tick(("TDG", z), xy),
        _tick(yz),
        _tick(("H", z)),
    ]
    if bit:
        # XOR the control parity into z, restoring y even for a dirty target.
        stage.extend((_tick(xy), _tick(yz), _tick(xy)))
    return stage


def carry_schedule(a, b, primitive):
    """Return [stage][tick][operation] for the path 0--1--2--3--4."""
    _parameters(a, b, primitive)
    return [_stage(0, a, primitive), _stage(2, b, primitive)]


def locations(schedule):
    """Yield ((stage, tick, slot), operation), including every idle."""
    for s, stage in enumerate(schedule):
        for t, tick in enumerate(stage):
            for i, operation in enumerate(tick):
                yield (s, t, i), operation


def _validate_layout(schedule, primitive):
    def sequence(x):
        return isinstance(x, (tuple, list)) and len(x) > 0

    if not sequence(schedule) or len(schedule) != 2:
        raise ValueError("expected two carry stages")
    for s, stage in enumerate(schedule):
        if not sequence(stage):
            raise ValueError(f"empty or malformed stage {s}")
        for t, tick in enumerate(stage):
            if not sequence(tick):
                raise ValueError(f"empty or malformed tick {(s, t)}")
            occupied = []
            for op in tick:
                if not sequence(op) or type(op[0]) is not str or op[0] not in _ARITY:
                    raise ValueError(f"unknown operation at {(s, t)}")
                name, *qs = op
                if len(qs) != _ARITY[name] or any(type(q) is not int or q not in _SITES for q in qs):
                    raise ValueError(f"bad operands at {(s, t)}")
                if name == "CCZ" and primitive != "native_ccz":
                    raise ValueError("CCZ outside the Clifford+T alphabet")
                if name in ("T", "TDG") and primitive != "clifford_t":
                    raise ValueError("T or TDG outside the native CCZ alphabet")
                if name != "I" and any(q not in range(2*s, 2*s + 3) for q in qs):
                    raise ValueError(f"active gate outside stage {s}")
                if max(qs) - min(qs) != len(qs) - 1:
                    raise ValueError(f"disconnected gate at {(s, t)}")
                occupied.extend(qs)
            if sorted(occupied) != list(_SITES):
                raise ValueError(f"tick {(s, t)} must cover every site exactly once")


def _apply(state, op):
    """Apply a gate in Z[omega_8], omitting H's common 1/sqrt(2) factor."""
    name, *qs = op
    if name == "I":
        return
    mask = 1 << qs[-1]
    if name in ("X", "CX", "H"):
        for lo in range(32):
            if lo & mask or (name == "CX" and not lo & (1 << qs[0])):
                continue
            hi = lo | mask
            a, b = state[lo], state[hi]
            if name == "H":
                state[lo], state[hi] = a + b, a - b
            else:
                state[lo], state[hi] = b, a
    else:
        mask = sum(1 << q for q in qs)
        phase = ZOmega8.omega_pow({"T": 1, "TDG": -1, "CCZ": 4}[name])
        for i in range(32):
            if i & mask == mask:
                state[i] = state[i] * phase


def verify_schedule(schedule, a, b, primitive):
    """Check the full map after each stage on every input, including exact phases.

    Return True on success. Raise ValueError on an invalid tape or mismatch.
    Integers representing computational basis states have site 0 in the low bit.
    """
    _parameters(a, b, primitive)
    _validate_layout(schedule, primitive)
    for basis in range(32):
        state = [ZOmega8.zero()] * 32
        state[basis] = scale = ZOmega8.one()
        expected = basis
        for s, (stage, bit) in enumerate(zip(schedule, (a, b))):
            for tick in stage:
                for op in tick:
                    _apply(state, op)
                    if op[0] == "H":
                        scale *= _SQRT2
            left = 2*s
            # Binary addition supplies the oracle, independent of gate synthesis.
            carry = (((expected >> left) & 1) + ((expected >> (left + 1)) & 1) + bit) // 2
            expected ^= carry << (left + 2)
            if state[expected] != scale or any(not amp.is_zero() for j, amp in enumerate(state)
                                               if j != expected):
                raise ValueError(f"carry mismatch after stage {s} for basis {basis}, expected {expected}")
    return True
