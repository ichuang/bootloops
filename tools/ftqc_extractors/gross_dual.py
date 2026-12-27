"""Ideal simultaneous translated Z and reflected X gross-check extraction.

Wire layout: 144 memory wires, 18 Z-port auxiliary wires, 18 X-port
auxiliary wires, 85 X meters, and 85 Z meters. Offsets are (x, y) in
Z_12 x Z_6. Each returned round has explicit meter preparation/readout and
explicit idles on every waiting wire by default. Auxiliary state preparation and split readout
are the caller's responsibility.
"""

from functools import reduce
from operator import xor

from .algebra import bits, echelon, kernel, parity
from .gross import cell, gross_z, shifted_z
from .gross_cycle import cycle as native_cycle, X0, Z0, PORT

DATA, X, Z, WIDTH = 180, 180, 265, 350


def _offset(value):
    if (not isinstance(value, (tuple, list)) or len(value) != 2
            or any(type(v) is not int for v in value)
            or not (0 <= value[0] < 12 and 0 <= value[1] < 6)):
        raise ValueError("offset must contain integers in [0,12) and [0,6)")
    return tuple(value)


def _place(q, offset, dual):
    half, q = divmod(q, 72)
    a, b = divmod(q, 6)
    i, j = offset
    return ((1 - half) * 72 + cell(-a - i, -b - j) if dual
            else half * 72 + cell(a + i, b + j))


def _validate(layers, rows):
    for layer in layers:
        used = [q for op in layer for q in op[1:]]
        if len(used) != len(set(used)) or any(q < 0 or q >= WIDTH for q in used):
            raise ValueError("wire collision or out-of-range wire")
    if any(parity(a, b) for a in rows[0] for b in rows[1]):
        raise ValueError("merged checks do not commute")
    if DATA - len(echelon(rows[0])) - len(echelon(rows[1])) != 10:
        raise ValueError("unexpected merged code dimension")
    cnots = [(op[1], op[2]) for layer in reversed(layers)
             for op in layer if op[0] == "CX"]
    for d, checks in enumerate(rows):
        start = (X, Z)[d]
        tests = [1 << (start + k) for k in range(len(checks))]
        tests += list(kernel(rows[1 - d], DATA))
        masks = [sum(((r >> q) & 1) << k for k, r in enumerate(tests))
                 for q in range(WIDTH)]
        for c, t in cnots:
            if d:
                c, t = t, c
            masks[t] ^= masks[c]
        for q in range(WIDTH):
            if start <= q < start + len(checks):
                continue
            expected = sum(((r >> q) & 1) << k
                           for k, r in enumerate(checks + tests[len(checks):]))
            if masks[q] != expected:
                raise ValueError("incorrect check or disturbed commuting Pauli")


def cycle(z_offset, x_offset, rounds=1, *, include_idles=True):
    """Return gate layers for simultaneous ideal extraction, repeated rounds times.

    Raises ValueError for malformed offsets, intersecting port supports, or an
    invalid merged schedule. A round prepares and measures all syndrome meters;
    the 36 port auxiliaries persist across rounds.
    """
    z_offset, x_offset = _offset(z_offset), _offset(x_offset)
    if type(rounds) is not int or rounds < 1:
        raise ValueError("rounds must be a positive integer")
    memory, (_, hx, _), ports, labels = gross_z()
    native = native_cycle()
    offsets = (z_offset, x_offset)

    def wire(q, dual):
        if q < 144:
            return _place(q, offsets[dual], dual)
        if q < X0:
            return q + 18 * dual
        if q < X0 + 72:
            return (Z if dual else X) + _place(q - X0, offsets[dual], dual) % 72
        if q == X0 + 72:
            return (Z if dual else X) + 72
        if q < PORT:
            return (X if dual else Z) + _place(q - Z0, offsets[dual], dual) % 72
        return (X if dual else Z) + 73 + q - PORT

    targets = [sum(1 << wire(q, d) for q in bits(shifted_z())) for d in (0, 1)]
    if targets[0] & targets[1]:
        raise ValueError("port supports overlap")
    rows = [list(memory.hx) + [0] * 13, list(memory.hz) + [0] * 13]
    for d in (0, 1):
        def mapped(v):
            return sum(1 << wire(q, d) for q in bits(v))
        for q, v in enumerate(hx):
            rows[d][wire(X0 + q, d) - (Z if d else X)] = mapped(v)
        for q, v in enumerate(ports):
            rows[1 - d][73 + q] = mapped(v)
        if reduce(xor, rows[1 - d][73:], 0) != targets[d]:
            raise ValueError("incorrect port support")

    layers = [[] for _ in native]
    for tick, layer in enumerate(native):
        for op in layer:
            if op[0] != "CX":
                continue
            c, t = op[1:]
            if tick >= 6 and 144 <= t < X0:
                continue
            if tick >= 6:
                layers[tick].append(("CX", c - X0 + X if c >= X0 else c,
                                     t - Z0 + Z if t >= Z0 else t))
            else:
                layers[tick].append(("CX", wire(c, 0), wire(t, 0)))
                layers[tick].append(("CX", wire(t, 1), wire(c, 1)))
    for k, lab in enumerate(labels):
        layers[6].append(("CX", wire(X0 + lab, 0), 144 + k))
        layers[5].append(("CX", 162 + k, wire(X0 + lab, 1)))
    layers[0] = [("RX" if q < Z else "R", q) for q in range(X, WIDTH)]
    layers[-1] = [("MX" if q < Z else "M", q) for q in range(X, WIDTH)]
    if include_idles:
        for layer in layers:
            used = {q for op in layer for q in op[1:]}
            layer.extend(("I", q) for q in range(WIDTH) if q not in used)
    _validate(layers, rows)
    return [list(layer) for _ in range(rounds) for layer in layers]
