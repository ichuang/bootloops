"""Integer-only Frontier reference for independent binary DEM mechanisms.

A key stores the full residual (including the common unopened bits) and
observable parity. Returned values are joint, unnormalized masses.
"""
from fractions import Fraction

MAX_STATES = 1 << 20


def _bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def _mask(value, limit):
    if type(value) is not int or value < 0 or value.bit_length() > limit:
        raise ValueError("invalid or oversized bit mask")


def _validate(columns):
    if len(columns) > 1 << 20:
        raise ValueError("too many mechanisms")
    weight = 0
    for h, label, p in columns:
        _mask(h, 65536)
        _mask(label, 64)
        weight += h.bit_count()
        if weight > 1 << 24:
            raise ValueError("too many incidences")
        if type(p) not in (Fraction, int) or not 0 <= p <= 1:
            raise ValueError("expected an exact probability")
        if p.denominator.bit_length() > 4096:
            raise ValueError("oversized rational")


def deadline(columns, reverse=False):
    """Recompute both first and last touches in the requested coordinates."""
    _validate(columns)
    n = len(columns)
    positions = range(n - 1, -1, -1) if reverse else range(n)
    first, last = {}, {}
    for pos, j in enumerate(positions):
        for row in _bits(columns[j][0]):
            first.setdefault(row, pos)
            last[row] = pos

    def key(j):
        rows = tuple(_bits(columns[j][0]))
        pos = n - 1 - j if reverse else j
        if not rows:
            return n, n, n, pos, j
        ends = [last[r] for r in rows]
        return min(ends), max(ends), min(first[r] for r in rows), pos, j

    return sorted(range(n), key=key)


def _schedule(columns, syndrome, order):
    _validate(columns)
    _mask(syndrome, 65536)
    if (len(order) != len(columns) or any(type(j) is not int for j in order)
            or sorted(order) != list(range(len(columns)))):
        raise ValueError("order must permute all columns")
    seen = 0
    close = {}
    for j in reversed(order):
        h = columns[j][0]
        close[j] = h & ~seen
        seen |= h
    return close, syndrome & ~seen


def exact(columns, syndrome, order=None):
    """Return nonzero class masses, or an empty mapping for impossible input."""
    if order is None:
        order = deadline(columns)
    close, impossible = _schedule(columns, syndrome, order)
    if impossible:
        return {}
    states = {(syndrome, 0): Fraction(1)}
    for j in order:
        h, lmask, p = columns[j]
        children = {}
        for (r, label), mass in sorted(states.items()):
            for key, weight in (((r, label), 1 - p), ((r ^ h, label ^ lmask), p)):
                if not weight or key[0] & close[j]:
                    continue
                children[key] = children.get(key, 0) + mass * weight
                if len(children) > MAX_STATES:
                    raise OverflowError("exact frontier state budget exhausted")
        states = children
        if not states:
            break
    return {label: mass for (_, label), mass in states.items()}
