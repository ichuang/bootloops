"""Pruned reference sweep. The fixed trace selects the same states for all lanes."""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from .frontier import _bits, _schedule, deadline
from .frontier_numeric import Mass, ArbMass, arb_precision, endpoint_fraction

SCALE = 1 << 16


def _ln_bounds(num, den, bits):
    # 1 <= num/den <= 2. Expand 2 atanh(z), z <= 1/3. Each term
    # contributes less than one unit of truncation, the tail less than one.
    a, b = num - den, num + den
    acc, u, v = 0, a, b
    for k in range(bits // 3 + 2):
        acc += (u << (bits + 1)) // (v * (2 * k + 1))
        u *= a * a
        v *= b * b
    return acc, acc + bits // 3 + 3


@lru_cache(maxsize=16)
def _ln2(bits):
    return _ln_bounds(2, 1, bits)


@lru_cache(maxsize=65536)
def log_units(m, e):
    """Round log(m * 2**e) to nearest 2**-16 without exponent-sized shifts."""
    if m <= 0:
        raise ValueError("log needs positive mass")
    s = m.bit_length() - 1
    for bits in (64, 96, 160, 320, 640):
        lo, hi = _ln_bounds(m, 1 << s, bits)
        a, b = (x * (s + e) for x in _ln2(bits))
        low = round(Fraction((lo + min(a, b)) * SCALE, 1 << bits))
        high = round(Fraction((hi + max(a, b)) * SCALE, 1 << bits))
        if low == high:
            return low
    raise ArithmeticError("ambiguous logarithm")


def _nearest(x):
    if not x:
        return 0, 0
    m, e = Mass.from_fraction(x).lower
    d = endpoint_fraction((1, e))
    return round(x / d), e


@dataclass(frozen=True)
class Tables:
    columns: tuple
    order: tuple
    updates: tuple
    guided: bool


def suffix(columns, order, blocks=None, guide=None):
    """Sparse suffix updates. A guide takes (column index, block mask)."""
    _schedule(columns, 0, order)
    union = 0
    for h, _, _ in columns:
        union |= h
    guided = blocks is not None
    if not guided:
        blocks = [1 << r for r in _bits(union)]
    by_row, seen = {}, 0
    for mask in blocks:
        if mask <= 0 or mask.bit_count() > 4 or mask & seen:
            raise ValueError("invalid block")
        seen |= mask
        for r in _bits(mask):
            by_row[r] = mask
    if seen != union:
        raise ValueError("incomplete partition")
    # The dictionary at a block contains only supported parity patterns.
    current = {b: {0: Fraction(1)} for b in blocks}
    updates = []
    for j in reversed(order):
        h, _, p = columns[j]
        changed = {}
        for b in sorted({by_row[r] for r in _bits(h)}):
            mu = h & b
            q = guide(j, b) if guided else p
            if type(q) not in (int, Fraction) or not 0 <= q <= 1:
                raise ValueError("invalid guide")
            table = current[b]
            changed[b] = {v: log_units(*_nearest(x)) for v, x in table.items()}
            new = {}
            for v in set(table) | {v ^ mu for v in table}:
                a = table.get(v, 0) * (1 - q)
                c = table.get(v ^ mu, 0) * q
                if a or c:
                    if guided:
                        a, c = (endpoint_fraction(_nearest(x)) for x in (a, c))
                        new[v] = endpoint_fraction(_nearest(a + c))
                    else:
                        new[v] = a + c
            current[b] = new
        updates.append(changed)
    return Tables(tuple(columns), tuple(order), tuple(reversed(updates)), guided)


def sweep(columns, syndrome, order, tables, *, cap=8192, window=13,
          rational=False, precision=None):
    """Accumulate optional exact and Arb witnesses for the fixed pruning trace."""
    close, impossible = _schedule(columns, syndrome, order)
    if tables.order != tuple(order) or tables.columns != tuple(columns):
        raise ValueError("stale suffix tables")
    if type(cap) is not int or not 1 <= cap <= 16384 or type(window) is not int or window < 0:
        raise ValueError("invalid pruning parameters")
    if precision is not None and (type(precision) is not int or not 64 <= precision <= 4096):
        raise ValueError("invalid precision")
    if precision is not None:
        with arb_precision(precision):
            return _run(columns, syndrome, order, tables, close, impossible,
                        cap, window, rational, True)
    return _run(columns, syndrome, order, tables, close, impossible,
                cap, window, rational, False)


def _run(columns, syndrome, order, tables, close, impossible, cap, window, rational, ball):
    def lanes(x):
        values = [Mass.from_fraction(x)]
        if rational:
            values.append(Fraction(x))
        if ball:
            values.append(ArbMass.from_fraction(x))
        return tuple(values)

    states = {} if impossible else {(syndrome, 0): lanes(1)}
    stats = dict(transitions=0, peak=0, total=0, columns=0, truncated=False)
    active = {}
    for j, update in zip(order, tables.updates):
        if not states:
            break
        h, l, p = columns[j]
        for b, table in update.items():
            if table == {0: 0}:
                active.pop(b, None)
            else:
                active[b] = table
        weights = [lanes(1 - p), lanes(p)]
        children = {}
        stats["transitions"] += 2 * len(states)
        for (r, label), mass in sorted(states.items()):
            for bit, key in enumerate(((r, label), (r ^ h, label ^ l))):
                if key[0] & close[j] or not weights[bit][0].lower[0]:
                    continue
                child = tuple(x * y for x, y in zip(mass, weights[bit]))
                if key in children:
                    child = tuple(x + y for x, y in zip(children[key], child))
                children[key] = child
        ranked = []
        for key, values in children.items():
            try:
                estimate = sum(tab[key[0] & mask] for mask, tab in active.items())
            except KeyError:
                continue
            if not tables.guided:
                estimate = round(Fraction(4 * estimate, 5))
            ranked.append((-(log_units(*values[0].lower) + estimate), key))
        ranked.sort()
        cutoff = ranked[0][0] + window * SCALE if ranked else 0
        if len(ranked) > cap and ranked[cap][0] <= cutoff:
            stats["truncated"] = True
        states = {key: children[key] for score, key in ranked[:cap] if score <= cutoff}
        stats["peak"] = max(stats["peak"], len(states))
        stats["total"] += len(states)
        stats["columns"] += 1
    return {l: value for (_, l), value in states.items()}, stats
