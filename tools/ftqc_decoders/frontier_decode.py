"""Bidirectional Frontier inference, retry policy and retained-mass certificates."""
from fractions import Fraction
from .frontier import _bits, _validate, deadline
from .frontier_numeric import endpoint_fraction
from .frontier_search import suffix, sweep
from .frontier_guidance import bp, prior_llr, probability


def partition(columns):
    """Greedy disjoint groups weighted by original shared fault probability."""
    _validate(columns)
    by_row = {}
    for j, (mask, _, _) in enumerate(columns):
        for r in _bits(mask):
            by_row.setdefault(r, []).append(j)
    remaining = set(by_row)
    out = []
    while remaining:
        r = min(remaining)
        block = 0
        touched = set()
        scores = {}
        for _ in range(4):
            remaining.remove(r)
            block |= 1 << r
            scores.pop(r, None)
            for j in by_row[r]:
                if j in touched:
                    continue
                touched.add(j)
                mask, _, p = columns[j]
                for neighbor in _bits(mask):
                    if p and neighbor in remaining:
                        scores[neighbor] = scores.get(neighbor, 0) + p
            if not scores:
                break
            r = min(scores, key=lambda i: (-scores[i], i))
        out.append(block)
    return out


def _guided(columns, syndrome):
    priors = [p for _, _, p in columns]
    if any(p > Fraction(1, 2) for p in priors):
        raise ValueError("complement high priors first")
    n = max([syndrome.bit_length()] + [h.bit_length() for h, _, _ in columns])
    messages, _, _ = bp([tuple(_bits(h)) for h, _, _ in columns], priors,
                        [(syndrome >> r) & 1 for r in range(n)], 24, damping=(17, 20))

    def guide(j, mask):
        p = priors[j]
        other = sum(v for r, v in messages[j].items() if not mask & (1 << r))
        q = probability(prior_llr(p) + round(Fraction(3 * other, 4)))
        return max(p, min(1 - p, q))
    return guide


def _dyadic(x):
    if not x:
        return [0, 0]
    n = x.numerator
    shift = (abs(n) & -abs(n)).bit_length() - 1
    return [n >> shift, shift + 1 - x.denominator.bit_length()]


def _bounds(row, bits):
    if bits is None:
        return endpoint_fraction(row[0].lower), endpoint_fraction(row[0].upper)
    raw = row[-1].raw()
    m, r = [endpoint_fraction(raw[k]) for k in ("midpoint", "radius")]
    return max(0, m - r), m + r


def _merge(maps, bits, offset):
    total = {}
    for rows in maps:
        for label, row in rows.items():
            k = label ^ offset
            total[k] = tuple(map(max, total.get(k, (0, 0)), _bounds(row, bits)))
    ranked = sorted(total, key=lambda l: (-total[l][0], l))
    if not ranked:
        return dict(label=None, settled=False, top=[], margin=None)
    first = ranked[0]
    rival = [max((total[k][i] for k in ranked[1:]), default=0) for i in range(2)]
    margin = (total[first][0] - rival[1], total[first][1] - rival[0])
    return dict(label=first, settled=margin[0] > 0, margin=list(map(_dyadic, margin)),
                top=[dict(label=k, lower=_dyadic(total[k][0]), upper=_dyadic(total[k][1]))
                     for k in ranked[:2]])


def search(columns, syndrome, *, guided=False, blocks=None, offset=0, cap=8192,
           window=13, precision=None, escalate=True):
    """Search a single model. The caller handles fallback to original priors."""
    _validate(columns)
    if type(syndrome) is not int or syndrome < 0 or syndrome.bit_length() > 65536:
        raise ValueError("invalid syndrome")
    if guided and blocks is None:
        blocks = partition(columns)
    guide = _guided(columns, syndrome) if guided else None
    orders = [deadline(columns, reverse) for reverse in (False, True)]
    tables = [suffix(columns, o, blocks if guided else None, guide) for o in orders]
    history = []
    for attempt in range(2):
        while True:
            pair = [sweep(columns, syndrome, order, table, cap=cap, window=window,
                          precision=precision) for order, table in zip(orders, tables)]
            result = _merge([row for row, _ in pair], precision, offset)
            history.append(dict(window=window, cap=cap, precision=precision,
                                directions=[stats for _, stats in pair]))
            if result["label"] is None or result["settled"] or not escalate or precision == 4096:
                break
            precision = 64 if precision is None else min(4096, 2 * precision)
        if result["label"] is not None:
            break
        if any(s["truncated"] for _, s in pair):
            cap = min(2 * cap, 16384)
        window = 22
    result.update(history=history, stage="sweep" if result["label"] is not None else "empty")
    return result
