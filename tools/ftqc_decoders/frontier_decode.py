"""Bidirectional Frontier inference, retry policy and retained-mass certificates."""
from fractions import Fraction
from functools import partial, lru_cache
from .frontier_native import native, native_bp, guide_tables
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


def _guided(columns, syndrome, engine):
    priors = [p for _, _, p in columns]
    if any(p > Fraction(1, 2) for p in priors):
        raise ValueError("complement high priors first")
    n = max([syndrome.bit_length()] + [h.bit_length() for h, _, _ in columns])
    messages, _, _ = engine([tuple(_bits(h)) for h, _, _ in columns], priors,
                        [(syndrome >> r) & 1 for r in range(n)], 24, damping=(17, 20))

    @lru_cache(maxsize=None)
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


def _overlap(pair):
    checked = 0
    for rows, _ in pair:
        for row in rows.values():
            lo, hi = _bounds(row, None)
            left, right = _bounds(row, 64)
            if hi < left or right < lo:
                raise ArithmeticError("fixed and Arb retained masses are disjoint")
            checked += 1
    return checked


def search(columns, syndrome, *, guided=False, blocks=None, offset=0, cap=8192,
           window=13, precision=None, escalate=True, engine=bp, runner=sweep, attempts=2, static_cache=None, audit=False, retain=False):
    """Search a single model. The caller handles fallback to original priors."""
    _validate(columns)
    if type(syndrome) is not int or syndrome < 0 or syndrome.bit_length() > 65536:
        raise ValueError("invalid syndrome")
    if guided and blocks is None:
        blocks = partition(columns)
    guide = _guided(columns, syndrome, engine) if guided else None
    orders = [deadline(columns, reverse) for reverse in (False, True)]
    if guided and isinstance(runner, partial) and runner.func is native:
        tables = [guide_tables(columns, o, blocks, guide) for o in orders]
    elif not guided and static_cache is not None:
        key = tuple(columns)
        if key not in static_cache:
            static_cache[key] = [suffix(columns, o) for o in orders]
        tables = static_cache[key]
    else:
        tables = [suffix(columns, o, blocks if guided else None, guide) for o in orders]
    history = []
    for attempt in range(attempts):
        while True:
            pair = [runner(columns, syndrome, order, table, cap=cap, window=window,
                          precision=(precision or 64) if audit else precision) for order, table in zip(orders, tables)]
            result = _merge([row for row, _ in pair], precision, offset)
            history.append(dict(window=window, cap=cap, precision=precision,
                                directions=[stats for _, stats in pair]))
            if audit:
                history[-1]["overlap_checks"] = _overlap(pair)
            if retain:
                result["retained"] = sorted({k ^ offset for rows, _ in pair for k in rows})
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


def _local_model(sector, priors):
    return [(sum(1 << d for d in rows), label, p)
            for rows, label, p in zip(sector["columns"], sector["labels"], priors)]


def _project(syndrome, indices):
    return sum(((syndrome >> d) & 1) << i for i, d in enumerate(indices))


def _complement(columns, syndrome):
    result, offset = [], 0
    for h, l, p in columns:
        if p > Fraction(1, 2):
            p = 1 - p
            syndrome ^= h
            offset ^= l
        result.append((h, l, p))
    return result, syndrome, offset


class Decoder:
    """Reuse a DEM and its partitions across independent shot calls."""

    def __init__(self, columns, detector_count, observable_count, *, binary=None, bp_binary=None, transfer_binary=None):
        self.columns = tuple(columns)
        _validate(self.columns)
        if (type(detector_count) is not int or not 0 <= detector_count <= 65536
                or type(observable_count) is not int or not 0 <= observable_count <= 64
                or any(h.bit_length() > detector_count or l.bit_length() > observable_count
                       for h, l, _ in self.columns)):
            raise ValueError("invalid model dimensions")
        self.m, self.k = detector_count, observable_count
        self.runner = partial(native, binary) if binary else sweep
        self.engine = partial(native_bp, bp_binary) if bp_binary else bp
        from .frontier_native import native_transfer
        from .frontier_sectors import regroup
        self.exchange = partial(native_transfer, transfer_binary) if transfer_binary else regroup
        self.models = None
        self.static_cache = {}

    def _prepare(self):
        from .frontier_sectors import split_linked, _aggregate
        self.linked = (split_linked(self.columns, self.m, self.k)
                       if self.m and self.k and all(0 < p < 1 for _, _, p in self.columns) else None)
        if self.linked is None:
            self.models = [(None, self.columns, tuple(range(self.m)), partition(self.columns))]
            return
        models = []
        for i, part in enumerate(self.linked["sectors"]):
            if not any(part["labels"]):
                continue
            cols = _local_model(part, _aggregate(part, self.linked["priors"]))
            models.append((i, cols, part["det_indices"], partition(cols)))
        if not models:
            raise ValueError("verified split has no observable sector")
        self.models = models

    def decode(self, syndrome, arm="fr_plain", precision=None, *, audit=False, retain=False):
        from .frontier import exact
        from .frontier_sectors import stage1, stage2
        if type(syndrome) is not int or syndrome < 0 or syndrome.bit_length() > self.m:
            raise ValueError("invalid syndrome")
        if arm == "fr_exact":
            masses = exact(self.columns, syndrome)
            ranked = sorted(masses, key=lambda k: (-masses[k], k))
            return dict(arm=arm, stage="exact", label=ranked[0] if ranked else None,
                        totals={str(k): str(masses[k]) for k in ranked})
        if arm not in ("fr_plain", "fr_guided_single", "fr_guided"):
            raise ValueError("unknown Frontier arm")
        if self.models is None:
            self._prepare()
        if arm == "fr_guided" and self.linked is None:
            raise ValueError("full guidance needs a verified two-sector split")
        results = []
        for i, original, indices, blocks in self.models:
            options = dict(guided=arm != "fr_plain", blocks=blocks, runner=self.runner,
                           engine=self.engine, precision=precision, static_cache=self.static_cache, audit=audit, retain=retain)
            if arm == "fr_guided":
                gate = stage1(self.linked, syndrome, target=i, engine=self.engine, exchange=self.exchange)
                if gate["accepted"]:
                    results.append(dict(stage="bp", model="conditioned", label=gate["label"],
                                        settled=None, top=[], margin=None, history=[]))
                    continue
                updated = stage2(self.linked, syndrome, target=i, engine=self.engine, exchange=self.exchange)
                cols = _local_model(updated, updated["priors"])
                result = search(cols, _project(updated["syndrome"], indices),
                                offset=updated["label_offset"], **options)
                result["model"] = "conditioned"
                if result["label"] is not None:
                    results.append(result)
                    continue
                prior_history = result["history"]
                options.update(window=22, cap=prior_history[-1]["cap"], attempts=1)
            else:
                prior_history = []
            cols, s, offset = _complement(original, _project(syndrome, indices))
            result = search(cols, s, offset=offset, **options)
            result["history"] = prior_history + result["history"]
            result["model"] = "original"
            results.append(result)
        if len(results) == 1:
            return dict(arm=arm, **results[0])
        label = 0
        for result in results:
            if result["label"] is None:
                label = None
                break
            label ^= result["label"]
        return dict(arm=arm, stage="sectors", label=label, sectors=results)
