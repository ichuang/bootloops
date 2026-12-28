"""Deterministic fixed-point BP and parity conditioning reference for GFI.

LLRs are signed integers in units of 2**-16. Probabilities are Fractions.
Columns are iterables of check indices; groups are mechanism-index iterables.
This is a small, clean-room reference, not a production decoder.
"""
from decimal import Decimal, localcontext, ROUND_HALF_EVEN
from fractions import Fraction
from functools import lru_cache

SCALE = 1 << 16
LIMIT = 32 * SCALE
PROB_SCALE = 1 << 48


def _prob(p):
    if not isinstance(p, (int, Fraction)) or isinstance(p, bool):
        raise TypeError('probabilities must be exact integers or Fractions')
    p = Fraction(p)
    if not 0 <= p <= 1:
        raise ValueError('probability outside [0, 1]')
    return p


def _round_fraction(x):
    q, r = divmod(x.numerator, x.denominator)
    return q + (2*r > x.denominator or (2*r == x.denominator and q % 2 == 1))


def _round_decimal(x):
    return int(x.to_integral_value(rounding=ROUND_HALF_EVEN))


def _clip(x):
    return max(-LIMIT, min(LIMIT, x))


@lru_cache(maxsize=65536, typed=True)
def prior_llr(p):
    p = _prob(p)
    if p == 0:
        return LIMIT
    if p == 1:
        return -LIMIT
    with localcontext() as ctx:
        ctx.prec = 100
        odds = Decimal(p.denominator - p.numerator) / Decimal(p.numerator)
        return _clip(_round_decimal(odds.ln() * SCALE))


@lru_cache(maxsize=65536, typed=True)
def probability(llr):
    """Inverse logistic, quantized to 2**-48 (including saturated LLRs)."""
    with localcontext() as ctx:
        ctx.prec = 100
        x = Decimal(_clip(llr)) / SCALE
        v = Decimal(1) / (Decimal(1) + x.exp())
        return Fraction(_round_decimal(v * PROB_SCALE), PROB_SCALE)


def _sp_magnitude(values):
    if not values:
        return LIMIT
    if any(v == 0 for v in values):
        return 0
    with localcontext() as ctx:
        ctx.prec = 100
        product = Decimal(1)
        for v in values:
            e = (Decimal(abs(v)) / SCALE).exp()
            product *= (e - 1) / (e + 1)
        if product == 1:
            return LIMIT
        result = ((1 + product) / (1 - product)).ln() * SCALE
        return _clip(_round_decimal(result))


def bp(columns, priors, syndrome, iterations, *, algorithm='sp', damping=(1, 1)):
    """Flooding BP; return (check messages, posterior LLRs, decisions).

    syndrome is a sequence of bits. Messages are a tuple of dicts, one per
    column, mapping incident check index to its final check-to-variable LLR.
    damping is the exact fraction of the new check message to retain.
    """
    priors = tuple(map(_prob, priors))
    columns = tuple(tuple(c) for c in columns)
    syndrome = tuple(syndrome)
    if len(columns) != len(priors) or any(b not in (0, 1) for b in syndrome):
        raise ValueError('invalid dimensions or syndrome')
    if not isinstance(iterations, int) or iterations < 0 or algorithm not in ('sp', 'min_sum'):
        raise ValueError('invalid BP settings')
    alpha = Fraction(*damping)
    if not 0 <= alpha <= 1:
        raise ValueError('invalid damping')
    rows = [[] for _ in syndrome]
    for j, col in enumerate(columns):
        if len(set(col)) != len(col):
            raise ValueError('duplicate check in column')
        for row in col:
            if not isinstance(row, int) or not 0 <= row < len(rows):
                raise ValueError('invalid check index')
            rows[row].append(j)
    base = tuple(map(prior_llr, priors))
    messages = [{r: 0 for r in col} for col in columns]
    for _ in range(iterations):
        variable = [{r: _clip(base[j] + sum(v for k, v in messages[j].items() if k != r))
                     for r in col} for j, col in enumerate(columns)]
        new = [dict() for _ in columns]
        for r, neighbors in enumerate(rows):
            for j in neighbors:
                others = [variable[k][r] for k in neighbors if k != j]
                sign = -1 if (syndrome[r] + sum(v < 0 for v in others)) % 2 else 1
                if algorithm == 'sp':
                    magnitude = _sp_magnitude(others)
                else:
                    magnitude = LIMIT if not others else _round_fraction(Fraction(3 * min(map(abs, others)), 4))
                raw = _clip(sign * magnitude)
                new[j][r] = _clip(_round_fraction(alpha * raw + (1-alpha) * messages[j][r]))
        messages = new
    posterior = tuple(_clip(base[j] + sum(messages[j].values())) for j in range(len(columns)))
    return tuple(messages), posterior, tuple(int(x < 0) for x in posterior)


def guide_probabilities(priors, messages, blocks):
    """Return per-block probabilities, excluding each block's check messages."""
    priors = tuple(map(_prob, priors))
    if len(priors) != len(messages) or any(p > Fraction(1, 2) for p in priors):
        raise ValueError('guide requires one complemented prior per column')
    result = []
    for block in blocks:
        excluded = set(block)
        values = []
        for p, msg in zip(priors, messages):
            extrinsic = _round_fraction(Fraction(3 * sum(v for r, v in msg.items() if r not in excluded), 4))
            q = probability(_clip(prior_llr(p) + extrinsic))
            values.append(max(p, min(1-p, q)))
        result.append(tuple(values))
    return tuple(result)


def odd_parity(priors):
    product = Fraction(1)
    for p in priors:
        product *= 1 - 2 * _prob(p)
    return (1 - product) / 2


def transfer_priors(priors, groups, posteriors, *, quantize=True):
    """Apply S1 helper beliefs to disjoint groups of mechanism indices.

    None posterior means absent projection; ungrouped indices retain their prior.
    Set quantize=False when parity regrouping precedes rounding.
    """
    priors = tuple(map(_prob, priors))
    groups, posteriors = tuple(groups), tuple(posteriors)
    if len(groups) != len(posteriors):
        raise ValueError('one posterior per group required')
    out = list(priors)
    seen = set()
    for group, posterior in zip(groups, posteriors):
        group = tuple(group)
        if any(not isinstance(i, int) or not 0 <= i < len(priors) or i in seen for i in group) or len(set(group)) != len(group):
            raise ValueError('invalid or repeated mechanism index')
        seen.update(group)
        if posterior is None:
            continue
        q = _prob(posterior)
        factors = tuple(1 - 2 * priors[i] for i in group)
        product = Fraction(1)
        zero_count = 0
        for factor in factors:
            if factor == 0:
                zero_count += 1
            else:
                product *= factor
        p_odd = (1 - (product if zero_count == 0 else Fraction(0))) / 2
        if p_odd in (0, 1):
            continue
        for i, factor in zip(group, factors):
            if zero_count == 0:
                other_product = product / factor
            elif zero_count == 1 and factor == 0:
                other_product = product
            else:
                other_product = Fraction(0)
            other = (1 - other_product) / 2
            out[i] = priors[i] * (q * (1-other) / p_odd + (1-q) * other / (1-p_odd))
    if not quantize:
        return tuple(out)
    return tuple(Fraction(_round_fraction(p * PROB_SCALE), PROB_SCALE) for p in out)
