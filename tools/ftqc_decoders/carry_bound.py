"""All-orders support bound for joint minimum-weight CSS decoding of punctured RM blocks."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, prod

from .decimal_bounds import parse_exact_probability


def _gaussian(m, k):
    return prod((1 << m) - (1 << i) for i in range(k)) // prod(
        (1 << k) - (1 << i) for i in range(k)
    )


def _low_order_spectrum(m, degree):
    """Full, unpunctured affine or quadratic RM weight distribution."""
    size = 1 << m
    if degree == 0:
        return {0: 1, size: 1}
    if degree == 1:
        return {0: 1, size // 2: 2 * (size - 1), size: 1}
    counts = Counter()
    for h in range(m // 2 + 1):
        rank = 2 * h
        general_linear = prod((1 << rank) - (1 << i) for i in range(rank))
        symplectic = (1 << (h * h)) * prod((1 << (2 * i)) - 1 for i in range(1, h + 1))
        forms = _gaussian(m, rank) * general_linear // symplectic
        amplitude = 1 << (m - h)
        nonzero = 1 << rank
        counts[(size - amplitude) // 2] += forms * nonzero
        counts[(size + amplitude) // 2] += forms * nonzero
        counts[size // 2] += 2 * forms * (size - nonzero)
    return counts


def _quotient(numerator, denominator):
    quotient, remainder = divmod(numerator, denominator)
    if remainder or quotient < 0:
        raise ArithmeticError('invalid weight multiplicity')
    return quotient


@lru_cache(maxsize=128)
def _logical_spectrum_prefix(m, degree, max_full_weight):
    """Return punctured (weight, count) pairs and certified full-weight cutoff."""
    size = 1 << m
    dual_degree = m - degree - 1
    if degree <= 2:
        counts = _low_order_spectrum(m, degree)
    elif dual_degree <= 2:
        dual = _low_order_spectrum(m, dual_degree)
        dual_size = sum(dual.values())
        numerators = [0] * (max_full_weight + 1)
        for x, count in dual.items():
            previous, current = 0, 1
            for w in range(max_full_weight + 1):
                numerators[w] += count * current
                previous, current = current, ((size - 2 * x) * current - (size - w + 1) * previous) // (w + 1)
        counts = {w: _quotient(v, dual_size) for w, v in enumerate(numerators)}
    else:
        # RM minimum words are cosets of (m-degree)-dimensional subspaces.
        dimension = m - degree
        min_weight = 1 << dimension
        return ((min_weight - 1, _gaussian(m, dimension)),), min_weight
    result = tuple(sorted((w - 1, _quotient(w * count, size)) for w, count in counts.items()
                          if 0 < w <= max_full_weight and count))
    return result, max_full_weight


def _hits_at_weight(n, marked, witnesses):
    """Upper count of harmful marked-sets of given size by intersections with logical words."""
    total = comb(n, marked)
    bad = 0
    for weight, count in witnesses:
        half = (weight + 1) // 2
        if half > marked:
            break
        first = max(half, marked - (n - weight))
        bad += count * sum(comb(weight, j) * comb(n - weight, marked - j)
                           for j in range(first, min(weight, marked) + 1))
        if bad >= total:
            return total
    return bad


def carry_bound(m, degrees, cell_probability, *, independent=False, max_shell=16):
    """Upper probability of *any* bad output. Degrees share m and evaluation coordinates.

    By default marks obey Pr[T subset marks] <= q**len(T). Set independent=True
    only for independent marks or iid Bernoulli(q) domination of the marked set.
    The decoder uses perfect, unflagged, minimum-weight CSS recovery at the boundary.
    """
    if type(m) is not int or m < 1:
        raise ValueError('m must be a positive integer')
    degrees = tuple(degrees)
    if not degrees or any(type(r) is not int or not 0 <= r < m for r in degrees):
        raise ValueError('supply one integer 0 <= r < m for each output block')
    degree = max(max(degrees), m - min(degrees) - 1)
    return carry_sector_bound(m, degree, cell_probability, independent=independent, max_shell=max_shell)


def carry_sector_bound(m, degree, cell_probability, *, independent=False, max_shell=16):
    """Bound one sector whose nontrivial logicals have polynomial degree <= degree."""
    q = parse_exact_probability(cell_probability)
    _check_degree(m, degree)
    if type(max_shell) is not int or max_shell < 0 or type(independent) is not bool:
        raise ValueError('max_shell must be a nonnegative integer and independent a bool')
    if q in (0, 1):
        return q
    size = 1 << m
    n = size - 1
    first = 1 << (m - degree - 1)
    # Shells below first are good, even when no spectrum is requested.
    cutoff = min(max_shell, n)
    if cutoff >= first:
        witnesses, through = _logical_spectrum_prefix(m, degree, min(2 * cutoff, size))
        if through < size:
            cutoff = min(cutoff, through // 2)
    else:
        witnesses = ()
        cutoff = first - 1
    if independent:
        # Compute in a common denominator. Shell counts were derived from mark
        # supports alone, so arbitrary labels correlated across cells are allowed.
        a, b = q.numerator, q.denominator
        denominator = b ** n
        good_mass = sum(comb(n, w) * a ** w * (b - a) ** (n - w) for w in range(first))
        for w in range(first, cutoff + 1):
            safe = comb(n, w) - _hits_at_weight(n, w, witnesses)
            good_mass += safe * a ** w * (b - a) ** (n - w)
        return Fraction(denominator - good_mass, denominator)
    # For any cutoff s, cover small logical witnesses and the event of at
    # least s+1 marks. Optimize over s, including the pure distance bound.
    best = min(Fraction(1), comb(n, first) * q ** first)
    partial = Fraction(0)
    for w in range(first, cutoff + 1):
        for weight, count in witnesses:
            if (weight + 1) // 2 == w:
                partial += count * comb(weight, w) * q ** w
        tail = comb(n, w + 1) * q ** (w + 1) if w < n else Fraction(0)
        best = min(best, partial + tail)
    return best


def _check_degree(m, degree):
    if type(m) is not int or type(degree) is not int or not 0 <= degree < m:
        raise ValueError('require integer m and logical representative degree 0 <= degree < m')


@lru_cache(maxsize=32)
def _syndrome_columns(m, degree):
    _check_degree(m, degree)
    size = 1 << m
    dual = m - 1 - degree
    monomials = [a for a in range(1, size) if a.bit_count() <= dual]
    return tuple(sum(1 << i for i, a in enumerate(monomials) if (x & a) == a)
                 for x in range(1, size))


def rm_sector_syndrome(m, degree, error):
    """Syndrome of one sector; integer error bit x-1 denotes coordinate x."""
    cols = _syndrome_columns(m, degree)
    if type(error) is not int or error < 0 or error.bit_length() > len(cols):
        raise ValueError('error must be an in-range nonnegative integer mask')
    syndrome = 0
    while error:
        site = error & -error
        syndrome ^= cols[site.bit_length() - 1]
        error ^= site
    return syndrome


def rm_sector_correction(m, degree, syndrome):
    """Finite exact MW recovery. Ties use lexicographic order on site tuples."""
    cols = _syndrome_columns(m, degree)
    checks = sum(comb(m, i) for i in range(1, m - degree))
    if type(syndrome) is not int or syndrome < 0 or syndrome.bit_length() > checks:
        raise ValueError('syndrome must fit the independent check rows')
    if not syndrome:
        return 0
    for weight in range(1, len(cols) + 1):
        for support in combinations(range(len(cols)), weight):
            actual = 0
            for i in support:
                actual ^= cols[i]
            if actual == syndrome:
                return sum(1 << i for i in support)
    raise ArithmeticError('check rows did not span the expected syndrome space')
