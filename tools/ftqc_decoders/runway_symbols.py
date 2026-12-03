"""Read-two symbol fault bound after integrating private locations on cyclic meshes."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb, prod, isqrt

from ftqc_codes.gf2 import dot, rank, Echelon, nullspace
from ftqc_codes.polynomial_digit import polynomial_digit
from ftqc_compose.tails import binomial_tail, up
from ftqc_decoders.polynomial_symbols import symbol_profile
from ftqc_gadgets.cyclic_mesh import mesh_layout, mesh_route, verify_mesh


def profile(bits, name):
    if name == "parity":
        return symbol_profile(bits, name)
    if name != "affine16" or not 1 <= bits <= 6:
        raise ValueError("affine16 encodes at most six bits")
    # The sixteen distinct columns are (1,i_0,i_1,i_2,i_3).
    n = 16
    checks = [(1 << n) - 1] + [
        sum(((i >> j) & 1) << i for i in range(n)) for j in range(4)]
    if rank(checks) != 5 or any(dot(x, z) for x in checks for z in checks):
        raise ArithmeticError("invalid affine CSS checks")
    space = Echelon(checks)
    basis = []
    for word in nullspace(checks, n):
        if word not in space:
            space.add(word)
            basis.append(word)
    return dict(name=name, n=n, k=len(basis), basis=basis, data_bits=bits,
                checks=checks, flag_at_marks=2)


def recover(block, sx, sz):
    """Unique singleton Pauli correction for affine16; parity flags all syndromes."""
    if sx == sz == 0:
        return (0, 0)
    if block["name"] == "affine16":
        for i in range(block["n"]):
            col = sum(((row >> i) & 1) << j for j, row in enumerate(block["checks"]))
            if (sx, sz) in ((col, 0), (0, col), (col, col)):
                return ((1 << i) if sx else 0, (1 << i) if sz else 0)
    return None


def shared_ticks(modulus, route):
    """Number of CX locations on each real line also incident to a real companion."""
    mesh = mesh_layout(modulus)
    real = set(mesh["placement"])
    source = list(range(mesh["physical_sites"]))
    counts = Counter()
    for pairs in route:
        for a, b in pairs:
            i, j = source[a], source[b]
            if i in real and j in real:
                counts[i] += 3
                counts[j] += 3
            source[a], source[b] = j, i
    return [counts[i] for i in mesh["placement"]]


@lru_cache(maxsize=256)
def route_envelope(modulus):
    """Uniform sorted shared-location counts, checking the compiled permutation for every shift."""
    worst = [0] * modulus
    for shift in range(modulus):
        route = mesh_route(modulus, shift)
        verify_mesh(modulus, shift, route)
        ordered = sorted(shared_ticks(modulus, route))
        worst = list(map(max, worst, ordered))
    return tuple(sorted(Counter(worst).items()))


@lru_cache(maxsize=4096)
def conditional_coefficients(n, threshold, p, depth, shared, *, digits=28):
    """Coefficients of E[(E[y^J | shared indicators])^2], with upward bounded tails."""
    if not 0 <= shared <= depth or not 0 <= p <= 1 or not 1 <= threshold < n:
        raise ValueError("invalid line exposures or charge thresholds")
    # Coupling permits larger homogeneous Bernoulli rates. Rounding both
    # probabilities up independently preserves domination coordinate by coordinate.
    qs = up(1 - (1-p)**shared, digits+4)
    qu = up(1 - (1-p)**(depth-shared), digits+4)
    rows = []
    for k in range(threshold+1):
        weight = comb(n, k) * qs**k * (1-qs)**(n-k)
        erased = binomial_tail(n-k, threshold-k-1, qu)
        hidden = binomial_tail(n-k, threshold-k, qu)
        rows.append((weight, 1-erased, erased-hidden, hidden))
    rows.append((binomial_tail(n, threshold, qs), 0, 0, 1))
    return tuple(rows)


def digit_bound(modulus, depth, p, block, envelope, *, digits=28):
    distance = polynomial_digit(modulus)["distance"]
    if sum(count for _, count in envelope) != modulus:
        raise ValueError("shared-tick histogram misses symbols")
    terms = [(count, conditional_coefficients(block["n"], block["flag_at_marks"],
                                              p, depth, shared, digits=digits))
             for shared, count in envelope]
    best, tilt = Fraction(1), Fraction(1)
    # The bound is rational for every witness. The finite grid only chooses a witness.
    for numerator in range(9, 97):
        y = Fraction(numerator, 8)
        moments = [up(sum(w * (a+b*y+c*y*y)**2 for w, a, b, c in coeff), digits)**count
                   for count, coeff in terms]
        square = prod(moments) / y**(2*distance)
        scale = 10**(digits+8)
        root = isqrt(square.numerator*scale*scale // square.denominator)
        upper = Fraction(root + (root*root*square.denominator < square.numerator*scale*scale), scale)
        if upper < best:
            best, tilt = upper, y
    return dict(upper=str(best if p else 0), tilt=str(tilt), distance=distance,
                shared_tick_histogram=[list(pair) for pair in envelope])
