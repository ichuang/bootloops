"""High-rate primitive BCH CSS memory for ideally encoded ports receiving only idles."""

from collections import namedtuple
from fractions import Fraction
from functools import lru_cache
from math import isqrt

from ftqc_compose.stochastic import probability
from ftqc_compose.tails import sci
from . import bch


LENGTHS = (127, 255, 511, 1023, 2047)
Block = namedtuple("Block", "n k t")


def _cosets(n, t):
    assigned = set()
    cosets = []
    for root in range(1, 2 * t + 1):
        if root in assigned:
            continue
        orbit = []
        j = root
        while j not in assigned:
            assigned.add(j)
            orbit.append(j)
            j = (2 * j) % n
        cosets.append(tuple(orbit))
    return tuple(cosets)


@lru_cache(None)
def _catalogue():
    blocks = []
    for n in LENGTHS:
        for t in range(1, n // 2 + 1):
            zeros = {j for orbit in _cosets(n, t) for j in orbit}
            if any((-j) % n in zeros for j in zeros):
                break
            blocks.append(Block(n, n - 2 * len(zeros), t))
    return tuple(blocks)


def _divide_exact(a, b):
    quotient = 0
    while a and a.bit_length() >= b.bit_length():
        shift = a.bit_length() - b.bit_length()
        a ^= b << shift
        quotient ^= 1 << shift
    if a:
        raise ValueError("BCH polynomial division has a remainder")
    return quotient


@lru_cache(maxsize=128)
def _algebra(block):
    n, k, t = block
    cosets = _cosets(n, t)
    zeros = sorted(j for orbit in cosets for j in orbit)
    field, alpha = bch.root_of_unity(n)
    coeff = [1]
    for j in zeros:
        root = bch._ppowmod(alpha, j, field)
        nxt = [0] * (len(coeff) + 1)
        for i, c in enumerate(coeff):
            nxt[i] ^= bch._pmulmod(c, root, field)
            nxt[i + 1] ^= c
        coeff = nxt
    if any(c not in (0, 1) for c in coeff):
        raise ArithmeticError("Frobenius closure failed to give a binary generator")
    g = sum(c << i for i, c in enumerate(coeff))
    reciprocal = sum(c << i for i, c in enumerate(reversed(coeff)))
    gdual = _divide_exact((1 << n) | 1, reciprocal)
    quotient = _divide_exact(gdual, g)
    if quotient.bit_length() != k + 1:
        raise ArithmeticError("classical dual containment or CSS dimension failed")
    return cosets, field, alpha, g, gdual


def _scaled_tails(blocks, q):
    """Exact Pr[Bin(n,q)>t], with a common integer denominator for all lengths."""
    a, b = q.numerator, q.denominator
    common = b ** max(block.n for block in blocks)
    if q in (0, 1):
        return common, {block: int(q) * common for block in blocks}
    mass = {}
    for n in LENGTHS:
        local = [v for v in blocks if v.n == n]
        denominator = b ** n
        weight_mass = (b-a) ** n
        remaining = denominator - weight_mass
        scale = common // denominator
        for block in local:  # one entry for each consecutive radius, starting at one
            t = block.t
            weight_mass = weight_mass * (n-t+1) * a // (t * (b-a))
            remaining -= weight_mass
            mass[block] = remaining * scale
    return common, mass


def _plans(bits, blocks):
    """Homogeneous blocks, or one smaller final block beside identical larger blocks."""
    for primary in blocks:
        yield ((primary, (bits + primary.k - 1) // primary.k),)
        for tail in blocks:
            if tail.n >= primary.n or tail.k >= bits:
                continue
            count = (bits - tail.k + primary.k - 1) // primary.k
            yield ((primary, count), (tail, 1))


def _relaxation(bits, usable):
    """Fewest sites to meet capacity, allowing arbitrary mixes and free joint error budget."""
    capacities = {}
    for v in usable:
        capacities[v.n] = max(capacities.get(v.n, 0), v.k)
    if not capacities:
        return None
    costs = [0]
    for needed in range(1, bits + 1):
        costs.append(min(n + costs[max(0, needed - k)] for n, k in capacities.items()))
    return costs[-1]


def packed_idle(bits, depth, p, budget="1e-12"):
    """Select an idle-only packing since each measured fault opportunity is a one-site idle."""
    if type(bits) is not int or bits < 0 or type(depth) is not int or depth < 0:
        raise ValueError("bits and depth must be nonnegative integers")
    p = probability(p) if not isinstance(p, Fraction) else p
    budget = probability(budget) if not isinstance(budget, Fraction) else budget
    if not 0 <= p <= 1 or not 0 < budget <= 1:
        raise ValueError("p must be in [0,1] and memory budget in (0,1]")
    q = 1 - (1-p)**depth
    blocks = _catalogue()
    denominator, masses = _scaled_tails(blocks, q) if bits else (1, {})
    best = ()
    if bits:
        scaled_budget = budget.numerator * denominator

        def key(plan):
            qubits = sum(v.n * count for v, count in plan)
            mass = min(denominator, sum(masses[v] * count for v, count in plan))
            if mass * budget.denominator < scaled_budget:
                return 0, qubits, mass
            return 1, mass, qubits

        best = min(_plans(bits, blocks), key=key)
        usable = [b for b in blocks if masses[b] * budget.denominator < scaled_budget]
        lower = _relaxation(bits, usable)
    else:
        lower = 0
    groups = []
    qubits = 0
    capacity = 0
    for v, count in best:
        cosets, field, alpha, g, gdual = _algebra(v)
        groups.append(dict(n=v.n, k=v.k, radius=v.t, distance_lower=2*v.t+1,
                           count=count, parity_check_rank=sum(map(len, cosets)),
                           zero_cosets=[list(orbit) for orbit in cosets], field=hex(field),
                           primitive_element=hex(alpha), generator=hex(g), dual_generator=hex(gdual),
                           single_block_upper=sci(Fraction(masses[v], denominator), 20),
                           first_site=qubits, first_logical_slot=capacity))
        qubits += v.n * count
        capacity += v.k * count
    mass = min(denominator, sum(masses[v] * count for v, count in best))
    upper = Fraction(mass, denominator)
    side = isqrt(qubits - 1) + 1 if qubits else 0
    result = dict(kind="packed-idle", bits=bits, depth=depth, p=str(p), budget=str(budget),
                  target_achieved=upper < budget, upper=sci(upper, 20),
                  coordinates_per_idle_site=1, dirty_site_upper=sci(q, 20),
                  physical_qubits=qubits, capacity=capacity, blocks=sum(c for _, c in best),
                  block_groups=groups, qubit_ticks=qubits*depth, physical_locations=qubits*depth,
                  grid=dict(columns=side, rows=(qubits + side - 1)//side if side else 0,
                            placement="site j is (j % columns,j // columns); unused sites unoccupied"),
                  catalogue_lengths=list(LENGTHS), catalogue_codes=len(blocks),
                  capacity_relaxation_lower_qubits=lower,
                  minimum_over_arbitrary_catalogue_mixtures=upper < budget and lower == qubits,
                  boundary="ideally encoded arbitrary joint input; ideal external block recovery",
                  operations="single-site idles only; independent physical indicators, arbitrary Pauli labels")
    if len(best) == 1:
        result.update(n=best[0][0].n, k=best[0][0].k, radius=best[0][0].t)
    return result
