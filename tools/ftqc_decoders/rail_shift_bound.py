"""Exact Clifford fault cones and a recursive terminal CSS recovery for rail windows."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import prod

from ftqc_codes import gf2
from ftqc_codes.codes import golay, qr, steane
from ftqc_compose.stochastic import probability
from ftqc_compose.tails import binomial_tail, sci
from .staged import syndrome


@lru_cache(maxsize=2)
def _sector_recovery(name):
    """Syndrome leaders for the perfect binary code used in each CSS sector."""
    if name not in ("steane", "golay"):
        raise ValueError("supported rail codes are steane and golay")
    code, t = (steane(), 1) if name == "steane" else (golay(), 3)
    checks = code.hx
    if (checks != code.hz or gf2.rank(checks) != len(checks)
            or 2 * len(checks) + 1 != code.n or code.n % 2 == 0
            or any(gf2.dot(x, z) for x in checks for z in checks)):
        raise ValueError("rail code requires one logical qubit and identical commuting CSS checks")
    leaders = [-1] * (1 << len(checks))
    for weight in range(t + 1):
        for sites in combinations(range(code.n), weight):
            mask = sum(1 << q for q in sites)
            s = syndrome(mask, checks)
            if leaders[s] != -1:
                raise ValueError("ambiguous low-weight correction")
            leaders[s] = mask
    if -1 in leaders:
        raise ValueError("incomplete perfect-code syndrome table")
    return code, t, tuple(leaders)


def cyclic_css_radius(code):
    """Prove a sector radius by cyclic intersections and weight modulo four."""
    n = code.n
    rows = gf2.Echelon(code.hx)
    full = (1 << n) - 1
    if (code.hx != code.hz or n % 2 != 1 or 2 * rows.rank + 1 != n
            or any(x.bit_count() % 4 for x in rows.basis)
            or any(gf2.dot(x,y) for x in rows.basis for y in rows.basis)):
        raise ValueError("requires a doubly even self-orthogonal single-logical CSS code")
    if any((((x << 1) & full) | (x >> (n-1))) not in rows for x in rows.basis):
        raise ValueError("check space must be closed under cyclic shift")
    minimum = next(w for w in range(1, n+1) if w % 4 == n % 4 and w*(w-1) >= n-1)
    return (minimum-1)//2


@lru_cache(maxsize=3)
def _profile(name):
    if name == "qr47":
        code = qr(47)
        return dict(name=name, n=code.n, radius=cyclic_css_radius(code),
                    css_sha256=code.sha256(), decoder="minimum weight per sector, lexicographic support ties",
                    proof="cyclic intersections and doubly even stabilizers")
    code, t, leaders = _sector_recovery(name)
    return dict(name=name, n=code.n, radius=t, css_sha256=code.sha256(), syndromes=len(leaders))


def _enumerate_ticks(stages, width):
    if type(width) is not int or width <= 0:
        raise ValueError("width must be a positive integer")
    ticks = []
    location = 0
    for stage in stages:
        if not stage:
            raise ValueError("empty physical stage")
        for tick in stage:
            occupied = set()
            operations = []
            for op in tick:
                if not isinstance(op, (list, tuple)) or not op:
                    raise ValueError("invalid physical operation")
                name, *wires = op
                if name not in ("H", "CX", "X", "Z", "I") or len(wires) != (2 if name == "CX" else 1):
                    raise ValueError("unsupported elementary rail operation")
                if (any(type(q) is not int or not 0 <= q < width or q in occupied for q in wires)
                        or len(set(wires)) != len(wires)):
                    raise ValueError("repeated or invalid physical site")
                occupied.update(wires)
                operations.append((location, name, *wires))
                location += 1
            if len(occupied) != width:
                raise ValueError("missing idle or gate on an occupied rail")
            ticks.append(operations)
    if not ticks:
        raise ValueError("empty physical tape")
    return ticks, location


def _backward(ticks, x, z):
    """Source IDs for faults that can anticommute with the terminal observable."""
    sources = set()
    for tick in reversed(ticks):
        for site, op, *wires in tick:
            i = wires[0]
            if any(((x | z) >> q) & 1 for q in wires):
                sources.add(site)
            if op == "CX":
                j = wires[1]
                x ^= ((x >> i) & 1) << j
                z ^= ((z >> j) & 1) << i
            elif op == "H":
                flip = ((x ^ z) >> i) & 1
                x ^= flip << i
                z ^= flip << i
    return frozenset(sources)


def rail_cones(stages, width=40):
    """A source ID is the ordinal in stage, tick, gate order within one coordinate."""
    ticks, locations = _enumerate_ticks(stages, width)
    cones = [(_backward(ticks, 0, 1 << i), _backward(ticks, 1 << i, 0)) for i in range(width)]
    return cones, len(ticks), locations


def rail_shift_bound(stages, p, levels, width=40):
    """Joint half-diamond bound after the fixed CSS recovery on all output rails."""
    if not isinstance(levels, (tuple, list)) or not 1 <= len(levels) <= 8:
        raise ValueError("supply one through eight CSS levels, innermost first")
    if any(type(level) is not str for level in levels):
        raise ValueError("each level must be a CSS code name")
    p = p if isinstance(p, Fraction) else probability(p)
    if not 0 <= p <= 1:
        raise ValueError("probability outside [0,1]")
    profiles = [_profile(name) for name in levels]
    cones, depth, locations = rail_cones(stages, width)

    @lru_cache(None)
    def path(count):
        q = Fraction(sci(1 - (1-p)**count, 24))
        history = [str(q)]
        for code in profiles:
            # Fixed floor bounds the size of exact integer powers on deep concatenations.
            exact = binomial_tail(code["n"], code["radius"], q)
            q = max(Fraction(1, 10**48), Fraction(sci(exact, 24))) if exact else Fraction(0)
            history.append(str(q))
        return history

    rows = []
    joint_upper = Fraction(0)
    for i, (xs, zs) in enumerate(cones):
        x, z, both = path(len(xs)), path(len(zs)), path(len(xs | zs))
        upper = min(Fraction(both[-1]), Fraction(x[-1]) + Fraction(z[-1]))
        rows.append(dict(rail=i, x_sources=len(xs), z_sources=len(zs), joint_sources=len(xs | zs),
                         x_path=x, z_path=z, joint_path=both, upper=str(upper)))
        joint_upper += upper
    coordinates = prod(code["n"] for code in profiles)
    return dict(levels=profiles, coordinates=coordinates, depth=depth,
                locations_per_coordinate=locations, rail_bounds=rows,
                upper=str(min(Fraction(1), joint_upper)), upper_sci=sci(min(1, joint_upper), 6),
                physical_qubits=width*coordinates, physical_locations=locations*coordinates,
                qubit_ticks=width*coordinates*depth, internal_recovery=False,
                boundary="ideal recursive terminal CSS syndrome recovery on every rail")
