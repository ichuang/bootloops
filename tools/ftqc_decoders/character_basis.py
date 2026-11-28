"""Terminal recovery of independent binary linear functions of endpoint Pauli errors."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache

from ftqc_codes import gf2
from ftqc_codes.codes import qr
from ftqc_compose.stochastic import probability
from ftqc_compose.tails import up
from .rail_shift_bound import _backward, _enumerate_ticks, cyclic_css_radius
from .transported_golay import coset_costs, sector_upper


def _gate(rows, op, wires, width):
    i = wires[0]
    if op == "CX":
        j = wires[1]
        rows[j] ^= rows[i]
        rows[width+i] ^= rows[width+j]
    elif op == "H":
        rows[i], rows[width+i] = rows[width+i], rows[i]


def _xor_rows(rows, mask):
    value = 0
    for i in gf2.supp(mask):
        value ^= rows[i]
    return value


def _independent(costs, width, known=()):
    space = gf2.Echelon(known)
    chosen = []
    for mask, count in sorted(costs.items(), key=lambda item: item[1]):
        if space.add(mask):
            chosen.append((count, mask))
            if len(chosen) == 2*(width-len(known)):
                return chosen
    raise ValueError("error characters do not span the endpoint")


def select_characters(stages, width, raw_zero=(), shorten_above=140):
    """Find a basis, then reduce the largest cones by elementary basis additions."""
    if len(set(raw_zero)) != len(raw_zero) or any(type(i) is not int or not 0 <= i < width for i in raw_zero):
        raise ValueError("invalid raw zero positions")
    known = tuple(1 << i for i in raw_zero)
    forbidden = sum(known) << width  # Z on an unencoded |0> bus is unobservable.
    ticks, locations = _enumerate_ticks(stages, width)
    signatures = [0]*(2*width)
    for tick in ticks:
        for location, op, *wires in tick:
            _gate(signatures, op, wires, width)
            # Four bits per location hold its one or two post-gate X/Z generators.
            for side, q in enumerate(wires):
                signatures[q] |= 1 << (4*location + 2*side)
                signatures[width+q] |= 1 << (4*location + 2*side + 1)
    lane_starts = ((1 << (4*locations))-1)//15

    def weight(signature):
        shifted = signature | (signature >> 1)
        return ((shifted | (shifted >> 2)) & lane_starts).bit_count()

    terminal = signatures.copy()
    images = [1 << i for i in range(2*width)]
    costs = {}

    def remember():
        for mask, sig in zip(images, signatures):
            if mask & forbidden:
                sig ^= _xor_rows(terminal, mask & forbidden)
                mask &= ~forbidden
            if mask not in costs:
                costs[mask] = weight(sig)

    remember()
    for tick in reversed(ticks):
        for _, op, *wires in tick:
            _gate(images, op, wires, width)
            _gate(signatures, op, wires, width)
        remember()
    while True:
        chosen = _independent(costs, width, known)
        new = {}
        chosen_signatures = [_xor_rows(terminal, mask) for _, mask in chosen]
        for i, (count, mask) in enumerate(chosen):
            # Cones below this tuning cutoff already make a negligible contribution.
            if count <= shorten_above:
                continue
            for j in range(i):
                candidate = mask ^ chosen[j][1]
                if candidate in costs:
                    continue
                size = weight(chosen_signatures[i] ^ chosen_signatures[j])
                if size < count:
                    new[candidate] = size
        if not new:
            return [mask for _, mask in chosen]
        costs.update(new)


def _span_words(rows):
    word = 0
    yield word
    for i in range(1, 1 << len(rows)):
        word ^= rows[(i & -i).bit_length()-1]
        yield word


@lru_cache(None)
def _outer():
    code = qr(47)
    cyclic_css_radius(code)
    rows = tuple(code.hx)
    full = (1 << code.n)-1
    spectrum = Counter((word ^ full).bit_count() for word in _span_words(rows))
    return rows, gf2.Echelon(rows), tuple(sorted(spectrum.items())), code.sha256()


@lru_cache(maxsize=4096)
def character_upper(count, p):
    # At one level sector_upper is the clipped Golay margin moment. Once it
    # reaches one the returned probability bound is trivially one as well.
    b = sector_upper(count, p, 1, Fraction(3))
    if b >= 1:
        return Fraction(1)
    spectrum = _outer()[2]
    return min(Fraction(1), up(sum(m*b**w for w, m in spectrum), 24))


def character_bound(stages, width, p, masks):
    """Independently reconstruct every chosen cone from the terminal observable."""
    p = p if isinstance(p, Fraction) else probability(p)
    ticks, locations = _enumerate_ticks(stages, width)
    if (len(masks) != 2*width or any(type(v) is not int or not 0 < v < 1 << (2*width) for v in masks)
            or gf2.rank(masks) != 2*width):
        raise ValueError("need a full-rank basis of binary endpoint error characters")
    low = (1 << width)-1
    rows = []
    for mask in masks:
        # Low mask bits select X errors and hence the terminal Z observable.
        count = len(_backward(ticks, mask >> width, mask & low))
        rows.append(dict(mask=hex(mask), sources=count, upper=str(character_upper(count, p))))
    upper = min(Fraction(1), sum(Fraction(row["upper"]) for row in rows))
    return dict(rows=rows, upper=str(upper), rank=2*width, levels=["golay", "qr47"],
                tilt=3, coordinates=23*47, depth=len(ticks), locations_per_coordinate=locations,
                outer_css_sha256=_outer()[3], outer_odd_weight_spectrum=list(_outer()[2]))


@lru_cache(maxsize=8192)
def _child_cost(reference):
    return coset_costs(reference, 1)


def _outer_decision(children, checks, space):
    """Minimize the two outer coset costs, taking the even coset on ties."""
    n = len(children)
    deltas = [odd-even for even, odd in children]
    preferred = sum(1 << i for i, delta in enumerate(deltas) if delta < 0)
    full = (1 << n)-1
    if all(deltas):
        if preferred in space:
            return 0
        if (preferred ^ full) in space:
            return 1
    groups = [(delta, sum(1 << i for i, cost in enumerate(deltas) if cost == delta))
              for delta in sorted(set(deltas)) if delta]
    # Complementing an even word bijects onto odd words and complements its cost.
    smallest = largest = 0
    for word in _span_words(checks):
        cost = sum(delta * (mask & word).bit_count() for delta, mask in groups)
        smallest, largest = min(smallest, cost), max(largest, cost)
    return int(sum(deltas) - largest < smallest)


@lru_cache(maxsize=1024)
def _logical_decision(reference):
    children = [_child_cost((reference >> (23*i)) & ((1 << 23)-1)) for i in range(47)]
    checks, space, _, _ = _outer()
    return _outer_decision(children, checks, space)


def terminal_pauli_correction(reference, masks):
    """Logical delta to apply with one common syndrome-matching physical Pauli.

    reference contains X sectors of all rails followed by all Z sectors. Each
    sector is an integer on 47 consecutive 23-bit Golay children. Any physical
    Pauli consistent with the measured terminal stabilizer syndrome can be used.
    The returned bit mask picks the all-ones logical operators on these rails.
    """
    n = len(reference)
    if (not n or n % 2 or len(masks) != n or
            any(type(x) is not int or x < 0 or x.bit_length() > 23*47 for x in reference) or
            any(type(v) is not int or not 0 < v < 1 << n for v in masks)):
        raise ValueError("invalid terminal syndrome representative or characters")
    equations = [mask | (_logical_decision(_xor_rows(reference, mask)) << n) for mask in masks]
    rows, pivots = gf2.systematic(equations, n+1, range(n))
    if len(pivots) != n:
        raise ValueError("character basis lacks full rank")
    return sum((row >> n) << i for row, i in zip(rows, pivots))
