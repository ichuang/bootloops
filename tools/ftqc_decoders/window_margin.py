"""Condition a concatenated Golay margin bound on the number of negative children."""

from fractions import Fraction
from functools import lru_cache
from math import comb

from ftqc_codes import gf2
from ftqc_compose.tails import up
from .character_basis import _xor_rows
from .rail_shift_bound import _enumerate_ticks
from .transported_golay import _spectrum, coset_costs, sector_upper


def _leaf_atoms(count, p):
    """Integer masses of a stochastically smaller signed Golay margin."""
    q = up(1-(1-p)**count, 24)
    scale = 1 << 32
    atoms, preceding = [], 0
    for m in range(-7, 8, 2):
        total = Fraction()
        for k in range(24):
            candidates = 0
            for w, multiplicity in _spectrum():
                minimum = max(0, k+w-23, (w-m+1)//2)
                ways = sum(comb(w, j)*comb(23-w, k-j) for j in range(minimum, min(w, k)+1))
                candidates += multiplicity*ways
            total += min(comb(23, k), candidates)*q**k*(1-q)**(23-k)
        cdf = (total.numerator*scale+total.denominator-1)//total.denominator
        atoms.append(cdf-preceding)
        preceding = cdf
    if preceding != scale:
        raise ArithmeticError("incomplete leaf margin distribution")
    return atoms


def conditional_parent_cdf(atom_counts, weights, n, child_distance, parent_distance):
    """Upper CDF numerators at odd margins from -parent_distance to parent_distance.

    Entries of atom_counts start at -child_distance with step two. weights is
    the parent logical-word spectrum. The denominator is sum(atom_counts)**n.
    """
    if (len(atom_counts) != child_distance+1 or child_distance % 2 != 1 or
            parent_distance % 2 != 1 or any(type(a) is not int or a < 0 for a in atom_counts)
            or not sum(atom_counts) or min(w for w, _ in weights)*child_distance != parent_distance
            or any(w % 2 != 1 or not 1 <= w <= n or a <= 0 for w, a in weights)):
        raise ValueError("invalid margin support or logical spectrum")
    base = sum(atom_counts)
    # Kronecker substitution multiplies counting polynomials exactly. Each
    # coefficient for a fixed word and shell is at most base**n.
    bits = n*base.bit_length()+1
    digit = (1 << bits)-1
    split = (child_distance+1)//2
    red = sum(a << (bits*i) for i, a in enumerate(atom_counts) if i < split)
    blue = sum(a << (bits*i) for i, a in enumerate(atom_counts) if i >= split)
    red_mass, blue_mass = sum(atom_counts[:split]), sum(atom_counts[split:])
    red_powers = [red**i for i in range(n+1)]
    blue_powers = [blue**i for i in range(n+1)]
    weights_red = [red_mass**i for i in range(n+1)]
    weights_blue = [blue_mass**i for i in range(n+1)]
    cdf = [0]*parent_distance
    for k in range(n+1):
        shell = comb(n, k)*weights_red[k]*weights_blue[n-k]
        if not shell:
            continue
        union = [0]*parent_distance
        for w, multiplicity in weights:
            # j negative children inside the selected word; k-j outside.
            polynomial = sum(comb(w, j)*comb(n-w, k-j)*weights_red[k-j]*
                             weights_blue[n-w-k+j]*red_powers[j]*blue_powers[w-j]
                             for j in range(max(0, k-(n-w)), min(k, w)+1))
            below = 0
            margin = -w*child_distance
            while margin < -parent_distance:
                below += polynomial & digit
                polynomial >>= bits
                margin += 2
            for index in range((margin+parent_distance)//2, len(union)):
                below += polynomial & digit
                polynomial >>= bits
                union[index] += multiplicity*below
        for i, size in enumerate(union):
            cdf[i] += min(shell, size)
    return cdf + [base**n]


@lru_cache(maxsize=256)
def window_sector_upper(count, p):
    """Four Golay levels and one fixed decoder; select either valid probability proof."""
    if type(count) is not int or count < 0 or not 0 <= p <= 1:
        raise ValueError("invalid physical mark count or rate")
    if not p or not count:
        return Fraction(0)
    basic = sector_upper(count, p, 4, Fraction(37, 20))
    if count <= 750:
        return basic
    atoms = _leaf_atoms(count, p)
    counts = conditional_parent_cdf(atoms, _spectrum(), 23, 7, 49)
    tilt = Fraction(37, 25)
    previous = 0
    b = Fraction(0)
    for margin, cdf in zip(range(-49, 50, 2), counts):
        b += (cdf-previous)*tilt**(-margin)
        previous = cdf
    b = up(b/counts[-1], 24)
    for _ in range(2):
        if b >= 1:
            return basic
        b = up(sum(a*b**w for w, a in _spectrum()), 24)
    return min(basic, b)


def batch_cones(stages, width, masks):
    """Backward Pauli propagation, simultaneously for every endpoint observable."""
    ticks, locations = _enumerate_ticks(stages, width)
    x, z = [0]*width, [0]*width
    for i, mask in enumerate(masks):
        for q in gf2.supp(mask & ((1 << width)-1)):
            z[q] |= 1 << i
        for q in gf2.supp(mask >> width):
            x[q] |= 1 << i
    counter_bits = []
    for tick in reversed(ticks):
        for _, op, *wires in tick:
            i = wires[0]
            hit = x[i] | z[i]
            if op == "CX":
                j = wires[1]
                hit |= x[j] | z[j]
                x[j] ^= x[i]
                z[i] ^= z[j]
            elif op == "H":
                x[i], z[i] = z[i], x[i]
            # One binary counter per observable; bit i of each limb is its lane.
            place = 0
            while hit:
                if place == len(counter_bits):
                    counter_bits.append(hit)
                    break
                hit, counter_bits[place] = hit & counter_bits[place], hit ^ counter_bits[place]
                place += 1
    counts = [sum(((limb >> i) & 1) << j for j, limb in enumerate(counter_bits))
              for i in range(len(masks))]
    return counts, len(ticks), locations


def check_data_basis(width, raw_zero, masks):
    if (type(width) is not int or width <= 0 or len(set(raw_zero)) != len(raw_zero) or
            any(type(q) is not int or not 0 <= q < width for q in raw_zero)):
        raise ValueError("invalid layout")
    bus = sum(1 << q for q in raw_zero)
    data = ((1 << width)-1) ^ bus
    rank = 2*data.bit_count()
    if (len(masks) != rank or any(type(m) is not int or not 0 < m < 1 << (2*width) or
                                  m & (bus << width) for m in masks) or
            gf2.rank([m & (data | (data << width)) for m in masks]) != rank):
        raise ValueError("characters must span the data and exclude raw bus phase")
    return data


def raw_bus_correction(reference, bus_x, masks, levels=4):
    """Logical Pauli delta relative to a single data syndrome representative.

    reference holds physical X sectors followed by Z sectors. bus_x maps
    each cold site's index to its physical computational-basis readout word.
    """
    width = len(reference)//2
    if len(reference) != 2*width or type(levels) is not int or not 1 <= levels <= 5:
        raise ValueError("invalid recovery dimensions")
    data = check_data_basis(width, bus_x, masks)
    leaves = 23**levels
    if any(type(r) is not int or r < 0 or r.bit_length() > leaves
           for r in [*reference, *bus_x.values()]):
        raise ValueError("invalid physical sector word")
    sectors = list(reference)
    for q, readout in bus_x.items():
        sectors[q] = readout
    variables = gf2.supp(data | (data << width))
    equations = []
    for mask in masks:
        r = _xor_rows(sectors, mask)
        if r == 0 or r == (1 << leaves)-1:
            odd = bool(r)
        else:
            even_cost, odd_cost = coset_costs(r, levels)
            odd = odd_cost < even_cost
        equations.append((mask & (data | (data << width))) | (int(odd) << (2*width)))
    rows, pivots = gf2.systematic(equations, 2*width+1, variables)
    return sum((row >> (2*width)) << i for row, i in zip(rows, pivots))
