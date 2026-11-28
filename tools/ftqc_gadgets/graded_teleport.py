"""Cross-grade Bell teleportation on disjoint physical three-site lines."""

from fractions import Fraction
from itertools import product

from ftqc_decoders.carry_bound import carry_sector_bound
from ftqc_decoders.decimal_bounds import fraction_to_outward_strs, parse_exact_probability


# 0 = fresh low degree, 1 = fresh high degree, 2 = old high degree.
MAX_SERVICE_TICKS = (1 << 63) - 1
TAPE = ((("CX", 0, 1), ("I", 2)),
        (("CX", 2, 1), ("I", 0)),
        (("MX", 2), ("MZ", 1), ("I", 0)))


def bell_branches(tape=TAPE):
    """Return the four unnormalized Kraus matrices multiplied by two."""
    if len(tape) != 3 or set(tape[-1]) != set(TAPE[-1]):
        raise ValueError('expected two unitary ticks, then fixed MX, MZ and idle')
    for tick in tape[:2]:
        if sorted(i for gate in tick for i in gate[1:]) != [0, 1, 2]:
            raise ValueError('tick must occupy each site exactly once')
        for op, *sites in tick:
            if (op == 'I' and len(sites) == 1) or (
                    op == 'CX' and len(sites) == 2 and abs(sites[0] - sites[1]) == 1):
                continue
            raise ValueError('expected a nearest-neighbour CX or idle')
    branches = {}
    for a, b in product(range(2), repeat=2):
        matrix = [[0, 0], [0, 0]]
        for j, fresh in product(range(2), repeat=2):
            bits = [fresh, 0, j]
            for tick in tape[:2]:
                for gate in tick:
                    if gate[0] == 'CX':
                        bits[gate[2]] ^= bits[gate[1]]
            if bits[1] == b:
                matrix[bits[0]][j] += (-1) ** (a * bits[2])
        expected = [[int(i == j ^ b) * (-1) ** (a * j) for j in range(2)] for i in range(2)]
        if matrix != expected:
            raise ValueError(f'logical Bell branch {(a, b)} failed sign or mapping')
        branches[f'{a}{b}'] = matrix
    # Even a logically equivalent bare-qubit circuit must respect the encoded
    # inclusion. The Bell preparation CX specifically requires the low control.
    if any(set(tick) != set(ref) for tick, ref in zip(tape, TAPE)):
        raise ValueError('expected graded Bell preparation followed by same-degree Bell analysis')
    return branches


def _cones():
    targets = ('low_X', 'low_Z', 'bell_Z_flip', 'bell_X_flip')
    sources = {key: set() for key in targets}
    for tick, ops in enumerate(TAPE):
        for slot, (name, *sites) in enumerate(ops):
            # A Pauli after this location or a flipped readout. Single-site
            # generators suffice because all remaining unitaries are Clifford.
            for q in sites:
                for pauli in ('X', 'Z'):
                    if (name, pauli) in (('MX', 'X'), ('MZ', 'Z')):
                        continue
                    x = (pauli == 'X') << q
                    z = (pauli == 'Z') << q
                    for later in TAPE[tick + 1:]:
                        for gate in later:
                            if gate[0] == 'CX':
                                _, c, t = gate
                                x ^= ((x >> c) & 1) << t
                                z ^= ((z >> t) & 1) << c
                    affected = (x & 1, z & 1, (x >> 1) & 1, (z >> 2) & 1)
                    for key, hit in zip(targets, affected):
                        if hit:
                            sources[key].add((tick, slot))
    return {key: sorted(sites) for key, sites in sources.items()}


def _upper(x):
    # Keep the recursive integer arithmetic bounded while preserving an upper
    # enclosure even for the very strong sector of a highly asymmetric code.
    if 0 < x < Fraction(1, 10 ** 48):
        return '1E-48'
    return fraction_to_outward_strs(x, digits=24)[1]


def dirty_upper(p, locations, incoming=0):
    """Bound 1-(1-incoming)(1-p)**locations, including very long waits."""
    p = parse_exact_probability(p)
    incoming = parse_exact_probability(incoming)
    if type(locations) is not int or locations < 0 or locations.bit_length() > 64:
        raise ValueError('location count must be an unsigned 64-bit integer')
    if locations <= 4096 or not p:
        return 1 - (1 - incoming) * (1 - p) ** locations
    # A floor after each multiplication produces a LOWER clean probability.
    scale = 10 ** 56
    base = scale * (p.denominator - p.numerator) // p.denominator
    clean = scale
    while locations:
        if locations & 1:
            clean = clean * base // scale
        locations >>= 1
        base = base * base // scale
    return 1 - (1 - incoming) * Fraction(clean, scale)


def teleport_result(spec):
    """Conditional bound for the online circuit, with prepositioned encoded supply."""
    required = {'kind', 'm', 'low_degree', 'high_degree', 'physical_p'}
    optional = {'levels', 'old_x_cell', 'old_z_cell', 'service_ticks', 'apply_frame'}
    if not isinstance(spec, dict) or not required <= spec.keys() or spec.keys() - required - optional:
        raise ValueError('invalid graded-teleport specification fields')
    m, low, high = (spec[k] for k in ('m', 'low_degree', 'high_degree'))
    if spec['kind'] != 'graded-teleport' or any(type(i) is not int for i in (m, low, high)):
        raise ValueError('expected graded-teleport and integer code parameters')
    if m > 9:
        raise ValueError("graded-teleport evaluator supports m <= 9")
    if not 0 <= low < high < m:
        raise ValueError('require 0 <= low_degree < high_degree < m')
    levels = spec.get('levels', 1)
    wait = spec.get('service_ticks', 0)
    if type(levels) is not int or not 1 <= levels <= 8 or type(wait) is not int or not 0 <= wait <= MAX_SERVICE_TICKS:
        raise ValueError('graded-teleport supports 1..8 levels and 0..2^63-1 service ticks')
    apply_frame = spec.get('apply_frame', False)
    if type(apply_frame) is not bool:
        raise ValueError('apply_frame must be a bool')
    output_ticks = wait + (2 if apply_frame else 0)
    p = parse_exact_probability(spec['physical_p'])
    old_x = parse_exact_probability(spec.get('old_x_cell', 0))
    old_z = parse_exact_probability(spec.get('old_z_cell', 0))
    coordinates = ((1 << m) - 1) ** levels
    sources = _cones()
    # Conditional incoming marks apply only on the old input. They propagate
    # forward into Bell outcomes and never touch the surviving physical block.
    sectors = [('low_X', low, Fraction(0)), ('low_Z', m - 1 - low, Fraction(0)),
               ('bell_Z_flip', high, old_x), ('bell_X_flip', m - 1 - high, old_z)]
    paths = {}
    for name, degree, incoming in sectors:
        count = len(sources[name]) + (output_ticks if name.startswith('low_') else 0)
        q = Fraction(_upper(dirty_upper(p, count, incoming)))
        path = [_upper(q)]
        for _ in range(levels):
            q = Fraction(_upper(carry_sector_bound(m, degree, q, independent=True)))
            path.append(_upper(q))
        paths[name] = path
    # Both output-sector covers use precisely the same physical locations.
    # Their f(0)=1 cosets are nested, so the larger degree covers both.
    worst_low = 'low_X' if low >= m - 1 - low else 'low_Z'
    wrong_frame = min(Fraction(1), Fraction(paths['bell_Z_flip'][-1]) +
                      Fraction(paths['bell_X_flip'][-1]))
    upper = min(Fraction(1), wrong_frame + Fraction(paths[worst_low][-1]))
    return dict(kind='graded-teleport', status='conditional', m=m, low_degree=low,
                high_degree=high, levels=levels, physical_p=str(p), service_ticks=wait, apply_frame=apply_frame,
                old_x_cell=str(old_x), old_z_cell=str(old_z), tape=TAPE,
                branches_times_two=bell_branches(), sector_sources=sources,
                sector_upper_by_level=paths, upper=_upper(upper),
                wrong_frame_upper=_upper(wrong_frame),
                output_cell_upper=paths[worst_low][0],
                coordinates=coordinates, physical_qubits=3 * coordinates,
                ticks=3 + output_ticks, physical_locations=(7 + output_ticks) * coordinates,
                occupied_qubit_ticks=(9 + output_ticks) * coordinates,
                post_readout_tape=([dict(repeat=wait, op="I", site=0)] if wait else []) +
                    ([dict(repeat=1, op="X_IF_b_else_I", site=0),
                      dict(repeat=1, op="Z_IF_a_else_I", site=0)] if apply_frame else []),
                output_boundary=('physical X^b then Z^a and external noiseless CSS decoding' if apply_frame
                                 else 'logical Pauli frame X^b Z^a and external noiseless CSS decoding'),
                supply='prepositioned ideally encoded low |+> and high |0>; factory excluded',
                service='classical Bell decoder external; surviving block idles charged for service_ticks')
