"""Link original DEM mechanisms to verified CSS sectors and run BP exchanges.

Masks use original detector/observable bit numbering.
"""
from fractions import Fraction
from .frontier import _bits, _validate
from .css_sector_split import split_raw_dem_css_sectors
from .frontier_guidance import bp, odd_parity, probability, transfer_priors, SCALE


def _quantize(p):
    return Fraction(round(p * (1 << 48)), 1 << 48)


def split_linked(columns, detector_count, observable_count):
    """Return two linked sectors, or None when splitter cannot verify two.

    columns are (detector_mask, observable_mask, exact_probability). Sector
    groups preserve the original mechanism indices and merge only identical
    detector AND observable projections. Empty projections are omitted.
    """
    columns = tuple(columns)
    _validate(columns)
    if not 0 < detector_count <= 65536 or not 0 <= observable_count <= 64:
        raise ValueError("invalid dimensions")
    if any(not isinstance(p, (int, Fraction)) or isinstance(p, bool) or not 0 <= p <= 1
           or not isinstance(h, int) or not isinstance(l, int) or h < 0 or l < 0
           or h.bit_length() > detector_count or l.bit_length() > observable_count
           for h, l, p in columns):
        raise ValueError('invalid columns')
    priors = tuple(Fraction(p) for _, _, p in columns)
    dets = [list(_bits(h)) for h, _, _ in columns]
    result = split_raw_dem_css_sectors(detector_count, observable_count, dets,
             [l for _, l, _ in columns], [p.numerator for p in priors],
             [p.denominator for p in priors])
    if result is None or len(result['sectors']) not in (1, 2) or result['n_components'] != 2:
        return None
    sectors = []
    parts = list(result['sectors'])
    if len(parts) == 1:
        # The verified splitter omits a component with no observable.
        rest = sorted(set(range(detector_count)) - set(parts[0]['det_indices']))
        if not rest:
            return None
        parts.append(dict(det_indices=rest, obs_bits=[]))
    for s in parts:
        det_indices = tuple(s['det_indices'])
        obs_mask = sum(1 << b for b in s['obs_bits'])
        groups = {}
        index = {d: i for i, d in enumerate(det_indices)}
        for i, (h, l, _) in enumerate(columns):
            local = tuple(index[d] for d in dets[i] if d in index)
            obs = l & obs_mask
            if local or obs:
                groups.setdefault((local, obs), []).append(i)
        items = groups.items()  # First DEM occurrence defines natural order.
        sectors.append({'det_indices': det_indices,
                        'columns': tuple(key[0] for key, _ in items),
                        'labels': tuple(key[1] for key, _ in items),
                        'groups': tuple(tuple(g) for _, g in items)})
    return {'sectors': tuple(sectors), 'priors': priors}


def _local_syndrome(sector, syndrome):
    return tuple((syndrome >> d) & 1 for d in sector['det_indices'])


def _aggregate(sector, mechanism_priors, *, quantize=False):
    if quantize:
        return tuple(_quantize(odd_parity(mechanism_priors[i] for i in group))
                     for group in sector['groups'])
    return tuple(odd_parity(mechanism_priors[i] for i in group)
                 for group in sector['groups'])


def _run(sector, priors, syndrome, iterations, algorithm, engine):
    messages, posterior, decisions = engine(sector['columns'], priors,
                                        _local_syndrome(sector, syndrome),
                                        iterations, algorithm=algorithm)
    return {'messages': messages, 'posterior': posterior, 'decisions': decisions}


def _transfer(source, mechanism_priors, beliefs):
    return transfer_priors(mechanism_priors, source['groups'],
                           [probability(x) for x in beliefs], quantize=False)


def _valid(sector, syndrome, decisions):
    actual = [0] * len(sector['det_indices'])
    for col, bit in zip(sector['columns'], decisions):
        if bit:
            for row in col:
                actual[row] ^= 1
    return tuple(actual) == _local_syndrome(sector, syndrome)


def regroup(source, target, priors, beliefs):
    return _aggregate(target, _transfer(source, priors, beliefs), quantize=True)


def stage1(linked, syndrome, target=0, *, engine=bp, exchange=regroup):
    """Run helper 28 and target 20 min-sum iterations; return gate result."""
    if target not in (0, 1):
        raise ValueError('target must be 0 or 1')
    a, b = linked['sectors'][target], linked['sectors'][1-target]
    priors = linked['priors']
    helper = _run(b, _aggregate(b, priors), syndrome, 28, 'min_sum', engine)
    updated = exchange(b, a, priors, helper['posterior'])
    target_run = _run(a, updated, syndrome, 20, 'min_sum', engine)
    accepted = (_valid(a, syndrome, target_run['decisions']) and
                all(abs(x) >= 3*SCALE//2 for x in target_run['posterior']))
    label = 0
    for bit, mask in zip(target_run['decisions'], a['labels']):
        if bit:
            label ^= mask
    return {'accepted': accepted, 'label': label if accepted else None,
            'helper': helper, 'target': target_run}


def stage2(linked, syndrome, target=0, *, engine=bp, exchange=regroup):
    """Run A→B→A SP exchange and return complemented target model and offsets."""
    if target not in (0, 1):
        raise ValueError('target must be 0 or 1')
    a, b = linked['sectors'][target], linked['sectors'][1-target]
    original = linked['priors']
    first_a = _run(a, _aggregate(a, original), syndrome, 20, 'sp', engine)
    into_b = exchange(a, b, original, first_a['posterior'])
    run_b = _run(b, into_b, syndrome, 20, 'sp', engine)
    a_priors = exchange(b, a, original, run_b['posterior'])
    final_a = _run(a, a_priors, syndrome, 20, 'sp', engine)
    det_offset = label_offset = 0
    complemented = []
    for col, label, p in zip(a['columns'], a['labels'], a_priors):
        if p > Fraction(1, 2):
            for row in col:
                det_offset ^= 1 << a['det_indices'][row]
            label_offset ^= label
            p = 1 - p
        complemented.append(p)
    return {'columns': a['columns'], 'labels': a['labels'],
            'priors': tuple(complemented), 'syndrome': syndrome ^ det_offset,
            'detector_offset': det_offset, 'label_offset': label_offset,
            'first_a': first_a, 'helper': run_b, 'final_a': final_a}
