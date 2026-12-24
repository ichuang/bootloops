"""Replay a protected carry pair without inserting recovery at its internal cut."""

from fractions import Fraction
from functools import lru_cache
from math import prod

from ftqc_codes.carry_rm import carry_profile
from ftqc_decoders.carry_bound import carry_sector_bound
from ftqc_faults.carry_sources import advance, clean
from ftqc_experimental.gadgets.carry_tape import carry_schedule, locations, verify_schedule
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import sci


def _ceil_probability(value):
    grid = 10**35
    return Fraction(-(-value.numerator * grid // value.denominator), grid)


@lru_cache(maxsize=256)
def _recover(m, degree, q):
    return _ceil_probability(carry_sector_bound(m, degree, q, independent=True))


def _ledger(state):
    return [dict(X=sorted(x), Z=sorted(z)) for x, z in state]


def handoff_result(spec):
    required = ["kind", "constants", "primitive", "levels", "spectators", "p", "target"]
    fields(spec, *required, *(["schedule"] if "schedule" in spec else []))
    bits, primitive, levels = spec["constants"], spec["primitive"], spec["levels"]
    if spec["kind"] != "carry-handoff" or not isinstance(bits, list) or len(bits) != 2:
        raise ValueError("expected carry-handoff with two integer bits")
    p, target = probability(spec["p"]), probability(spec["target"])
    spectators = spec["spectators"]
    if type(spectators) is not int or not 0 <= spectators <= 1024:
        raise ValueError("expected a spectator count between zero and 1024")
    if not isinstance(levels, list) or not 1 <= len(levels) <= 8:
        raise ValueError("supply one through eight levels, innermost first")
    profiles = []
    for level in levels:
        fields(level, "m", "r")
        m, r = level["m"], level["r"]
        if type(m) is not int or type(r) is not int or not (r >= 1 and 3*r < m <= 9):
            raise ValueError("supported graded blocks require 1 <= r and 3r < m <= 9")
        profiles.append(carry_profile(m, r))

    tape = spec["schedule"] if "schedule" in spec else carry_schedule(*bits, primitive)
    verify_schedule(tape, *bits, primitive)
    cut = advance(clean(5), tape[0], "first")
    output = advance(cut, tape[1], "second")
    depth = sum(map(len, tape))
    leaf_count = prod(profile["n"] for profile in profiles)
    sites = sum(1 for _ in locations(tape))
    total = Fraction()
    rows = []
    for wire, pair in enumerate([*output, *([(None, None)] if spectators else [])]):
        spectator = wire == 5
        multiplicity = spectators if spectator else 1
        for axis, sources in enumerate(pair):
            count = depth if spectator else len(sources)
            q = _ceil_probability(1 - (1 - p)**count)
            bounds = [str(q)]
            for profile in profiles:
                r = profile["degrees"][0 if spectator else wire]
                k = profile["m"] - r - 1 if axis else r
                q = _recover(profile["m"], k, q)
                bounds.append(str(q))
            total += multiplicity * q
            rows.append(dict(wire="spectator" if spectator else wire, sector="XZ"[axis],
                             multiplicity=multiplicity, leaf_sources=count, upper_by_level=bounds))
    total = min(Fraction(1), total)
    qubits = leaf_count * (5 + spectators)
    return dict(status="conditional", scope="two consecutive carry stages and idle spectators",
                input_boundary="ideal encoded data and known frame; arbitrary reference",
                output_boundary="ideal recursive minimum-weight CSS recovery and decoding",
                noise="independent elementary location indicators; arbitrary local Pauli labels",
                internal_recovery=False, full_adder_certified=False, constants=bits,
                primitive=primitive, levels=profiles, physical_cell_tape=tape,
                cut_sources=_ledger(cut), output_sources=_ledger(output),
                sector_bounds=rows, upper=str(total), upper_sci=sci(total, 6),
                metric="half diamond distance", target=str(target), target_achieved=total < target,
                physical_qubits=qubits, depth=depth, qubit_ticks=qubits * depth,
                physical_locations=leaf_count * (sites + spectators * depth))
