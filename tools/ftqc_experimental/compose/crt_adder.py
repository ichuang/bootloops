"""Physical end-to-end certificate for a known addend in a fixed CRT coset code."""

from fractions import Fraction
from math import prod

from ftqc_experimental.decoders.rail_shift_bound import _profile as css_profile
from ftqc_gadgets.carry_rails import CHECKS, fixed_recovery
from ftqc_experimental.gadgets.crt_rotation import rotation_route, verify_rotation
from ftqc_experimental.uncompute.crt_coset import coset_plan, verify_digit_shifts

from ftqc_compose.__main__ import digest
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import binomial_tail, up, sci


def recovery_profile(name):
    if name == "five":
        return dict(name=name, n=5, radius=1, checks=list(CHECKS),
                    recovery_by_syndrome=fixed_recovery())
    if name not in ("steane", "golay", "qr47"):
        raise ValueError("unsupported terminal code")
    return css_profile(name)


def compile_digits(moduli, addend):
    shifts = [addend % m for m in moduli]
    verify_digit_shifts(addend, moduli, shifts)
    digits = []
    for m, shift in zip(moduli, shifts):
        route = rotation_route(m, shift)
        digit = verify_rotation(m, shift, route)
        digit["route_sha256"] = digest(route)
        digits.append(digit)
    return digits


def crt_adder_result(spec):
    fields(spec, "kind", "width", "padding_bits", "addend", "levels", "p", "target")
    plan = coset_plan(spec["width"], spec["padding_bits"])
    addend = spec["addend"]
    if type(addend) is not int or not 0 <= addend < plan["period"]:
        raise ValueError("addend must be a canonical unsigned width-bit integer")
    levels = spec["levels"]
    if not isinstance(levels, list) or not 1 <= len(levels) <= 8:
        raise ValueError("expected one through eight recovery levels, innermost first")
    profiles = [recovery_profile(name) for name in levels]
    p, target = probability(spec["p"]), probability(spec["target"])
    digits = compile_digits(plan["moduli"], addend)
    depth = max(d["depth"] for d in digits)
    rails = sum(d["physical_sites"] for d in digits)
    coordinates = prod(code["n"] for code in profiles)
    qubits = coordinates * rails
    cx = coordinates * sum(d["physical_cx"] for d in digits)

    # SWAPs permute whole blocks. In one coordinate there is one relevant
    # location per tick, even during the three elementary CXs of a SWAP.
    # Different coordinates' dirt indicators depend on disjoint locations.
    dirty = up(1 - (1-p)**depth, 24)
    path = [str(dirty)]
    for code in profiles:
        dirty = up(binomial_tail(code["n"], code["radius"], dirty), 24)
        path.append(str(dirty))
        # A conservative floor bounds intermediate denominators at deeper levels.
        if 0 < dirty < Fraction(1, 10**48):
            dirty = Fraction(1, 10**48)
            path[-1] = str(dirty)
    fault = min(Fraction(1), rails*dirty)
    ideal = Fraction(plan["ideal_half_diamond_upper"])
    total = min(Fraction(1), ideal + fault)
    return dict(status="conditional", scope="entire encoded modular addition",
                operation="|x> -> |(x + a) mod 2^width> for every canonical classical a",
                layout=plan, compiled_addend=addend, compiled_digits=digits,
                input="ideal fixed encoded coset isometry on data entangled with any reference",
                output="fixed ideal recursive block recovery, inverse coset isometry with complement flagged",
                internal_recovery=False, levels=profiles, p=str(p), target=str(target),
                noise="independent stochastic location indicators of rate at most p; arbitrary Pauli on faulty operands",
                geometry="one disjoint square nearest-neighbor mesh for each digit and physical coordinate",
                end_padding="every site idles after its own route until the common deadline",
                deadline=depth, rails=rails, coordinates=coordinates,
                physical_qubits=qubits, qubit_ticks=qubits*depth,
                compiled_cx=cx, compiled_idles=qubits*depth-2*cx,
                compiled_locations=qubits*depth-cx, dirty_path=path,
                physical_half_diamond_upper=str(fault), physical_upper_sci=sci(fault,8),
                intrinsic_half_diamond_upper=str(ideal), intrinsic_upper_sci=sci(ideal,8),
                uniform_half_diamond_upper=str(total), upper_sci=sci(total,8),
                target_achieved=total < target)
