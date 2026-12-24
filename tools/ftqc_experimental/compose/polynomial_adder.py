"""Protected complete constant addition with polynomial field digits on two-pass meshes."""

from fractions import Fraction
from math import isqrt

from ftqc_codes.polynomial_digit import polynomial_digit, physical_shift, verify_translation
from ftqc_decoders.polynomial_symbols import symbol_profile, digit_fault_bound
from ftqc_gadgets.cyclic_mesh import mesh_layout, mesh_route, verify_mesh
from ftqc_experimental.uncompute.crt_coset import verify_coset_layout, _dimensions

from ftqc_compose.__main__ import digest
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import sci


def field_orders(width, padding_bits, first_prime):
    period, span = _dimensions(width,padding_bits)
    if type(first_prime) is not int or not 3 <= first_prime <= 3000:
        raise ValueError("first prime search must start between 3 and 3000")
    m = first_prime | 1
    product = 1
    moduli = []
    while product < period*(span+1):
        if all(m%i for i in range(3,isqrt(m)+1,2)):
            moduli.append(m)
            product *= m
        m += 2
    return moduli


def polynomial_adder_result(spec):
    fields(spec,"kind","width","padding_bits","first_prime","parity_ceiling","addend","p","target")
    width, padding = spec["width"], spec["padding_bits"]
    moduli = field_orders(width,padding,spec["first_prime"])
    coset = verify_coset_layout(width,padding,moduli)
    addend = spec["addend"]
    if type(addend) is not int or not 0 <= addend < coset["period"]:
        raise ValueError("expected a canonical classical addend")
    p, target = probability(spec["p"]), probability(spec["target"])
    ceiling = probability(spec["parity_ceiling"])
    deadline = max(mesh_layout(m)["depth"] for m in moduli)
    digits, profiles = [], {}
    faults = Fraction(0)
    qubits = total_cx = 0
    for m in moduli:
        digit = polynomial_digit(m)
        shift = physical_shift(m,addend)
        route = mesh_route(m,shift)
        mesh = verify_mesh(m,shift,route)
        verify_translation(m,addend,[(j+mesh["shift"])%m for j in range(m)])
        for name in ("parity","affine24"):
            profile = symbol_profile(digit["symbol_qubits"],name)
            bound = digit_fault_bound(m,deadline,p,profile)
            if Fraction(bound["upper"]) <= ceiling:
                break
        # The selection depends only on the predeclared width and noise budget.
        key = f"{name}-{digit['symbol_qubits']}"
        profiles[key] = profile
        faults += Fraction(bound["upper"])
        sites = profile["n"]*mesh["physical_sites"]
        cx = profile["n"]*mesh["physical_cx"]
        digits.append(dict(code=digit,profile=key,shift=shift,route_sha256=digest(route),
                           width=mesh["width"],height=mesh["height"],mesh_depth=mesh["depth"],
                           placement_sha256=digest(mesh["placement"]),padding_sites=mesh["padding_sites"],
                           terminal_idle_ticks=deadline-mesh["depth"],qubits=sites,compiled_cx=cx,
                           compiled_locations=sites*deadline-cx,fault=bound))
        qubits += sites
        total_cx += cx
    # Measure range(V) versus its complement at output. On success the
    # ideal-relative Kraus operator is I - P_wrap/L; failure is flagged.
    span = coset["span"]
    intrinsic = min(Fraction(1), Fraction(2,span))
    faults = min(Fraction(1),faults)
    upper = min(Fraction(1),faults+intrinsic)
    return dict(status="conditional",scope="complete quantum modular addition for every public addend",
                width=width,compiled_addend=addend,coset=coset,digits=digits,profiles=profiles,
                p=str(p),target=str(target),noise="independent location indicators and arbitrary local Pauli labels",
                input="fixed ideal coset of encoded polynomial field digits, arbitrary reference",
                output="discard internal erasure records and dummies after recovery; measure coset range, invert on success and return only the final classical abort flag",
                packed_bch_conversion_included=False,internal_recovery=False,
                physical_qubits=qubits,deadline=deadline,qubit_ticks=qubits*deadline,
                compiled_cx=total_cx,compiled_idles=qubits*deadline-2*total_cx,
                compiled_locations=qubits*deadline-total_cx,physical_upper=str(faults),
                intrinsic_upper=str(intrinsic),uniform_half_diamond_upper=str(upper),
                upper_sci=sci(upper,8),target_achieved=upper<target)
