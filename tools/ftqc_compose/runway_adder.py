"""Complete known addition via independent polynomial CRT meshes for radix chunks."""

import argparse
import json
from fractions import Fraction
from math import prod
from pathlib import Path

from ftqc_codes.polynomial_digit import polynomial_digit, physical_shift, verify_translation
from ftqc_compose.__main__ import digest
from ftqc_compose.stochastic import probability
from ftqc_compose.tails import sci
from ftqc_decoders.runway_symbols import digit_bound, profile, route_envelope
from ftqc_gadgets.cyclic_mesh import mesh_layout, mesh_route, verify_mesh


def tent_overlap(height):
    if type(height) is not int or height < 1:
        raise ValueError("expected a positive integral tent height")
    return 1 - Fraction(3, 2*height**2 + 1)


def certify(spec):
    if spec.get("kind") == "runway-adder":
        spec = {k:v for k,v in spec.items() if k != "kind"}
    if set(spec) != {"widths", "height", "digits", "addend", "p", "target"}:
        raise ValueError("unexpected or missing runway specification field")
    widths = spec["widths"]
    if not widths or any(type(w) is not int or w < 1 for w in widths):
        raise ValueError("positive integral radix widths required")
    height, addend = spec["height"], spec["addend"]
    overlap = tent_overlap(height)
    if type(addend) is not int or not 0 <= addend < 1 << sum(widths):
        raise ValueError("addend outside logical word")
    moduli = [m for m, name in spec["digits"]]
    if not moduli or len(set(moduli)) != len(moduli):
        raise ValueError("distinct polynomial primes required in each chunk")
    guard = 2*height*((1 << max(widths))+1)-3
    if prod(moduli) < guard:
        raise ValueError("insufficient CRT capacity for translated chunk labels")
    p, target = probability(spec["p"]), probability(spec["target"])
    depth = max(mesh_layout(m)["depth"] for m in moduli)
    profiles, digits = {}, []
    qubits_per_chunk = 0
    fault_per_chunk = Fraction(0)
    for m, name in spec["digits"]:
        params = polynomial_digit(m)
        block = profile(params["symbol_qubits"], name)
        key = f"{name}-{params['symbol_qubits']}"
        profiles[key] = block
        mesh = mesh_layout(m)
        fault = digit_bound(m, depth, p, block, route_envelope(m))
        sites = mesh["physical_sites"]*block["n"]
        digits.append(dict(prime=m, profile=key, qubits=sites, mesh_width=mesh["width"],
                           mesh_height=mesh["height"], placement_sha256=digest(mesh["placement"]),
                           mesh_depth=mesh["depth"], audited_shifts=m, fault=fault))
        qubits_per_chunk += sites
        fault_per_chunk += Fraction(fault["upper"])

    chunks = []
    for width in widths:
        command, addend = addend % (1 << width), addend >> width
        routes = []
        for digit in digits:
            m = digit["prime"]
            shift = physical_shift(m, command)
            route = mesh_route(m, shift)
            verified = verify_mesh(m, shift, route)
            verify_translation(m, command, [(i+verified["shift"]) % m for i in range(m)])
            cx = verified["physical_cx"]*profiles[digit["profile"]]["n"]
            routes.append(dict(prime=m, shift=shift, compiled_cx=cx, route_sha256=digest(route)))
        chunks.append(dict(width=width, command=command, routes=routes))

    blocks = len(widths)
    # The success map in the ideal-addition frame has diagonal entries
    # overlap**(#carries). The complement flag is measured.
    deficit = 1 - overlap**blocks
    intrinsic = min(Fraction(1), deficit + (1-(1-deficit)**2)/2)
    physical = min(Fraction(1), blocks*fault_per_chunk)
    upper = min(Fraction(1), physical+intrinsic)
    qubits = blocks*qubits_per_chunk
    cx = sum(r["compiled_cx"] for chunk in chunks for r in chunk["routes"])
    return dict(status="conditional", width=sum(widths), spec=spec, profiles=profiles,
                digits=digits, chunks=chunks, capacity=prod(moduli), capacity_required=guard,
                one_carry_overlap=str(overlap), intrinsic_upper=str(intrinsic),
                physical_upper=str(physical), uniform_half_diamond_upper=str(upper),
                physical_sci=sci(physical, 8), intrinsic_sci=sci(intrinsic, 8),
                upper_sci=sci(upper, 8), target_achieved=upper < target,
                physical_qubits=qubits, deadline=depth, qubit_ticks=qubits*depth,
                compiled_cx=cx, compiled_idles=qubits*depth-2*cx,
                compiled_locations=qubits*depth-cx, packed_interface_conversion=False,
                input="fixed ideal coherent radix lift and encoded polynomial CRT digits",
                output="fixed mathematical inner and digit recovery, measured range flag and ideal inverse",
                noise="independent elementary CX/idle indicators at most p; arbitrary local Pauli labels")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = certify(json.loads(args.spec.read_text()))
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            raise SystemExit("runway adder receipt mismatch")
        print("Verified runway adder receipt")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
