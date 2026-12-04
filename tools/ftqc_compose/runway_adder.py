"""Complete known addition via independent polynomial CRT meshes for radix chunks."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from math import prod
from pathlib import Path

from ftqc_codes.polynomial_digit import polynomial_digit, physical_shift, verify_translation
from ftqc_compose.__main__ import digest
from ftqc_compose.stochastic import probability
from ftqc_compose.tails import sci
from ftqc_decoders.runway_symbols import digit_bound, profile, route_envelope, shared_ticks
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


# A fixed native encoding for the two physical implementations of CQ-Add-8.
_PILOT_WIDTHS = (4, 5)
_PILOT_DIGITS = ((23, "affine16"), (29, "affine16"), (31, "affine16"),
                 (37, "parity"), (41, "parity"))
_PILOT_HEIGHT = 10_000
_PILOT_P = Fraction(1, 10_000)
_PILOT_TARGET = Fraction(1, 1_000_000)


def _carry_pilot_commands(descriptor):
    """Validate bounded entrant data before routing, and return shifts in time order."""
    if type(descriptor) is not dict:
        raise ValueError("expected a native carry descriptor")
    name = descriptor.get("profile")
    if name == "runway-cq-carry-1":
        fields = {"profile", "width", "addend", "schedule"}
    elif name == "runway-cq-factors-1":
        fields = {"profile", "width", "addend", "chunk_shifts", "packing"}
    else:
        raise ValueError("unsupported native channel profile")
    if set(descriptor) != fields:
        raise ValueError(f"expected exactly {sorted(fields)}")
    if type(descriptor["width"]) is not int or descriptor["width"] != 8:
        raise ValueError("the native channel binds eight input bits")
    if type(descriptor["addend"]) is not int or descriptor["addend"] != 173:
        raise ValueError("the native channel binds public addend 173")

    parts = (13, 10)  # 173 = 13 + 16*10, with chunk widths (4, 5).
    if name == "runway-cq-carry-1":
        if descriptor["schedule"] == "fused":
            return [[p] for p in parts], "fixed"
        if descriptor["schedule"] == "split":
            return [[p % 2, p - p % 2] for p in parts], "fixed"
        raise ValueError("unknown physical carry schedule")

    packing = descriptor["packing"]
    if packing not in ("fixed", "compact"):
        raise ValueError("packing must be fixed or compact")
    rows = descriptor["chunk_shifts"]
    if type(rows) is not list or len(rows) != len(parts):
        raise ValueError("expected shifts for the low and high chunks")
    for row, part in zip(rows, parts):
        if type(row) is not list or not 1 <= len(row) <= 4:
            raise ValueError("each chunk requires one to four stages")
        if any(type(v) is not int or not -31 <= v <= 31 for v in row):
            raise ValueError("stage shifts must be integers from -31 through 31")
        if sum(row) != part:
            raise ValueError("stage translations do not implement the chunk addend")
    return rows, packing


def compile_carry_pilot(descriptor):
    """Compile the fixed CQ-Add-8 native boundary to disjoint rectangular bit planes.

    Each layer in swap_layers takes three NN CX ticks. Every unused site idles.
    Plane j starts at (0, y_offset+j*height) and uses row-major local indices.
    """
    commands, packing = _carry_pilot_commands(descriptor)
    command = descriptor["addend"]
    stage_rounds = max(mesh_layout(m)["swap_rounds"] for m, _ in _PILOT_DIGITS)
    regions = []
    y = 0
    for chunk, width in enumerate(_PILOT_WIDTHS):
        part = command % (1 << width)
        command >>= width
        pieces = commands[chunk]
        for prime, code in _PILOT_DIGITS:
            mesh = mesh_layout(prime)
            block = profile(polynomial_digit(prime)["symbol_qubits"], code)
            layers, shifts = [], []
            for piece in pieces:
                shift = physical_shift(prime, piece)
                route = mesh_route(prime, shift)
                verify_mesh(prime, shift, route)
                shifts.append(shift)
                if packing == "fixed":
                    layers.extend(route)
                    layers.extend([[] for _ in range(stage_rounds - len(route))])
                else:
                    layers.extend(layer for layer in route if layer)
            net_shift = sum(shifts) % prime
            verify_translation(prime, part, [(j + net_shift) % prime for j in range(prime)])
            regions.append(dict(chunk=chunk, prime=prime, code=code, planes=block["n"],
                                width=mesh["width"], height=mesh["height"], y_offset=y,
                                placement=mesh["placement"], swap_layers=layers))
            y += mesh["height"] * block["n"]
    deadline = max(len(region["swap_layers"]) for region in regions)
    for region in regions:
        layers = region["swap_layers"]
        layers.extend([[] for _ in range(deadline - len(layers))])
    return dict(schema="runway-square-mesh-1", swap_decomposition="CX(a,b),CX(b,a),CX(a,b)",
                unused_occupied_sites="idle", regions=regions)


def certify_carry_pilot(descriptor, *, digits=28):
    """Rebuild the native nine-bit word, installed routing, fault and cost ledgers.

    digits controls outward rounding in the moment bound. It is organizer-selected.
    The top input bit is zero. All outputs use the same fixed flagged native recovery.
    """
    if type(digits) is not int or digits < 28:
        raise ValueError("carry pilot requires at least 28 outward decimal places")
    layout = compile_carry_pilot(descriptor)
    capacity = prod(m for m, _ in _PILOT_DIGITS)
    required = 2 * _PILOT_HEIGHT * (2**max(_PILOT_WIDTHS) + 1) - 3
    if capacity < required:
        raise ValueError("insufficient CRT capacity for lifted and translated labels")
    depth = 3 * len(layout["regions"][0]["swap_layers"])
    qubits, cx = 0, 0
    fault = Fraction()
    ledger = []
    for region in layout["regions"]:
        prime = region["prime"]
        layers = region["swap_layers"]
        if 3 * len(layers) != depth:
            raise ArithmeticError("uncovered interval in installed physical mesh")
        qubits += region["width"] * region["height"] * region["planes"]
        cx += 3 * sum(map(len, layers)) * region["planes"]
        block = profile(polynomial_digit(prime)["symbol_qubits"], region["code"])
        histogram = sorted(Counter(shared_ticks(prime, layers)).items())
        bound = digit_bound(prime, depth, _PILOT_P, block, histogram, digits=digits)
        fault += Fraction(bound["upper"])
        ledger.append(dict(chunk=region["chunk"], prime=prime, **bound))

    # Sum the individual erasure/error events. Input restriction and fixed decoding
    # can only contract the uniform half-diamond bound on the nine-bit word.
    deficit = 1 - tent_overlap(_PILOT_HEIGHT)**len(_PILOT_WIDTHS)
    intrinsic = deficit + (1 - (1 - deficit)**2) / 2
    upper = min(Fraction(1), intrinsic + fault)
    return dict(profile=descriptor["profile"], input_sha256=digest(descriptor),
                problem="CQ-Add-8-173-carry", boundary="native-runway-4+5-h10000-v1",
                noise_model="IID-Dep", p=str(_PILOT_P), calls=1, target_eps=str(_PILOT_TARGET),
                eps_alg=str(intrinsic), eps_ft_upper=str(min(Fraction(1), fault)),
                eps_total_upper=str(upper), target_met=upper <= _PILOT_TARGET,
                Q_peak=qubits, D_ticks=depth, V_QxD=qubits*depth, V_active=2*cx,
                compiled_cx=cx, compiled_idles=qubits*depth-2*cx,
                schedule_sha256=digest(layout), rounding_digits=digits, digit_bounds=ledger,
                premises=["Organizer supplies the coherent fixed 9-bit runway encoding of (x,0), low bit first.",
                          "Fixed ideal mathematical CSS, polynomial-digit and flagged runway recovery at output.",
                          "Independent Bernoulli faults at each occupied CX or idle, rate at most 1/10000; arbitrary local Pauli labels.",
                          "Planar nearest-neighbor CX takes one tick. Idle sites occupy the full deadline."])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    descriptor = json.loads(args.spec.read_text())
    result = certify_carry_pilot(descriptor) if "profile" in descriptor else certify(descriptor)
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            raise SystemExit("runway adder receipt mismatch")
        print("Verified runway adder receipt")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
