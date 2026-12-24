"""Replay every distinct shift of a polynomial CRT adder on its fixed two-pass meshes."""

import argparse
from functools import lru_cache
from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path

from ftqc_codes.polynomial_digit import physical_shift, polynomial_digit, verify_translation
from .crt_audit import _encoded
from ftqc_gadgets.cyclic_mesh import mesh_layout, mesh_route, verify_mesh


def audit_primes(width, padding_bits, first_prime):
    """Use consecutive odd primes from first_prime up to the CRT capacity guard."""
    if (type(width) is not int or not 1 <= width <= 1024 or
            type(padding_bits) is not int or not 0 <= padding_bits <= 256):
        raise ValueError("invalid CRT width or padding")
    polynomial_digit(first_prime)
    target = ((1 << padding_bits)+1) << width
    primes = []
    value, p = 1, first_prime
    while value < target:
        if all(p % q for q in range(3, isqrt(p)+1, 2)):
            value *= p
            primes.append(p)
        p += 2
    return primes


@lru_cache(maxsize=512)
def audit_modulus(p):
    digit = polynomial_digit(p)
    fixed = mesh_layout(p)
    placement = fixed["placement"]
    logical_at = {site: j for j, site in enumerate(placement)}
    route_digest, dummies_digest = sha256(), sha256()
    shifts = []
    minimum, maximum = None, 0
    for addend in range(p):
        shift = physical_shift(p, addend)
        shifts.append(shift)
        route = mesh_route(p, shift)
        result = verify_mesh(p, shift, route)
        # Reverse token tracing directly supplies the destination of each source.
        # Check the physical list against the polynomial action on this addend.
        destinations = list(range(fixed["physical_sites"]))
        for matching in reversed(route):
            for a, b in matching:
                destinations[a], destinations[b] = destinations[b], destinations[a]
        verify_translation(p, addend, [logical_at[destinations[site]] for site in placement])
        if result["placement"] != fixed["placement"] or result["depth"] != fixed["depth"]:
            raise ArithmeticError("addend changed the fixed placement or deadline")
        minimum = result["swaps"] if minimum is None else min(minimum, result["swaps"])
        maximum = max(maximum, result["swaps"])
        route_digest.update(_encoded([addend, shift, route]) + b"\n")
        dummies_digest.update(_encoded([addend, result["dummy_sources"]]) + b"\n")
    if sorted(shifts) != list(range(p)):
        raise ArithmeticError("logical addends do not exhaust physical shifts")
    area, depth = fixed["physical_sites"], fixed["depth"]
    return dict(p=p, logical_shifts=p, indexed_sites=p, physical_sites=area, width=fixed["width"],
                height=fixed["height"], depth=depth, padding_sites=area-p,
                symbol_qubits=digit["symbol_qubits"], basis_columns_checked=p*area,
                indexed_columns_checked=p*p, dummy_columns_checked=p*(area-p),
                min_swaps=minimum, max_swaps=maximum,
                min_locations=area*depth-3*maximum, max_locations=area*depth-3*minimum,
                placement_sha256=sha256(_encoded(fixed["placement"])).hexdigest(),
                route_stream_sha256=route_digest.hexdigest(),
                dummy_permutation_stream_sha256=dummies_digest.hexdigest())


def audit_result(width=512, padding_bits=36, first_prime=79):
    primes = audit_primes(width, padding_bits, first_prime)
    rows = [audit_modulus(p) for p in primes]
    return dict(schema="ftqc_polynomial_mesh_routes-1", width=width, padding_bits=padding_bits,
                first_prime=first_prime, primes=primes, capacity=prod(primes),
                capacity_guard=((1 << padding_bits)+1) << width, digit_count=len(rows),
                known_addends_covered=1 << width, distinct_shifts=sum(primes),
                indexed_sites=sum(primes), mesh_sites=sum(r["physical_sites"] for r in rows),
                binary_sites_per_code_coordinate=sum(r["physical_sites"]*r["symbol_qubits"] for r in rows),
                padding_sites=sum(r["padding_sites"] for r in rows),
                parallel_deadline=max(r["depth"] for r in rows),
                basis_columns_checked=sum(r["basis_columns_checked"] for r in rows),
                indexed_columns_checked=sum(r["indexed_columns_checked"] for r in rows),
                dummy_columns_checked=sum(r["dummy_columns_checked"] for r in rows),
                digest_format="compact sorted ASCII JSON then LF in logical addend order; "
                              "route record [logical addend, physical shift, swap matchings], "
                              "dummy record [logical addend, sources in sorted output dummy order]",
                prime_evidence_sha256=sha256(_encoded(rows)).hexdigest(), digit_audits=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width", type=int, default=512)
    parser.add_argument("--padding-bits", type=int, default=36)
    parser.add_argument("--first-prime", type=int, default=79)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("-o", "--output", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = audit_result(args.width, args.padding_bits, args.first_prime)
    if args.verify:
        if _encoded(json.loads(args.verify.read_text())) != _encoded(result):
            parser.exit(2, "polynomial route audit differs from full replay\n")
        print(f"Verified {result['distinct_shifts']} physical shifts across {result['digit_count']} primes")
    else:
        encoded = json.dumps(result, sort_keys=True, indent=2) + "\n"
        if args.output:
            args.output.write_text(encoded)
        else:
            print(encoded, end="")


if __name__ == "__main__":
    main()
