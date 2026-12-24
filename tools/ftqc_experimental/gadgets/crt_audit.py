"""Exhaust every distinct physical digit rotation in a fixed CRT adder."""

import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from ftqc_experimental.uncompute.crt_coset import coset_plan
from .crt_rotation import rotation_route, verify_rotation


def _encoded(value):
    return json.dumps(value,separators=(",",":"),sort_keys=True).encode("ascii")


@lru_cache(maxsize=256)
def audit_modulus(m):
    if type(m) is not int or m < 2:
        raise ValueError("expected an integer modulus of at least two")
    h = sha256()
    minimum = maximum = None
    for shift in range(m):
        route = rotation_route(m,shift)
        physical = verify_rotation(m,shift,route)
        swaps = physical["swaps"]
        minimum = swaps if minimum is None else min(minimum,swaps)
        maximum = swaps if maximum is None else max(maximum,swaps)
        h.update(_encoded(route))
        h.update(b"\n")
    total = physical["qubit_ticks"]
    return dict(modulus=m,shift_cases=m,physical_sites=physical["physical_sites"],
                verified_columns=m*physical["physical_sites"],depth=physical["depth"],
                min_swaps=minimum,max_swaps=maximum,
                min_physical_locations=total-3*maximum,max_physical_locations=total-3*minimum,
                route_stream_sha256=h.hexdigest())


def audit_result(width,padding_bits):
    plan = coset_plan(width,padding_bits)
    rows = [audit_modulus(m) for m in plan["moduli"]]
    return dict(schema="ftqc_crt_routes-1",width=width,padding_bits=padding_bits,
                uniform_known_addends=plan["known_addends_covered"],
                digit_count=len(rows),shift_cases=sum(row["shift_cases"] for row in rows),
                basis_columns_checked=sum(row["verified_columns"] for row in rows),
                parallel_deadline=max(row["depth"] for row in rows),
                rail_encoding="row-major one-hot, fixed padding, square row-column-row mesh",
                digest_format="per modulus: compact ASCII JSON matching lists plus LF, in ascending shift order",
                primes_evidence_sha256=sha256(_encoded(rows)).hexdigest(),
                digit_audits=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width",type=int)
    parser.add_argument("padding_bits",type=int)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("-o","--output",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = audit_result(args.width,args.padding_bits)
    if args.verify:
        if _encoded(json.loads(args.verify.read_text())) != _encoded(result):
            parser.exit(2,"CRT rotation audit differs from full replay\n")
        print(f"verified {result['shift_cases']} digit rotations")
        return
    payload = json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload,end="")


if __name__ == "__main__":
    main()
