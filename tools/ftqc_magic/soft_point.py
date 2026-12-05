"""Reconstruct the exact d5 reference readout from eight-character modular data."""

from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path

from ftqc_decoders.decimal_bounds import (
    fraction_to_outward_strs,
    parse_exact_probability,
)
from .soft_reference import PINS

POINTS = {
    "1/10000": (
        "p0001",
        "ac45a515ee2354c74756c819376693a2851d7dcd19014c9e304af6473df8dde1",
    ),
    "1/2000": (
        "p0005",
        "a29d13e29d8739c32a7c1caaac33f7dd1fe25f1a3c48f726ead3e0bc6b4cf4e8",
    ),
    "3/4000": (
        "p00075",
        "4331342fad760b5af93d35f037a345ce113b39d823add0d9960dafebc9b542da",
    ),
    "1/1000": (
        "p001",
        "3cf6998858c7b5fb67f647270af788ea97de28b3581c853d68e8710d6d788178",
    ),
    "3/2000": (
        "p0015",
        "669efa1aaa0b0c2b15f5426d49ae614cd8e4cc9309d4b1306f90329aaf26c13e",
    ),
    "1/500": (
        "p002",
        "d5fa5b4b4ce1cf8d0a50ff7d41aeaa4990fabccce9433656a1c4e7ed68502f55",
    ),
}


@lru_cache(maxsize=1024)
def check_proth(q, witness):
    if type(q) is not int or type(witness) is not int or q <= 2 or not q % 2:
        raise ValueError("invalid Proth prime")
    power = (q - 1) & -(q - 1)
    if (q - 1) // power >= power or pow(witness, (q - 1) // 2, q) != q - 1:
        raise ValueError("failed Proth certificate")


def reconstruct(rows, n, denominator):
    """Integer A*D, B*D are in [0,D]. Reserve at least one independent check prime."""
    if not 0 < n < len(rows) or denominator < 1:
        raise ValueError("missing reconstruction or held-out prime")
    a = b = 0
    modulus = 1
    used = set()
    for i, (q, witness, chars) in enumerate(rows):
        check_proth(q, witness)
        if q in used or denominator % q == 0:
            raise ValueError("duplicate prime or noninvertible denominator")
        used.add(q)
        if len(chars) != 8 or any(
            len(c) != 2 or any(type(v) is not int or not 0 <= v < q for v in c)
            for c in chars
        ):
            raise ValueError("invalid character table")
        factor = denominator * pow(8, -1, q) % q
        ra = sum(c[0] for c in chars) * factor % q
        rb = sum(c[1] for c in chars) * factor % q
        if i < n:
            inverse = pow(modulus, -1, q)
            a += modulus * (((ra - a) * inverse) % q)
            b += modulus * (((rb - b) * inverse) % q)
            modulus *= q
        elif a % q != ra or b % q != rb:
            raise ValueError("held-out prime disagrees")
    if modulus <= denominator or not 0 <= b <= a <= denominator or a == 0:
        raise ValueError(
            "insufficient reconstruction height or impossible event masses"
        )
    return Fraction(a, denominator), Fraction(b, denominator)


def point_receipt(spec):
    if set(spec) != {"kind", "p"} or spec["kind"] != "soft-d5-point":
        raise ValueError("expected soft-d5-point and p")
    p = str(parse_exact_probability(spec["p"]))
    if p not in POINTS:
        raise ValueError(
            "no exact d5 point banked at that p; soft-reference supplies an enclosure"
        )
    name, digest = POINTS[p]
    path = Path(__file__).with_name("wan_zapirain") / "points" / (name + ".json.gz")
    data = gzip.decompress(path.read_bytes())
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("changed modular character evidence")
    table = json.loads(data)
    if table["p"] != p or table["circuit_sha256"] != PINS[5][1]:
        raise ValueError("inconsistent physical reference")
    count = table["reconstruction_primes"]
    a, b = reconstruct(table["rows"], count, int(table["denominator_hex"], 16))
    return dict(
        schema="ftqc-soft-d5-point-1",
        p=p,
        endpoint="ideal terminal code and logical measurement",
        closed_box_eligible=False,
        circuit_sha256=table["circuit_sha256"],
        point_artifact_sha256=table["source_sha256"],
        modulus_table_sha256=digest,
        reconstruction_primes=count,
        held_out_primes=len(table["rows"]) - count,
        acceptance_hex=[hex(a.numerator), hex(a.denominator)],
        joint_wrong_hex=[hex(b.numerator), hex(b.denominator)],
        acceptance_interval=fraction_to_outward_strs(a, 45),
        conditional_wrong_interval=fraction_to_outward_strs(b / a, 45),
        evidence="Reconstructed from authenticated physical-response residues under their supplied common denominator.",
    )
