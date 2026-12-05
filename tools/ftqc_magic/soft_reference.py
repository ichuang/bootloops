"""Sharp iid fault-weight enclosures for the Wan–Zapirain SOFT reference readout."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path

from ftqc_decoders.decimal_bounds import (
    fraction_to_outward_strs,
    parse_exact_probability,
)


UPSTREAM = "332bc0481843ebc9718e152e92f5ee10f8f0b148"
# The first file holds subset sums. The second identifies the circuit on which
# the authors evaluated their ideal endpoint. Only the first is consumed here.
PINS = {
    3: (
        "c531d70808b2c8485b812a5d2234cdbba87d066ed7651c07ea61cee43ab97d5c",
        "094ae095e249c90ac7b0cf82ef187afdf634a0ef8a82331a81b4b9100a902798",
    ),
    5: (
        "6d2063aad96d8921575dda96fa0df74e49b5ef56182efe2dbc94900017974411",
        "859d925c74712efaae8bab1d944f9e5be4e042e226eeafcc6d7bef9d6fbfbae5",
    ),
}


def enclose_weights(n, accepted, wrong, p):
    """Return A_lo, A_hi, (B/A)_lo, (B/A)_hi, omitted binomial mass.

    The coefficient at k is summed over k-subsets and averaged over labels.
    Each unknown history can reject, accept correctly, or accept wrongly.
    The two extremes of the conditional error assign all omitted mass to a
    single accepted outcome. The bounds thus use the joint law B <= A.
    """
    if type(n) is not int or not (0 < len(accepted) == len(wrong) <= n + 1):
        raise ValueError("invalid fault-weight dimensions")
    p = parse_exact_probability(p)
    # Factor out the common (1-p) power once to avoid repeated large powers.
    kmax = len(accepted) - 1
    powers = [(1 - p) ** (kmax - k) * p**k for k in range(kmax + 1)]
    scale = (1 - p) ** (n - kmax)
    a = b = represented = Fraction(0)
    for k, (ak, bk, weight) in enumerate(zip(accepted, wrong, powers)):
        count = comb(n, k)
        if not (0 <= bk <= ak <= count):
            raise ValueError(f"inconsistent accepted and wrong masses at weight {k}")
        a += ak * weight
        b += bk * weight
        represented += count * weight
    a *= scale
    b *= scale
    tail = 1 - represented * scale
    if a <= 0:
        raise ValueError("positive acceptance has not been established")
    return a, a + tail, b / (a + tail), (b + tail) / (a + tail), tail


def reference_receipt(spec):
    """Replay immutable reference data. This receipt has no delivery port."""
    if (
        set(spec) != {"kind", "distance", "p", "order"}
        or spec["kind"] != "soft-reference"
    ):
        raise ValueError("expected kind, distance, p, order for a SOFT reference")
    d, order = spec["distance"], spec["order"]
    if type(d) is not int or d not in PINS:
        raise ValueError("SOFT distance must be 3 or 5")
    if type(order) is not int or not 0 <= order <= 10:
        raise ValueError("order must be an integer from 0 to 10")
    p = parse_exact_probability(spec["p"])
    packed = (Path(__file__).with_name("wan_zapirain") / f"d{d}.json").read_bytes()
    digest, circuit_digest = PINS[d]
    if hashlib.sha256(packed).hexdigest() != digest:
        raise ValueError("changed Wan–Zapirain coefficient artifact")
    data = json.loads(packed)
    n = data["retained_physical_locations"]
    raw = data["raw_coefficients"]
    a, b = ([Fraction(v) for v in raw[key][: order + 1]] for key in ("A", "B"))
    alo, ahi, elo, ehi, tail = enclose_weights(n, a, b, p)

    def interval(lo, hi):
        return [
            fraction_to_outward_strs(lo, 45)[0],
            fraction_to_outward_strs(hi, 45)[1],
        ]

    return {
        "schema": "ftqc-soft-reference-1",
        "upstream_commit": UPSTREAM,
        "series_sha256": digest,
        "reference_circuit_sha256": circuit_digest,
        "endpoint": "accepted SOFT ideal terminal checks and logical readout",
        "noise": "independent common-rate source locations with released label laws",
        "scope": "conditional on the released circuit-to-weight calculation",
        "closed_box_eligible": False,
        "distance": d,
        "p": str(p),
        "order": order,
        "raw_locations": data["raw_source_locations"],
        "retained_locations": n,
        "acceptance_interval": interval(alo, ahi),
        "conditional_wrong_interval": interval(elo, ehi),
        "omitted_mass_interval": interval(tail, tail),
    }
