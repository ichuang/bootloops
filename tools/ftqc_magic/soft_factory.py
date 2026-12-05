"""Physically replay SOFT d3 and two single-qubit factories cut before readout."""

from fractions import Fraction
import hashlib
from pathlib import Path

from ftqc_decoders.decimal_bounds import (
    fraction_to_outward_strs,
    parse_exact_probability,
)

from .certify import canonical_json_sha256
from .delivery import sqrt_upper

# Each tuple binds the prefix, physical decoder, wire order and offline
# readout. Coordinates in these files occupy 15 sites on the square grid.
CIRCUITS = {
    "reference": (
        "clifft_d3_p001.stim",
        "094ae095e249c90ac7b0cf82ef187afdf634a0ef8a82331a81b4b9100a902798",
        39,
    ),
    "decode": (
        "decoded-d3.stim",
        "d848225cf1c1e8f6b6bde51d65d118937ed3e2358f5681248a49b12a5824d7b9",
        83,
    ),
    "puncture": (
        "punctured-d3.stim",
        "32fab368aa19a971e68852e409845f2439efae5994da29a44265b712cdfca822",
        40,
    ),
}


def _ratio(value):
    # Portable even for numerators exceeding Python's decimal string limit.
    return [hex(value.numerator), hex(value.denominator)]


def d3_receipt(spec):
    fields = {"kind", "circuit", "p"}
    if (
        set(spec) != fields
        or spec["kind"] != "soft-d3"
        or spec["circuit"] not in (*CIRCUITS, "decode-twirled", "puncture-twirled")
    ):
        raise ValueError("expected kind=soft-d3, a supported circuit and p")
    try:
        from .soft_pauli import exact_point
    except ModuleNotFoundError as exc:
        if exc.name == "numpy":
            raise ValueError("physical SOFT d3 replay requires NumPy") from exc
        raise
    name = spec["circuit"]
    twirled = name.endswith("-twirled")
    filename, digest, ticks = CIRCUITS[name.removesuffix("-twirled")]
    path = Path(__file__).with_name("wan_zapirain") / filename
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("SOFT circuit hash mismatch")
    p = parse_exact_probability(spec["p"])
    acceptance, bad = exact_point(path, p)
    if acceptance == 0:
        raise ValueError("zero acceptance precludes a conditional state")
    error = bad / acceptance
    if twirled:
        # A fresh RX followed by MZ supplies an independent uniform bit,
        # including symmetric preparation/readout flips. On the output use
        # I,I or X,S. SX fixes |T> and negates Z|T> up to one common phase.
        # All four output slots carry the same covariant depolarizing channel.
        error = (1 - (1 - 2 * error) * (1 - 4 * p / 3) ** 4) / 2
        bad = acceptance * error
        ticks += 4
    result = dict(
        schema="ftqc-soft-d3-1",
        circuit=name,
        circuit_sha256=digest,
        physical_p=str(p),
        noise="independent circuit locations, specified Pauli label laws",
        acceptance_hex=_ratio(acceptance),
        joint_wrong_hex=_ratio(bad),
        conditional_wrong_interval=fraction_to_outward_strs(error, 40),
        acceptance_interval=fraction_to_outward_strs(acceptance, 40),
        endpoint="ideal terminal code and logical readout",
        output=None,
    )
    if name != "reference":
        # Characterize the actual bare wire by its overlap with T. The ideal
        # T† and MX in the file are an evaluation observable on that wire.
        result.update(
            endpoint="bare physical T before the ideal diagnostic",
            output={
                "physical_wire": 7,
                "sites_reserved": 15,
                "attempt_ticks": ticks,
                "herald": "all physical checks and six decoder readouts positive",
                "frame": "canonical-positive",
                "twirl": [
                    "RX coin at 3; idle 7",
                    "MZ coin; idle 7",
                    "conditional X or idle at 7",
                    "conditional S or idle at 7",
                ]
                if twirled
                else None,
                "encoding": "physical single qubit",
                "accepted_state_trace_distance_upper": fraction_to_outward_strs(
                    error, 40
                )[1]
                if twirled
                else str(sqrt_upper(error)),
                "ideal_injected_Z_probability_hex": _ratio(error),
                "surface_delivery": False,
            },
        )
    return result


def d3_delivery(spec, receipt):
    if spec.get("circuit") == "reference":
        raise ValueError("SOFT reference terminal readout has no delivery port")
    rebuilt = d3_receipt(spec)
    if canonical_json_sha256(rebuilt) != canonical_json_sha256(receipt):
        raise ValueError("SOFT d3 output differs from physical replay")
    port = rebuilt["output"]
    # Generic consumers may use the state bound. The ideal-injection theorem
    # applies only after summing the two corrected injection outcomes.
    acceptance = Fraction(*(int(v, 16) for v in rebuilt["acceptance_hex"]))
    bad = Fraction(*(int(v, 16) for v in rebuilt["joint_wrong_hex"]))
    twirled = port["twirl"] is not None
    error = bad / acceptance
    unit_cost = port["sites_reserved"] * port["attempt_ticks"]
    return dict(
        schema="ftqc-magic-delivery-1",
        producer=dict(
            spec_sha256=canonical_json_sha256(spec),
            receipt_sha256=canonical_json_sha256(receipt),
            source_sha256=rebuilt["circuit_sha256"],
        ),
        state="T",
        groups=[[0]],
        resource_wires=1,
        phases=[0, 1],
        modulus=8,
        frame="canonical-positive",
        wire_order="little-endian",
        states_per_batch=1,
        native_output_count=1,
        correlation="INDEPENDENT_SINGLE",
        law="exact-accepted-Z" if twirled else "state-bound-only",
        acceptance_rule=port["herald"],
        acceptance_lower=str(acceptance),
        acceptance_exact=True,
        conditional_infidelity_upper=rebuilt["conditional_wrong_interval"][1],
        conditional_trace_distance_upper=port["accepted_state_trace_distance_upper"],
        accepted_bad_mass_upper=fraction_to_outward_strs(
            Fraction(*(int(v, 16) for v in rebuilt["joint_wrong_hex"])), 40
        )[1],
        accepted_z_mass={"0": str(acceptance - bad), "1": str(bad)}
        if twirled
        else None,
        conditional_z_mass={"0": str(1 - error), "1": str(error)} if twirled else None,
        active_qubits=port["sites_reserved"],
        expected_wire_ticks_per_batch_upper=str(unit_cost / acceptance),
        expected_wire_ticks_per_state_upper=str(unit_cost / acceptance),
        expected_wire_ticks_per_output_upper=str(unit_cost / acceptance),
        accepted_fault_witness=None,
        distance=None,
        leading_count=None,
        producer_clifford_corrections={},
        physical_port=port,
        premises=[
            "Fresh independent preparations and faults on disjoint attempts.",
            "Bare wire at the last physical tick. Storage, transfer and injection hardware require separate costs.",
        ],
    )
