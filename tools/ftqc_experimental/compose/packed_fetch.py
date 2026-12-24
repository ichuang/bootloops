"""End-to-end physical bound for a named packed-memory fetch and its carry consumer."""

from fractions import Fraction
from itertools import product

from ftqc_codes.bch_address import bch_address, check_read_support
from ftqc_experimental.decoders.rail_shift_bound import rail_shift_bound
from ftqc_experimental.gadgets.bch_fetch_tape import (
    FIRST_MEMORY,
    WIDTH,
    fetch_geometry,
    fetch_tape,
    verify_fetch_tape,
)
from ftqc_experimental.uncompute.rail_shift import verify_workload_prefix
from ftqc_compose.__main__ import digest
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import sci


def packed_fetch_result(spec):
    fields(spec, "kind", "width", "levels", "p", "target")
    if spec["kind"] != "packed-fetch" or type(spec["width"]) is not int or not 5 <= spec["width"] <= 512:
        raise ValueError("packed-fetch requires width 5 through 512")
    width = spec["width"]
    p, target = probability(spec["p"]), probability(spec["target"])
    address = bch_address()
    check_read_support(address["n"],address["radius"],3,address["support"])
    if len(address["support"]) != WIDTH-FIRST_MEMORY:
        raise ValueError("address does not fit the physical memory interface")
    untouched = address["n"]-len(address["support"])
    scratch = width-2
    # Six bits in the receiving labels and one binary borrower. The fetched
    # x3 is among the remaining data/scratch slots in packed memory.
    occupied_slots = width+scratch-7
    if occupied_slots > address["k"]:
        raise ValueError("packed workload exceeds the BCH logical capacity")
    cases = []
    idle_by_depth = {}
    for bits in product(range(2),repeat=3):
        tape = fetch_tape(bits)
        signed = verify_fetch_tape(bits,tape)
        compiler = verify_workload_prefix(width,bits)
        active = rail_shift_bound(tape,p,spec["levels"],WIDTH)
        depth = active["depth"]
        if depth not in idle_by_depth:
            idle = rail_shift_bound([[[("I",0)] for _ in range(depth)]],p,spec["levels"],1)
            idle_by_depth[depth] = str(min(Fraction(1),untouched*Fraction(idle["upper"])))
        upper = min(Fraction(1),Fraction(active["upper"])+Fraction(idle_by_depth[depth]))
        copies = active["coordinates"]
        qubits = active["physical_qubits"]+untouched*copies
        cases.append(dict(constants=list(bits), compiler=compiler, tape_sha256=digest(tape),
                          signed_action=signed, fault_evidence_sha256=digest(active),
                          active_upper=active["upper"], idle_upper=idle_by_depth[depth],
                          upper=str(upper), upper_sci=sci(upper,6), depth=depth,
                          physical_qubits=qubits, qubit_ticks=qubits*depth,
                          physical_locations=active["physical_locations"]+untouched*copies*depth))
    worst = max(cases,key=lambda case: Fraction(case["upper"]))
    return dict(status="conditional",scope="packed x3 fetch and first three forward carries",
                width=width, scratch=scratch, packed_workload_slots=occupied_slots, address=address,
                active_geometry=fetch_geometry(), memory_tile_indices=list(range(FIRST_MEMORY,WIDTH)),
                memory_coordinate_binding="sorted address support paired in order with memory_tile_indices",
                unaddressed_memory_sites=untouched, inner_levels=spec["levels"],
                receiver="independent six-bit one-hot label with Fourier carry target; separate dirty binary borrower",
                packed_slot_assignment="x3 at slot 3; remaining packed workload wires in increasing compiler ID order on remaining slots",
                entry="ideal fixed encoded joint input; arbitrary reference and other BCH logical slots",
                exit="return all raw BCH coordinates and borrower, outer ideal decoding and rail sector flag",
                internal_recovery=False, full_adder_certified=False, p=str(p), target=str(target),
                cases=cases, limiting_active_evidence=rail_shift_bound(fetch_tape(worst["constants"]),p,spec["levels"],WIDTH),
                worst_constants=worst["constants"], upper=worst["upper"], upper_sci=worst["upper_sci"],
                max_physical_qubits=max(r["physical_qubits"] for r in cases),
                max_depth=max(r["depth"] for r in cases),max_qubit_ticks=max(r["qubit_ticks"] for r in cases),
                target_achieved=Fraction(worst["upper"]) < target)
