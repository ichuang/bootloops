"""Bind three physical carries, their receiving data port, and the reserved workload."""

from fractions import Fraction
from itertools import product

from ftqc_experimental.codes.concatenated_idle import shift_memory
from ftqc_experimental.decoders.rail_shift_bound import rail_shift_bound
from ftqc_experimental.gadgets.folded_rail_shift import (
    folded_geometry,
    folded_shift_tape,
    verify_folded_shift_tape,
)
from ftqc_experimental.gadgets.rail_shift_tape import geometry, shift_tape, verify_shift_tape
from ftqc_experimental.uncompute.carry_workload import workload_result
from ftqc_experimental.uncompute.rail_shift import (
    verify_folded_logical_shift,
    verify_logical_shift,
    verify_workload_prefix,
)
from ftqc_compose.__main__ import digest
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import sci


def shift_result(spec):
    fields(spec, "kind", "width", "handoff", "levels", "p", "target", "idle_budget")
    if spec["kind"] != "rail-window-shift":
        raise ValueError("expected rail-window-shift")
    width = spec["width"]
    if type(width) is not int or not 5 <= width <= 512:
        raise ValueError("three forward carries require width 5 through 512")
    p, target, budget = (probability(spec[k]) for k in ("p","target","idle_budget"))
    if budget <= 0:
        raise ValueError("idle_budget must be positive")

    if spec["handoff"] == "folded":
        layout, build, physical, logical = (folded_geometry(), folded_shift_tape,
                                             verify_folded_shift_tape, verify_folded_logical_shift)
        receiver = "binary borrower and independent four-rail (next data, Fourier target) register"
        cuts = ["carry1","carry2","exchange","local carry3","return"]
    elif spec["handoff"] == "fourier-borrow":
        layout, build, physical, logical = geometry(), shift_tape, verify_shift_tape, verify_logical_shift
        receiver = "eight rails encoding borrower, next data and target with Fourier borrower and target"
        cuts = ["carry1","carry2","prebias","load","local carry3","unload"]
    else:
        raise ValueError("choose folded or fourier-borrow")

    # Only the peak scratch count is used from the arithmetic compiler. Its
    # graded placement screen is unrelated to these rail encodings.
    study = workload_result(dict(kind="carry-workload", width=width, base_degree=1, m=4))
    scratch = study["arithmetic"]["clean_scratch_peak"]
    spectators = width + scratch - 8
    cases, memories = [], {}
    for bits in product(range(2), repeat=3):
        tape = build(bits)
        wire_map = verify_workload_prefix(width, bits)
        signed = physical(bits, tape)
        decoded = logical(bits, tape)
        active = rail_shift_bound(tape, p, spec["levels"], len(layout))
        depth = active["depth"]
        if depth not in memories:
            memories[depth] = shift_memory(spectators, depth, p, budget)
        memory = memories[depth]
        upper = min(Fraction(1), Fraction(active["upper"]) + Fraction(memory["upper"]))
        qubits = active["physical_qubits"] + memory["physical_qubits"]
        cases.append(dict(constants=list(bits), tape_sha256=digest(tape), compiler=wire_map,
                          physical_cuts=signed, logical_cuts=decoded,
                          active_qubits=active["physical_qubits"], active_upper=active["upper"],
                          active_evidence_sha256=digest(active), memory_depth=depth,
                          upper=str(upper), upper_sci=sci(upper,6), target_achieved=upper < target,
                          physical_qubits=qubits, depth=depth, qubit_ticks=qubits*depth,
                          physical_locations=active["physical_locations"]+memory["physical_locations"]))
    worst = max(cases, key=lambda row: Fraction(row["upper"]))
    # Record the complete sector paths for the limiting case. The other cases
    # bind their evidence hashes to the same deterministic tape and decoder.
    active_worst = rail_shift_bound(build(worst["constants"]), p, spec["levels"], len(layout))
    return dict(status="conditional", scope="three consecutive forward carries in the constant-adder workload",
                width=width, logical_ports=width+scratch, data_ports=width, scratch_ports=scratch,
                active_ports=8, spectator_ports=spectators, window_geometry=layout,
                receiver=receiver, handoff=spec["handoff"], cuts=cuts, concatenation=spec["levels"],
                p=str(p), target=str(target), noise="independent elementary indicators; arbitrary local Pauli labels",
                input_boundary="ideally encoded source, receiver and idle memory; arbitrary joint state and reference",
                output_boundary="ideal terminal CSS and memory recovery, inverse rail isometries, flag on invalid rail sector",
                new_data_index=3, restored_borrower_index=4, internal_recovery=False,
                full_adder_certified=False, cases=cases, worst_constants=worst["constants"],
                upper=worst["upper"], upper_sci=worst["upper_sci"],
                target_achieved=all(row["target_achieved"] for row in cases),
                max_physical_qubits=max(row["physical_qubits"] for row in cases),
                max_depth=max(row["depth"] for row in cases), max_qubit_ticks=max(row["qubit_ticks"] for row in cases),
                limiting_active_evidence=active_worst, memory_by_depth={str(d):v for d,v in memories.items()})
