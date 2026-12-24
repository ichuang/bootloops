"""Carry pair followed by an online degree-changing Bell transfer."""

from fractions import Fraction

from ftqc_experimental.gadgets.graded_teleport import MAX_SERVICE_TICKS, dirty_upper, teleport_result
from .carry_handoff import _ceil_probability, _recover, handoff_result
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import sci


def relay_result(spec):
    """Return a joint bound at the external decoded five-block and spectator interface."""
    required = ("kind", "constants", "primitive", "levels", "spectators", "p", "target", "service_ticks")
    fields(spec, *required, *(key for key in ("schedule", "apply_frame") if key in spec))
    if spec["kind"] != "carry-relay":
        raise ValueError("expected carry-relay")
    requested_wait = spec["service_ticks"]
    lookup = requested_wait == "lookup"
    if not lookup and (type(requested_wait) is not int or not 0 <= requested_wait <= MAX_SERVICE_TICKS):
        raise ValueError(f"use lookup or an integer in 0..{MAX_SERVICE_TICKS} for declared service ticks")
    apply_frame = spec.get("apply_frame", False)
    if type(apply_frame) is not bool or (apply_frame and requested_wait == 0):
        raise ValueError("applying the frame requires positive declared service latency")
    levels = spec["levels"]
    if not isinstance(levels, list) or not 1 <= len(levels) <= 8 or any(level != levels[0] for level in levels):
        raise ValueError("carry-relay requires one through eight identical inner-to-outer levels")

    # The pair checker verifies both noiseless stage maps and transports the
    # physical source IDs through both stages. Its terminal decoded bound is
    # deliberately unused at this internal interface.
    pair_spec = {k: v for k, v in spec.items() if k not in ("service_ticks", "apply_frame")}
    pair_spec["kind"] = "carry-handoff"
    pair = handoff_result(pair_spec)
    p, target = probability(spec["p"]), probability(spec["target"])
    profile = pair["levels"][0]
    m = profile["m"]
    degrees = profile["degrees"]
    controller = None
    if lookup:
        from ftqc_experimental.decoders.carry_readout import readout_service
        controller = readout_service(m, degrees[4], len(levels))
        wait = controller["ticks_with_broadcast" if apply_frame else "ticks"]
        service = "timed classical minimum-weight readout controller"
    else:
        wait = requested_wait
        service = ("frame record at output, external processing" if wait == 0 else
                   "conditional on user-specified latency of ideal frame processing and any pulse distribution")
    old = pair["output_sources"][4]
    old_rates = {axis: 1 - (1 - p)**len(old[axis]) for axis in ("X", "Z")}
    bell = teleport_result(dict(kind="graded-teleport", m=m, low_degree=degrees[0],
                                high_degree=degrees[4], levels=len(levels), physical_p=str(p),
                                old_x_cell=old_rates["X"], old_z_cell=old_rates["Z"],
                                service_ticks=wait, apply_frame=apply_frame))

    # Four original active blocks remain on sites 0..3. They and every
    # spectator accumulate one new noisy idle per connector or service tick.
    held = []
    held_upper = Fraction(0)
    spectator_count = spec["spectators"]
    for wire in range(4 + bool(spectator_count)):
        spectator = wire == 4
        degree = degrees[0] if spectator else degrees[wire]
        multiplicity = spectator_count if spectator else 1
        for axis in ("X", "Z"):
            initial = pair["depth"] if spectator else len(pair["output_sources"][wire][axis])
            locations = initial + bell["ticks"]
            q = _ceil_probability(dirty_upper(p, locations))
            path = [str(q)]
            logical_degree = degree if axis == "X" else m - 1 - degree
            for _ in levels:
                q = _recover(m, logical_degree, q)
                path.append(str(q))
            held_upper += multiplicity*q
            held.append(dict(wire="spectator" if spectator else wire, axis=axis, multiplicity=multiplicity,
                             pair_sources=initial, extra_idles=bell["ticks"], leaf_sources=locations,
                             upper_by_level=path))

    upper = min(Fraction(1), held_upper + Fraction(bell["upper"]))
    coordinates = bell["coordinates"]
    held_qubits = (4 + spectator_count)*coordinates
    connector_occupied = held_qubits*bell["ticks"] + bell["occupied_qubit_ticks"]
    peak = held_qubits + bell["physical_qubits"]
    depth = pair["depth"] + bell["ticks"]
    return dict(
        status="conditional", scope="two carry stages, one physical high-to-low Bell relay, and held blocks",
        input_boundary="ideal encoded data in the clear frame, arbitrary reference",
        noise=pair["noise"], constants=spec["constants"],
        levels=levels, p=str(p), spectators=spectator_count, primitive=spec["primitive"],
        supply="two ideally encoded independent ancilla blocks delivered just in time at the first Bell tick",
        supply_states=["degree-r |+>", "degree-3r |0>"], supply_factory_included=False,
        pair_tape=pair["physical_cell_tape"], carry_cut_sources=pair["cut_sources"],
        pair_output_sources=pair["output_sources"], old_wire=4,
        old_cell_upper={axis: str(q) for axis, q in old_rates.items()}, teleport=bell,
        coordinate_layout=dict(pair_sites=[0, 1, 2, 3, 4], bell_sites_low_high_old=[6, 5, 4],
                               output_sites=[0, 1, 2, 3, 6]),
        held_sectors=held, held_upper=str(min(Fraction(1), held_upper)),
        remaining_output_degrees=[*degrees[:4], degrees[0]], wrong_frame_upper=bell["wrong_frame_upper"],
        output_cell_upper=bell["output_cell_upper"], physical_output_has_residual_marks=True,
        frame_service=service, requested_service=requested_wait, classical_controller=controller,
        service_ticks=wait, apply_frame=apply_frame, internal_recovery=False, full_adder_certified=False,
        output_boundary=("external ideal CSS decoding following physical frame pulses" if apply_frame else
                         "external ideal CSS decoding with Bell record interpreted in the output frame"),
        metric="half diamond distance", upper=str(upper), upper_sci=sci(upper, 6),
        target=str(target), target_achieved=upper < target, coordinates=coordinates,
        pair_depth=pair["depth"], connector_depth=bell["ticks"], depth=depth,
        quantum_cost_scope="online quantum register, excluding ideal ancilla preparation and classical hardware",
        physical_qubits=peak, occupied_qubit_ticks=pair["qubit_ticks"] + connector_occupied,
        qubit_ticks=peak*depth,
        physical_locations=pair["physical_locations"] + held_qubits*bell["ticks"] + bell["physical_locations"],
    )
