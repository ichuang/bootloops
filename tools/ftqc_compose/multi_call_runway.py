"""Certified K-call (K >= 1) chunked radix-CRT polynomial tent-runway classical-quantum adder.

Extends `runway_adder.py` from K = 1 single-call to K >= 1 back-to-back public calls
`(a^(1), ..., a^(K))` without intermediate decoding or re-encoding:

  1. Exact K-carry tent overlap:
     For K calls, the cumulative carry out of chunk `m` satisfies `0 <= c_m <= K`.
     On tent weights `w = (1, 2, ..., H, H-1, ..., 1)` with `H >= K`, the exact
     inner product `<tent_H | shift_c(tent_H)>` satisfies for all `0 <= c <= H`:
       `norm(H) = H * (2 * H^2 + 1) // 3`
       `dot(H, c) = norm(H) - c^2 * H + c * (c^2 - 1) // 2`
     which is strictly decreasing in `c`, attaining its minimum at `c = K`.

  2. Exact K-call CRT guard capacity:
     Starting with offset `2*H - 2`, minimum label is `0`, and after K calls
     (`sum_s a^(s)_m <= K * (R_m - 1)`), maximum unreduced label is:
       `2 * H * (R_m + 1) + (K - 1) * R_m - (K + 3)`
     so `prod(moduli) >= 2 * H * ((1 << max(widths)) + 1) + (K - 1) * (1 << max(widths)) - (K + 2)`
     strictly prevents modular wrap-around across all K calls.

  3. Exact K-call physical mesh bound:
     Over K consecutive calls of depth `D` (`K * D` total ticks), each line undergoes
     K routed permutations. By majorization of sorted shared-tick vectors, the K-call
     sorted shared-tick histogram is dominated by `[(K * sh, cnt) for sh, cnt in route_envelope(m)]`,
     evaluated directly via `runway_symbols.digit_bound` at total depth `K * D`.
"""

from __future__ import annotations

from fractions import Fraction
from math import prod

from ftqc_codes.polynomial_digit import physical_shift, polynomial_digit, verify_translation
from ftqc_compose.__main__ import digest
from ftqc_compose.stochastic import probability
from ftqc_compose.tails import sci
from ftqc_decoders.runway_symbols import digit_bound, profile, route_envelope
from ftqc_gadgets.cyclic_mesh import mesh_layout, mesh_route, verify_mesh


def tent_overlap_k(height: int, carry: int) -> Fraction:
    """Exact inner product `<tent_H | shift_carry(tent_H)>` for `0 <= carry <= height`."""
    if type(height) is not int or height < 1:
        raise ValueError("expected positive integral tent height")
    if type(carry) is not int or not (0 <= carry <= height):
        raise ValueError("expected integral carry in 0..height")
    norm = height * (2 * height * height + 1) // 3
    loss = carry * carry * height - (carry * (carry * carry - 1)) // 2
    return Fraction(norm - loss, norm)


def certify_multi_call_runway(spec: dict) -> dict:
    if spec.get("kind") == "multi-call-runway-adder":
        spec = {k: v for k, v in spec.items() if k != "kind"}
    expected_keys = {"widths", "height", "digits", "addends", "p", "target"}
    if set(spec) != expected_keys:
        raise ValueError(f"expected fields {sorted(expected_keys)}")
    widths = spec["widths"]
    if not widths or any(type(w) is not int or w < 1 for w in widths):
        raise ValueError("positive integral radix widths required")
    addends = spec["addends"]
    if not isinstance(addends, list) or not addends:
        raise ValueError("non-empty list of K public addends required")
    calls = len(addends)
    height = spec["height"]
    if type(height) is not int or height < calls:
        raise ValueError("tent height must be an integer >= calls")
    total_width = sum(widths)
    for a in addends:
        if type(a) is not int or not (0 <= a < (1 << total_width)):
            raise ValueError("addend outside logical word")

    moduli = [m for m, _ in spec["digits"]]
    if not moduli or len(set(moduli)) != len(moduli):
        raise ValueError("distinct polynomial primes required in each chunk")
    max_r = 1 << max(widths)
    guard = 2 * height * (max_r + 1) + (calls - 1) * max_r - (calls + 2)
    if prod(moduli) < guard:
        raise ValueError("insufficient CRT capacity for K-call translated chunk labels")

    p, target = probability(spec["p"]), probability(spec["target"])
    depth_per_call = max(mesh_layout(m)["depth"] for m in moduli)
    total_depth = calls * depth_per_call

    profiles, digits = {}, []
    qubits_per_chunk = 0
    fault_per_chunk = Fraction(0)
    for m, name in spec["digits"]:
        params = polynomial_digit(m)
        block = profile(params["symbol_qubits"], name)
        key = f"{name}-{params['symbol_qubits']}"
        profiles[key] = block
        mesh = mesh_layout(m)
        env1 = route_envelope(m)
        env_k = tuple((calls * sh, cnt) for sh, cnt in env1)
        fault = digit_bound(m, total_depth, p, block, env_k)
        sites = mesh["physical_sites"] * block["n"]
        digits.append(dict(
            prime=m, profile=key, qubits=sites, mesh_width=mesh["width"],
            mesh_height=mesh["height"], placement_sha256=digest(mesh["placement"]),
            mesh_depth_per_call=mesh["depth"], total_depth=total_depth,
            audited_shifts=m, fault=fault,
        ))
        qubits_per_chunk += sites
        fault_per_chunk += Fraction(fault["upper"])

    call_records = []
    total_cx = 0
    for call_idx, addend in enumerate(addends):
        rem = addend
        chunks = []
        for width in widths:
            command, rem = rem % (1 << width), rem >> width
            routes = []
            for digit in digits:
                m = digit["prime"]
                shift = physical_shift(m, command)
                route = mesh_route(m, shift)
                verified = verify_mesh(m, shift, route)
                verify_translation(m, command, [(i + verified["shift"]) % m for i in range(m)])
                cx = verified["physical_cx"] * profiles[digit["profile"]]["n"]
                total_cx += cx
                routes.append(dict(prime=m, shift=shift, compiled_cx=cx, route_sha256=digest(route)))
            chunks.append(dict(width=width, command=command, routes=routes))
        call_records.append(dict(call=call_idx, chunks=chunks))

    blocks = len(widths)
    worst_carry_ov = tent_overlap_k(height, calls)
    deficit = Fraction(1) - (worst_carry_ov ** blocks)
    intrinsic = min(Fraction(1), deficit + (Fraction(1) - (Fraction(1) - deficit) ** 2) / 2)
    physical = min(Fraction(1), blocks * fault_per_chunk)
    upper = min(Fraction(1), physical + intrinsic)
    qubits = blocks * qubits_per_chunk
    total_qt = qubits * total_depth
    qt_per_call = qubits * depth_per_call

    return dict(
        status="conditional",
        width=total_width,
        calls=calls,
        spec=spec,
        profiles=profiles,
        digits=digits,
        call_records=call_records,
        capacity=prod(moduli),
        capacity_required=guard,
        worst_carry_overlap=str(worst_carry_ov),
        intrinsic_upper=str(intrinsic),
        physical_upper=str(physical),
        uniform_half_diamond_upper=str(upper),
        physical_sci=sci(physical, 8),
        intrinsic_sci=sci(intrinsic, 8),
        upper_sci=sci(upper, 8),
        target_achieved=upper < target,
        physical_qubits=qubits,
        deadline_per_call=depth_per_call,
        total_ticks=total_depth,
        qubit_ticks_per_call=qt_per_call,
        total_qubit_ticks=total_qt,
        compiled_cx=total_cx,
        compiled_idles=total_qt - 2 * total_cx,
        compiled_locations=total_qt - total_cx,
    )
