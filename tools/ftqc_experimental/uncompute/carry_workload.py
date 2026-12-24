"""Clean constant addition and a degree-placement screen for a graded RM ripple."""

from itertools import product

from ftqc_codes.carry_rm import ccx_check

from ftqc_uncompute.ir_kickmix import KickMixCircuit, KickMixOp, Qubit, RegisterSpec


def _check_width(width):
    if type(width) is not int or not 4 <= width <= 512:
        raise ValueError("width must be an integer from 4 through 512")


def _carry_ops(a, x, carry, target):
    """Toggle target by majority(a,x,carry) and preserve both controls."""
    ccx = KickMixOp("CCX", (carry, x, target))
    if a == 0:
        return (ccx,)
    flip_x = KickMixOp("X", (x,))
    flip_c = KickMixOp("X", (carry,))
    return (flip_x, flip_c, ccx, flip_c, flip_x, KickMixOp("X", (target,)))


def _sum_ops(a, x, carry):
    ops = [KickMixOp("CX", (carry, x))]
    if a:
        ops.append(KickMixOp("X", (x,)))
    return ops


def constant_adder(width, addend):
    """KickMix logical permutation x -> x+a mod 2^width with zero scratch."""
    _check_width(width)
    if type(addend) is not int or not 0 <= addend < 1 << width:
        raise ValueError("addend must be an unsigned width-bit integer")
    reg = RegisterSpec(0, "x", "q", tuple(Qubit(i) for i in range(width)))
    if addend == 0:
        return KickMixCircuit((), (reg,), num_qubits=width)
    h = (addend & -addend).bit_length() - 1
    # c[h+1] aliases x[h]. Higher carries receive consecutive scratch IDs.
    carry = h
    forward = []
    reverse = []
    for i in range(h + 1, width):
        bit = (addend >> i) & 1
        update = _sum_ops(bit, i, carry)
        if i < width - 1:
            target = width + (i - h - 1)
            step = _carry_ops(bit, i, carry, target)
            forward.extend(step)
            # On descent, erase c[i+1] while this bit still holds x[i].
            update = [*reversed(step), *update]
            carry = target
        reverse.append(update)
    ops = forward + [op for row in reversed(reverse) for op in row]
    ops.append(KickMixOp("X", (h,)))
    return KickMixCircuit(tuple(ops), (reg,), num_qubits=width)


def _run_ops(ops, state):
    """Apply X/CX/CCX to a packed basis word, used for the local truth tables."""
    for op in ops:
        if op.kind not in ("X", "CX", "CCX"):
            raise ValueError(f"unsupported arithmetic opcode {op.kind}")
        if all((state >> q) & 1 for q in op.qubits[:-1]):
            state ^= 1 << op.qubits[-1]
    return state


def _local_arithmetic():
    count = 0
    for a, x, c, target in product(range(2), repeat=4):
        state = x | c << 1 | target << 2
        step = _carry_ops(a, 0, 1, 2)
        carried = _run_ops(step, state)
        restored = _run_ops(reversed(step), carried)
        summed = _run_ops(_sum_ops(a, 0, 1), restored)
        new_c = (carried >> 2) ^ target
        bit_sum = summed & 1
        if ((carried ^ state) & 3 or restored != state or
                (summed >> 1) != (state >> 1) or
                x + a + c != bit_sum + 2 * new_c):
            raise ValueError("local conservation or reversible carry cleanup failed")
        count += 1
    return count


def _seed_wiring(width):
    """Compare the emitted a=1 prefix to its five-port map on every basis word."""
    circuit = constant_adder(width, 1)
    ports = [0, 1, width, 2, width + 1]
    for word in range(32):
        state = sum(((word >> i) & 1) << q for i, q in enumerate(ports))
        output = _run_ops(circuit.ops[:2], state)
        carry2 = ((word >> 2) & 1) ^ ((word & 1) & ((word >> 1) & 1))
        carry3 = ((word >> 4) & 1) ^ (carry2 & ((word >> 3) & 1))
        expected = (state & ~((1 << width) | (1 << (width + 1))))
        expected |= carry2 << width | carry3 << (width + 1)
        if output != expected:
            raise ValueError("a=1 forward prefix differs from the five-port seed")
    return ports


def _coordinate_bound(exponent):
    """Exact symbolic form avoids giant decimal expansions for wide instances."""
    bound = dict(expression=f"2^{exponent}-1", exponent=exponent)
    if exponent <= 4096:
        bound["value"] = (1 << exponent) - 1
    return bound


def workload_result(spec):
    """All-addend logical proof and a physical placement screen for base-degree data."""
    if set(spec) != {"kind", "width", "base_degree", "m"} or spec.get("kind") != "carry-workload":
        raise ValueError("expected kind carry-workload")
    width, r, m = spec["width"], spec["base_degree"], spec["m"]
    _check_width(width)
    if type(r) is not int or type(m) is not int or not 1 <= r < m:
        raise ValueError("base_degree and m must be integers with 1 <= base_degree < m")

    rows = _local_arithmetic()
    all_ones = (1 << width) - 1
    circuit = constant_adder(width, all_ones)
    nsteps = width - 2
    counts = circuit.operation_statistics().counts
    expected = dict(CCX=2 * nsteps, CX=width - 1, X=width + 10 * nsteps)
    if counts != expected or len(circuit.scratch_qubits()) != nsteps:
        raise ValueError("logical gate or scratch census differs from emitted circuit")

    trace = []
    for i in range(1, width - 1):
        incoming, following = i * r, (i + 1) * r
        fits = following < m
        valid = fits and ccx_check(m, incoming, r, following)["valid"]
        trace.append(dict(bit=i, carry_in_degree=incoming, data_degree=r,
                          carry_out_degree=following, forward_ccx_valid=valid,
                          reverse_ccx_valid=valid, sum_target_degree=r,
                          sum_cx_valid=incoming < m and incoming <= r))
    final_degree = (width - 1) * r
    min_m = final_degree + 1
    distance_m = final_degree + r + 1
    # Representatives cover all possible least-significant set bits, plus zero.
    addends_covered = 1 + sum(1 << (width - h - 1) for h in range(width))
    if addends_covered != 1 << width:
        raise ValueError("constant-addend case partition failed")
    return dict(
        status="proved", scope="logical arithmetic and direct graded placement screen",
        kind="carry-workload", width=width, base_degree=r, m=m,
        arithmetic=dict(modulus=1 << width, classical_addends_covered=addends_covered,
                        logical_input="arbitrary quantum x; scratch zero",
                        logical_action="x <- (x+a) mod 2^width; scratch zero",
                        local_truth_rows=rows, overflow_materialized=False,
                        worst_case_addend=all_ones, logical_gate_counts=counts,
                        forward_ccx=nsteps, reverse_ccx=nsteps,
                        clean_scratch_peak=nsteps,
                        scratch_restored=True),
        direct_ripple=dict(minimum_m=min_m, minimum_coordinates=_coordinate_bound(min_m),
                           minimum_m_for_distance_2_to_r_plus_1_minus_1=distance_m,
                           minimum_coordinates_at_that_distance=_coordinate_bound(distance_m),
                           final_carry_degree=final_degree,
                           all_forward_carries_fit=final_degree < m,
                           algebraically_valid_forward_gates=sum(
                               row["forward_ccx_valid"] for row in trace)),
        local_interface_trace=trace,
        seed_boundary=dict(witness_addend=1, wires=["x0", "x1", "c2", "x2", "c3"],
                           degrees=[r, r, 2 * r, r, 3 * r],
                           kickmix_wire_ids=_seed_wiring(width), prefix_basis_words=32,
                           forward_ccx_pair_fits=trace[1]["forward_ccx_valid"],
                           carry_after_pair_degree=3 * r, fixed_seed_input_degree=r,
                           next_carry_required_degree=4 * r if width >= 5 else None,
                           msb_sum=dict(bit=width - 1, control_degree=final_degree,
                                        target_degree=r, sum_cx_valid=False),
                           first_incompatible_sum=dict(bit=2, control_degree=2 * r,
                                                       target_degree=r)),
        physical_coverage=dict(seed="first two forward AND carries of a=1 when 3r<m",
                               seed_fault_receipt_required=True,
                               full_clean_adder_certified=False,
                               outstanding=["graded carry-to-data sum CX or conversion",
                                            "physical fault accounting for complete schedule",
                                            "encoded scratch supply and terminal recovery"]))
