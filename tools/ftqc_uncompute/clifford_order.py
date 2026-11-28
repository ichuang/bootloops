"""Space necessary for exact clean increment on a fixed, Clifford-invariant encoding."""

from ftqc_compose.supports import fields


def clifford_order_result(spec):
    fields(spec, "kind", "width", "physical_qubits")
    if spec["kind"] != "clifford-order":
        raise ValueError("expected clifford-order")
    width, qubits = spec["width"], spec["physical_qubits"]
    if type(width) is not int or not 1 <= width <= 1024:
        raise ValueError("width must be an integer in 1..1024")
    if type(qubits) is not int or qubits < 1:
        raise ValueError("physical_qubits must be a positive integer")

    pauli_dimension = 2 * qubits
    symplectic_two_exponent = (pauli_dimension - 1).bit_length()
    projective_two_exponent = symplectic_two_exponent + 1
    order_lower_qubits = (1 << (width - 3)) + 1 if width >= 3 else 1
    return dict(
        kind="clifford-order", status="proved", width=width, physical_qubits=qubits,
        logical_operation="increment by one modulo 2^width",
        logical_channel_order=1 << width, required_order_two_exponent=width,
        binary_pauli_dimension=pauli_dimension,
        maximum_symplectic_order_two_exponent=symplectic_two_exponent,
        projective_order_two_exponent_upper=projective_two_exponent,
        order_lower_qubits=order_lower_qubits, dimension_lower_qubits=width,
        physical_qubit_lower=max(width, order_lower_qubits),
        excluded_by_order=width > projective_two_exponent,
        excluded_by_dimension=qubits < width,
        excluded_under_hypotheses=qubits < max(width, order_lower_qubits),
        hypotheses=[
            "fixed isometric input encoding of every width-bit state, possibly non-stabilizer",
            "fixed measurement-free unitary Clifford on the declared physical qubits",
            "exact zero-noise output in the same encoding, including restored ancillary state",
        ],
        conclusion_scope="necessary space only; a passing size comparison gives no construction",
        physical_fault_bound_supplied=False,
    )
