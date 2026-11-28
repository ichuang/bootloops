# Physical space for a reusable Clifford increment

The `clifford-order` screen gives a necessary space bound for the full
known-addend workload, which includes increment by one. The full operation
must be an exact clean unitary at zero noise. All physical wires count,
including workspace, and the circuit must restore its original encoding.
The encoding may be nonlinear on binary labels, as in one-hot rails.

Let V be a fixed isometry from N logical qubits into Q physical qubits and A
be increment modulo 2ⁿ, with n=N. Suppose a physical unitary Clifford U maps
every encoded pure state to the encoding of its increment, up to global
phase. Linearity on pairs of basis vectors gives the same phase for all
inputs. Restored pure scratch can be folded into V. Repeated application
of U induces repeated application of A. The order of A as a channel is
exactly 2ⁿ, since no smaller positive power takes label zero back to zero.
It must divide the projective order of U.

Ignoring Pauli signs, conjugation by U induces an invertible symplectic
matrix M on 2Q binary coordinates. Write its finite order as an odd
integer times 2ˢ. Raising M to the odd part gives a matrix B of order 2ˢ.
In characteristic two, (B−I) raised to 2ˢ vanishes. A nilpotent map on
2Q dimensions has nilpotence index at most 2Q. Hence B to the power
2ᵏ is identity for k=ceil(log₂(2Q)). It follows that s≤k.

A Clifford with trivial binary matrix sends each Pauli generator to
itself with a possible sign. A single Pauli can realize those signs by
conjugation, since its X and Z components independently change the signs
on Z and X generators. Removing that Pauli leaves a unitary commuting with
the entire Pauli basis, hence a scalar. The projective kernel thus has
exponent two. The two-adic exponent of the projective order of U is at
most 1+ceil(log₂(2Q)). A one-qubit S gate shows why the extra one is needed.

The increment requires N≤1+ceil(log₂(2Q)), as well as Q≥N by dimension.
For N≥3 the order inequality gives Q≥2^(N−3)+1. At 512 bits it gives
**at least 2^509+1 physical qubits**. Successive measurement-free Clifford
rail windows on any practical fixed common encoding therefore need an
additional architectural ingredient to implement a clean reusable full
increment. Individual carry prefixes can pass their own certificates.

This bound concerns exact action on the same invariant encoded subspace.
Approximation error alone, a terminal decoder with a different output
encoding, an adaptive measurement, a reset, or fresh consumed resources
requires a different analysis. A large enough Q only passes this necessary
test and supplies neither a circuit nor a physical error bound.

From BootLoops run
`PYTHONPATH=tools python3 -m unittest ftqc_uncompute.test_clifford_order`.
The controls enumerate the projective single-qubit Clifford group, check
an actual two-bit affine increment and an eight-rail cyclic shift, and
exercise both sides of the strict integer space boundary.
