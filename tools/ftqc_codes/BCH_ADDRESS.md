# Addressing a quantum slot in packed BCH memory

`bch_address(2047,31,3)` returns a 63-site physical support for logical Z on
slot 3 of the primitive [[2047,1365,≥63]] BCH CSS code. The same support
implements its logical X. The certificate includes the field and generator
used by the [packed memory verifier](PACKED_IDLE.md), the individual
coordinate indices, and a digest of the ordered basis of all 1,365 slots.
This defines which slot stores the input qubit x₃ at encoding time. An
existing allocation with a different logical basis would need a basis map.

### The short parity

Take the polynomial-basis field of size 2^11 with primitive element α used
by the memory verifier. Physical coordinate j labels α^j. The support A is
the set of indices of the 63 nonzero elements of the linear subspace of
field representatives 0 through 63. For each BCH root exponent i from 1 to
62, the function x ↦ x^i on that six-dimensional subspace has coordinate
degree at most the binary weight of i, hence at most five. Each power of
two is linear in characteristic two. Multiplication is bilinear. Every
monomial of degree below six has an even number of ones on the subspace.
The sum of x^i is therefore zero, and omitting the origin preserves the sum.
This proves the indicator word of A belongs to the classical BCH code C.
The implementation also divides its binary support polynomial by the
actual code generator and checks for zero remainder. Its odd weight gives
self dot product one. A dual word is orthogonal to every member of C, so
the indicator defines a nontrivial logical in each CSS sector. The
weight-63 logical attains the designed distance lower bound for this code.

### What happens to the other logical qubits

Write S for the dual of C. Both CSS check spaces are S. Binary dot product
on C/S is nondegenerate since its radical in C is exactly S. To specify
the computational basis, choose binary Z representatives starting with A.
Try its cyclic shifts and then the ordinary translates of the generator
polynomial in increasing order. Project each candidate v to
v + (v·A)A and retain it if it is independent of preceding choices modulo
S. Generator translates span C, so this obtains a full quotient basis.
Apply binary elimination to obtain the dual X representatives. Move the
anchored pair to slot 3 (to the last slot if the code has fewer than four).
All other selected Z vectors are perpendicular to A. The first X
representative in the unpermuted basis is consequently A itself. The
ordered result is independent of the requested slot.

Let E(u) be the uniform superposition over the coset S + Σ uᵢ Xᵢ.
The read parity Zⱼ has zero overlap with S and overlap δᵢⱼ with Xᵢ.
Consequently each computational component of E(u) has the same read bit
uⱼ. Coherently computing that parity into a temporary circuit and exactly
undoing the computation, with only operations controlled by its value in
between, acts identically on every gauge representative in the coset. The
other logical bits may be arbitrary and entangled with a reference.
Updating an encoded bit additionally requires an operation with the correct
logical X action. A physical swap at one parity-fold site alone supplies no
such guarantee.

The first 512 Z addresses in this basis each have weight at most 124.
Different read addresses can require different X supports. In particular,
the unprojected six-dimensional subspaces of an eleven-dimensional space
have nontrivial intersection, whose punctured size is odd. Their indicators
cannot simply be used as a family of mutually dual X and Z addresses.
The digest serializes each slot's X then Z mask as fixed-width little-endian
bytes, in slot order.

### Replay

From the BootLoops root run
`PYTHONPATH=tools python3 -m unittest ftqc_codes.test_bch_address`.
The tests enumerate all 2,048 words of the length-15 Hamming-code
construction, including each gauge representative of every logical input.
They reject a dropped physical site and another valid slot's parity. At
length 2,047 they also evaluate all 62 root equations independently of
binary polynomial division. This certifies the addressed observable and
its interface. Routing, error propagation, storage, and recovery belong to
the consuming physical-circuit certificate.
