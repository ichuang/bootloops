# One packed BCH transfer for three carries and an x₃ sum update

At 512-bit occupancy, the six-section circuit has half-diamond error at most
**7.06700 × 10⁻¹²** at independent elementary fault probability 10⁻⁴.
It occupies 2,283,072 qubits for 45 ticks, or 102,738,240 qubit-ticks.
These counts cover all eight public settings, 512 data bits and 510 scratch
bits. They assume an ideal encoded input and an ideal terminal decoder. The
operation ends immediately after writing x₃. Subsequent ripple cleanup still
needs a schedule that preserves or recovers the original x₃.

## Circuit and addressed action

The two Fourier branches of the one-hot register lie on opposite sides of
one unknown borrowed qubit. The 63 coordinates of the named BCH address
occupy a 9 × 7 rectangle beside it. In the memory, an eight-tick horizontal
circuit concentrates the all-X and all-Z operators of each row on its
central site. A nine-tick vertical circuit concentrates those seven pairs
on one site. A three-CNOT swap exchanges that site with the borrower. For
the resulting memory map P and the addressed support A, the transported
operators satisfy P X(A) P† = X(b) and P Z(A) P† = Z(b) at receiver site b.
Both identities are compatible because A has odd weight. The same support
has the required X and Z pairing with every slot of the packed code.
[BCH addressing](../../ftqc_codes/BCH_ADDRESS.md).

In parallel, the old rail permutations compute the first two carries. In
each Fourier branch the receiver folds all rails satisfying d XOR k = 1
to its edge, where d is the second carry and k is the third public bit.
Let f denote the resulting parity in branch v=1 and g the parity in branch
v=0. The local carry applies CZ(b,f) and the linear phase (−1)^(vdk).
On a one-hot state its total exponent is v times majority(d,x₃,k). The two
subsequent local CNOTs add f XOR g to b. At this cut b holds the sum
x₃ XOR d XOR k. Undoing the memory map returns the borrower's input
and writes the update on precisely the original 63-site support. Undoing
the receiver folds restores the one-hot rails with their two carry updates
and the third target's Fourier phase. All connections use square-grid edges.
The stages take 3, 3, 14, 3, 2 and 20 ticks.

The signed checker conjugates all raw Pauli generators and compares
8,128 quadratic coefficients at each cut. It checks the two transfers at
the third cut and the complete raw linear and quadratic maps at the endpoint.
The local carry and write sections act only on receiver sites. The amplitude
tests also evolve dirty memory words on both Fourier branches and compare
against integer addition. Removing a read, phase, write or restoration gate
fails the signed checker.

## Terminal error correction

Each site has an inner Golay [[23,1,7]] code and an outer QR [[47,1,11]]
code. All tiles run the same coordinatewise Clifford tape. Both codes have
identical X and Z checks and all-ones representatives for both logical
Paulis. Terminal stabilizer measurements provide the X- and Z-sector
syndromes of each rail. Choose one Pauli P₀ consistent with all of them.
For the true error E, E P₀ belongs to the product normalizer. Its logical
class comprises 256 binary bits on the 128 active rails.

A binary linear function of those bits is specified by a mask m. XOR the
selected physical X and Z sector words of P₀ coordinatewise to obtain a
single syndrome representative. The identical CSS checks in the two
sectors make its syndrome exactly the same XOR of the measured syndromes.
For each Golay child, compute the two minimum weights compatible with
that syndrome, relative to the projected representative. To compare the
two QR logical cosets, minimize the sum of those child costs over the QR
stabilizer words or their all-ones translates. Choose the even class on a
tie. The result estimates m applied to the logical class of E P₀. This
classical procedure requires only the measured stabilizers. For a full-rank
matrix of masks the 256 estimates have a unique binary solution. Apply its
logical Pauli together with P₀. If all estimates are correct, the residual
acts as a stabilizer, including on states entangled with a reference.
The implementation of this recovery is `terminal_pauli_correction`.

The certificate selects the masks from the tape before observing any noise.
On each elementary location it propagates the four possible single-site
Pauli generators of a two-qubit gate, or the two generators of a single-site
gate. A location contributes to the cone of m when at least one generator
has odd overlap with m. Basis addition can cancel overlaps. Starting from
unit directions at the different cuts, the search takes independent rows
in increasing cone size, adds shorter pairwise XORs, and repeats. The
certificate separately reconstructs each final cone by conjugating its
endpoint observable backwards through the tape and verifies binary rank.
The largest selected cone contains 339 locations per inner coordinate.

For a fixed mask with L locations, independent elementary marks give a
per-coordinate mark probability at most q = 1 − (1−p)^L. Arbitrary
Pauli labels on marked locations may correlate the component estimates.
Within one component, disjoint child coordinates have independent mark
sets. The Golay margin bound gives an upper bound b on the expectation
of 3 to the power minus the signed inner minimum-weight margin. For an
outer odd word of weight w to win or tie, the sum of its w child margins
must be nonpositive. Markov's inequality and independence of their
mark envelopes give probability at most b^w. Summing over the full QR
odd weight enumerator bounds each component's error. The enumeration
includes 4,324 words of weight 11 and 2²³ odd words in total.
[Golay margin proof](../decoders/TRANSPORTED_GOLAY.md).

A final union bound covers all 256 active estimates and both sectors of
each of the 1,984 idle memory sites. Each idle site takes 45 noisy idles
per inner coordinate. The estimate counts at most 102,138,285 elementary
fault locations. The bound applies to independent marks with arbitrary
local Pauli faults. Each failure probability bounds the corresponding
contribution to half the diamond distance. All gates, preparations and
measurements belonging to an eventual physical recovery are outside this
ideal terminal interface.

From the BootLoops root, run the tests and replay the signed and stochastic
evidence for every public setting.

```sh
export PYTHONPATH=tools
python3 -m unittest ftqc_experimental.gadgets.test_bch_fused ftqc_experimental.decoders.test_character_basis
python3 -m ftqc_experimental.gadgets.bch_fused --verify tools/ftqc_experimental/gadgets/examples/bch-fused-512.receipt.json
```

The [receipt](examples/bch-fused-512.receipt.json) gives every mask and the
resource counts for each setting. The [separate writeback](BCH_WRITEBACK.md)
documents the earlier circuit with a return to raw layout between operations.
