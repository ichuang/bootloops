# Protected carry handoff by permuting rails

The external encoding maps a five-bit word `w` to a single excitation on
rail `w` among 32 qubits. Each rail is then encoded in L levels of the
five-qubit perfect code. Superpositions, including inputs entangled with a
reference, follow by linearity. Bits 0 and 1 and the first known addend bit
produce a carry XORed into bit 2. The updated bit 2, bit 3, and the second
known addend bit produce a carry XORed into bit 4. Both initial target bits
are arbitrary. The physical register at the end of stage one is the input to
stage two. The circuit uses no intermediate preparations or recovery.

The input promise supplies the encoded register in a known frame. The
external ideal decoder corrects each five-qubit block recursively, projects
onto the one-hot sector, and applies the inverse one-hot isometry there.
It raises an abort flag on the complementary sector. This defines a
trace-preserving output channel on arbitrary noisy states. The reported
upper bound covers half its diamond distance from the ideal two-stage
operation with a clear flag. Preparation of this boundary and physical
implementation of the terminal decoder would require additional circuits.

## Physical tape

For `layout="plaquettes"`, each of the eight choices of bits 0, 1 and 3
gets a 2×2 square on the hardware grid. These bits stay constant through
both stages. Within each square the horizontal coordinate is bit 2 and
the vertical coordinate is bit 4. Arrange the eight squares in four
columns and two rows. A word with bits b₀ through b₄ occupies grid site
(2(b₀ + 2b₁) + b₂, 2b₃ + b₄). Stage one toggles bit 2 on precisely the
required horizontal edges. Stage two toggles bit 4 on the required
vertical edges, using the updated column. Each selected edge represents
one unconditional SWAP of its two rails. There is one disjoint matching
per stage, so the total depth is six for every choice of the constants.

The default `layout="line"` uses an odd-even transposition router. Rails
start on a straight line in label order. Each sorting round exchanges
disjoint neighbors to move the labels toward their destinations. The
line receipt records the left endpoints of those pairs. The plaquette
receipt records both endpoints of each edge and the grid coordinates of
every rail.

Both layouts implement a SWAP as three CXs with control directions
forward, reverse, forward. Every other site has one idle per tick.
There are 5^L identical copies of the layout, one per leaf coordinate.
The copies occupy disjoint sites. For example, the 8×4 plaquette
rectangles can be tiled side by side. A physical location is identified
by its coordinate copy, tick and slot.

`physical_round(matching, layout=...)` expands either matching format into
three physical ticks. The auditor reads these ticks, checks occupancy and
locality, and computes the binary linear transformation of each round.
On the grid it checks both the axis assigned to the stage and membership
of both endpoints in the same square.
CX and idle introduce no phase. After each stage, its excitation
permutation must agree on all 32 input words with integer addition of the
controls and the known bit. A transversal permutation of matching
coordinates moves whole encoded rails. It therefore preserves their
five-qubit codes, including at the intermediate handoff.

## Recovery and probability

A fault within a SWAP can affect either or both of its outputs. Every
later ideal SWAP transports each error to the permuted rail. Tracing an
output rail backwards collects all three CX locations of each SWAP
traversed and three single-site idle locations in every round it sits out.
The resulting cone in one coordinate copy contains one location per tick. Two
output rails can share a faulty location. For a *fixed* rail, the cones on
different coordinate copies are disjoint.

The four printed stabilizers commute and have rank four. The auditor checks
that the fifteen single-site Paulis have distinct nonzero four-bit
syndromes. The printed recovery applies the unique Pauli with the
observed syndrome. Conditional on at most one corrupt child it restores
the encoded qubit, including its correlations with the other rails and
the reference. Applying this argument from the innermost blocks upwards
gives a sufficient support condition for the recursive terminal decoder.

At independent location rates bounded by p and with cone size D, a dirty
leaf has probability at most q₀ = 1 − (1 − p)^D. Child *bad-support*
events on a fixed rail depend on independent sets of indicators. Their
probabilities at the next level are bounded by
qⱼ₊₁ = Pr[Binomial(5,qⱼ) ≥ 2]. Arbitrary local Pauli labels can be
correlated. They do not enter the support condition. A union bound over
the 32 rails gives the reported output bound. On the complementary event
the decoded channel is exactly ideal. `stage_one_ideal_decoder_upper`
evaluates the same diagnostic on the prefix alone.

The second reported bound permits local-stochastic correlations between
indicators. It starts at Dp and uses the pair-cover recurrence 10qⱼ²,
capped at one. Every pair of child witnesses on one rail uses disjoint
coordinate copies, so the local-stochastic subset condition bounds the
weight of their joint witnesses. Both calculations round upper bounds
upward to 24 significant decimal digits.

## Reproduction

Use the composition study with `kind="carry-rails"`, `constants=[a,b]`,
`levels=L`, `p="1e-4"`, and `target="1e-10"`. The generator is also
callable directly as `ftqc_gadgets.carry_rails.rails_result(spec)`.
`target_achieved` tests strict inequality for the specified subcircuit.
The evaluator accepts one through twelve levels. Exact rational work in the
binomial calculation grows with the denominator at each level. The upper
limit bounds replay work and already includes registers of 7,812,500,000
qubits before adding spectators.

With `layout="plaquettes"`, three levels and 510 binary spectator blocks,
the full working register occupies 67,750 qubits and 406,500 qubit-ticks.
At p = 10⁻⁴, the two-stage upper bound is 9.0417 × 10⁻¹⁷ for all four
constant pairs. Every output rail and spectator has six physical locations
in its single-coordinate cone. The total number of distinct physical
locations is 403,500 for 00, 400,500 for 01 or 10, and 397,500 for 11.
More simultaneous SWAPs reduce the location count because one CX
occupies two sites. At two levels the same depth gives an upper bound of
7.0005 × 10⁻⁸, above the 10⁻¹⁰ target.

For comparison, the legacy line with four levels and zero spectators
occupies 20,000 qubits. Its routing depths and two-stage bounds follow.

| Constants | Stage depths in ticks | Qubit-ticks | Two-stage upper at p = 10⁻⁴ |
| --- | --- | ---: | ---: |
| 00 | 15 + 57 | 1,440,000 | 1.4000 × 10⁻¹⁸ |
| 01 | 15 + 81 | 1,920,000 | 1.3148 × 10⁻¹⁶ |
| 10 | 21 + 57 | 1,560,000 | 4.9632 × 10⁻¹⁸ |
| 11 | 21 + 81 | 2,040,000 | 3.4156 × 10⁻¹⁶ |

A full-word one-hot register would require 2^N rails even before
protection. Extending the result by overlapping five-bit windows would
require an encoded conversion and a new handoff bound. To see the
obstruction, give two independently labeled one-hot blocks a permutation
of their individual rails. The occupancy of a destination block is
f(x) + g(y), where f and g are indicators for whether the selected source
rails land there. Requiring occupancy one for every x and y forces both
indicators to be constant. Each destination therefore gets all its rails
from one source block. Replacing part of its label with an incoming bit
from another source requires an operation conditioned on both labels. The generic
`route_permutation` routine also accepts other explicitly tabulated
small permutations.

From the BootLoops root run
`PYTHONPATH=tools python3 -m unittest -v ftqc_gadgets.test_carry_rails`.
The battery routes all permutations of five elements, checks a hand-entered
SWAP and a known syndrome, injects Pauli faults, and independently computes
a one-level binomial bound. An independent backward propagation of each
output rail's X and Z observables recovers every elementary location in
its cone for all four schedules on both layouts. Cross-square and wrong-axis
grid edges, corrupted SWAPs, a missing stage round, an
omitted idle and rank-deficient checks each trigger a failure. The code
uses the existing Pauli algebra, GF(2) rank and probability routines. Its
new component connects physical SWAP tapes to the recursive recovery
through a separate fault cone for each output rail.

Optional `spectators` adds idle binary blocks in the same five-qubit
concatenation. Each physical spectator site has one independent idle
opportunity per tick. Its recursive failure bound therefore uses the same
depth as an output rail. The union bound counts all 32 rails plus every
spectator. The layout reserves and charges the added qubits for every tick.
