# Terminal recovery for a protected rail-window shift

Use `rail_shift_bound(stages, p, levels)` for dense, coordinatewise Clifford
tapes on 40 rails. The optional `width` argument also permits smaller
circuits. Every tick contains exactly one gate or idle per live site.
The caller checks the placement and the ideal arithmetic action of the tape.
The returned upper bound covers physical faults anywhere in the entire tape.
It assumes independent fault indicators of rates at most `p`, arbitrary local
Pauli labels, ideally encoded inputs in a known frame, and noiseless recovery
once at the external output. It applies to inputs entangled with a reference.
An application can decode the one-hot subspaces after CSS recovery and raise
an abort flag on their complement.

### Codes, logical menu and fixed decoder

`levels` lists the innermost code first. Each entry is `steane` or `golay`.
The verifier loads the existing CSS generators from `ftqc_codes`. The common
X and Z row space S is self-orthogonal with dimension (n−1)/2. Every check
has even weight. The all-ones vector has odd weight and belongs to its dual
but lies outside S. It gives representatives of logical X and logical Z,
with the correct anticommutation. Choose the logical computational basis
as the positive uniform states over S and its complement coset in the dual.
Transversal X and Z have their indicated signs in this basis. Bitwise CX
takes a pair of cosets to the requested pair of cosets by a bijection.
The binary Fourier transform interchanges the check types, maps the zero
coset state to the logical plus state, and conjugates the all-ones X to
the all-ones Z. Transversal H thus acts as logical H. These facts iterate
across concatenation. Idles, X, Z, H and CX comprise the complete menu
accepted by this verifier.

For each of the two CSS sectors, list every error mask of weight at most
t (1 for Steane, 3 for Golay) and compute its syndrome. Every syndrome
has exactly one listed representative. The tool checks all 8 or 2,048
entries and fixes its recovery in advance. It measures both check types
and applies the two syndrome leaders independently. This cancels every
Pauli with at most t marked X sites and at most t marked Z sites. The
logical X component after correction depends only on the input X component,
and the same holds for Z. Measuring syndromes preserves arbitrary entanglement
of the encoded data. The recursion takes place entirely at the output.

### Fault propagation and enclosure

Number elementary locations in execution order in one copy. To test
whether a location can contribute to final X on rail j, propagate the final
observable Z on j backward through the suffix after that location. Include
the location exactly when this observable is nonidentity on at least one
of its operands. Some allowed local Pauli then anticommutes with it, and
a location outside this set commutes for every allowed label. Perform the
same calculation starting from X on j for final Z. Signs drop out of this
commutation test. CX/H conjugation and Pauli multiplication preserve the
binary symplectic representation, so the cones include every fault pattern
to all orders. A physical CX shared by two output cones has the same ID.

For a fixed rail and sector, let L be its number of source locations.
The probability of at least one marking fault per leaf is bounded by
q = 1 − (1 − p)^L. The enclosing event uses fault indicators only. Disjoint
coordinate copies have independent indicators even when labels are
correlated. After each code level one can bound the probability of a marked
child by the binomial tail Pr[Bin(n,q) > t]. At each successive level the
event “more than t marked children” again depends on disjoint subtrees.
Run this recursion separately for the X cone, the Z cone, and their union.
The union-cone recursion bounds the probability of *either* logical error
because both sectors decode correctly when at most t children are marked in
total. Take the lesser of that bound and the sum of the two sector bounds.
Finally sum over output rails, clipping at one. All successful patterns give
the exact encoded operation followed by recovery. The probability of the
remaining patterns bounds half the diamond distance for the whole output.
The code rounds upward to 24 significant digits and floors strictly positive
per-level bounds at 10⁻⁴⁸ to control the size of exact denominators.

### Replay and controls

From the BootLoops root run

```sh
PYTHONPATH=tools python3 -m unittest ftqc_experimental.decoders.test_rail_shift_bound
```

The tests compare the two backward cones with forward single-fault injection,
including two successive CX gates whose action cancels, independently sum
the seven-site probability law, and check every advertised syndrome leader.
A tape with an uncharged idle, an overlapping location, or a gate outside the
verified transversal menu is rejected.

The optional `qr47` layer uses the single-logical, length-47 quadratic-residue
CSS code. The checker verifies equality of the two check spaces, dimension,
orthogonality, generator weights divisible by four, and closure under one
cyclic shift. If S is the stabilizer support space, its words all have weights
divisible by four. This follows by induction on row additions since every row
pair has even intersection. The odd all-ones word represents the nontrivial
coset of S in its dual. Thus every nontrivial sector logical has support of
weight w congruent to 47 modulo four. Its binary dot product with *each* of
its cyclic translates is one. Consequently its ordered differences cover all
46 nonzero shifts and w(w−1) ≥ 46. Together the two inequalities imply w ≥ 11.
Minimum-weight correction in each syndrome therefore corrects every sector
error of weight at most five. This finite decoder is specified by increasing
weight followed by lexicographic support order. Its use is at the external
boundary. Transversal H and CX have the same logical action as in the
other single-logical self-dual CSS layers.

An independent Gray-code traversal of all 8,388,608 vectors in the QR47 logical coset found 4,324 vectors at its minimum weight of eleven. The test verifies the explicit logical witness 0x7c0400818044 against the check rows.
