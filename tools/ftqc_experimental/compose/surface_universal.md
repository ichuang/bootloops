# A protected Toffoli on three surface-patch registers

One 16-tick nearest-neighbor Clifford+T tape implements a coherent Toffoli with joint half-diamond error below **2.216 × 10⁻¹⁴** at physical fault rate 10⁻⁴. The input consists of three ideally encoded logical qubits, possibly entangled with a reference. Each register has seven levels of Reed–Muller protection over ordinary distance-three rotated patches. Both controls use ordinary RM15 and the target uses its CSS dual. The tape uses 4,613,203,125 occupied qubits and reserves 6,150,937,500 grid sites when every three-patch group receives a separate 6-by-6 rectangle. It has no ancilla inputs, measurements, intermediate recoveries or magic factories. [Full replay receipt](../../ftqc_compose/surface_universal.receipt.json)

## Physical circuit

Put the control patches in the northwest and northeast quadrants and the target in the southeast quadrant of a 6-by-6 rectangle. Each control's bottom row represents logical Z. The target's left column represents logical X. The row ends and column end meet at the three corners around the central junction. Apply H to the column, then use two layers of nearest-neighbor CX to compute each of the three representative parities in its corner. Apply a CCZ to the corner bits with seven T or T† gates and eight adjacent CXs. The circuit uses the integer identity

$$
4abc=a+b+c-(a\mathbin\oplus b)-(b\mathbin\oplus c)-(a\mathbin\oplus c)
 +(a\mathbin\oplus b\mathbin\oplus c).
$$

Reverse the two parity layers and restore the target bases with H. The resulting phase is negative precisely in the simultaneous −1 eigenspace of logical Z, Z, X. This is a Toffoli on the three ordinary patches and preserves their codespaces. The verifier checks all 512 signed computational columns between the H layers and tests a reversed T sign. Each of the 27 data qubits has an operation or a charged idle in each tick. The circuit uses 412 elementary locations.

## Error bound

Use an independent fault indicator at each location with probability at most 10⁻⁴. Every failed location can supply an arbitrary joint Pauli on its operands. Decode each patch by choosing a minimum-weight representative independently in its X and Z sectors, breaking ties by the integer representation of the error word.

One checker propagates the Pauli span of all 1,476 nonidentity single-location labels through the remaining gates. A T can send a Pauli into a linear combination, so both terms enter the span. A second checker writes each suffix as a binary permutation with a phase polynomial, computes its exact Gaussian-integer Fourier coefficients up to common normalization, and compares both logical cosets of every syndrome directly. The two checkers identify the same 76 locations where at least one allowed label has an uncorrectable component. They share the input tape, code checks, and specified tie rule. [Span propagation](surface_universal.py) · [Phase-polynomial check](surface_universal_check.py)

A location outside this set is correctable in isolation for every allowed label. Every Pauli term left after correction acts trivially on the logical registers, including for a coherent superposition of terms with the same measured syndrome. Charging any of the 76 sites and every pair among the other 336 gives a leaf bound of

$$
76p+\binom{336}{2}p^2=0.0081628.
$$

An outer ordinary RM15 logical column is uniform over $C+b\mathbf 1$, where $C$ contains the punctured four-variable linear forms with zero constant. The dual replaces $C$ by $D=(C+\langle\mathbf 1\rangle)^\perp$, the punctured polynomials of degree at most two with zero constant. A coordinatewise Toffoli adds the product of the two controls to the target. For every control representative in the two ordinary blocks, subtracting the product of their logical bits leaves an element of $D$. This addition permutes the target coset onto the required new coset with no phase. The verifier checks all 1,024 control pairs. [Graded-code derivation](../../ftqc_codes/CARRY_RM.md)

A product of three distance-three blocks corrects any joint error on one common coordinate, even if the identity of the coordinate is unknown. Products of errors on two candidate coordinates restrict to weight at most two on each block and obey the Knill–Laflamme condition. The terminal recovery can decode all leaves and then recover recursively. Each bad-coordinate event depends solely on indicators in its own disjoint subtree. Consequently each level maps $q$ to at most $1-(1-q)^{15}-15q(1-q)^{14}$. Seven applications with upward rounding give the quoted bound. The proof allows correlated Pauli labels across sites. For every indicator support outside the cover, the same decoder realizes the intended logical action on any reference. The probability of the cover bounds the half-diamond error.

## Why the next ripple gate still needs a physical handoff

Among the eight ordinary/dual assignments of the three ports, only ordinary controls and a dual target preserve the codes under this coordinatewise operation. With two ordinary controls and an ordinary target, choose control representatives $x_1,x_2$ and a zero target. The output word $x_1x_2$ flips the target Z check $x_3x_4$. If either control is dual, it can contain $x_1x_2$, and the other control can contain $x_3$. Their product flips the target Z check $x_4$ in either orientation. All of these control representatives occur with positive amplitude in logical zero.

For two successive forward carries, choose $x_1,x_2,x_3$ on the input controls and zero on both original carry targets. The first output $x_1x_2$ belongs to the dual space. Its immediate use as the second control gives $x_1x_2x_3$ on the next target. Its only nonzero sites are 7 and 15. The $x_4$ check contains site 15 and excludes site 7. Thus the literal second operation leaks even on the all-zero logical column. There is no cancellation, since the clean action permutes basis words with positive amplitudes. This is already an obstruction at one RM layer. A virtual H label leaves the physical code unchanged. A physical transversal H changes orientation and also sends $|c\rangle$ to $H|c\rangle$. For a zero carry, a next control of one and a zero target, using that transformed carry directly flips the new target with probability one half.

This receipt prices one gate on the stated hybrid input and output encodings. It does not certify a 512-bit increment, bank storage, or an implementation whose exposed bits occupy individual ordinary rotated patches.

From the BootLoops root, replay with

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.surface_universal --verify tools/ftqc_experimental/compose/surface_universal.receipt.json
~~~
