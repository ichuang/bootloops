# Two surface-code carry gates with a complete physical role conversion

A five-register, nearest-neighbor Clifford+T circuit first applies $\mathrm{CCX}(A,B;C)$ and then $\mathrm{CCX}(C,D;E)$ using the **updated** $C$ as its second-stage control. It preserves arbitrary encoded inputs and their reference entanglement in the absence of faults. At one Reed–Muller level a single terminal decoder corrects **every one of the 1,344,096 single-location Pauli choices** on the full circuit. The six gauge changes use live data as temporary workspace and require **zero ancillas**. The layout uses 675 data qubits and 652 ticks.

**This circuit fails the $10^{-10}$ benchmark.** An allowed noise law on nine data sites gives half-diamond error at least $8.7327753854782\times10^{-5}$ for any decoder. The same idle-string mechanism first exceeds the benchmark after **39 ticks**. [Exact receipt](examples/cuccaro-six-pivots.receipt.json) · [Role-conversion bounds](CUCCARO_ROLE_BOUNDS.md)

## Circuit and signed action

Each register has fifteen ordinary distance-three surface patches. At the outer level $A,B,D$ start in the ordinary RM15 encoding and $C,E$ in the dual. Fifteen disjoint 16-tick physical Toffolis act on corresponding $A,B,C$ patches. A six-step Clifford circuit changes the outer stabilizers of $C$ to the ordinary encoding while preserving its logical bit and phase. The next fifteen physical Toffolis consume corresponding $C,D,E$ patches, leaving $E$ dual. All five blocks are present on a $45\times21$ grid. Each three-patch installation matches the previously verified 16-tick gate with its own placement. The shared $C$ patch serves as the first target and then as a control. Unused grid positions remain empty. [Three-patch physical gate](surface_universal.md)

At each pivot an even pair of outer words $u,v$ has odd overlap, and $X^u$ stabilizes the current input. The unitary $W=(I+Z^vX^u)/\sqrt2$ therefore sends each current coset onto its intersection with $v^\perp$, with positive equal amplitudes. Both logical bits undergo the same projection and normalization. The verifier sums the **signed** amplitudes of both columns at every pivot. The sixth pivot returns the complete ordinary simplex coset. [Algebraic pivot sequence](CUCCARO_GAUGE.md)

Inside each child patch, a right column represents logical X and a bottom row represents logical Z. Their physical product gives $Z^vX^u=i^kP$ with $P$ Hermitian and odd overlap count $k$. Apply single-qubit basis changes to rotate the occupied X, Y, and Z factors of $P$ into Z. Compute that parity on a live root using a nearest-neighbor CNOT tree. Process leaves toward the root. When a marked leaf has an unmarked parent, a CNOT first marks the parent in the propagated Z word. A CNOT in the other direction then clears the leaf. A marked parent needs only the clearing gate. The circuit rotates the collected parity by S-dagger for $k=1\bmod4$ or S for $k=3\bmod4$, then reverses the entire Clifford computation. This conjugation by a reversible network works on arbitrary initial states of all intermediate data. The six rotations total 620 ticks. The full two-carry circuit has 437,456 distinct elementary fault locations and 440,100 occupied qubit-ticks.

The compiler checks nearest-neighbor matching at every tick and verifies the positive signed root Pauli of each physical parity circuit. A second implementation propagates all 1,350 physical X and Z generators, including spectators, through the complete installed Clifford tape and compares their signs to the product of the six analytic rotations. A reversed physical phase and a corrupted gauge pair each fail their respective test. [Independent signed-generator tests](test_cuccaro_six_pivots.py)

## External syndrome recovery for any single fault

In the terminal mathematical decoder first undo the last physical Toffoli layer ideally, then use the five block syndromes and apply the corresponding recovery, then apply the last logical Toffoli. The physical circuit executes both Toffolis and all six pivots. For each Pauli record the commutation bits of the 670 independent stabilizers and both logical Paulis of each of the five blocks in the code just before the second carry. Two Paulis differing only by a stabilizer have the same full signature. Equal stabilizer syndromes with different logical signs would preclude the specified common Pauli correction.

For the converter's Clifford locations the checker propagates the terminal signatures backwards and tests every one- and two-qubit Pauli label, including all data idles. Its 1,273,896 nonidentity choices yield 8,313 distinct syndromes, all with a unique logical action. For the first 16 ticks, propagate every local error through the remainder of its physical Toffoli and through the converter. For the final 16 ticks, transport each error backwards across its local gates to the common decoder frame. For T and T-dagger both possible Pauli terms enter the test. Taking their union can enlarge the error span. The 14,470 syndromes in the full union, including the clean branch, still have a unique logical sign each. Syndrome measurement and one fixed correction thus restore arbitrary coherent combinations of the allowed terms. These are finite, all-location checks of the clean and single-fault cases.

## The limiting storage error

The top data rows of the first control's patches 1, 2 and 3 comprise physical sites $0,1,2,9,10,11,18,19,20$. Each row represents its child logical Z. Their outer product is an ordinary RM logical Z, and every one of these nine sites idles for all 652 ticks. Permit independent Z faults at rate $p=10^{-4}$ on just these idles. After $t$ ticks, each site has an independent odd parity with probability $q(t)=[1-(1-2p)^t]/2$. All those faults commute through the circuit and can be placed at the endpoint.

A subset and its complement differ by logical Z. A genie may reveal which pair occurred while hiding the choice within it. On a logical Bell input even the genie-assisted decoder loses at least the smaller posterior mass, because the two Bell states differing by logical Z are orthogonal and their recovery overlaps sum to at most one. Averaging gives the half-diamond lower bound $\Pr[\mathrm{Bin}(9,q(t))\ge5]$. Exact rational evaluation at 38 ticks gives an upper bound of $9.677649\times10^{-11}$ on this witness. At 39 ticks it gives a lower bound of $1.1010673\times10^{-10}$. At 652 ticks the lower bound exceeds $8.732775\times10^{-5}$. Any successor that leaves these nine sites idle with the same logical interpretation for 39 ticks faces this exclusion. Breaking that exposure removes this witness and leaves the remaining circuit noise to be bounded. [Complementary-pair recovery argument](CUCCARO_ROLE_BOUNDS.md)

This is an actual physical role handoff at one RM level with an explicit finite-noise failure. Extending the conversion to the seven-level gate or applying the proof to every stage of a 512-bit ripple requires an installation that protects storage and counts faults through the intervening operations.

From the BootLoops root run

~~~sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_experimental.compose.test_cuccaro_six_pivots
python3 -B -m ftqc_experimental.compose.cuccaro_six_pivots --verify tools/ftqc_experimental/compose/examples/cuccaro-six-pivots.receipt.json
~~~
