# Known 512-bit addition in 54 ticks

The circuit uses **93,720 physical qubits for 54 elementary ticks**, or **5,060,880 peak-qubit-ticks**. For every 512-bit classical command and every input entangled with a reference, independent elementary fault probabilities at most $10^{-4}$ give a flagged output channel with half-diamond distance at most **$9.7097160\times10^{-11}$**. The earlier full-word polynomial adder uses 35,644,590 qubit-ticks. The 37,227,796 qubit-tick lower bound for the specified reversible Cuccaro family exceeds this circuit's product by a factor of 7.35599. The comparison uses each design's own ideal encoding and fixed mathematical terminal decoding. Physical preparation, syndrome extraction at the output, conversion to common storage and repeated-call recovery require additional constructions. [Input](examples/runway-adder-512.json) · [Receipt](examples/runway-adder-512.receipt.json) · [Comparator hypotheses](../ftqc_experimental/compose/CUCCARO_SCREEN.md)

## Independent chunk translations

Use twelve radix chunks indexed from the low end, eight of 43 bits followed by four of 42 bits. Write $R_i=2^{w_i}$ and $x_i\in[0,R_i-1]$. Set $H=3{,}250{,}000$, $J=2H-2$, and $j_{-1}=0$. Independently sum over $j_i\in[0,J]$ with amplitude proportional to
$h(j_i)=\min(j_i+1,2H-1-j_i)$. The computational label of chunk $i$ is the integer

$$
z_i=x_i+R_i j_i-j_{i-1}+J.
$$

Encode $z_i$ by ordinary residues in the twelve distinct primes 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67 and 71. All chunks reuse these primes. On a public command $a$ add its chunk $a_i$ to each of those residues. Each chunk's translated integer lies in $[0,(R_i+1)J+2R_i-2]$. The common CRT product $57{,}521{,}511{,}525{,}285{,}752{,}531$ exceeds this upper endpoint. Each observed tuple therefore determines its integer labels, before and after translation. From $z_0-J$ recover $x_0$ and $j_0$ by radix division, then iterate on $z_i+j_{i-1}-J$. This proves that different $(x,j)$ inputs give different labels. The product amplitudes normalized by $\|h\|_2^{-12}$ define a fixed isometry $V$.

Let $x'_i$ be the ordinary modular sum and $c_i\in\{0,1\}$ the carry out of chunk $i$, including the overflow of the top chunk. The identity $x_i+a_i=x'_i+R_i c_i-c_{i-1}$ gives

$$
 z_i(x,j)+a_i = z_i(x',j+c).
$$

The recursion just given recovers $x'$ and the unique integer $j+c$ even when an upper boundary is exceeded. Thus a translated column can overlap exactly one initial code column. Its overlap there is the product of one-step overlaps for the outgoing carries. Extend $h$ by zero to the integer line. Its squared norm is $H(2H^2+1)/3$. Its $2H$ nonzero first differences have magnitude one. Hence the normalized one-step overlap is $\gamma=1-3/(2H^2+1)$, and a column with $k$ carries has overlap $\gamma^k$.

The terminal decoder measures the range of $V$, inverts $V$ on success, and flags the complement. In the ideal-addition frame the success operator $A$ is diagonal, with entries $\gamma^k$, and $\delta=\|I-A\|\le1-\gamma^{12}$. On any input density operator with a reference, $\rho-A\rho A=(I-A)\rho+A\rho(I-A)$ has trace norm at most $2\delta$, while the abort probability is at most $1-(1-\delta)^2$. Half the sum bounds the intrinsic channel error by $3.4082841\times10^{-12}$. The physical error bound below adds by convexity. Carry runways and their arithmetic context are documented in the [uncomputation guide](../ftqc_uncompute/GUIDE.md).

## Binary blocks, physical routes and costs

Each prime residue uses the fixed monic polynomial digit isometry. Its symbol distance is $(m+1)/2$, and shifting all full symbols by $-2a_i$ applies the desired field addition exactly on any encoded state. For $m\le43$ each symbol uses the CSS code whose five checks in both sectors are the constant row and the four coordinate rows of $\mathbb F_2^4$. All pairwise overlaps have even weight. The rows are independent, giving a $[[16,6,4]]$ code. Its columns have distinct four-bit suffixes and first bit one, so any one, two or three are independent. The four columns of a two-dimensional affine plane sum to zero, and their weight-four indicator lies outside the affine check span, whose nonconstant words have weight eight. The singleton recovery corrects every one-line Pauli and flags all weight-two Paulis. A weight-two Pauli can share a singleton's syndrome only if their product commutes with all checks, which would require a nonidentity commuting Pauli on three or fewer sites.

For the other six primes, use the established even-length parity CSS block with the all-ones row in each sector. It flags every nontrivial singleton. Computational basis representatives in both codes extend the check space to its binary orthogonal complement. Unused logical slots start at zero. The fixed decoder measures the CSS syndrome, applies the singleton correction when available, and declares unhandled syndromes as erasures. Its surviving alphabet projection and the polynomial digit recovery handle leakage and mixed errors as in the existing construction. [Polynomial field code](../ftqc_codes/POLYNOMIAL_DIGIT.md) · [Binary-symbol decoder and mixed radius](../ftqc_decoders/POLYNOMIAL_SYMBOLS.md)

Each binary coordinate has its own rectangular square-lattice mesh. These rectangles can be placed in disjoint strips of a common grid. Only the reserved sites carry qubits. Every nearest-neighbor SWAP occupies three CX ticks, and every unused qubit idles through the shared deadline. The certificate traces every real and dummy destination for all 562 prime/shift combinations. Dummy outputs are discarded. Each chunk occupies 7,810 sites, including padding. The example $a=2^{512}-1$ compiles to 675,960 CXs and 3,708,960 one-qubit idles. Gate counts depend on the command. The area, deadline and certified upper channel error apply to every command. [Two-pass mesh](../ftqc_gadgets/CYCLIC_MESH.md)

## Integrating private locations

Follow each real output bit backwards through the completed SWAPs. At each tick its line can acquire an error from its idle or the current SWAP's CX. A marked CX in a SWAP between two real tokens may affect both lines. If the companion is a dummy only one real line counts that indicator. Entire SWAPs after the faulty one permute the Pauli errors exactly. All bit planes follow the same route on disjoint hardware.

For a given real field symbol, let $s$ be its number of shared ticks per bit line and $D-s$ its private ticks. A bit line is marked when it encounters any faulty location. Independent indicator rates at most $p$ can be increased to homogeneous $p$ for the increasing charge functions below. Conditional on the shared indicators, let $K$ be the number of the $n$ lines already marked. Marginally it has the distribution $\mathrm{Bin}(n,1-(1-p)^s)$. The number of additional marked lines has conditional law $U\sim\mathrm{Bin}(n-K,1-(1-p)^{D-s})$. Mark-count charge $C$ is zero below the threshold $t$, one at $t$, and two above it, where $t=2$ for the affine block and $t=1$ for parity. In all label cases the charge bounds erasures plus twice unlocated symbol errors. A polynomial digit recovers if the sum of these charges is below its distance $d$.

For $y>1$, average $y^C$ over all private variables first. The resulting factor is $g_s(K)=\mathbb E_U[y^{C(K+U)}]$. Factors for different symbols have disjoint private variables. Each remaining independent variable enters at most two factors. Iterated Cauchy–Schwarz (the read-two inequality) and Markov's inequality give

$$
\Pr\{\text{digit failure}\}
\le y^{-d}\prod_{i=1}^{m}\left(\mathbb E[g_{s_i}(K_i)^2]\right)^{1/2}.
$$

For fixed total $D$, conditioning on the first $s$ tick indicators of all rails gives $g_s=\mathbb E[y^C\mid\mathcal F_s]$ on one fixed iid Bernoulli tape. Its second moment increases with $s$ by conditional Jensen. The physical positions of these shared ticks have no effect on the single-symbol marginal. Sort the $m$ exposures in each actual route and take the maximum at each rank across all shifts. Substituting this one histogram therefore bounds every route. For the whole computation sum the individual bounds over twelve digits and twelve chunks. This gives $9.3688876\times10^{-11}$, with arbitrary Pauli labels on the indicated operands. The event guarantees one input-independent terminal recovery for all admitted errors, including inputs entangled across different digits.

The evaluator raises both private and shared marking probabilities to rational upper bounds. Its tail polynomials are expectations of increasing nonnegative functions of the marks, including the product of two replicas with independent private tapes and the same shared tape. Coupling justifies both roundings. It rounds each second moment upward, selects a rational tilt from a fixed grid, and rounds the final square root upward with integer arithmetic.

## Replay and controls

Use this example when a full-word CRT mesh is expensive and the endpoint admits a coherent radix lift. Run from the BootLoops root.

```sh
export PYTHONPATH=tools
python3 -B -m ftqc_compose.runway_adder tools/ftqc_compose/examples/runway-adder-512.json --verify tools/ftqc_compose/examples/runway-adder-512.receipt.json
python3 -B -m unittest ftqc_compose.test_runway_adder
python3 -B -m ftqc_compose check tools/ftqc_compose/examples/runway-adder-512.json -o /tmp/runway-wrapped.json
python3 -B -m ftqc_compose verify tools/ftqc_compose/examples/runway-adder-512.json /tmp/runway-wrapped.json
```

The small-word oracle builds every column explicitly, then evaluates every matrix element of the projected ideal addition for every command. Further tests enumerate all weight-one and weight-two affine-block Paulis, compare the moment polynomial with direct enumeration on two replicated fault tapes, and trace output cones in reverse on all shifts of three small meshes. Replacing a shared tick by a private one changes the replicated moment strictly. Insufficient CRT capacity and duplicate primes cause certification to fail. The new evaluator wraps the existing mesh, polynomial code and parity decoder because the full-word compiler and its fault bound do not represent radix carries or distinguish private CX/idle faults.

An independent paired-copy audit evaluates the one-symbol moments with a 55-digit dynamic program over line marks, traces both output cones of every shared gate backwards for every shift, and recomputes the full cost and bound. Its three scaled radix instances also exercise signed offsets, top overflow and a deliberate CRT collision. From the BootLoops root run

```sh
PYTHONPATH=tools python3 -B -m ftqc_compose.runway_audit tools/ftqc_compose/examples/runway-adder-512.receipt.json
```

## Eight-bit public addition with an overflow output

Use profile `runway-cq-carry-1` for the declared native-to-native channel on a square grid. The input is the fixed coherent runway encoding of a nine-bit word with its most significant bit initialized to zero. The first eight little-endian bits carry the quantum argument. The fixed mathematical output recovery produces nine logical bits and a flag. A standard CSS input or physical implementation of the recovery requires a separate conversion proof and resource bill.

The executable descriptor fixes `width=8`, `addend=173` and selects the `fused` or `split` tape. The interval of possible sums is [173,428]. Nine-bit modular addition therefore implements addition with carry on this subspace, including an input entangled with a reference. The uniform nine-bit half-diamond bound applies after precomposition with the isometry appending the zero wire. It applies again after relabeling the top output bit as the carry. These maps are channels with diamond norm one.

Both tapes use chunk widths (4,5), height 10000, and primes 23,29,31 with affine16 and 37,41 with parity inner protection. The boundary and decoder are identical. Each digit stores its bit planes in disjoint rectangular strips. The fused tape applies the chunk shift once. The split tape applies its odd part followed by the remaining even part, using the same placement. Integer shifts add exactly in each prime field. Every physical stage charges all its CX and idle ticks. Intermediate states remain encoded. The joint fault bound follows each initial symbol through the entire swap sequence and counts each CX affecting two real tokens as shared. Gates in different planes have disjoint elementary fault indicators. Conditional on the shared indicators the read-two bound in this guide applies to the measured exposure histogram for the whole tape. The sum across digits uses a union bound.

From the BootLoops root run either checked-in descriptor:

```sh
PYTHONPATH=tools python3 -B -m ftqc_compose.runway_adder tools/ftqc_compose/examples/runway-carry8-fused.json
PYTHONPATH=tools python3 -B -m ftqc_compose.runway_adder tools/ftqc_compose/examples/runway-carry8-split.json
PYTHONPATH=tools python3 -B -m unittest ftqc_compose.test_runway_adder
```

`compile_carry_pilot` returns the bound physical schedule. A swap layer takes three directed CX ticks. All other sites idle. `certify_carry_pilot` hashes that schedule, reports peak occupied sites and elapsed elementary ticks, and gives `V_active` in active site-ticks (two per CX). Error fields are exact rational upper bounds in worst-case half-diamond distance. `target_met` compares with the inclusive budget of 1/1000000 under the stated native boundary. Organizer-selected `digits` defaults to 28 decimal places for the outward-rounded moments and may be raised. A malformed descriptor raises ValueError. The unit battery checks the interface, integer ledgers, sensitivity to both schedules, historical compatibility and tighter rounding. Award eligibility also requires an independent release gate and the organizer's pinned judge.

### Entrant-defined shift factorization (development profile)

The proposed `runway-cq-factors-1` grammar admits arbitrary signed translations in each chunk while fixing the original native boundary. Supply `width=8`, `addend=173`, `chunk_shifts` and `packing`. List the shifts of the low chunk first, then the high chunk, in chronological order within each list. Each list may contain one through four integers in [−31,31], with integer sums 13 and 10 respectively. Extra keys, unknown profiles and unsupported values return ValueError. The bounded grammar limits work to at most forty canonical per-prime routes before the digit-bound checks. The organizer selects the precision and runs the checker in its bounded process.

`fixed` packing reserves the common mesh deadline for each stage, then idles any chunk that finishes early. With `compact` packing each region omits its entirely empty swap rounds, begins its next stage immediately, and idles after its last occupied layer through the shared deadline. Each compaction removes identity layers only. Across the occupied stages the translation composes over each prime to the checked chunk addend even when an intermediate shift is negative. No intermediate recovery is applied. Physical exposures are computed on the new continuous tape. The returned exact bound, score, schedule hash and acceptance predicate have the same meanings as for the original native boundary. The organizer can invoke `certify_carry_pilot(descriptor)` or use:

```sh
PYTHONPATH=tools python3 -B -m ftqc_compose.runway_adder tools/ftqc_compose/examples/runway-carry8-factored.json
```

The development example implements the low chunk as +16 then −3 and the high chunk as +10. The tests check invalid translation and bounds before routing, reject a faulty nonlocal generated coupling, and compare the unchanged receipts of the original profiles. Season admission requires separate review under a new release pin.
