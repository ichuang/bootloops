# Four forward carries with a packed x₃ sum

At 512-bit occupancy the four-carry prefix and x₃ writeback have a
half-diamond error bound of **4.60670 × 10⁻¹¹** at independent elementary
fault rate 10⁻⁴. The result covers all 16 public settings. Four concatenated
Golay levels use 654,827,940 physical qubits for at most 63 ticks, or
41,254,160,220 qubit-ticks. The full arithmetic comparator and its resource
advantage use a different encoding. This receipt covers a forward ripple
prefix on a revised input layout.

The 256-rail bank jointly represents eight label bits. It includes x₄ and
the Fourier labels of the third and fourth carry targets. The third target
starts zero. The original x₃ resides in BCH slot 3. Each of its 63 addressed
coordinate sites sits on the grid alongside the receiving bank and a dirty
borrower. The 1,984 other BCH sites idle through every tick. The 36 service
bits per inner coordinate begin with actual noisy preparations of raw |0⟩
and return to |0⟩ in the ideal circuit. Neither an encoded zero ancilla nor
an ideal intermediate recovery enters the calculation. The endpoint is
an ideal decoder. The arithmetic checker matches the first four forward
operations to the compiler and verifies the raw signed Clifford action
and x₃ update against integer majority. [Circuit and compiler checks](../gadgets/packed_four_window.py).

## Reading the raw bus and correcting the data

There are 320 active encoded sites per coordinate and 36 raw bus bits.
Let E be the endpoint Pauli and P₀ any Pauli consistent with all measured
data stabilizers. Then E P₀ has a well-defined logical X and Z class on
each of the 320 active data sites. Measure each returned raw bus bit in
the computational basis. The result gives its physical X error exactly,
including errors from the cold preparation. A physical Z on an intended
final |0⟩ has no effect on the output.

The decoder chooses 640 binary linear functions before observing faults.
A function can include any data sector and any measured bus X bit.
To obtain its physical syndrome representative, XOR the selected physical
sectors of P₀ and the selected bus readout words, bit by bit across the
inner coordinates. The true physical error projected onto the same
function differs from this representative by a data-code normalizer.
The two logical cosets therefore give two competing assignments of the
function to the unknown logical class of E P₀. Choose its minimum-weight
coset across all four levels. The data restrictions of all chosen masks
have verified rank 640. Solving those binary equations and applying the
result with P₀ corrects the data whenever all 640 estimates are right.
The whole procedure uses stabilizers and the recovered raw buses. It
needs neither a BCH logical measurement nor an arithmetic operation in
the decoder. [Terminal correction](../decoders/window_margin.py).

The compiler proposes masks using forward propagation of all elementary
Pauli generators, then verifies every cone by a backwards propagation
of its terminal Pauli observable. The first tick substitutes one ledger
entry at exactly the location of each physical preparation; post-location
faults propagate through the same suffix. At 63 ticks the two largest
verified cones have 838 and 732 sources per inner coordinate. They have
805 and 703 sources on the 61-tick tapes.

## Conditioning on the number of negative child margins

For each Golay child let M be the minimum weight in the wrong logical class
minus the minimum weight in the true class. A decoder error implies M ≤ 0.
A cone with c elementary locations is dominated by independent marks of
probability q = 1−(1−p)ᶜ across its inner coordinates. Conditional on k
marked sites of a child, each k-subset is equally likely. For an odd
logical word of weight w to give margin at most m, at least
ceil((w−m)/2) of its sites must be marked. Sum the hypergeometric counts
over all logical words and cap at the size of the mark shell. This bounds
the cumulative distribution at every odd integer from −7 to 7. Round each
CDF value upwards to a multiple of 2⁻³². The resulting discrete variable
is stochastically smaller than the mark-dependent lower margin. Independent
copies of this comparison variable are valid on disjoint child blocks,
even when the fault labels depend on the joint mark pattern.
[Golay coset and mark-shell proof](../decoders/TRANSPORTED_GOLAY.md).

Denote the rounded integer masses by aₘ, with denominator B = 2³².
Encode the negative and positive masses in polynomials R and U, respectively.
A mass at m uses the monomial of degree (m+7)/2, so polynomial products
count sums of margins. Put r=R(1), u=U(1). For an outer block of 23 children,
K is the number of negative draws. A fixed outer logical word of weight w
contains j of those K draws. The counting polynomial for the sum on the
selected word, in the entire K shell, is

```text
∑ⱼ binom(w,j) binom(23−w,K−j) Rʲ Uʷ⁻ʲ rᴷ⁻ʲ u²³⁻ʷ⁻ᴷ⁺ʲ.
```

Its coefficients through degree floor((m+7w)/2) count the candidates for
an outer margin at most m. Sum over the Golay logical weight spectrum
and cap at the shell size binom(23,K) rᴷ u²³⁻ᴷ. Summing over K and
dividing by B²³ gives an upper CDF for the two-level margin. The underlying
inequality compares any wrong parent assignment with the assignment
that takes the best representative in each child's true class. A wrong
assignment differs on an odd parent logical word, so its excess cost is
at least the sum of child margins on that word. Translation by a logical
of weight 49 also bounds the magnitude of the two-level margin by 49.

From that CDF compute an upper bound b on E[(37/25)⁻ᴹ]. Each of the
last two levels replaces b by the Golay logical enumerator ∑ A_w bʷ
using disjoint child mark envelopes. Markov's inequality bounds the final
failure probability. For cones of size at most 750 the earlier four-level
moment bound with tilt 37/20 suffices. The code performs integer
polynomial multiplication and rational upward rounding. The independent
oracle checks the conditional CDF with a separate integer recurrence.
The final union covers the active estimates and both data sectors of
every idle BCH site. It permits correlated estimates on different rails.
[Independent margin oracle](../decoders/test_window_margin_oracle.py).

From the BootLoops root, replay the entire circuit and run its component
tests.

```sh
export PYTHONPATH=tools
python3 -m ftqc_experimental.compose.packed_four_window --verify tools/ftqc_experimental/compose/examples/packed-four-window-512.receipt.json
python3 -m unittest ftqc_experimental.gadgets.test_packed_four_window ftqc_experimental.decoders.test_window_margin ftqc_experimental.decoders.test_window_margin_oracle
```

The [512-bit receipt](examples/packed-four-window-512.receipt.json) gives
the physical tape digest, masks, source histogram, signed action, resource
counts, and rational error bound for each public setting.
