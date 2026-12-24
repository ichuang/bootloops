# Four forward carries and one selective BCH sum in a revised receiver

At elementary fault probability at most $10^{-4}$ the whole-prefix half-diamond error is at most **$4.60670\times10^{-11}$** over all 16 public-bit settings. Four concatenated Golay levels, 654,827,940 occupied qubits and at most 63 ticks implement the four forward carries and the $x_3$ sum. This covers arbitrary reference entanglement. [Physical receipt](../compose/examples/packed-four-window-512.receipt.json).

This circuit uses a 256-rail one-hot receiver from the input boundary. Its label has bits $(x_0,x_1,c_1,x_2,d,v_3,x_4,v_4)$ in increasing significance. The first two output carry targets $c_1,d$ are computational label bits. The last two targets are the Fourier transforms of label bits $v_3,v_4$. A logical input with initial values $t_3,t_4$ has branch amplitude $(-1)^{t_3v_3+t_4v_4}/2$. The circuit requires $t_3=0$. It permits arbitrary initial $t_4,c_1,d$; the clean arithmetic input sets all four targets to zero. All input superpositions and reference entanglement subject to this condition are allowed.

The borrower is the independent data bit $x_5$. The exact same [packed BCH basis](../../ftqc_codes/BCH_ADDRESS.md) holds the 1,013 other workload ports, with $x_3$ on slot 3. Assign remaining packed wires in increasing compiler-ID order to the remaining slots in increasing order. Thus all 512 data and 510 arithmetic scratch ports have a specified home. On clean arithmetic input, the fixed receiver isometry uses only $c_1=d=0$ initial labels and equal-sign Fourier branches. This is an external receiver encoding of the data. It requires no separate supply of encoded $|0\rangle$ for the first four targets. The remaining arithmetic scratch in the packed input has the workload's usual clean initial value; the circuit itself tolerates arbitrary values in all untouched BCH slots. The 36 temporary sites in each replicated tile receive elementary noisy preparations during the tape.

Compared with the [registered fetch layout](../compose/PACKED_FETCH.md), $x_4$ and the fourth target move into the receiver at the initial encoding, $x_5$ becomes the borrower, and the packed port assignment changes beyond the named $x_3$. This circuit starts from its stated encoding. Conversion from the earlier 64-rail receiver has a separate cost and proof obligation. The [fourth-stage stabilizer obstruction](packed_fourth.md) applies to that earlier receiver.

## Actual carry ports and the required phase

The first two forward stages implement their ordinary majority-controlled rail permutations on the full eight-bit label. The two targets remain accessible as their own label bits, including on outputs with a reference. Denote the updated second carry by $d$, the packed input by $b=x_3$, and $h=x_4$. For public third and fourth stage bits $k,l$, the required carries are

$$
C_3=(k d)\mathbin\oplus((d\oplus k)b),\qquad
C_4=(lh)\mathbin\oplus((h\oplus l)C_3).
$$

The physical phase for updating both Fourier targets is $(-1)^{v_3C_3+v_4C_4}$. Define $u=v_3\oplus v_4(h\oplus l)$. Its exponent is the sum modulo two of an ordinary unary label predicate $kdu\oplus v_4lh$ and the data-dependent term $b(d\oplus k)u$. A physical Z on each occupied rail satisfying the unary predicate implements the first term. The circuit supplies the second by a CZ with the coherently fetched packed parity. A following controlled logical X adds $d\oplus k$ to $x_3$. The return restores its full BCH encoding after this update. The first four carried outputs remain available. The write is an early sum update for this prefix; a continuation using the original $x_3$ in a reverse carry must supply the appropriate reversible schedule.

## Square-grid circuit

The receiver has four 64-rail banks, one for each $(h,v_4)$. Its two 32-rail halves are separated by $v_3$. In every half, a horizontal matching toggles the first carry label, a vertical matching toggles the second, and three local CXs implement each matched SWAP. The two selected rows $d\ne k$ are then XORed across their intervening row. Folding each remaining row to the service edge produces the desired occupancy parity there. Copy the left and right parities into two distinct initially zero service lanes.

Exactly one bank satisfies $v_4(h\oplus l)=1$. The left lane should hold the $u=1$ contribution from this bank. To exchange its two lane values, use a local middle qubit prepared in zero. Copy each side into the middle, then copy the middle to each side. The two sides now hold the exchanged values. The middle retains their XOR until the return circuit clears it. Fold the two service lanes down to their edge sites. Their values are

$$
F=\bigoplus_{w:(d\oplus k)u=1} n_w,\qquad
G=\bigoplus_{w:(d\oplus k)(1\oplus u)=1} n_w,
$$

where $n_w$ is the occupation of rail $w$. With one excitation, $F$ selects the required phase and $F\oplus G=d\oplus k$.

In parallel, the [two-Pauli transfer](BCH_FUSED.md) concentrates both $X$ and $Z$ of packed slot 3 onto the borrower. The signed verifier checks this concentration on every contributing raw generator. Apply CZ between the borrower and $F$ using H, CX, H. Then apply CX from $F$ and $G$ into the borrower. Reverse both sides, leaving every service site in zero and the borrower restored. The memory reduction runs early and its inverse finishes late. In the compact receiver geometry the potentially exchanged lane pairs lie near the borrower. Disjoint receiver gates run as soon as their operands are ready.

A tile has 256 rail sites, 32 service-lane sites, four service-bridge sites, one borrower and 63 BCH coordinates. All 36 service sites in **each physical coordinate copy** start vacant and receive noisy $|0\rangle$ preparation in tick one; every input site idles in that tick. The other 1,984 BCH coordinates idle throughout. The measurement-free tape then uses nearest-neighbor CX, H, Z and I. Its duration including preparation is 63 ticks for $k=0$ and 61 for $k=1$.

## What the raw verification establishes

The physical reduction runs on ordinary prepared zeros at each copy; it has no encoded-ancilla supply. The verifier checks all 320 independent raw input generators whose values are unrestricted. The conjugated Z generators establish preservation of the computational vacuum at each cut. The X components, generator signs, and every pairwise phase coefficient determine the signed map on *all* computational raw input words with the 36 service inputs set to zero. Thus their terminal physical state factors as $|0\rangle^{\otimes36}$ on arbitrary data inputs, including inputs with different gauge representatives in different coordinate copies.

The induced data map is a fixed rail permutation, CNOTs implementing the controlled packed X and diagonal signs linear or quadratic in raw bits. These operations are Clifford on the data coordinates. Applying the same induced map transversally acts as that Clifford on the inner CSS blocks with the specified self-dual transversal menu. The fixed outer BCH pairing makes the packed parity constant over each encoded coset. Together these facts lift the raw calculation to the stated logical action without assuming a service qubit was ever encoded. For ledger propagation a first-tick I can stand for a preparation only after the actual tape has been checked for the required cold operations: both post-operation fault models have the same allowed Pauli source at that physical location.

Run from the BootLoops root

```sh
PYTHONPATH=tools python3 -m unittest -v ftqc_experimental.gadgets.test_packed_four_window ftqc_experimental.decoders.test_window_margin_oracle
PYTHONPATH=tools python3 -m ftqc_experimental.compose.packed_four_window --verify tools/ftqc_experimental/compose/examples/packed-four-window-512.receipt.json
```

`prepared_window_tape(bits)` returns the occupied elementary preparation-and-Clifford tape. `verify_prepared_window(bits,tape)` checks its conditional raw isometry. The tests compare all 16 public settings against the compiler's first four forward carries and also evolve signed four-term Fourier inputs with an independent integer path sum. They reject a missing preparation, a missing control coupling, and a sign error.

The terminal recovery reads each restored cold bus in the computational basis, obtaining its physical X errors directly. A phase fault on a factorized zero bus has no effect. The data decoder uses 640 independent binary functions of the endpoint Pauli errors. The archived rank proves that these functions fix the logical correction on all 320 active data coordinates. The decoder charges the 1,984 additional BCH coordinates separately; it assumes no known outer BCH syndrome. Its marks use actual elementary locations, with independent indicators but arbitrary local Pauli labels. The largest scalar cone has 838 opportunities for $k=0$ and 805 for $k=1$. The two-level margin calculation conditions on the number of negative child margins in an independent, mark-only dominating distribution, caps each shell's union bound at that shell's mass, and propagates its exponential moment through the remaining two levels. A separate test reconstructs every public tape's histogram by forward single-Pauli injection and every case bound by ordinary integer dynamic programming rather than packed-polynomial arithmetic. [Decoder](../decoders/window_margin.py), [independent oracle](../decoders/test_window_margin_oracle.py).

## Scaling beyond the fourth carry

With four concatenated Golay levels, each physical tile pattern has $23^4=279{,}841$ coordinate copies. Counting the 356 tile sites and 1,984 waiting BCH sites gives 654,827,940 occupied physical qubits and at most 41,254,160,220 qubit-ticks. The prior 64-rail receiver stored six independent label bits. Storing two additional bits in this fixed one-hot receiver multiplies its number of rails by four; in general a joint one-hot bank for m binary label bits uses $2^m$ rails.

There is also a circuit-wide obstruction to an efficient *exact*, reusable version of this strategy. Suppose the ideal measurement-free Clifford tape returns a complete N-bit register to the same fixed encoding after incrementing it by one, with every auxiliary returned to its original state. The clean auxiliary states can be included in the input isometry. Repeating the tape on this invariant subspace gives a logical channel of order $2^N$. The exponent of two in a Clifford's projective order on Q binary qubits is at most $1+\lceil\log_2(2Q)\rceil$. This gives $Q\ge2^{N-3}+1$ for $N\ge3$, hence at least $2^{509}+1$ qubits at width 512. Preparing the raw bus again does not evade this argument when its ideal state already returns exactly to its original zero. [Clifford-order theorem and proof](../../ftqc_uncompute/CLIFFORD_ORDER.md).

This bound addresses an exact restored encoding and clean auxiliaries. A prefix that supplies an intermediate carry, an approximate coset encoding with a measured endpoint, and an implementation with genuine non-Clifford operations have different hypotheses.
