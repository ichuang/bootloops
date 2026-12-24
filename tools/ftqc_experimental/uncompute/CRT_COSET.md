# Whole-register addition in a computational-basis CRT coset encoding

The logical input is an arbitrary N-qubit register, with integer basis labels
0 through B−1, where B=2^N. Choose a fixed span L=2^p and pairwise coprime
moduli mᵢ with product M ≥ (L+1)B. Write |r(j)⟩ for the tensor product
of one-hot digit words with the excitation on rail j mod mᵢ in digit i.
The physical basis and support of the input codeword do not depend on the
known addend. Use the following isometry at both external boundaries:

$$V|x\rangle=L^{-1/2}\sum_{j=0}^{L-1}|r(x+jB)\rangle.$$

The Chinese remainder theorem identifies the digit tuples with integers
modulo M. The integers in all these column supports lie in [0,LB), so each
column is normalized and columns of different x are orthogonal. The
isometry encodes a computational-basis word as an equal-sign superposition
of computational-basis rail words. No Fourier transform is part of the
specification. Coherent encoding, preparation from a conventional packed
binary memory, and decoding into that memory are external operations.

### Effect of a known addition

For any public integer 0 ≤ a < B, shift the rail excitation in every digit
by a mod mᵢ. This circuit permutes the full register by j ↦ j+a modulo M.
Even the largest translated integer is only (L+1)B−2, so no translated
component reaches the end of the CRT range. Let y=(x+a) mod B. If there is
no binary overflow, the actual output on x is exactly V|y⟩. If there is
overflow, the difference between the actual output and V|y⟩ is

$$\bigl(|r(y+LB)\rangle-|r(y)\rangle\bigr)/\sqrt L.$$

Every nonzero difference column has squared norm 2/L. Different y have
disjoint difference-column supports. The squared operator norm of the
difference between the two isometries is therefore 2/L when a>0 and zero
when a=0. Tensoring with a reference preserves operator norm. For two unit
vectors the trace distance is at most their Euclidean distance. Purification
and contraction under partial trace therefore give a uniform half-diamond
bound of min(1,√(2/L)). At the output use ideal rail recovery, project onto
the range of V, apply its inverse on that range and flag the complement.
This trace-preserving map contracts the same distance, including any abort.
Adding a separate upper bound on the probability of uncorrectable physical
faults covers a noisy translation and an arbitrary reference.

For N=512 and p=96 the canonical factors are the first 87 primes through
449. Their sum is 17,732 rails before routing and error-correcting
redundancy. For N=1024 the 142 factors through 821 total 52,519 rails.
Both have intrinsic error below 5.025 × 10⁻¹⁵. One isometry and one set of
moduli work for all 2^N known addends at a given width. The physical
routing, the protected qubit count, and the elementary noise bound require
their own replay. A fetch certificate with a packed BCH input supplies a
different boundary from V.

### Replay and controls

`coset_plan(N,p)` selects primes and produces an upward rational enclosure.
`verify_coset_layout` checks the guard and coprimality for a chosen set of
moduli. `verify_digit_shifts` binds a shift vector to a particular public
integer. From the BootLoops root run
`PYTHONPATH=tools python3 -m unittest ftqc_experimental.uncompute.test_crt_coset`.
The test enumerates integer-amplitude columns directly in digit coordinates,
computes every entry of their difference Gram matrix, and covers every
known addend at four small widths. A missing guard permits a translated
endpoint to alias another column, yielding an explicit nonzero off-diagonal
entry. Wrong rotations and shared CRT factors are refused.
