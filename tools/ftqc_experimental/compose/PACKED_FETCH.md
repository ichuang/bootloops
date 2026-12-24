# Three carries with a protected fetch from packed BCH memory

At 512-bit occupancy the joint upper bound on half the diamond distance
is **4.18758 × 10⁻¹¹** for the protected x₃ fetch and first three forward
carry stages at p = 0.0001. This round-up covers all eight settings of the
three public input bits and arbitrary entanglement with a reference.
The circuit reserves 25,696,704 physical qubits, at most 34 ticks and
873,687,936 qubit-ticks. The scope ends with restoration of the borrower
and raw memory layout, after the third carry updates its Fourier target.

The 512 data and 510 scratch wires occupy six receiver-label bits, one
independent dirty borrower and 1,015 logical slots in one
[[2047,1365,63]] BCH block. The input layout places x₃ on named slot 3.
The 63 physical coordinates realizing its Z parity adjoin the receiver
on a square grid. The other 1,984 BCH coordinates take a noisy idle in
every tick. Three concatenated Golay levels protect all 2,112 sites.
There is one 128-site active tile per inner coordinate. The input
encoding and final recursive syndrome recovery are ideal external
interfaces. The circuit uses independent elementary fault indicators
with arbitrary local Pauli labels. The bound charges every gate and
occupied idle in the complete tape, with no intermediate recovery.
[Address and pairing](../../ftqc_codes/BCH_ADDRESS.md),
[physical tape](../gadgets/BCH_FETCH_TAPE.md) and
[decoder argument](../decoders/RAIL_SHIFT_BOUND.md).

The verifier matches the three forward carries to the 512-bit compiler
prefix, checks all 128 raw generators and their pairwise phases at each
cut, and builds the terminal fault cones for each of the eight elementary
tapes. The union of the active and idle bounds allows correlations between
different logical rails. The receipt records physical resource counts,
individual contributions, and the limiting fault-cone paths. The next
packed sum operation has its own [joined diagnostic](../gadgets/BCH_WRITEBACK.md).

From the BootLoops root run

```sh
export PYTHONPATH=tools
python3 -m ftqc_compose verify tools/ftqc_compose/examples/packed-fetch-512.json tools/ftqc_compose/examples/packed-fetch-512.receipt.json
```

[Input specification](../../ftqc_compose/examples/packed-fetch-512.json) and
[certified receipt](../../ftqc_compose/examples/packed-fetch-512.receipt.json).
