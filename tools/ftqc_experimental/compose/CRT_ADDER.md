# Protected addition of a known 512-bit integer

For every classical addend and every quantum input including a reference, the
512-bit CRT coset circuit has whole-adder half-diamond distance at most
**2.0974100 × 10⁻¹¹** at p = 0.0001. It occupies **20,578,950 physical qubits**
for **189 elementary ticks**, or **3,889,421,550 qubit-ticks**.

## Input, output and schedule

Set B = 2^512 and L = 2^72. A fixed isometry encodes the logical integer x as
the uniform coherent sum of the L integers x+jB, each stored as one-hot
residues in the first 84 prime moduli. Their product exceeds (L+1)B. This
is an encoding of the entire quantum word. Its definition is independent of
the addend a. Each digit mesh includes every padding site in its initial
encoded state. Circuit costs start at this ideal encoded input and stop at
the fixed ideal terminal decoder. Conversion to or from the earlier packed
BCH layout would require another physical circuit. The [BCH fetch
certificate](PACKED_FETCH.md) has its own input and output interfaces.

Classical compilation fixes the shift of each digit to a modulo its prime.
All shifts run concurrently. Each physical coordinate has a separate copy
of a square nearest-neighbor digit mesh. The copies can be placed side by
side on the grid. Row, column and row passes permute the rails in at most
63 SWAP rounds for the largest prime, 433. Every matched pair executes
three physical CXs, and every unused site idles through the common deadline.
The meshes contain 17,514 binary sites across all digits per coordinate.
The receipt includes individual route digests, physical CX and idle counts
for the selected addend, and uniform space and depth. The archived addend
is B−1. All 16,401 distinct digit rotations for the 512-bit layout have
also been checked, including every padding site, for a total of 4,900,218
basis columns. [Grid routing proof](../gadgets/CRT_ROTATION.md)
and [exhaustive route receipt](examples/crt-routes-512.receipt.json).

## Half-diamond guarantee

A translated integer lies below the CRT modulus product for every input.
If x+a reaches B, the actual column differs from the ideal encoded column
at two ends of its coset. Their squared norm contribution is 2/L, and
different input columns have disjoint differences. The operator-norm
bound therefore gives half-diamond distance at most **2.0579516 × 10⁻¹¹**
even with an arbitrary reference. The fixed terminal decoder applies the
inverse isometry on its range and flags its orthogonal complement. The
channel comparison includes the flag without conditioning on success.
[Arithmetic proof](../uncompute/CRT_COSET.md).

Each binary site uses two inner five-qubit codes followed by the 47-qubit
quantum quadratic-residue code, giving 1,175 physical coordinates.
Complete SWAPs permute identically encoded blocks even though individual
CXs can take them outside their code spaces. For a fixed output site and
coordinate, follow that line back through the complete SWAPs. Each round
has at most three relevant elementary locations, whether that line crosses
a SWAP or stays idle. Independent location indicators with rates at most p
bound the dirty-coordinate probability by q = 1 − (1−p)^189. The Pauli
at a faulty CX may affect both operands. Coordinates of one output line
have disjoint sets of indicators.

Starting from q, the fixed recursive terminal decoder bounds child-block
failure by Pr[Bin(n,q)>t] at each successive (n,t) = (5,1), (5,1), (47,5).
The five-qubit code correction table and cyclic CSS radius are checked by
code. Summing over all 17,514 output rails, including padding, bounds the
physical contribution by **3.9458314 × 10⁻¹³**. On the complement of that
bad event the fixed recovery gives the ideal physical translation on every
input. The triangle inequality adds this probability to the intrinsic
approximation. The verifier computes rational upper bounds and compares
their sum strictly to the target. There are no intermediate ancillas,
measurements, classical reactions or recovery steps.

## Reproduce

From the BootLoops root run

```sh
export PYTHONPATH=tools
python3 -m ftqc_compose verify tools/ftqc_compose/examples/crt-adder-512.json tools/ftqc_compose/examples/crt-adder-512.receipt.json
python3 -m ftqc_experimental.gadgets.crt_audit 512 72 --verify tools/ftqc_experimental/compose/examples/crt-routes-512.receipt.json
```

The [study input](../../ftqc_compose/examples/crt-adder-512.json) can specify another canonical
addend. Run `ftqc_compose check` to compile and check that particular circuit.
The [full receipt](../../ftqc_compose/examples/crt-adder-512.receipt.json) records both error
contributions, the dirty probability at each level, and the occupied volume.
A space–time comparison to a surface-code Cuccaro adder requires an
independently certified baseline with matching boundary and noise conventions.
