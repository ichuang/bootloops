# The reverse Toffoli on the shared Cuccaro carry

The 33-tick circuit performs the five physical gates of the [midpoint](PROTECTED_PAIR_SUBSYSTEM.md), followed by the reverse Toffoli from A and B into C. At independent elementary fault rates of at most 0.0001, the joint half-diamond error is at most **4.099185 × 10⁻¹⁷**, including every tick of storage for the 1,019 other logical registers. The 1,025-register circuit occupies **37,957,907,955 physical qubits**. A second construction also executes the next A-to-B sum. It uses **4,792,074,238,413 qubits for 36 ticks**, with joint half-diamond error at most **1.659583 × 10⁻²²**. Both use native connected CCZ, start with ideally encoded registers, allow an arbitrary reference and use one fixed mathematical endpoint recovery. Each has its own outer encoding. [Six-gate receipt](examples/protected-reverse-six.receipt.json) · [Seven-gate receipt](examples/protected-reverse-seven.receipt.json)

The first six-gate physical cell appends the original A,B-to-C seven-tick surface Toffoli to the 26-tick cell. This uses C as a target while C and D still carry a shared gauge. In the seven-gate cell, two additional CNOTs gather the logical X of B's left column at the same root that already holds its logical Z. One gathering CNOT overlaps the original Hadamards. After the reverse CCZ a root CNOT adds A into B. The circuit then undoes the parity and basis changes. The signed-generator test checks the simultaneous X and Z roots and checks the scheduling order. These cells include both forward carry gates, physical syndrome measurement, noisy feedback, top-bit sum and all reverse gates.

## Extracting the outputs without changing their logical bits

Use addition and multiplication coordinatewise over the binary field. Write the initially encoded evaluation words as A=a+u, B=b+v, C=c+w, D=d+t, E=e+j, F=f+k, where a scalar denotes the constant word and the six lower-case residual words are independent uniform zero-constant codewords in their respective spaces. At each punctured length 2^m−1 polynomial layer the XOR of all coordinates equals the constant of a polynomial of degree strictly below m. This follows by including the omitted origin and summing each monomial on the full cube. Iterating parity through the layers extracts the logical bit, and multiplies constants on products whenever the componentwise sum of factor degrees stays below m. Indeed the child words evaluate to parent coordinates and parity of their coordinatewise product recovers the product of those coordinates by the single-layer result. This argument continues inductively for the parent layers.

Let Q=c+ab and W=w+uv+a v+b u. The forward carried word is Q+W. At five gates D holds D+C+AB while C still holds C+AB. Reversing the first Toffoli restores the **actual word C**, with arbitrary input gauge. This operation leaves E unchanged at the output and F holds F+E+(C+AB)D. The specified degrees satisfy c_degree ≥ a_degree+b_degree and c_degree+d_degree < m at each layer, including layers in which E temporarily carries a word of higher degree than its input. Thus each final logical bit can be extracted by its own parity. In register order the six output bits are

    a, b, c, d+Q, e, f+e+Qd.

At seven gates the second output is a+b. Extracting each bit into its own local coordinate basis is a reversible change of variables. In that basis the remaining gauge words are

    u, v, w, t+W, j, k+j+Qt+dW+Wt.

At seven gates the second gauge is u+v. To separate the logical amplitudes from the gauges, first recover v at seven gates by adding u. From the extracted bits recover a,b,c, Q and d. Add W to the fourth gauge to recover t, then add j+Qt+dW+Wt to the sixth gauge to recover k. This is a triangular, invertible change of residual coordinates on the encoded image. It leaves every output logical slot unchanged. Each ideal basis column now has the same normalized, positive gauge state, proving the encoded action with all relative phases and any reference. In particular a per-wire decoder that discards gauges before this joint change can lose logical coherence. The output logical slots are locally readable in the computational basis, and their coherent decoding uses this fixed joint transformation.

## Bounding the noise on the same tape

The common recovery frame sits after the physical active checks on C. The first coordinatewise Toffoli fits the C input space at every layer. Translating C's uniform gauge therefore leaves a full product of the six input code columns in that frame. To define a mathematical recovery at the output, conjugate the ordinary recovery on this product code by the ideal physical suffix. The resulting recovery fixes the ideal physical output and corrects its transported fault terms. Applying the residual-coordinate decoder above then returns the six or seven gate logical output. The physical circuit has no intermediate ideal correction.

For each elementary location transport the full allowed Pauli span to the recovery frame. Reuse the [active-check fault proof](PROTECTED_PAIR.md) and [exact top-sum phase reduction](PROTECTED_PAIR_SUBSYSTEM.md). For a fault in the appended part the inverse prefix includes the entire five-gate suffix and the executed portion of the appended gate, in reverse order. The resulting per-role, per-sector singleton/pair/triple covers include every longer support by the triple remainder. The exact independent-coordinate RM recursion rounds each upper bound upwards and sums the twelve final sectors. The stored bank has disjoint physical locations and uses the same layer dimensions with the A degrees. Its union bound is added once. The receipts record all layer dimensions, individual leaf covers, error histories, physical cell hash and bank counts. They certify one contiguous interval. Joining another interval requires a joint bound or a proved contract for the residual physical faults and gauges at the join.

From the BootLoops root run

~~~sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_experimental.compose.test_protected_reverse
python3 -B -m ftqc_experimental.compose.protected_reverse --verify tools/ftqc_experimental/compose/examples/protected-reverse-six.receipt.json
python3 -B -m ftqc_experimental.compose.protected_reverse --sum --verify tools/ftqc_experimental/compose/examples/protected-reverse-seven.receipt.json
~~~
