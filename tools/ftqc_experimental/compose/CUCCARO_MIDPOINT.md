# A phase test on the live Cuccaro carries

The conventional 512-bit reversible Cuccaro increment with a common restored-patch checkpoint after the forward MAJs requires at least **49,355 simultaneous physical qubits and 1,531 physical ticks**. Their product is 75,562,505. At the same external encoded-channel accuracy the polynomial adder uses 35,644,590 qubit-ticks, a saving of at least 52.82%. The bound permits different patch distances, native three-site operations and ideal recovery at the output. It assumes the literal or project-folded increment, retained gate order on shared wires and a fixed elementary tick ending with each data and live operand wire in a distinct standard rotated patch. At that tick the noiseless implementation encodes the intermediate reversible arithmetic state up to known Pauli frames. A deformation that never supplies this common checkpoint needs a separate argument. The amount of space alone that this proof forces is below the polynomial circuit's reservation. [Exact receipt](examples/cuccaro-midpoint-512.receipt.json)

## Two columns test all the carries

Entangle an external qubit with the equal superposition of computational words zero and all ones. For addend one, after the first MAJ the first operand bit equals input bit zero and the low data bit is complemented. At every subsequent forward MAJ the fresh operand bit starts at zero, so its two CNOTs act trivially and its Toffoli computes the AND of the incoming carry and the current data bit. The carry ancilla has value one on both words. Before the top-bit CNOT every one of the 512 data and 511 computed operand bits differs on the two branches. Constant folding preserves both checkpoint words. A logical Z on any such bit reverses the relative sign of the same encoded Bell pair. This uses no independence assumption for the *values* of the carries.

Choose disjoint sets of physical fault locations for selected patch logical Z rows at the checkpoint. Noise elsewhere has rate zero. On each selected row, group sites by their last elementary operation in that tick and assign each group its product of Zs. One fault on a shared gate can act trivially on its other operands. The product of the groups implements logical Z. Supply the decoder each realized subset up to complementation. After undoing one representative the posterior on that string is a mixture of logical identity and Z, with mean smaller probability equal to the repetition ambiguity of its number of groups. For a length at most d this is at least the ambiguity e_d of d Bernoulli observations at rate p. More observations can be discarded, so increasing d can only decrease e_d.

After choosing the likelier representative on each string, residual signs are conditionally independent and the odd parity is less likely. Averaging their conditional biases gives the whole-pair error at least

$$
\frac{1-(1-2e_d)^k}{2}
$$

for k independent strings. On the two-dimensional input subspace the two parity alternatives are orthogonal Bell states. For any subsequent recovery, the sum of its overlaps with their respective target Bell projectors is at most one, by the normalized Choi trace on that subspace. The ideal circuit can be undone in this output test. The Bell measurement therefore lower-bounds half the diamond distance even with access to all later quantum and classical outputs and the extra information above. Using the probability of *at least one* wrong sign would overestimate this test because two sign errors cancel.

A distance at most four already fails on one string. Eleven independent strings of distance at most six fail the strict target at p = 0.0001. For patches of distance five through d, select independent uniform straight rows. For each of at most d selected sites per patch, its gate can touch two other sites, each selected with probability at most 1/5 on another patch. The expected mean conflict degree is at most 2d/5. A fixed choice attaining that mean or less has an independent set of size at least M/(1+2d/5) on M patches, by random vertex ordering and convexity. At most 30 of the 1,023 active patches can therefore have distance five, and at most 34 can have distance five or six. Charging only their data sites gives the area bound. The ordered forward, central and reverse gate path gives the independent depth bound. [Reversible path proof](CUCCARO_SCREEN.md)

From the BootLoops root replay with

~~~sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_experimental.compose.test_cuccaro_midpoint
python3 -B -m ftqc_experimental.compose.cuccaro_midpoint tools/ftqc_compose/examples/polynomial-adder-512.json tools/ftqc_compose/examples/polynomial-adder-512.receipt.json --verify tools/ftqc_experimental/compose/examples/cuccaro-midpoint-512.receipt.json
~~~
