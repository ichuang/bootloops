# Physical limits on returning a dual carry to an ordinary control

The 16-tick Toffoli takes two ordinary Reed–Muller controls and a dual Reed–Muller target. Its output carry has the target encoding. At the certified seven-level height, any exact coherent conversion that preserves the logical bit and returns it in the ordinary encoding takes **at least 23 nearest-neighbor ticks** on the square grid. Fully decoding the carry to one distance-three surface patch and re-encoding it instead exposes an allowed **$2.9998\times10^{-8}$ lower bound** on half-diamond error. A protected conversion by measurement, partial gauge fixing, or distributed interactions requires a separate circuit and noise analysis. [Installed Toffoli](surface_universal.md) · [Exact receipt](examples/cuccaro-role-bounds.receipt.json)

## How much a coherent converter must spread a logical X

Let $C$ be the four-dimensional simplex space for RM15, $D=(C+\langle{\bf1}\rangle)^\perp$ its ten-dimensional dual X-check space, and $\ell={\bf1}$. The logical-X bit-flip distances are the minimum weights in $C+\ell$ and $D+\ell$, respectively 7 and 3. The checker enumerates both cosets and the ordinary surface-patch logical-X coset. A Pauli connecting the two computational columns must have its binary X component in the designated logical-X coset, even when it also has Z factors. Distances multiply under CSS concatenation. At each inner block carrying a logical X or Y the X component must meet the inner distance, and a product of minimum pure-X representatives attains the bound.

At height $h$ the input dual X therefore has a representative on $3\cdot3^h$ physical sites. The ordinary output requires at least $3\cdot7^h$ sites for any Pauli with nonzero matrix element between the two encoded basis columns. Suppose a unitary $U$ converts the encoding exactly with input-independent workspace. Exactness on arbitrary superpositions makes the clean output environment independent of the logical bit. Then $UX_{\rm in}U^\dagger$ has a nonzero matrix element between the two output columns tensored with that same environment. Some Pauli term in its expansion must have this nonzero matrix element. Its data support lies inside the forward light cone of $X_{\rm in}$. Ancillas and non-Clifford gates are allowed in this argument.

A layer of one- and two-qubit unitaries can at most double support. At seven levels the weights are 6,561 and 2,470,629, giving at least nine layers even with unrestricted connections. On the installed square grid one input representative consists of $3^h$ disjoint straight three-site X strips. Within $t$ nearest-neighbor layers the cone of a strip contains at most $2t^2+6t+3$ lattice positions, by counting its Manhattan neighborhood. Overlap can only shrink their union. At height seven, $3^7(2t^2+6t+3)\ge3\cdot7^7$ first holds at $t=23$. These are latency floors for the noiseless coherent identity between the two named encodings. A controller with instantaneous nonlocal feedforward lies outside the unitary light-cone assumption.

## Space for a conversion using only basis permutations and phases

A monomial unitary permutes computational basis words and changes their phases. The number of nonzero computational amplitudes of a pure input is invariant. The logarithm to base two of the ratio of the dual and ordinary support sizes, on either basis column at height $h$, is

$$
6(1+15+\cdots+15^{h-1}).
$$

Each RM node contributes ten independent binary choices in the dual and four in the ordinary code. The leaf patch contribution is the same and cancels. Since a pure correct output factors from its environment, that environment has at least the above number of qubits. Any independent pure input ancillas with additional computational support increase the requirement. It is six output workspace qubits for one RM layer and **73,225,446 qubits** at seven. This applies to coherent CNOT, Toffoli, SWAP, or diagonal-only combinations with all discarded systems counted. It does not bound a circuit using Hadamards or actual readout.

## Failure at the systematic decoding cut

Consider a noiseless cut at which the entire unknown carry resides on one ordinary distance-three patch and factors from all other work. Apply independent rate $p=10^{-4}$ Pauli marks to the final gates or idles on the three sites of a single logical string at that cut. All other locations have rate zero. Group any sites that share a location and choose the joint label equal to the corresponding partial string. This produces at most three independently marked groups. A marked subset and its complement differ by the full logical Pauli, and every preceding record is the same for those alternatives.

Even a decoder told which complementary pair occurred has an optimal Bell-state infidelity of the smaller posterior probability within that pair. To see this, undo a fixed representative of the pair. The remaining identity and logical-Pauli branches are orthogonal Bell states. For any recovery, the corresponding two overlaps with the ideal Bell state sum to at most one by the trace of its normalized Choi matrix. Future physical processing and a noiseless final decoder are among the allowed recoveries. For three groups the mean infidelity is $3p^2(1-p)+p^3=2.9998\times10^{-8}$. For one or two groups it is $p$. A Bell projection then gives the same lower bound on half-diamond error. The bound applies equally to an otherwise perfect circuit with such an exposed cut. Keeping logical redundancy distributed avoids the hypothesis.

## Changing the outer stabilizer code

No error-detecting qubit stabilizer code supports an exact transversal Toffoli that can be reused on identical blocks in arbitrary roles. This is Corollary 13 of Jochym-O’Connor, Kubica and Yoder. Their proof uses the unbounded sequence of multiple-control gates obtainable from a reusable Toffoli and the finite hierarchy bound for transversal logical operations. [Primary paper, Appendix A](https://arxiv.org/pdf/1710.07256#page=10)

For a fixed partition into $n$ coordinate columns, the contradiction can also be read directly from commutators. Supply $n-2$ clean encoded work bits. A reversible AND ladder and its inverse synthesize $n$-controlled X from $2n-3$ Toffolis, returning the work bits to zero. The complete physical circuit factors over the same columns. For each control $j$, choose a Pauli representative of its logical X avoiding column $j$. Such a representative exists by the stabilizer cleaning lemma for a correctable one-site erasure. For any unitary factoring over columns, its group commutator with this representative loses column $j$ and cannot regain an already absent column. After all $n$ commutators the physical operator is identity. On the clean logical subspace each commutator instead takes one Boolean finite difference of the AND of the controls. The last difference gives an unconditional X on the target. The receipt verifies the clean-work ladder and every basis column of the iterated commutator for 3, 4, 5, 8, and 10 controls.

For binary one-qubit CSS codes, a direct check gives a more specific witness for the literal coordinatewise Toffoli. Write the two logical columns as uniform cosets $C$ and $C+\ell$. Correctness on every physical word requires $C\cdot C\subseteq C$ and $C\cdot\ell\subseteq C$, with componentwise multiplication. The supports of words of $C$ are consequently closed under intersection and symmetric difference, hence under union and relative complement in their union. Their minimal nonempty members partition that union into atoms. The space consists of all unions of those atoms. Intersecting each atom with the support of $\ell$ must again give a member, so $\ell$ is constant on every atom. As $\ell\notin C$, it has a one outside their union. A physical Z at that site acts as logical Z. The verifier enumerates all 2,359 pairs of binary spaces and nonzero cosets through length five and tests physical word products exactly. Each of the 598 preserving pairs has such a single-site witness.

The bounds apply to a role conversion acting as logical identity or to a reusable fixed-column gate. A jointly compiled pair of carry stages can use a different intermediate representation, and measurement-based feedforward or changing the partition introduces resources outside these restrictions.

From the BootLoops root run

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.cuccaro_role_bounds --verify tools/ftqc_experimental/compose/examples/cuccaro-role-bounds.receipt.json
~~~

## Whole-increment counterexample at any one of 509 systematic carry cuts

Entangle the input words zero and all ones with a single reference bit. The literal 512-bit increment computes 510 successive nonconstant ANDs after the first carry. At each of the 509 joins between these Toffolis, the new carry equals zero on the first word and one on the second. The checker executes both complete columns, checks this property at every join, and verifies ideal final sums one and zero with all scratch cleared. Constant folding preserves these two columns.

Suppose the physical label of that intermediate value is the unmasked ordinary logical bit of a single distance-three surface patch at a fixed tick on any one such join. A logical Z on its straight row acts as a relative minus sign on the two reference branches. This conclusion holds even while the carry remains coherently correlated with the rest of the register. The complement ambiguity test above now applies to this two-column subspace of the *whole adder*. Every remaining Cuccaro operation, any physical re-encoding and the final arbitrary recovery can be included in the decoder receiving the extra information. The end-to-end half-diamond error under a permitted noise law is at least **2.9998 × 10⁻⁸**, or 299.98 times the full budget. Each of the 509 positions separately admits this witness. A protected distributed role switch avoids its single-patch premise. [Full increment witness](examples/cuccaro-carry-cut-512.receipt.json)

~~~sh
PYTHONPATH=tools python3 -B -m ftqc_experimental.compose.cuccaro_carry_cut --verify tools/ftqc_experimental/compose/examples/cuccaro-carry-cut-512.receipt.json
~~~
