# A reverse Cuccaro sum with two correlated gauge registers

The 26-tick native-CCZ circuit executes two consecutive forward Toffolis with active carry checks, the central top-bit sum, the first reverse Toffoli, and the next **physical CNOT from carry C into data D**. The six-register segment has half-diamond error at most **5.083868 × 10⁻¹⁹** at elementary rates up to 0.0001. It uses 13,043,995,087,914 occupied physical qubits and accepts six ideally encoded logical inputs with an arbitrary reference. With 1,019 more registers stored through every tick, the 1,025-register interval uses 2,075,569,494,247,557 qubits and has the same displayed bound. The output on C and D has two independently recoverable logical qubits and a shared gauge state. This is an explicit alternative to forcing the reverse CNOT output back into the original product of graded codes. [Exact input, circuit hash and noise ledger](examples/protected-pair-subsystem.receipt.json)

## Encoded action of the physical CNOT

Write $H,L$ for the binary zero-constant X-stabilizer spaces of C and D on the concatenated evaluation coordinates, $s$ for the all-ones word, and $J=H\cap L$. The maximum of their two degrees at each level is still below $m$, so $s\notin H+L$. To see this, the concatenated zero space is increasing in all layer degrees. Its evaluation-word description replaces each child bit by that bit times the child all-ones word plus an arbitrary child zero-space word. Induction gives the inclusion into the componentwise maximum zero space, and the nonzero-constant column remains disjoint.

Given logical values $c,d$, applying a CNOT to every pair of evaluation coordinates produces the uniform positive sum of

$$
(cs+u, (c+d)s+u+v),\qquad u\in H,\quad v\in L.
$$

Choose coset representatives $R$ of $J$ in $H$ and write $u=r+j$. The replacement $v\mapsto v+j$ permutes $L$. Denote normalized uniform states on binary cosets by ket notation. The output becomes

$$
 |R|^{-1/2}\sum_{r\in R}|cs+r+J\rangle_C\;|(c+d)s+r+L\rangle_D .
$$

Distinct $r$ label orthogonal cosets on each block, since differences of elements of $H$ in $L$ belong to $J$. Changing either logical value also gives orthogonal cosets because $s\notin H+L$. In these local bases the output is the intended logical state tensored with a maximally correlated gauge state independent of both bits. The identity of the full columns with the same positive amplitudes and normalization proves the channel action on arbitrary superpositions. The spaces at different levels may have opposite inclusions. The finite checker exhausts both an RM example and crossing binary spaces. An independent audit also constructs crossed concatenated spaces and checks their dressed logical distances. [Independent subsystem audit](active_six_subsystem_audit.py)

Local logical X adds $s$ and leaves the gauge index fixed. The local logical Z is any diagonal parity that is zero on $H+L$ and one on $s$; such a linear functional exists. A harmful X shift in either local subsystem must connect the two logical supports and hence belong to $s+(H+L)$. Its weight is bounded below by the X distance of the componentwise maximum-degree code. A Z error commuting with the tested X translations that has opposite signs on the two logical columns must have odd overlap with $s$ and commute with the componentwise minimum-degree zero space, contained in $J$. Its weight is bounded below by that code's Z distance. These bounds multiply through the specified concatenated levels and the surface distance three. They give **$d_X\ge1,845,585$ and $d_Z\ge1,953$** for each local subsystem. They constrain static supported Paulis. The finite circuit claim below uses its own full location count.

## Physical action and error probability

Extend the [interleaved top-bit geometry](PROTECTED_PAIR_TURN.md). The second carry junction's D control requires the Z parity of its bottom row at its bottom-left site. Two further directed CNOTs collect the X of its left column into the **same site**. Its logical Z stays there through this second transform. One of these CNOTs runs concurrently with the original Hadamards. The corner CCZ pulses still compute and reverse the updated carry in E. The intervening local E-to-F transversal CNOT still computes the top sum. A physical CNOT at the two adjacent roots now adds C's row parity to D's column X. Uncompute all parity bases. The signed-generator oracle checks both conjugated logical strings at D, the other required roots, all 108 generators of the top-bit CNOT, and the reverse C-to-D CNOT. This constructs the graded-coordinate CNOT from elementary surface-patch operations. All location opportunities, including the additional root exposures, enter the calculation.

Six outer layers use $(m,\deg A,\deg B,\deg D)$ equal to $(3,0,1,1),(6,2,0,0),(6,0,2,3),(5,4,0,0),(9,1,2,0),(9,1,3,4)$, in inside-out order. Degree zero uses the ordinary quantum repetition encoding, with distance one in its weak sector at that layer. Its full weak-sector probability is charged; later layers supply its complementary protection. The two Toffolis require degrees $\deg C=\deg A+\deg B$, $\deg E=\deg F=\deg C+\deg D$, all strictly below $m$.

Use one mathematical endpoint recovery returning the whole physical suffix to the common frame after the noisy active checks. In propagating fault terms backwards, a complete ideal CCZ, copy, CCZ string can be simplified exactly: the copy changes the root bit $e$ to $e+f$, so the two phases add to $cd e+cd(e+f)=cd f$. This reduces the fault span; both physical CCZs are executed, and their individual fault locations are counted. The six surface/graded decoders recover in the common frame before the ideal *logical* suffix. The outer decoder therefore in the original product-code frame and does not assume physically purified output gauges. The paired singleton, pair and triple covers and independent coordinate recursion follow the [active handoff proof](PROTECTED_PAIR.md). Every condition is checked jointly on the full interval with the declared graded layout.

The [33-tick continuation](PROTECTED_REVERSE.md) executes the next reverse Toffoli with new outer grades and a joint output decoder. In the original grading, the next literal reverse Toffoli would use C as a *target*, while it currently shares gauge information with D. To see the obstruction to reusing the same gauge decoder, let the A and B words be $a+u$ and $b+v$. Then the new C gauge gains $uv+av+bu$. At the second layer choose $u=x_1$, $v=0$ and a zero D gauge. D has degree zero there. At fixed $u,v$ the C-plus-D gauge changes by $u$ when the logical B bit changes from zero to one. These are distinct D gauge cosets. A different coherent gauge frame for this operation or a physical change of encoding would need a joint noisy proof. A target-column proof assuming an independent uniform C gauge cannot discharge it. Pricing the combined circuit also requires propagating its new fault locations and bank storage; the segment bound gives no internal error-free recovery.

~~~sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_experimental.compose.test_protected_pair_subsystem
python3 -B -m ftqc_experimental.compose.protected_pair_subsystem --verify tools/ftqc_experimental/compose/examples/protected-pair-subsystem.receipt.json
~~~
