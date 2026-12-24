# Two protected non-Clifford gates between physical CNOTs

The last four gates of the seven-T Toffoli on controls $a,b$ are
$\mathrm{CX}_{a,b},T_a,T_b^\dagger,\mathrm{CX}_{a,b}$.
A single nearest-neighbor circuit implements this sequence on arbitrary encoded inputs, including inputs entangled with another system. It takes **48 ticks on 92,264,062,500 physical qubits**. Its half-diamond error after one external decoder is **at most $1.836\times 10^{-14}$** for independent elementary fault indicators of rates at most $10^{-4}$ and arbitrary allowed Pauli labels. The input and output share a specified ordinary concatenated encoding and placement. [Exact receipt](examples/cuccaro-control-tail.receipt.json)

The first CNOT couples the blocks before either phase injection. The second consumes both physical injection outputs. On a logical basis word $ab$ the circuit restores both bits and multiplies their amplitude by $\exp[i\pi(a-(a\mathbin{\mathrm{xor}} b))/4]$. In particular the second CNOT cannot commute past the target phase. The verifier reads the pinned project Toffoli lowering, checks its exact three-qubit action, and matches the installed tail. This is a four-gate fragment of a retained Toffoli in the 512-bit Cuccaro ripple. Its bound starts with ideal encoded controls. The other eleven gates, the target's storage during this tail, and the handoff from the previous gates are outside its two-qubit channel.

## Layout and physical operations

Each pair of corresponding leaf qubits uses one $6\times6$ square. In even-numbered rows the three data sites of each distance-three patch alternate with the three sites of its partner. The first tick applies a horizontal CNOT to each of the nine pairs. Two layers of disjoint SWAPs, each lowered to three ticks of CNOTs, group the columns of each patch in one half of the square. Each half then executes the complete 34-tick physical patch T or T-dagger instrument, with its own nine fresh ancillas and its measured conditional phase. The two instruments run concurrently. Six further routing ticks recover the alternating placement, and a final transversal CNOT joins the same nine pairs. Every live site has a gate, reset, measurement or idle on every quantum tick. The two copies of the deterministic six-tick majority controller run concurrently under the raw instrument's controller model. [Raw-instrument and terminal-decoder construction](CUCCARO_CLIFFORD_JOIN.md)

The even height of eight outer Reed–Muller levels preserves the required physical T signs. Each pair of corresponding child blocks acts transversally at every level. For a CSS zero word uniform on a binary space $C$ and a one word on $C+\ell$, the pairwise CNOT permutes the product cosets exactly as $a,b\mapsto a,a\oplus b$. The checker enumerates all 1,024 input words across the four paired logical cosets for each of the surface and RM codes. The RM transversal phase follows from the weights modulo eight in its two cosets. The rectangles are disjoint, so no uncharged long-range quantum interactions are required. The circuit occupies $15^8=2,562,890,625$ rectangles. Each uses 1,144 elementary fault locations and 1,314 occupied qubit-ticks. Total peak-qubits times depth is **4,428,675,000,000**.

## Common decoder after the final CNOT

Call the seven-tick prefix $V$ and the seven-tick suffix $W$. The ideal output decoder first applies $W^{-1}$ in the mathematical boundary map, uses both raw transcripts and the two decoded syndromes, performs the outer recoveries, and reapplies the *logical* CNOT. All experimental locations occur before this decoder. Transport each prefix Pauli forward through the rest of $V$. Transport each suffix Pauli back to the end of the raw instruments by cancelling the ideal suffix. These equalities hold for products of Paulis up to scalar phases. Across 702 allowed nonidentity fault modes on each bookend, every location projects to at most one fixed data site of each block. A two-qubit location may affect both blocks. The directed symplectic maps on all 36 input generators are checked for each bookend. Reversing the CNOT or planting a within-block two-site spread is rejected by the respective checks.

On ingress, a projected Pauli is equivalent to the same Pauli just after the first raw tick's idle on that data qubit, since the other first-tick operations prepare the seed. On egress, it contributes the ordinary terminal data syndrome and Pauli signs. Each of the nine data sites in each block receives seven potentially harmful prefix locations and seven suffix locations. Each block therefore has 608 locations that can affect its marginal channel, including its own 482 raw locations. All 1,144 *distinct* locations of a leaf pair are charged when counting physical resources. Shared bookend locations enter each marginal analysis once.

For each actual feedforward branch the decoder uses the four measured magic-check parities and eight terminal data syndromes to predict the majority displacement and the two logical Pauli signs. The checker selects a deterministic table using single-location responses of the complete joined circuit and then examines the full single-site and pair cover for that fixed table. The original raw-only decoder is reproduced first as calibration. In each marginal the joined decoder has 80 malignant singleton sites, 111,374 further pairs avoiding the malignant singletons, and 24,393,776 triples covering all remaining higher-weight failures. The per-leaf bound is

$$
q_0=80p+111374p^2+24393776p^3=0.009138133776
$$

at $p=10^{-4}$. An equivalent terminal recovery undoes each known syndrome, logical Pauli and excess or missing feedforward phase. On a good support the branch Kraus operator equals the ideal phase gate up to its input-independent scalar and discarded syndrome. Consequently the bound holds for arbitrary logical inputs and references.

Within either block the child fault-indicator sets are disjoint, including all locations shared with the *other* block. A good RM parent corrects an arbitrary error on any one child. Its marginal bad-support bound is therefore $q_{j+1}\le1-(1-q_j)^{15}-15q_j(1-q_j)^{14}$. The two root failures can be correlated. A union bound gives $2q_8\le1.835949\times10^{-14}$ with the steps rounded upwards. For any allowed Pauli labels the mathematical inverse suffix reduces the two blocks to local raw operations acting on the potentially entangled output of the first ideal CNOT. On a support good for both roots, their recoveries restore the joint channel even when the labels are correlated. This argument never supplies a clean physical block to the second CNOT. A later noisy gate would need its own joined analysis or a physical recovery guarantee.

## Replay

From the BootLoops root run the following with the indicated research checkout. The external sources and raw receipts are verified against their Git blob IDs. The geometry and negative controls run without external research files.

~~~sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_experimental.compose.test_cuccaro_control_tail
python3 -B -m ftqc_experimental.compose.cuccaro_control_tail --research-root /path/to/RESEARCH-fault-tolerant-quantum-arithmetic-2026 --verify tools/ftqc_experimental/compose/examples/cuccaro-control-tail.receipt.json
~~~
