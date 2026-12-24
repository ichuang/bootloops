# Physical first step of Reed–Muller code re-entry after T and H

A single circuit now applies the protected logical T, then H, then changes
one stabilizer generator on one selected innermost Reed–Muller node. It
starts with an ideal, ordinarily encoded qubit and permits an arbitrary
reference. The final mathematical decoder gives half-diamond error at most
**$5.775\times10^{-11}$** at $p=10^{-4}$. It reserves **1,076,414,062,500
physical sites for 65 elementary ticks**. There is no intermediate recovery.
The size and the fact that only one of six gauge changes on one node is
installed limit this result to a proof of a physical handoff. The next
Toffoli and the whole Cuccaro circuit still need separate certificates.
[T–H instrument](CUCCARO_CLIFFORD_JOIN.md) · [Complete receipt](examples/cuccaro-gauge-pivot.receipt.json)

### The measurement-free gauge change

Use the four-dimensional simplex space $C$ and
$D=(C+\langle\mathbf 1\rangle)^\perp$. The input to re-entry is uniform on
$D+b\mathbf 1$ in the computational basis of fifteen dual distance-three
patches. An original RM codeword is uniform on $C+b\mathbf 1$. Choose

$$
u=\{2,3,4,5\},\qquad v=\{1,3,8,10\}.
$$

Both belong to $D$ and have odd overlap. The Clifford
$W=(I+Z^vX^u)/\sqrt2$ is unitary since $Z^vX^u$ is anti-Hermitian and
squares to $-I$. On the $+X^u$ input sector its action is
$(I+Z^v)/\sqrt2$. Thus the output is uniformly supported on
$(D\cap v^\perp)+b\mathbf 1$ with positive amplitudes. The syndrome is fixed
coherently for both logical values. The switch can be completed algebraically
by choosing a fresh $v$ and an anticommuting $u$ from the current X
stabilizers. The receipt checks all six successive halvings and equality
of the last coefficient space with $C$. The installed tape covers the first.
An invertible CNOT-only circuit on these fifteen symbols by themselves
preserves each computational column's number of nonzero amplitudes. The
support change from 1,024 words to 16 therefore requires another operation.

### One physical gauge rotation

Fifteen 3-by-6 leaf instruments occupy cells with one spacer column and one
spacer row, in a 20-by-21 rectangle. The nine data locations within each
cell coincide with the physical T instrument. Represent inner logical X on
the bottom row and inner logical Z on the right column of each dual patch.
Their overlap on the common outer site gives $Z^vX^u=iP$, where $P$ is a
Hermitian Pauli word on 23 physical data sites. One-site basis changes put
those Paulis in the Z basis. A nearest-neighbor CNOT tree computes their
parity on a cold meter, S-dagger rotates the parity, and the inverse tree
and inverse basis changes release the meters. All 16 meter sites are reset.
The tape has 30 ticks, 4,454 elementary locations and 4,530 occupied
qubit-ticks. Every data site off the selected support idles throughout.

The compiler checks propagation of every input coordinate in the CNOT
tree and restoration of its workspace. A separate signed Pauli adjoint
passes through the complete physical tape, recovering the old positive
X gauge from the new Z gauge and preserving both logical signs. Removing
the central S-dagger fails the gauge test. Reversing its sign puts the
state in the negative gauge sector. [Compiler and signed replay](cuccaro_gauge.py)

For the isolated rotation, an error certificate may erase the 23 active
data sites at the one external endpoint. Arbitrary correlations produced
by the tree then vanish upon tracing that region and the meters. The other
data sites see disjoint independent idle indicators. Each is marked with
probability at most $1-(1-p)^{30}$. For each inner CSS sector the checker
enumerates every possible Pauli support, minimizes the weight outside the
known erasure at each syndrome, and counts a marked set as bad if any
subset with any free erased bits gives a wrong logical sign. Fully erased
child signs pass to the outer decoder as erasures. The outer calculation
enumerates the same alternatives under the unequal child-mark bounds.
Each sector chooses a fixed syndrome correction. Correctness on a good
support extends to the entire error span and arbitrary reference systems.
The X and Z upper bounds sum to less than **0.030346** for this standalone
operation. The joined protection below supplies the benchmark accuracy.

### One endpoint through the physical T, H and pivot

Every leaf runs the real 34-tick T instrument and its terminal H. The
circuit runs the pivot on the first set of fifteen leaves and keeps the
other data patches live for the full additional 30 ticks. Group blocks
of fifteen in 20-by-21 rectangles, including the spacers in every
rectangle's reservation. There are 38,443,359,375 leaves at nine RM
levels. The raw T sign and conditional S sign are conjugated for this
odd height. The output encoding is the dual at each layer, with the named
partly fixed node replacing its former inner RM block.

An inactive leaf's nine H gates and its 270 final data idles all have
the terminal Pauli response obtained by conjugating their errors back
through H. Add those *individual elementary locations* to the 482-location
T instrument. Construct one joint terminal syndrome-and-transcript decoder
for its complete 761-location history. It has 80 malignant single sites,
187,970 further pairs, and a cover of 52,405,220 triples among the remaining
sites. Therefore its bad-support probability is at most $q_0=0.00993210522$.
The active node may be charged as one arbitrary bad child of its parent.
This pessimistic step requires no physical decoder, syndrome extraction or
clean input at the internal join. The noiseless signed pivot test supplies
the intended physical output action inside the charged node.

Let $f(q)=1-(1-q)^{15}-15q(1-q)^{14}$. Ordinary nodes have bad-support
bound $q_{j+1}=f(q_j)$. Start the exceptional path with $a_1=1$ at the
selected innermost node. One exceptional child of bound $a_j$ and fourteen
ordinary children of bound $q_j$ give

$$
a_{j+1}\le 1-(1-q_j)^{14}-(1-a_j)14q_j(1-q_j)^{13}.
$$

Every good parent corrects an arbitrary single child, including unknown
syndrome, with its common final decoder. These recurrences involve only
independent indicator sets in disjoint subtrees and tolerate correlated
Pauli labels. The checker rounds each step upward. At level eight the
exceptional bound is above $7.41\times10^{-7}$, and level nine gives
$a_9<5.775\times10^{-11}$. The schedule incurs 29,255,396,484,779
elementary locations and 31,139,121,094,230 occupied qubit-ticks.

The remaining five gauge pivots at this node and the re-entry of other
nodes would add new quantum memory exposure or require separately placed
parallel operations. The current ideal terminal recovery cannot furnish
their ingress guarantee. A deferred dual orientation does allow the
conjugated X-axis T pulse, since Hadamard exchanges the two CSS bases.
An ordinary transversal computational-basis T immediately after the dual
output already fails on the noiseless dual logical zero. Its amplitude
on the zero word has phase one and its amplitude on the weight-four word
$u\in D$ acquires phase minus one. A common logical phase cannot remove
this discrepancy.

### Replay

The toolkit-only run checks the physical pivot and the ideal six-step
map. The full replay requires the same eleven pinned research blobs as the
T–H proof and recomputes the terminal leaf cover before the outer recursion.
From the BootLoops root, with the research checkout indicated by its path,
run

~~~sh
export PYTHONPATH=tools
python3 -B -m ftqc_experimental.compose.cuccaro_gauge --verify tools/ftqc_experimental/compose/examples/cuccaro-gauge-pivot.receipt.json
python3 -B -m ftqc_experimental.compose.cuccaro_gauge --research-root /path/to/RESEARCH-fault-tolerant-quantum-arithmetic-2026 --verify tools/ftqc_experimental/compose/examples/cuccaro-gauge-pivot.receipt.json
~~~
