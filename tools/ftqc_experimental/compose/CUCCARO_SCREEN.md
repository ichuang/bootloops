# Space–time lower bounds for a surface-code Cuccaro ripple

The polynomial-field adder uses **264,034 physical qubits for 135 ticks**
at 512 bits, or **35,644,590 qubit-ticks**. A Cuccaro increment retaining
the standard six-CNOT/seven-T forward Toffolis and original per-wire
gate order needs at least **35,982,540 qubit-ticks** under the final-patch
conditions below. This bound permits mixed output distances, changing
distances in the interior, and any implementation in which each retained
logical CNOT occupies its endpoints for at least one tick. It assigns zero
cost to every other operation. At uniform final distance 23 or above,
both space and depth are strictly smaller for the polynomial-field adder.
[Complete polynomial-adder certificate](../../ftqc_compose/examples/polynomial-adder-512.receipt.json) · [Comparison receipt](examples/cuccaro-polynomial-512.receipt.json)

| Final data-patch family at 512 bits | Physical qubits, lower bound | Physical ticks, lower bound | Q × D, lower bound |
|---|---:|---:|---:|
| Arbitrary mixture of output distances | 23,518 | 1,530 | 35,982,540 |
| Uniform final distance meeting the necessary terminal test | 25,088 | 1,530 | 38,384,640 |
| Uniform distance 23 | 270,848 | 1,530 | 414,397,440 |
| Uniform distance 25 | 320,000 | 1,530 | 489,600,000 |

**Three consecutive CNOTs per carry.** The four CNOTs on each forward
Toffoli target have controls $b,a,b,a$. The incoming carry occurs in
one of the first two. Starting there, at least three ordered CNOTs
remain through the fourth. All of them touch the new carry, which the
next selected transition uses as an input. Their concatenation is a
per-wire dependency path with at least $3(512-2)=1,530$ CNOTs. This
argument allows the two controls to change order from gate to gate and
permits temporal overlap on disjoint wires. It applies to the literal and
project-folded increment and to a last carry written directly into the
top bit with the same lowering. The physical duration proof no longer
needs a joined-surgery CNOT, a magic factory or a uniform patch distance.
A compiler that eliminates, merges or virtualizes these CNOTs needs a
separate bound.

**Different final patch distances.** The terminal ambiguity proof below
works on any subset of output patches with string lengths at most $d$.
Even one patch at distance four or smaller exceeds the error target.
For length five or six, 11 strings with independent final locations
give $11e_6-55e_6^2>10^{-10}$. On the distance-five subset the conflict
graph has degree at most five, so at most 60 such patches can occur. On
the combined distance-five and distance-six subset it has degree at most
six, so the combined count is at most 70. Every other patch needs at least
49 data sites. Even allowing even-distance patches, minimizing the total
area under those two constraints gives
$60(25)+10(36)+442(49)=23,518$. This bounds peak space from the single
time when all output patches coexist. Multiplying by the independent
duration bound gives the mixed-distance row. Comparison of qubit counts
alone remains open below the uniform-distance crossover.

Both the polynomial-field challenger and the one-hot CRT challenger below
use their own encoded-word input and ideal decoded output with a failure
flag. The results do not price a converter to or from packed BCH storage.
The optimal certified surface-code Cuccaro baseline across other
Toffoli decompositions and physical implementations remains open.

## Earlier one-hot CRT and the installed joined CNOT

At 512 bits, every qualifying member of the uniform-distance rotated-patch
ripple family defined below needs at least **5,399,439,360 qubit-ticks**,
even if the extra extraction round in the installed CNOT is free. The fixed
CRT circuit uses **3,889,421,550 qubit-ticks**. The ratio of the lower bound
to the CRT cost is greater than 1.38. Both designs start at their own ideal
encoded input and use a mathematical terminal decoder. The comparison
charges no conversion between these encodings. [CRT certificate](CRT_ADDER.md)

| 512-bit configuration | Peak physical qubits | Physical ticks | Q × D |
|---|---:|---:|---:|
| CRT coset, proved uniform upper costs | 20,578,950 | 189 | 3,889,421,550 |
| Joined-surgery ripple, necessary costs, zero extra rounds | ≥25,088 | ≥215,220 | ≥5,399,439,360 |
| Joined-surgery ripple, necessary costs, one extra round | ≥25,088 | ≥221,340 | ≥5,552,977,920 |
| Same ripple fixed at distance 25 and one extra round | ≥320,000 | ≥772,140 | ≥247,084,800,000 |

### Implementation family

Each of the 512 output bits occupies its own distance-$d$ rotated patch
with $d^2$ data qubits. The implementation uses the same distance
throughout. All output patches coexist at the designated final physical data
tick. In a fault-free run they contain the intended encoded output up to a
known frame, with ancillary systems and classical history carrying no
logical input information. Every surviving data wire has one elementary
idle or gate at the final tick. The terminal schedule and its locations
are fixed, and each location touches at most two qubits. Independent
location indicators have rates at most $10^{-4}$, with arbitrary Pauli
labels on failed gate operands. These last-tick hypotheses apply even if
earlier steps made adaptive measurements.

For increment, the lower bound uses the original MAJ/UMA chain or its
project-defined constant-control folding. It also covers a specialization
that aliases the first carry to bit 0, writes the last carry directly into
the top sum, and erases preceding carries by measurement, provided it
retains the same forward AND chain and Toffoli lowering. Each of its
forward Toffolis uses the conventional six-CNOT/seven-T circuit, with
either control ordering allowed. Joined CNOTs that share a logical patch
occupy that patch in per-wire order throughout their physical tapes.

For addend one, $c_1=x_0$ and $c_{i+1}=x_i c_i$. The $N-2$
transitions indexed $i=1,\ldots,N-2$ survive constant-control folding
since both controls can vary and their product is sometimes one. In the
project MAJ tape with zero constant bits above bit zero, the initially
zero $i$th operand register receives this product. The Toffoli target
then supplies the incoming control of the next gate. The positive-control
seven-T tape contains the four target CNOTs with controls in order
$b,a,b,a$. In either control ordering, at least one CNOT directly joins
the previous carry to the next. Selecting one in each forward gate gives a
path of 510 CNOTs. Successive selected gates share the intermediate carry
patch. Disjoint gates can overlap freely. This proof gives zero duration
to every unselected CNOT, all T production, all one-qubit operations, all
reverse gates, scratch preparation, and controller service.

The joined tape has one initial tick, five groups of $d$ extraction
rounds, an optional extra split round and one final tick. Each round takes
12 ticks. The path therefore takes at least $510(60d+2)$ ticks, or
$510(60d+14)$ with the installed extra round. The data-only space floor
is $512d^2$. Multiplying peak space and finish time follows the study's
cost metric. The corresponding sum of occupied qubit-ticks can differ
for a dynamically allocated implementation. The shipped distance-three
and distance-25 CNOTs take 194 and 1,514 ticks respectively with the extra
round.

### A necessary terminal distance, with any decoder

Fix one weight-$d$ logical Pauli string on each output patch. Join
two strings in a conflict graph when a final elementary location touches
both. Each string has at most $d$ neighbors. Greedy selection yields at
least $b=\lceil N/(d+1)\rceil$ strings with mutually disjoint sets of
locations. On a selected string, group its sites by their final elementary
location. For each of the resulting $s\le d$ groups choose the fault
label equal to the product of the string's Paulis on its sites and identity
elsewhere. A joint gate touching two selected sites of the same string
can supply both Paulis as one fault. Give these locations independent rate
$p=10^{-4}$ and set all other rates to zero. This is one allowed noise
law, and earlier syndrome measurements cannot see these terminal faults.

The product of all $s$ labels is the logical Pauli. Two complementary
fault subsets differ by this logical Pauli. Give the decoder the subset
up to complementation for each string as extra classical information.
After undoing a representative, the remaining channel on that bit is a
mixture of identity and a fixed logical Pauli. Even an arbitrary recovery
with the extra information can achieve entanglement fidelity at most the
larger posterior mass. To see this, feed a logical Bell pair per output
bit. The candidate Paulis give orthogonal Bell states. For any recovery
on the system, its overlaps with a complete Pauli Bell basis are
nonnegative and sum to one by the normalized Choi trace. The posterior
weighted overlap is at most the largest posterior probability. An abort
flag cannot increase that overlap. Testing the ideal Bell projector then
lower-bounds the half-diamond error by one minus the fidelity.

The mean of the smaller posterior mass for one string is

$$
e_s=\Pr[\mathrm{Bin}(s,p)>s/2]+\tfrac12\Pr[\mathrm{Bin}(s,p)=s/2].
$$

This is the minimum Bayes error of binary repetition on a symmetric
channel with equal priors. More observations can only decrease that
minimum, since the receiver can discard the last one. Thus $e_s\ge e_d$.
The selected strings depend on disjoint locations and act on independent
logical factors. Their largest joint posterior is the product of their
individual maxima. Consequently the full error is at least
$1-(1-e_d)^b\ge b e_d-\binom b2 e_d^2$. At $d=5$ the latter exceeds
$8.598\times10^{-10}$. At $d=6$ it exceeds $7.398\times10^{-10}$.
All $d\le6$ fail the strict $10^{-10}$ benchmark. Distance seven is the
first distance this necessary test leaves open. The product table inserts
seven into the increasing cost functions. [Exact rational receipt](examples/cuccaro-screen-512.receipt.json)

### What the inequalities establish

The original CRT implementation beats both the time and product floors
of this joined-surgery family. The data-only floors leave its space
comparison open. A narrower simultaneous exclusion follows for a baseline
that retains the study's specific seven-level Reed–Muller protected T
implementation. One such deployed T needs $18\,15^7=3,075,468,750$
sites. Even one native tick for each of 510 consecutive forward carry
transitions exceeds the CRT deadline. The complete Cuccaro noise and
reusable-output proofs remain open for this particular implementation.

Both tests are resource exclusions for specified physical lowerings.
Carry lookahead, temporary-AND or CCZ supply with a different forward
lowering, shared or pipelined seams, unequal patch distances, and
alternative CNOT implementations require their own comparisons. The
minimum-product certified Cuccaro configuration in the study's broader
search and a protected packed-binary input/output conversion remain open.

### Replay

Use this tool to test a whole-adder CRT resource claim against those
ripple-family hypotheses. It re-evaluates the CRT input and compares the
entire saved certificate, then computes exact rational terminal bounds and
integer resource floors. The test suite independently enumerates MAJ/UMA
truth tables through nine bits and compares posterior masses grouped by
adjacent error parities with the analytic ambiguity formula. A disconnected
carry path and an omitted even-distance tie term serve as errors the
checks detect.

```sh
export PYTHONPATH=tools
python3 -B -m unittest ftqc_experimental.compose.test_cuccaro_screen
python3 -B -m ftqc_experimental.compose.cuccaro_screen tools/ftqc_compose/examples/crt-adder-512.json tools/ftqc_compose/examples/crt-adder-512.receipt.json --verify tools/ftqc_experimental/compose/examples/cuccaro-screen-512.receipt.json
python3 -B -m ftqc_experimental.compose.cuccaro_screen tools/ftqc_compose/examples/polynomial-adder-512.json tools/ftqc_compose/examples/polynomial-adder-512.receipt.json --verify tools/ftqc_experimental/compose/examples/cuccaro-polynomial-512.receipt.json
```

## Reversible UMA with any retained Toffoli implementation

For literal reversible Cuccaro and the project's constant-control folding, **37,227,796 qubit-ticks** is a lower bound even when each logical Toffoli takes just one occupied tick. This comparison permits native three-site gates at the last physical tick and mixed output distances. It requires the original per-wire MAJ/UMA order and a nonoverlapping occupied interval on shared patch operands for each retained logical operation.

For increment there are 510 forward Toffolis, one CNOT from the last carry to the top bit, and 510 reverse Toffolis. At reverse position i, the UMA also applies a CNOT from the incoming carry into data bit i. This CNOT survives constant folding: the carry takes both values on allowed inputs. It shares the incoming carry with the preceding reverse Toffoli and with the next lower reverse Toffoli (where that carry is the target). These gates and the central CNOT supply one ordered path of 1,531 ticks. A measurement-based or reordered cleanup needs its own path analysis. The earlier seven-T forward-only result covers some such cleanups.

To allow three-site terminal gates, use the disjoint straight logical Z rows of each standard rotated data patch. The installed checks commute with each row and the straight logical X crosses each once. Select a uniformly random logical row on each patch of distance 5 through d, where d is 5 or 6. Choices are independent across patches. A row contains at most d sites; each chosen site can share its operation with at most two sites of other patches. Each such site's chance of belonging to its patch's chosen row is at most 1/5. Thus the expected mean conflict degree is at most 2d/5. Some choice attains at most this mean. A graph on M vertices of mean degree h has an independent set of size at least M/(1+h): take vertices that precede every neighbor in a random ordering and apply convexity to the sum of reciprocal closed-neighborhood sizes. This selects strings whose final fault locations are disjoint.

The terminal ambiguity bound above rules out eleven independent distance-six-or-lower strings, and rules out even one patch of distance at most four. Hence at most 30 patches can have distance five, and at most 34 can have distance five or six. The other output patches have at least 49 data qubits. Even at the cheapest distribution the 512 final outputs need at least 24,316 qubits. Multiplication by the path depth gives the stated peak-qubits-times-ticks bound. The 512-bit polynomial circuit uses 35,644,590. [Separate native-Toffoli-compatible receipt](examples/cuccaro-reverse-512.receipt.json).

From the BootLoops root run

```sh
PYTHONPATH=tools python3 -m ftqc_experimental.compose.cuccaro_reverse tools/ftqc_compose/examples/polynomial-adder-512.json tools/ftqc_compose/examples/polynomial-adder-512.receipt.json --verify tools/ftqc_experimental/compose/examples/cuccaro-reverse-512.receipt.json
```
