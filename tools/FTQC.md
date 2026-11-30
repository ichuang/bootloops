# Fault-tolerant quantum computing in BootLoops

BootLoops began as a toolkit for perturbative field theory: exact reductions,
certified numerics, and a receipt for every number. This page describes eight
packages that bring the same discipline to a different problem with the same
shape. A quantum computer is built from parts that fail with a small
probability, and fault tolerance is the theory of how the whole can fail much
less often than its parts. It is a perturbation theory in the failure
probability, with a free part, a coupling, connected diagrams and a
renormalization group, and its results can be stated and checked the way
BootLoops states and checks results about Feynman integrals.

The page starts with the problem as a field theorist would meet it, then states
the main theorem the tools support, then goes from the general to the
particular: the argument the tools check and the conventions they share, what
each tool is for, what the tools do not do, how their receipts connect, and
worked examples from the smallest to the largest. Inputs, gates and hazards of
each package are in its `GUIDE.md`.

A worked [two-stage arithmetic comparison](ftqc_compose/CARRY_HANDOFF.md) follows a physical fault through two nonlinear carry gates and into the terminal decoder.

## Fault tolerance for a field theorist

### The problem

Every operation in a quantum computer (preparing a qubit, a gate, waiting, a
measurement) goes wrong with some probability p. In present hardware p is of
order 10⁻³. A computation worth running has billions of operations, so run
bare it fails with certainty.

The remedy is redundancy with repeated checking. One *logical* qubit is stored
in n physical qubits, in a subspace fixed by a set of commuting parity checks:
an error-correcting code. The checks are measured over and over. Their
outcomes, the *syndrome*, say nothing about the stored information and a great
deal about which faults have occurred. A classical program, the *decoder*,
reads the syndrome and decides what correction to apply. The computation goes
wrong only when enough faults occur, in the right places, to make the decoder
choose wrongly.

The task is to bound the probability of that event in terms of p, for the
whole computation, with every gate acting on encoded qubits and every check
itself built from faulty operations. A scheme is *fault-tolerant* when the
bound falls rapidly as p falls, and the *threshold theorem* says that below a
critical value of p the failure probability can be made as small as desired at
modest cost.

### Why it looks familiar

**A free theory with a gauge symmetry.** For the faults that matter first
(Pauli errors) in the circuits that do the checking (Clifford circuits), every
fault flips a fixed set of checks and a fixed set of logical observables, and
the effects of several faults add modulo two. Before the decoder acts, the
theory is linear over the field with two elements. Linearity does here what
Gaussianity does for a free field: the expectation of any character of the
syndrome and the logical observables factorizes into one factor 1 − 2p for
each location it involves. A set of faults that flips nothing is a
*stabilizer*, and fault sets that differ by a stabilizer are physically the
same, a gauge redundancy. A *logical error* is a set of faults that no check
sees and that is not gauge-trivial: a closed loop that cannot be contracted,
the analogue of a Wilson loop around a handle. The code distance d is the
length of the shortest such loop. For the surface code this is more than an
analogy: decoding maps onto a Z₂ lattice gauge theory with quenched disorder,
and the threshold is its phase transition (Dennis, Kitaev, Landahl and
Preskill, 2002).

**A small coupling, and a process forbidden at low order.** A code with a
decoder that corrects any t faults has no failure through order p^t. The
failure probability is A·p^(t+1) + …, where A counts the smallest sets of
faults that defeat the decoder. Finding A exactly is a finite enumeration, the
counterpart of evaluating the leading diagrams exactly. `ftqc_faults` and
`ftqc_decoders` do it by exhaustive search and by SAT with checked proofs.

**Two expansions exchanged by a duality.** One can sum over sets of faults,
each weighted by p for every fault in it. Or one can Fourier transform and sum
over *Pauli webs*, closed combinations of checks and a logical observable,
each damped by 1 − 2p for every location the web crosses. These are the low-
and high-temperature expansions of the same quantity, related by the
transform that gives the MacWilliams identity of coding theory and
Kramers–Wannier duality. `ftqc_faults.zx` computes with Pauli webs.

**Connected diagrams.** When a decoder treats far-apart groups of faults
independently, their contributions to the logical fidelity multiply, and the
logarithm of the fidelity is a sum over connected clusters of faults. It is
extensive: a memory that runs for T rounds keeps its state with probability
exp(−γT), and γ, the logical error rate per round, has an expansion in p,
convergent for small p, whose first term is given by the count A above. `ftqc_decoders` computes
two-sided bounds from this expansion for decoders whose locality it can prove.

**A renormalization group.** Codes can be nested: each physical qubit of an
outer code is itself a logical qubit of an inner code. One level of nesting
maps an effective fault rate ε to C·ε^(t+1), with C a combinatorial constant.
The map has an unstable fixed point, the threshold, and below it the rate
flows to zero doubly exponentially in the number of levels (Aliferis,
Gottesman and Preskill, 2006). As in any coarse-graining step, the difficulty
is that the effective theory does not have the form of the original one:
failures of neighbouring encoded operations are correlated, because they share
physical faults and share the ancillary states that the checks consume. The
main theorem below is a statement about what can be carried from one level to
the next in spite of this.

**Several small parameters.** Gates, idle steps and measurements fail at
different rates. If a location of kind k fails with probability of order
ε^(w_k), the failure probability scales as ε^τ, where τ is the minimum of a
linear function of the exponents over the minimal failing sets: a tropical
polynomial. The domains on which one class of failing sets dominates are the
normal cones of a Newton polytope, the structure behind expansion by regions.
The `regions` study of `ftqc_compose` computes them.

**Where the analogy ends.** The bounds are sums of positive terms: there are
no cancellations to control and nothing is subtracted. The interaction is a
classical algorithm, not a local action, and its locality has to be
established decoder by decoder. Rigorous expansions converge only for p far
below the rates of real devices, as rigorous cluster expansions usually do.
And the operations that make a quantum computer universal are not Clifford,
so they break the linear structure and are treated case by case.

### What the tools contribute

Low orders are computed exactly, by enumeration or by SAT with a proof that a
separate checker replays, in arithmetic over GF(2), the integers and the
rationals. Statements to all orders are bounds, rounded outward, with every
premise written into the result. Each answer is a JSON receipt bound to its
input, which a verifier recomputes. A field theorist will recognise the
division of labour: exact coefficients where they can be had, certified
enclosures elsewhere, and no number without a way to replay it.

## The main theorem

The statement one wants has the form: under a stated assumption about the
noise, and nothing else about the noise, a given computation fails with
probability at most U(p). The tools support such a statement for programs
protected by two nested codes.

**Setting.** A program acts on qubits encoded at two levels: an inner code on
n₁ coordinates whose decoder corrects t₁ errors, and an outer code on n₂
columns whose decoder corrects t₂. Gates act transversally, coordinate by
coordinate. Error correction consumes encoded ancillary states. These are made
by *purification trees*: freshly prepared blocks are checked against one
another, a block is kept only if its check accepts, and a rejected check is
repeated with fresh blocks. A *decoding event* is one run of a decoder on one
block, and a coordinate is *dirty* for it if a fault that can reach that
coordinate has occurred.

**The assumption about the noise.** For every finite set S of physical
locations,

    Pr[ every location of S is faulty ]  ≤  p^|S| .

This is *local-stochastic* noise. It bounds every correlation function of the
fault indicators and says nothing more. Faults need not be independent, and
what a faulty location does may be chosen adversarially.

**The deterministic assumptions.** Four statements about what fault patterns
do, with no probability in them. The tools check their hypotheses on the
instance; the general arguments are quoted, not proved here. For the instance
below they are proved in Lean, in a model of its circuits: see
[What is machine-checked](#what-is-machine-checked).

1. *The cone theorem.* If every decoding event has at most its radius of dirty
   coordinates, every decoder returns the pattern it faces, and the same holds
   one level up with columns for coordinates, a column being dirty when an
   inner event there fails (`ftqc_gadgets cones`).
2. *The filter rule.* A block that leaves an accepted check is bad only in the
   ways the rule lists: both inputs bad, or enough dirty coordinates on the two
   sides together; otherwise its old errors survive only where the partner's
   side is dirty as well (`ftqc_gadgets` factory certificates).
3. *Acceptance.* A check accepts when its incoming patterns are trivial and
   nothing in its own step that can cause rejection is faulty, and a rejected
   check is repeated with fresh inputs.
4. *Bookkeeping.* Preparations, checks, attempts, ancillas, program gates and
   columns occupy pairwise distinct physical locations, each location belongs
   to one coordinate of one column, and in a tree of encoded blocks a
   survivor shares faults with its partner's side only through its latest
   correction, at the same column.

**Theorem (probabilistic closure).** Under the noise assumption and
statements 1 to 4, and for p small enough that every check rejects with
weight below one, the probability that an outer ancilla delivered to the
program is bad or that some outer decoding event of the program has more
than t₂ dirty columns is at most U(p). Otherwise every outer decoder returns
the pattern it faces. Single inner decoding events are allowed to fail: their
failures are the dirty columns that the outer code corrects. U(p) is an
explicit rational number, computed by the `closure` study of `ftqc_compose`,
which also checks the smallness condition. In the instance below it scales as
p^((t₁+1)(t₂+1)); in general the order depends on how far the trees purify.

**How to read it.** The input about the noise is a bound on its correlation
functions, and the output is a bound on the failure of the whole. No model of
the noise is used, and nothing is assumed independent: not the faults, not the
ancillas, not the columns of the outer code. Purification is usually analysed
by conditioning on acceptance, which the noise assumption cannot support; here
it is not needed.

**Why it is true.** Call an event *covered with weight w* when it forces every
location of some member of a family of sets to be faulty, the weights p^|G| of
the members adding up to at most w. Three rules do all the work.

- An event covered with weight w has probability at most w.
- Covers of events on disjoint locations multiply, and covers of alternatives
  add. This is the cluster property: what shares no source factorizes.
- If a procedure is repeated on fresh locations until it accepts, an event of
  the delivered output is covered with the weight of the event in one attempt
  divided by one minus the weight of rejection. This is a geometric series
  over the attempts, and it replaces conditioning (Ng and Preskill, 2009).

The filter rule is not monotone (making one input bad can make the output
better), but each of its cases is an intersection of covered events on
disjoint locations, so the rules apply case by case. One level of nesting then
sends a cover weight ε to C(n, t+1)·(Lε)^(t+1), where L counts the events that
can dirty one coordinate: the renormalization step of the previous section, as
a statement about bounds. Every term is positive, so nothing has to cancel.
The argument for each line is in the module docstrings of
[`filters_ls.py`](ftqc_compose/filters_ls.py),
[`tails.py`](ftqc_compose/tails.py) and
[`closure.py`](ftqc_compose/closure.py), and the tests compare the calculus
with exact laws of small trees, including noise that satisfies the assumption
without being independent.

**An instance.** Two levels of the seven-qubit Steane code, eight inner and
four outer decoding events, inner ancillas from four-leaf trees and outer
ancillas from four-leaf trees of encoded blocks:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
python3 -m ftqc_compose check tools/ftqc_compose/examples/closure-two-level-steane.json -o "$out/closure.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/closure-two-level-steane.json "$out/closure.json"
```

The receipt gives U = 5.121 × 10⁻¹³ at p = 10⁻⁶ and lists the noise assumption,
the deterministic statements, and the premises the chain no longer needs.
At p = 10⁻⁵ and 10⁻⁷ the bound is 5.15 × 10⁻⁹ and 5.12 × 10⁻¹⁷: fourth order,
as two levels with t = 1 should give. The receipt's `formalization` field gives
the two formal bounds for this instance, 5.299 × 10⁻¹³ with the deterministic
statements assumed and 3.450 × 10⁻¹² with none assumed, and how each differs
from U.

<a id="what-is-machine-checked"></a>
**What is machine-checked.** Two Lean 4 developments (with Mathlib; no
`sorry`, no added axiom) stand behind this section. They are kept in a separate repository,
[Lean-FTQC](https://github.com/QMITcode/Lean-FTQC), which builds with `lake
build`; the tools do not generate or rebuild them, and the `closure` receipt
reports them, with the repository and commit, in its `formalization` field.

- *The probabilistic theorem.* `FTQC.Main.two_level_closure` proves the theorem
  above with statements 1 to 4 as hypotheses: the event of the conclusion is
  covered by sets of locations of total weight U. Its U charges the junk of an
  inner ancilla at every inner event whose cone holds it, where the `closure`
  study charges each ancilla once, and it gives every check a finite number of
  attempts. Evaluated on the instance above (`FTQC.Main.steane_bound`), U is
  5.299 × 10⁻¹³, 3.5% above the number the study prints. The once-per-ancilla
  accounting of the study is not formalized.
- *The deterministic half, for the instance above.*
  `FTQC.Main.steane_circuit_bound` assumes none of statements 1 to 4. It is proved
  in a circuit-level pattern model: one finite set of locations holds the
  program, the three outer purification trees and every inner tree; a run is
  fixed by the set of faulty locations and an adversary that picks the Pauli
  error of each; X-type and Z-type error patterns are followed block by block;
  decoders are syndrome decoders that are never assumed to succeed. In that
  model the cone theorem at both levels, the filter rule and the acceptance
  rule of the inner and outer trees, the disjointness of sources and the
  smallness condition are theorems. For every adversary and every noise
  satisfying the noise assumption at p = 10⁻⁶, the noiselessly decoded output
  has an X-type logical error with probability at most 3.450 × 10⁻¹².

The proof changed three things that a reader of the receipts should know.

- *The number.* An event that reads a block delivered by a check with several
  attempts depends on the latest correction of every attempt, because the
  faults decide which attempt is delivered. The `closure` study counts one
  copy. With all copies in the cones the bound is 3.450 × 10⁻¹², 6.7 times
  the printed 5.121 × 10⁻¹³, which the formal proof therefore does not derive
  from the circuits. A theorem that follows the delivered attempt should come
  close to the single-copy value; it has not been formalized.
- *The sectors.* "Every decoder returns the pattern it faces" cannot be read
  as "no logical error in either sector". A |0⟩ block may carry a logical Z,
  which acts trivially on the state, and the Z-type statement that holds is
  that the output's logical value is such a gauge term
  (`FTQC.Main.steane_circuit_Z`). The bound above is for the X sector.
- *Statement 4.* Consecutive Steane corrections of one block have overlapping
  cones, so the real outer check does not satisfy the sharing clause as
  written. At the same column, the cone of the partner's measurement holds the
  partner's latest correction, and the cone of the survivor's fresh correction
  holds the transversal gate of the check and the latest corrections of both
  sides. The formal theorem allows this sharing and gives the same numbers.
  Only the partner's measurements can reject, so the rejection weight of the
  study is an overestimate.

What the formal result does not cover: any other program or noise strength;
the link from patterns to quantum states; idle locations for data during a
correction or for ancillas that wait, which the model (like the study) does
not have; the acceptance circuit of an outer check, whose rule is a definition
of the model; and more than a fixed number of attempts per check (four inner,
three outer, the last survivor delivered if none accepts). The circuits of the
model are those of the study up to a relabelling of qubits and columns.

**What is not claimed.** The theorem closes the probabilistic half of an
end-to-end argument. The deterministic half is quoted by the tools; it is
proved in Lean only for the instance above, in a pattern model, for the X
sector and at a weaker number than the receipt prints. The theorem covers transversal
Clifford programs whose ancillas come from purification trees; lattice
surgery, magic states and the logical T gate are composed by other studies
with their own premises. It is a bound, loose by the combinatorial factors of
union bounds, and it is not a threshold for the codes of current experiments.
The example's leaf counts are typed in from a Steane tree profile; a certified
factory receipt can be supplied in their place.

**All-level concatenation without postselection.** A second chain avoids
purification trees and postselection altogether on the seven-qubit Steane code,
and extends to arbitrary concatenation depth and universal Clifford+T
programs. Goto's flagged encoders, Knill teleportation error correction and a
three-ancilla cross-sector-compensated phase gate give a zero-postselection
Clifford set whose single-fault channel coherence (including off-diagonal Pauli
terms) and exact two-location extended-rectangle malignant-pair counts are
checked by `ftqc_gadgets`. Feeding those exact pair matrices, recursive
correcting 15-to-1 Reed–Muller distillation and an `ftqc_uncompute` HMR receipt
into the `renormalize` study of `ftqc_compose` proves strict interior
contraction of a nine-role quadratic upper map under local-stochastic noise for
every p below `575922301/100000000000000` (5.759 × 10⁻⁶), and compiles a
three-qubit reversible AND workload at p = 10⁻⁶ to level k = 4 with output
variation at most 2.86 × 10⁻¹⁵ (see the
[renormalization example](#certify-zero-postselection-extended-rectangles-and-renormalization-contraction)).
As with `closure`, the Python receipt checks every finite gadget, pair matrix
and rational contraction inequality on the instance. Three general steps of
the argument are proved in Lean, in the directory `FTQC/ExRec` of
[Lean-FTQC](https://github.com/QMITcode/Lean-FTQC): truncated extended rectangles of the vertices of a set are
pairwise disjoint on an arbitrary DAG and are the parts of the cut-owner
partition; local-stochastic noise therefore bounds the joint occurrence of
events covered inside them by the product of the cover weights
(`FTQC.ExRec.bad_set_bound`); and a monotone map that scales quadratically
along a vector it does not increase contracts doubly exponentially
(`FTQC.ExRec.doubly_exponential_contraction`). The step between them remains
an external mathematical theorem: that a failing extended rectangle contains a
malignant fault set in its truncated rectangle, so that one level of
concatenation acts as a fault of the level above (Aliferis, Gottesman and
Preskill; He, Nguyen and Pattison). So does the statement that the nine-role
map of an instance satisfies the hypotheses of the contraction lemma beyond
the inequalities the receipt checks. No gadget, pair count or threshold value
is proved in Lean.

**The exact companion.** For independent Pauli faults and a decoder that
decodes each group of nearby fired checks on its own, the logical flip
probability is (1 − λ)/2 with

    | log λ + 2 S_m |  ≤  2 M θ^min(m+1, t+2) ,

where S_m sums x^|C| over the failing connected fault sets C of size at most
m, x = p/(1 − p), M is the number of fault mechanisms and θ < 1 measures how
far p is inside the radius of convergence. The failing sets are enumerated, so
the leading term is exact and the bound is two-sided. This is the
`enclose_linked_cluster` study of `ftqc_decoders`
([guide](ftqc_decoders/GUIDE.md#linked-cluster-enclosure)).

## The argument the tools check

A fault-tolerance argument passes through levels. Each level has its own
statement and its own way of counting how many faults it takes to do harm.

| Level | Typical statement | What is counted | Tool |
|---|---|---|---|
| Code | every nontrivial logical operator has weight at least d | data qubits in a logical Pauli (static distance) | [`ftqc_codes`](ftqc_codes/GUIDE.md) |
| Circuit | no set of fewer than d faulty locations passes every detector and changes a protected result | faulty locations (circuit or fault distance) | [`ftqc_faults`](ftqc_faults/GUIDE.md) |
| Logical operation | a measurement, gate or correction on encoded blocks acts correctly on every input, up to some number of faults | faults plus incoming errors, per block or per coordinate | [`ftqc_extractors`](ftqc_extractors/GUIDE.md), [`ftqc_gadgets`](ftqc_gadgets/GUIDE.md) |
| Decoding | a polynomial-time decoder corrects every pattern up to radius t | the decoder's operational radius | [`ftqc_decoders`](ftqc_decoders/GUIDE.md) |
| Composition | joined operations meet each other's input requirements, and the whole fails with probability at most ε under a stated noise law | bad fault supports, decoding events, tail probabilities | [`ftqc_compose`](ftqc_compose/GUIDE.md) |
| Resources | a factory delivers magic states of a given quality, acceptance and size; a logical circuit restores its scratch qubits | exact output error polynomials; symbolic phase and reset checks | [`ftqc_magic`](ftqc_magic/GUIDE.md), [`ftqc_uncompute`](ftqc_uncompute/GUIDE.md) |

Static distance counts qubits and circuit distance counts locations. One
faulty CNOT is one location even when it leaves errors on both of its qubits,
so a distance-d code can sit inside a schedule whose circuit distance is
smaller than d: the [surface-code example](#find-a-hook-in-a-surface-code-schedule)
gives 3 and 2 for two CNOT orders on the same code. In the same way a code
that can correct t errors can be paired with a practical decoder that corrects
fewer: the [Golay example](#certify-and-break-a-decoder) gives 2 instead of 3.
Each level therefore needs its own check, and the higher levels take receipts
from the lower ones as inputs.

### What every receipt has in common

- **It is bound to its input.** A receipt carries the SHA-256 digest of the
  canonical input. `verify` recomputes the result from the input and refuses a
  receipt whose input, evidence or result has been edited.
- **Bounds are intervals.** An upper end comes with a witness that a separate
  code path replays: a logical operator, a fault set, a failing syndrome. A
  lower end names the argument that proved it: exhaustive enumeration, a SAT
  refutation whose LRAT proof is re-checked by the checker in `ftqc_codes`, a
  structural lemma whose hypotheses are checked on the instance, or, for code
  distance only, a Lean 4 theorem. A value is exact when the two ends meet.
- **A failed claim is a result.** A counterexample exits 1 and is written with
  its witness. A search that runs out of budget leaves the claim open and is
  not a counterexample.
- **Premises are listed.** Ideal boundaries, declared noise laws, supplied
  contracts and theorems quoted from papers are written into the receipt, and
  a result that rests on them is marked conditional.
- **Arithmetic is exact.** Bits over GF(2), integers, rationals and exact
  algebraic numbers in Z[ω₈] and Q(√2). Decimal values are rounded outward:
  upper bounds up, lower bounds down.

The exit codes are shared: 0 proved or verified, 1 counterexample or refused
receipt, 2 malformed input. `ftqc_extractors` and the surgery commands of
`ftqc_gadgets` use 3 for a search that ended without a decision.

### The fault model

A *location* is one preparation, gate, idle or measurement in a scheduled
circuit. A fault there is any nonidentity Pauli after the operation (all 15
two-qubit Paulis after a CNOT belong to one location) or a flipped outcome at
a measurement. The weight of a fault set is its number of locations. Idles
exist only where the schedule writes them. Most circuit results assume an
ideal encoded input and an ideal final syndrome measurement and say so.

For Pauli faults in a Clifford circuit, the effect of a set of faults is the
XOR of the effects of its members. "At most j faults" then means "a sum of at
most j columns" of a binary matrix, and circuit distance becomes a
minimum-weight problem of the same shape as code distance. The enumeration and
SAT machinery of `ftqc_codes` applies to it unchanged. This linearity is what
makes exact answers possible, and its absence is why non-Clifford operations
are handled separately (see the next section but one).

## The eight tools

![How receipts flow between the eight FTQC tools, level by level](figures/ftqc-tools.svg)

| Tool | The question it answers | What it returns |
|---|---|---|
| [`ftqc_codes`](ftqc_codes/GUIDE.md) | For a CSS code given by check matrices or a named family: what are n, k, d_X, d_Z and the lightest stabilizers, how was it constructed, which logical basis is in use, and what does a physical Clifford word do to that basis? | distance intervals from seven proof legs; construction, basis and signed-action receipts |
| [`ftqc_faults`](ftqc_faults/GUIDE.md) | In a scheduled Clifford circuit, which fault sets escape the detectors and what do they leave? Is one circuit fault-equivalent to another? | the fault model, circuit and fault distance, strict fault tolerance at low order and a location census (audit engine); fault equivalence, ZX rewrite proofs, flag decoders and stochastic gadget contracts (ZX engine) |
| [`ftqc_extractors`](ftqc_extractors/GUIDE.md) | What logical measurement, logical T or injected state does an apparatus attached to a memory produce, and what distance does it keep? | static, phenomenological and circuit-level receipts for HGP, bivariate bicycle and general CSS memories |
| [`ftqc_gadgets`](ftqc_gadgets/GUIDE.md) | What does a gadget with its decoder do to an arbitrary encoded input carrying incoming errors, under internal faults? | the gate and error-correction properties of Aliferis, Gottesman and Preskill at low order; zero-postselection Steane gadgets, coherent channel certificates and extended-rectangle malignant-pair enumerators; refinement and composition; coordinate locality for large codes; two-level and purification-tree certificates; fault cones of whole schedules; signed surgery instruments; staged switched-T and pieceable-CCZ gates |
| [`ftqc_decoders`](ftqc_decoders/GUIDE.md) | Does a given polynomial-time decoder correct every pattern up to radius t, and where does it fail? | exact-arithmetic decoders, radius certificates, trapping-set witnesses, logical-error enclosures (union, connected-cluster and two-sided linked-cluster), exact eigenvalues of small problems by the web expansion, audited runs of external decoders |
| [`ftqc_compose`](ftqc_compose/GUIDE.md) | Does one operation's output meet the next one's input requirements, and what failure probability follows under a stated noise law? | typed joins, level reduction (including `verified-gadget` discharge), multivariate extended-rectangle renormalization and threshold lower bounds, local-stochastic and cone tail bounds, purification-tree contracts under independent or local-stochastic noise, the closure of a two-level program, regions of several noise rates, schedule volumes, distillation-to-logical-T bounds |
| [`ftqc_magic`](ftqc_magic/GUIDE.md) | What output quality, acceptance and active qubit count does a magic-state factory or cultivation pipeline have, and may its outputs be used as independent? | exact distillation algebra, recycled check schedules, Clifford-hook cultivation distances, correlation rules for multi-stage pipelines |
| [`ftqc_uncompute`](ftqc_uncompute/GUIDE.md) | Does measurement-based cleanup in a logical reversible circuit preserve its quantum action? Is a pebbling schedule or a superposition mask valid? | exact symbolic checks of Hadamard-measure-reset (HMR) cleanup, block proofs for wide arithmetic, pebbling and mask validators, a rewrite advisor |

`ftqc_faults` holds two engines with their own guides:
[`ftqc_faults.audit`](ftqc_faults/audit/GUIDE.md) (location faults in one
circuit) and [`ftqc_faults.zx`](ftqc_faults/zx/GUIDE.md) (relations between
circuits, after Rodatz, Poór and Kissinger). One battery covers both.

## What the tools do not do

The receipts are only as strong as the statements they check. These are the
gaps to keep in mind before quoting a result.

- **The end-to-end theorem is half quoted.** Both end-to-end chains in
  [The main theorem](#the-main-theorem) leave only the noise assumption on the
  probabilistic side, while quoting general combinatorial reductions from the
  literature on the deterministic side. In the two-level `closure` chain those
  reductions are the fault-cone theorem and the purification-tree filter rule.
  For the banked two-level Steane example alone they are proved in Lean, with
  a bound of 3.450 × 10⁻¹² in place of the receipt's 5.121 × 10⁻¹³
  ([What is machine-checked](#what-is-machine-checked)); that proof is not
  produced by a tool and does not transfer to another `closure` study.
  In the all-level zero-postselection Steane `renormalize` and
  `verified-gadget` chain, `ftqc_gadgets` checks single-fault off-diagonal
  channel coherence (Definition 4.8 of He, Nguyen and Pattison) and enumerates
  all 16 extended-rectangle malignant-pair matrices, and `ftqc_compose` checks
  typed wire joins, HMR uncomputation receipts and rational cone contraction,
  while the general theorems are not Python derivations. Truncated
  extended-rectangle disjointness on an arbitrary DAG, the cut-owner partition,
  the resulting product bound under local-stochastic noise and the abstract
  degree-at-least-two induction across concatenation levels are proved in Lean
  (`FTQC/ExRec` of [Lean-FTQC](https://github.com/QMITcode/Lean-FTQC)), by hand and not from a receipt. The
  level-reduction step that turns a failing extended rectangle into a fault of
  the next level (Aliferis, Gottesman and Preskill; He, Nguyen and Pattison,
  Theorem 4.11) is an external mathematical theorem. Neither chain turns an arbitrary code, gadget set and noise rate
  into a proven logical error rate automatically. Within this repository, the
  only machine-checked Lean 4 theorems generated directly by a tool are the
  static CSS code-distance proofs of `ftqc_codes` (leg C), which build against
  a separate Lean-QEC checkout. The Lean theorems behind the `closure` chain
  were written by hand for one study and are reported by its receipt, not
  rebuilt by it.
- **Low fault orders.** Circuit and gadget properties hold for every set of at
  most j faulty locations, with j usually one to three. Higher orders are
  reached only through structure: the projected search of the gross-code
  measurement (exact distance 7), counting lemmas for verified-cat meters,
  locality certificates, or recursive concatenation of distance-3 extended
  rectangles. Beyond the proven order at a single level, probabilities come
  from union bounds, which can be loose. The decoded surface-code ZZ
  measurement below has no single-fault failure, and its pair union bound at
  p = 10⁻⁵ is still about 1.2 × 10⁻⁴, because it charges every pair of its
  1,542 locations.
- **Ideal boundaries and classical control.** Most circuit receipts start from
  an ideal encoded input and end with an ideal syndrome measurement; closed
  programs instead begin with encoded preparations and end with destructive
  transversal measurements. Classical processing, feed-forward and storage of
  records are ideal. Decoders inside circuit receipts are lookup tables,
  procedural decoders from `ftqc_decoders` or postselection.
- **A narrow noise model.** Faults act at listed locations, correlated only
  inside one location unless a joint or local-stochastic law is supplied.
  Leakage, loss, crosstalk, drift and deterministic every-tick unitary
  rotations are not modelled. The `--coherent` gadget check covers off-diagonal
  Pauli cross-terms P ρ P' at faulty locations, so coherent errors supported on
  a local-stochastic fault set are covered when `verified-gadget` and
  `renormalize` are used. Independence and the local-stochastic condition are
  hypotheses that the user declares; a finite law is checked against the
  condition on up to 16 sites. The `closure`, `syndrome-envelope` and
  local-stochastic `renormalize` studies avoid both independence and acceptance
  conditioning.
- **Non-Clifford steps are special cases.** The circuit engines handle
  Clifford operations and Pauli feed-forward from measurement records. A
  logical T is checked as a channel identity with an ideal or
  contract-described magic state, or recursively priced in `renormalize`
  (`rm15-distill`), which charges both the 105 harmful two-slot Hamming pairs
  and the 145 noisy encoded Clifford distillation-and-injection gadgets at each
  concatenation level. The staged switched-T and pieceable-CCZ studies are
  exact through one fault on ideal boundaries, and a raw distance-1 encoder has
  a linear O(p) floor that `renormalize` flags as a counterexample below that
  floor. Cultivation is analysed by a dedicated simulation of one subcircuit
  with an ideal encoded |T⟩ input. Standalone distillation factories in
  `ftqc_magic` use the standard model of independent input errors and ideal
  Clifford checks. The pipeline composer of `ftqc_magic` adds a surface-code
  error per rotation from the heuristic formula 0.1·(100p)^((d+1)/2), which is
  not derived here.
- **Decoders are certified only at small radius.** A radius certificate checks
  every pattern up to the radius, which is feasible for small radii (277
  patterns on Golay at radius 2). Trapping-set search uses targeted probes and
  is not exhaustive. The connected-cluster bound takes the size of clusters the
  decoder corrects as an input (the field is named `verified_component_radius`
  but nothing verifies it), and it bounds one sector of the static code under
  independent bit flips. On the BB144 example it gives 1.6 × 10⁻¹⁴, against
  1.1 × 10⁻¹⁴ for the plain union bound under the same assumption. The
  linked-cluster enclosure assumes nothing about the decoder, but it applies
  to a decoder localized at a chosen range, which gives up distance at short
  range, and its radius of convergence is far below device rates.
- **Published theorems are dependencies.** Extractor receipts check the finite
  hypotheses of results such as Proposition 3.9 of Cowtan, He, Williamson and
  Yoder or the canonical extractor of Blue et al., then apply them. They do
  not re-derive them.
- **Hardware is an input.** Coupler inventories, placements, durations and
  feed-forward latency are supplied. No receipt uses a calibrated device
  model, and routing and storage for the logical T protocol are not compiled.
- **Codes.** Distance proofs are for binary CSS codes. Signed stabilizer codes
  enter only through action receipts, fixed-coupler extractors and surgery
  instruments. Subsystem and qudit codes are out of scope.
- **Sampling is evidence of another kind.** The tools contain samplers and can
  drive Stim, sinter and external decoders, but threshold sweeps belong
  elsewhere. Sampled histograms are labelled empirical and are not bounds.
- **Speed.** The code is pure Python apart from one C++ search helper and
  optional solvers (CaDiCaL for SAT legs, Stim for cross-checks and some
  studies). Three batteries exceed the toolkit's 20 s standard (see
  [Getting started](#getting-started)).
- **Provenance.** The code was written by Claude under the author's direction.
  The batteries test it against brute force, dense simulation, planted defects
  and, where installed, Stim and CaDiCaL. Comparisons with independent programs
  (PyMatching, ldpc, qLDPC, AutQEC, the Qiskit bicycle compiler) are optional
  and not part of the default batteries.

## Getting started

From the BootLoops root, with Python 3.10 or later:

```sh
export PYTHONPATH="$PWD/tools"
python3 run_selftests.py ftqc_codes ftqc_faults ftqc_extractors ftqc_decoders ftqc_gadgets ftqc_compose ftqc_uncompute ftqc_magic
```

There is one battery entry per tool. Measured on a four-core Linux virtual machine with Python
3.10, without Stim or CaDiCaL:

| Battery | Result | Time |
|---|---|---|
| `ftqc_codes` | 3,188 checks, 2 named skips (SAT, Lean) | 8 s |
| `ftqc_faults` | audit: 5,637 checks, 2 named skips (SAT, Stim); ZX: 10 legs; bridge: 3 tests | 6 s |
| `ftqc_extractors` | 72 tests, 6 skipped | 52 s |
| `ftqc_decoders` | 10 legs, 14 tests | 2 s |
| `ftqc_gadgets` | 6,971 checks | 33 s |
| `ftqc_compose` | 111 tests, 4 skipped | 22 s |
| `ftqc_uncompute` | 22 legs | 3 s |
| `ftqc_magic` | 10 legs | 8 s |

Install Stim and put CaDiCaL on `PATH` (or set `FTQC_CODES_CADICAL`) to run the
skipped legs. The Lean leg has its own prerequisites, given in the
[code guide](ftqc_codes/GUIDE.md). The examples on this page use the shell
setup above and a scratch directory:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## How the tools connect

Receipts pass from each level to the levels after it. Each arrow in the
figure is a check that the consumer performs on the producer's receipt: the
consumer re-verifies the receipt or rebuilds the evidence it needs.

- **Code to circuit.** `ftqc_faults`, `ftqc_gadgets` and `ftqc_extractors`
  build their circuits from `ftqc_codes` constructions and reuse its GF(2)
  algebra, CNF encoding and LRAT checker. A code receipt supplies the decoding
  radius that a gadget locality certificate then re-proves on the check
  matrix.
- **Logical measurement to circuit audit.** `ftqc_extractors` defines the
  measured logical and its spectators and exports X and Z probe circuits in
  the audit format. The audit engine computes their fault model, and the
  extractor combines both probes into one distance receipt.
  [Comparison guide](ftqc_extractors/AUDIT.md)
- **Circuit to gadget.** `ftqc_gadgets` uses the audit propagator and adds
  encoded Bell inputs, reference qubits and decoders, so that a property holds
  for every input state. Its signed surgery instruments are installed on
  shared hardware by `ftqc_extractors`.
  [Surgery interface](ftqc_gadgets/SURGERY.md)
- **Distance to decoding.** Code and circuit distance describe an ideal
  minimum-weight decoder or postselection. `ftqc_decoders` checks concrete
  decoders against them, supplies procedural decoders to `ftqc_gadgets` where
  lookup tables are too large, repairs noisy surgery syndromes with metachecks
  and estimates decoder stalls for `ftqc_uncompute`.
- **Gadgets to bounds.** `ftqc_compose` reads gadget, extractor and factory
  receipts. It checks typed joins (wires, codes, logical bases, decoders),
  turns the fault cones of a schedule into tail bounds, derives the ancilla
  contracts those bounds need from purification-tree certificates, and prices
  the schedule in physical locations.
- **Factories to consumers.** `ftqc_magic` exports contracts with an explicit
  correlation mode (independent, batch-correlated or catalyst-poisoned).
  `ftqc_compose` and `ftqc_extractors` refuse to treat correlated outputs as
  independent and carry the factory bound into a logical T.
- **Logical circuits to physical audit.** `ftqc_uncompute` lowers the Clifford
  and HMR parts of a logical circuit to the audit and ZX engines, and binds
  wide arithmetic block programs to a correction schedule in the format that
  `ftqc_gadgets cones` reads. Its resource estimate combines logical counts
  with supplied factory, contract and latency numbers.
  [Bridge](ftqc_uncompute/adapters/ftqc_bridge.py)

## Worked examples

The examples start with one code and end with whole schedules and factories.
Each says what the commands report and what the result does not cover.

### Certify a code

```sh
python3 -m ftqc_codes certify steane -o "$out/steane.json"
python3 -m ftqc_codes verify "$out/steane.json" --full
python3 -m ftqc_codes certify qr:47 -o "$out/qr47.json"
python3 -m ftqc_codes verify "$out/qr47.json" --full
```

Steane has n = 7, k = 1, d = 3 and lightest stabilizers of weight 4. The
[[47,1,11]] quadratic-residue code has d = 11 and lightest stabilizers of
weight 12. Both distances are proved by exhaustive information-set
enumeration (leg A), and `--full` repeats it. Every upper end is a logical
operator that `verify` checks with dot products. For codes beyond enumeration
the receipt falls back to the BCH bound, disjoint logical cuts, symmetry-orbit
branch and bound, or the concatenation product bound, and records which leg was
used.

When CaDiCaL or a built Lean-QEC checkout is installed, `certify` can also
emit solver-independent SAT refutations (leg B) and Lean 4 distance theorems
(leg C):

```sh
python3 -m ftqc_codes certify steane --legs A,B --workdir "$out/sat" -o "$out/steane_sat.json"
FTQC_CODES_LEANQEC=/path/to/Lean-QEC python3 -m ftqc_codes certify steane --legs C --workdir "$out/lean" -o "$out/steane_lean.json"
python3 -c 'from ftqc_codes import codes, leangen; print(leangen.render(codes.load("steane"), {"d_x": 3, "d_z": 3}, "Steane"))'
```

Leg B writes a Sinz cardinality CNF per quantity, runs CaDiCaL to produce an
LRAT proof, and re-checks every deduction step in `ftqc_codes/lrat.py` without
trusting the solver. Leg C writes a Lean 4 file (`theorem Steane_dist : 3 ≤
steane.toBSM.distance`), runs `lake env lean` in the Lean-QEC tree, and
classifies `#print axioms` into `standard` (`propext`, `Classical.choice`,
`Quot.sound`), `compiler_trust` (`Lean.ofReduceBool`, `Lean.trustCompiler` from
Lean-QEC's `bv_decide` and `native_decide` tactics), and `unexpected`. Calling
`leangen.render` directly emits the standalone `.lean` source even without a
local Lean-QEC build.

### Find a hook in a surface-code schedule

```sh
python3 -m ftqc_codes certify rotated_surface:3 -o "$out/code.json"
python3 -m ftqc_faults audit analyze surface:3,2,z -o "$out/standard.json"
python3 -m ftqc_faults audit analyze surface:3,2,z,bad -o "$out/hook.json"
```

The distance-3 rotated surface code has static distance 3. Two rounds of
syndrome extraction (174 locations) with the standard CNOT order have circuit
distance 3. With the hook-aligned order (`bad`) the circuit distance is 2, and
the receipt gives a two-fault set that passes all 16 detectors and flips the
logical. The rounds are noisy, the encoded input and final measurement are
ideal, and only the idles of the library circuit are counted.

The sector decoder looks at the same memory with decoding in place of
postselection:

```sh
python3 -m ftqc_decoders.surface_memory --distance 3 --rounds 3 --basis Z
```

It projects each physical single fault onto the measured sector and decodes
it with equal-weight matching. None of the 1,554 single-location fault modes
of the three-round memory is decoded wrongly. For all-order analytical bounds at
arbitrary distance (`d = 3..21+`), `matching_peierls` certifies exact `d_circ` and
non-backtracking Collatz-Wielandt Peierls upper bounds (`d=13` gives `1.32e-11` at
`p = 1e-4` depolarizing; `d=17` gives `3.80e-11` under local-stochastic noise).

### Compare two circuits: the five-ancilla Steane extractor

```sh
python3 -m ftqc_faults zx equiv steane_5anc steane_spec --w 3 --noise-model circuit_css --code steane_7_1_3
python3 -m ftqc_faults steane -o "$out/steane-bridge.json"
python3 -m ftqc_faults steane --verify "$out/steane-bridge.json"
```

The first command shows that the 15-CNOT, five-ancilla X-syndrome extractor
of Rodatz, Poór and Kissinger is 3-fault-equivalent to its specification on
the Steane codespace. It counts X and Z faults separately (`circuit_css`). Under
joint counting, where one CNOT fault with X on one qubit and Z on the other
has weight two, the construction is not claimed, and the receipt records the
model used. The bridge then checks the two engines against each other on the
physical schedule: each sector has 95 noisy locations, and for all 455
single-location fault modes the ZX propagator and the audit engine must agree
on the detectors, all five raw measurement records and the output Pauli.
[Model, boundaries and fault weights](ftqc_faults/GUIDE.md#five-ancilla-steane-extractor)

### Check a gadget on unknown inputs

```sh
python3 -m ftqc_gadgets analyze knill:steane,anc=spec --check ec:1 --close 1 -o "$out/gadget.json"
python3 -m ftqc_gadgets verify "$out/gadget.json" --full
```

Teleportation-based (Knill) error correction on Steane, with its two ancillas
given as specifications, has the error-correction properties through order
one. For any input and one fault or one incoming error, the output is within
the fault weight of the ideal state; for any input whatever, one fault leaves
the output within weight one of the code space. The input enters as half of
an encoded Bell pair, which makes "for every input" a property of one
stabilizer state.

Enumeration does not reach the radius of QR-47. The locality certificate
proves instead that every fault and every incoming error stays on its own
coordinate, and it re-proves the decoder radius on the check matrix:

```sh
python3 -m ftqc_gadgets analyze steane_ec:qr:47,anc=spec --local --code-receipt "$out/qr47.json" --no-tables -o "$out/outer.json"
python3 -m ftqc_gadgets verify "$out/outer.json"
```

The receipt states that the gate, error-correction and any-input properties
hold whenever faults and input errors touch at most five of the 47
coordinates, however many faults lie inside them. The step from locality to
those properties is a lemma printed in the receipt. With each coordinate read
as a column of inner blocks, this is the outer half of a two-level argument,
which `ftqc_gadgets/levels.py` joins to inner receipts.

The ancillas of that gadget are specifications. A purification tree that
makes one is certified separately:

```sh
python3 -m ftqc_gadgets analyze prep:qr:47,zero,tree=XZXZ,rounds=2 --tree --strict --light --wmin 11 -o "$out/zero.json"
python3 -m ftqc_gadgets verify "$out/zero.json"
```

The 16-leaf tree (8,867 locations) acts as its specification, with wire faults
only on coordinates of failed local and check locations, unless four leaves in
one sector hold a fault that can spread. `levels.reduction(..., factories=...)`
then lists no ancilla as assumed and records that count. The probability of
that junk event is a separate calculation (`Tree.bounds`, or the
`filter-contract` study below).

### Certify and break a decoder

```sh
python3 -m ftqc_decoders certify-radius --code golay --decoder bp_osd --osd-order 2 --radius 2 -o "$out/golay2.json"
python3 -m ftqc_decoders certify-radius --code golay --decoder bp_osd --osd-order 2 --radius 3 -o "$out/golay3.json"
python3 -m ftqc_decoders verify "$out/golay3.json"
```

The Golay code [[23,1,7]] can correct three errors. BP+OSD of order two
corrects all 277 X-sector patterns of weight at most two. The second command
finds a weight-three pattern that it decodes to a logical error, exits 1 and
writes the witness. The operational radius of this decoder on this code is
two.

```sh
python3 -m ftqc_decoders check tools/ftqc_decoders/examples/bb72_trapping_set.json -o "$out/bb_ts.json"
python3 -m ftqc_decoders verify "$out/bb_ts.json"
python3 -m ftqc_decoders check tools/ftqc_decoders/examples/bb144_peierls_cluster.json -o "$out/bb144_ler.json"
python3 -m ftqc_decoders verify "$out/bb144_ler.json"
```

On the [[144,12,12]] gross code (the first input keeps an older file name; its
`problem.kind` is `bb144`), plain belief propagation does not converge on a
weight-three half of a weight-six stabilizer, and Relay-BP, BP+LSD and BP+OSD
each correct it. This is one witness, not a radius certificate. The second
receipt bounds the X-sector logical error rate at p = 10⁻⁴ under two
assumptions it prints: disjoint fault clusters decode independently, and every
connected cluster of at most five faults is corrected. The second is an input.
[Known gaps](ftqc_decoders/GUIDE.md#known-gaps)

To prove `certified_component_radius` exhaustively for a provably local
decoder instead of assuming it as an input, `cluster_cert` (`L8_cluster_cert`)
enumerates all connected mechanism clusters through `max_cluster_size` with
unique `v_min` root ownership and shards smoothly across Slurm (`bb54` gives
`t_cl = 2`, `1.66e-9`; `bb72` gives `t_cl = 2`, `8.47e-10`; `bb144` under
`localized(bp_osd(2), detector_range=2)` certifies `t_cl = 2`, `1.86e-9` at
`p = 1e-4`, discovering 144 failing weight-3 clusters rather than `5`).

### Measure a logical qubit of a qLDPC memory

```sh
spec=tools/ftqc_extractors/examples/gross-circuit.json
python3 -m ftqc_extractors check "$spec" -o "$out/distance.json"
python3 -m ftqc_extractors verify "$spec" "$out/distance.json"
python3 -m ftqc_extractors schedule "$spec" --probe Z -o "$out/z-probe.json"
python3 -m ftqc_faults audit records "$out/z-probe.json" -o "$out/records.json"
```

This is the unprimed logical Z measurement of the bivariate bicycle gross
code with the 18-edge partial extractor of Cross, He, Rall and Yoder, compiled
to a seven-round schedule on 319 qubits. The merged [[162,11,12]] code keeps
static distance 12. Each of the two CSS probes has 25,048 noisy locations. The
receipt proves exact circuit distance **7**: a projected search excludes every
harmful set of at most six faults in both probes, and flipping one port
measurement in every round changes the logical result while passing every
detector. With twelve rounds the exact distance is 10; that run needs a
larger search budget and supplied witnesses
([details](ftqc_extractors/GROSS_CIRCUIT.md)). The schedule, its barriers and
idle placement are choices of this implementation, and the input and the final
test measurements are ideal.

For two BB144 memories, a full transversal reading measures twelve
independent parities of corresponding logical qubits with 72 added data
qubits and 144 check meters. With twelve syndrome rounds on each side,
Proposition 3.9 of Cowtan, He, Williamson and Yoder gives phenomenological
distance at least 12. A separate one-merge-round circuit with ideal inputs and
terminal measurements has circuit distance between 3 and 12 in both probes;
the gap is open. [BB144 benchmark](ftqc_extractors/GUIDE.md#two-block-bb144-benchmark)

### Lattice surgery on surface-code patches, decoded and priced

```sh
for axis in xx zz; do
    python3 -m ftqc_extractors.surgery_bench "surface-$axis" -o "$out/$axis.json"
    python3 -m ftqc_extractors check "$out/$axis.json" -o "$out/$axis-proof.json"
    python3 -m ftqc_extractors verify "$out/$axis.json" "$out/$axis-proof.json"
done
```

Two distance-three rotated patches are merged with nearest-neighbour
couplers: one split-code round, three merged rounds, three split rounds. For
each axis the receipt checks that every ideal measurement branch measures the
signed parity and preserves the named surviving logical pair, excludes all
one- and two-location faults, and replays a three-fault witness, so the
circuit distance is exactly 3. The ZZ schedule has 67 ticks, 54 couplers and
at most 35 live qubits. To price the decoded measurement, pass the installed
gadget to `ftqc_compose`:

```sh
python3 - "$out" <<'PY'
import json, pathlib, sys
d = pathlib.Path(sys.argv[1])
gadget = json.loads((d / "zz-proof.json").read_text())["result"]["gadget"]
study = dict(kind="decoded-surgery", receipt=gadget, incoming_weight=0, p="1/100000")
(d / "channel.json").write_text(json.dumps(study))
PY
python3 -m ftqc_compose check "$out/channel.json" -o "$out/bound.json"
python3 -m ftqc_compose verify "$out/channel.json" "$out/bound.json"
```

The decoder is one syndrome table over all 8,644 single-location alternatives
of the 1,542 locations, and none of them causes a wrong public bit or a
residual error. Every higher order is charged by a pair union bound, which
gives 1188111/10¹⁰ ≈ 1.2 × 10⁻⁴ at p = 10⁻⁵ for the public bit, for the
residual and for both together. The bound assumes a clean encoded input and
independent locations.

### Trace a fault through a correction schedule

A decoder sees the faults that can reach its block and Pauli sector by the
time it runs. `ftqc_gadgets cones` follows these sources through transversal
gates, idles, measurements and corrections, at one or two levels of
concatenation:

```sh
python3 -m ftqc_gadgets cones tools/ftqc_gadgets/examples/two-level-cones.json -o "$out/cones.json"
python3 -m ftqc_gadgets verify "$out/cones.json"
```

The seven-layer example has eight inner and four outer decoding events. In
the X sector the outer correction sees inner events 0 and 2, and the output
after it sees events 2, 4 and 6: the earlier error stops contributing once the
correction succeeds. Verification recomputes the cones and checks that linear
propagation stays inside them for ten settings of the classical controls.

Three `ftqc_compose` studies continue from there. `cone-bound` turns cones
into a conditional bound on decoding failure from a decoder radius, a noise
model and ancilla contracts. `filter-contract` derives those contracts from a
certified purification tree, conditioned on acceptance; the banked 64-leaf
Golay tree at p = 10⁻⁴ has acceptance lower bounds between 0.91 and 0.97 at
its six levels. `volume` prices a schedule in expected physical locations; the
banked two-level example totals 65,578.

```sh
python3 -m ftqc_compose check tools/ftqc_compose/examples/filter-contract-golay.json -o "$out/filter.json"
python3 -m ftqc_compose check tools/ftqc_compose/examples/volume-two-level.json -o "$out/volume.json"
```

The cone theorem, the filter rule and the independence of columns are
premises of these receipts (the first two are proved in Lean for the banked
two-level Steane `closure` example only). With `"noise": "local-stochastic"` the
`cone-bound` and `filter-contract` studies drop independence and conditioning,
and the `closure` study chains them so that no contract is declared: see
[the main theorem](#the-main-theorem) and the
[closure guide](ftqc_compose/GUIDE.md#closure-of-a-two-level-program). A
`regions` study reports which kinds of fault dominate a bad-support family
under several noise rates.
[Tail bounds](ftqc_compose/GUIDE.md#tail-bounds-over-fault-cones) ·
[Filter calculus](ftqc_compose/GUIDE.md#filter-calculus-for-purification-trees) ·
[Volume](ftqc_compose/GUIDE.md#volume-of-a-schedule)

### Carry a distillation bound into a logical T gate

```sh
python3 -m unittest ftqc_compose.test_logical_t
```

A correcting 15-to-1 factory feeds an eight-qubit HGP memory through a CSS
encoder into the extractor's logical T gate. `ftqc_compose` checks all four
adaptive measurement branches with exact eighth-root phases. With fault-free
encoding and consumption it bounds half the diamond distance of the logical
channel by 21/2000, the factory bound min(1, 105p²) at p = 1/100. The encoder
alone has accepted fault distance one: a Z fault on the raw control after its
first fan-out CNOT becomes a logical Z. The test also exercises separate
encoder and gate fault rates.
[Logical T study](ftqc_compose/GUIDE.md#from-a-distilled-qubit-to-logical-t)

### Direct switched T and pieceable CCZ

```sh
python3 -m ftqc_gadgets staged tools/ftqc_gadgets/examples/staged-pieceable-ccz.json -o "$out/ccz.json"
python3 -m ftqc_gadgets verify "$out/ccz.json"
study=tools/ftqc_compose/examples/switched-t.json
python3 -m ftqc_compose check "$study" -o "$out/t.json"
python3 -m ftqc_compose verify "$study" "$out/t.json"
```

These two studies implement non-Clifford logical gates without magic states.
The first raises an unknown Steane qubit into the 15-qubit punctured
Reed–Muller code by gauge measurement, applies transversal T† and lowers it
again (Anderson, Duclos-Cianci and Poulin). The second applies CCZ to three
Steane blocks in four pieces of 9, 6, 6 and 6 gates, with syndrome readings
between the pieces (Yoder, Takagi and Chuang). `ftqc_gadgets` checks the
action on every basis column with a common phase, so coherence with a
reference is kept, and shows that every single fault is recovered; the CCZ
schedule has at most 3,645 locations. `ftqc_compose` joins the three stages
of the switched T. If every pair of locations is jointly faulty with
probability at most p², summing the pairs of each stage bounds its failure by
44431/10¹² at p = 10⁻⁶. Cat seeds, the eight-site seed of the Reed–Muller
extension, classical control and the final syndrome measurement and recovery
are ideal services whose own circuits are not certified.
[Protocols, model and replay](ftqc_gadgets/STAGED.md)

### Certify a recycled factory and a flagged cultivation pipeline

```sh
ex=tools/ftqc_magic/examples
python3 -m ftqc_magic check $ex/bh49_recycled_5qubits.json -o "$out/bh49.json"
python3 -m ftqc_magic verify $ex/bh49_recycled_5qubits.json "$out/bh49.json"
python3 -m ftqc_magic check $ex/flagged_cultivation_caliper_15to1.json -o "$out/pipe.json"
python3 -m ftqc_magic verify $ex/flagged_cultivation_caliper_15to1.json "$out/pipe.json"
```

The Bravyi–Haah 49-to-1 factory has distance 5 and leading error 1411p⁵.
Measuring and resetting check qubits in the middle of the circuit reduces its
14 logical wires to 5 active qubits. Its premises are independent input
errors of rate p and ideal Clifford checks.

For magic-state cultivation (MSC-3), an exact simulation of the Clifford
errors H± = (X ± Y)/√2 that arise when a Pauli fault passes a T check finds
four weight-two fault sets that corrupt |T⟩ undetected. A Clifford |S⟩ proxy
of the same schedule has distance 3, but the unflagged |T⟩ distance is 2. With
two Z-flag qubits the |T⟩ distance is 3. The pipeline example chains the
flagged stage, an open-boundary escape stage and a recycled 15-to-1 factory.
Its receipt lists the premises: an ideal encoded [[7,1,3]] |T⟩ input to the
final checks, depolarizing circuit noise inside the cultivation subcircuit,
supplied escape continuation probabilities (used for the cost), ideal Clifford
checks in distillation, and the heuristic surface-code error per rotation
named above. [Magic guide](ftqc_magic/GUIDE.md)

### Certify and simplify measurement-based uncomputation

```sh
dqi=tools/ftqc_uncompute/examples/dqi_rs_tiny_mbuc.kmx
python3 -m tools.ftqc_uncompute check "$dqi" -o "$out/dqi.json"
python3 -m tools.ftqc_uncompute verify "$out/dqi.json" --target "$dqi"
python3 -m tools.ftqc_uncompute pebble --length 12 --mode kmrv -o "$out/pebble12.json"
python3 -m tools.ftqc_uncompute check "$out/pebble12.json" -o "$out/pebble12.receipt.json"
python3 -m tools.ftqc_uncompute blocks tools/ftqc_uncompute/examples/block_adder_4bit.json -o "$out/add4.json"
```

The bilinear circuit over GF(2³) erases a scratch product with HMR. The
symbolic check proves that scratch is restored, resets are clean, every
measurement branch is injective, public outputs do not depend on the
outcomes, and every outcome-dependent phase is cancelled. If the proof exceeds
its budget or cannot settle injectivity, `check` refuses. Trajectory sampling
and the small dense Kraus check are separate fields of the receipt, the first
statistical and the second numerical. A 16-bit ripple adder already exceeds
the global budget. The `blocks` command proves such programs locally, states
the arithmetic as an exact integer relation and binds the program to a
correction schedule in the format of `ftqc_gadgets cones`. Everything here is
at the logical level, with classical control and AND resources ideal.
[Cuts and block programs](ftqc_uncompute/GUIDE.md#wide-arithmetic-cuts-and-block-programs)

## Code automorphisms

An action receipt names a memory, an ordered logical basis, a physical
Clifford word and the signed image of every logical X and Z. A push
permutation sends site `q` to `perm[q]`, and layers run in list order. A
virtual relabelling or change of logical frame carries no timing or distance
evidence. Each physically installed two-qubit gate needs a coupler.

```sh
ex=tools/ftqc_codes/examples
python3 -m ftqc_codes verify "$ex/steane.qldpc-h.action.json" --code steane
python3 -m ftqc_codes verify "$ex/five_qubit.autqec.action.json" --code "$ex/five_qubit.stabilizer.json"
gb='bb:9,1,x0+x1,x1+x2+x3+x5+x7+x8'
python3 -m ftqc_codes action "$gb" "$ex/gb18-fold.steps.json" -o "$out/fold.json"
python3 -m ftqc_codes verify "$out/fold.json" --code "$gb"
```

The first two receipts were produced by external discovery programs and are
replayed here. The third is a phase fold on the 18-qubit generalized bicycle
code built from the first polynomial pair of Table 4 of the GBAutomorphisms
examples: an involution with CZ on each two-cycle and S on each fixed point,
followed by Z on sites 1, 3, 4 and 7. It preserves the signed checks and maps
the two logical X generators to +XZ and −ZX. The CZ layer alone fails signed
replay. List fixed sites under `sdg` to use the inverse phase there. A steps
file `{"actions":[...],"word":[0,{"inverse":0}]}` composes verified generators
(indexed from zero) into one action. A non-CSS code uses schema
`ftqc_codes-stabilizer-1` with an integer `n`, signed Pauli `checks` and
ordered `slots` with `name`, `x` and `z`.
[GBAutomorphisms Table 4 input](https://github.com/ajdav136/GBAutomorphisms/blob/4fc6b77ec17bb9f43de381384a9228f83fde52ce/Examples_table4.ipynb)

Reaching a logical state and installing the operation are different claims.
Logical H on Steane sends +Y to −Y, and seven parallel Hadamards implement it
in one tick:

```sh
python3 - "$ex/steane.qldpc-h.action.json" "$out" <<'PY'
import json, sys
from pathlib import Path
a = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])
orbit = dict(schema=1, kind="action_orbit", code="steane", basis=a["basis"],
             actions=[a], seed="+Y", targets=["-Y", "+X"])
install = dict(kind="installed-action", code="steane", action=a, width=7,
               ticks=[[["H", q] for q in range(7)]], couplers=[])
for name, spec in [("orbit", orbit), ("route", install)]:
    (out / (name + ".json")).write_text(json.dumps(spec))
PY
python3 -m ftqc_extractors check "$out/orbit.json" -o "$out/orbit-proof.json"
python3 -m ftqc_extractors verify "$out/orbit.json" "$out/orbit-proof.json"
python3 -m ftqc_gadgets installed-action "$out/route.json"
python3 -m ftqc_compose check "$out/route.json" -o "$out/route-proof.json"
python3 -m ftqc_compose verify "$out/route.json" "$out/route-proof.json"
```

The orbit receipt reaches −Y with a one-generator word and proves +X
unreachable under the supplied generators. The installed route has 21
single-location faults, each leaving data weight one. A circuit distance would
also need a detection or recovery protocol.

The same receipts drive two larger comparisons in the batteries. On LP(8,4) a
translated seed and ordinary surgery both measure positive Z on slots q2 then
q3; in the installed model the translation uses 42 couplers and admits a
single fault that leaves a residual on the data, while ordinary surgery uses
six couplers and passes the distance-two check. On BB144 the 12-by-6 physical
translations induce 36 distinct signed logical actions, each generator of
order six, as in the shift group of the Qiskit bicycle compiler.
[Gross shift group](https://github.com/qiskit-community/bicycle-architecture-compiler/blob/ad97e823fc4077a9ee3d5fe57cabc25b6d9201d6/crates/bicycle_common/src/lib.rs)

### Optional discovery and comparisons

Native verification uses only the Python standard library. Run the optional
producers in separate environments with `PYTHONPATH` unset, so that the
BootLoops `galois` package does not shadow the PyPI one. The examples assume
that the named interpreters point to those environments.

```sh
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_codes/producers/discover_actions.py qldpc steane "$out/qldpc" --gates H
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_codes/producers/discover_actions.py autqec "$ex/five_qubit.stabilizer.json" "$out/autqec"
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_compose/compare_autdec.py
env -u PYTHONPATH "$BICYCLE_PYTHON" tools/ftqc_compose/compare_bicycle_compiler.py --table "$out/table_gross.dat"
```

- qLDPC 0.2.9 with GAP 4.15.1 and GUAVA 3.20 found one transversal H generator
  on Steane, and five generators in a separate SWAP-only search. AutQEC 1.0.1
  with igraph/Bliss found five candidates on the five-qubit code. For up to six
  independent checks the Bliss adapter uses all unsigned stabilizers; above
  that it searches symmetries of the supplied generating set. Stim checked
  every physical X and Z generator against each exported circuit. Neither
  output claims a complete group.
  [qLDPC](https://github.com/qLDPCOrg/qLDPC) ·
  [AutQEC](https://github.com/hsayginel/autqec/tree/db614a9bfc91f384d324a647557aa9213c6cdc3b) ·
  [Stim](https://github.com/quantumlib/Stim)
- On all 22 Steane inputs of weight zero or one, with one order-three
  mechanism permutation and its identity control, the native BP+OSD ensemble
  had no logical failures, and the upstream BPOSD and its ensemble had three
  each (LDPC 2.1.2, ten iterations, OSD order zero). These are finite counts
  for the stated implementations.
  [AutDEC](https://github.com/hsayginel/autdec/tree/00746ced028ebc6edca1b4e56ee6db3d9039d553)
- The Bicycle Architecture Compiler 0.1.0 with Qiskit 2.6.2 compiled the same
  15 Pauli rotations for the gross code with 15 T injections, 105 measurements
  and 112 automorphisms. The BootLoops installed factory uses 56 shift and
  return generators, or 336 CX ticks, for its gross-port movement alone. Each
  count covers its own stated operations.
  [Bicycle Architecture Compiler](https://github.com/qiskit-community/bicycle-architecture-compiler)

## Addressable high-rate blocks and single-slot Magic delivery

`ftqc_codes` emits construction and basis receipts that bind ordered
matrices, named symplectic logical slots, stabilizer dressings and lift
symmetries for lifted-product, two-block group algebra, quantum Tanner,
radial and pair-partition codes. `ftqc_extractors.addressable_surgery`
installs signed slot measurements and classical feed-forward on an explicit
coupler inventory, and `ftqc_compose.addressable_magic` delivers a verified
single-output T state into a named slot while preserving the other data slots
and their Bell references.

```sh
python3 -m ftqc_codes construct pp256 -o "$out/pp256.construct.json"
python3 -m ftqc_codes basis lp6_2 --method spectral -o "$out/lp6_2.basis.json"
python3 -m unittest ftqc_extractors.test_highrate_qec ftqc_compose.test_addressable_magic
```

Published distances of these families that exceed the search budget stay
under `paper_claims` in the construction receipt and are not used as proved
bounds.

## Supply states from inside a CSS memory

The simultaneous injection checker of `ftqc_extractors` verifies a fresh CSS
source from the signed logical action on its carriers, following Liu et al.
Its BB144 and HGP225 inputs include the first-round selection mask of each
published circuit. Four closed Y probes use the native fault propagation and
Stim, with optional BP+OSD sampling. The two-output S consumer study of
`ftqc_compose` (it needs Stim) conditions the joint error distribution on
batch acceptance. Sampled histograms reproduce published figures but do not
certify a noisy T source. [Injection study](ftqc_extractors/INJECTION.md) ·
[Batch contract](ftqc_compose/GUIDE.md#simultaneous-y-source-and-ideal-consumers)

## Certify zero-postselection extended rectangles and renormalization contraction

Goto's eight-CNOT encoder with a three-CNOT weight-2 parity flag and three bare
syndrome ancillas (`prep:steane,zero,goto`), paired with Knill teleportation
error correction (`knill:steane,anc=goto`) and a three-ancilla
cross-sector-compensated phase gate (`phase_s:steane,anc=goto`) with four
terminal lookup tables, gives a complete Steane Clifford set with zero
postselection (`detectors == 0`). `ftqc_gadgets` certifies unconditional
off-diagonal channel simulation and enumerates exact two-location malignant
pairs; `ftqc_compose` discharges Definition 4.8 in `level` studies and proves
rational threshold lower bounds and compiled workload error ceilings in
`renormalize` studies:

```sh
python3 -m ftqc_gadgets analyze prep:steane,zero,goto,idles --sector --coherent prep:1:1 -o "$out/prep0.json"
python3 -m ftqc_gadgets analyze phase_s:steane,anc=goto,idles --sector --coherent ec:1:1 -o "$out/phase_s.json"
python3 -m ftqc_gadgets analyze exrec:steane,cnot --sector --malignant-pairs 1 -o "$out/exrec_cnot.json"
python3 -m ftqc_gadgets verify "$out/exrec_cnot.json" --full
python3 -m ftqc_compose check tools/ftqc_compose/examples/renormalize-steane-knill.json -o "$out/renorm.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/renormalize-steane-knill.json "$out/renorm.json"
```

On the banked reversible AND workload (three logical qubits, one Toffoli
uncomputed by HMR with a verified `ftqc_uncompute` receipt, recursive
correcting 15-to-1 Reed–Muller distillation, target error 10⁻¹² at p = 10⁻⁶),
the receipt certifies a local-stochastic threshold lower bound of
`575922301/100000000000000` (5.759 × 10⁻⁶; 6.818 × 10⁻⁶ under `"noise":
"depolarizing"`) and selects concatenation level k = 4 with output variation at
most 2.86 × 10⁻¹⁵.

[Gadget guide](ftqc_gadgets/GUIDE.md#unconditional-coherent-channels-and-extended-rectangle-malignant-pairs) ·
[Composition guide](ftqc_compose/GUIDE.md#discharged-level-reduction-and-multivariate-renormalization)

## Certify whole-algorithm space-time and error bounds

`ftqc_compose` `algorithm-cert` joins intrinsic algorithmic error (`exact-zero`,
exact dyadic Chebyshev Grover error `grover-exact`, `runway-tent`, or
`fourier-add`), symbolic `ftqc_uncompute` cleanup receipts, physical 2D-grid or
macro-box schedules with mandatory live-wire idles and bounded factory retries,
and fault-tail bounds (`cone-tail`, `composed-cone-stages`, `exrec-renorm`,
`verified-envelope`, `direct-clifford-audit`, or `multi-call-runway-adder`) into
one deterministic receipt (`ftqc_algo_cert-1`):

```sh
python3 -m unittest ftqc_compose.test_algorithm_cert ftqc_compose.test_multi_call_runway
```

[Algorithm certification guide](ftqc_compose/GUIDE.md#algorithm-space-time-and-error-certification)

For non-ideal-boundary lattice surgery sequences (`ZZ -> XX` without terminal
syndrome resets) and adaptive multi-slot qLDPC blocks, `ftqc_compose`
`windowed-cluster` (`windowed_cluster.py`) enforces overlapping commit+buffer
windows, mandatory live-wire idles, causal feed-forward latency, and 2D
nearest-neighbor coupling (`patch_pair` reaches `< 1e-10` at `d* = 17`, continuous
3-patch `ZZ -> XX` at `d* = 19` at `p = 1e-4` depolarizing).

For closed-box non-Clifford surface-code certification without heuristic
`0.1(100p)^((d+1)/2)` formulas, `surface_magic_factory.py` combines explicit
2D-grid corner $|T\rangle$ injection with Peierls-priced `RM15` and `8-to-CCZ`
stages (`d = (11, 17, 21)` gives `1.44e-12` per `CCZ` at `p = 1e-4`
depolarizing), while `algorithm-cert` enforces `C1`–`C12` (`windowed-matching-peierls`
and `windowed-cluster-cert`, refusing unproved `msc3_z_flagged` escape).

## Run all FTQC batteries

```sh
python3 run_selftests.py ftqc_codes ftqc_faults ftqc_extractors ftqc_decoders ftqc_gadgets ftqc_compose ftqc_uncompute ftqc_magic
```

The `ftqc_faults` entry runs both engine batteries and the cross-engine
checks.

CREDIT: each package's `GUIDE.md` names the papers and programs it follows,
and bracketed keys resolve in [`REFERENCES.md`](../REFERENCES.md). Treating
fault tolerance as properties over fault counts follows Aliferis, Gottesman
and Preskill and Chen et al.; fault equivalence follows Rodatz, Poór and
Kissinger; typed composition follows He, Nguyen and Pattison.

## License

MIT License. Copyright (c) 2026 Anthropic, PBC. Created by Matthew D. Schwartz;
code written by Claude (Anthropic) under his supervision. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root.
