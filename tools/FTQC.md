# Fault-tolerant quantum computing in BootLoops

**Arithmetic competition.** Use the [quantum channel gate](ftqc_uncompute/GUIDE.md), [native carry example](ftqc_compose/RUNWAY_ADDER.md) and [organizer registry guide](ftqc/GUIDE.md) for the scoped arithmetic pilot. The public entry point and signed rules live in QMITcode/FTQC_Certificates, season1.

The [ordinary-patch carry recipe](ftqc_experimental/compose/GRID_CARRY_REPAIR.md) compiles standard encoded arithmetic and supplies an independently checkable lower error bound from live storage.

Eight core packages, `ftqc_codes`, `ftqc_faults`, `ftqc_extractors`,
`ftqc_gadgets`, `ftqc_decoders`, `ftqc_compose`, `ftqc_magic` and
`ftqc_uncompute`, turn claims about fault-tolerant quantum computation with
CSS codes, concatenated and not, into receipts that a separate verifier can
replay. A receipt can state a code
distance, a circuit distance, a decoder radius, a logical error rate bound or
the certified space-time cost of a whole algorithm. This page explains why
the tools belong in BootLoops, what they compute, how they fit together, and
how to run them. It then states the end-to-end theorems they support and
lists what they do not do. A ninth package, `ftqc_non_css`, is a loosely
coupled companion for non-CSS codes and rate-one-half codes at n ≥ 1000; it
shares the receipt conventions and plugs into the core through two narrow
interfaces, and section 10 describes it. The inputs, gates and hazards of
each package are in its own `GUIDE.md`.

Contents

1. [Why fault tolerance belongs in BootLoops](#1-why-fault-tolerance-belongs-in-bootloops)
2. [Theory of operation](#2-theory-of-operation)
3. [The tools at a glance](#3-the-tools-at-a-glance)
4. [Getting started](#4-getting-started)
5. [The tools in detail, with examples](#5-the-tools-in-detail-with-examples)
6. [Surface codes and qLDPC codes to all orders](#6-surface-codes-and-qldpc-codes-to-all-orders)
7. [Whole algorithms: space-time and error in one receipt](#7-whole-algorithms-space-time-and-error-in-one-receipt)
8. [End-to-end theorems and what is machine-checked](#8-end-to-end-theorems-and-what-is-machine-checked)
9. [What the tools do not do](#9-what-the-tools-do-not-do)
10. [Non-CSS and rate-one-half codes: `ftqc_non_css`](#10-non-css-and-rate-one-half-codes-ftqc_non_css)
11. [Run all FTQC batteries](#run-all-ftqc-batteries)

---

## 1. Why fault tolerance belongs in BootLoops

BootLoops began as a toolkit for perturbative field theory: exact reductions,
certified numerics and a receipt for every number. Fault tolerance has the
same structure. A quantum computer is built from parts that each fail with a
small probability p, and fault tolerance is the theory of how the whole can
fail much less often than its parts. That theory is a perturbation expansion
in p, and its results can be stated and checked the way BootLoops states and
checks results about Feynman integrals.

### The problem

Every operation in a quantum computer (a preparation, a gate, an idle step, a
measurement) goes wrong with probability p, which in present hardware is of
order 10⁻³. A useful computation has billions of operations, so run without
protection it fails with certainty. The remedy is redundancy with repeated
checking. One *logical* qubit is stored in n physical qubits, in the subspace
fixed by a set of commuting parity checks (an error-correcting code). The
checks are measured again and again. Their outcomes, the *syndrome*, carry no
information about the stored state and a lot of information about which
faults occurred. A classical program, the *decoder*, reads the syndrome and
chooses a correction. The computation fails only when enough faults occur, in
the right places, for the decoder to choose wrongly.

The task is to bound the probability of that event for a whole computation,
in which every gate acts on encoded qubits and every check is itself built
from faulty operations. The *threshold theorem* says that below a critical p
the failure probability can be made as small as desired at modest cost. It
proves existence; it does not say how many qubits and ticks a given
computation needs at a given p. Estimates of that cost usually come from
Monte Carlo sampling fitted with an ansatz and extrapolated into the low-p
tail. A failure rate of 10⁻¹⁰ cannot be sampled directly.

### From sampling to formulas

![Monte Carlo sampling against exact polynomials in the noise strength](figures/ftqc-sampling-to-formulas.png)

The tools replace sampled estimates with exact formulas in p. A failure
bound is a sum of terms of the form (count) × p^k, each count found by
enumeration, SAT with a checked proof, or a structural lemma, and each sum is
evaluated in rational arithmetic and rounded upward. Given the same input, the
verifier recomputes the same number. In BootLoops terms, such a bound is a
certificate rather than an estimate.

### Why it looks like field theory

- **A free theory with a gauge symmetry.** For Pauli faults in Clifford
  circuits, each fault flips a fixed set of checks and a fixed set of logical
  observables, and the effects of several faults add modulo two. Before
  decoding, the theory is linear over GF(2), and linearity plays the role
  that Gaussianity plays for a free field. Fault sets that differ by a
  stabilizer are physically the same (a gauge redundancy). A logical error is
  a closed loop that no check sees and that cannot be contracted, the
  analogue of a Wilson loop around a handle. The code distance is the length
  of the shortest such loop. For the surface code this is more than an
  analogy: decoding maps onto a Z₂ lattice gauge theory with quenched
  disorder, and the threshold is its phase transition (Dennis, Kitaev,
  Landahl and Preskill, 2002).
- **A process forbidden at low order.** A decoder that corrects any t faults
  has no failure through order p^t. The leading term is A·p^(t+1), where A
  counts the smallest failing fault sets. Finding A is a finite enumeration,
  the counterpart of evaluating the leading diagrams exactly.
- **Two dual expansions.** One can sum over fault sets weighted by p per
  fault, or Fourier transform and sum over *Pauli webs* damped by (1 − 2p) per
  location. These are the low- and high-temperature expansions of one
  quantity, related by the MacWilliams identity (Kramers–Wannier duality).
- **Connected diagrams and Peierls arguments.** When a decoder treats
  far-apart fault clusters independently, the logarithm of the logical
  fidelity is a sum over connected clusters. For a surface code a logical
  error needs a connected chain of faults across the patch. Counting such
  chains, each weighted by p per fault, is a Peierls argument: it gives a
  bound to all orders that decays exponentially in the distance (section 6).
- **A renormalization group.** Nesting codes maps an effective fault rate ε
  to C·ε^(t+1). The map has an unstable fixed point (the threshold), and below
  it the rate flows to zero doubly exponentially in the number of levels
  (Aliferis, Gottesman and Preskill, 2006).
- **Several small parameters.** When gates, idles and measurements fail at
  different rates, the leading exponent is a tropical polynomial, and the
  regions where each class of failing set dominates are normal cones of a
  Newton polytope, as in expansion by regions.

The analogy has limits. The bounds are sums of positive terms with no
cancellations. The interaction is a classical algorithm rather than a local
action, so decoder locality has to be proved decoder by decoder. Rigorous
expansions converge only well below device rates. Non-Clifford operations
break the linear structure and need separate treatment.

---

## 2. Theory of operation

### One inequality, two budgets

![The total error splits into an algorithmic budget and a fault-tolerance budget](figures/ftqc-two-budgets.png)

The goal is a single inequality for a whole computation,

    ε_total(p) = ε_alg + ε_FT(p) < ε_target ,

where ε_alg is the error of the noiseless circuit (for Grover search, an
exact dyadic rational) and ε_FT(p) bounds the chance that physical faults
change the outcome. Every fault cone, factory rejection and idle wire
contributes a polynomial in p. Each term is a rational number, rounded
upward, and the verifier re-checks it.

### The argument passes through levels

A fault-tolerance argument is built in levels. Each level makes its own
statement, counts faults in its own way, and takes receipts from the level
below as inputs.

| Level | Typical statement | What is counted | Tool |
|---|---|---|---|
| Code | every nontrivial logical operator has weight ≥ d | data qubits (static distance) | [`ftqc_codes`](ftqc_codes/GUIDE.md) |
| Circuit | no set of fewer than d faulty locations passes every detector and changes a protected result | faulty locations (circuit distance) | [`ftqc_faults`](ftqc_faults/GUIDE.md) |
| Logical operation | a gadget acts correctly on every encoded input, up to some number of faults | faults plus incoming errors | [`ftqc_gadgets`](ftqc_gadgets/GUIDE.md), [`ftqc_extractors`](ftqc_extractors/GUIDE.md) |
| Decoding | a concrete decoder corrects every pattern up to radius t, or fails with probability at most ε | decoder radius; connected fault chains and clusters | [`ftqc_decoders`](ftqc_decoders/GUIDE.md) |
| Composition | joined operations meet each other's input requirements, and the whole fails with probability at most ε | bad fault supports, decoding events, tails, windows | [`ftqc_compose`](ftqc_compose/GUIDE.md) |
| Resources | a factory delivers magic states of given quality; a logical circuit restores its scratch | output error polynomials; symbolic cleanup checks | [`ftqc_magic`](ftqc_magic/GUIDE.md), [`ftqc_uncompute`](ftqc_uncompute/GUIDE.md) |

The levels are separate because their numbers really differ. Static distance
counts qubits and circuit distance counts locations. One faulty CNOT is one
location even when it damages both of its qubits, so a distance-3 surface
code can sit inside a schedule of circuit distance 2
([hook example](#find-a-hook-in-a-surface-code-schedule)). In the same way, a
code that can correct three errors can come with a practical decoder that
corrects only two ([Golay example](#certify-and-break-a-decoder)).

### The fault model

A *location* is one preparation, gate, idle or measurement in a scheduled
circuit. A fault there is any non-identity Pauli after the operation (all 15
two-qubit Paulis after a CNOT count as one location) or a flipped measurement
outcome. The weight of a fault set is its number of locations. Idles exist
only where the schedule writes them, and closed-box algorithm receipts require
them on every live wire. Because effects of Pauli faults in a Clifford
circuit add over GF(2), "at most j faults" means "a sum of at most j columns
of a binary matrix", and circuit distance becomes a minimum-weight problem of
the same form as code distance.

Two noise laws are used throughout.

- **Independent (depolarizing, `IID-Dep`)**: each location fails
  independently with a stated probability.
- **Local-stochastic (`LS`)**: for every set S of locations,
  Pr[every location of S is faulty] ≤ p^|S|. This bounds every correlation of
  the fault indicators and assumes nothing else. Faults need not be
  independent, and what a faulty location does may be chosen adversarially.

### What every receipt has in common

- **It is bound to its input.** A receipt carries the SHA-256 digest of the
  canonical input. `verify` recomputes the result and refuses a receipt whose
  input, evidence or result has been edited.
- **Bounds are intervals.** An upper end comes with a witness that a separate
  code path replays (a logical operator, a fault set, a failing syndrome). A
  lower end names its proof: exhaustive enumeration, a SAT refutation whose
  LRAT proof is re-checked by `ftqc_codes`, a structural lemma whose
  hypotheses are checked on the instance, or, for code distance, a Lean 4
  theorem. A value is exact when the two ends meet.
- **A failed claim is a result.** A counterexample exits 1 and is written out
  with its witness. A search that exhausts its budget leaves the claim open; it
  is not a counterexample.
- **Premises are listed.** Ideal boundaries, declared noise laws, supplied
  contracts and theorems quoted from papers are written into the receipt, and
  a result that depends on them is marked conditional.
- **Arithmetic is exact.** Bits over GF(2), integers, rationals, and exact
  algebraic numbers in Z[ω₈] and Q(√2). The newer engines refuse
  floating-point literals in their inputs. Decimal output is rounded outward.

Exit codes are shared: 0 proved or verified, 1 counterexample or refused
receipt, 2 malformed input. `ftqc_extractors` and the surgery commands of
`ftqc_gadgets` use 3 for a search that ended without a decision.

---

## 3. The tools at a glance

| Tool | The question it answers | What it returns |
|---|---|---|
| [`ftqc_codes`](ftqc_codes/GUIDE.md) | What are n, k, d_X, d_Z and the lightest stabilizers of a CSS code? Which logical basis is in use, and what does a physical Clifford word do to it? | distance intervals from seven proof legs; construction, basis and signed-action receipts |
| [`ftqc_faults`](ftqc_faults/GUIDE.md) | In a scheduled Clifford circuit, which fault sets escape the detectors and what do they leave behind? Is one circuit fault-equivalent to another? | fault model, circuit distance, strict fault tolerance at low order (audit engine); fault equivalence and ZX rewrite proofs (ZX engine) |
| [`ftqc_extractors`](ftqc_extractors/GUIDE.md) | What logical measurement, logical T or injected state does an apparatus attached to a memory produce, and what distance does it keep? | static, phenomenological and circuit-level receipts for HGP, bivariate bicycle and general CSS memories, and for surface-code lattice surgery |
| [`ftqc_gadgets`](ftqc_gadgets/GUIDE.md) | What does a gadget with its decoder do to an arbitrary encoded input carrying incoming errors? | gate and error-correction properties at low order, coherent-channel and malignant-pair certificates, locality certificates, purification trees, fault cones of whole schedules, staged non-Clifford gates |
| [`ftqc_decoders`](ftqc_decoders/GUIDE.md) | Does a given decoder correct every pattern up to radius t? What logical error rate follows, to all orders? | radius certificates and failure witnesses; Peierls bounds for surface codes (`matching_peierls`) and qLDPC codes (`cluster_cert`); cluster enclosures; exact eigenvalues of small problems |
| [`ftqc_compose`](ftqc_compose/GUIDE.md) | Does one operation's output meet the next one's input requirements, and what failure probability and space-time cost follow? | typed joins, level reduction, renormalization and threshold lower bounds, tail bounds over fault cones, windowed surgery (`windowed-cluster`), surface magic factories, closed-box algorithm certificates (`algorithm-cert`) |
| [`ftqc_magic`](ftqc_magic/GUIDE.md) | What output quality, acceptance and size does a magic-state factory or cultivation pipeline have, and may its outputs be used as independent? | exact distillation algebra, recycled schedules, cultivation distances, correlation rules |
| [`ftqc_uncompute`](ftqc_uncompute/GUIDE.md) | Does measurement-based cleanup in a logical reversible circuit preserve its action? Is a pebbling schedule valid? | symbolic checks of Hadamard-measure-reset (HMR) cleanup, block proofs for wide arithmetic, pebbling and mask validators |

`ftqc_faults` holds two engines with their own guides:
[`ftqc_faults.audit`](ftqc_faults/audit/GUIDE.md) (location faults in one
circuit) and [`ftqc_faults.zx`](ftqc_faults/zx/GUIDE.md) (relations between
circuits, after Rodatz, Poór and Kissinger).

The companion package sits outside this table because it answers the same
questions for codes the eight do not handle:

| Companion | The question it answers | What it returns |
|---|---|---|
| [`ftqc_borrowed_id`](ftqc_borrowed_id/GUIDE.md) | Does an arbitrary-level borrowed-identity, catalytic, compressed, or malleable parent factory satisfy exact ANF decoupling, and what closed-box 2D surface cost does it achieve? | exact level-`l` ANF check & statevector verification, catalytic/malleable bounds, check-symmetry-broken `d >= 3` SAT+LRAT, and 19 `matching_peierls` surface schemes (`ftqc_borrowed_id-receipt-1`) |
| [`ftqc_non_css`](ftqc_non_css/GUIDE.md) | For a non-CSS code, or a rate-one-half code with n ≥ 1000, what distance is proved and what logical failure bound holds to all orders? | Pauli distance proofs (LRAT, symmetry-sharded `SBNB1`); Knill, Steane and flagged extraction circuits with priced non-CSS preparation; two-stage percolation bounds whose threshold does not depend on n ([section 10](#10-non-css-and-rate-one-half-codes-ftqc_non_css)) |

### How the receipts connect

![How receipts flow between the eight FTQC tools, level by level](figures/ftqc-tools.svg)

Each arrow is a check: the consumer re-verifies the producer's receipt or
rebuilds the evidence it needs.

- **Code to circuit.** `ftqc_faults`, `ftqc_gadgets` and `ftqc_extractors`
  build circuits from `ftqc_codes` constructions and reuse its GF(2) algebra,
  CNF encoding and LRAT checker.
- **Logical measurement to circuit audit.** `ftqc_extractors` exports X and Z
  probe circuits; the audit engine computes their fault model.
  [Comparison guide](ftqc_extractors/AUDIT.md)
- **Circuit to gadget.** `ftqc_gadgets` adds encoded Bell inputs, reference
  qubits and decoders to the audit propagator, so a property holds for every
  input state. Its signed surgery instruments are installed on shared
  hardware by `ftqc_extractors`. [Surgery interface](ftqc_gadgets/SURGERY.md)
- **Distance to decoding.** `ftqc_decoders` checks concrete decoders against
  the distances, supplies procedural decoders to `ftqc_gadgets`, and turns
  circuits into the matching graphs and cluster problems behind its Peierls
  bounds.
- **Gadgets and decoders to bounds.** `ftqc_compose` reads gadget,
  extractor, decoder and factory receipts, checks typed joins, turns fault
  cones or windows into tail bounds, and prices schedules in physical
  locations.
- **Factories to consumers.** `ftqc_magic` exports contracts with an explicit
  correlation mode. `ftqc_compose` refuses to treat correlated outputs as
  independent.
- **Logical circuits to physical audit.** `ftqc_uncompute` lowers logical
  circuits to the audit and ZX engines and binds wide arithmetic to a
  correction schedule. [Bridge](ftqc_uncompute/adapters/ftqc_bridge.py)
- **The companion.** `ftqc_non_css` reuses the LRAT checker of
  `ftqc_codes` and the provenance of `ftqc`. Its distance and percolation
  receipts are replayed by `python3 -m ftqc verify` and the registry, and
  enter `ftqc_compose` through one engine, `windowed-percolation-cert`.
  Nothing else connects them.

### From an algorithm to a receipt

![The four-stage certification pipeline](figures/ftqc-cert-pipeline.png)

Used together, the tools certify an algorithm in four stages: (1) state the
logical circuit and its exact algorithmic error, with cleanup proved by
`ftqc_uncompute`; (2) lay out a physical tick schedule of disjoint
space-time boxes on a stated connectivity, with idles on every waiting wire;
(3) certify the components (codes, circuits, decoders, gadgets, factories);
(4) compose them in `ftqc_compose`, which writes one receipt that `verify`
replays from scratch. The judge shown in the figure belongs to the
certification study that used the tools, not to BootLoops.

---

## 4. Getting started

From the BootLoops root, with Python 3.10 or later and only the standard
library:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
python3 -m ftqc_codes certify steane -o "$out/steane.json"
python3 -m ftqc_codes verify "$out/steane.json" --full
```

Every tool has the same pattern: `check` (or `certify`, `analyze`) writes a
receipt, and `verify` replays it. All newly generated receipts carry a
deterministic `bootloops` provenance block (`version`, `git_commit`, `git_dirty`,
and `package_source_sha256`). Use `python3 -m ftqc` for cross-version verification
(`EXACT`, `CLAIM-EQUIVALENT`, `SOUND-STRONGER`, `REFUSED`), historical worktree
replay (`replay-at`), spec migration (`migrate-spec`), and visual inspection
(`inspect`, `render`, `compare`). See [Receipt versioning, reproducibility and inspection](#receipt-versioning-reproducibility-and-inspection)
and [`ftqc/GUIDE.md`](ftqc/GUIDE.md). All examples below assume the two `export`
and `out=` lines above. Optional extras: CaDiCaL on `PATH` (or
`FTQC_CODES_CADICAL`) for SAT legs, Stim for cross-checks, and a built
Lean-QEC checkout for Lean distance proofs (see the
[code guide](ftqc_codes/GUIDE.md)). To run every battery, see
[Run all FTQC batteries](#run-all-ftqc-batteries).

### Receipt versioning, reproducibility and inspection

![Sample FTQC Certificate Sheet](figures/ftqc-receipt-sheet.svg)

*A self-contained SVG certificate sheet (`python3 -m ftqc render --format svg --verify`)
showing the Passport Banner and six anti-loophole pills, the 2D space-time box
layout (`Q × D`), the outward-rounded error-budget waterfall, and the trust DAG.*

`ftqc_compose` emits schema `ftqc_compose-2` (`ftqc_algo_cert-2`), separating the
mathematically decisive `claim` (`claim_sha256`) and `bootloops` provenance from
non-normative `diagnostics` (`schedule_summary`, `schedule_layout`,
`resource_breakdown`, `ft_engine_version`), while remaining backward-compatible
with legacy `ftqc_compose-1` / `ftqc_algo_cert-1` receipts:

```sh
python3 -m ftqc verify "$out/cert.json" --spec "$out/spec.json"        # claim-equivalent by default
python3 -m ftqc verify "$out/cert.json" --spec "$out/spec.json" --mode exact
python3 -m ftqc verify "$out/cert.json" --spec "$out/spec.json" --mode sound
python3 -m ftqc replay-at spec.json old_receipt.json --dep-dir deps/
python3 -m ftqc migrate-spec old_spec.json --dep-dir deps/ -o new_spec.json --recertify new_receipt.json
python3 -m ftqc inspect "$out/cert.json" --spec "$out/spec.json" --verify
python3 -m ftqc render "$out/cert.json" --spec "$out/spec.json" --format html -o "$out/inspect.html" --verify
python3 -m ftqc compare cert_a.json cert_b.json --format html -o "$out/compare.html"
```

---

## 5. The tools in detail, with examples

The examples go bottom-up through the levels of section 2, from one code to
gadgets, decoders and composed schedules. Each says what the commands report
and what the result does not cover.

### 5.1 Codes (`ftqc_codes`)

#### Certify a code

```sh
python3 -m ftqc_codes certify steane -o "$out/steane.json"
python3 -m ftqc_codes verify "$out/steane.json" --full
python3 -m ftqc_codes certify qr:47 -o "$out/qr47.json"
python3 -m ftqc_codes verify "$out/qr47.json" --full
```

Steane has n = 7, k = 1, d = 3 and lightest stabilizers of weight 4. The
[[47,1,11]] quadratic-residue code has d = 11 and lightest stabilizers of
weight 12. Both distances are proved by exhaustive information-set
enumeration (leg A), and every upper end is a logical operator that `verify`
checks. For codes beyond enumeration, the receipt falls back to the BCH
bound, disjoint logical cuts, symmetry-orbit branch and bound, or the
concatenation product bound, and records which leg it used.

With CaDiCaL or a built Lean-QEC checkout, `certify` also produces
solver-independent SAT refutations (leg B) and Lean 4 distance theorems
(leg C):

```sh
python3 -m ftqc_codes certify steane --legs A,B --workdir "$out/sat" -o "$out/steane_sat.json"
FTQC_CODES_LEANQEC=/path/to/Lean-QEC python3 -m ftqc_codes certify steane --legs C --workdir "$out/lean" -o "$out/steane_lean.json"
```

Leg B re-checks every LRAT deduction in `ftqc_codes/lrat.py` without trusting
the solver. Leg C writes `theorem Steane_dist : 3 ≤ steane.toBSM.distance`,
runs `lake env lean`, and classifies `#print axioms` into standard, compiler
trust and unexpected.

#### Code automorphisms

An action receipt names a memory, an ordered logical basis, a physical
Clifford word and the signed image of every logical X and Z. A virtual
relabelling carries no timing or distance evidence; each physically
installed two-qubit gate needs a coupler.

```sh
ex=tools/ftqc_codes/examples
python3 -m ftqc_codes verify "$ex/steane.qldpc-h.action.json" --code steane
python3 -m ftqc_codes verify "$ex/five_qubit.autqec.action.json" --code "$ex/five_qubit.stabilizer.json"
gb='bb:9,1,x0+x1,x1+x2+x3+x5+x7+x8'
python3 -m ftqc_codes action "$gb" "$ex/gb18-fold.steps.json" -o "$out/fold.json"
python3 -m ftqc_codes verify "$out/fold.json" --code "$gb"
```

The first two receipts come from external discovery programs (qLDPC, AutQEC)
and are replayed here. The third is a phase fold on an 18-qubit generalized
bicycle code (Table 4 of the GBAutomorphisms examples): an involution with CZ
on each two-cycle and S on each fixed point, followed by Z on sites 1, 3, 4
and 7. It preserves the signed checks and maps the two logical X generators
to +XZ and −ZX. The CZ layer alone fails signed replay. A steps file
`{"actions":[...],"word":[0,{"inverse":0}]}` composes verified generators
into one action, and non-CSS codes use schema `ftqc_codes-stabilizer-1`.
[GBAutomorphisms Table 4 input](https://github.com/ajdav136/GBAutomorphisms/blob/4fc6b77ec17bb9f43de381384a9228f83fde52ce/Examples_table4.ipynb)

Reaching a logical state and installing the operation are separate claims.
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
single-location faults, each leaving data weight one. A circuit distance
would also need a detection or recovery protocol. In the batteries, the same
receipts compare a translated seed with ordinary surgery on LP(8,4) (42
couplers and a single harmful fault, against six couplers and distance two),
and find 36 signed logical actions from the 12-by-6 translations of BB144, as
in the shift group of the Qiskit bicycle compiler.

#### Addressable high-rate blocks

`ftqc_codes` emits construction and basis receipts that bind matrices, named
symplectic logical slots and lift symmetries for lifted-product, two-block
group algebra, quantum Tanner, radial and pair-partition codes.
`ftqc_extractors.addressable_surgery` installs signed slot measurements on an
explicit coupler inventory, and `ftqc_compose.addressable_magic` delivers a
verified T state into a named slot while preserving the other slots.

```sh
python3 -m ftqc_codes construct pp256 -o "$out/pp256.construct.json"
python3 -m ftqc_codes basis lp6_2 --method spectral -o "$out/lp6_2.basis.json"
python3 -m unittest ftqc_extractors.test_highrate_qec ftqc_compose.test_addressable_magic
```

Published distances that exceed the search budget stay under `paper_claims`
and are not used as proved bounds.

### 5.2 Circuits (`ftqc_faults`)

#### Find a hook in a surface-code schedule

```sh
python3 -m ftqc_codes certify rotated_surface:3 -o "$out/code.json"
python3 -m ftqc_faults audit analyze surface:3,2,z -o "$out/standard.json"
python3 -m ftqc_faults audit analyze surface:3,2,z,bad -o "$out/hook.json"
```

The distance-3 rotated surface code has static distance 3. Two rounds of
syndrome extraction (174 locations) with the standard CNOT order have circuit
distance 3. With the hook-aligned order (`bad`) the circuit distance drops to
2, and the receipt gives a two-fault set that passes all 16 detectors and
flips the logical. The encoded input and final measurement are ideal.

#### Compare two circuits: the five-ancilla Steane extractor

```sh
python3 -m ftqc_faults zx equiv steane_5anc steane_spec --w 3 --noise-model circuit_css --code steane_7_1_3
python3 -m ftqc_faults steane -o "$out/steane-bridge.json"
python3 -m ftqc_faults steane --verify "$out/steane-bridge.json"
```

The 15-CNOT, five-ancilla X-syndrome extractor of Rodatz, Poór and Kissinger
is 3-fault-equivalent to its specification on the Steane codespace when X
and Z faults are counted separately (`circuit_css`). The bridge then checks
the two engines against each other: for all 455 single-location fault modes,
the ZX propagator and the audit engine must agree on the detectors, the five
raw measurement records and the output Pauli.
[Model, boundaries and fault weights](ftqc_faults/GUIDE.md#five-ancilla-steane-extractor)

### 5.3 Gadgets (`ftqc_gadgets`)

#### Check a gadget on unknown inputs

```sh
python3 -m ftqc_gadgets analyze knill:steane,anc=spec --check ec:1 --close 1 -o "$out/gadget.json"
python3 -m ftqc_gadgets verify "$out/gadget.json" --full
```

Teleportation-based (Knill) error correction on Steane has the
error-correction properties through order one: for any input and one fault
or one incoming error, the output is within the fault weight of the ideal
state. The input enters as half of an encoded Bell pair, which makes "for
every input" a property of one stabilizer state.

Enumeration does not reach the radius of QR-47. A locality certificate
proves instead that every fault and every incoming error stays on its own
coordinate, and it re-proves the decoder radius on the check matrix:

```sh
python3 -m ftqc_gadgets analyze steane_ec:qr:47,anc=spec --local --code-receipt "$out/qr47.json" --no-tables -o "$out/outer.json"
python3 -m ftqc_gadgets verify "$out/outer.json"
```

The properties then hold whenever faults and input errors touch at most five
of the 47 coordinates, however many faults lie inside them. Read with each
coordinate as a column of inner blocks, this is the outer half of a two-level
argument.

The ancillas of these gadgets are specifications. A purification tree that
makes one is certified separately:

```sh
python3 -m ftqc_gadgets analyze prep:qr:47,zero,tree=XZXZ,rounds=2 --tree --strict --light --wmin 11 -o "$out/zero.json"
python3 -m ftqc_gadgets verify "$out/zero.json"
```

The 16-leaf tree (8,867 locations) acts as its specification unless four
leaves in one sector hold a fault that can spread.

#### Trace a fault through a correction schedule

A decoder sees the faults that can reach its block and Pauli sector by the
time it runs. `ftqc_gadgets cones` follows these sources through transversal
gates, idles, measurements and corrections, at one or two levels:

```sh
python3 -m ftqc_gadgets cones tools/ftqc_gadgets/examples/two-level-cones.json -o "$out/cones.json"
python3 -m ftqc_gadgets verify "$out/cones.json"
```

The seven-layer example has eight inner and four outer decoding events. In
the X sector the outer correction sees inner events 0 and 2, and the output
after it sees events 2, 4 and 6: once the correction succeeds, the earlier
error stops contributing. Three `ftqc_compose` studies continue from there:
`cone-bound` turns cones into a bound on decoding failure, `filter-contract`
derives ancilla contracts from a certified purification tree, and `volume`
prices a schedule in expected physical locations (65,578 for the banked
two-level example).

```sh
python3 -m ftqc_compose check tools/ftqc_compose/examples/filter-contract-golay.json -o "$out/filter.json"
python3 -m ftqc_compose check tools/ftqc_compose/examples/volume-two-level.json -o "$out/volume.json"
```

The `closure` study chains these under local-stochastic noise alone; see
[section 8](#8-end-to-end-theorems-and-what-is-machine-checked).
[Tail bounds](ftqc_compose/GUIDE.md#tail-bounds-over-fault-cones) ·
[Filter calculus](ftqc_compose/GUIDE.md#filter-calculus-for-purification-trees) ·
[Volume](ftqc_compose/GUIDE.md#volume-of-a-schedule)

#### Non-Clifford gates without magic states

```sh
python3 -m ftqc_gadgets staged tools/ftqc_gadgets/examples/staged-pieceable-ccz.json -o "$out/ccz.json"
python3 -m ftqc_gadgets verify "$out/ccz.json"
python3 -m ftqc_compose check tools/ftqc_compose/examples/switched-t.json -o "$out/t.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/switched-t.json "$out/t.json"
```

The first study applies CCZ to three Steane blocks in four pieces with
syndrome readings between them (Yoder, Takagi and Chuang). The second raises
a Steane qubit into the 15-qubit punctured Reed–Muller code, applies
transversal T† and lowers it again (Anderson, Duclos-Cianci and Poulin).
Every single fault is recovered, with coherence kept on every basis column.
Under pairwise joint failure probability p², the switched T fails with
probability at most 44431/10¹² at p = 10⁻⁶. Cat seeds, classical control and
the final syndrome measurement are ideal.
[Protocols, model and replay](ftqc_gadgets/STAGED.md)

### 5.4 Logical measurements on qLDPC and surface memories (`ftqc_extractors`)

#### Measure a logical qubit of the gross code

```sh
spec=tools/ftqc_extractors/examples/gross-circuit.json
python3 -m ftqc_extractors check "$spec" -o "$out/distance.json"
python3 -m ftqc_extractors verify "$spec" "$out/distance.json"
```

This is the logical Z measurement of the [[144,12,12]] bivariate bicycle
gross code with the 18-edge partial extractor of Cross, He, Rall and Yoder,
compiled to a seven-round schedule on 319 qubits. The merged [[162,11,12]]
code keeps static distance 12. Each of the two CSS probes has 25,048 noisy
locations, and the receipt proves exact circuit distance **7**: a projected
search excludes every harmful set of at most six faults, and flipping one
port measurement in every round changes the result while passing every
detector. With twelve rounds the exact distance is 10
([details](ftqc_extractors/GROSS_CIRCUIT.md)).

#### Lattice surgery on surface-code patches

```sh
for axis in xx zz; do
    python3 -m ftqc_extractors.surgery_bench "surface-$axis" -o "$out/$axis.json"
    python3 -m ftqc_extractors check "$out/$axis.json" -o "$out/$axis-proof.json"
    python3 -m ftqc_extractors verify "$out/$axis.json" "$out/$axis-proof.json"
done
```

Two distance-3 rotated patches are merged with nearest-neighbour couplers.
For each axis the receipt checks that every ideal measurement branch measures
the signed parity, excludes all one- and two-location faults, and replays a
three-fault witness: the circuit distance is exactly 3. These low-order
receipts use ideal boundaries; the all-order, reset-free version is in
[section 6](#6-surface-codes-and-qldpc-codes-to-all-orders).

#### Supply states from inside a CSS memory

The simultaneous injection checker verifies a fresh CSS source from the
signed logical action on its carriers, following Liu et al., on BB144 and
HGP225 inputs. Sampled histograms reproduce published figures but do not
certify a noisy T source.
[Injection study](ftqc_extractors/INJECTION.md)

### 5.5 Decoders (`ftqc_decoders`)

#### Certify and break a decoder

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
```

On the gross code, plain belief propagation does not converge on a
weight-three half of a weight-six stabilizer, while Relay-BP, BP+LSD and
BP+OSD each correct it. This is one witness, not a radius certificate.

#### Bounds to all orders

Radius certificates stop at small weight. Three studies give logical error
bounds to all orders. They are the subject of section 6:

- `matching_peierls`: surface codes and other graphlike circuits;
- `cluster_cert`: qLDPC codes, under a provably local decoder;
- `enclose_linked_cluster`: a two-sided enclosure for independent faults,
  exact at leading order
  ([guide](ftqc_decoders/GUIDE.md#linked-cluster-enclosure)).

### 5.6 Composition (`ftqc_compose`)

`ftqc_compose` is the hub. Its studies include typed joins of wires, codes,
bases and decoders; level reduction after He, Nguyen and Pattison;
local-stochastic and fault-cone tail bounds; purification-tree contracts;
the two-level `closure` and all-level `renormalize` chains (section 8);
`regions` of several noise rates; schedule volumes; and the surface-code and
algorithm engines of sections 6 and 7. A decoded surgery receipt can be
priced directly:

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

No single-location fault among the 1,542 locations of the ZZ surgery causes a
wrong bit, but the pair union bound charges every pair and gives about
1.2 × 10⁻⁴ at p = 10⁻⁵. That gap between "fault-tolerant at low order" and
"small to all orders" is what section 6 closes for surface codes.

The arithmetic case studies of `ftqc_compose` (512-bit Cuccaro, CRT, runway
and polynomial-digit adders, protected carries, packed fetch and writeback)
are indexed in the [compose README](ftqc_compose/README.md), starting from
the [two-stage carry comparison](ftqc_experimental/compose/CARRY_HANDOFF.md). The
[Golay carry installation](ftqc_experimental/compose/GOLAY_CARRY_REPAIR.md) binds logical
ports to an all-to-all physical tape and gives a quantitative obstruction
from noisy concentrated parity.

### 5.7 Resources (`ftqc_magic`, `ftqc_uncompute`)

#### Factories and cultivation

```sh
ex=tools/ftqc_magic/examples
python3 -m ftqc_magic check $ex/bh49_recycled_5qubits.json -o "$out/bh49.json"
python3 -m ftqc_magic verify $ex/bh49_recycled_5qubits.json "$out/bh49.json"
python3 -m ftqc_magic check $ex/flagged_cultivation_caliper_15to1.json -o "$out/pipe.json"
python3 -m ftqc_magic verify $ex/flagged_cultivation_caliper_15to1.json "$out/pipe.json"
```

The Bravyi–Haah 49-to-1 factory has distance 5 and leading error 1411p⁵, and
check-qubit recycling reduces its 14 logical wires to 5 active qubits
(independent input errors, ideal Clifford checks). For magic-state
cultivation (MSC-3), an exact simulation of the Clifford errors that arise
when a Pauli fault passes a T check finds four weight-two fault sets that
corrupt |T⟩ undetected: the unflagged |T⟩ distance is 2, although a Clifford
proxy of the same schedule has distance 3. Two Z-flag qubits restore distance
3. The pipeline example uses a heuristic surface-code error per rotation; the
closed-box surface factories of section 6 replace it.
[Magic guide](ftqc_magic/GUIDE.md)

The [SOFT physical checker](ftqc_magic/GUIDE.md#physical-soft-preparations)
replays standalone distance-3 noisy cultivation, produces the law of a bare
T output and computes the exact encoded overlap at two physical surface
handoffs; its distance-5 checker rebuilds rational points from modular
characters.

#### Carry a distillation bound into a logical T gate

```sh
python3 -m unittest ftqc_compose.test_logical_t
```

A correcting 15-to-1 factory feeds an eight-qubit HGP memory into the
extractor's logical T gate. All four adaptive branches are checked with exact
eighth-root phases, and half the diamond distance of the logical channel is
bounded by 21/2000 at p = 1/100.
[Logical T study](ftqc_compose/GUIDE.md#from-a-distilled-qubit-to-logical-t)

#### Measurement-based uncomputation

```sh
dqi=tools/ftqc_uncompute/examples/dqi_rs_tiny_mbuc.kmx
python3 -m tools.ftqc_uncompute check "$dqi" -o "$out/dqi.json"
python3 -m tools.ftqc_uncompute verify "$out/dqi.json" --target "$dqi"
python3 -m tools.ftqc_uncompute blocks tools/ftqc_uncompute/examples/block_adder_4bit.json -o "$out/add4.json"
```

The symbolic check proves that scratch is restored, resets are clean, public
outputs do not depend on measurement outcomes, and every outcome-dependent
phase is cancelled. Wide programs that exceed the global budget are proved
block by block with `blocks`, which states the arithmetic as an exact integer
relation and binds the program to a correction schedule.
[Cuts and block programs](ftqc_uncompute/GUIDE.md#wide-arithmetic-cuts-and-block-programs)

---

## 6. Surface codes and qLDPC codes to all orders

![Status of three code families under closed-box exact-rational certification at p = 10⁻⁴](figures/ftqc-code-family-verdict.png)

The methods of section 5 count faults globally: a block fails when more than
t faults land anywhere in it. That works for concatenated codes, whose blocks
are small. It fails for surface codes and qLDPC codes, for five reasons:

1. **The global binomial wall.** A distance-19 surface-code memory has about
   57,000 locations. At p = 10⁻⁴ the expected number of faults (about 5.7)
   already exceeds what any global count can tolerate. The binomial tail never
   falls below 2 × 10⁻⁴ and rises with d (to 6 × 10⁻² at d = 19), although
   the faults are far apart and harmless.
2. **Hooks and time boundaries.** Syndrome extraction uses CNOTs inside the
   block over many rounds, so single faults spread (the hook example above).
3. **Degeneracy.** The lightest stabilizers weigh no more than d, which breaks
   the locality lemma used for Steane, Golay and QR-47, and qLDPC blocks hold
   several logical qubits.
4. **Decoder non-locality.** Cluster factorization needs a local decoder, and
   global decoders such as BP+OSD do not have one.
5. **Ideal boundaries and heuristic magic.** Surgery receipts assumed clean
   inputs and resets, and factory pipelines used the unproved formula
   0.1(100p)^((d+1)/2).

Four engines replace global counting with Peierls-type sums over connected
fault structures. The physical idea is that a logical failure needs a
*connected* chain of faults spanning the code, and the number of such chains
of length L grows only exponentially in L while each costs p^(L/2). Below a
certified spectral radius the sum converges, and the bound decays
exponentially in d instead of saturating.

### 6.1 Surface-code memory: `matching_peierls`

`ftqc_decoders.matching_peierls` takes a scheduled circuit, projects it onto
one Pauli sector, checks that every fault mode is graphlike (it flips at most
two detectors), and builds the matching graph. It then:

1. computes the exact circuit distance d_circ by a shortest-path search on a
   two-sheet cover of the graph, with a replayable fault witness;
2. sums the weights of all non-backtracking odd-parity walks of length
   d_circ … ℓ by dynamic programming in rational arithmetic, where a walk of
   length L is charged by a Chernoff bound for ⌈L/2⌉ of its faults occurring;
3. bounds every longer walk with a geometric tail, using an explicit rational
   vector u > 0 that certifies a Collatz–Wielandt spectral radius
   ρ_ub = max (Tᵀu)_e / u_e < 1 for the non-backtracking transfer matrix T.

`verify` replays the whole computation, and the self-test checks that a
forged spectral bound is refused. The bound
holds for equal-weight minimum-weight matching, under independent
depolarizing noise or under local-stochastic noise.

```sh
echo '{"study": "matching_peierls", "physical_p": "1/10000", "noise": "depolarizing",
       "problem": {"kind": "surface_memory", "distance": 7, "rounds": 7, "basis": "Z"}}' > "$out/mp.json"
python3 -m ftqc_decoders check "$out/mp.json" -o "$out/mp-receipt.json"
python3 -m ftqc_decoders verify "$out/mp-receipt.json"
```

For a distance-7, seven-round memory (2,996 locations) this certifies
d_circ = 7, ρ_ub ≈ 0.236 and a Z-sector logical error rate of at most
9.8 × 10⁻⁷ at p = 10⁻⁴, in under a second. Changing the schedule to the
hook-aligned order of section 5.2 drops d_circ from 3 to 2.

![Certified logical error upper bound against surface-code distance at p = 10⁻⁴](figures/ftqc-surface-peierls-scaling.png)

*Certified logical error upper bound (vertical axis, p = 10⁻⁴) against
rotated surface-code distance d, for memory and two-patch surgery. Under
local-stochastic noise the default walk length (ℓ ≈ 40) leaves a plateau;
extending it to ℓ = 75–85 restores exponential decay.*

Across a sweep of d = 3 … 27, memory crosses 10⁻¹⁰ per sector at **d = 13**
(1.3 × 10⁻¹¹, depolarizing) and **d = 17** (3.8 × 10⁻¹¹,
local-stochastic). The global binomial bound at the same p is above 10⁻⁴ for
every d.
[Guide](ftqc_decoders/GUIDE.md#matching-graph-peierls-enclosure-matching_peierls)

### 6.2 qLDPC codes: `cluster_cert`

qLDPC checks have weight six or more, so fault modes are hyperedges and
`matching_peierls` refuses them (`NON-GRAPHLIKE-MECHANISM`).
`ftqc_decoders.cluster_cert` instead requires a decoder that is provably
local: a base decoder such as BP+OSD or BP+LSD wrapped in `localized(...)`
with a stated detector range (a bare global decoder is refused). It enumerates every connected cluster
of fault mechanisms up to a stated size, each counted once at its smallest
root. The largest size with no failing cluster is the certified cluster
radius t_cl. Larger clusters are charged by a lattice-animal tail. The
enumeration shards over roots, so it can be spread across a batch cluster
and the shards replayed.

```sh
echo '{"study": "cluster_cert", "physical_p": "1/10000", "noise": "depolarizing",
       "decoder": {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2},
       "max_cluster_size": 2, "problem": {"kind": "bb72", "sector": "Z"}}' > "$out/cc.json"
python3 -m ftqc_decoders check "$out/cc.json" -o "$out/cc-receipt.json"
python3 -m ftqc_decoders verify "$out/cc-receipt.json"
```

On [[72,12,6]] this enumerates 2,628 clusters in a few seconds and certifies
t_cl = 2. Earlier global-OSD runs on BB144 enumerated 497,712 clusters of
size at most three and found **144 failing clusters of weight three** (`t_cl = 2`,
`ler_hi = 1.862e-9`), which were single-group BP+OSD trapping sets. With exact
local minimum-weight decoding (`local_mwd`) wrapped in G-equivariant
localization (`equivariant_localized`) and Burnside automorphism orbit
compression (`use_orbits=True`), all weight-three and weight-four failures on
static BB144 disappear: enumerating 498,685,116 clusters through size five
(`18,220,518` raw orbit-compressed evaluations, 27.4× compression) certifies
**t_cl = 4** and tightens the BB144 static bound at p = 10⁻⁴ by five orders of
magnitude to **1.221 × 10⁻¹⁴**. For circuit-level qLDPC memories
(`qldpc_memory`), the unweighted scalar tail falls below 10⁻⁴ when degree D
reaches several hundred, whereas the heterogeneous Kotecký–Preiss tree verifier
(`kp_threshold_p`) paired with depth-optimal parallel BB/colored schedules
(`schedule="bb_parallel"`) lifts certified circuit-level thresholds above
10⁻⁴ (`4.0 × 10⁻⁴` on `bb54_parallel_r2`, `3.0 × 10⁻⁴` on `bb72_parallel_r2`,
`1.5 × 10⁻⁴` on `bb144_parallel_r2` under depolarizing noise) and certifies
`t_cl = 2` (`0` fails through weight two) through weight three on `bb54_parallel_r2`
(`34.9M` clusters) and `bb72_parallel_r2` (`82.8M` clusters) as well as
`gb54_parallel_r2` (`w = 2`). Combining exact failing cluster weights with the
exact heterogeneous elementary symmetric remainder `het_binom` (`e_{s_rem}(q)`)
and `evaluate_cluster_polynomial` tightens `p = 10⁻⁴` circuit bounds by `62–65×`
on `bb54_parallel_r2` (**3.088 × 10⁻⁶**, within `1.54×` of independent Stim+`ldpc`
BP+OSD Monte Carlo `2.0 × 10⁻⁶`) and `bb72_parallel_r2` (**9.447 × 10⁻⁶**), and
`7.3×` on `bb144_parallel_r2` (**2.466 × 10⁻³**). By contrast, the irregular
non-Abelian two-round colored `HGP58` circuit exposes weight-one failures
(`t_cl = 0`) at detector range two (`1.247e-2` bound vs `1.10e-2` same-decoder
MC, `1.13×` tightness). `hypergraph_peierls` provides the companion
optimal-MWD Peierls bound on G_mech^1 (`optimal_mwd_theoretical_ceiling`), and
`matching_peierls` auto-extends `l_exact` to suppress local-stochastic
truncation plateaus.
[Guide](ftqc_decoders/GUIDE.md#hypergraph-cluster-peierls-enclosure-cluster_cert)

Stored Kotecký–Preiss witnesses (`kp_witness`, `kp_threshold_witness`) let
`evaluate_cluster_polynomial` check a bound below threshold without solving
the condition again (`FORGED-KP-WITNESS` on tamper), and
`solve_orbit_kp_tree_witness` searches for a threshold over mechanism orbits.
Optional C++17 orbit-shard searches (`ftqc_decoders/accel/orbit_cluster_enum.cpp`,
`ftqc_codes/accel/orbit_minweight_fast.cpp`) agree bit for bit with the
Python reference (`python3 -m unittest ftqc_decoders.test_cpp_accel`).

The cluster bound has a ceiling. When every fault mechanism of a window
interacts with every other, which happens once three steps on the
interaction graph cover the block, the Kotecký–Preiss condition holds only
while the whole window carries less than about e⁻¹ ≈ 0.37 expected fault
weight. Registry thresholds of 18 of 26 static codes sit within 5% of that
line. Codes of rate near one half at n ≥ 1000 are past it; the companion
package of [section 10](#10-non-css-and-rate-one-half-codes-ftqc_non_css)
handles them with a different decoder.

### 6.3 Lattice surgery without ideal resets: `windowed-cluster`

A computation is a sequence of surgery operations, and in a real schedule no
operation starts from a freshly reset code. The `windowed-cluster` study of
`ftqc_compose` cuts the space-time schedule into overlapping windows, each a
commit region plus a buffer of at least d rounds, and prices each window with
`matching_peierls` (surface) or `cluster_cert` (qLDPC). Adaptive choices are
covered by taking the worst history for each window. The study refuses a
schedule with a qubit collision, a non-nearest-neighbour gate on the 2D grid,
a waiting wire without an idle, feed-forward used before its latency has
elapsed, or a buffer shorter than d. One construction matters: the gauge
fix-ups after a split are tracked in the classical Pauli frame instead of
being applied as gates. That keeps both sectors graphlike, which
`matching_peierls` needs.

Certified results at p = 10⁻⁴: a two-patch surgery crosses 10⁻¹⁰ at
**d = 17** (2.0 × 10⁻¹¹), and a continuous three-patch ZZ → XX sequence with
no intermediate reset crosses at **d = 19** (5.1 × 10⁻¹²), both under
depolarizing noise. Adaptive two-window surgery on HGP8, BB18, and 7-tick
`bb_parallel` BB54 is verified under Burnside orbit compression to leave the
spectator logical qubits untouched while keeping `kp_threshold_p > 10⁻⁴`
(`4.00 × 10⁻⁴` on BB54 `bb_parallel` with local MWD, yielding convex two-window
total error `3.880 × 10⁻⁴` at `w = 2`).

```sh
python3 -m unittest ftqc_compose.test_windowed_cluster
```

[Guide](ftqc_compose/GUIDE.md#windowed-spacetime-composition-windowed-cluster) ·
[Surgery interface](ftqc_gadgets/SURGERY.md)

### 6.4 Closed-box surface magic factories

`ftqc_compose.surface_magic_factory` builds non-Clifford resources for
surface codes without the heuristic formula. It certifies an explicit
corner injection of |T⟩ on the 2D grid, with idles on every untouched qubit,
then feeds it through 15-to-1 Reed–Muller distillation and an 8-to-CCZ stage,
pricing every memory and surgery window in each stage with `matching_peierls`.
It reports a lower bound p_acc on acceptance, and `algorithm-cert` charges
the retry-exhaustion tail (1 − p_acc)^K for the declared retry cap K. At p = 10⁻⁴ (depolarizing), a
`surface-ccz` factory with distances (11, 17, 21) delivers a CCZ with error at
most **3.1 × 10⁻¹³** and acceptance at least 0.9165, in 60,692 qubits and 310
ticks. Magic-state cultivation (`msc3_z_flagged`) is refused in closed-box
mode (`CULTIVATION-ESCAPE-GAP`): its distance-3 check is exact, but the escape
to a large patch has no all-order bound yet.

Strengthened surface-code competition pipelines extend this framework with
Theorem S1-C corner-postselected injection and expansion (`certify_surface_t_injection_and_growth`),
eleven compiled recycled-PPR and two-stage factories verified by exact $\mathbb{Z}[\omega]$
replay (`certify_surface_ppr_factory`, `certify_surface_two_stage_ccz_factory`),
exact binomial pooled retry banks with corridor mux/drain and spectator `surface_memory`
accounting (`retry_mode="pooled"`, `min_spectator_memory_windows`), and J3 5-rate
exact Bernoulli Peierls bounds (`matching_peierls`, `mgf_mode="bernoulli"`),
guarded by controls `C53`–`C60`.

```sh
python3 -m unittest ftqc_compose.test_surface_magic_factory
```

[Guide](ftqc_compose/GUIDE.md#closed-box-surface-magic-factory--algorithm-cert-engines)

---

## 7. Whole algorithms: space-time and error in one receipt

![Every factory, idle wire and retry lives inside the space-time box](figures/ftqc-space-time-box.png)

The `algorithm-cert` study of `ftqc_compose` (receipt schema
`ftqc_algo_cert-1`) answers the question that motivates the whole toolkit:
what physical space-time volume V = Q_peak × D_ticks suffices to run a given
algorithm with total error below a target, and can that claim be checked? It
joins

- the exact algorithmic error: zero, an exact dyadic Chebyshev value for
  Grover search, or exact values for runway and Fourier adders;
- symbolic cleanup receipts from `ftqc_uncompute`;
- a physical schedule (explicit ticks or macro boxes) on a stated
  connectivity, with idles on every live wire and bounded factory retries;
- a fault-tail engine: fault cones, extended-rectangle renormalization,
  direct Clifford audits, multi-call runway adders, or the surface-code
  engines `windowed-matching-peierls` and `windowed-cluster-cert`.

In closed-box mode every qubit used for computation, routing, ancillas and
distillation sits inside the box, and nothing is left uncosted. The study
refuses a receipt rather than emit a partial one when it finds a schedule
collision, a missing idle, a non-adjacent gate, a floating-point input, an
unverified decoder radius, a correlated factory treated as independent, a
heuristic surface formula, a buffer shorter than d, a non-local decoder in a
cluster bound, or a total error above target. The negative controls in the
tests below submit such defects and check that each is refused; the
certification study planted twelve kinds of cheat and all twelve were
refused.

```sh
python3 -m unittest ftqc_compose.test_algorithm_cert ftqc_compose.test_multi_call_runway ftqc_compose.test_surface_magic_factory
```

![Certified space-time volume across five algorithm benchmarks](figures/ftqc-algorithm-volumes.png)

*Certified space-time volume Q_peak × D_ticks (vertical axis) at p = 10⁻⁴,
for concatenated codes, 2D surface-code surgery, a static BB144 block and a
co-designed runway adder.*

With the surface engines, certified volumes below 10⁻¹⁰ total error at
p = 10⁻⁴ improve on the concatenated-code results by:

| Benchmark | Surface construction | Certified V = Q × D | Gain over concatenated |
|---|---|---|---|
| Grover, 2 qubits | d = 19 | 205,770 | 237× |
| Grover, 3 qubits | d = 21, CCZ factory (11,17,21) | 1.06 × 10⁹ | 14× |
| Grover, 3 qubits, local-stochastic | d = 25, CCZ factory (17,21,25) | 2.72 × 10⁹ | 6.4× |
| 8-bit adder | d = 21 | 2.09 × 10⁹ | 29× |
| 8-bit comparator (held out, certified with no code changes) | d = 21 | 2.43 × 10⁹ | 990× |

Two findings come with these numbers. First, closed-box CCZ factories dominate
non-Clifford workloads, taking 99.4–99.97% of `Q_peak` even when BB144 blocks +
linear-ancilla bridges shrink data+routing qubits by 7.1–46.3× (bounding total
qubit reduction to 1.00–1.19× until magic-state cultivation earns an all-order
escape bound). Second, across Clifford and memory workloads where no magic
factory is present (`Mem-12`, `Mem-64`, `Mem-144`, `B0-Grover2`), audited static
`BB144` (`t_cl = 4`, `ler_hi = 1.221 × 10⁻¹⁴` per window) cuts total `Q_peak`
by **3.77–22.63×** under depolarizing noise and **6.91–41.45×** under local-stochastic
noise (and space-time volume by up to **79.45×** on `Mem-144 LS`), while at the
circuit level `bb_parallel` + heterogeneous KP witnesses lift certified thresholds
above `10⁻⁴` (`4.00 × 10⁻⁴` on BB54, `3.00 × 10⁻⁴` on BB72, `1.50 × 10⁻⁴` on BB144)
with cluster bounds within `1.13–1.54×` of Monte Carlo benchmarks.
[Algorithm certification guide](ftqc_compose/GUIDE.md#algorithm-space-time-and-error-certification)

Closed-box qLDPC bundles can also distil magic states inside the code blocks
(`pinnacle-inblock-distill`, `oratomic-5block-ccz`, through
`certify_inblock_distillation_factory`). A third receipt version,
`ftqc_algo_cert-3`, adds the engine `windowed-percolation-cert`, which takes
its memory bounds from the companion package
([section 10](#10-non-css-and-rate-one-half-codes-ftqc_non_css)). A fourth schema version, `ftqc_algo_cert-4`, enforces
QASM3 causal DAG depth (`qasm_dag.py`), space-paid pipelining, anchored conditional
dependencies, per-sector Window Walls, unified physical-tick clock conservation (`clock_kappa`),
GF(2) transversal-CCZ verification (`transversal_ccz_verify.py`), and circuit-certified
qLDPC magic-state factories (`qldpc_magic_factories.py`).

---

### Group-LP, Lifted-Surgery, and Mitten qLDPC Pipeline

High-rate group-algebraic codes (Pinnacle GB, Lifted-Surgery Radial/2BGA, Oratomic cyclic LP,
and Mitten `1x2 x 2x1` group-lifted products) span `ftqc_codes/lp_mitten.py`, hook-free
7/12/24-layer schedules + DEM automorphism lifting in `ftqc_decoders/lp_schedules.py`,
canonical square-invertible logical bases and `LP(Rep(d), B)` ports in
`ftqc_extractors/mitten_ports.py`, O(1)-metacheck surgery cones and <=12/<=14 Mitten
interfaces in `ftqc_extractors/lifted_surgery.py`, and in-block / 5-block magic contracts in
`ftqc_compose/inblock_factory.py`.

---

## 8. End-to-end theorems and what is machine-checked

The receipts above check finite instances. The statement one ultimately
wants has the form: *under a stated assumption about the noise, and nothing
else about the noise, a given computation fails with probability at most
U(p).* Two chains support such statements for concatenated codes.

### 8.1 Probabilistic closure of a two-level program

**Setting.** A program acts on qubits encoded at two levels: an inner code
whose decoder corrects t₁ errors, and an outer code on n₂ columns whose
decoder corrects t₂. Gates act transversally. Error correction consumes
encoded ancillas made by *purification trees*: fresh blocks are checked
against one another, a block is kept only if its check accepts, and a
rejected check is repeated with fresh blocks. A *decoding event* is one run
of a decoder on one block, and a coordinate is *dirty* for it if a fault that
can reach it has occurred.

**Noise assumption.** Local-stochastic: for every finite set S of
locations, Pr[every location of S is faulty] ≤ p^|S|.

**Deterministic statements** (no probability in them; the tools check their
hypotheses on the instance):

1. *Cone theorem.* If every decoding event has at most its radius of dirty
   coordinates, every decoder returns the pattern it faces, and likewise one
   level up with columns for coordinates (`ftqc_gadgets cones`).
2. *Filter rule.* A block that leaves an accepted check is bad only in the
   ways the rule lists (`ftqc_gadgets` factory certificates).
3. *Acceptance.* A check accepts when its inputs are trivial and nothing in
   its own step that can cause rejection is faulty.
4. *Bookkeeping.* Distinct roles occupy distinct physical locations, and a
   survivor shares faults with its partner's side only through its latest
   correction.

**Theorem (probabilistic closure).** Under the noise assumption and
statements 1–4, for p small enough that every check rejects with weight
below one, the probability that an outer ancilla delivered to the program is
bad, or that some outer decoding event has more than t₂ dirty columns, is at
most an explicit rational U(p). Single inner decoding events may fail; their
failures are the dirty columns that the outer code corrects.

**Why it is true.** Call an event *covered with weight w* when it forces
every location of some member of a family of sets to be faulty, with
Σ p^|G| ≤ w. Three rules do the work: a covered event has probability at
most w; covers of events on disjoint locations multiply and covers of
alternatives add (the cluster property); and if a procedure is repeated on
fresh locations until it accepts, a delivered-output event is covered with
weight (event weight)/(1 − rejection weight), a geometric series over
attempts that replaces conditioning on acceptance (Ng and Preskill, 2009). No
independence is assumed anywhere: not of faults, ancillas or columns. The
arguments are in the docstrings of [`filters_ls.py`](ftqc_compose/filters_ls.py),
[`tails.py`](ftqc_compose/tails.py) and [`closure.py`](ftqc_compose/closure.py).

**Instance.** Two levels of the Steane code, eight inner and four outer
decoding events, four-leaf trees at both levels:

```sh
python3 -m ftqc_compose check tools/ftqc_compose/examples/closure-two-level-steane.json -o "$out/closure.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/closure-two-level-steane.json "$out/closure.json"
```

The receipt gives U = 5.121 × 10⁻¹³ at p = 10⁻⁶ (5.15 × 10⁻⁹ at 10⁻⁵,
5.12 × 10⁻¹⁷ at 10⁻⁷: fourth order, as two levels with t = 1 should give).
[Closure guide](ftqc_compose/GUIDE.md#closure-of-a-two-level-program)

<a id="what-is-machine-checked"></a>
### 8.2 What is machine-checked

Two Lean 4 developments (with Mathlib; no `sorry`, no added axiom) stand
behind section 8.1. They live in a separate repository,
[Lean-FTQC](https://github.com/QMITcode/Lean-FTQC), built with `lake build`.
The tools do not generate or rebuild them; the `closure` receipt reports
them, with repository and commit, in its `formalization` field.

- *The probabilistic theorem.* `FTQC.Main.two_level_closure` proves the
  theorem with statements 1–4 as hypotheses. Evaluated on the instance
  (`FTQC.Main.steane_bound`), its U is 5.299 × 10⁻¹³, 3.5% above the receipt,
  because it charges an inner ancilla's junk at every event whose cone holds
  it and allows a fixed number of attempts per check.
- *The deterministic half, for the instance.* `FTQC.Main.steane_circuit_bound`
  assumes none of statements 1–4. In a circuit-level pattern model (one finite
  set of locations, an adversary choosing each Pauli error, syndrome decoders
  never assumed to succeed), the cone theorem at both levels, the filter and
  acceptance rules, disjointness and the smallness condition are theorems. For
  every adversary and every noise satisfying the assumption at p = 10⁻⁶, the
  decoded output has an X-type logical error with probability at most
  **3.450 × 10⁻¹²**.

The formal proof corrected three points that readers of the receipts should
know.

- *The number.* A block delivered by a check with several attempts depends
  on the latest correction of every attempt, because the faults decide which
  attempt is delivered. The study counts one copy. With all copies the bound
  is 3.450 × 10⁻¹², 6.7 times the printed value, and the formal proof does not
  derive the smaller number.
- *The sectors.* "Every decoder returns the pattern it faces" does not mean
  "no logical error in either sector". A |0⟩ block may carry a logical Z that
  acts trivially; the Z-type statement that holds is that the output's logical
  value is such a gauge term (`FTQC.Main.steane_circuit_Z`).
- *Statement 4.* Consecutive Steane corrections have overlapping cones, so
  the real outer check does not satisfy the sharing clause as written. The
  formal theorem allows this sharing and gives the same numbers.

The formal result does not cover any other program or noise strength, the
link from patterns to quantum states, idles of waiting data or ancillas, the
acceptance circuit of an outer check, or unbounded attempts per check.

### 8.3 All-level concatenation without postselection

A second chain avoids purification trees and postselection on the Steane
code and extends to any concatenation depth and to Clifford+T programs.
Goto's flagged encoder, Knill teleportation error correction and a
three-ancilla phase gate give a zero-postselection Clifford set.
`ftqc_gadgets` checks its single-fault channel coherence, including
off-diagonal Pauli terms, and enumerates the exact two-location
extended-rectangle malignant-pair counts:

```sh
python3 -m ftqc_gadgets analyze prep:steane,zero,goto,idles --sector --coherent prep:1:1 -o "$out/prep0.json"
python3 -m ftqc_gadgets analyze exrec:steane,cnot --sector --malignant-pairs 1 -o "$out/exrec_cnot.json"
python3 -m ftqc_gadgets verify "$out/exrec_cnot.json" --full
python3 -m ftqc_compose check tools/ftqc_compose/examples/renormalize-steane-knill.json -o "$out/renorm.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/renormalize-steane-knill.json "$out/renorm.json"
```

The `renormalize` study feeds these pair matrices, recursive 15-to-1
distillation and an `ftqc_uncompute` cleanup receipt into a nine-role
quadratic map. It proves strict contraction under local-stochastic noise for
every p below 575922301/10¹⁴ (5.759 × 10⁻⁶; 6.818 × 10⁻⁶ under depolarizing
noise), and compiles a three-qubit reversible AND at p = 10⁻⁶ to level k = 4
with output variation at most 2.86 × 10⁻¹⁵. Three general steps are proved in
Lean (`FTQC/ExRec` of Lean-FTQC): truncated extended rectangles are pairwise
disjoint on any DAG, so local-stochastic noise bounds their joint failure by
a product (`FTQC.ExRec.bad_set_bound`), and a monotone map that scales
quadratically along a vector it does not increase contracts doubly
exponentially (`FTQC.ExRec.doubly_exponential_contraction`). The step
between them, that a failing extended rectangle contains a malignant fault
set (Aliferis, Gottesman and Preskill; He, Nguyen and Pattison), is quoted.
[Gadget guide](ftqc_gadgets/GUIDE.md#unconditional-coherent-channels-and-extended-rectangle-malignant-pairs) ·
[Composition guide](ftqc_compose/GUIDE.md#discharged-level-reduction-and-multivariate-renormalization)

### 8.4 The exact companion

For independent Pauli faults and a decoder that decodes each group of nearby
fired checks on its own, the logical flip probability is (1 − λ)/2 with

    | log λ + 2 S_m |  ≤  2 M θ^min(m+1, t+2) ,

where S_m sums x^|C| over failing connected fault sets of size at most m,
x = p/(1 − p), M is the number of fault mechanisms and θ < 1 measures how far
p is inside the radius of convergence. The leading term is exact and the
bound is two-sided (`enclose_linked_cluster`,
[guide](ftqc_decoders/GUIDE.md#linked-cluster-enclosure)).

---

## 9. What the tools do not do

Before quoting a result, keep these gaps in mind.

- **Certified is not proved.** Receipts are checked by a Python verifier.
  The only Lean theorems a tool produces directly are the code-distance
  proofs of `ftqc_codes` (leg C). The Lean results of section 8 were written
  by hand for one instance and general lemmas; they are reported, not
  rebuilt. The Peierls, cluster and algorithm receipts have no Lean
  counterpart yet.
- **Decoding and classical control are ideal.** Decoders run instantly and
  without error, feed-forward and record storage are ideal, and the windowed
  surgery engine models only a stated latency. Leakage, loss, crosstalk,
  drift and every-tick coherent rotations are not modelled. Coherent errors
  supported on a local-stochastic fault set are covered by the `--coherent`
  gadget check in the `renormalize` chain.
- **Noise laws are declared.** Independence and the local-stochastic
  condition are user hypotheses; a finite law is checked against the
  condition on up to 16 sites. The `closure`, `syndrome-envelope`,
  local-stochastic `renormalize` and LS Peierls studies avoid independence.
- **Low order at a single level.** Circuit and gadget properties hold for
  every set of at most j faults, with j usually 1–3. Beyond that, bounds come
  from union bounds (often loose: about 1.2 × 10⁻⁴ for the decoded ZZ surgery
  at p = 10⁻⁵), from structure (concatenation, locality), or from the Peierls
  engines of section 6.
- **Peierls bounds have their own limits.** `matching_peierls` needs
  graphlike fault modes and equal-weight matching; under local-stochastic
  noise it needs a long walk length to avoid a plateau. `cluster_cert` needs
  a provably local decoder, and its scalar tail certifies no circuit-level
  qLDPC memory at p = 10⁻⁴. Rigorous thresholds lie far below device rates.
- **Non-Clifford steps are special cases.** Logical T is checked as a channel
  identity, priced recursively in `renormalize`, or built by the closed-box
  surface factories. Standalone factories in `ftqc_magic` assume independent
  input errors and ideal Clifford checks, and its pipeline composer uses the
  heuristic 0.1(100p)^((d+1)/2), which closed-box `algorithm-cert` refuses.
  Cultivation has no all-order bound.
- **Decoders are certified only at small radius.** Radius certificates check
  every pattern up to the radius; trapping-set search is not exhaustive. The
  older connected-cluster study takes the cluster radius as an input named
  `verified_component_radius` that nothing verifies; use `cluster_cert`.
- **Published theorems are dependencies.** Extractor receipts check the
  finite hypotheses of results such as Proposition 3.9 of Cowtan, He,
  Williamson and Yoder, and then apply them.
- **Hardware is an input.** Couplers, placements, durations and latency are
  supplied, not calibrated.
- **Codes.** In the eight core packages, distance proofs are for binary CSS
  codes, and signed stabilizer codes enter only through action receipts and
  surgery instruments. Non-CSS distances and bounds are in the companion
  package of section 10, with its own conditions. Subsystem and qudit codes
  are out of scope.
- **Sampling is a different kind of evidence.** The tools can drive Stim,
  sinter and external decoders, but sampled histograms are labelled
  empirical and are never bounds.
- **Provenance.** The code was written by Claude under the author's
  direction and is tested against brute force, dense simulation, planted
  defects and, where installed, Stim and CaDiCaL.

---

## 10. Non-CSS and rate-one-half codes: `ftqc_non_css`

The eight core packages are built around CSS codes. Non-CSS stabilizer codes
are a far larger family and much less explored, and the codes of highest
rate push the core bounds past their limit. `ftqc_non_css` covers that
ground as a separate, loosely coupled package: it edits none of the eight,
borrows only the LRAT checker of `ftqc_codes` and the receipt provenance of
`ftqc`, and connects to the rest at two points.

### Why a separate tool

Two things stop the core tools.

1. **The CSS split.** The core tools treat a Pauli error as an X part and a Z
   part. A Y fault then counts twice, or as two independent events, and a
   code whose checks mix X and Z (for example one made by folding a CSS code
   onto half as many qubits) cannot be written that way at all.
2. **The complete-graph ceiling.** A code of rate near one half with checks
   of weight 12–16 and girth six reaches nearly every qubit within three
   steps on its interaction graph. Any local decoder that needs range two or
   more then has a complete interaction graph, the Kotecký–Preiss condition
   requires p below about 1/(e n), and `cluster_cert` certifies nothing at
   n ≥ 1000 (end of section 6.2).

### How it works

The package uses one fault per location from an exclusive set (X, Y or Z on
a qubit; one of 15 two-qubit Paulis on a gate), so a Y fault counts once,
and a two-stage decoder whose failure can be bounded.

- **Stage I** removes, inside a fixed radius, every connected cluster of at
  most t_core faults. That it never leaves such a cluster behind is a
  finite statement, checked by an LRAT refutation.
- **Stage II** handles what remains. A surviving failure now needs a
  connected cluster of at least t_core + 1 faults in a graph of bounded
  range, so the Kotecký–Preiss sum, evaluated on the orbit quotient of that
  graph, converges below a threshold that depends on the check degrees and
  t_core but not on n. The bound falls roughly as n (p/p_th)^(t_core+1).

Distances are proved as Pauli weights over the full stabilizer group, by
CaDiCaL LRAT proofs or by `SBNB1` branch-and-bound proofs sharded over
symmetry orbits, and replayed in pure Python. Extraction circuits include
Knill (teleportation) error correction for any code, Steane error
correction for CSS codes, flagged check measurement, and a verified,
priced preparation and readout for non-CSS blocks, which have no product
state to start from.

```sh
python3 -m ftqc_non_css list-codes
python3 -m ftqc_non_css prove-distance --code halved_pp52 --d-lb 7 --method bnb --out "$out/pp52.dist.json"
python3 -m ftqc_non_css certify --code halved_pp52 --d-lb 7 --t-core 2 --p 1/10000 --distance-receipt "$out/pp52.dist.json" --out "$out/pp52.json"
python3 -m ftqc verify "$out/pp52.json" --dep-dir "$out" --mode sound
```

For the non-CSS [[52,15]] code at p = 10⁻⁴ this proves `d >= 7` into a
standalone `ftqc_non_css-distance-1` receipt and binds it into a
`ftqc_non_css-percolation-2`, `ftqc_non_css-cluster-1` (`windowed-symplectic-cluster-cert`) receipt (`9.23 × 10⁻⁷` per window at `t_core = 2`,
and `1.29 × 10⁻⁸` at `t_core = 3`). `ftqc verify` replays both the KP witness
and the cited distance proof(s); unbound `--trust-d-lb` (`-1`) receipts are
flagged `CONDITIONAL: d_lb unproved` and refused under `--mode sound`.
See the [`ftqc_non_css` guide](ftqc_non_css/GUIDE.md#invoke) for CSS
`X`/`Z` sector binding and CaDiCaL LRAT options.

### How it connects to the core

- `python3 -m ftqc verify` and the registry replay its schemas
  (`ftqc_non_css-distance-1`, `-trapping-1`, `-percolation-1`,
  `-percolation-2`); bound `-2` receipts verify cited distance receipts
  standalone via `--dep-dir` and inside the registry without exemption,
  while legacy `-1` registry entries of kind `percolation_cert` require a
  registered distance proof when d > 3 or n > 150.
- `ftqc_compose`'s `algorithm-cert` accepts registered percolation bounds
  through the engine `windowed-percolation-cert` (receipt `ftqc_algo_cert-3`),
  which also prices verified non-CSS preparation and ancilla retries and
  counts Knill and Steane ancilla blocks in the qubit total. Controls C31–C36
  in `ftqc_compose/test_competition_exploits.py` check that forged
  automorphisms, unproved distances, forged witnesses, free preparation and
  uncosted retries are refused.

### What it has shown

From the research campaign that built the package (December 2026):

- 84 distance proofs over 23 codes up to n = 4608: for example d ≥ 10 for the
  non-CSS Halved-PP1038 [[1038,521]], d ≥ 12 for APM1152 [[1152,580]], and
  d = 12 exactly for Halved-PP2082.
- The bound falls by a factor of 14.5 (APM1152, Steane EC) to 16.1
  (Halved-PP1038, Knill EC) per order of contraction at p = 5 × 10⁻⁶, an
  effective threshold of about 7–8 × 10⁻⁵ at n ≈ 1000, where the cluster
  bound has none.
- 48 arithmetic entries built on PP576, APM1152 and the non-CSS Halved-PP186
  [[186,65]] were certified at p = 5 × 10⁻⁶ and ε < 10⁻⁶; five entries built
  to exceed the budget were refused. Against the best earlier entries (BB72
  and GB62 with fully priced two-round extraction) they win 10 of 16 adder
  and multiplier benchmarks by 1.54–3.81× and lose six.

An audit of those scores in the companion monograph on rate and certified
threshold qualifies them. A factor 2.58 in every ratio comes from the 5-tick
Knill or Steane cycle, whose verified ancilla supply is a contract priced
as a retry tail rather than scheduled in the box. Priced the same way, the
earlier entries still lose eight benchmarks, by 1.33–2.15×, and win the
64-bit adders by 10–15%.

### Conditions to read before quoting a bound

- **Strict competition judging enforces Stage-I completeness (LRAT or Theorem D2).**
  Entries under `windowed-percolation-cert` require either a verified Stage-I
  LRAT trapping proof or a Theorem D2 `stage1_d2_cert` (`r_ball >= t_core`,
  unbounded-footprint `local_mwd_stage1_solve`, zero-spill commit) and are
  otherwise refused (`UNVERIFIED-STAGE1-COMPLETENESS`). Opt-in
  `schedule_mode="parallel_e3"` with `retry_granularity="per_cat"` provides
  verified concurrent cut-set ancilla factories (Theorem E3).
- **On `--trust-d-lb` (`-1`) receipts only, the distance is an unproved
  hypothesis** (`CONDITIONAL: d_lb unproved` in `claim` mode, refused in
  `sound` mode); default `certify` emits `ftqc_non_css-percolation-2`
  and demands verified distance receipts.
- **Circuit noise rates are pinned by the problem schema**: `ftqc_problem-3`
  supplies explicit `(p_2q, p_1q, p_idle, p_prep, p_meas)` rates and
  `ftqc_problem-2` pins uniform `p` across all five location types (refusing
  lower `p/10` rates with `NOISE-RATE-MISMATCH`); `steane_ec` uses a
  dedicated 4-tick CSS circuit (`steane_ec_<code>_dem`).
- **Scheduled ancilla factories are required for non-exhibition EC**:
  `ancilla_factory.py` compiles Shor-cat Steane/Knill preparation factories
  into `Q_peak`, `D_ticks`, residual output error, and retry tails
  (`UNCOSTED-ANCILLA-SUPPLY` if omitted).
- **Provenance and decoder**: `--strict-clean` in `ftqc_judge.py` and
  `audit_registry_provenance` refuse dirty or unpinned `bootloops` commits
  (`DIRTY-PROVENANCE`) on percolation receipts; at small n, the two-stage
  decoder bound stays 10⁴–10⁵ looser than `cluster_cert`.

[`ftqc_non_css` guide](ftqc_non_css/GUIDE.md)

---

## 11. Ultra-High-Rate Non-Clifford Gadgets (`ftqc_uhr_gadgets`)

`ftqc_uhr_gadgets` certifies three zero-float non-Clifford gadget tracks for ultra-high-rate qLDPC blocks under `ftqc_algo_cert-4`:

- **Two-block diagonal automorphisms, interleaved schedules, and convolved Stage-0 seeds** (`two_block_automorphism_perms`, `group_lp_uhr_fast`, `uhr_convolved_injection`): generalizes two-block CNOT automorphism lifting to CPM-PP (`PP104`), non-abelian 2BGA (`na2bga_60`), and APM-CRT codes, compresses CPM-PP syndrome schedules while enforcing Heisenberg pullback and single-tick disjointness, and enforces Definition 2 faithfulness plus cyclic unit invertibility $\gcd(g_i, x^P - 1) = 1$ on Stage-0 convolution ports.
- **Generalized outer RS + sound Bayes two-tier RS-CCZ factories** (`concat-rs-uhr`, `uhr-two-tier-rs-ccz`, `build_parallel_grs_uhr_code`, `uhr_rs_stoch_step_exact`): extends two-tier RS-CCZ distillation beyond BB72 to any inner block dimension with $6 \mid k_{\mathrm{in}}$, applies sound joint-acceptance Bayes conditioning across parallel symbols, requires live verified Tier-1 seeds at $p > 0$, and prices explicit `unpack_to_inner_uhr` transfer vs `direct_outer_rs` execution.
- **Moore/Higman girth-8 bounds and depth-1 asymmetric transversal-CCZ CSS factories** (`verify_moore_girth8_bound`, `uhr-native-ccz`, `load_gprw_64_6_4_css`): refutes sharp $(3,8)$ girth-8 at $n=120$ ($n \ge 121$; cyclic CPM-PP $P \ge 16, n \ge 128$) and certifies high-rate asymmetric depth-1 transversal-CCZ CSS factories with disjoint active partitions and $t_{\mathrm{cl}} \ge 1$ in both sectors.

[`ftqc_uhr_gadgets` guide](ftqc_uhr_gadgets/GUIDE.md)

---

## Run all FTQC batteries

```sh
export PYTHONPATH="$PWD/tools"
python3 run_selftests.py ftqc ftqc_aft ftqc_codes ftqc_faults ftqc_extractors ftqc_decoders ftqc_gadgets ftqc_compose ftqc_uncompute ftqc_magic ftqc_non_css ftqc_uhr_gadgets ftqc_lang ftqc_borrowed_id
```

There is one battery per tool; the `ftqc_faults` entry runs both engines and
the cross-engine checks. Batteries that need CaDiCaL, Stim or Lean-QEC skip
those legs with a named line.

Measured on an Apple M2 with Python 3.15, without CaDiCaL or Stim, on
30 November 2026 (`ftqc_non_css` on 6 December 2026):

| Battery | Result | Time |
|---|---|---|
| `ftqc_codes` | pass (SAT and Lean legs skipped) | 11 s |
| `ftqc_faults` | pass (SAT and Stim legs skipped) | 6 s |
| `ftqc_extractors` | pass | 44 s |
| `ftqc_decoders` | pass | 10 s |
| `ftqc_gadgets` | pass | 36 s |
| `ftqc_compose` | pass | 83 s |
| `ftqc_uncompute` | pass | 4 s |
| `ftqc_magic` | pass | 5 s |
| `ftqc_borrowed_id` | pass (CaDiCaL leg skipped when absent) | 8 s |
| `ftqc_non_css` | pass (CaDiCaL and C++ legs skipped) | 1 s |

Three batteries exceed the toolkit's 20 s standard.

### Optional discovery and comparisons

Native verification uses only the standard library. Optional producers run
in separate environments with `PYTHONPATH` unset, so that the BootLoops
`galois` package does not shadow the PyPI one:

```sh
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_codes/producers/discover_actions.py qldpc steane "$out/qldpc" --gates H
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_codes/producers/discover_actions.py autqec "$ex/five_qubit.stabilizer.json" "$out/autqec"
env -u PYTHONPATH "$QEC_PYTHON" tools/ftqc_experimental/compose/compare_autdec.py
env -u PYTHONPATH "$BICYCLE_PYTHON" tools/ftqc_experimental/compose/compare_bicycle_compiler.py --table "$out/table_gross.dat"
```

These compare action discovery with [qLDPC](https://github.com/qLDPCOrg/qLDPC)
and [AutQEC](https://github.com/hsayginel/autqec/tree/db614a9bfc91f384d324a647557aa9213c6cdc3b),
decoding with [AutDEC](https://github.com/hsayginel/autdec/tree/00746ced028ebc6edca1b4e56ee6db3d9039d553),
and gross-code compilation with the
[Bicycle Architecture Compiler](https://github.com/qiskit-community/bicycle-architecture-compiler).
They give finite counts for the stated implementations, and none is part of
the default batteries.

CREDIT: each package's `GUIDE.md` names the papers and programs it follows,
and bracketed keys resolve in [`REFERENCES.md`](../REFERENCES.md). Treating
fault tolerance as properties over fault counts follows Aliferis, Gottesman
and Preskill and Chen et al.; fault equivalence follows Rodatz, Poór and
Kissinger; typed composition follows He, Nguyen and Pattison; the surface
and qLDPC bounds are Peierls arguments in the line of Dennis, Kitaev, Landahl
and Preskill; the percolation bounds of `ftqc_non_css` use the cluster
expansion of Kotecký and Preiss. The slide figures come from the executive overview of the
FTQC certification study, and the surface-code figures from its monograph on
surface-code and qLDPC certification.

## License

MIT License. Copyright (c) 2026 Anthropic, PBC. Created by Matthew D. Schwartz;
code written by Claude (Anthropic) under his supervision. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root.


## 12. qLDPC and sparse L-PPM magic-state factories: `ftqc_qldpc_msd`

See [`ftqc_qldpc_msd/GUIDE.md`](ftqc_qldpc_msd/GUIDE.md) for 3D abelian group-algebra cup-product search, binary/`GF(8)` `CCZ -> TOF` parity-projection compilation, arbitrary-rank sparse L-PPM scheduling, and Schur-square cultivation boundary checks.

## 13. Certified UHR competition price cards: `ftqc_uhr_cards`

See [`ftqc_uhr_cards/GUIDE.md`](ftqc_uhr_cards/GUIDE.md) for 3-zone ticked Clifford IR, 3-stage surgery boundary certification (`Claim C1`), Tanner-chord surface-UHR hybrid bridges (`Claim C2`), Claim-C3 sliding-window Relay-BP+OSD decoding, Rule 7.6 fault-witness auditing, and zero-float competition price cards (`P0`–`P8`).

## Circuit distance at scale (`ftqc_distance`)

For competition-scale Stim circuits (10^4 to 10^5 detectors, hyperedge faults, distances 10 to 33), use [`tools/ftqc_distance/`](ftqc_distance/GUIDE.md). It exports the referee's exact merged DEM (with `n_det > 512` vs `<= 512` column-order parity and Stim symptom-set cross-check), checks CSS sector lifting independently before splitting, runs external exact engines (`tropidist`, `qedist_exact`, `sat_lrat`, `highs`, host-gated `gurobi`) and heuristic upper-bound searches (`stim`, `bposd`, `isd`, `sqetch`), replays every witness through two lineages, and splits `qedist` cutoffs into idempotent triangular root shards for `remote-cluster` execution with strict zero-float `ftqc_distance-cert-1` receipts.
