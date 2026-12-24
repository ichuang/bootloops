# ftqc_compose

## What it does

`ftqc_compose` joins operations that other tools have certified and works out what follows for the whole. It checks that
each output meets the next input's requirements, and it bounds the failure probability under a stated noise law.

Every study is one JSON file with a `kind`. The `check` command runs it and writes a receipt. The `verify` command
recomputes the receipt from the same input. The main groups of studies are:

- joins of certified operations, and reduction from one level of encoding to the next;
- tail bounds, purification trees, schedule cost, and magic states carried into a logical T gate;
- lattice surgery in decoding windows (`windowed-cluster`), and the qubits, ticks and total error of a whole
  algorithm (`algorithm-cert`);
- case studies of particular constructions, mostly 512-bit adders.

## When to use it

Use it when two or more certified operations run together and you need one statement about the result, or when an
algorithm needs a single checkable claim of space, time and error.

Use a neighbour instead in these cases:

- Distance or parameters of a code: `ftqc_codes`, or `ftqc_distance` for a harder distance.
- Faults inside one circuit: `ftqc_faults`.
- The error bound of one decoding problem: `ftqc_decoders`.
- One gadget or one surgery instrument: `ftqc_gadgets`. The ancilla system for a logical measurement: `ftqc_extractors`.
- A distillation protocol on its own: `ftqc_magic`.
- Transversal gates with few syndrome rounds: `ftqc_aft`.
- An algorithm that is easier to write as a program than as JSON: `ftqc_lang`, which produces input for this package.
- A price for the card competition rather than a certified bound: `ftqc_cards`.

## What the output means

A receipt has schema `ftqc_compose-2`. Its `result` holds a `status`, exact rational numbers, and the premises that the
result depends on.

| Status | Meaning |
|---|---|
| `proved` | holds within the scope that the receipt states |
| `conditional` | holds if the listed premises hold, for example a noise law or a quoted theorem |
| `computed` | a number was computed, with no pass or fail claim |
| `counterexample` | a concrete failure was found; the receipt contains it |
| `no bound` | the method gives no useful bound for this input |
| `certified`, `conditional-certified` | `algorithm-cert` only: the algorithm meets its target, outright or under premises |
| `unreached_within_max_levels` | `renormalize` only: the target was not reached within the allowed levels |

In `algorithm-cert`, `Q_peak` is in physical qubits, `D_ticks` in ticks and `V_QxD` in qubit-ticks. Error bounds are
upper bounds and many are loose. Do not read them as estimates.

`check` exits 0 on success and 1 on a counterexample, with the receipt still written. A refusal exits 2, writes no
receipt and prints `ftqc_compose: reason` on stderr. For example, an unknown `kind` gives `unknown study kind`.

## Before you believe it

Run a case with a known answer and its negative control. The first study joins two logical Z measurements on one
eight-qubit memory and must be `proved`. The second has a harmful order of gates and must be a `counterexample`:

```sh
export PYTHONPATH=tools
out=$(mktemp -d)
echo '{"kind":"hgp-repeat","variant":"edge-extractor"}' > "$out/good.json"
python3 -m ftqc_compose check "$out/good.json" -o "$out/good.receipt.json"
python3 -m ftqc verify "$out/good.receipt.json" --spec "$out/good.json"
echo '{"kind":"hgp-repeat","variant":"edge-hook"}' > "$out/bad.json"
python3 -m ftqc_compose check "$out/bad.json" -o "$out/bad.receipt.json"; echo "exit $?"
```

The verdict must be `EXACT`, and the last line must be `exit 1`. `verify` reruns the same code, so it shows that a
receipt matches its input. It is not a second derivation.

The tests of a study plant defects that must be refused. These two sets take a few seconds:

```sh
PYTHONPATH=tools python3 -m unittest ftqc_compose.test_algorithm_cert ftqc_compose.test_windowed_cluster
```

The full battery is described under GATES below. Before you rely on a result, read its premises in the receipt.

## Usage

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

KIND: package (Python 3.10+, standard library; imports the sibling FTQC
packages, whose receipts it re-verifies). Support families, contracts and
renormalization: `supports.py`, `contracts.py`, `hgp.py`, `level.py`,
`stochastic.py`, `renorm.py`.
Schedules and algorithm envelopes: `tails.py` (cone bounds), `filters.py` and
`filter_models.py` (purification trees), `volumes.py`, `algorithm_cert.py`,
`magic_factories_physical.py`, `multi_call_runway.py`. Surface and qLDPC
surgery to all orders: `windowed_cluster.py`, `surface_magic_factory.py`.
Distillation and logical T: `distill.py`,
`logical_t.py`, `magic_*.py`, `addressable_magic.py`. Measurement residuals
and channels: `gross_residual.py`, `surgery.py`, `injection_batch.py`.
In-situ factory: `insitu.py`, `bicycle_*.py`, `pivot.py`. Staged gates:
`staged.py`. Arithmetic case studies: `runway_adder.py`,
`polynomial_adder.py`, `crt_adder.py`, `carry_*.py`, `packed_*.py`,
`protected_*.py`, `cuccaro_*.py`, `active_*.py` and their audits, each with a
page indexed in the [README](README.md#arithmetic-case-studies). Optional
comparisons: `compare_autdec.py`, `compare_bicycle_compiler.py`. Tests
`test_*.py`, `examples/`. Battery class: selftest.

### Topic pages

Each page states one result, its scope and its receipt. The [README](README.md#arithmetic-case-studies) has a sentence on most of them.

**Comparisons and whole adders**: [512-bit comparison](../ftqc_experimental/compose/CUCCARO_COMPARISON.md), [runway adder](RUNWAY_ADDER.md),
[polynomial adder](../ftqc_experimental/compose/POLYNOMIAL_ADDER.md), [CRT adder](../ftqc_experimental/compose/CRT_ADDER.md), [lower bounds for a Cuccaro ripple](../ftqc_experimental/compose/CUCCARO_SCREEN.md),
[measured-share adder](../ftqc_experimental/compose/MEASURED_SHARE_ADDER.md), [measured evaluation](../ftqc_experimental/compose/CUCCARO_MEASURED_EVAL.md),
[share memory](../ftqc_experimental/compose/CUCCARO_SHARE_MEMORY.md), [share recovery](../ftqc_experimental/compose/SHARE_CHANNEL_AUDIT.md), [top-slice additions](../ftqc_experimental/compose/CUCCARO_TOP_SLICE.md),
[cyclic four-bit words](../ftqc_experimental/compose/four_root_cyclic.md), [four-bit cell](../ftqc_experimental/compose/CUCCARO_FOUR_ROOT.md).

**Protected carries**: [two stages](../ftqc_experimental/compose/CARRY_HANDOFF.md), [Bell relay](../ftqc_experimental/compose/CARRY_RELAY.md), [rail-window shift](../ftqc_experimental/compose/RAIL_WINDOW_SHIFT.md),
[re-entry of the outgoing carry](../ftqc_experimental/compose/GRADED_CARRY_REENTRY.md).

**Packed BCH memory**: [fetch](../ftqc_experimental/compose/PACKED_FETCH.md), [writeback](../ftqc_experimental/compose/PACKED_WRITEBACK.md), [four-carry window](../ftqc_experimental/compose/PACKED_FOUR_WINDOW.md).

**Surface-patch Toffolis and the Cuccaro ripple**: [Toffoli on three registers](../ftqc_experimental/compose/surface_universal.md),
[protected pair](../ftqc_experimental/compose/PROTECTED_PAIR.md), [check of the pair](../ftqc_experimental/compose/active_cut_pair_audit.md), [top of the ripple](../ftqc_experimental/compose/PROTECTED_PAIR_TURN.md),
[reverse sum](../ftqc_experimental/compose/PROTECTED_PAIR_SUBSYSTEM.md), [reverse Toffoli](../ftqc_experimental/compose/PROTECTED_REVERSE.md), [state after the reverse](../ftqc_experimental/compose/REVERSE_SHARED_AUDIT.md),
[three forward carries](../ftqc_experimental/compose/PROTECTED_FORWARD_THREE.md), [control tail](../ftqc_experimental/compose/CUCCARO_CONTROL_TAIL.md),
[Hadamard consumers](../ftqc_experimental/compose/CUCCARO_CLIFFORD_JOIN.md), [first gauge step](../ftqc_experimental/compose/CUCCARO_GAUGE.md), [role bounds](../ftqc_experimental/compose/CUCCARO_ROLE_BOUNDS.md),
[complete role conversion](../ftqc_experimental/compose/CUCCARO_SIX_PIVOTS.md), [active checks on two gates](../ftqc_experimental/compose/ACTIVE_SIX.md), [on three gates](../ftqc_experimental/compose/ACTIVE_SIX_THREE.md),
[width bound](../ftqc_experimental/compose/ACTIVE_SIX_WIDTH.md), [logical at the carry cut](../ftqc_experimental/compose/active_cut.md), [cat-state gauge checks](../ftqc_experimental/compose/active_cut_cat.md).

**Memory and the midpoint**: [patch register bank](../ftqc_experimental/compose/CUCCARO_MEMORY.md), [midpoint phase test](../ftqc_experimental/compose/CUCCARO_MIDPOINT.md),
[one circuit for every public addend](../ftqc_experimental/compose/CUCCARO_PUBLIC_FRAME.md), [passive input bound](../ftqc_experimental/compose/cuccaro_uniform_passive.md),
[active storage](../ftqc_experimental/compose/cuccaro_uniform_storage.md).

**Carry circuits on Golay blocks and ordinary patches**: [Golay carry repair](../ftqc_experimental/compose/GOLAY_CARRY_REPAIR.md),
[clocked Golay correction](../ftqc_experimental/compose/GOLAY_CLOCKED.md), [grid carry repair](../ftqc_experimental/compose/GRID_CARRY_REPAIR.md),
[standard grid decoding](../ftqc_experimental/compose/STANDARD_DECODE_GRID.md).

### PURPOSE

Join operations whose receipts come from the other tools and compute what
follows for the whole: whether each output meets the next input's
requirements, and what failure probability follows under a stated noise law.
Every study is one JSON input to `check`, which writes a receipt that `verify`
replays. The framework is the composable fault tolerance of He, Nguyen and
Pattison (bad-support families, typed contracts, level reduction,
local-stochastic noise), extended by studies for fault-cone tail bounds,
purification-tree contracts, schedule volumes, distillation into a logical T,
residuals of logical measurements, magic-state consumers and staged gates.
For surface and qLDPC codes, where counting faults over a whole block fails,
`windowed-cluster` prices lattice surgery window by window with the Peierls
engines of `ftqc_decoders`, and `algorithm-cert` joins a physical schedule,
its factories and a fault-tail bound into one certificate of space-time
volume and total error for an algorithm.

### SCOPE

Results are exact rational computations on finite objects. Their meaning
depends on premises that the receipt lists: noise laws (independence or the
local-stochastic subset condition, declared by the user and checked only for
an explicit finite law on at most 16 sites), quoted theorems (Theorem 4.11 and
Proposition 4.9 of He, Nguyen and Pattison, the cone theorem and the filter
rule of `ftqc_gadgets`), supplied contracts, clean encoded inputs and ideal
classical processing. A result that rests on a premise is labelled
`conditional`. The surface-code studies also inherit the scope of the
`ftqc_decoders` engines they call: `matching_peierls` holds for equal-weight
minimum-weight matching on graphlike fault modes, and `cluster_cert` for a
decoder it accepts as local; decoding itself is instantaneous and ideal, with
only a stated reaction latency.

### USE-WHEN

- Two or more certified operations are used in sequence or in parallel and
  their interfaces (wires, codes, logical bases, decoders, frames) must match.
- A fault-count receipt needs a probability: union bounds over bad supports,
  tail bounds over the fault cones of a schedule, a factory bound carried into
  a logical T.
- A schedule needs a cost in expected physical locations.
- A sequence of lattice-surgery operations on surface or qLDPC codes needs a
  bound that does not assume an ideal reset between operations
  (`windowed-cluster`).
- An algorithm needs one checkable claim of physical qubits, ticks and total
  error against a target (`algorithm-cert`).

### NOT-FOR

- Discharging the quoted theorems or the noise hypotheses: they remain
  premises.
- Tight logical error rates. Most bounds are union bounds; see FOOTGUNS.
- Simulation or sampling, except where a study says so.

### INVOKE

From the repository root with `export PYTHONPATH="$PWD/tools"`:

    python3 -m ftqc_compose check STUDY.json -o RECEIPT.json
    python3 -m ftqc_compose verify STUDY.json RECEIPT.json

`check` exits 0 for a proof, 1 for a checked counterexample (the receipt is
still written) and 2 for invalid input, a failed join, a refused resource or
a refusal by `algorithm-cert` or `windowed-cluster` (no receipt is written).
`verify` exits 0 when the receipt replays faithfully and 2 otherwise.

### INPUTS

The `kind` field selects the study. Most have a section below; the case-study
kinds are described on the pages indexed in the [README](README.md).

| Kind | What it computes |
|---|---|
| `family` | minimal bad supports of a union, product or substitution of families, checked against a Boolean interpreter on up to 16 sites |
| `contract`, `hgp-repeat` | typed sequential and parallel joins under the accepted-diagonal-Pauli scope; the one-edge HGP measurement pair |
| `level` | level reduction of a DAG of gadgets (Theorem 4.11), with `verified-gadget` discharge, classical output checks or `distill15` |
| `renormalize` | all-level extended-rectangle contraction, rational threshold lower bounds and compiled Clifford+T+HMR workload bounds |
| `local-stochastic` | the probability bound of a checked support cover at an exact rate |
| `syndrome-envelope` | all-order probability bound for a set of XOR syndromes under local-stochastic support noise |
| `cone-bound`, `filter-contract`, `volume` | tail bounds over fault cones, purification-tree contracts, expected physical locations of a schedule |
| `closure` | a two-level bound from the noise condition alone, with no declared contract |
| `regions` | leading power of ε and dominant fault counts when kinds of locations fail at rates c·ε^w |
| `distilled-logical-t`, `magic-logical-t`, `addressable-magic-t` | a factory bound carried through an encoder or transfer into a logical T |
| `magic-batch`, `magic-interleaved` | joint error laws of correlated factory outputs at their consumers |
| `gross-residual`, `block-reading-residual` | residual data and frame errors after a gross-code measurement or a two-block reading |
| `decoded-surgery`, `surgery-channel` | decoded or exact output law of an installed surgery instrument |
| `injection-batch` | joint accepted error law of simultaneous Y sources at ideal S consumers (needs Stim) |
| `insitu-rm15`, `insitu-retries`, `bb144-rm15`, `bb144-rm15-price` | the in-situ BB144 factory: source assignment, retries, installation and pricing |
| `installed-action`, `rm15-action` | a signed code action on couplers; RM15 axes in a verified frame |
| `staged-program` | joined stages of the switched T or pieceable CCZ under a pair-noise premise |
| `windowed-cluster` | lattice surgery cut into commit-plus-buffer windows, priced by `matching_peierls` (surface) or `cluster_cert` (qLDPC) |
| `algorithm-cert` | physical qubits, ticks and total error of an algorithm against a target, in closed-box mode by default |
| `runway-adder`, `multi-call-runway-adder`, `polynomial-adder`, `crt-adder` | whole 512-bit adders of a public addend (case studies) |
| [Ordinary patch carry grid](../ftqc_experimental/compose/GRID_CARRY_REPAIR.md) | compile encoded CQ/QQ arithmetic and diagnose excessive uncorrected storage in the emitted nearest-neighbor tape |
| `carry-handoff`, `carry-relay`, `carry-comparison`, `rail-window-shift`, `packed-fetch`, `packed-writeback` | protected carries and packed BCH memory (case studies) |
| `graded-teleport`, `carry-rails`, `clifford-order`, `fourier-add`, `carry-workload` | studies of `ftqc_gadgets` and `ftqc_uncompute` that this command also dispatches |

Inputs are trusted JSON; do not run files from sources you do not trust.

### OUTPUTS

A receipt (schema `ftqc_compose-2`, backward-compatible with `ftqc_compose-1`)
with the input digest, deterministic `bootloops` provenance (`version`,
`git_commit`, `git_branch`, `git_dirty`, `package_source_sha256`,
`dependency_source_sha256`, `python_version`), separated normative `claim` /
`claim_sha256`, and `result` with `status` (`proved`, `conditional`, `computed`,
`counterexample`, `no bound`; also `certified` or `conditional-certified` for
`algorithm-cert`, and `unreached_within_max_levels` for `renormalize`), exact
rationals (with outward-rounded decimals where useful), and the list of
premises and ideal boundaries the result depends on. `ftqc_compose verify`
supports tiered verification (`EXACT`, `CLAIM-EQUIVALENT`, `SOUND-STRONGER`,
`REFUSED`) via [`ftqc`](../ftqc/GUIDE.md) and `--dep-dir` content-addressed
resolution (`phaseN_id`, `phaseN_sha256`).

### GATES

`python3 -m unittest discover -s tools/ftqc_compose -t tools` (the registered battery, with
`tools` on the Python path): 516 tests. It takes more than two minutes. Tests that need Stim are skipped without it.
Tests of the non-CSS engines need the C++ helper `tools/ftqc_non_css/accel/symplectic_cluster_enum` to be compiled first,
and CaDiCaL to be installed. The cone and filter
tests compare the bounds with exact enumeration, exact accepted-output laws
and sampled physical failures; 17 planted defects in the cone bounds and 42
in the filter calculus each fail them. Receipt tests refuse tampered
evidence, stale digests and failed joins. The `algorithm-cert` tests submit
twelve planted defects (a missing idle, a qubit collision, an assumed
contract, an unaccounted rejection, a missing phase fix-up, correlated
outputs used as independent, a non-adjacent coupling, a bare decoder radius,
a short buffer, a heuristic magic formula, cultivation, a non-local decoder)
and check that each is refused; the `windowed-cluster` tests do the same for
a short buffer, early feed-forward, a missing idle and a non-adjacent gate.

### FOOTGUNS

- **Union bounds are loose.** The decoded surface-code ZZ example has no
  single-fault failure, yet at p = 10⁻⁵ its bound is 1.2 × 10⁻⁴ because every
  pair of its 1,542 locations is charged. Read a bound as a certified ceiling,
  not an estimate.
- **The noise premise is per subset.** Local-stochastic noise bounds the joint
  probability of every set of locations, which per-site rates alone do not
  give.
- **Conditional rates need acceptance.** A bound on "accepted and wrong" is not
  a bound on "wrong given accepted" until an acceptance lower bound is
  supplied.
- **Contracts are hypotheses in `cone-bound`.** Derive them with
  `filter-contract` or say where they come from.
- **Correlated outputs.** Outputs of one factory batch or one catalysed
  stage are not independent; the magic studies refuse to treat them so unless
  distinct instances and an independence premise are declared.
- **Locations once.** Shared padding or a reused ancilla couples neighbouring
  leaves; each physical location must have one identity in the enclosing
  circuit.

### KNOWN GAPS

- The general combinatorial theorems behind both end-to-end chains are quoted,
  not derived inside Python. `closure` removes declared ancilla contracts and
  independence premises from a two-level bound, while quoting the cone and
  filter theorems. A Lean proof of those theorems exists for the banked
  two-level Steane example only, in a pattern model, for the X sector and with
  the bound 3.450e-12 where the study prints 5.121e-13; the receipt reports it
  under `formalization.instance.end_to_end` and does not rebuild it.
  `verified-gadget` and `renormalize` verify zero-postselection
  off-diagonal channel coherence, exact 16-role extended-rectangle
  malignant-pair tables, HMR uncomputation receipts and nine-role rational cone
  contraction on the instance, while quoting the level-reduction step that
  turns a failing extended rectangle into a fault of the next level.
  Truncated extended-rectangle disjointness on an arbitrary DAG, the cut-owner
  partition, the product bound under local-stochastic noise and the abstract
  degree-at-least-two induction are proved in Lean (`FTQC/ExRec` of
  [Lean-FTQC](https://github.com/QMITcode/Lean-FTQC)); no gadget, pair count or threshold value is.
- The bundle filter for arbitrary damaged quantum inputs is open for the HGP
  leaves, so friendliness cannot be required of them.
- A general noncommuting adaptive surgery contract and automatic use of
  surgery channels in the filter calculus are open.
- Physical circuits for the ideal services of the staged gates (cat seeds,
  extended seeds, terminal recovery) are not certified.
- The Peierls, cluster and `algorithm-cert` receipts have no Lean
  counterpart.
- In the surface magic factories the qubit and tick counts come from patch
  counts (2d² qubits per patch plus a quarter for routing) and the number of
  surgery and memory windows per stage is fixed in the code; neither is read
  from a laid-out circuit. Only the injection patch is built tick by tick.
  Magic-state cultivation has no all-order bound and is refused.
- Some numbers enter `algorithm-cert` as data rather than being recomputed:
  `certified_cluster_terms`, the unit error of an `audited-magic-transfer`
  factory, and window bounds loaded from Peierls sweep receipts through
  `receipt_cache_paths`. `verify` reproduces the receipt from the same inputs
  but does not re-derive these values. Each cache file must be named with its
  SHA-256 (`phase1_path` with `phase1_sha256`, `phase3_path` with
  `phase3_sha256`); a missing digest is refused with `UNBOUND-CACHE-RECEIPT`
  and a changed file with `CACHE-RECEIPT-DIGEST-MISMATCH`. When a cached bound
  is used, the receipt lists the file digests and the cached keys under
  `external_bound_receipts` (never the file paths), the status becomes
  `conditional-certified`, and the result is not competition-eligible. The
  cache lives only for the one certification that loads it.
- The qLDPC window bound of `windowed-cluster` uses a code-capacity model by
  default (`model_scope: "static"`). With the circuit-level model
  (`"circuit"`) the certified threshold of the cluster tail can fall below
  10⁻⁴; see section 6.2 of [`../FTQC.md`](../FTQC.md).

### Bad-support families

Build and replay finite bad-support calculations from He, Nguyen and Pattison, §2. A support is bad when it contains a listed generator. The receipt counts inclusion-minimal generators by size. This polynomial gives a union bound when the event family covers physical failures and the supplied noise law obeys the local-stochastic subset condition.

With `tools` on PYTHONPATH, run `python3 -m ftqc_compose check SPEC -o RECEIPT` and `python3 -m ftqc_compose verify SPEC RECEIPT`. The `family` input takes an `expression` whose operations are `family` (sites and minimal supports), `union`, `product` (left and right), or `substitute` (outer expression and an expression for each outer site under `at`). Products and substituted children require disjoint physical domains. Every generated family receipt checks every subset against an independent Boolean interpreter, up to 16 physical sites. Larger domains are refused. [Paper](https://arxiv.org/abs/2508.08246)

### Typed contracts

A `contract` study supplies an ordered tree under `program` using `sequence` and `parallel`. The `accepted-diagonal-pauli` scope tracks correctness of accepted branches under stochastic Pauli faults. It permits correlated fault supports. Every join matches the ordered wire coordinates, classical or quantum kind, code, logical basis and decoder. Avoidance of the output's bad residual supports must imply avoidance of the next input's bad supports. Sequential and parallel composition take the union of the physical bad families on disjoint location domains.

The built-in classical leaves are three fallible preparations of zero (`prepare0`), an ideal classical `majority` decoder and an ideal `bit-wire`. A `hypothesis` leaf can name other simulation obligations and one factor of a friendly filter per input bundle, or null if friendliness is unproved. These declarations yield a conditional receipt with its unresolved premises. Set `require_closed` to require checked leaves, and `require_friendly` to require a filter derivation. Parallel composition needs both filters. Sequential composition inherits the first gadget's filter under a valid join (Prop. 4.9). A friendly conditional receipt depends on its declared hypotheses. Fully coherent faults and unconditional postselection probabilities require separate proofs.

### One-edge HGP contract

Use `{"kind":"hgp-repeat","variant":"edge-extractor"}` to check two nondestructive measurements of logical Z1 on the same eight-qubit memory. Use `edge-hook` to replay the negative control. The underlying `hgp-z` leaf takes an instance name and a variant. It can also appear in an ordered contract tree. Its output bundles are the updated quantum memory and one classical measurement bit. A second measurement in parallel with a classical wire preserves the first reported bit.

The promise assumes an encoded input with no physical error, the schedule's noisy gates and classical feedback operation, ideal syndrome tests at each output boundary, and ideal storage of the reported bits. The check conditions on acceptance. It covers diagonal Pauli alternatives at the listed locations. The bundle filter for arbitrary damaged quantum inputs is open, so requesting friendliness is refused. Basis masks (X1,Z1)=(3,5) and (X2,Z2)=(80,48) use qubit zero as the low bit. The signed Heisenberg flows check the ideal instrument on arbitrary encoded states. After projection onto a measurement branch, a stabilizer or the measured Z contributes only a phase. The output test reduces the data Pauli modulo these branch stabilizers and checks the reported bit and spectator. This certifies a clean conditional output at each successful join.

Each good leaf rejects 121 single-location modes and accepts 12 with the correct readout and residual. Taking every two-location subset within either leaf gives 342 sufficient minimal generators for the composed cover, with enumerator 342 x². Some pairs in that cover are harmless. A separate flat simulator rebases the second measurement's record controls and compares both boundary states with independent audit transport for every zero-, one- and two-location assignment. Its witness establishes distance two. In the hook circuit a Z fault on the target of the first extra CNOT (location 19, mode 8) escapes all checks and flips the spectator X test in both measurements.

A checked counterexample makes `check` exit 1 and still writes its receipt. A successful `verify` exits 0 for a faithfully replayed proof or counterexample. Invalid inputs, failed joins and receipt mismatches exit 2. A conditional receipt lists the hypotheses on which its conclusion depends.

### Define and replay a contract

This closed classical example recovers a zero bit after up to one faulty preparation. The three physical location IDs must be unique in the enclosing circuit.

```json
{
  "kind": "contract",
  "scope": "accepted-diagonal-pauli",
  "require_closed": true,
  "require_friendly": true,
  "program": {
    "op": "sequence",
    "left": {"op": "prepare0", "sites": ["p0", "p1", "p2"]},
    "right": {"op": "majority"}
  }
}
```

An external hypothesis has fields `op` (hypothesis), `id`, `ideal`, `inputs`, `outputs`, `faults` (a family leaf) and `filters`. Each ordered port supplies `kind` (Q or C), `wires` (ordered local coordinates), `code`, `basis`, `decoder`, and `bad` (minimal forbidden residual supports in these coordinates). For a nontrivial code those identifiers refer to the mathematical data of the premise. Checking that two identifiers match does not discharge the premise. A closed proof uses checked leaves only.

The canonical battery is registered as `selftest`. It requires Python 3.10+ and the sibling packages in this checkout. It covers empty and overlapping families, physical aliasing, all 512 two-level majority inputs, incompatible joins, conditional filters, tampered evidence, and the HGP proof and hook control. Replaying a receipt rebuilds the derivation against the input SHA-256. A scope or resource refusal produces no new receipt.

Credit: Zhiyang He, Quynh T. Nguyen and Christopher A. Pattison, *Composable Quantum Fault-Tolerance*, §§2 and 4. The support operations and typed composition rules follow their framework. The classical fixtures and finite diagonal-Pauli HGP checks are BootLoops implementations. The HGP ideal-flow checks come from ftqc_extractors and its forward transporter from ftqc_faults.audit.

### Level reduction

A `level` study constructs the physical circuit by expanding an ordered DAG of gadgets. Name its external input bundles, output wires, physical sites and vertices. Each vertex binds a unique ID to a gadget and ordered input/output wire names. Quantum and classical wires are consumed once. All vertex location domains, including ideal sites, must partition the stated physical universe. The `outer` family is over all contracted vertex IDs. Each of its generators is replaced with the disjoint product of the local bad families. The result records the minimal physical support cover.

Theorem 4.11 needs trivial external codes and output-adjacent gadgets with empty bad families. The implementation supports individual unencoded bit and qubit bundles at the boundaries. Native prepare0, majority, vote3 and bit-wire discharge unconditional local obligations, and `"op": "verified-gadget"` discharges quantum gadget vertices from a `ftqc_gadgets-receipt-1` carrying a passing `coherent` certificate (see [below](#discharged-level-reduction-and-multivariate-renormalization)). For an unverified gadget, an `assume-4.8` node explicitly wraps a hypothesis for unconditional simulation with environment, non-diagonal Pauli terms and bundle-wise friendly filters, and the result remains conditional. Accepted-run contracts cannot serve as this premise.

The theorem gives an avoiding logical fault, potentially a general operation with environment. To conclude correctness one must also establish that every such logical fault preserves the intended output. Set `output_check` to `classical` for exhaustive logical truth-table verification on the native classical network, or `none` for the simulation conclusion alone. Use `require_closed` to refuse declared premises. The classical checker limits external bits plus vertices to 16; the explicit family lift limits generated terms to 200,000.

### Local-stochastic bounds

A `local-stochastic` study embeds a checked `source` study and an exact rate `p`, for example `"0.01"` or `"1/100"`. The checker regenerates the support cover and evaluates its nonnegative weight enumerator using rational arithmetic. It reports the raw sum and the probability bound capped at one. The premise bounds the joint inclusion probability for **every** subset of locations. It allows correlations. Per-site marginals alone are insufficient.

Optionally provide a finite `law`, a list of objects with fields `support` and `mass`. The checker verifies normalization and every subset inequality on up to 16 physical sites, then calculates the actual covered-event probability. Without a law, the distribution condition is an explicit assumption. A family source gives an event bound. A level source with a checked logical output proof also bounds the unconditional output distance. An accepted-run contract bounds the joint probability of acceptance and harm under its input promise. A conditional error rate on accepted runs would also require an acceptance lower bound.

### XOR syndrome envelopes

A `syndrome-envelope` study bounds the unconditional probability that the
observed syndrome lies in a specified set. Supply one class per group of
distinct physical locations with the same possible XOR effects. The following
input gives an upper bound of `1/50`. Syndrome 3 needs both sites to fault,
and there are two ways to assign their effects.

```json
{"kind":"syndrome-envelope","bits":2,"p":"1/10",
 "classes":[{"count":2,"effects":[1,2]}],"event":[3]}
```

Each nonzero contribution to the syndrome identifies a site and one allowed
mask there. For a specified assignment to k distinct sites, the probability
that all k sites fault is at most p^k by the local-stochastic premise. Summing
these weights over assignments covers arbitrary choices of mask on faulty
sites. A sparse table starts with weight one at syndrome zero. For each site
it keeps the old weights and adds p times each old weight at every syndrome
reachable by one nonzero effect. The implementation rounds each site's total
increment upward to a multiple of 10^-48. It sums the requested entries and
caps the resulting event bound at one. Runtime scales with the product of the
site count, reachable syndromes (up to 2^bits), and effects per site.

The caller supplies the circuit-to-mask projection and the event, including
any decoder or acceptance predicate. A conditional-on-acceptance claim also
requires a positive lower bound on acceptance. The Python function
`ftqc_compose.syndrome.syndrome_envelope` exposes all per-syndrome upper
weights for studying several predicates on the same circuit.

### Tail bounds over fault cones

A `cone-bound` study takes a block-level `program` in the format of `ftqc_gadgets cones`, an exact rate `p`, the `inner` code's `n` and `t`, and `contracts` for the ancilla kinds the program uses. It recomputes the cones, checks that linear propagation stays inside them, and sums a bound over the decoding events. A decoding event is wrong only if more than t of its n coordinates are dirty, and a coordinate is dirty when one of the cone's L locations there is faulty or an ancilla in the cone carries an error there.

When `outer` is given every block of the program is an outer block, also when the program delivers no outer resource, and its outputs are decoded at both levels. Set `noise` to `independent` or `local-stochastic`. For a fixed independent mode with location rate p and ancilla rates q₁,…,q_k, a coordinate is dirty with probability d = 1 − (1 − p)^L (1 − q₁)⋯(1 − q_k). For n independent coordinates at that rate, the binomial tail Pr[Binomial(n, d) > t] is the probability of exceeding the decoder radius. It upper-bounds decoder failure because decoding can still succeed above t. When the supplied rates are upper bounds, the same calculation bounds the radius-exceedance probability. A contract is then `{"pi": ..., "modes": [[w, q], ...]}` per sector: apart from a junk event of probability `pi`, charged where the ancilla is delivered and at each half of a correction, every increasing event of the ancilla's dirt is at most the sum over modes of w times its probability under independent dirt of rate q. Several ancillas in one cone multiply out, with identical ones grouped. Under the local-stochastic subset condition, more than t dirty coordinates needs one faulty location in each of t + 1 coordinates, which gives C(n, t+1)(Lp)^(t+1). A contract is then `{"equivalents": m}`, a number of location equivalents per coordinate added to L. Only single-level programs are bounded under this condition.

For a two-level program supply `outer` as well. The sum of the inner-event failure bounds in an outer cone bounds the probability of a dirty column. Under the declared independence of columns, the binomial tail for exceeding the outer radius then upper-bounds outer decoder failure. Junk probabilities of outer resources are top-level terms.

The result is `conditional`. Its premises are the cone theorem for the program, the declared contracts, the noise condition, and for two levels the independence of columns. The contracts are hypotheses: this study does not derive them. Rates and final values are exact rationals rounded upward to 50 significant digits. Mixtures are multiplied out in fixed point with 200 digits, clean probabilities rounded downward and weights upward, so every rounding raises the bound. When a cone holds many ancillas with several modes, the terms that matter most for the tail are kept and the rest are merged at their dirtiest rate; the result counts how often that happened.

The tests compare the binomial tail with enumeration, the threshold count with an explicit bad-support family of this package, mixtures with their exact expansion, every inner and outer term with the formula written out, and sampled failures of a physical circuit (through `ftqc_gadgets.cones.Direct`) with the bound. Seventeen planted defects each fail them; one needed a new check first.

Two levels can also be bounded under `local-stochastic` noise, without independence of columns. A set of faulty sources that makes a column dirty lies in that column, and different columns have disjoint sources, so the probability that t₂ + 1 given columns are all dirty is at most the product of their union weights W. The outer event then fails with probability at most C(n₂, t₂+1)·W^(t₂+1). Inner ancillas keep their contract in location equivalents. An outer ancilla needs `{"column_weight": w, "junk": j}` per sector: apart from an event of probability j, charged where it is delivered, the columns of any set A are all dirty with probability at most w^|A|, jointly with the physical locations. The premise list names the disjointness of column sources in place of the independence of columns. The tests compare every term with the formula written out and with the independent-noise result for the same model.

### Regions of several noise rates

A `regions` study takes a checked `source` (as for `local-stochastic`) and `kinds`, a map from every non-ideal physical site to a named kind of location. When a location of kind k is faulty with probability c_k·ε^(w_k), the union bound over the minimal bad supports has leading power ε^τ with τ(w) the minimum of w·n over the vectors n of fault counts by kind. The result lists these vectors with their multiplicities, the componentwise-minimal ones, and for two kinds the vertices of the lower hull with the exponent ratios at which the dominant vertex changes. Each entry of the optional `exponents` list gets its τ, the dominant vectors and the number of minimal supports behind them. With independent faults the bad-support probability has the same exponent and leading coefficient; the tests check this against exact enumeration.

```json
{"kind": "regions", "source": {"kind": "family", "expression": {"op": "family",
   "sites": ["d1", "d2", "m1"], "minimal": [["d1", "d2"], ["d1", "m1"]]}},
 "kinds": {"d1": "data", "d2": "data", "m1": "meas"},
 "exponents": [{"data": "1", "meas": "1/2"}]}
```

### Filter calculus for purification trees

A `filter-contract` study derives the contract that a `cone-bound` study takes as a hypothesis: what an accepted purification tree delivers, given that every check on the way accepted. A contract of one sector is a junk probability `pi` and modes `[[w, q], ...]`. Apart from the junk event, the block's error is equivalent to one supported on a random set of dirty coordinates, and every increasing event of that set is at most the sum over modes of w times its probability under independent dirt of rate q.

A leaf with J junk-capable locations and at most L local locations at one coordinate has pi = 1 − (1 − p)^J and one mode (1, 1 − (1 − p)^L). One check of sector s on a survivor A and a partner B follows the filter rule. The survivor is junk only if both blocks are, or if the dirty sets of the two sides together reach the minimum weight of the trivial patterns. Otherwise its old dirt survives only where the partner's side is dirty too, so rates multiply. When one side is junk the other side's dirt passes unmultiplied, with the junk probability as its weight. In the other sector junk probabilities and rates add. Every coefficient is divided by a lower bound on the probability of acceptance: (1 − ν_A)(1 − ν_B) times the probability that no step location that can cause rejection is faulty, with ν the probability that a block's pattern is not trivial. A reset step unites the fresh dirt of the check with the inherited part without letting the leading coefficient grow from check to check. Both statements are printed in the receipt (`check`, `reset`).

Set `level` to `physical` or `encoded`.

```json
{"kind": "filter-contract", "level": "physical", "p": "1/10000",
 "tree": {"n": 23, "wmin": {"X": 8, "Z": 7}, "sequence": "XZXZXZ"},
 "leaf": {"locations": 151, "X": {"junk": 70, "local": 5}, "Z": {"junk": 71, "local": 5}}}
```

A physical tree is given by counts, as above, or by `factory`, a receipt of `ftqc_gadgets --tree`. The receipt is verified again, and the classes of the leaf locations and the gate, measurement and idle locations of every check are read from the recognised tree. Rates of disjoint sets of locations combine as 1 − (1 − a)(1 − b). The [banked example](examples/filter-contract-golay.json) is the 64-leaf Golay tree at p = 10⁻⁴.

An encoded tree has code blocks for qubits, and its "locations" are decoding events of the level below. Supply `inner` (n and t), the `contracts` of the inner ancillas, and `raw`: the block-level program of the raw preparation with its corrections, and `last_layers`, the number of final layers that form its last round. The tree is given by `tree` or by a `factory` receipt with strict classes. The study bounds every decoding event of the raw preparation and of one check of each sector by the tail bound over its cone. Failures before the last round count as junk. Failures of the last round are local to a block, which is checked: their cones must share no source across blocks, and every block must end as a block just corrected.

Decoding events of one column can share sources, so two things change. Rates are only added, never combined as independent. And the dirt a block received in its latest step is carried through the next check of its sector without being multiplied by the partner's rate, because it can depend on the same inner ancillas as the partner's measured syndrome. The study does not take this on trust. It builds one column of the whole tree, computes the cones, and reports for every level whether the survivor's older dirt is disjoint from the partner's side (required, or the study refuses) and whether its latest dirt shares sources with it (then it is carried).

The result is `conditional`, or `no bound` when the acceptance bound of some check is not positive. It lists the contract in the form `cone-bound` reads, the acceptance bound of every level, the expected cost counting repetitions, and the premises: the filter rule for the tree, the noise condition, and for an encoded tree the cone theorem, the inner contracts and that dirt indicators are increasing functions of independent sources. The calculus itself is quoted, not proved here. `modes` (default 4) and `order` set how the final mixture is summarised: merging is upward and loses least for events that need `order` dirty coordinates. Bounds are rounded upward and acceptance downward at 50 significant digits.

The tests compare the calculus with two exact computations. One follows the filter rule on two coordinates and sums over everything, for three acceptance rules, including one that accepts exactly the harmful outcomes; with shared sources it shows that multiplying the latest dirt gives bounds that are too small by a factor of two, and that carrying it is sound. The other is the exact law of the accepted output of Steane trees under independent faults (`ftqc_gadgets.factories.accepted_law`), for uniform and one-sided fault labels. Forty-two planted defects each fail the tests; six needed a new check first.

#### Local-stochastic noise

Add `"noise": "local-stochastic"` to a `filter-contract` study of either level. The premise on the noise is then only that the probability of all locations of a set S being faulty is at most p^|S|; faults need not be independent. Every number is the total weight of a family of fault sets that covers an event of the filter rule. Weights of covers on disjoint sources multiply, weights of alternatives add (rates unite as a + b), and the tail of "at least w dirty coordinates" is C(n, w) times a moment. Nothing is conditioned on acceptance: a rejected check is repeated with fresh inputs, the delivered block is the first accepted attempt, and its weights are those of one attempt divided by one minus the weight of rejection. The contract is `{"junk": j, "modes": [[w, q], ...]}` per sector: junk is covered with weight j, and "not junk, and every coordinate of a set A dirty" with weight Σ w·q^|A|. `cone-bound` reads this form under `local-stochastic` noise for inner and outer ancillas; `{"equivalents": k}` and `{"column_weight", "junk"}` are its one-mode special cases. For an encoded tree the inner `contracts` must be in this form. Module `filters_ls.py` states the calculus and the argument for each line, including the three conditions under which dirt that shares sources may be carried in a tree of encoded blocks; the study checks the one that depends on the instance (older dirt of a survivor source-disjoint from the partner's side of its next check) on one column of the tree and refuses otherwise.

The tests compare junk, every moment and the acceptance bound with exact laws of the small models, for independent sources, for shared sources, and for two leaf laws that satisfy the noise condition without independence. One of those laws violates the acceptance bound of the calculus for independent faults. On the Golay example the junk weights are within three percent of the independent-noise values.

### Closure of a two-level program

A `closure` study chains the local-stochastic studies so that no contract is declared: the contracts of the inner ancillas from their physical trees, the contracts of the outer ancillas from their trees of encoded blocks, and the tail bound over the cones of the two-level `program`. Give `p`, `inner` and `outer` (n and t), the `program`, and under `inner_ancillas` and `outer_ancillas` one tree per ancilla kind in the fields of a `filter-contract` study (`tree` and `leaf`, or `factory`; for an outer ancilla `tree` or `factory`, and `raw`).

The result is `conditional`. `upper` bounds the probability that an outer ancilla delivered to the program is junk or that some outer decoding event of the program has more than its radius of dirty columns. Single inner decoding events may fail; their failures are the dirty columns the outer code corrects. `noise_premise` is the single probabilistic premise. `deterministic_premises` lists the quoted statements that the other studies check on the instance: the cone theorem, the filter rule with the classification of tree locations, the acceptance rule with repetition, the bookkeeping of distinct locations, and where a tree of encoded blocks may share sources. `no_longer_premises` lists what the chain replaces: declared contracts, independence, conditioning. The [banked example](examples/closure-two-level-steane.json) has two Steane levels and gives 5.121e-13 at p = 10⁻⁶, scaling as p⁴. `formalization` names the Lean theorem that proves the probabilistic step (`FTQC.Main.two_level_closure`: a cover of total weight U from the deterministic premises and the noise premise) and lists how U differs from `upper`: U charges the junk of every inner ancilla in the cone of an inner event at that event, where this study charges each ancilla once, and U has a finite number of attempts per check. For a study on which the formal bound has been evaluated, `formalization.instance` gives the theorem and its number; for the banked example it is `FTQC.Main.steane_bound` with 5.299e-13, 3.5% above `upper`. The once-per-ancilla accounting behind `upper` is not formalized. For the banked two-level Steane example the field also has an `end_to_end` entry: a second Lean theorem that assumes no deterministic premise, proved in a circuit-level pattern model, with its own bound (3.450e-12), which is larger than `upper` because a retried check contributes the latest correction of every attempt to the cones of the events that read its output. So `upper` itself is not derived from the circuits by the formal proof. The entry's `statement`, `proved` and `differences` give the scope: the bound is for an X-type logical error of the noiselessly decoded output (in the Z sector only a gauge statement holds, since a logical Z acts trivially on the prepared |0⟩); the acceptance rule of an outer check is a definition of the model; and the model has the locations of this study, with no separate idle location for data during a correction. The proof also needed a weaker form of the last deterministic premise: at the same column, the cone of the partner's measurement holds the partner's latest correction, and the cone of the survivor's fresh correction holds the transversal gate and the latest corrections of both sides. The formal theorem allows this and gives the same numbers. The Lean development is the separate repository [Lean-FTQC](https://github.com/QMITcode/Lean-FTQC), named with its commit in `formalization.source`; [FTQC.md](../ftqc/docs/theorems.md#what-is-machine-checked) summarizes it.

### Volume of a schedule

A `volume` study prices what a schedule spends, in expected physical fault locations. It takes a `program` in the format of `ftqc_gadgets cones`, the `inner` code's `n`, for a two-level program the `outer` code's `n`, and `costs`: for each ancilla kind the expected number of physical locations spent to deliver one accepted ancilla, repetitions after rejection included. The counts come from `ftqc_gadgets.cones.ledger`.

The total has three parts. Online: n₁·n₂ locations for every live block in every layer. Inner corrections: each consumes one |+⟩ and one |0⟩ ancilla in each of the n₂ columns. Resources: every delivered resource of a costed kind, the two ancillas of every outer correction included. Kinds listed in `uncosted` are counted and left out of the total, and the result says so; a kind that is neither priced nor listed is refused. Blocks of kind `std` are existing blocks and cost nothing. The locations an ancilla occupies while a correction uses it are not counted: its cost covers its preparation only.

Costs are inputs. A physical `filter-contract` study reports the cost of its tree as `expected_cost`. An encoded `filter-contract` study given `inner_costs` (`{"plus": ..., "zero": ...}`) prices its raw preparation and one check of each sector with the same ledger, applies the expected-cost recursion (2·cost + check)/acceptance at every level, and reports the cost of the outer ancilla in physical locations, with the two priced pieces under `priced`. The [banked example](examples/volume-two-level.json) is a small two-level schedule with one outer correction.

`ftqc_gadgets.cones.correction_pattern` measures how a schedule follows its gates and idle ticks by inner corrections: how many such steps are followed directly by a correction, by a measurement, or by another step, and the lengths of the runs of steps without a correction. A schedule that corrects after every gate and every idle tick has runs of length one only.

### Correcting 15-to-1 distillation

Use `output_check: "distill15"` on a level-reduction circuit of 15 distinct `magic-source` preparations and one `rm15-ideal` processing vertex. The latter denotes a fault-free encoded-plus preparation, 15 coordinate-wise T injections, syndrome extraction with minimum-weight correction, and logical decoding. The output is unconditional. The sources are the fallible physical locations. An explicit support law must assign zero mass to faults on ideal sites.

The checker constructs the punctured Reed–Muller CSS code on columns 1 through 15, with the four coordinate functions as X checks. The odd coset encodes logical zero and the even coset logical one. In this basis transversal T gives phases ω⁷ and 1, which differ by the required logical T phase (ω = exp(iπ/4)). It enumerates every weight-one syndrome, checks syndrome correction for left/right Pauli pairs and checks the corrected logical Kraus amplitudes for injection on every coordinate with integer arithmetic in the eighth roots of unity. The equality of the two logical amplitudes proves that a single faulty resource changes only the scalar and syndrome on the corrected branches. Linearity covers a general one-resource error.

The logical cover must include every pair of sources and a fault at the distillation vertex, or a stronger cover. Substitution removes the ideal vertex's singleton. The supplied study gives 105 physical pairs and the bound min(1, 105p²) on output trace distance. It also checks that two distinct resource Z faults fool the decoder into a third Z correction and leave logical Z. In the banked correlated example at p = 1/100 each pair has mass 1/10000, with the remaining mass on no faults. These disjoint atoms attain the bound if the listed sources suffer Z errors, since Z|T⟩ is orthogonal to |T⟩. Independent noise generally gives a different result.

[He, Nguyen and Pattison, Theorem 4.11, Proposition 5.2 and Proposition 7.9](https://arxiv.org/abs/2508.08246)

### Gross-code residual data and frame

A `gross-residual` input embeds a native `gross_circuit` specification under `extractor` and its complete `distance_receipt`. Verification replays the distance computation and binds both complementary probes by their circuit hashes. It then transports every location and every allowed Pauli or measurement flip to the 144 output data qubits and the 18 X split records. The counterfactual ideal data readouts reveal the raw X and Z displacements. Their outcomes can be individually random. The fault-free checks and logical tests must still be deterministic.

For split displacement s, port q gets a Z update equal to the parity of s on its spanning-tree path. On each fault the checker evaluates all terminal checks and logicals on (raw X, raw Z XOR frame Z) and compares these signs and the split cycles to the audit model. It checks that the kernel of all terminal tests is generated by the X stabilizers in one sector and the Z stabilizers plus the measured Z in the other. Multiplying by the measured Z only contributes a phase on a projected branch. All results use clean encoded input and the native stochastic Pauli location model.

History and split-cycle acceptance leave an open data block. The receipt counts its accepted single-location modes with a nontrivial residual and gives forward-replayed examples. The reported representative weights are constructive upper bounds. A zero representative is exact by row reduction. For t locations, XOR of representatives gives the stated linear spread bound even when multiple detector flips cancel. Under the additional ideal terminal syndrome test the native distance lower bound rules out an incorrect bit or a nontrivial residual below that weight. A downstream circuit that only observes the history must carry the open residual.

### From a distilled qubit to logical T

A `distilled-logical-t` study embeds a `local-stochastic` factory with the `distill15` logical output check, a native extractor `t_gate` and its complete `gate_receipt`. Set `handoff` to `fresh-product-css`. The logical input may be entangled with a reference. The factory supplies a fresh resource independent of that joint input and subsequent faults. Factory processing uses the fault-free operations in the RM15 contract. The gate uses the native flags, repeated parities, and ideal terminal syndrome checks.

The encoder takes the consumer's actual HGP checks and positive logical X and Z representatives. It prepares the uniform positive superposition over the X stabilizers, copies the raw basis bit b into the logical X string, and erases the raw wire with the logical Z parity. Binary propagation through its CNOT list verifies both cosets and disentanglement for arbitrary amplitudes. The receipt binds the ordered schedule by hash. The other resource logicals start in a fixed state. Data-block spectators may be entangled with the addressed data qubit.

For parity p and X result m the ideal consumer measures Z⊗Z and resource X, then uses the frame Sᵖ Zᵐ. The checker constructs all four Kraus operators on the joint data and resource input, verifies their completeness with exact eighth-root phases, and matches their action to the physical consumer's verified branches. With |T⟩ the action is T. With Z|T⟩ it is ZT. Encoding by an isometry preserves trace distance. Appending a fresh resource and applying this trace-preserving instrument contracts it on data plus any reference, including when the transcript is retained. Consequently half the diamond distance on logical data with fault-free encoding and consumption is at most the factory bound δ.

The two exact rates `encoder_p` and `online_p` specify separate noise assumptions. For N encoder preparations and CNOTs at per-location rate e, the probability of any encoder fault is at most Ne. A Z on the raw control after its first fanout CNOT propagates to the encoded logical Z. This single fault passes the otherwise ideal consumer, so the deterministic encoder has accepted fault distance one. The receipt gives its physical location. The encoder model includes the listed operations, with ideal discard and classical frame processing.

For a native consumer case with L locations and verified lower distance d, a joint wrong-and-accepted test requires at least d online faults with the ideal resource. Under a local-stochastic online rate q, the union bound for this event is C(L,d)qᵈ. Adding δ and Ne bounds the same test with the supplied factory and encoder. All probabilities are capped at one. A test here is a verifier that would pass a correct output with certainty. For the complete adaptive signed-X readout the checker adds the two possible arms' fault tails, counting the resource contribution once. Noise bounds apply to potential locations before selection of an arm. A rate conditioned on acceptance would additionally need an acceptance lower bound.

### Two-block reading residuals

A `block-reading-residual` input embeds the `gross_block_reading` specification as `extractor`, its replayable `distance_receipt`, and a nonnegative integer `faults`. The result sums the two component spread bounds after the split frame and caps the resulting physical support by the 288 output data qubits. It applies to the open output under the declared clean-input and gate-location model. For one fault the X-reading fixture gives an upper bound of 74 and the Z-reading fixture gives 90. Both count residual support on the 288 data outputs after the frame update.

### Simultaneous Y source and ideal consumers

The [BB144 consumer example](examples/bb-injection-consumers.json) takes logical slots 2 and 3 of the four-output Y injection. In each ideal S gadget the data controls a CNOT into the resource, its Z measurement selects a Z correction on the data, and a wrong Y sign induces a Z after S. Replay checks both measurement branches on both input basis columns, which determines the linear map on an arbitrary data state. The interface assumes ideal terminal decoding and transfer. Its frame gives one detector-parity bit mask per resource in circuit detector order.

The `injection-batch` verifier rebuilds the actual location responses. Within one physical channel its Pauli alternatives are exclusive. Distinct listed channels are independent and unlisted channels are ideal. A finite convolution tracks the complete postselection syndrome and all output signs, then conditions on their shared acceptance. Set locations to the literal string `all` to request every noisy channel. Exceeding the state budget leaves that guarantee unavailable. The example enables three channels including the noisy CX on physical sites 38 and 254. Conditional on acceptance the two consumers both acquire a Z with probability 1/14988. The receipt supplies the full joint distribution. The empirical BP+OSD histograms in the sampling study are a separate evidence type.

### Signed surgery instruments

See [the surgery interface and replay examples](../ftqc_gadgets/SURGERY.md) for physical measurement receipts, installed feed-forward schedules and conditional residual laws.

### Magic-backed logical T

Run `python3 -m ftqc_compose check study.json -o proof.json` and replay with
`verify study.json proof.json`. A `magic-logical-t` study embeds the Magic
factory spec and strict receipt, an attempt ID, a native extractor gate and
receipt, and a Gadgets fresh-transfer receipt. Build the latter with
`magic_handoff.transfer_for(gate, port)`. The port names its block, ordered
logical X/Z pair, applied input frame and matching correction (I/I or Z/Z).
The source reader re-evaluates the target phases and exact joint accepted
Z-mask law. The consumer uses its conditional error once and reports the
joint accepted failure per original factory attempt. An optional
`encoded_origin` can forward the same verified encoded output with its ordered
data wires. The original noisy transfer is charged once. Separate factory,
transfer and online locations and a resource independent of the logical data,
reference and later faults are required. A final conditional logical error
requires a lower bound on the final acceptance probability.

### Correlated logical consumers

A `magic-batch` binds one verified factory attempt to ordered resource-wire
groups and distinct logical data ports. For a binary producer with an exact
mask law, each atom lists all affected data ports and its original accepted
mass and conditional mass. The T and CCZ injection checks enumerate every
measurement transcript and residual Z mask. A CCZ correction uses only
diagonal Clifford gates. A qLDPC pair uses six wires in two groups and
carries the native joint state bound. Its detailed Pauli law is unknown.

For an exact CCZ source, `twirl: joint_3twirl` samples an independent uniform
GL(3,2) change of basis per CCZ with diagonal Clifford compensation. Replay
transports the full mask distribution through the consumers. A generic
native cascade with only a normalized kernel has no verified downstream
mask transfer. For separate factory lanes, use `magic-interleaved` with
distinct instance IDs, a verified member from each, and an explicit
independent-noise premise. A terminal qLDPC/C2T experiment requires a
fresh catalyst with empty history and retirement at this batch. Lifetime
declarations apply to this workload. Physical non-Clifford preparation and
factory-to-memory distance require a separate circuit audit.

The [in-situ BB144 factory guide](../ftqc_extractors/BICYCLE_FACTORY.md)
covers injection batch replay, RM15 input assignment, signed native pivot
measurements, physical scheduling and full-attempt pricing.

### Code automorphisms

The `installed-action` study binds physical couplers, ticks and fault propagation to a verified signed code action. Use the ordinary `check` and `verify` commands. The `rm15-action` study transports the 15 rotation axes into a verified frame. The `bb144-rm15` installation checks the signed Gross orbit and replays physical return routes. See [code automorphisms](../FTQC.md#code-automorphisms) for examples and an optional Qiskit comparison.

### Staged programs

A `staged-program` study joins the stages of the switched T or the pieceable
CCZ, checks that consecutive ports match in block order, code digest, logical
representatives, signs and frame, and bounds the failure by the sum over
stages of the location pairs times p², under the premise that every pair of
distinct locations is jointly faulty with probability at most p². The banked
`examples/switched-t.json` gives 44431/10¹² at p = 10⁻⁶. See the
[staged logical gate guide](../ftqc_gadgets/STAGED.md).

### Discharged level reduction and multivariate renormalization

In a `level` study, a vertex with `"op": "verified-gadget"` takes a
`ftqc_gadgets-receipt-1` carrying a passing `coherent` certificate, replays its
hash and evidence, and emits zero undischarged premises so `require_closed: true`
returns `status: "proved"`. Reach for it when replacing an `assume-4.8`
hypothesis by a checked zero-postselection gadget; use `contract` instead when
working on postselected diagonal-Pauli branches.

A `renormalize` study certifies all-level concatenation contraction and workload
compilation from exact extended-rectangle malignant-pair tables under
`"noise": "local-stochastic"` or `"noise": "depolarizing"`, coupled to recursive
15-to-1 Reed–Muller distillation (`"scheme": "rm15-distill"`) or staged
non-Clifford gates (`"scheme": "staged-gadget"`), with optional `ftqc_uncompute`
HMR receipt binding under `workload.uncompute`. Reach for it when proving an
explicit positive rational threshold lower bound (`threshold_lower`) and
selecting a concatenation depth `chosen_level` with certified output variation
`tv_upper <= target_eps`; use `closure` instead for fixed two-level transversal
Clifford schedules with purification trees. When a staged non-Clifford component
carries a positive `linear_floor_coeff`, `threshold_lower` is `"0"` and
requesting `target_eps` below the floor returns `status: "counterexample"`.
Believe it when `verify SPEC.json RECEIPT.json` reproduces every rational field
and a positive linear-floor control is rejected.

Run the banked zero-postselection Steane Knill-Goto + 15-to-1 Reed–Muller + HMR
reversible AND example from the BootLoops root:

```sh
python3 -m ftqc_compose check tools/ftqc_compose/examples/renormalize-steane-knill.json -o "$out/renorm.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/renormalize-steane-knill.json "$out/renorm.json"
```

The receipt checks the embedded `ftqc_uncompute` HMR certificate, certifies
strict cone contraction below `575922301/100000000000000` (5.759 × 10⁻⁶) under
local-stochastic noise, and compiles the workload at p = 10⁻⁶ to level 4 with
`tv_sci = "2.8593e-15"`. Python checks the finite pair matrices, uncomputation
receipt and rational contraction inequalities. Truncated-region disjointness on
an arbitrary DAG and the abstract all-level induction are proved in Lean
(`FTQC.ExRec.bad_set_bound`, `FTQC.ExRec.doubly_exponential_contraction` in
[Lean-FTQC](https://github.com/QMITcode/Lean-FTQC)); the level-reduction step between them, and the hypotheses of
the induction for this map beyond the checked inequalities, remain external
mathematical premises.

CREDIT: Zhiyang He, Quynh T. Nguyen and Christopher A. Pattison, *Composable
Quantum Fault-Tolerance* (arXiv:2508.08246), §§2 and 4, Theorem 4.11,
Propositions 4.9, 5.2 and 7.9. The cone and filter studies use the cone and
factory certificates of `ftqc_gadgets`; the distillation check follows Bravyi
and Kitaev's 15-to-1 protocol.

### Protected carries and Fourier addition

The arithmetic case studies (protected carries, packed BCH memory, the CRT,
polynomial and runway adders, and the surface-patch Cuccaro ripple) each have
a page; the [README](README.md#arithmetic-case-studies) indexes them. Start
with [two successive carries](../ftqc_experimental/compose/CARRY_HANDOFF.md) across a physical handoff and
the [512-bit comparison](../ftqc_experimental/compose/CUCCARO_COMPARISON.md). The
[Fourier study](../ftqc_uncompute/FOURIER_ADD.md) gives a separate logical
approximation budget for the whole addition.

### Algorithm space-time and error certification

An `algorithm-cert` study (`algorithm_cert.py`) answers one question for a
whole algorithm: what physical space-time volume suffices to run it with
total error at most `target_eps`, in a form that `verify` can replay? Its
receipt joins four parts, and its `result` carries
`cert_schema: "ftqc_algo_cert-2"` (also verifying legacy `ftqc_algo_cert-1`
receipts), `ft_engine_version` inside `ft_bound_summary`, and a compact
`schedule_layout` inside `schedule_summary` so receipts render without `spec.json`.

1. **Algorithmic error** eps_alg of the ideal logical circuit, from
   `intrinsic`: `exact-zero`; `grover-exact`, the exact Chebyshev failure
   probability of Grover search (fields `n`, `r`, `marked`); `runway-tent` or
   `fourier-add`, the approximation errors of the runway and Fourier adders;
   or `rational-bound`, a quoted rational with the digest of its derivation
   and a stated premise.
2. **Logical checks** under `logical_checks`, replayed through
   `ftqc_uncompute`: `kmx-hmr` (measurement-based uncomputation with its phase
   fix-ups), `block-program` (with `bind_ft_program` it is checked on the
   layers of the fault-tolerance program) and `pebbling`.
3. **A physical schedule** under `schedule`. Mode `explicit-ticks` lists
   every operation of every tick on numbered qubits. Mode `macro-boxes` tiles
   the rectangle of `Q_peak` qubits by `D_ticks` ticks with active, idle and
   factory boxes and lists the live intervals of logical wires. Mode
   `native-study` takes the schedule from an embedded `runway-adder` or
   `multi-call-runway-adder` study.
4. **A fault-tail bound** eps_ft under `ft_bound`, from one engine:
   `cone-tail` and `composed-cone-stages` (fault cones of concatenated-code
   programs, with bottom-up `and2` factory contracts derived from p by
   `magic_factories_physical.py`), `direct-clifford-audit`, `exrec-renorm`
   (the `renormalize` chain), `verified-envelope` (a sum of verified terms),
   and the surface-code engines `windowed-matching-peierls` and
   `windowed-cluster-cert`, described
   [below](#closed-box-surface-magic-factory--algorithm-cert-engines).

The study passes when eps_total = min(1, eps_alg + eps_ft) is at most
`target_eps` (strictly less with `strict_less: true`). `target_eps` is a
rational, or `{"alg_plus": x}` for eps_alg + x. The other top-level fields
are `algorithm` (a name); `interface`, which is `Type-I` for an algorithm
with classical output and no quantum input or output wires, `Track-II-S` for
a channel on standard CSS blocks, or `Track-II-C` for `calls` consecutive
calls of a channel; `noise_model` (`IID-Dep` or `LS`); `p`; `hardware`
(`Clifford+T`, `native-CCZ` or `2Q-Clifford+T`); `connectivity` (`2D-Grid`
or `All-to-All`); `closed_box`; and `premises`, a list of quoted statements.
All arithmetic is exact. A JSON number with a fractional part is refused
anywhere in the input, so rates are written as strings such as `"1/10000"`.

**Closed box.** By default (`closed_box: true`) every qubit used for
computation, routing, ancillas and distillation lies inside the box. The
lists `uncosted` and `assumed_contracts` must then be empty, every consumed
magic resource must come from scheduled factory boxes with enough outputs,
and every postselected factory must account for its rejections with a finite
retry cap; the probability that a factory exhausts its cap is added to
eps_ft. Such a receipt has status `certified` and
`competition_eligible: true`. With `closed_box: false` the status is
`conditional-certified` and the receipt is not competition-eligible.

**What it refuses.** The study writes no receipt and `check` exits 2 when it
finds two operations on one qubit in the same tick; a live wire without an
operation or idle in some tick; a two-qubit gate between non-neighbouring
sites on `2D-Grid`; a gate outside the hardware menu; a floating-point number
in the input; a code radius given as a bare number
(`verified_component_radius`) without a code or decoder receipt; outputs of
one factory batch consumed as if independent; a postselected factory that
ignores its rejection probability; a heuristic surface-code formula; a
buffer shorter than the code distance; a non-local decoder in a cluster
bound; an effective fault order below two; or eps_total above the target.

**Output.** `result` reports the integers `Q_peak`, `D_ticks`, `V_QxD`
(= Q_peak × D_ticks), `V_QxD_per_call`, `D_per_call` and `V_active` (the
qubit-ticks occupied by live wires or operations); the exact rational
strings `eps_alg`, `eps_ft_upper` and `eps_total_upper`, each with an
upward-rounded scientific form (`eps_alg_sci`, `eps_ft_sci`,
`eps_total_sci`); `target_eps`; `closed_box`, `competition_eligible`,
`uncosted` and `assumed_contracts`; and summaries of the schedule and of the
fault-tail engine.

A `multi-call-runway-adder` study (`multi_call_runway.py`), also usable on
its own, composes K consecutive additions of public addends on the
radix-CRT polynomial digit mesh of the [runway adder](RUNWAY_ADDER.md)
without decoding between calls. It checks the exact overlap of the tent
weights after K carries, the CRT capacity that prevents wrap-around over K
calls, and the shared-tick routing bound at total depth K·D.

There are no example inputs for `algorithm-cert` in `examples/`. The tests
are the runnable examples: `test_algorithm_cert.py` (a closed-box Grover
search on two qubits in a two-level Golay code, and the planted defects),
`test_multi_call_runway.py`, and `test_surface_magic_factory.py` (a
closed-box surface-code Grover pilot). From the repository root with
`PYTHONPATH=tools`:

    python3 -m unittest ftqc_compose.test_algorithm_cert ftqc_compose.test_multi_call_runway ftqc_compose.test_surface_magic_factory

A receipt is worth trusting when `verify` reproduces it from the same input
and the planted defects in these tests are refused.

### Windowed spacetime composition (`windowed-cluster`)

A computation chains lattice-surgery operations, and in a real schedule no
operation starts from a freshly reset code. A `windowed-cluster` study
(`windowed_cluster.py`) therefore does not assume an ideal syndrome reset
between adjacent operations. It cuts the space-time schedule into windows.
Each window is a commit region (ticks `c_start` to `c_end`) followed by a
buffer (ticks `b_start` to `b_end`) of `buffer_rounds` syndrome rounds, and
each window is priced as a decoding problem of its own.

The schedule check refuses, by code:

- `INVALID-WINDOWS`: a window without a unique name, an empty commit region,
  or a buffer that starts before its commit region ends;
- `OVERLAPPING-COMMIT-SLICES`: a commit region that starts before the
  previous one ends;
- `INSUFFICIENT-BUFFER`: a buffer of fewer rounds than the distance d, or a
  built circuit whose measured circuit distance is below d;
- `NON-CAUSAL-FEEDFORWARD`: a window that uses a measurement record of a
  later or unknown window, or uses it before the source window's buffer has
  ended plus `reaction_latency` ticks;
- `MISSING-LIVE-IDLE`: a live data or spectator qubit with neither an
  operation nor an idle in some tick (checked for windows that list their
  `ticks`);
- `QUBIT-COLLISION`: two operations on one qubit in one tick, or an
  operation on a qubit that is not live;
- `NON-ADJACENT-2D-GRID`: a CNOT between sites at Manhattan distance other
  than one when `connectivity` is `2D-Grid`.

The `engine` field selects how windows are priced.

**Surface codes** (`engine: "matching-peierls"`, the default) price each
window with `ftqc_decoders.matching_peierls`, in both the X and the Z sector.
After a split the measured gauge operators have random signs; the study
tracks the resulting fix-ups in the classical Pauli frame instead of applying
them as gates. That keeps every fault mode in both sectors graphlike (it
flips at most two detectors), which `matching_peierls` requires. Set
`circuit_kind` to

- `patch_pair`: one two-patch surgery window of `rounds` (at least d) merge
  rounds along `axis`;
- `zz_xx`: an L-shaped three-patch sequence, a ZZ merge followed directly by
  an XX merge with no intermediate reset (`merge_rounds` and
  `buffer_rounds`, each at least d);
- `window_sequence`: a list of `windows`, checked as above and each priced as
  a two-patch window. An adaptive window lists `branches`, one per possible
  earlier outcome, each with its own axis and rounds. Since each window's
  bound holds whatever happened before it, the total is at most the sum over
  windows of the largest branch bound in that window.

Inputs also take `distance`, `physical_p` (an exact rational string) and
`noise` (`depolarizing` or `local-stochastic`). This input checks the
three-patch sequence at d = 3 in about a second:

```json
{"kind": "windowed-cluster", "engine": "matching-peierls", "circuit_kind": "zz_xx",
 "distance": 3, "physical_p": "1/10000", "noise": "depolarizing"}
```

The result reports the circuit distance `min_d_circ`, the largest certified
spectral radius `rho_ub_max` (below one is the subthreshold condition), the
bound `ler_hi` with its exact form `ler_hi_exact`, and per-observable
details. In sweeps at p = 10⁻⁴ under depolarizing noise, two-patch surgery
first falls below 10⁻¹⁰ at d = 17 (1.973 × 10⁻¹¹), and the continuous
three-patch ZZ → XX sequence at d = 19 (5.083 × 10⁻¹²). These are sweep
results; no receipt for them is banked in `examples/`.

**qLDPC codes** (`engine: "cluster-cert"`) price an adaptive two-window
surgery on one block of `code` (`hgp8`, `bb18`, `bb54`, or any registry code). The first
window measures Z on a data slot times Z on a resource slot (or custom `operation_paulis`). The second
window, which uses the first window's record after the reaction latency (`NON-CAUSAL-FEEDFORWARD`),
reads the data slot in X or in Y depending on that record. The study checks
that each of these logical Paulis, and the X reset of the resource,
commutes with the logical operators of every spectator slot (`SPECTATOR-DISTURBED`), and optionally enforces `require_buffer_ge_d` (`buffer_rounds >= distance`, refusing `INSUFFICIENT-BUFFER`). Each window's sector-projected circuit (`sector`, `schedule`: `"flagged"`, `"bb_parallel"`, `"colored"`) is priced with
`ftqc_decoders.cluster_cert` under an explicit local decoder (`localized` / `equivariant_localized`), with optional sector-keyed `permutations` and `use_orbits=True` Burnside compression and `linear_ancilla_bridge_qubits` accounting; both Z and X sectors contribute KP tree thresholds, `het_binom` remainder bounds, and the worse adaptive branch's `convexity_total_ler_hi`.
`model_scope` is `static` (code capacity, the default) or `circuit`; `max_cluster_size` sets
the enumeration depth.

```json
{"kind": "windowed-cluster", "engine": "cluster-cert", "code": "bb18",
 "physical_p": "1/10000", "rounds": 2, "buffer_rounds": 2, "reaction_latency": 1,
 "max_cluster_size": 2,
 "decoder": {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2}}
```

Run `check` and `verify` on either input as in [INVOKE](#invoke).
`test_windowed_cluster.py` holds further inputs, including an adaptive
`window_sequence` and the refused controls.

### Closed-box surface magic factory & `algorithm-cert` engines

`surface_magic_factory.py` builds the non-Clifford resources a surface-code
algorithm consumes and bounds every error term with an all-order engine,
never with the heuristic 0.1(100p)^((d+1)/2). It is not a study kind: the
`windowed-matching-peierls` engine of `algorithm-cert` calls it, and its
functions can be called from Python.

- **Injection** (`certify_surface_t_injection`). A rotated patch of distance
  d₀ is prepared with |T⟩ on its corner qubit and the other data qubits in
  the X or Z basis by quadrant, followed by one round of nearest-neighbour
  stabilizer extraction with an explicit idle on every untouched qubit. The
  tick list is checked for grid adjacency and idles; the T gate appears in
  that check as a single-qubit placeholder. Faults that reach the corner
  before it is protected (its preparation, the T gate, its CNOTs and idles in
  that round, and the checks that contain it) are charged linearly in p. The
  memory of the patch over d₀ rounds is charged by `matching_peierls` in both
  sectors.
- **15-to-1 distillation** (`certify_surface_rm15_factory`, one or two
  stages). The output error and acceptance of each stage are the exact
  Reed–Muller formulas applied to the input error. The Clifford part of a
  stage is charged as 15 memory windows at the input distance plus five
  two-patch surgery windows and one memory window at the output distance,
  each bounded by `matching_peierls`; that Clifford error is added to the
  output error and subtracted from the acceptance.
- **8-to-CCZ** (`certify_surface_ccz_factory`). Eight single-stage 15-to-1
  outputs at distance d₁ feed the parity-checked 8-to-CCZ stage at d₂. Its
  Clifford part is charged in the same way, as eight memory windows at d₁
  and six surgery and three memory windows at d₂.

At p = 10⁻⁴ under depolarizing noise a `surface-ccz` factory with distances
(d₀, d₁, d₂) = (11, 17, 21) delivers a CCZ with error at most
3.081 × 10⁻¹³ and acceptance at least 0.9165, in 60,692 qubits and 310
ticks. Qubit and tick counts come from patch counts (see KNOWN GAPS).

Magic-state cultivation is refused. `audit_msc3_cultivation_gap` checks the
Z-flagged MSC-3 double check exactly (fault distance 3, with amplitudes in
ℚ(√2)), but the step that grows the cultivated state into a large surface
patch has no all-order bound. A factory with scheme `msc3_z_flagged` raises
`CULTIVATION-ESCAPE-GAP`.

**`windowed-matching-peierls`** is the `algorithm-cert` engine for surface
codes. Its `ft_bound` takes `distance` d; `buffer_rounds` (default d);
`clifford_windows`, each a `surface_memory`, `patch_pair` or `zz_xx` window
with `distance`, `rounds` (at least the distance) and `count`;
`surface_factories`, mapping each resource kind to scheme `surface-rm15`
(with `d0`, `d1`, `d2`, `stages`) or `surface-ccz` (with `d0`, `d1`, `d2`);
`consumed_resources`, a count per kind; and optionally a `windowed_schedule`,
checked as in `windowed-cluster`. eps_ft is the sum of count × window bound
over the Clifford windows, count × factory output error over the consumed
resources, and the retry-exhaustion probability. In closed-box mode every
consumed kind needs a `surface_factories` entry and scheduled factory boxes
that produce enough outputs, and no factory box may declare a higher
acceptance than the derived lower bound. The engine refuses a buffer or
window shorter than d (`INSUFFICIENT-BUFFER`), a `verified_component_radius`
anywhere in `ft_bound` (`UNVERIFIED-RADIUS-FORBIDDEN`), a heuristic magic
formula (`HEURISTIC-SURFACE-FORBIDDEN`) and cultivation
(`CULTIVATION-ESCAPE-GAP`).

**`windowed-cluster-cert`** is the engine for qLDPC blocks. It needs an
explicit `decoder` that `cluster_cert` accepts as local; a global decoder
such as plain BP+OSD raises `NON-LOCAL-DECODER-REFUSED`. Its cluster terms
come from a live `qldpc_study` (the adaptive surgery of `windowed-cluster`
with `engine: "cluster-cert"`) or from `certified_cluster_terms` copied from
a `phase2_qldpc_cluster_certification-1`, `phase3_qldpc_cluster_certification-1`,
or `ftqc_decoders-cluster-cert-1` receipt; a radius given any other way raises
`UNVERIFIED-RADIUS-FORBIDDEN`. Magic resources consumed by the blocks come
from `qldpc_factories`, with scheme `surface-ccz`, `surface-rm15`, or
`audited-magic-transfer` (whereas `msc3_z_flagged` is refused with `CULTIVATION-ESCAPE-GAP`), and the summary emits `resource_breakdown` (`Q_peak`, `data_qubits`, `surgery_bridge_qubits`, `factory_qubits`, `factory_share_exact`). The effective fault order is the certified cluster radius plus one.

#### In-block qLDPC & 5-block CCZ magic accounting (`inblock_factory.py`)

`inblock_factory.py` provides zero-float (`Fraction`/`int`) contracts for Pinnacle cyclic seed-port
in-block distillation (`certify_inblock_distillation_factory` wired as `pinnacle-inblock-distill` / `oratomic-5block-ccz` under `qldpc_factories` with `lowering_map.block_packing` enforcement, plus `pinnacle_magic_engine_contract`) and Oratomic five-block Mitten / cyclic-LP
transversal CCZ engines (`oratomic_five_block_ccz_contract`). Certified distillation uses exact
rational polynomials from `ftqc_magic` (`bk_15_1_3_t`, `cube_8_3_2_ccz`), refuses
`parametric_cultivation` when `strict=True` (`CULTIVATION-ESCAPE-GAP`), and enforces
single-output vs. batch correlation tags (`BATCH-CORRELATION-MISMATCH`). Passing `strict=False`
exports non-certified `parametric_cultivation_estimate` figures strictly segregated from
closed-box certificates.

#### Concatenated Quantum RS over BB (`rs_over_bb.py`, `rs_over_bb_bicycle.py`)

`rs_over_bb.py` integrates the `concat-rs-bb` engine (`ENGINE_VERSIONS["concat-rs-bb"] =
"concat-rs-bb-1"`) into `algorithm_cert.py` and `lowering_audit.py`. It composes live certified
inner Bivariate Bicycle `cluster_cert` memory and Steane-EC (`bb_steane_x`, `bb_steane_z`) window
terms with exact `Fraction` outer quantum RS Tier-1/Tier-2 bounds, finite retry-bank deadlines
(`RSBB-2`, `RSBB-3`), and closed-box magic factories (`oratomic-5block-ccz`, `surface-ccz`,
`surface-rm15`), refusing adversarial cheats `C69`--`C76` and insufficient window coverage.
`rs_over_bb_bicycle.py` implements the faithful Wills `arXiv:2605.21898v2` Mode B `s = 11` pivot
verifier with explicit pivot-qubit bandwidth pricing (`C74`). Zero IEEE-754 floats.

#### Strengthened 2D surface PPR/two-stage magic factories and pooled corridor certification

`surface_magic_factory.py` implements Theorem S1-C corner postselection
(`certify_surface_t_injection_and_growth`), exact $\mathbb{Z}[\omega]$ logical
state-vector replay and `3 x C_tiles` recycled-PPR footprint auditing
(`certify_surface_ppr_factory` across `surface-recycled-rm15-t`, `surface-bh14-2t`,
`surface-bh49-t`, `surface-cube8-ccz`, `surface-msc24-ccz`, `surface-bgm36-ccz`,
`surface-bgm48-ccz`, `surface-jvbs48-ccz`, and `surface-gprw64-2ccz`), and two-stage
CCZ pipelines (`certify_surface_two_stage_ccz_factory`: `surface-recycled-rm15-ccz`,
`surface-bh14-ccz`), alongside an explicit `CULTIVATION-ESCAPE-GAP` audit helper
(`audit_soft_cultivation_vs_surface_ppr`).

`algorithm_cert.py`, `grid_layout.py`, and `lowering_audit.py` support `retry_mode="pooled"`
with exact rational binomial tail exhaustion, mux/corridor spatial accounting and drain-tick
budgets, per-band `magic_routes` corridor verification on every pooled-factory tick band,
strict `batch_correlated` / `batch_mode` enforcement, `min_spectator_memory_windows`, and
J3 5-rate `NOISE-RATE-MISMATCH` propagation (`P0`–`P3` and `C53`–`C60`).

### Concatenated 2D-Grid Surface Codes (`concat-2d-grid-1`)

`concat_2d_grid.py` integrates `stitched_surface.py` (`[[4t^2, 2, 2t]]`),
`surface_hamming.py` (`[[15,7,3]]`, `[[31,21,3]]`, `[[63,51,3]]`), and
`yoked_surface.py` (`[[w^2, w^2-4w+2, 4]]` for `4 | w >= 4`; `yoked1d` retired
under `C66-RETIRED-YOKED1D`) with hot `surf2d` ALU workspace and pooled
`surface_magic_factory` distillation under a unified physical-tick clock
(`clock_unit == "physical_ticks"`, `ticks_per_round == 6`, zero floats, zero `ast.Div`):
- Enforces QASM3 path-coherent Toffoli depth `>= 6 * d_alu * T_dep` and
  `reaction_latency_ticks >= 6 * latency_rounds` (`C65`, `validate_concat_2d_grid_lowering`).
- Recomputes pooled corridor memory windows against `6 * corr_d` with
  `pool_drain_ticks >= 6 * min_drain`, eliminating `6x` clock inflation cleanly.
- Requires outer check distance `r_outer_check >= 2 * d_in`, exact rational
  binomial tails (`C68`), either `r_out >= 3` majority checks or `r_out = 1`
  universal Markov carryover (`st1_ub_safe`) with outer-EC-confirmed unpack (`C62`),
  and inner-patch `PatchSpan` unpack mutual exclusion (`C64`), verified by `C61`–`C68`.

### Concatenated RS-over-BB Logic Gate Certification (`concat-rs-bb-2`, `LG-1` to `LG-5`)

`rs_over_bb_gates.py` and `rs_over_bb.py` (`ENGINE_VERSIONS["concat-rs-bb"] = "concat-rs-bb-2"`) enforce
costed outer logical-gate lowerings for every strict `concat-rs-bb` submission (`C77`-`C80`):

- **Path 1 (`path1_fetch_alu`):** Cold RS-over-BB memory plus an `LG-1` Steane/Pauli-frame bridge transfer
  across `w_blk = n_outer` BB blocks (`b` surface patches charging `b * eps_surf_br`, odd `r_maj >= d_outer`
  or tie-inclusive `ceil(r_maj/2)`, fixed-deadline `RSBB-3` `bridge_bank`) into a `d_hot >= 5` rotated
  surface-code ALU priced via `matching_peierls` (`N_xfer >= N_min_xfer`).
- **Path 2 (`path2_transversal_rs`):** Transversal two-block `tcx` (`bb_tcx_r1` / `bb_tcx_r2`) and
  diagonal alternating `fold_H` (`M_sigma != I_12`) with self-dual subfield `F_{2^6}` GRS (`n_outer <= 64`)
  or CSS-verified `|Psi_CZ>` teleportation (`n_outer > 64`), two-tier `[8,1,2]_8` over `F_8[x]` RS-CCZ magic
  distillation (`K_reg >= 12 * k_outer`, mandatory cross-factory interleaving, integer `isqrt` coherent
  bound), full `T_tele >= 4*T_tcx + 4` latency, and `HS-3` spectator idle coverage for both Track W1
  (`calls = 1`) and Track W2 SIMD (`calls = 12 * k_outer`).

### Historical competition schemas and the carry pilot

The earlier algorithm-cert description above documents v1/v2 archive replay. `ftqc_algo_cert-3` adds exact arithmetic checks, lowering counts, declared causal timing and planar geometry. Run the old judge on its archived revision to reproduce its own verdict. A v3 resource ledger can certify a property of its program without proving the correspondence of every arithmetic operand to that program. A memory receipt needs a separate installation theorem for use at an active gate. An input-dependent phase changes the logical arithmetic channel even if every basis output is correct.

For the exact 8-bit CQ and QQ tasks, use the [strict channel profile](../ftqc_uncompute/GUIDE.md). For the fixed physical native CQ entry, use the [carry-output profile and checked example](RUNWAY_ADDER.md). The standard circuit route returns a logical theorem and its scope; the native profile returns a physical cost at its supplied encoded boundary. The isolated competition entry point is maintained in QMITcode/FTQC_Certificates under season1. It selects the frozen manifest and submits data to an organizer-owned image. Verify an example twice, compare deterministic inner verdicts, then compare independently reconstructed schedule and bound evidence before accepting a score.

The development [entrant-defined shift factorization](RUNWAY_ADDER.md#entrant-defined-shift-factorization-development-profile) accepts bounded per-chunk commands and compiles them into checked physical tapes.

[Standard grid decode/compute baseline and rigorous error floor](../ftqc_experimental/compose/STANDARD_DECODE_GRID.md).
For a full physical Golay lowering of fixed CQ/QQ carry entries and an explicit two-site depolarization lower bound, use the [all-to-all parity-bus obstruction](../ftqc_experimental/compose/GOLAY_CARRY_REPAIR.md). It returns a costed failure of the candidate even after ideal arithmetic is established.

The [offline Golay CCZ alternative](../ftqc_experimental/compose/GOLAY_CARRY_REPAIR.md#alternative-with-an-installed-ccz-source) measures an explicit physical resource implementation where data wires interact with magic only through transversal gates.

For physical syndrome rounds, bypassed rejected ancillas and scheduled CCZ consumption, use [clocked Golay correction and injection](../ftqc_experimental/compose/GOLAY_CLOCKED.md).

### Depth Conservation, Transversal CCZ, and Certified qLDPC Factories (`ftqc_algo_cert-4`)

`ftqc_algo_cert-4` (activated automatically when `cert_schema == "ftqc_algo_cert-4"` or `strict_v4=True`) adds three exact structural and fault-tolerance gates without altering `ftqc_algo_cert-3`:

- **QASM3 causal DAG depth, pipelining, and Window Wall (`qasm_dag.py`, `lowering_audit.py`):** `analyze_qasm3_dag` computes the exact diagonal-commuting `(T_dep, M_cond_comm)` Pareto frontier directly from the verified QASM3 source (`verify_arithmetic_qasm3(..., include_dag_summary=True)`). Schedules must satisfy `D_ticks >= D_v2(tau_op, Delta_lat, k_pipe)` with explicit space-paid pipeline buffers (`pipeline_buffer_qubits >= a_contend * (k_pipe - 1)`), anchored measurement-to-fixup dependencies (`t_meas`, `t_fix`), and per-sector Window Wall counts (`N_w >= n_blk * ceil(D_live / T_win)`).
- **Universal physical clock conservation (`lowering_audit.py`, `compat.py`):** Schedules declare `clock_unit` (`"surface_rounds"` with `clock_kappa = 6` physical ticks per round, or `"physical_ticks"` with `clock_kappa = 1`), producing `D_phys_ticks = clock_kappa * D_ticks` and `V_phys = Q_peak * D_phys_ticks`. Surface-round factories (`SURFACE_ROUND_FACTORY_SCHEMES`) embedded in physical-tick divisions must convert `unit_ticks` by `6x` (`MIXED-CLOCK-FACTORY-UNIT`).
- **Complete GF(2) transversal-CCZ verification and compiled qLDPC factories (`transversal_ccz_verify.py`, `qldpc_magic_factories.py`):** `verify_css_transversal_ccz` checks the three-tuple support-intersection IFF condition for diagonal transversal `CCZ` (including `[m,1,m]_X` fan-out and swapped 3D tricycle codes) and requires circuit-level `cluster_cert` (`t_cl >= 1`) on `oratomic-5block-ccz` and `compiled_inblock_witness` on `pinnacle-inblock-distill`. Tracks F1–F4 certify multi-block transversal-CNOT distillation (`certify_qldpc_transversal_cnot_distill`), swapped 3D tricycle CCZ + CSS surgery (`certify_qldpc_3d_tricycle_factory`), triorthogonal/GF(2^s)-trace distillation, and `soft-d3-twirled` vs `d0` corner Stage-0 seeds (`C85`–`C94` in `test_depth_and_factory_controls.py`).
- **UHR non-Clifford gadget extensions (`ftqc_uhr_gadgets`, `concat-rs-uhr`):** `algorithm_cert.py`, `rs_over_bb_gates.py`, and `qldpc_magic_factories.py` integrate `uhr-transversal-cnot-distill` (supporting `uhr_convolved_injection` Stage-0 seeds and `stage2_staged_prep`), `uhr-two-tier-rs-ccz` (supporting $6 \mid k_{\mathrm{in}}$ parallel $GF(2^6)$ GRS lanes, live Tier-1 seed verification, sound Bayes `[8,1,2]_8` postselection, and `unpack_to_inner_uhr` pricing), and `uhr-native-ccz` (`GPRW_64_6_4_2CCZ` and custom asymmetric depth-1 CCZ CSS codes with dual-sector circuit `t_cl >= 1`). See `../ftqc_uhr_gadgets/GUIDE.md`.

### Composed 2D-yoked surface storage cards (`concat-yoked2d`, `uhr-ftqc-concat-card-v1`)

`yoke_bus.py` builds the merged code of a Litinski-bus product measurement on grid connectivity.
`build_bus_code(d, patch_origins, bus_cells, axis)` merges rotated distance-d patches (global
checkerboard, patch origins of even parity) with a routing region. A Z-product bus abuts the
patches' X-type (horizontal) boundaries and is itself bounded by Z-type edges; an X-product bus
is the transpose. Bus cells that no check of the other type covers are trimmed until none remain;
otherwise a convex bus corner leaves a weight-one logical. `linear_yoke_bus(w, d, axis)` places the
patches in a line. `array_yoke_bus(w, d, axis, line, index)` works on the fixed w x w array of
`array_layout`, with row, col, bicol and birow checks matching `yoked_surface.build_2d_yoked_code`.
A strip cut along the hook direction is 2d-1 thick (`strip`). At thickness d, the merged code
distance is d but the circuit distance drops to 2: the bus distance is the length of the
hook-aligned cut. `audit_yoke_bus` checks commutation and k = w-1. It checks that the product is
measured and that no proper sub-product (in particular no pair Zbar_1 Zbar_2) is measured, and it
returns the merged distance from `ftqc_codes.minweight`. `merged_tuple` returns
`(n_merged, hx_merged, hz_merged, target_ops)`, and `surgery_layers` gives the
`compile_three_stage_surgery` overrides.

`concat_card.py`:

- **`build_yoke_check_context`** compiles the ERR-5 check super-instance: `r_ext` rounds on each
  side, `r_pad` Downgrade A padding, and `r_merge >= 2 d_in`. A smaller `r_merge` is refused with
  `C62-HOOK-DISTANCE-VIOLATION`. Every patch logical is an observable: the outcome, the w-1
  surviving logicals and, in the axis readout, the product at readout.
- **`build_patch_window_context`** builds the padded whole-stretch memory window.
- **`peierls_price`** extracts the contract DEM by exact backward sweep. Each observable gets one
  `matching_peierls` certificate in its own sector, and the bound is their exact sum. Non-graphlike
  projections and the Bernoulli MGF under local-stochastic noise are refused.
- **`yoked_epoch_bound`** is ERR-5. `c2(4) = 90` by enumeration, and the closed form holds for
  4 | w >= 8; with `tie_coins="fixed"` it uses C(w^2, 2).
- **`export_yoked2d_card`** writes `card.json`, the competition-format circuits, the witnesses,
  `schedule/epoch.json.gz` and `receipt.json`, with stage timings in nanoseconds. Each array family
  is priced on its index-0 member, since translates are isomorphic.

The CLI is `python3 -m ftqc_compose.concat_card export|time ...`. `stim_oracle_yoked.py` is the
uncertified Stim and PyMatching epoch oracle; it needs `uv run --with stim --with pymatching
--with numpy`. At w=4, d=3 and p=1e-3 the Peierls component bounds saturate, so the card's
bound is 1.

**Not for competition cards:** the competition referee refuses
`export_yoked2d_card` bundles. They predate the referee schema, carry Peierls components, hash a
digest structure the referee does not compute, and hash gzip bytes. Use `yoked2d_card.py`, below.
`export_yoked2d_card` stays for the archived Peierls bundles and the `concat_card export` CLI.

#### Composed 2D-yoked cards from sampled component cards (`yoked2d_card.py`)

**What it does.** `export_yoked2d_composed_card(out_dir, *, w, d_in, contract, mem_card_dir,
check_card_dirs={"X": ..., "Z": ...}, epochs=1, r_out=1, memory_windows=None,
decode_delay_ticks=None, tie_coins="uniform", card_id=None, physical_qubits=None,
bootloops_commit="unknown")` writes a `uhr-ftqc-concat-card-v1` bundle (`card.json`,
`schedule/epoch.json`, `receipt.json`) in the format the competition referee
(`verifier/concat_card.py`) accepts. The outer code is css_gf2 `[[w^2, w^2-4w+2, 4]]`, 4 | w, with
hard decoding and the ERR-5 abstaining decoder rule. Three components are bound by card digest:
a surface `MEM` card (k = 1, `d_window = d_in`) and the X and Z yoke-check `PPM_IN` cards from
`export_yoke_check_card` (k >= w). There are no Peierls components. `read_component_card`
recomputes each component's digest, without the referee, and refuses an uncertified primitive, a
wrong role, contract or sector, and a component without a matching `receipt.json`.

The epoch is `r_out` repetitions of four abutting layers (X rows, X columns, Z bi-columns,
Z bi-rows). Each layer partitions the patches and runs its w checks in parallel, one PPM_IN window
each. A memory block of L MEM windows follows, so eps_I = 0 and eps_B = L p_MEM. **Epoch rule:**
L is the smallest integer >= max(1, ceil(decode_delay / D_MEM)) that minimises the exact rate
B_ep(L) / E(L), with E(L) = T_check + L D_MEM. The decode delay defaults to the contract's
reaction latency. The rate is strictly quasiconvex, so `choose_memory_windows` uses exponential
then binary search. The bound is ERR-5 in exact Fractions (`concat_card.yoked_epoch_bound`), with
eps_chk = max(p_X, p_Z). The card carries upward-rounded decimals and the referee's term names
`check`, `static_pair`, `static_triple` and `idle`. `IO` is 1 and not priced.

The digest is the referee's §3a structure, `{"card", "files_hashes", "component_digests"}`,
computed by `rs_concat_card.concat_card_digest`. The schedule is canonical JSON with no compressed
bytes, and no written file contains a timestamp or timing, so two exports with the same inputs are
byte-identical.

**When to reach for it.** For any 2D-yoked storage card meant for the competition referee. For the
analytic Peierls route (archived, refused by the referee) use `concat_card.export_yoked2d_card`.
For RS over gross use `rs_concat_card.py`.

**What its output means.** `certified_error.MEM` is an upper bound on outer failure over `epochs`
epochs of the module. It is conditional on H1 inner containment, on each yoke-check card pricing
every check of its sector, and on parallel layers using disjoint buses (`conditional_on`). The tier
is the components' tier: anchored components give an anchored (model) card. **A MEM of 1 is a
vacuous bound, not a failure.** `receipt.json` holds the exact Fractions, the per logical
qubit-round rate and the epoch-rule probe. The probe holds the rate at L-1, L and L+1.

**Believe it when.** `test_yoked2d_card.py` passes on the w = 4, d_in = 3 grid fixture: the referee
accepts the card through checks 1-5, its exact bound equals the exporter's Fraction, the digests
are equal, two exports are byte-identical, and planted corruptions are refused. The plants are an
understated eps_chk, a component re-certified higher and an edited schedule byte. Each real card
should be assembled and then checked by the referee in the same way, repeating the parity and
determinism checks.

### Composed RS-over-gross storage cards (`concat-rs-over-gross`, `uhr-ftqc-concat-card-v1`)

`rs_concat_card.py` exports a `grs_qudit` concat card: an `m x n` grid of gross blocks whose
`m-2` data rows each hold one `[[n, n-2(d-1), d]]` GRS codeword over GF(2^11) (`t^11+t^2+1`), with
`11 (m-2) (n-2(d-1))` logical qubits. The card certifies `MEM` per outer round of the module.
`IO` is carried as the trivial value 1 and marked "not priced".

- **`grs_outer_spec`** sets `v_x = 1` and the standard dual multipliers `v_z`. It uses a Cauchy
  `beta_hat` (`M x (d-1)`, every square minor nonzero) and the normal self-dual basis generated
  by 97. The card never fixes `nu`: the referee draws it after the freeze.
- **`rs_round_schedule`** is the frozen generator. It emits the referee's `rs_over_gross` event
  lists for one outer round of one codeword:
  - the static part: the block's 6 tau_ZZ of teleports, then idle for the worst-case rounds of
    the other `m-3` data rows;
  - per sector, `L = d-1+M` serial checks. Each check has a cat slot of `T` tries while every
    block idles, then one qudit XX/ZZ consumption per block.

  Combination checks and their cats follow the last regular consumption (H-sep, H-late). The
  duration is the capped worst case `D = (m-2)(6 tau_ZZ + R_cap (A_X + A_Z))`. Each pricing
  role (`idle`, `zz`, `teleport`, `cat`) maps to component indices and window counts, so the same
  generator serves placeholder rates and bound competition cards. One [W] cycle is one contract
  round, so tau_Meas is 90 ticks.
- **`rs_fallback_bound`** is the exact ERR-7 referee fallback per outer round per block:
  - RS-A instance-cover space term with one chain `H` per sector;
  - cat-exhaustion and round-exhaustion tails;
  - the time-like term, either nu-mixed `T_att^nu` (`mixing=True`) or Tier 1 `B2 + B1`.

  Cat slots price `eps_try / (1 - eps_try)` with a flat weight tail. `cat_tail="claim4"` gives
  the [W] Claim 4 tails instead; that value is informational and not referee-recomputable.
- **`choose_caps`** picks `(T, R_cap)` minimising the uncapped module `eps_MEM` times `D`.
- **`export_rs_card`** writes `card.json`, `schedule/round.json` and `receipt.json`. It also
  writes `declared_components/*.json` stubs for component cards that do not exist yet. The digest
  uses the referee's convention. A missing component price leaves `MEM = "1"`; for a would-be
  price, call `rs_fallback_bound` with the prices directly.

At [W]'s Table 3 rates the referee fallback is vacuous (`MEM = 1`). The flat cat tail puts the
first-order cat failure probability into the space term once per cat slot.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root.

The [native CQ-Add-8 profile](RUNWAY_ADDER.md#eight-bit-public-addition-with-an-overflow-output) checks a fixed nine-bit embedding, explicit square-grid tape and unconditional flagged output bound. See its guide for the two executable examples and acceptance criteria.

For strict macro-box 2D schedules the grid validator covers every tick of each active or factory box with the union of the supplied tick bands. A coverage failure reports the first missing tick. Temporal coverage alone does not assign a physical implementation to an arithmetic operand. Run `python3 -m unittest ftqc_compose.test_grid_layout` with `tools` on the Python path.

## Modules

Modules marked "(construction-specific)" serve one named code or circuit. The others are general.

- `__main__.py`: the `check` and `verify` commands, receipt writing and replay.
- `addressable_magic.py`: addressable high-rate QEC logical-T delivery, occupied-slot swap, and batch correlation checks.
- `algorithm_cert.py`: certifies qubits, ticks and total error of a whole algorithm (`algorithm-cert`).
- `bicycle_install.py`: (construction-specific) install the signed pivot protocol on BB144 and named external CSS source blocks.
- `bicycle_price.py`: (construction-specific) exact full-attempt pricing with independent named physical record faults.
- `bicycle_probe.py`: (construction-specific) independent full-pulse Clifford probes of the adaptive factory.
- `closure.py`: two-level failure bound from the noise condition alone.
- `concat_2d_grid.py`: concatenated surface-code storage on a planar grid (`concat-2d-grid-1`).
- `concat_card.py`: (construction-specific) storage cards for the 2D-yoked surface code, analytic version, with the `export` and `time` commands.
- `contracts.py`: typed, ordered-bundle composition for accepted diagonal-Pauli branches.
- `convolved_seed.py`: checks convolved parallel magic seeds and prices their ports.
- `distill.py`: correcting 15-to-1 magic-state preparation (He et al., Proposition 7.9).
- `filter_models.py`: small exact models against which the filter calculus is tested.
- `filters.py`: filter calculus: what an accepted purification tree delivers, with conditioning on acceptance.
- `filters_ls.py`: filter calculus under local-stochastic noise: weights of covers in place of probabilities.
- `grid_layout.py`: checks a planar floorplan, its surgery seams and its magic-state routes.
- `gross_residual.py`: (construction-specific) leftover Pauli errors after a logical Z measurement on the gross code.
- `hgp.py`: (construction-specific) accepted diagonal-Pauli contract for the shipped eight-qubit HGP instrument.
- `highrate_chain.py`: the full chain on LP(6,2), from code to composed contract
- `inblock_factory.py`: magic-factory accounting for in-block distillation and the five-block CCZ design.
- `injection_batch.py`: exact accepted batch distributions and an ideal logical S consumer.
- `insitu.py`: (construction-specific) replay native inputs before contracting their joint law through RM15.
- `level.py`: level reduction of a circuit of gadgets (He, Nguyen and Pattison, Theorem 4.11).
- `logical_t.py`: compose a correcting RM15 source with an encoded adaptive T instrument.
- `lowering_audit.py`: checks that a schedule is causal and covers every logical operation.
- `magic_batch.py`: ideal diagonal injection with a shared source-acceptance event and ordered ports.
- `magic_correlations.py`: finite joint-mask propagation for ideal CCZ twirls and independent batches.
- `magic_factories_physical.py`: physical magic-state and AND factories built from the circuit up, for error rates up to 10⁻⁴.
- `magic_handoff.py`: join a replayed source, a physical CSS transfer and the native T instrument.
- `multi_call_runway.py`: (construction-specific) adder that chains several calls of the runway construction.
- `pivot.py`: (construction-specific) signed branches of one published pivot measurement (Xu et al., Fig. 4b).
- `qldpc_magic_factories.py`: magic-state factories on high-rate codes.
- `regions.py`: dominant failure mechanisms of a bad-support family under several noise rates.
- `renorm.py`: multivariate renormalization contraction and universal threshold certificates.
- `rs_concat_card.py`: (construction-specific) storage cards for a Reed-Solomon code over gross-code blocks.
- `rs_over_bb.py`: (construction-specific) fault-tolerance bound for a Reed-Solomon code over bivariate bicycle blocks.
- `rs_over_bb_bicycle.py`: (construction-specific) the same code with an eleven-step pivot syndrome measurement.
- `rs_over_bb_gates.py`: (construction-specific) logic gates on a Reed-Solomon code over bivariate bicycle blocks.
- `runway_adder.py`: (construction-specific) complete addition of a known number using independent polynomial meshes; also a command with `--verify`.
- `runway_audit.py`: (construction-specific) independent coherent-lift, circuit census, and paired-copy moment audit.
- `runway_symbols.py`: symbol fault bound on cyclic meshes
- `schedule_checks.py`: schedule causality and the logical counts a program requires
- `slot_checks.py`: checks of one part of an algorithm certificate: logical checks, macro boxes and factory slots
- `stim_oracle_yoked.py`: (construction-specific) Stim sampling check of the 2D-yoked card; not a certified path (needs Stim and PyMatching).
- `stitched_surface.py`: (construction-specific) circuits and error bound for the [[4t², 2, 2t]] stitched surface code.
- `stochastic.py`: exact arithmetic for the uniform local-stochastic subset condition.
- `supports.py`: antichains represent upward-closed bad events on named physical locations.
- `surface_hamming.py`: (construction-specific) Hamming outer code over rotated surface patches, bounded to all orders.
- `surface_magic_factory.py`: analytic error, size and time of surface-code T, CCZ and AND factories.
- `surgery.py`: a checked accepted-Pauli leaf for a standalone or placed projective measurement.
- `syndrome.py`: upper bounds for XOR syndromes under a local-stochastic support law.
- `tails.py`: tail bounds over fault cones: how likely a decoding event is to see too many dirty coordinates.
- `volumes.py`: volume of a schedule: expected physical fault locations, from counts and ancilla costs.
- `windowed_cluster.py`: lattice surgery split into decoding windows, for surface and high-rate codes (`windowed-cluster`).
- `yoke_bus.py`: (construction-specific) merged code for measuring a check across a row of patches.
- `yoked2d_card.py`: (construction-specific) storage cards for the 2D-yoked surface code, built from sampled component cards.
- `yoked_surface.py`: (construction-specific) 2D-yoked surface outer codes [[w², w² - 4w + 2, 4]], bounded to all orders.
