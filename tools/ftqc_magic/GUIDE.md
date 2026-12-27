# ftqc_magic: guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc_magic` checks magic-state factories exactly and writes the result as a
receipt that can be replayed.

- For a distillation factory of T, CS, CCZ or CCCZ states it computes the target
  action, the distance, and the acceptance and output error as exact
  polynomials in the input error rate.
- It finds and replays schedules that measure and reset check qubits, so a
  factory runs on fewer active qubits.
- It simulates T checks in cultivation circuits with the Clifford errors that
  Pauli faults create, and reports the true |T⟩ fault distance.
- It checks qLDPC CCZ factories, mid-circuit escape rules, and pipelines that
  feed one stage into the next.
- It replays physical preparations and readouts of the published SOFT
  cultivation circuits.
- It evaluates noisy circuits with one transversal layer of physical T gates, up to
  delivery into surface-code patches (Python only, no receipt; see
  [below](#physical-transversal-t-sources)).

Each output carries a correlation mode, which says whether a consumer may treat
several outputs as independent.

## When to use it

Use it when a resource estimate depends on the distance, error, acceptance or
active-qubit count of a factory, or when a cultivation schedule was tested only
with |S⟩ in place of |T⟩.

Use a neighbour instead in these cases:

| Case | Package |
|---|---|
| Borrowed-identity, catalytic or malleable factories, or their surface-code compilation | `ftqc_borrowed_id` |
| Discrete-time L-PPM schedules for a factory | `ftqc_lppm.factories`; `ftqc_lppm.msd` for searches over qLDPC and Reed-Muller families |
| A factory error bound that includes noisy Cliffords on surface-code patches | `ftqc_compose.surface_magic_factory` |
| Transversal CCZ or two-tier factories on ultra-high-rate blocks | `ftqc_uhr_gadgets` |
| Moving an accepted state into an encoded block | `ftqc_gadgets` (`magic-transfer`) |
| Uncomputation and cleanup in the arithmetic that consumes the states | `ftqc_uncompute` |

## What the output means

`check` writes a `ftqc_magic-receipt-1` JSON file. Its `contract` holds:

- `distance`: the smallest number of faulty inputs that gives an accepted wrong
  output. For a pipeline this is the product of the stage distances, which is
  bookkeeping and not a circuit distance.
- `input_error_rate`, `acceptance_lower`, `conditional_infidelity_upper` and
  `unnormalized_failure_upper`: probabilities, as exact fractions with outward
  rounded decimals in the `_dec` fields.
- `active_qubits` and `total_wires`: qubits after and before recycling.
- `expected_wire_ticks_per_output_upper`: wires times ticks, per accepted output.
- `correlation_mode`: `INDEPENDENT_SINGLE`, `BATCH_CORRELATED` or
  `CATALYST_POISONED`.
- `premises`: the assumptions. Distillation Cliffords are ideal.

There is no graded verdict. A command either succeeds with exit code 0 or
refuses with exit code 2. A refusal of a named hazard is JSON on stderr with
`code`, `detail` and usually a `witness`; malformed input gives a plain message.
`python3 -m ftqc verify` reports `EXACT` or `CLAIM-EQUIVALENT` for a
`ftqc_magic-receipt-1` file and needs `--spec`.

`verify` recomputes `kind`, `contract`, `optimality_gap` and `exports`. It does
not compare `details`, so do not quote a number from `details` on the strength
of a verified receipt. `python3 -m ftqc verify --mode exact` does compare it. The SOFT receipts are compared in full.

## Before you believe it

The known answer is the Bravyi-Haah 49-to-1 factory: distance 5, leading error
1411p⁵, 5 active qubits out of 14 wires. From the repository root:

```sh
export PYTHONPATH="$PWD/tools"
spec=tools/ftqc_magic/examples/bh49_recycled_5qubits.json
python3 -m ftqc_magic check "$spec" -o /tmp/bh49.json
python3 -m ftqc_magic verify "$spec" /tmp/bh49.json
python3 -m ftqc verify /tmp/bh49.json --spec "$spec"
```

The self-test includes planted failures and code mutations that must be caught:

```sh
python3 tools/ftqc_magic/selftest.py
```

It takes about 5 seconds and needs only Python. A replay uses the same code that
made the receipt. For a check that does not, `cultivate --external` compares with
Stim, and `recycle --lrat` produces a no-go proof with CaDiCaL that is checked by
`ftqc_codes.lrat`. Both need the external tool.

The transversal-T modules have two batteries of their own, about 20 s and 30 s:

```sh
python3 run_selftests.py ftqc_magic/transversal ftqc_magic/transversal_delivery
```

Both need NumPy. Tests that need Stim and PyMatching skip by name without them.

## Usage

KIND: package (Python standard library for the default tier; no
floating-point literals, except in the three sampling modules
`transversal_encoders.py`, `transversal_delivery.py` and `transversal_multi.py`,
which no receipt code imports; optional `cadical` for live LRAT proofs and `stim`
for cross-checks; NumPy for the `soft-d3` and `soft-surface` kinds and for the
transversal-T modules; Stim and PyMatching for delivery sampling). Exact arithmetic: `rings.py` (Z[√2], Q(√2), Z[ω₈],
polynomials over Q), `ir.py` (phase-polynomial targets). Factories:
`matrix.py` (binary and PPR), `galois.py` (GF(2^s) trace codes), `limits.py`
(non-triorthogonal codes, lower bounds), `recycle.py` and `search.py`
(check-qubit recycling), `catalog.py`. Cultivation and escape: `cultivate.py`,
`caliper.py`. qLDPC factories: `qldpc_factory.py`. Composition:
`pipeline.py`, `delivery.py`, `action_program.py`, `insitu.py`, `staged.py`,
`bridges/`. Physical transversal-T sources: `transversal_*.py`. `certify.py`, `cli.py`, `selftest.py`, `examples/`. Battery
class: selftest.

### PURPOSE

Exact statements about magic-state factories and the pipelines that combine
them, as `ftqc_magic-receipt-1` receipts, and the correlation rules that decide
whether their outputs may be used as independent.

- **Distillation.** For binary, PPR, GF(2^s)-trace and non-triorthogonal
  (signed stabilizer over Z[ω₈]) factories of T, CS, CCZ, CCZ^m and CCCZ: the
  target action, the distance, the exact acceptance and output error as
  polynomials in the input error rate (by dynamic programming over syndromes
  and cosets), the leading coefficient, and lower bounds on the number of
  inputs where known. Example: Bravyi–Haah 49-to-1, distance 5, 1411p⁵.
- **Check-qubit recycling.** Schedules that measure and reset check qubits in
  the middle of the circuit, with a replay of the physical qubit pool; for
  example 49-to-1 on 5 active qubits instead of 14. Optional LRAT proofs that
  fewer qubits are impossible for small cases.
- **Cultivation.** An exact simulation of the Clifford errors
  H± = (X ± Y)/√2 that arise when Pauli faults cross T checks, in time O(n³),
  which gives the |T⟩ fault distance d_T of a check schedule and the counts of
  malignant fault sets, beside the |S⟩-proxy distance d_S that a stabilizer
  simulation would report.
- **Escape stages.** Worst-case complementary gaps across open future
  boundaries of a matching graph (Caliper), cross-checked with the Blossom
  decoder of `ftqc_decoders`, and the expected volume of adaptive escape.
- **qLDPC CCZ factories.** Chain-complex checks of 3D tricycle and 4D
  quadcycle constructions, metacheck repair through `ftqc_decoders`, and the
  fan-out condition that keeps a transversal CCZ from halving the circuit
  distance.
- **Pipelines.** Stages composed with outward rounding, catalysed C2T
  conversion checked exactly over Z[ω₈], and contracts with a correlation mode
  (`INDEPENDENT_SINGLE`, `BATCH_CORRELATED`, `CATALYST_POISONED`) exported to
  `ftqc_compose`, `ftqc_extractors` and `ftqc_uncompute`.

### SCOPE

The distillation model is the standard one: independent Z-type errors of rate
p on the input T rotations, and ideal Clifford checks with postselection on
all +1 outcomes. Cultivation is analysed on its final check subcircuit with an
ideal encoded [[7,1,3]] |T⟩ input and depolarizing circuit noise on every
gate, preparation, idle and measurement. A pipeline feeds each stage's
conditional output error into the next as its input rate; a stage laid out
on surface-code patches adds a heuristic error per rotation (see KNOWN
GAPS). Surface-code factories priced to all orders, as closed-box
`algorithm-cert` requires, are built in `ftqc_compose` (see
[below](#closed-box-surface-factories-and-the-cultivation-gap)). Each receipt
lists its premises.

### USE-WHEN

- A factory's distance, leading error, acceptance or active-qubit count is an
  input to a resource argument and should be checked exactly.
- A cultivation schedule should be checked for Clifford-hook degradation
  (d_T < d_S) that a stabilizer simulation of |S⟩ misses.
- Factory outputs are consumed downstream and the consumer must know whether
  they are independent, batch-correlated or tied to a catalyst.

### NOT-FOR

- Circuit-level noise inside distillation Cliffords: the model treats them as
  ideal. For one block with one physical T layer, use the modules under
  [Physical transversal-T sources](#physical-transversal-t-sources).
- Threshold-scale sampling of memories or escape stages: use
  `ftqc_decoders` with Stim or sinter and supply the resulting rate.
- Logical arithmetic cleanup: use `ftqc_uncompute`, fed by the pricing record
  this package exports.
- Closed-box surface-code factories for `algorithm-cert`: use
  `ftqc_compose.surface_magic_factory` (schemes `surface-rm15` and
  `surface-ccz`), which prices every patch with `matching_peierls`.

### INVOKE

From the BootLoops root with `export PYTHONPATH="$PWD/tools"`:

    python3 -m ftqc_magic check SPEC.json -o receipt.json
    python3 -m ftqc_magic verify SPEC.json receipt.json
    python3 -m ftqc_magic recycle --factory bh_49_1_5_t [--lrat]
    python3 -m ftqc_magic cultivate --variant msc3_z_flagged --p 1/1000 [--external]
    python3 -m ftqc_magic catalog
    python3 -m ftqc_magic suggest --target CCZ --p 1/1000 --infidelity 1/1000000000
    python3 -m ftqc_magic switched-source STUDY.json

`pipeline` is an alias for `check` on a multi-stage spec. Exit codes: 0 ok;
2 refusal, which covers malformed input, a receipt that does not replay, and a
named hazard such as `UNFLAGGED-CULTIVATION-HOOK-DEGRADATION` (the refusal is
written to stderr as JSON).

### INPUTS

A spec is a JSON object with `kind` and the physical rate `p_phys` as an exact
string (`"1/1000"`). Kinds: `factory` (a binary or PPR factory, by `catalog`
name or by `output_rows` and `check_rows`, optionally with `recycle`), `signed_stabilizer`,
`cultivation`, `qldpc`, and `pipeline` (the default), whose `stages` are of
kind `raw`, `cultivation`, `distillation`, `qldpc` or `catalyzed_c2t`. The
kinds `rm15-action` and `insitu-rm15` are replayed through `ftqc_compose`. The
kinds `soft-reference`, `soft-d5-point`, `soft-d3` and `soft-surface` are
described under [SOFT ideal terminal readout](#soft-ideal-terminal-readout) and
[Physical SOFT preparations](#physical-soft-preparations); the last two need
NumPy. `verify` also accepts a `switched-source` study.
The files in `examples/` show each form.

### OUTPUTS

`ftqc_magic-receipt-1`: `schema`, `kind`, `spec_sha256`, `source_sha256` (a
hash of the package's Python sources), `contract` (target, distance,
active and total qubits, correlation mode, exact and decimal
`acceptance_lower`, `conditional_infidelity_upper`,
`unnormalized_failure_upper`, `expected_wire_ticks_per_output_upper`,
`premises`), `optimality_gap` where a lower bound is known, `exports` for the
sibling tools, and stage `details`. `python3 -m ftqc verify RECEIPT --spec SPEC`
also verifies `ftqc_magic-receipt-1` receipts; it compares `source_sha256` and
`details` only with `--mode exact`. `python3 -m ftqc render RECEIPT` draws one as SVG. The other kinds write their own schemas, which `ftqc verify`
refuses. Use `python3 -m ftqc_magic verify SPEC RECEIPT` for
`ftqc-soft-reference-1`, `ftqc-soft-d3-1`, `ftqc-soft-surface-2`,
`ftqc-soft-d5-point-1`, `ftqc_magic-switched-source-1` and
`ftqc-magic-insitu-rm15-1`.

### GATES

`python3 tools/ftqc_magic/selftest.py` followed by
`python3 -m unittest ftqc_magic.test_action_program ftqc_magic.test_soft_reference ftqc_magic.test_soft_factory`:
11 legs in about 5 s without CaDiCaL or Stim, then 8 unit tests, of which 2 skip
without NumPy.

- `L0` no floats or complex numbers outside the three sampling modules and the
  transversal-T tests, no import of a sampling module by any other module, and
  replay of the banked example receipts.
- `L1` exact rings, outward rounding, Clifford-orbit matching of targets.
- `L2` landmark binary and PPR factories, borrowed-identity transforms,
  parity lift, puncturing, GF(2^s) trace binarization, 3-twirl.
- `L3` Z[ω₈] collapse on the [[9,1,2]] 9-to-1 factory (acceptance 1/128,
  error 27/2 p²) and others, lower bounds on n.
- `L4` recycling of 15-to-1 (5 → 4) and 49-to-1 (14 → 5); banked LRAT no-go
  proofs re-checked with `ftqc_codes.lrat`.
- `L5` cultivation: unflagged MSC-3 has d_T = 2 with four malignant weight-2
  sets against d_S = 3; Z-flagged and two-round variants have d_T = 3.
- `L6` Caliper gaps and escape volume; tricycle and quadcycle checks.
- `L7` C2T, pipelines, `suggest`, bridges, CLI round trip.
- `L8` block triorthogonal codes.
- `N1–N6` the hazards below are refused; `M1–M4` four code mutations are
  caught.

The batteries `ftqc_magic/transversal` and `ftqc_magic/transversal_delivery` run the
unit tests of the transversal-T modules: known answers, dense and sparse
state-vector comparison, a comparison with Stim's error model, and planted defects.

### FOOTGUNS

1. **Clifford-hook degradation** (`UNFLAGGED-CULTIVATION-HOOK-DEGRADATION`).
   A Pauli fault halfway through a transversal T check becomes H±, which can
   spread into an undetected weight-2 logical error on |T⟩ even when the |S⟩
   proxy has distance 3. `check` refuses a schedule whose d_T is below the
   `claimed_t_distance` in the spec. Without that field, and in the `cultivate`
   command, which has no such option, the lower d_T is only reported and the
   exit code is 0.
2. **Catalyst poisoning** (`CATALYST-POISONING-HAZARD`). C2T and phase
   catalysis reuse a catalyst; one error on it flips every later output.
   `CATALYST_POISONED` contracts are terminal.
3. **Batch correlation** (`MULTI-OUTPUT-CORRELATION-HAZARD`). Outputs of one
   accepted block of a multi-output factory share Z errors. Downstream use as
   independent needs `interleaving="distinct_instances"` or `"joint_3twirl"`.
4. **Depth-2 transversal CCZ** (`DEPTH2-TRANSVERSAL-CCZ-HALVING`) on tricycle
   codes without the d = 2 fan-out layer halves the circuit distance.
5. **Open boundaries** (`OPEN-BOUNDARY-NAIVE-GAP-HAZARD`). A terminal gap
   evaluated mid-circuit ignores defects on open future boundaries.
6. Receipts bind the package source hash: any code change invalidates old
   receipts, which must be reissued with `check` (`verify
   --ignore-source-sha` skips this check).

### KNOWN GAPS

- **Ideal Cliffords in distillation.** Factory error polynomials count only
  input errors. Faults in the Clifford checks are not modelled.
- **Heuristic surface-code error in pipelines.** A stage with `litinski`
  patch sizes adds 0.1·(100p)^((d+1)/2) per rotation to its input rate
  (`pipeline.LitinskiBlockSpec.topological_error_per_ppr`), a scaling formula
  that is not derived or certified here. This affects the example
  `flagged_cultivation_caliper_15to1.json`. Closed-box `algorithm-cert` in
  `ftqc_compose` refuses heuristic surface-code formulas; the surface
  factories of `ftqc_compose.surface_magic_factory` replace them (see
  [below](#closed-box-surface-factories-and-the-cultivation-gap)).
- **Pipeline distance is a product** of stage distances, a bookkeeping value
  rather than a proved circuit distance.
- **Supplied probabilities.** Caliper continuation and terminal acceptance
  probabilities are inputs; they enter the expected cost.
- **Cultivation acceptance.** The acceptance lower bound is 1 − Lp for L
  locations (Bernoulli). When Lp ≥ 1 the code substitutes a floor of 10⁻⁹,
  which is not a proven lower bound (the true acceptance can be smaller); do
  not use cultivation receipts in that regime.
- **Cultivation is a subcircuit.** The injection and growth stages before the
  final checks are not simulated; the encoded input is ideal. The escape from
  the cultivated state to a large surface-code patch has no all-order bound,
  so closed-box `algorithm-cert` refuses `msc3_z_flagged` cultivation
  (`CULTIVATION-ESCAPE-GAP`).
- `suggest` searches the built-in catalog under these models; its "optimal"
  pipelines are optimal only within them.

### Delivery to encoded consumers

Use `ftqc_magic.delivery.read_delivery(spec, receipt)` for a strict replay
with normalized phases, ordered state groups, Clifford corrections,
acceptance, correlations and rational resource bounds. For binary producers
the two mask tables give the joint mass with acceptance and its conditional
law. Other supported producers can carry a state bound alone. Cost per
batch, per grouped quantum state and per native output are recorded
separately. For example, a binary CCZ can have three native output wires
but only one deliverable three-qubit state. Strict v1 receipts bind the
producer Python sources. To use a spec checked under another source revision,
reissue its receipt with `python3 -m ftqc_magic check`.

The [in-situ BB144 factory guide](../ftqc_extractors/BICYCLE_FACTORY.md)
covers injection batch replay, RM15 input assignment, signed native pivot
measurements, physical scheduling and full-attempt pricing.

### Code automorphisms

Use `check` and `verify` with a `rm15-action` specification containing a code, a signed action receipt and five ordered logical destination `slots`. Replay transports the prepare-plus axes, all 15 signed Pauli rotations, the four postselection axes and the output X and Z into that frame. The exponent applies to the signed axis. Use the installed Gross factory (`bb144-rm15` in `ftqc_compose`) for physical timing and source quality. See [code automorphisms](../FTQC.md#code-automorphisms).

`switched-source STUDY` applies the staged switched T of `ftqc_compose` to a fresh ideal encoded |+⟩ and reports a unit-yield source with the conditional infidelity bound of that model; see the [staged logical gate guide](../ftqc_gadgets/STAGED.md).

### Closed-box surface factories and the cultivation gap

The pipeline composer of this package prices surface-code patches with the
heuristic formula above. For algorithm certificates that must hold to all
orders, `ftqc_compose.surface_magic_factory` builds factories without it.
It certifies an explicit corner injection of |T⟩ on the 2D grid, with idles on
every untouched qubit, then feeds the injected states through 15-to-1
Reed–Muller distillation (`surface-rm15`) and, for CCZ, an 8-to-CCZ stage
(`surface-ccz`). Every memory and surgery patch in each stage is priced with
`matching_peierls` from `ftqc_decoders`. At p = 10⁻⁴ (depolarizing), a
`surface-ccz` factory with distances (11, 17, 21) delivers a CCZ with error at
most 3.081 × 10⁻¹³ and acceptance at least 0.9165, in 60,692 qubits and 310
ticks. See the
[compose guide](../ftqc_compose/GUIDE.md#closed-box-surface-magic-factory--algorithm-cert-engines).

Magic-state cultivation cannot yet be used this way. `cultivate` proves
d_T = 3 exactly, in Q(√2), for the postselected double-check subcircuit of
`msc3_z_flagged`, but the following escape to a distance-d₂ surface patch has
no all-order Peierls bound: the Caliper and Stim estimates rest on sampling
or on unproved graph expansion. Closed-box `algorithm-cert` therefore refuses
an `msc3_z_flagged` factory with `CULTIVATION-ESCAPE-GAP`
(`ftqc_compose.surface_magic_factory.audit_msc3_cultivation_gap`).

For high-rate qLDPC in-block distillation and five-block Mitten / cyclic-LP CCZ
accounting (with explicit `CULTIVATION-ESCAPE-GAP` and `BATCH-CORRELATION-MISMATCH`
enforcement without modifying `ftqc_magic` SHA-pinned receipts), see
[`ftqc_compose/inblock_factory.py`](../ftqc_compose/GUIDE.md#in-block-qldpc--5-block-ccz-magic-accounting-inblock_factorypy).

### Physical transversal-T sources

These modules treat a code block that holds |+⟩ on its outputs, gets one tick of
physical T or T† on every qubit, and hands its outputs to other wires or patches.
Clifford gates, idles, resets and measurements are noisy, so a result here is a
statement about a circuit and not about the ideal-Clifford model above. They are
Python only: no `check` kind, no receipt and no schema.

| Module | Question it answers | Main calls | Exact? |
|---|---|---|---|
| `transversal_block.py` | Does a T layer act on this code as T or CCZ, and what is the error with noiseless checks? | `TBlock`, `logical_action`, `z_distance`, `min_max_x_checks`, `min_max_z_checks`, `z_only_screen`, `depolarizing_screen`, `evaluate_screen` | yes, integers and fractions |
| `transversal_source.py` | What does one configuration of Pauli faults do to a circuit with one T tick? | `SourceCircuit`, `fault_locations`, `compile_source`, `CompiledSource.evaluate`, `evaluate_fault_configuration`, `EncodedPhaseBlock` | yes, dyadic fractions |
| `transversal_encoders.py` | What does the block stage cost, and which fault pairs defeat it? | `load_design`, `build_circuit`, `enumerate_faults`, `sample_triples`, `monte_carlo`, `merged_code`, `to_block_spec` | all single faults and pairs; the rest is sampled |
| `transversal_delivery.py` | What is the error after surgery into rotated patches? | `BlockSpec`, `Params`, `build_delivery`, `fault_table`, `DeliveryEngine`, `rm15_spec` | each sampled shot is scored exactly; the rate is an estimate |
| `transversal_multi.py` | The same for blocks with several outputs, kept one by one | `low_degree_checks`, `MultiEngine`, `side_rejection` | as above |
| `transversal_handoff.py` | What is the error of a delivered patch that is merged onward, and does it add to that of the next stage? | `Onward`, `build_handoff`, `HandoffEngine` | as `transversal_delivery`; the next stage is a stand-in (patch memory, or a merge into a noiseless second patch) |
| `merge_gap.py` (`merge_relay.cpp`) | How confident is the decoder about one logical outcome when a patch is merged into a qLDPC block? | `MergeDecoder(mechanisms, keep, seam, window)`, `.decode(syndromes)`, `mechanisms_of(circuit)` | no: the gap is a difference of two upper bounds; check it against an exact solver on your circuit |
| `transversal_joint.py` | How do I sample a T source together with the merge that consumes its patch, exactly, in two stages? | `SourcePort(spec, params, p)`: `.sample`, `.detectors`, `.mechanisms`, `.residual`; `port_columns`, `realize` | needs Stim and PyMatching; the next stage must be Clifford, start from the same patch checks, and use the source's logical operators; the full label must be handed over, not (accept, class) |
| `transversal_source_examples.py` | Small circuits to copy from | `Builder`, `css_source`, `cube_delivery`, `standard_cases` | not fault tolerant by design |

**Known answers.** With ideal checks, [[15,1,3]] has block error 3.5105 × 10⁻⁸ for
Z noise at p = 10⁻³ (35p³ to leading order) and 1.3002 × 10⁻⁹ for depolarizing noise:

```sh
export PYTHONPATH="$PWD/tools"
python3 - <<'EOF'
from fractions import Fraction
from ftqc_magic import transversal_block as tb
b = tb.punctured_rm_15_1_3()
act = tb.logical_action(b)
r = tb.evaluate_screen(b, tb.z_only_screen(b), tb.depolarizing_screen(b, act), Fraction(1, 1000))
print(act["pure_T"], *(float(r[c]["block_error"]) for c in ("z_only", "depolarizing")))

from ftqc_magic.transversal_encoders import build_circuit, enumerate_faults, load_design
d = load_design("15_1_3", "cover")
s = enumerate_faults(build_circuit(d, "deliver"), d.code)
print(s.any_err[1], s.rates(1e-3)["acceptance"], s.rates(1e-3)["any_output_error"])
EOF
```

The second line is `0 0.89948... 3.4534...e-05`: no single fault is malignant, and the
rest is the sum over all pairs. In the `deliver` end the patch is one noiseless wire.

**How to use the evaluator.** Pull every fault to the T tick, then combine labels by
XOR and evaluate once.

1. Never combine two single-fault results. X before T and X after T on one qubit give
   acceptance 1/2 together, and 0 each alone.
2. Average `acceptance` and `acceptance * infidelity` over faults, count rejected
   configurations as 0, then divide. Do not average `infidelity`.
3. Multiply by `ideal_acceptance` if a detector is `projective`
   (`evaluate_fault_configuration` does this).
4. With recorded, not post-selected, detectors pass a decoder.
5. Call `logical_expectation` to confirm which state the fault-free circuit makes. The
   error is measured against that state, whatever it is.
6. `proxy_label` is the rule "drop T and flip Z at random". It is a comparison only: it
   can understate an error rate.

**Delivery.** Output i is kept when columns i and k + i of `gap` in
`DeliveryEngine.run` both pass the chosen threshold. `per[:, i]` is the error of
output i, `err` that of all outputs together. In `MultiEngine.score`, `gap[:, g]` is
already the smallest gap of output group g.

**Merging the patch onward.** `transversal_delivery` closes a patch with one noiseless
round of checks. A patch that is consumed by another merge never gets that round. Three
modules cover this case; pick by what the next stage is.

- `transversal_handoff.py`, when a stand-in for the next stage is enough: more noisy
  rounds of the patch (`Onward("memory", rounds, pad)`) or a merge into a noiseless second
  patch (`Onward("merge", rounds, pad)`). `HandoffEngine.run(shots, seed)` scores each kept
  shot three times: with all faults (`parts["joint"]`), with those before the cut (`"pre"`)
  and with those after it (`"post"`). Weight `err` by `acc` before averaging. If the joint
  error differs from the sum of the other two, adding the two error rates is wrong for this
  circuit. The keep decision never uses data of the onward stage.
- `SourcePort` and `DeliveryEngine` take an optional keyword `idle_ratio`.
  The default 1 preserves uniform noise. Set 0.1 for idle probability p/10
  or 0 for no idle faults. This scales only IDLE locations before Pauli
  decomposition in the sampled source, full matcher and visible matcher.
  Apply the same profile separately to your receiving circuit.
- `transversal_joint.py`, when the next stage is a Clifford circuit of your own. Draw the
  source with `SourcePort.sample`, place its labels in your detector list with `detectors`
  and the columns from `port_columns`, XOR them with the labels of your stage, decode, and
  score with `realize`. The flips given to `realize` are those of the whole route, decoder
  frame included. **Do not hand on (accept, class) instead of the label: that is not
  exact.** An output flip can leave the ideal state when faults sit on the T layer.
- `merge_gap.py`, to decode a merge of a surface patch into a qLDPC block and get a
  confidence for observable bit 0. `decode` returns the predicted observable masks and the
  gap in nats. **A gap of -1 means that no correction was found, or that only one class
  exists.** Do not use the prediction of such a shot. Reject it, and decode observables
  that must survive the rejection with a decoder that always answers.

Believe the results when the matching test passes on your sizes: for a hand-off, the output
of the fault-free circuit is the T state and no accepted single fault gives an error without
a detector; for a joint run, the labels from `port_columns` equal those of the whole circuit
built in one piece (`test_transversal_joint.py` does this for both stand-in stages); for a
gap, the class costs equal those of an exact solver on a sample of your syndromes.

**Limits.**

- One T tick. A circuit with T gates in two ticks is refused; for cultivation use
  `EncodedPhaseBlock` (code level, all checks post-selected) or `cultivate.py`.
- Pauli noise only. Coherent over-rotation of T is not covered.
- No Clifford gate conditioned on a record, such as the S fix of T by teleportation.
  Pauli frames conditioned on records are allowed.
- The comparison with a dense state vector covers circuits of at most 17 qubits.
  Larger circuits rest on the proof, on hypotheses checked at compile time, on
  normalization checks and on sparse simulators in the tests.
- **The theorem behind `transversal_source` is graded PROVISIONAL.** One proof was
  checked by a second party with separate code; no second proof was attempted. The
  first form of the claim, which evaluated faults after T apart from those before, was
  refuted.
- Delivery rates come from Monte Carlo with a matching decoder in floating point. They are
  estimates, not certified bounds, and not input for closed-box `algorithm-cert`.
- Delivery scoring uses one noiseless round of patch checks at the end. Decoding time
  is not priced, and patches do not grow. Only `transversal_handoff.py` and
  `transversal_joint.py` replace that round by a next stage.
- The pair sum is not the whole error. At p = 10⁻³ and distance 19, sampling gave 3.4
  times the pair term for [[15,1,3]] and about 10 times for [[63,11,3]].
- Outputs of one block are correlated. Do not feed two of them to a consumer that
  needs independent inputs.
- A hand-off covers one output. With one onward merge round a flip of the seam check is
  invisible; use at least two.
- The class gap of `merge_gap.py` is a difference of two upper bounds, not a bound.
  Every connected part of its seam graph needs a boundary edge that does not flip the
  observable; without one, PyMatching stops with "No perfect matching".
- The stored designs in `transversal_encoders_data.json` come from random search and
  are not proved optimal.

### CREDIT

Implemented from the published equations and circuit specifications. Third-party
circuit and data files are bundled in `wan_zapirain/` and `msc_ls/`, each with its
Apache 2.0 license and a README that names the source; no other third-party source
is bundled. Punctured Reed–Muller and
triorthogonal matrix distillation follow S. Bravyi and A. Kitaev [BK05], S. Bravyi and
J. Haah [BH12], E. T. Campbell and M. Howard [CH17], J. Haah, M. B. Hastings, D. Poulin
and D. Wecker [HHPW17], and J. Haah and M. B. Hastings [HH18]; asymptotic and finite-length
$\mathrm{GF}(2^s)$ trace, Reed–Solomon, Hermitian AG, and 3-twirl concatenation protocols
follow A. Krishna and J.-P. Tillich [KT19], A. Wills, T.-C. Lin and M.-H. Hsieh [WZ25],
and A. Gong, C. A. Pattison, P. Rall and A. Wills [GPRW26]; borrowed-identity transforms,
puncturing downward closure, and free-row high-rate multi-output extensions follow S. Jain,
A. Wills and A. Singh [JWS26]; mid-circuit check-qubit recycling, canonical families
$\mathcal{F}_N^{0,1}$, and bounded-width SAT no-go formulations follow H. Jacinto,
É. Valcarce, M. Barizien, É. Gouzien and N. Sangouard [JVBS26]; non-triorthogonal
$\mathbb{Z}[\omega_8]$ stabilizer collapse, rational complement symmetry, `9T -> 1T` /
`6T -> CCCZ` / `48T -> CCZ` constructions, and $n_{\min}(\tau, d)$ lower bounds follow
M. E. Beverland, E. Campbell, M. Howard and V. Kliuchnikov [Bev20] and A. Balada Gaggioli
and J. Mareček [BGM26]; catalyzed `C2T`, phase catalysis, and asymmetric surface-code
block sizing follow C. Gidney and A. G. Fowler [GF19] and D. Litinski [Lit19]; magic-state
cultivation schedules and exact $O(n^3)$ Clifford-hook simulation follow C. Gidney,
N. Shutty and C. Jones [GJL24], T. Itogawa, Y. Takada, Y. Hirano and K. Fujii [Ito25], and
A. Chan, A. Strikis, Z. Sun and Z. Cai [CSSC26]; open-boundary Caliper mid-circuit escape
postselection follows A. Mehta, V. Menon, H. Zhou, M. D. Lukin and J. P. Bonilla Ataides
[MMZLA26]; and single-shot 3D tricycle $\to$ 4D quadcycle qLDPC `CCZ` factories and AOD
shuttle budgets follow V. Menon, A. Mehta, H. Zhou, M. D. Lukin and J. P. Bonilla Ataides
[MMZLA26q]. In the transversal-T modules, the lifted cube codes follow arXiv:2612.37575, the
surgery route follows arXiv:2606.16199 and one encoder is Fig. 5 of arXiv:2410.07327.
Bracketed keys resolve in `REFERENCES.md` at the repository root.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root.

#### SOFT ideal terminal readout

Use `check` and `verify` with `examples/soft-reference.json`. The spec selects
distance 3 or 5, an exact common physical noise probability and a retained order
from 0 to 10. The tool authenticates Wan and Zapirain's bundled raw subset
sums, evaluates the known accepted and accepted-wrong masses, and bounds the
remaining histories by their exact binomial mass. Endpoints round outward
to 45 significant digits. At a given order the conditional endpoints correspond
to all omitted histories accepting correctly or all accepting wrongly.
Distance 3 means the standalone SOFT circuit. These reference receipts describe
an ideal terminal syndrome and logical measurement. Factory delivery requires
a surviving physical output, an observable acceptance decision and a costed
handoff. The reference receipt does not implement the delivery interface.

#### Physical SOFT preparations

Run `check` and `verify` on `examples/soft/soft-d3.json` or
`examples/soft/soft-surface.json` with NumPy installed. The sparse density-matrix
transfer uses arbitrary-size integer pairs in Q(√2). A rational noise input
replaces every common-rate noise parameter in the specified circuit. The
numerator/denominator pairs in hexadecimal preserve the full exact
probabilities for interoperable replay. For example, decode a pair with
`Fraction(int(pair[0], 16), int(pair[1], 16))`.

* `soft-d3` with `circuit=reference` evaluates the complete published
  standalone circuit from the gates and terminal readout. `decode` and
  `puncture` accept on physical reports and export one bare qubit on wire 7.
  Their last ideal measurement defines the observable used to characterize
  that surviving wire. Independent attempts yield the stated mean cost.
* Append `-twirled` to either physical variant to spend four additional
  ticks on a random Clifford twirl with local zero-latency feedback. An RX/MZ
  coin on freed wire 3 chooses I,I or X,S on wire 7. All four slots on the
  output undergo independent single-qubit depolarization. This variant's
  `read_delivery` interface supplies an exact accepted Z-error distribution.
  The raw variants supply a trace-distance bound for a general consumer.
* `soft-surface` attaches the SOFT color patch to a distance-3 or distance-5
  rotated surface patch with four nearest-neighbor SWAPs and a transversal
  phase correction. The receipt gives the actual patch frame at the last
  physical tick and an all-orders encoded infidelity upper bound. Its
  checker propagates framed stabilizer and magic-axis products through the noisy
  transfer. At both distances it contracts the complete target projector
  using an authenticated histogram of noise exponents. It compares the
  answer against an independent fault-free-branch bound and a bound from
  smaller commuting groups. The receipt includes the exact fidelity as a
  hexadecimal rational pair.
  Subsequent storage and gate operations require a matching patch schedule.
  The single-bare-wire delivery interface refuses this encoded port.

The specifications are checked by rebuilding the selected calculation
and comparing the complete receipt. A known-answer replay for the reference is
Wan and Zapirain's standalone d3 grid at p=1/1000. At zero noise the punctured
branch accepts with probability 1/64 and every accepted output is correct.

For a banked exact distance-five terminal readout, use a specification such
as `{"kind":"soft-d5-point","p":"1/1000"}`. This standard-library checker
validates primality witnesses, reconstructs the two joint probabilities under
the recorded sufficient denominator, and tests the result at held-out primes.
It requires eight signed characters per prime. A terminal point cannot enter
a single-qubit delivery port.

An addressable LP(6,2) consumer can swap the physically twirled output into
its occupied resource slot. In each attempt transcript, wires[q] maps the
factory's site q to the physical wire. Reserve the full 87 ticks for a
decoded twirled preparation, or 44 for a punctured twirled preparation.
The raw output is the mapped site 7. The checker verifies disjoint active
reservations, charges buffered output ticks at transfer_p, and protects
the selected wire through the swap. The logical gate consumes a specified
arrived state. Memory protection of data waiting for a factory and a
complete arithmetic schedule require their own error account.

#### Produce a fresh closed distance-five point

The optional producer lives in ftqc_magic.producers. It uses the upstream
Wan–Zapirain checkout at 332bc0481843ebc9718e152e92f5ee10f8f0b148, its
Python dependencies and a C++17 compiler. Run these commands with the
BootLoops tools directory on PYTHONPATH. Use an empty working directory for
a new rate. The first-stage tomography must admit a nonnegative
syndrome-resolved mixture. The native producer supports 0 ≤ p < 1/2.

    release=/path/to/exact_ler_for_msc
    work=/path/to/new-point
    rate=1/10000
    mkdir -p "$work"
    python -m ftqc_magic.producers.first_stage "$release" --generate-p "$rate" > "$work/first-stage.json"
    python -m ftqc_magic.producers.wan_zapirain prepare "$release" "$work" --p "$rate"
    python -m ftqc_magic.producers.wan_zapirain build "$release" "$work"
    python -m ftqc_magic.producers.wan_zapirain pilot "$release" "$work"

The plan contains the complete prime list and its reconstruction height.
For each zero-based prime index run component with --index i for each
combination of --central 0 or 1 and --component 0 or 1. Run growth with
the same --index after all four sectors complete. Finally run verify with
the release and work arguments. The output point.json contains the three
exact fractions, all modular characters and their physical provenance.
Run this producer with normal Python assertions enabled. Each plan binds
its precise producer version. The research archive also preserves the sealed
worker that issued the adder-rate point. The offline soft-d5-point checker
reconstructs a completed bank without compiling or running native code.

At the adder rate p=1/10000 the installed bank includes a fresh closed distance-five calculation with 480 reconstruction primes and one held-out check. The terminal acceptance is 0.8236226565321639 and the conditional wrong-state probability is 1.6568377386824504e-12. The research archive supplies the native component hashes and inputs.

## Modules

- `__main__.py`: entry point for `python3 -m ftqc_magic`.
- `action_program.py`: carries the RM15 Pauli rotations into the logical frame given by a verified code action.
- `block_triorthogonal.py`: block-coupled RM(1,4) generalized triorthogonal codes and routing for mixed first-level inputs.
- `bridges/compose_bridge.py`: exports contracts to `ftqc_compose`.
- `bridges/extractors_bridge.py`: exports magic records to `ftqc_extractors` and pricing arguments to `ftqc_uncompute`.
- `bridges/faults_bridge.py`: imports the circuit audit and ZX tools of `ftqc_faults`.
- `caliper.py`: gap checks for postselection in the middle of an escape stage, with open future boundaries.
- `catalog.py`: built-in library of published factories.
- `certify.py`: builds receipts and replays them.
- `cli.py`: command-line interface.
- `cultivate.py`: exact Clifford-error analysis of cultivation check circuits.
- `delivery.py`: replays a producer and lists its accepted outputs in order, with correlations and costs.
- `galois.py`: factories from GF(2^s) trace codes and algebraic-geometry codes.
- `insitu.py`: postselected RM15 fed by accepted, possibly correlated injection batches.
- `ir.py`: target phase polynomials and the typed factory contract.
- `limits.py`: non-triorthogonal stabilizer factories and lower bounds on the number of inputs.
- `matrix.py`: binary-matrix, Pauli-rotation and borrowed-identity factories.
- `merge_gap.py`: class gap of one observable for a merge into a qLDPC block, relay belief propagation (`merge_relay.cpp`) plus matching. Needs NumPy, PyMatching and a C++17 compiler.
- `pipeline.py`: composes stages, checks catalysed C2T, sizes blocks and runs `suggest`.
- `producers/first_stage.py`: checks the input state of the distance-five calculation by syndrome tomography. Needs the upstream checkout.
- `producers/wan_zapirain.py`: builds and verifies a new closed distance-five point. Needs the upstream checkout and a C++17 compiler.
- `qldpc_factory.py`: checks 3D tricycle and 4D quadcycle CCZ factories.
- `recycle.py`: schedules that measure and reuse check qubits.
- `rings.py`: exact cyclotomic and dyadic arithmetic and outward rounding.
- `search.py`: factory families, SAT formulations and no-go proofs for qubit counts.
- `selftest.py`: the self-test, with planted failures and code mutations.
- `sgj_schemes.py`: names and parameters of the borrowed-identity surface factory schemes
- `soft_escape.py`: causal distance-three colour-to-surface preparation with an exact framed projector.
- `soft_factory.py`: replays the SOFT d3 circuit and two one-qubit factories cut from it. Needs NumPy.
- `soft_histogram.py`: contracts banked framed-projector histograms.
- `soft_moments.py`: exact signed Pauli moments for the transfer from SOFT to a live surface patch.
- `soft_pauli.py`: sparse Pauli transfer for the SOFT d3 circuit and its live outputs. Needs NumPy.
- `soft_point.py`: reconstructs the distance-five reference readout from banked modular data.
- `soft_reference.py`: error enclosures for the SOFT reference readout at a chosen rate.
- `staged.py`: prepares an encoded T state by applying a replayed staged gate to a fresh logical plus state.
- `transversal_block.py`: exact screen of a CSS block under a transversal T layer with ideal checks. Needs NumPy.
- `transversal_delivery.py`: surgery of block outputs into rotated patches, fault labels, matching gap and sampling. Needs NumPy, Stim and PyMatching.
- `transversal_encoders.py`: encoders, Z-check schedules, stored designs and exact pair sums of the block stage. Needs NumPy.
- `transversal_handoff.py`: delivery circuit with an explicit next stage, scored with all faults, with those before the cut and with those after it. Needs NumPy, Stim and PyMatching.
- `transversal_joint.py`: samples a source and hands its full fault label to a next stage, then scores the output exactly. Needs NumPy, Stim and PyMatching.
- `transversal_multi.py`: two-stage sampling and per-output keeping for blocks with several outputs. Needs NumPy, Stim and PyMatching.
- `transversal_source.py`: exact result of a Pauli fault configuration in a circuit with one T tick.
- `transversal_source_examples.py`: small circuits for `transversal_source.py`.
- `tricycle_css.py`: the tricycle CSS code with X and Z swapped, which carries a transversal CCZ
