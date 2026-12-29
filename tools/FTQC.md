# The FTQC tools

These tools check claims about fault-tolerant quantum computation: how far a code or circuit is from
failing, how often an encoded operation fails, and how many physical qubits and time steps an
algorithm needs. Each result is a file, called a receipt, that another person can recheck without
trusting the program that wrote it. The arithmetic is exact, so a bound on an error rate is a proved
upper limit under stated assumptions, not a fit to samples.

- [Which tool do I need?](#which-tool-do-i-need)
- [Getting started](#getting-started)
- [Receipts](#receipts)
- [Layers and packages](#layers-and-packages)
- [What the tools do not do](#what-the-tools-do-not-do)
- [Run all FTQC batteries](#run-all-ftqc-batteries)
- [Further reading](#further-reading)

## Which tool do I need?

Find your question, then open the guide. Each guide starts with what the package does, when to use
something else, what its output means, and what to check before you believe it.

| I want to | Package | Guide |
|---|---|---|
| **Codes and circuits** | | |
| find or prove the distance of a CSS code, or build a known code | `ftqc_codes` | [guide](ftqc_codes/GUIDE.md) |
| name the logical qubits of a code, or check what a symmetry or transversal gate does to them | `ftqc_codes` | [guide](ftqc_codes/GUIDE.md) |
| prove a distance or a failure bound for a non-CSS code; or for any code of rate near one half with 1,000 or more qubits | `ftqc_non_css` | [guide](ftqc_non_css/GUIDE.md) |
| find the smallest set of faults that defeats one gadget or a few rounds of syndrome extraction | `ftqc_faults` | [guide](ftqc_faults/GUIDE.md) |
| show that two circuits respond to faults in the same way | `ftqc_faults` | [guide](ftqc_faults/GUIDE.md) |
| bound the fault distance of a large Stim circuit (10,000 or more detectors) with external solvers | `ftqc_distance` | [guide](ftqc_distance/GUIDE.md) |
| **Decoders and error rates** | | |
| condition PX1 on helper-sector parity | `dmem_relay_px1_two_pass` | [guide](ftqc_decoders/GUIDE.md#two-pass-px1) |
| selectively run guided Frontier after PX1 and compare projected corrections | `ftqc_decoders.ranger` | [guide](ftqc_decoders/GUIDE.md#experimental-ranger-two-pass-decoder) |
| sum logical-class weights or bound retained mass with Frontier | `ftqc_decoders frontier` | [guide](ftqc_decoders/GUIDE.md#experimental-frontier-cli) |
| know how many errors a given decoder always corrects, or find a pattern that breaks it | `ftqc_decoders` | [guide](ftqc_decoders/GUIDE.md) |
| bound the logical error rate of a surface-code or qLDPC memory, for any number of faults | `ftqc_decoders` | [guide](ftqc_decoders/GUIDE.md) |
| certify transversal gates that are decoded together across blocks, with few rounds per gate | `ftqc_aft` | [guide](ftqc_aft/GUIDE.md) |
| **Logical operations** | | |
| check that a gadget with its decoder is fault tolerant for every encoded input | `ftqc_gadgets` | [guide](ftqc_gadgets/GUIDE.md) |
| check a logical measurement, lattice surgery or an extractor attached to a memory | `ftqc_extractors` | [guide](ftqc_extractors/GUIDE.md) |
| design a measurement gadget inside a bivariate bicycle code block, such as the gross code | `ftqc_extractors` (`inblock`) | [guide](ftqc_extractors/GUIDE.md) |
| build a degree-capped single-product CSS surgery gadget on a general CSS code (and run a concurrent multi-proposer arbiter `ARB_MULTI`), including the `PP576` worked example | `ftqc_cards.uhr.css_surgery`, `ftqc_decoders.proofreader` | [UHR guide](ftqc_cards/uhr/GUIDE.md), [demo](ftqc_cards/uhr/examples/pp576_zw4_r16_demo.py), [decoder guide](ftqc_decoders/GUIDE.md) |
| construct ZZJX canonical lifted-product extractors over `R_l` with Lemma D.7 soundness and Theorem 20 rewiring | `ftqc_lp_extractor` | [README](ftqc_lp_extractor/README.md) |
| get a non-Clifford gate on a high-rate block by code symmetry, injection or transversal CCZ | `ftqc_uhr_gadgets` | [guide](ftqc_uhr_gadgets/GUIDE.md) |
| **Magic states** | | |
| find the output error, acceptance rate and size of a distillation or cultivation protocol | `ftqc_magic` | [guide](ftqc_magic/GUIDE.md) |
| find the error of a code block with one noisy layer of physical T gates, up to delivery into surface patches and the merge that consumes a patch | `ftqc_magic` (`transversal_*`) | [guide](ftqc_magic/GUIDE.md#physical-transversal-t-sources) |
| check a factory that borrows idle qubits or reuses a catalyst state | `ftqc_borrowed_id` | [guide](ftqc_borrowed_id/GUIDE.md) |
| search for a factory, or compile one to a schedule of logical Pauli product measurements (L-PPM) | `ftqc_lppm` | [guide](ftqc_lppm/GUIDE.md) |
| reduce the peak qubits or volume of an L-PPM schedule, or build a literature reference circuit for one | `ftqc_lppm` | [guide](ftqc_lppm/GUIDE.md) |
| cost a surface-code factory with every qubit and retry counted | `ftqc_compose` | [guide](ftqc_compose/GUIDE.md) |
| **Whole computations** | | |
| check that a reversible circuit cleans up its scratch qubits, with measurements | `ftqc_uncompute` | [guide](ftqc_uncompute/GUIDE.md) |
| join certified operations and bound the failure probability of the whole | `ftqc_compose` | [guide](ftqc_compose/GUIDE.md) |
| certify the qubits, time and total error of an algorithm in one receipt | `ftqc_compose` | [guide](ftqc_compose/GUIDE.md) |
| write a certified algorithm as a short source file instead of a long JSON specification | `ftqc_lang` | [guide](ftqc_lang/GUIDE.md) |
| **Competition price cards** | | |
| build a price card for a surface, bicycle, hypergraph-product or ultra-high-rate code, or for a factory | `ftqc_cards` | [guide](ftqc_cards/GUIDE.md) |
| price a logical schedule with existing cards, or see how the price changes if a card changes | `ftqc_cards` | [guide](ftqc_cards/GUIDE.md) |
| **Receipts** | | |
| verify, view or compare receipts, or replay one at the commit that wrote it | `ftqc` | [guide](ftqc/GUIDE.md) |
| look at research code that is not part of a certified result | `ftqc_experimental` | [guide](ftqc_experimental/GUIDE.md) |

Some pairs are easy to confuse:

- **Code distance or circuit distance.** `ftqc_codes` counts faulty data qubits and ignores the
  circuit. `ftqc_faults` counts faulty operations in a schedule. The circuit distance can be smaller.
- **`ftqc_faults` or `ftqc_distance`.** Use `ftqc_faults` for one gadget or a few rounds. Use
  `ftqc_distance` when the input is a large Stim circuit.
- **`ftqc_faults` or `ftqc_gadgets`.** `ftqc_faults` looks at a circuit alone. `ftqc_gadgets` includes
  the decoder and an arbitrary, possibly faulty, input.
- **`ftqc_magic` or a factory in `ftqc_compose`.** `ftqc_magic` treats the Clifford gates of a factory as
  ideal. The factories in `ftqc_compose` charge for faults in them. The `transversal_*` modules of
  `ftqc_magic` also charge for them, but give estimates, not bounds.

## Getting started

You need Python 3.10 or later. The core needs no other software. Run every command from the root of
the BootLoops repository.

**1. Set up.** `out` is a temporary directory for the results.

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

**2. Certify the distance of the seven-qubit Steane code, and verify the receipt.**

```sh
python3 -m ftqc_codes certify steane -o "$out/steane.json"
python3 -m ftqc verify "$out/steane.json"
```

The first command reports `n=7 k=1 d=3`: seven physical qubits, one logical qubit, and distance 3, so
any single error can be corrected. The second command rechecks the proof and prints
`Verdict: CLAIM-EQUIVALENT`, which means that the claim holds.

**3. Change one number, and verify again.** This claims a distance of 4.

```sh
sed 's/"lower": 3/"lower": 4/' "$out/steane.json" > "$out/edited.json"
python3 -m ftqc verify "$out/edited.json" || echo "refused, as it should be"
```

The verdict is `REFUSED`, with the reason `lower bound 4 exceeds upper bound 3`.

**4. Bound a logical error rate.** The input describes a surface-code memory of distance 7, run for
seven rounds, in which each operation fails with probability 1/10000.

```sh
echo '{"study": "matching_peierls", "physical_p": "1/10000", "noise": "depolarizing",
       "problem": {"kind": "surface_memory", "distance": 7, "rounds": 7, "basis": "Z"}}' > "$out/memory.json"
python3 -m ftqc_decoders check "$out/memory.json" -o "$out/memory-receipt.json"
python3 -m ftqc verify "$out/memory-receipt.json"
python3 -m ftqc inspect "$out/memory-receipt.json"
```

`inspect` prints `ler_hi`, the upper bound: 9.8 × 10⁻⁷ for logical errors in one Pauli sector over all
seven rounds. It holds for a minimum-weight matching decoder and independent faults.

**5. Verify a receipt that needs its input.** Some receipts store only a digest of their input, so the
verifier needs the input file as well. This one bounds the failure of a small two-level program.

```sh
spec=tools/ftqc_compose/examples/closure-two-level-steane.json
python3 -m ftqc_compose check "$spec" -o "$out/closure.json"
python3 -m ftqc verify "$out/closure.json" --spec "$spec"
```

There are more examples for each package under [Further reading](#further-reading). Three optional
programs add checks: CaDiCaL (a SAT solver), Stim (a circuit simulator) and Lean 4 with Lean-QEC. A
check whose program is missing is skipped, and the output names it.

## Receipts

A receipt is a JSON file with a claim, the evidence for it, and a digest of the input it is about. Its
`schema` field names the format, for example `ftqc_codes-receipt-1`. `ftqc_extractors` receipts have
no such field and are recognised by their shape.

**What to read in a receipt**

- **Bounds.** Most numbers are a lower and an upper end. An upper end on a distance has a witness, such
  as a set of faults that causes the failure. A lower end names its proof. The number is exact when the
  two ends meet.
- **Status.** `proved` is a proof. `counterexample` means that the claim is false, and the receipt shows
  why. `conditional` means that the result rests on listed premises, such as a theorem from a paper or
  an assumed noise law. Read those premises before you quote the number. `inconclusive` means that the
  search ran out of budget, which is evidence for neither side.
- **Noise.** Look for the physical error rate and the noise law. *Independent* means that each operation
  fails on its own. *Local-stochastic* means only that any given set of k operations fails together
  with probability at most p^k, so faults may be correlated.

**How to verify one**

```text
python3 -m ftqc verify RECEIPT.json [--spec INPUT.json] [--dep-dir DIRECTORY] [--mode claim|exact|sound]
```

| Verdict | Meaning | Exit code |
|---|---|---|
| `EXACT` | the recomputed result is the same as the stored one | 0 |
| `CLAIM-EQUIVALENT` | the claim was rechecked and holds; only details such as the software version may differ | 0 |
| `SOUND-STRONGER` | the current code proves a smaller error bound than the stored one; needs `--mode sound` | 0 |
| `REFUSED` | the receipt was edited, does not follow from its input, or cannot be checked; the reason is printed | 1 |

- `SPEC-REQUIRED` means that you must add `--spec` with the input file.
- `UNSUPPORTED-SCHEMA` does not mean that the claim is false. It means that `ftqc verify` does not handle
  this format. Use the command in the table below.
- `--dep-dir` is the directory of other receipts that this one cites.
- For a receipt from an older version, `python3 -m ftqc replay-at INPUT.json RECEIPT.json` reruns it at
  the commit that wrote it.

A verified receipt shows that the claim follows from the input under the stated premises. It does not
show that the input describes your hardware. [Receipts in detail](ftqc/docs/receipts.md) covers exit
codes, versions, migration and rendering.

**Receipt formats and how each is verified**

`no verifier` marks a format that no command rechecks. Treat it as a record, not as evidence.

<!-- catalog:receipts:begin -->

| How to verify | Schemas |
|---|---|
| Python only: ftqc_gadgets.certify.verify_composition(composition, target, parts) | `ftqc_gadgets-composition-1` |
| Python only: ftqc_gadgets.levels.verify_reduction(levels, outer_receipt, inner, factories=...) | `ftqc_gadgets-levels-1` |
| checked by ftqc_lang when the cache is loaded | `ftqc_cert_cache-1`, `ftqc_cert_cache_manifest-1` |
| ftqc_non_css.contraction.verify_stage1_d2_completeness (library), or python3 -m ftqc verify when embedded in a percolation receipt | `ftqc_non_css-stage1-d2-1` |
| python3 -m ftqc verify | `ftqc_aft-circuit-1`, `ftqc_aft-compose-1`, `ftqc_aft-factory-1`, `ftqc_algo_cert-2`, `ftqc_algo_cert-3`, `ftqc_algo_cert-4`, `ftqc_codes-receipt-1`, `ftqc_compose-1`, `ftqc_compose-2`, `ftqc_decoders-receipt-1`, `ftqc_faults-audit-receipt-1`, `ftqc_gadgets-cones-1`, `ftqc_gadgets-surgery-1`, `ftqc_non_css-ancilla-factory-1`, `ftqc_non_css-cluster-1`, `ftqc_non_css-distance-1`, `ftqc_non_css-percolation-1`, `ftqc_non_css-percolation-2`, `ftqc_non_css-trapping-1` |
| python3 -m ftqc verify (needs --spec) | `ftqc_borrowed_id-receipt-1`, `ftqc_magic-receipt-1`, `ftqc_uncompute-blocks-1` |
| python3 -m ftqc verify (needs --spec; the receipt has no schema field and ftqc assigns this name) | `ftqc_extractors-1` |
| python3 -m ftqc verify (no --spec for a .kmx source) | `ftqc_uncompute-receipt-1` |
| python3 -m ftqc_codes verify FILE | `ftqc_codes-construction-1` |
| python3 -m ftqc_codes verify FILE --code SPEC | `ftqc_codes-action-1`, `ftqc_codes-basis-1` |
| python3 -m ftqc_decoders proofread --eval-model | `bootloops-proofreader-int-trees-1` |
| python3 -m ftqc_distance verify FILE | `ftqc_distance-cert-1` |
| python3 -m ftqc_experimental.compose.packed_four_window --verify RECEIPT | `ftqc_packed_prepared_four_window-1` |
| python3 -m ftqc_experimental.gadgets.crt_audit WIDTH PADDING_BITS --verify RECEIPT | `ftqc_crt_routes-1` |
| python3 -m ftqc_experimental.gadgets.polynomial_route_audit --verify RECEIPT | `ftqc_polynomial_mesh_routes-1` |
| python3 -m ftqc_extractors verify SPEC RECEIPT, on the check receipt that contains it | `bb144-rm15-map-1`, `ftqc-extractors-magic-installation-1`, `ftqc-injection-batch-1` |
| python3 -m ftqc_faults steane --verify FILE | `ftqc_faults-steane-1` |
| python3 -m ftqc_gadgets verify RECEIPT | `ftqc-gadgets-fresh-transfer-1`, `ftqc-gadgets-occupied-swap-1`, `ftqc_gadgets-receipt-1`, `ftqc_gadgets-staged-1` |
| python3 -m ftqc_lang verify ENTRY --ir IR | `ftqc_cert_ir-1` |
| python3 -m ftqc_magic verify SPEC RECEIPT | `ftqc-magic-insitu-rm15-1`, `ftqc-soft-d5-point-1`, `ftqc-soft-reference-1`, `ftqc_magic-switched-source-1` |
| python3 -m ftqc_magic verify SPEC RECEIPT (needs NumPy) | `ftqc-soft-d3-1`, `ftqc-soft-surface-2` |
| verify.py in a checkout of the L-PPM competition | `lppm-compute-v1`, `lppm-factory-dag-v1` |
| verify.py in a checkout of the card competition | `lppm-factory-dag-v1`, `uhr-ftqc-physical-v2` |
| verify_card.py in a checkout of the card competition | `uhr-ftqc-card-v1`, `uhr-ftqc-concat-card-v1`, `uhr-ftqc-concat-schedule-v1`, `uhr-ftqc-interface-v1` |
| verify_factory.py in a checkout of the card competition | `uhr-ftqc-factory-card-v1` |
| no verifier | `concat-card-receipt-v1`, `concat-peierls-witness-v1`, `ftqc-gate-d-report-1`, `ftqc-golay-carry-repair-1`, `ftqc-low-weight-probes-p18-1`, `ftqc-magic-delivery-1`, `ftqc-magic-ppr-1`, `ftqc_codes-hier-1`, `ftqc_codes-import-1`, `ftqc_compose-addressable-magic-t-1`, `ftqc_decoders-cluster-orbit-shard-1`, `ftqc_decoders-cluster-shard-1`, `ftqc_decoders-orbit-accel-spec-1`, `ftqc_distance-export-1`, `ftqc_distance-shard-1`, `ftqc_exact_symmetric_pp_sat-1`, `ftqc_extractors-addressable-surgery-1`, `ftqc_faults-zx-contract-1`, `ftqc_gadgets-conv-magic-bridge-1`, `ftqc_inblock_magic-1`, `ftqc_inblock_magic-2`, `ftqc_non_css-stabilizer-1`, `ftqc_qasm_dag-1`, `ftqc_qldpc_factory-1`, `ftqc_transversal_ccz_witness-1`, `ftqc_uhr_card-1`, `ftqc_uhr_convolved_injection-1`, `ftqc_uhr_gadgets-receipt-1`, `ftqc_uhr_interleaved_schedule-1`, `ftqc_uhr_native_ccz_factory-1`, `ftqc_uhr_two_tier_factory-1`, `ftqc_uncompute-dag-1`, `hgp1-canonical-cert-v1`, `hgp1-three-zone-memory-v1`, `hgp10-a3-idle-schedule-1`, `hgp10-decoder-loss-bracket-1`, `hgp10-gate-gb-wave2-1`, `rs-concat-card-receipt-v1`, `runway-square-mesh-1`, `yoked2d-concat-card-receipt-v1` |
| no verifier (input file, checked by `ftqc.registry` when read) | `ftqc_registry-1` |
| no verifier (input format) | `ftqc_codes-construction-spec-1`, `qedist-circuit-model-1` |
| no verifier (named in the code, never written) | `ftqc_aft-placed-2` |

<!-- catalog:receipts:end -->

## Layers and packages

Packages are arranged in layers. A package uses those in lower layers, and its receipts are inputs to
those in higher layers.

| Layer | Contents |
|---|---|
| 0 | shared code: exact arithmetic, version stamps, receipt formats |
| 1 | codes and circuits |
| 2 | decoders |
| 3 | magic states, uncomputation, gadgets and logical measurements |
| 4 | price cards and factory schedules |
| 5 | whole algorithms |
| 6 | the `python3 -m ftqc` commands, which call every other package |

The `ftqc` package holds both layer 0 and layer 6. `ftqc_experimental` stands beside the layers: it may use
any package, and no package may use it. The status `core` marks the general tools, `companion` marks
tools for a special family of codes or protocols, and `competition` marks tools for the price-card and
arithmetic competitions.

<!-- catalog:packages:begin -->

| Layer | Package | Status | What it is for | Use it when |
|---|---|---|---|---|
| 0 | [`ftqc`](ftqc/GUIDE.md) | core | Shared receipt layer: provenance stamps, one verifier command for the other packages' receipts, replay, migration and rendering. | You have a receipt and want to verify, replay, inspect or compare it. |
| 1 | [`ftqc_codes`](ftqc_codes/GUIDE.md) | core | Builds CSS codes and proves facts about them: n, k, distance intervals, logical bases and signed symmetry actions. | You need the distance, logical basis or a checked symmetry of a static CSS code. For codes that are not CSS use ftqc_non_css; for circuits use ftqc_faults or ftqc_distance. |
| 1 | [`ftqc_distance`](ftqc_distance/GUIDE.md) | companion | Brackets the circuit distance of a large detector error model with external exact engines, sharding and replayed witnesses. | You need a circuit-distance interval for a model with thousands of detectors. For a small gadget use ftqc_faults. |
| 1 | [`ftqc_faults`](ftqc_faults/GUIDE.md) | core | Computes what faults do inside a scheduled Clifford circuit, and whether two circuits are equivalent under faults. | You need the fault distance, strict fault tolerance or fault equivalence of a concrete Clifford gadget. For large models use ftqc_distance; for decoders use ftqc_decoders. |
| 2 | [`ftqc_decoders`](ftqc_decoders/GUIDE.md) | core | Decoders in exact arithmetic, with certificates of what they correct and upper bounds on logical error rates. Experimental Frontier encloses retained logical-class mass; opt-in Ranger combines PX1 with flagged Frontier proposals. The experimental dmem_relay_px1_two_pass preset conditions PX1 on helper-sector parity and can supply a verified offer to Arbiter Multi. An optional AVX2 build accelerates ordered PX1 check updates. PBP3 caches two-pass PX1 for linked CSS sectors. Its opt-in research preset adds tiered arbitration, correction witnesses and in-process Guided Frontier. | You need class masses for an ordered independent fault model, an experimental PX1/Frontier driver or tiered linked-sector decoder, a decoder radius, a fault set it gets wrong, or a logical error bound for a CSS memory. For codes that are not CSS use ftqc_non_css. |
| 3 | [`ftqc_extractors`](ftqc_extractors/GUIDE.md) | core | Logical measurements, surgery, logical T and injection on encoded memory, with static, phenomenological or circuit distance and a witness on failure. | A logical measurement, surgery schedule, T protocol or injection source on a high-rate block must be shown to work and to tolerate faults. |
| 3 | [`ftqc_gadgets`](ftqc_gadgets/GUIDE.md) | core | Fault properties of Clifford gadgets, surgery instruments, staged gates and transfers acting on unknown encoded inputs, for a small number of faults. | A proof relies on a gate or error-correction property of a concrete circuit, or one gadget replaces another under noise. |
| 3 | [`ftqc_lp_extractor`](ftqc_lp_extractor/GUIDE.md) | core | ZZJX canonical lifted-product extractors, Fiedler-boosted seed surgery gadgets, bridged/parallel pairs, and cycle-ordered interleaved Def. C.5 Stim circuit compiler. | Measuring arbitrary canonical logical Pauli products on symmetric canonical LP codes (Toy, T1, T2, T3, T4) with exact soundness certificates and free-contract Stim circuits. |
| 3 | [`ftqc_magic`](ftqc_magic/GUIDE.md) | core | Exact distance, acceptance, output error and active-qubit count of magic-state factories, cultivation checks and pipelines. | A resource estimate depends on a factory or cultivation schedule, output independence or the idle noise of a sampled transversal source. |
| 3 | [`ftqc_non_css`](ftqc_non_css/GUIDE.md) | companion | Distance proofs and logical failure bounds for codes that are not CSS and for long codes of rate near one half. | The code is not CSS, or cluster_cert in ftqc_decoders gives nothing useful at your error rate. |
| 3 | [`ftqc_uhr_gadgets`](ftqc_uhr_gadgets/GUIDE.md) | companion | Interleaved schedules, code symmetries, girth bounds and CCZ factories for ultra-high-rate CSS blocks. | A non-Clifford gate or a shorter syndrome schedule is needed on an ultra-high-rate block and its window error rates are already certified. |
| 3 | [`ftqc_uncompute`](ftqc_uncompute/GUIDE.md) | core | Logical proofs that measurement-based uncomputation, spooky pebbling, masking and wide arithmetic are correct on all inputs and outcomes. | An arithmetic circuit measures and resets scratch qubits with phase fix-ups, or a wide adder needs a proof. |
| 4 | [`ftqc_cards`](ftqc_cards/GUIDE.md) | competition | Builds price cards for code blocks, interfaces and factories, and prices logical programs on them. | You need the physical qubits, ticks and error of a code block, or the physical price of a logical program. |
| 4 | [`ftqc_lppm`](ftqc_lppm/GUIDE.md) | competition | Builds, designs and shortens magic-state factories and arithmetic circuits in the L-PPM model of logical Pauli product measurements. | You need a factory schedule, a reference circuit, or a smaller version of a finished L-PPM submission. |
| 5 | [`ftqc_aft`](ftqc_aft/GUIDE.md) | companion | Bounds the logical error of transversal surface-code circuits, factories and programs decoded across blocks. | The hardware has all-to-all connectivity and transversal gates run with fewer than d syndrome rounds each. |
| 5 | [`ftqc_borrowed_id`](ftqc_borrowed_id/GUIDE.md) | companion | Exact certificates for borrowed-identity, catalytic and malleable magic-state factories, and their surface-code compilation. | A factory from the Singh, Gidney and Jones family, or its surface-code version, must be checked. |
| 5 | [`ftqc_compose`](ftqc_compose/GUIDE.md) | core | Joins certified operations and bounds the failure probability, space and time of the whole. | Two or more certified operations must work together, or an algorithm needs one checkable claim of qubits, ticks and total error. |
| 5 | [`ftqc_lang`](ftqc_lang/GUIDE.md) | competition | A restricted language for writing program entries, compiled into algorithm-cert inputs for ftqc_compose. | An entry is easier to write as a program than as JSON, or comes from an untrusted author. |
| beside | [`ftqc_experimental`](ftqc_experimental/GUIDE.md) | experimental | Finished experiments and one-off studies, kept so that their results can be repeated. | You want to repeat or cite one of those studies. No verifier uses this package. |

These old names still import. New work should use the new name.

| Old name | Now |
|---|---|
| `ftqc_lppm_factories` | Moved to `ftqc_lppm.factories`. |
| `ftqc_lppm_peak` | Moved to `ftqc_lppm.peak`. |
| `ftqc_priced_cards` | Moved to `ftqc_cards.priced`. |
| `ftqc_qldpc_msd` | Moved to `ftqc_lppm.msd`. |
| `ftqc_uhr_cards` | Moved to `ftqc_cards.uhr`. |
| `lppm_reference` | Moved to `ftqc_lppm.reference`. |
| `season0_hgp1_rebuild_and_reproduce_2026_12_20` | Moved to `ftqc_cards.hgp`. |
| `season0_inblock_gadgets_lpu_genecs_2026_12_22` | Moved to `ftqc_extractors.inblock`. |

<!-- catalog:packages:end -->

[How the tools connect](ftqc/docs/connections.md) says which package reads which receipt.
[Package notes](ftqc/docs/packages.md) has detailed feature lists.

## What the tools do not do

The [full list](ftqc/docs/limits.md) gives the details. The main points are these.

- **Verified is not formally proved.** A Python program checks the receipts. Only some code distances
  and a few general theorems have Lean proofs.
- **Decoding is assumed instant and error-free.** Leakage, loss, crosstalk and drift are not modelled.
- **The noise law is your assumption.** The tools do not measure hardware.
- **Many bounds are loose.** The true error rate can be much lower than the bound. Certified thresholds
  are well below the error rates of present devices.
- **Many gadget and circuit results cover only a few faults**, usually one to three. For any number of
  faults, use the engines in [bounds to all orders](ftqc/docs/all-orders.md).
- **Cultivation has no bound to all orders**, so closed-box algorithm certificates refuse it.
- **Samples are not bounds.** Results from Stim or other samplers are labelled empirical.
- **Subsystem codes and qudit codes are out of scope**, apart from the qudit codes that `ftqc_codes`
  turns into qubit codes.

## Run all FTQC batteries

A battery is the set of tests that a package must pass. It includes planted errors that the package must
catch. Run the battery of a package before you rely on it, and after you change it:

```sh
python3 run_selftests.py ftqc_codes
```

This runs them all:

<!-- catalog:batteries:begin -->

```sh
python3 run_selftests.py --timeout 900 ftqc ftqc_codes ftqc_distance ftqc_faults \
    ftqc_decoders ftqc_extractors ftqc_extractors/inblock ftqc_extractors/inblock/genecs \
    ftqc_extractors/lpu ftqc_gadgets ftqc_lp_extractor ftqc_magic ftqc_magic/transversal \
    ftqc_magic/transversal_delivery ftqc_magic/transversal_merge ftqc_non_css ftqc_uhr_gadgets \
    ftqc_uncompute ftqc_cards/hgp ftqc_cards/priced ftqc_cards/uhr ftqc_lppm/factories \
    ftqc_lppm/msd ftqc_lppm/peak ftqc_lppm/reference ftqc_aft ftqc_borrowed_id ftqc_compose \
    ftqc_lang ftqc_experimental
```

<!-- catalog:batteries:end -->

Allow several minutes: `ftqc_compose` and `ftqc_lppm` take the longest. Add `--par 4` to run four at a
time. A check that needs a missing optional program is skipped by name. Three batteries fail, instead
of skipping, when something is missing:

- `ftqc_compose` and `ftqc_lang` need a checkout of the FTQC_Certificates repository beside this one.
  `ftqc_compose` also needs CaDiCaL.
- `ftqc_non_css` and `ftqc_compose` need a small C++ program. Build it once:

```sh
g++ -O3 -std=c++17 -pthread tools/ftqc_non_css/accel/symplectic_cluster_enum.cpp \
    -o tools/ftqc_non_css/accel/symplectic_cluster_enum
```

The tables on this page and the FTQC rows of [`tools/README.md`](README.md) are generated from
[`ftqc/catalog.json`](ftqc/catalog.json). After you add or change a package, edit the catalog, then
run:

```sh
export PYTHONPATH="$PWD/tools"
python3 -m ftqc.catalog --write
python3 -m unittest ftqc.test_catalog
```

The test fails if a package, module, guide section, link or receipt format is missing from the
documentation.

## Further reading

<!-- The ids below are addresses of sections that moved to ftqc/docs/. They keep old links working. -->
<a id="code-automorphisms"></a>
<a id="trace-a-fault-through-a-correction-schedule"></a>
<a id="63-lattice-surgery-without-ideal-resets-windowed-cluster"></a>
<a id="what-is-machine-checked"></a>
<a id="10-non-css-and-rate-one-half-codes-ftqc_non_css"></a>

| Topic | Page |
|---|---|
| Why failure rates can be exact formulas; levels; the fault model | [theory](ftqc/docs/theory.md) |
| Error bounds for any number of faults, for surface and qLDPC codes | [bounds to all orders](ftqc/docs/all-orders.md) |
| Physical size, time and error of an algorithm | [whole algorithms](ftqc/docs/algorithms.md) |
| The end-to-end theorems, and what is proved in Lean | [theorems](ftqc/docs/theorems.md) |
| Battery times, comparisons with other programs, credit | [batteries](ftqc/docs/batteries.md) |

Examples by package:
[`ftqc_codes`](ftqc/docs/examples-ftqc_codes.md) (with [code automorphisms](ftqc/docs/examples-ftqc_codes.md#code-automorphisms)),
[`ftqc_faults`](ftqc/docs/examples-ftqc_faults.md),
[`ftqc_non_css`](ftqc/docs/examples-ftqc_non_css.md),
[`ftqc_decoders`](ftqc/docs/examples-ftqc_decoders.md),
[`ftqc_gadgets`](ftqc/docs/examples-ftqc_gadgets.md),
[`ftqc_extractors`](ftqc/docs/examples-ftqc_extractors.md),
[`ftqc_magic`](ftqc/docs/examples-ftqc_magic.md),
[`ftqc_uncompute`](ftqc/docs/examples-ftqc_uncompute.md),
[`ftqc_uhr_gadgets`](ftqc/docs/examples-ftqc_uhr_gadgets.md),
[`ftqc_compose`](ftqc/docs/examples-ftqc_compose.md).

## License

MIT License. Copyright (c) 2026 Anthropic, PBC. Created by Matthew D. Schwartz;
code written by Claude (Anthropic) under his supervision. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root.

- **PP4 Wave 2 (2026-12-27):** `ftqc_cards.uhr.css_surgery` (degree-capped `zheng_v3` and `chord` single-product surgery, PySAT interleaved scheduling, P17/T7 Stim emitter; worked example `tools/ftqc_cards/uhr/examples/pp576_zw4_r16_demo.py`) and `ftqc_decoders` concurrent `ARB_MULTI` proposer pool (reusing PV2 `ExactArbiter` and `verify_cost_log`).
