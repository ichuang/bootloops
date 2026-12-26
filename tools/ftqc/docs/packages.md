# Package notes

Back to the [FTQC guide](../../FTQC.md).

Detailed feature lists, one entry per package or subpackage. The
[FTQC guide](../../FTQC.md#which-tool-do-i-need) has the short version, and each package's `GUIDE.md` is the
reference. These notes name modules and controls, so they are most useful for searching.

## The core tools at a glance

| Tool | The question it answers | What it returns |
|---|---|---|
| [`ftqc_codes`](../../ftqc_codes/GUIDE.md) | What are n, k, d_X, d_Z and the lightest stabilizers of a CSS code? Which logical basis is in use, and what does a physical Clifford word do to it? | distance intervals from seven proof legs; construction, basis and signed-action receipts |
| [`ftqc_faults`](../../ftqc_faults/GUIDE.md) | In a scheduled Clifford circuit, which fault sets escape the detectors and what do they leave behind? Is one circuit fault-equivalent to another? | fault model, circuit distance, strict fault tolerance at low order (audit engine); fault equivalence and ZX rewrite proofs (ZX engine) |
| [`ftqc_extractors`](../../ftqc_extractors/GUIDE.md) | What logical measurement, logical T or injected state does an apparatus attached to a memory produce, and what distance does it keep? | static, phenomenological and circuit-level receipts for HGP, bivariate bicycle and general CSS memories, and for surface-code lattice surgery |
| [`ftqc_gadgets`](../../ftqc_gadgets/GUIDE.md) | What does a gadget with its decoder do to an arbitrary encoded input carrying incoming errors? | gate and error-correction properties at low order, coherent-channel and malignant-pair certificates, locality certificates, purification trees, fault cones of whole schedules, staged non-Clifford gates |
| [`ftqc_decoders`](../../ftqc_decoders/GUIDE.md) | Does a given decoder correct every pattern up to radius t? What logical error rate follows, to all orders? | radius certificates and failure witnesses; Peierls bounds for surface codes (`matching_peierls`) and qLDPC codes (`cluster_cert`); cluster enclosures; exact eigenvalues of small problems |
| [`ftqc_compose`](../../ftqc_compose/GUIDE.md) | Does one operation's output meet the next one's input requirements, and what failure probability and space-time cost follow? | typed joins, level reduction, renormalization and threshold lower bounds, tail bounds over fault cones, windowed surgery (`windowed-cluster`), surface magic factories, closed-box algorithm certificates (`algorithm-cert`) |
| [`ftqc_magic`](../../ftqc_magic/GUIDE.md) | What output quality, acceptance and size does a magic-state factory or cultivation pipeline have, and may its outputs be used as independent? | exact distillation algebra, recycled schedules, cultivation distances, correlation rules |
| [`ftqc_uncompute`](../../ftqc_uncompute/GUIDE.md) | Does measurement-based cleanup in a logical reversible circuit preserve its action? Is a pebbling schedule valid? | symbolic checks of Hadamard-measure-reset (HMR) cleanup, block proofs for wide arithmetic, pebbling and mask validators |

`ftqc_faults` holds two engines with their own guides:
[`ftqc_faults.audit`](../../ftqc_faults/audit/GUIDE.md) (location faults in one
circuit) and [`ftqc_faults.zx`](../../ftqc_faults/zx/GUIDE.md) (relations between
circuits, after Rodatz, Poór and Kissinger).

The companion package sits outside this table because it answers the same
questions for codes the eight do not handle:

| Companion | The question it answers | What it returns |
|---|---|---|
| [`ftqc_borrowed_id`](../../ftqc_borrowed_id/GUIDE.md) | Does an arbitrary-level borrowed-identity, catalytic, compressed, or malleable parent factory satisfy exact ANF decoupling, and what closed-box 2D surface cost does it achieve? | exact level-`l` ANF check & statevector verification, catalytic/malleable bounds, check-symmetry-broken `d >= 3` SAT+LRAT, and 19 `matching_peierls` surface schemes (`ftqc_borrowed_id-receipt-1`) |
| [`ftqc_non_css`](../../ftqc_non_css/GUIDE.md) | For a non-CSS code, or a rate-one-half code with n ≥ 1000, what distance is proved and what logical failure bound holds to all orders? | Pauli distance proofs (LRAT, symmetry-sharded `SBNB1`); Knill, Steane and flagged extraction circuits with priced non-CSS preparation; two-stage percolation bounds whose threshold does not depend on n ([details](examples-ftqc_non_css.md)) |

## Arithmetic competition

**Arithmetic competition.** Use the [quantum channel gate](../../ftqc_uncompute/GUIDE.md), [native carry example](../../ftqc_compose/RUNWAY_ADDER.md) and [organizer registry guide](../../ftqc/GUIDE.md) for the scoped arithmetic pilot. The public entry point and signed rules live in QMITcode/FTQC_Certificates, season1.

The [ordinary-patch carry recipe](../../ftqc_experimental/compose/GRID_CARRY_REPAIR.md) compiles standard encoded arithmetic and supplies an independently checkable lower error bound from live storage.

## Feature lists

### `ftqc`

shared FTQC receipt provenance, schema compatibility registry, four-tier cross-version verifier (`EXACT`, `CLAIM-EQUIVALENT`, `SOUND-STRONGER`, `REFUSED`), historical `replay-at`, spec migration, and standard SVG/HTML/MD/text visualization (`python3 -m ftqc`)

Battery: selftest

### `ftqc_aft`

algorithmic fault tolerance with correlated decoding (`ftqc_aft-circuit-1`, `ftqc_aft-factory-1`, `ftqc_aft-compose-1`, `aft-correlated-cert-1`): active-epoch spanning-tree LOP pullback projector (`AFT-1-v7`, `AFT-2-v2`), Resolvent Sub-Harmonic CW window partition and split Placement-B Knill barriers (`AFT-3-v6`), `Rule P-B` qLDPC cluster routing, and two-stage inside-Bayes transversal AFT magic factories (`AFT-5-v2`) with controls `C95`–`C104`, plus placed-window engine `aft-correlated-cert-2` (`placed_compiler.py`, `placed_verify.py`, `baseline_all2all.py`, `C123`–`C130`)

Battery: selftest

### `ftqc_borrowed_id`

[zero-float companion for borrowed-identity, catalytic, malleable, and surface-compiled Singh-Gidney-Jones factories](../../ftqc_borrowed_id/GUIDE.md): arbitrary-level `Z[omega_{2^l}]` phase polynomials and ANF moment decoupling (`phase_poly.py`, `cyclotomic.py`), exact catalytic `[[10,2,2]]`/`[[11,1,2]]` and compressed `[[8,4,2]]` channel auditing (`catalytic.py`), Prop. 6 malleable parent cuts and check-qubit BnB recycling (`borrowed_id.py`), check-symmetry-broken `d >= 3` SAT+LRAT synthesis (`sat_d3.py`), and 19 closed-box 2D `matching_peierls` surface factory schemes (`surface_compile.py`, `ftqc_borrowed_id-receipt-1`)

Battery: selftest (CaDiCaL leg skips with a named line)

### `ftqc_cards.hgp`

Old name: `season0_hgp1_rebuild_and_reproduce_2026_12_20`.

Cyclic HGP (`[[450,32,8]]`, `[[882,50,10]]`, `[[1922,50,16]]`) rebuilder, single-column extractor builder, zero-float canonical fault-distance certifier, merged-surgery & 3-zone `TickCircuit` builder, and two-stage Relay-BP + residual-repair decoder (`RelayResidDecoder`, `BpLsd3WayDecoder`)

Battery: selftest

### `ftqc_cards.priced`

Old name: `ftqc_priced_cards`.

[Priced QEC card builders & miniature L-PPM lifters](../../ftqc_cards/GUIDE.md): rotated surface-code (`surface_card_builder.py`), `[[144,12,12]]` gross BB code (`gross_card_builder.py`, seq/interleaved), zero-MC `uhr-ftqc-factory-card-v1` Factory Price Card builders (`factory_card_builder.py`), portable source-compiled C++ decoder launchers (`decoder_launcher.py`), compact 8-miniature builders including 36-AND `GF((2^4)^2)` AES S-box (`miniature_builders.py`), and single-card, mixed-distance, and factory-card QROM/LCU/arithmetic lifters (`lppm_lifter.py`, `lift_schedule_with_factory_card`) fixed-start surface patch placement (`placement.py`), and zero-float UHR hybrid entry compiler / equal-`D` control builder (`uhr_hybrid_compiler.py`, `build_m03_theta_column_comp`), and standing-factory occupancy timeline re-lifter (`timeline_relifter.py`)

Battery: selftest

### `ftqc_cards.uhr`

Old name: `ftqc_uhr_cards`.

Certified competition-contract UHR price-card compiler with HGP450 and HGP882 roster entries, decoder, and 2-stage `Program-League` pricer (`circuit_ir.py`, `compact_surgery.py`, `schedules.py`, `surgery_compiler.py`, `hybrid_bridge.py`, `aut_and_inj.py`, `witness_audit.py`, `referee_bridge.py`, `program_pricing.py`, `uhr_cards.py`) with 3-zone IR, $2k$ Choi verification, 9-tick BB & hook-preserving merged schedules, `ps_radius=6` local-corner injection, exact Blossom MWPM + Telescoping Relay-BP+OSD-CS+B&B oracle (`accel/`), strict Rule 7.6 bounds, and exact 2-stage `[[15,1,3]]` pricing (`P0`–`P8`), and multi-slot UHR–surface interface exporter (`competition_export.py:export_uhr_surface_multislot_interface_card`)

Battery: selftest

### `ftqc_codes`

certified facts about CSS codes (`ftqc_codes-receipt-1`): n, k, d_X, d_Z, t and lightest stabilizers as intervals with witnesses and the proof leg behind each lower bound (enumeration, SAT with re-checked LRAT, Lean 4 on Lean-QEC (Ehatamm, Lee, Wu, Tao, arXiv:2605.16523), BCH, cuts, concatenation, symmetry orbits); construction and logical-basis receipts for high-rate families (including Pinnacle GB, Lifted-Surgery Radial/2BGA, Oratomic cyclic LP, and Mitten codes); signed code-action receipts; GF(2^s) self-dual qudit bases and quantum Reed--Solomon binarization (`galois_qudits.py`, `quantum_rs.py`)

Battery: partial (the SAT leg needs cadical, the Lean leg needs lake and a built Lean-QEC; both skip with a named line otherwise)

### `ftqc_compose`

[standard grid decode/compute error floor](../../ftqc_experimental/compose/STANDARD_DECODE_GRID.md), [certified native carry-output arithmetic](../../ftqc_compose/RUNWAY_ADDER.md#eight-bit-public-addition-with-an-overflow-output), [joins of certified operations](../../ftqc_compose/README.md), including [two-stage carry bounds and a 512-bit workload](../../ftqc_experimental/compose/CARRY_HANDOFF.md) and [three stages with a physical rail-window shift](../../ftqc_experimental/compose/RAIL_WINDOW_SHIFT.md), [their protected packed fetch](../../ftqc_experimental/compose/PACKED_FETCH.md), and a [complete 512-bit CRT coset adder](../../ftqc_experimental/compose/CRT_ADDER.md), a [264,034-qubit polynomial implementation](../../ftqc_experimental/compose/POLYNOMIAL_ADDER.md), the [54-tick radix implementation and 512-bit Cuccaro comparison](../../ftqc_experimental/compose/CUCCARO_COMPARISON.md), the [shared-gauge reverse Toffoli](../../ftqc_experimental/compose/PROTECTED_REVERSE.md), [three active forward stages](../../ftqc_experimental/compose/PROTECTED_FORWARD_THREE.md), the [complete modular-share Cuccaro evaluator](../../ftqc_experimental/compose/MEASURED_SHARE_ADDER.md), and a [certified packed writeback](../../ftqc_experimental/compose/PACKED_WRITEBACK.md): typed contracts and level reduction after He, Nguyen and Pattison (including `verified-gadget` discharge), [extended-rectangle renormalization and threshold lower bounds](../../ftqc_compose/GUIDE.md#discharged-level-reduction-and-multivariate-renormalization), local-stochastic and [fault-cone tail bounds](../../ftqc_compose/GUIDE.md#tail-bounds-over-fault-cones), [purification-tree contracts](../../ftqc_compose/GUIDE.md#filter-calculus-for-purification-trees) under independent or local-stochastic noise, the [closure of a two-level program](../../ftqc_compose/GUIDE.md#closure-of-a-two-level-program) from the noise condition alone, [regions of several noise rates](../../ftqc_compose/GUIDE.md#regions-of-several-noise-rates), [schedule volumes](../../ftqc_compose/GUIDE.md#volume-of-a-schedule), [whole-algorithm space-time and error certificates (`algorithm-cert`, `multi-call-runway-adder`, physical `and2` factories)](../../ftqc_compose/GUIDE.md#algorithm-space-time-and-error-certification), distillation carried into a logical T; compiled surface PPR & two-stage factories (`surface_magic_factory.py`), pooled corridor retry banks, spectator memory & 5-rate Bernoulli Peierls; Pinnacle in-block & Oratomic 5-block magic accounting (`inblock_factory.py`); concatenated quantum RS-over-BB engine `concat-rs-bb` (`rs_over_bb.py`, `rs_over_bb_gates.py`, `rs_over_bb_bicycle.py`); [composed 2D-yoked surface storage cards (`concat-yoked2d`): grid yoke-bus merged codes, padded check super-instances, sector-union Peierls pricing and the ERR-5 epoch bound](../../ftqc_compose/GUIDE.md#composed-2d-yoked-surface-storage-cards-concat-yoked2d-uhr-ftqc-concat-card-v1) (`yoke_bus.py`, `concat_card.py`; referee-format cards from sampled component cards: [`yoked2d_card.py`](../../ftqc_compose/GUIDE.md#composed-2d-yoked-cards-from-sampled-component-cards-yoked2d_cardpy)); [composed RS-over-gross storage cards (`concat-rs-over-gross`): GF(2^11) GRS outer code, frozen round generator, exact ERR-7 fallback bound](../../ftqc_compose/GUIDE.md#composed-rs-over-gross-storage-cards-concat-rs-over-gross-uhr-ftqc-concat-card-v1) (`rs_concat_card.py`); `ftqc_algo_cert-4` QASM3 DAG/Window-Wall/clock enforcement (`qasm_dag.py`), GF(2) transversal-CCZ verification (`transversal_ccz_verify.py`), and certified qLDPC magic factories (`qldpc_magic_factories.py`)

Battery: selftest

### `ftqc_decoders`

checks of concrete decoders in exact arithmetic (BP+OSD, BP+LSD, Relay-BP, Union-Find, Blossom matching, SSF with metachecks, SAT minimum-weight): exhaustive radius certificates at small radius, trapping-set witnesses, logical-error bounds under printed assumptions, all-order [matching-graph Peierls bounds](../../ftqc_decoders/GUIDE.md#matching-graph-peierls-enclosure-matching_peierls) for surface codes and [exhaustive cluster-Peierls bounds](../../ftqc_decoders/GUIDE.md#hypergraph-cluster-peierls-enclosure-cluster_cert) for qLDPC codes under localized decoders, a [two-sided linked-cluster enclosure](../../ftqc_decoders/GUIDE.md#linked-cluster-enclosure) for localized decoders, [exact eigenvalues](../../ftqc_decoders/GUIDE.md#exact-eigenvalue-by-the-web-expansion) of small problems to all orders, Stim `.dem` and sinter interchange, exact Bernoulli MGF & 5-rate J3 noise in `matching_peierls`, audited external decoders (Tesseract, PyMatching, ldpc); zero-float Table 7 DMem Relay-BP (`relay_bp_exact.cpp`), open-source ILP (`open_ilp.py`: HiGHS/CP-SAT), two-stage HGP pipelines (`two_stage.py`, `hgp_benchmarks.py`)

Battery: selftest

### `ftqc_distance`

[certified circuit-distance toolchain](../../ftqc_distance/GUIDE.md): referee-DEM export with merged-mechanism provenance and Stim symptom-set cross-check, independent CSS lifting-condition check, dual-lineage witness replay, strict zero-float receipts (`ftqc_distance-cert-1`), idempotent triangular-root sharding/merge, and wrappers for tropidist, QEDist, SAT+LRAT, HiGHS, host-gated Gurobi, BP-OSD random-eta, evolutionary ISD, and GPU sQetch

Battery: selftest (external engines skip cleanly when absent)

### `ftqc_extractors`

[logical measurements on encoded memory](../../ftqc_extractors/README.md): static, phenomenological and circuit-level receipts for HGP, BB144 and general CSS surgery and extractors, transversal block readings, Clifford+T compilation onto installed couplers, logical T with an ideal magic state, in-situ injection

Battery: selftest

### `ftqc_extractors.inblock`

Old name: `season0_inblock_gadgets_lpu_genecs_2026_12_22`.

IBG1 in-block Pauli measurement gadgets for BB codes (`[[144,12,12]]`, `[[288,12,18]]`): self-contained GeneCS synthesizer (`arXiv:2605.21746`), shift-automorphism operator coverage, gadget-to-DEM pipeline, and `P0`–`P8` selftests (paired with `ftqc_extractors/lpu*.py`)

Battery: selftest

### `ftqc_faults`

physical faults in scheduled Clifford circuits: the audit engine (location faults in one circuit) and the ZX engine (fault equivalence between circuits), with a bridge that checks both on the five-ancilla Steane extractor. The audit engine gives the fault model, circuit and fault distance as intervals with replayable witnesses, strict fault tolerance at low order and a location census, by exact enumeration and SAT with a re-checked LRAT proof, optionally cross-checked against Stim; the ZX engine computes w-fault equivalence two independent ways, checks ZX rewrite proofs, synthesizes cat/Shor/Steane gadgets and flag decoders after Rodatz, Poór and Kissinger (arXiv:2506.17181v4), and writes exact-rational stochastic gadget contracts (`ftqc_faults-zx-contract-1`). [Guide](../../ftqc_faults/GUIDE.md)

Battery: partial (the SAT leg needs cadical, the Stim leg needs the stim package; both skip with a named line otherwise)

### `ftqc_gadgets`

what a gadget with its decoder does to an arbitrary encoded input: the properties of Aliferis, Gottesman and Preskill at low order with replayable counterexamples, zero-postselection Steane gadgets with [coherent channel certificates and extended-rectangle malignant-pair enumerators](../../ftqc_gadgets/GUIDE.md#unconditional-coherent-channels-and-extended-rectangle-malignant-pairs), refinement and composition receipts, a coordinate-locality certificate for large codes, two-level receipts, purification-tree certificates, fault cones of whole correction schedules ([worked example](examples-ftqc_gadgets.md#trace-a-fault-through-a-correction-schedule)), signed surgery instruments and staged switched-T and pieceable-CCZ gates

Battery: selftest

### `ftqc_lang`

[hermetic zero-float gas-metered AST-sandboxed competition entry DSL](../../ftqc_lang/GUIDE.md) (`ftql-2`/`v2.1`, `.ftq`, optional `max_int_bits=None` + `max_arith_gas`), canonical `ftqc_cert_ir-1` IR, mechanical `trust_boundary.py` provenance registry, hash-verified `cert_cache.py`, timer/scheduler verifier, `9`-engine legacy lifter/compiler, `E1`–`E3` physical/`LS`-additive `placed_factory` extensions, dual `volume`/`latency` tracks, and orthogonal `composed-zones-1` hybrid engine (`C105`–`C170`)

Battery: selftest

### `ftqc_lppm.factories`

Old name: `ftqc_lppm_factories`.

[exact zero-float L-PPM compiler, optimizer, and qLDPC/catalytic auditor](../../ftqc_lppm/GUIDE.md): arbitrary CSS/`BinaryFactory`/`BorrowedIdentityFactory` L-PPM compilation (`compile_css_factory`), exact P-Thm-2 `symbol_proof` CCZ->TOF projection synthesis and Frobenius-triorthogonal even-weight code finder (`compile_symbol_ccz_factory`, `search_open_box_r9`, `search_open_box_r12_even`), multi-start DSATUR/`C!` cycle-permutation `V_run` compression (`compress_lppm_schedule`), disjoint `Q(omega_8)` statevector & CPTP catalyst/W1-EC receipt verifiers (`statevector_verify_lppm`, `catalytic_lppm`, `qldpc_audit`), SPEC-§4.3 competition champion DAG rewirer (`champion_wiring`), and GF(2)-pivot mixed-fleet surgical optimizer (`mixed_fleet_opt`: `surgical_optimize_champion_dag`, `pack_1d_hetero_batches`, `gf2_independent_syndrome_pivots`, `P0`–`P6`)

Battery: partial (P4 competition-verifier leg needs `COMP_ROOT` or sibling `comp/` checkout; skips with named line otherwise)

### `ftqc_lppm.msd`

Old name: `ftqc_qldpc_msd`.

[Symmetry-certified qLDPC, Reed-Muller & algebraic magic-state factory tools](../../ftqc_lppm/GUIDE.md): 3D abelian tricycle/quasi-cyclic/AG codes, zero-float symmetry certificates (`sym_cert_builder.py`), extended-BCH triorthogonal builders (`ebch_triorth_builder.py`), exterior-algebra `RM(2,9)`/`RM(2,8)` dense packers (`rm2_exterior_packer.py`), slot-transitive cyclic/multi-block search (`cyclic_sym_search.py`), output-CZ-tolerant sparse & Pure Z-Projection direct-readout compilers (`sparse_lppm_compiler.py`, `pure_z_projection_compiler.py`) (plus heterogeneous multi-state `make_hetero_bundle_spec` / `slot_specs`) with `P0`-`P8` controls

Battery: selftest

### `ftqc_lppm.peak`

Old name: `ftqc_lppm_peak`.

zero-float peak-qubit × duration (`V_box`) and total-volume (`V_total`) optimizer for L-PPM FTQC schedules, factories, and DAG buffers (`optimize_factory_peak`, `optimize_factory_vrun`, `joint_optimize_buffer_and_jit`, `joint_optimize_vtotal`)

Battery: selftest (P4 data-gated on `COMP_ROOT`)

### `ftqc_lppm.reference`

Old name: `lppm_reference`.

[literature reference witnesses](../../ftqc_lppm/GUIDE.md) for the L-PPM magic-state arithmetic competition: temporary-AND/unary-iteration/QROAM/adder/GF(2^n) emitters with a fixed ASAP scheduler, exhaustive factory-stack enumeration scored by the competition's verify.py, circuit × factory factorial cells, and Stride-2 Cubic Ghost Exorcism (`cge_uncompute.py`)

Battery: selftest

### `ftqc_magic`

exact statements about magic-state factories (binary, PPR, GF(2^s) trace and non-triorthogonal codes for T, CS, CCZ, CCCZ) under the standard input-error model, check-qubit recycling, Clifford-hook cultivation distances, open-boundary escape gaps, analytical SOFT cultivation and live surface transfers, qLDPC CCZ factories, and pipeline contracts with correlation rules (`ftqc_magic-receipt-1`); also, without receipts, [noisy circuits with one physical T layer](../../ftqc_magic/GUIDE.md#physical-transversal-t-sources): code screen, exact fault evaluator, encoders, surgery into surface patches, and the merge that consumes a delivered patch

Battery: selftest

### `ftqc_non_css`

[loosely coupled FTQC companion for non-CSS codes and rate-one-half codes at n ≥ 1000](../../ftqc_non_css/GUIDE.md): stabilizer codes as symplectic bit masks with halving folds, Pauli distance proofs (`prove-distance`: CaDiCaL LRAT, symmetry-sharded `SBNB1` with an optional C++ search), Knill, Steane and flagged extraction circuits with compiled Shor-cat Steane/Knill ancilla factories (`ancilla_factory.py`), Stage-I LRAT trapping fixtures (`stage1_*.json`), and cryptographically distance-bound two-stage percolation certificates (`ftqc_non_css-percolation-2`; Stage-I contraction, Stage-II Kotecký–Preiss on the orbit quotient) whose threshold does not depend on n; enters `ftqc_compose` as `windowed-percolation-cert` and `windowed-symplectic-cluster-cert` (`ftqc_non_css-cluster-1`, `two_round_symplectic.py`, compiled Mode S2 SPAM, `cross_code_bridge`) with pinned `noise_rates` (`ftqc_problem-3`)

Battery: selftest (CaDiCaL and C++ legs skip with a named line)

### `ftqc_uhr_gadgets`

[certified non-Clifford gadgets for ultra-high-rate qLDPC blocks](../../ftqc_uhr_gadgets/GUIDE.md): generalized 2-block diagonal automorphism lifting (`two_block_automorphisms.py`), interleaved $Z_P$-equivariant CPM-PP schedules (`interleaved_schedules.py`, `group_lp_uhr_fast`), Maskara convolved Stage-0 seeds (`convolved_seed.py`), $GF(2^6)$-parallel outer Quantum Reed–Solomon + sound Bayes `[8,1,2]_8` two-tier RS-CCZ factories (`two_tier_uhr_factory.py`), and exact bipartite Moore/Higman girth-8 bounds plus depth-1 asymmetric transversal-CCZ CSS factories (`girth_and_ccz_codes.py`)

Battery: selftest

### `ftqc_uncompute`

[exact coherent arithmetic channels](../../ftqc_uncompute/GUIDE.md#competition-arithmetic-channel) and logical-level checks of measurement-based uncomputation (HMR with phase fix-ups, after Khattar et al.), spooky pebbling schedules and superposition masks, compositional proofs of [wide arithmetic bound to a correction schedule](../../ftqc_uncompute/GUIDE.md#wide-arithmetic-cuts-and-block-programs), and a rewrite advisor (R1–R7) whose results are re-checked

Battery: selftest

## Short descriptions

### qLDPC and sparse L-PPM magic-state factories: `ftqc_lppm.msd`

See [the `ftqc_lppm` guide](../../ftqc_lppm/GUIDE.md) for 3D abelian group-algebra cup-product search, binary/`GF(8)` `CCZ -> TOF` parity-projection compilation, arbitrary-rank sparse L-PPM scheduling, and Schur-square cultivation boundary checks.

### Certified UHR competition price cards: `ftqc_cards.uhr`

See [the `ftqc_cards` guide](../../ftqc_cards/GUIDE.md) for 3-zone ticked Clifford IR, 3-stage surgery boundary certification (`Claim C1`), Tanner-chord surface-UHR hybrid bridges (`Claim C2`), Claim-C3 sliding-window Relay-BP+OSD decoding, Rule 7.6 fault-witness auditing, and zero-float competition price cards (`P0`–`P8`).

### Circuit distance at scale (`ftqc_distance`)

For competition-scale Stim circuits (10^4 to 10^5 detectors, hyperedge faults, distances 10 to 33), use [`tools/ftqc_distance/`](../../ftqc_distance/GUIDE.md). It exports the referee's exact merged DEM (with `n_det > 512` vs `<= 512` column-order parity and Stim symptom-set cross-check), checks CSS sector lifting independently before splitting, runs external exact engines (`tropidist`, `qedist_exact`, `sat_lrat`, `highs`, host-gated `gurobi`) and heuristic upper-bound searches (`stim`, `bposd`, `isd`, `sqetch`), replays every witness through two lineages, and splits `qedist` cutoffs into idempotent triangular root shards for `remote-cluster` execution with strict zero-float `ftqc_distance-cert-1` receipts.
