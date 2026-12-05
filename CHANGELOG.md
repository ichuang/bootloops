# Changelog

## 2026-12-02 — Golay carry installation and contraction witness

Added the optional all-to-all parity-bus research profile. It installs eight-bit CQ/QQ adders and refuses the physical error budget using the joint depolarizing channel. Existing profiles retain their interfaces. See tools/ftqc_compose/GOLAY_CARRY_REPAIR.md.

All notable changes to BootLoops are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
[Semantic Versioning](https://semver.org/) (1.0.x = fixes and tool additions that change nothing existing, 1.x.0 = changes to existing tools).

## Unreleased

- 2026-12-05. Extended `ftqc_codes` for Tier-1 ultra-high-rate CSS codes (`families_highrate.py`, `codes.py`, `orbit_minweight.py`, `packet_basis.py`, `test_packet_basis.py`): added `CPM_CSS_V1` loader (`load_cpm_text`/`load_cpm_file`), compact CSS CPM-PP frontier codes (`pp104`, `pps110a`, `pp160`, `pp180`, `pp232`, `pp248`, `pp276`), Zhao et al. Table A1/E1 APM codes (`apm2304_i1`, `apm2304_i2`, `apm4608_i1`, `apm4608_i2`) with exact CRT maximal-abelian subgroup linearization (`verify_apm_crt_linearization`, `apm_kasai_code`) and automatic APM automorphism inference in `orbit_minweight.infer_default_automorphisms`, plus `packet_basis.py` implementing odd-`P` finite-field & even-`P` primary-packet decomposition, canonical regular-orbit logical bases, and Maskara et al. group-algebra systematic standard form `(S_X, S_Z, L_info)`.

- 2026-12-04. Corrected cross-noise cluster polynomial evaluation for heterogeneous circuit mechanisms. Regenerate LS comparisons derived from depolarizing receipts.

- 2026-12-03. Added fail-closed `--subshard-depth 3` (`subshard_depth=3` in `cluster_cert.py` and `orbit_cluster_enum.cpp`) with bit-exact C++/Python parity and `SHARD-CONFIG-MISMATCH` enforcement across mixed depths, enabling uniform `(r_a, w, v)` load balancing across large `subshard_mod` values at `w >= 4` circuit and `w >= 6` static.

- 2026-12-02. Added zero-float C++17 orbit accelerators and orbit-compressed KP witnesses (`tools/ftqc_decoders/accel/orbit_cluster_enum.cpp`, `tools/ftqc_codes/accel/orbit_minweight_fast.cpp`, `cluster_cert.py`, `orbit_minweight.py`, `test_cpp_accel.py`): `solve_orbit_kp_tree_witness` compresses KP solving to mechanism orbits (`>480s -> ~64s` on `mitten150_circ_r2`), `aggregate_cluster_shards` / `aggregate_cluster_orbit_shards` bank `kp_witness` and `kp_threshold_witness` with fail-closed `FORGED-KP-WITNESS` replay verification in `evaluate_cluster_polynomial`, and `eval_cluster_orbit_shard_cpp` / `eval_orbit_minweight_cpp` provide sharded zero-float C++17 execution with bit-exact parity (`28–31x` speedup on `bb54`/`gb62`/`na2bga_72`).
- 2026-12-03. Added the opt-in twelve-tick addressed CCZ consumer with fixed primitive costs across measurement outcomes.

- 2026-12-03. Added explicit two-address feedback for scheduled Golay recovery and arbitrary-mask frame transport for CCZ injection.

- 2026-12-03. Added opt-in clocked Golay syndrome correction, parallel preparation, and consumption of scheduled CCZ resources. The existing offline compiler uses the same extraction of its injection layer and retains its wire order and costs.

- 2026-12-03. Fixed non-square cyclic LP modular indexing in `ftqc_decoders/lp_schedules.py` (`lp35_1122` X/Z pullback & orbit lifting); added exact bitmask `_mechanism_power_graph` in `ftqc_decoders/linked_cluster.py`; added 1-WL orbit-collapsed KP witness solver (`solve_kp_tree_witness_orbit`), cached `kp_witness`/`kp_threshold_witness` exports, and live rescaling in `ftqc_decoders/cluster_cert.py`; added closed-box `certify_inblock_distillation_factory` and `windowed-cluster-cert` / `block_packing` wiring in `ftqc_compose/{inblock_factory,algorithm_cert,lowering_audit}.py`.

- 2026-12-02. Added an opt-in rotated surface decode/compute grid baseline with an exact fault floor and primitive tape export.
- 2026-12-02. Added a standard rotated-patch carry compiler, its exact noisy memory exclusion and regressions. Historical native and arithmetic verifiers retain their published behavior.

- 2026-12-02. Documented competition registry trust, v3 lowering scope and versioned carry-profile entry points in the shared FTQC guides.

- 2026-12-02. The new opt-in `ftqc-arithmetic-channel-1` profile checks carry adders and full-width multipliers on arbitrary entangled inputs, including input-dependent phase. The archived `verify_arithmetic_qasm3` API retains its receipt semantics. Cirq and Qualtran exporters now accept explicit named register metadata on circuits without registers. The uncompute battery includes both arithmetic suites.

- 2026-12-02. Added data-only, bounded native carry factorizations and optional empty-layer compaction. Earlier fused/split schedules retain their receipt bytes.

- 2026-12-02. Fixed macro-box floorplan validation to require temporal coverage through the whole active or factory interval. A disconnected set of bands can now return the first uncovered interior tick. Valid touching bands still compose.

- 2026-12-02. Added the native CQ-Add-8 overflow profile and a physical command-fusion ablation to the runway adder. Existing uniform and multicall receipts retain their default outward precision.

- 2026-12-02. Added `ftqc_compose/inblock_factory.py` (`test_inblock_factory.py`): zero-float rational magic-factory contracts (`pinnacle_magic_engine_contract`, `oratomic_five_block_ccz_contract`, `rm15_to_1_exact`, `ccz_batch_8t_exact`) enforcing `CULTIVATION-ESCAPE-GAP` and `BATCH-CORRELATION-MISMATCH` alongside `surface_magic_factory.py`, preserving all `ftqc_magic` SHA-pinned receipts.

- 2026-12-02. Added `ftqc_extractors/mitten_ports.py` (`test_mitten_ports.py`) and `ftqc_gadgets/lifted_surgery.py` (`test_lifted_surgery.py`): canonical square-invertible GF(2)[G] logical basis solver, `LP(Rep(d_rep), B)` magic ports, Pinnacle cyclic seed ports, Mitten `I_B`/`I_H`/`I_F` merged complexes with weight caps (`<=12`/`<=14`), and O(1)-metacheck Lifted-Surgery cones (`M_X H_X == 0`).

- 2026-12-02. Added `ftqc_decoders/lp_schedules.py` (`test_lp_schedules.py`) and wired `schedule="group_lp"` into `cluster_cert.build_qldpc_memory_circuit`: group-algebraic 7-tick 2BGA/GB (`PINNACLE_SAFE_TERM_ORDERS` restoring full `d_circ=6` on `gb62`), 12-tick Latin-square cyclic LP (`radial90`), and 24-layer hook-free Mitten (`mitten150`–`mitten540`) schedules with exact stabilizer pullback checks, spacetime DEM automorphism lifting (`circuit_automorphism_generators`), and `max_group_size` passthrough on `cluster_cert`.

- 2026-12-02. Added `ftqc_codes/lp_mitten.py` (`data/mitten_groups.json.gz`, `test_lp_mitten.py`): adds Pinnacle GB (`gb30`..`gb510`), Lifted-Surgery (`radial198`, `gb210`, `ghp882`, `bb144_lp3x3`, Pandey `na2bga_*`), Oratomic cyclic LP/BB (`lp35_1122`, `lp37_*`, `bb_248`), and Mitten (`mitten150`..`mitten975`, structured mittens) constructors, `verify_square_invertible`, and centralizer automorphism inference in `orbit_minweight.infer_default_automorphisms`.

- 2026-12-02. FTQC receipt provenance, cross-version reproducibility, and standard visualization (`tools/ftqc/`): adds `VERSION` (`1.1.0-dev`), `tools/ftqc/provenance.py` (`bootloops_provenance` stamping SemVer, `git_commit`, `git_branch`, `git_dirty`, `package_source_sha256`, `dependency_source_sha256`, `python_version` across `ftqc_compose`, `ftqc_codes`, `ftqc_decoders`, `ftqc_extractors`, `ftqc_faults`, `ftqc_gadgets`, `ftqc_uncompute` without altering sha-pinned `ftqc_magic`), `tools/ftqc/compat.py` (`SCHEMA_REGISTRY` projecting v1/v2 schemas onto canonical normative `claim`), `tools/ftqc/verify.py` (`EXACT`, `CLAIM-EQUIVALENT`, `SOUND-STRONGER`, `REFUSED`), `tools/ftqc/replay.py` (`replay-at` isolated git worktree replay), `tools/ftqc/migrate.py` (`migrate-spec` converting path-bound `receipt_cache_paths` to `{phaseN_id, phaseN_sha256}` resolved via `--dep-dir`), and `tools/ftqc/viz*.py` (`inspect`, `render` in `svg`/`html`/`md`/`text`, `compare`, and `audit_rendered_output`). Upgrades `ftqc_compose` to emit `ftqc_compose-2` / `ftqc_algo_cert-2` with separated `claim`/`claim_sha256`, `ft_engine_version`, `schedule_layout`, and strict `parse_strict_json` float rejection. Users of legacy `ftqc_compose-1` receipts now see `CLAIM-EQUIVALENT` pass when only additive diagnostics/provenance differ (rather than failing byte-equality), and actionable `SECURITY-UPGRADE` refusals with `replay-at` / `migrate-spec` hints when legacy specs lack SHA-256 cache bindings.

- 2026-12-01. Phase 4 high-rate windowed qLDPC composition & closed-box algorithm certification (`ftqc_compose`): `windowed_cluster.py` adds `schedule`, sector-keyed `permutations` / `use_orbits`, `require_buffer_ge_d` + `distance` (`H8`), `operation_paulis` (`H10`), `linear_ancilla_bridge_qubits`, `sector` projection, and KP / `het_binom` witness exports; `algorithm_cert.py` upgrades `windowed-cluster-cert` to ingest `phase2_qldpc_cluster_certification-1`, `phase3_qldpc_cluster_certification-1`, and `ftqc_decoders-cluster-cert-1` receipts, support `surface-rm15` and refuse `msc3_z_flagged`, fix `peak_factory_qubits` accounting for time-multiplexed factory boxes, and emit `resource_breakdown` (`Q_peak`, `data_qubits`, `surgery_bridge_qubits`, `factory_qubits`, `factory_share_exact`). Certified end-to-end comparisons across 18 workload/noise pairs (`p = 10^-4`) yield `3.77–22.63×` (`IID-Dep`) and `6.91–41.45×` (`LS`) total qubit reductions on memory/Clifford workloads and `7.1–46.3×` data+bridge compression on non-Clifford algorithms (`99.39–99.97%` factory share).

- 2026-12-01. Phase 3 heterogeneous cluster polynomials & linked-cluster tightening (`ftqc_decoders`): `cluster_cert.py` adds exact elementary symmetric polynomial remainder `het_binom` (`_exact_elem_sym_poly`), exact weight-polynomial exports, `evaluate_cluster_polynomial` for zero-re-enumeration multi-`p` curve evaluation, and an O(N) complete-graph prefix/suffix KP witness fast path (`264 s -> <1 s` on `bb144_par_r2`); `linked_cluster.py` adds `heterogeneous=True`, `_solve_het_linked_kp`, and `use_orbits=True` with `_assert_kappa_invariant` (`L12` in `selftest.py`). Tightens `bb54_par_r2` (`p=10^-4`) by `62.4×` to `3.088e-6` (within `1.54×` of independent Stim+`ldpc` BP+OSD MC) and `bb72_par_r2` by `64.6×` to `9.447e-6`, with 100% soundness confirmed against `exact_eigenvalue`, Stim+`ldpc`, and same-decoder MC.

- 2026-12-01. Phase 2 local decoder radius & Burnside orbit compression (`ftqc_decoders`): adds `local_cluster_decoders.py` (`decode_local_mwd`, `decode_cluster_grow`, `decode_local_bp_lsd`, `generate_check_automorphism_group`, `decode_equivariant_localized`) wired into `effective_distance.run_decoder`; upgrades `cluster_cert.py` with `eval_cluster_orbit_shard` (with subshard modulo partitioning, stabilizer-ambiguity fallback, and per-shard syndrome caching), `aggregate_cluster_orbit_shards`, and `use_orbits` support in `certify_cluster_peierls` (`L11` in `selftest.py`). Eliminates all `w=3,4` BP+OSD trapping sets on static BB144 (`t_cl=4`, `498.7M` clusters compressed 27.4× to `18.2M` raw evaluations, `ler_hi=1.221e-14`) and certifies `t_cl=2` (`0` fails at weights `1,2`) on `bb54_par_r2` (`w=3`), `bb72_par_r2` (`w=3`), `bb144_par_r2`, and `gb54_par_r2` (`w=2`).
- 2026-12-01. Phase 1 high-rate qLDPC degree-wall breakthrough (`ftqc_decoders`): `cluster_cert.py` adds exact-rational heterogeneous BFS-tree / Kotecký–Preiss witness solver & verifier (`solve_kp_tree_witness`, `verify_kp_tree_witness`, `compute_kp_threshold_and_tail`), depth-optimal 7-tick cyclic BB/GBB (`build_bb_parallel_memory_circuit`) and bipartite edge-colored CSS (`build_css_colored_memory_circuit`) schedules with `sector`-projected `problem_from_circuit_for_cluster`, lifting `bb54`/`bb72`/`bb144`/`gb54`/`hgp58` circuit thresholds above `10^-4`; adds `hypergraph_peierls.py` (`certify_hypergraph_mwd_peierls`) for `G_mech^1` Kovalev–Pryadko optimal-MWD bounds; `matching_peierls.py` adds adaptive `auto_l_exact` stopping (`tail_ratio_target=1/100`) to prevent `LS` truncation plateaus (`L9`, `L10` in `selftest.py`).
- 2026-11-30. `ftqc_compose` gains `surface_magic_factory.py` (`certify_surface_t_injection`, `certify_surface_rm15_factory`, `certify_surface_ccz_factory`, `audit_msc3_cultivation_gap`) and extends `algorithm_cert.py` with `"windowed-matching-peierls"` and `"windowed-cluster-cert"`, enforcing `12/12` planted-cheat controls (`C1`–`C12`: `UNVERIFIED-RADIUS-FORBIDDEN`, `INSUFFICIENT-BUFFER`, `HEURISTIC-SURFACE-FORBIDDEN`, `CULTIVATION-ESCAPE-GAP`, `NON-LOCAL-DECODER-REFUSED`) with zero `0.1(100p)^((d+1)/2)` heuristics (`test_surface_magic_factory.py`).
- 2026-11-30. `ftqc_compose` gains `windowed-cluster` (`tools/ftqc_compose/windowed_cluster.py`, `test_windowed_cluster.py`): zero-float windowed spacetime composition enforcing overlapping commit+buffer windows, live-wire idles (`MISSING-LIVE-IDLE`), causal feed-forward (`NON-CAUSAL-FEEDFORWARD`), 2D-Grid adjacency, continuous 3-patch `ZZ -> XX` matching-Peierls certification without ideal intermediate resets, and adaptive two-window qLDPC surgery (`HGP8`, `BB18`) with convexity bounds.
- 2026-11-30. `ftqc_decoders` gains `cluster_cert` (`tools/ftqc_decoders/cluster_cert.py`): zero-float connected-cluster exhaustion (`eval_cluster_shard`, `aggregate_cluster_shards`, `certify_cluster_peierls`) requiring a provably local base decoder (`localized`, `bp_lsd`, `union_find`, `cluster_mw`), verified code/DEM symmetry orbit checks (`verify_problem_orbits`), `qldpc_memory` flagged/unflagged circuits (`build_qldpc_memory_circuit`, `problem_from_circuit_for_cluster`), and truncated cluster-Peierls rational bounds (`L8_cluster_cert`, `GUIDE.md`).
- 2026-11-30. `ftqc_decoders` gains `matching_peierls` (`tools/ftqc_decoders/matching_peierls.py`): zero-float circuit-to-matching-graph extraction, 2-sheet shortest-path `d_circ`, non-backtracking transfer-matrix walk DP, and pure-rational Collatz-Wielandt spectral-radius tail bounds for graphlike `surface_memory` circuits and DEMs under both `depolarizing` and `local-stochastic` noise (`L7_matching_peierls`, `GUIDE.md`).

- 2026-11-29. Whole-algorithm space-time and error certification (`algorithm-cert`, `multi-call-runway-adder`). `ftqc_gadgets.cones` and `ftqc_compose.volumes` add single-block transversal Clifford operations (`H`, `S`, `Sg`, `X`, `Z`, `Xg`, `Zg`, enforcing self-dual CSS checks `hx == hz` on `H`/`S`/`Sg`) and single-level `t1` magic delivery, with physical `Direct` planted-fault checks. `ftqc_compose` adds `algorithm_cert.py` (`kind: "algorithm-cert"`, schema `ftqc_algo_cert-1`), `magic_factories_physical.py` (bottom-up inner-Golay and 64-leaf outer purification `and2` contracts derived from elementary rate `p`), and `multi_call_runway.py` (`kind: "multi-call-runway-adder"`, exact `K`-carry tent-overlap identity and shared-tick routing envelope for consecutive encoded additions without intermediate decoding). Existing `cones` and `ftqc_compose` callers see unchanged outputs.

- 2026-11-29. Documentation: the all-level `renormalize` chain now cites the Lean lemmas of `FTQC/ExRec` in [Lean-FTQC](https://github.com/QMITcode/Lean-FTQC) for truncated extended-rectangle disjointness, the cut-owner partition, the product bound under local-stochastic noise and the abstract contraction induction. The level-reduction step stays an external theorem, and no gadget, pair count or threshold value is proved in Lean. The `closure` receipt cites the current Lean-FTQC commit.
- 2026-11-29. The Lean theorems behind the `closure` study now live in the repository [Lean-FTQC](https://github.com/QMITcode/Lean-FTQC), a Lake project in the namespace `FTQC`. The `formalization` field of the receipt names them `FTQC.Main.two_level_closure`, `FTQC.Main.steane_bound` and `FTQC.Main.steane_circuit_bound`, and gains a `source` entry with the repository, commit and files; `FTQC.md` and the `ftqc_compose` guide cite the same.
- 2026-11-29. Documentation: `tools/FTQC.md` gains a passage, "What is machine-checked", on the two Lean results behind the `closure` chain (the probabilistic theorem, and for the banked two-level Steane example the deterministic premises as well, with the bound 3.450e-12 for an X-type logical error), what the proof changed (retried checks enlarge the cones, the Z sector has only a gauge statement, the sharing premise is weaker than stated) and what it does not cover. The gap lists of `FTQC.md` and of the `ftqc_compose` and `ftqc_gadgets` guides say the same.
- 2026-11-28. The `formalization` field of the `closure` study gains an `end_to_end` entry for the banked two-level Steane example: the Lean theorem `Main.steane_circuit_bound`, which proves the cone theorem, the filter rule and the acceptance rule in a circuit-level pattern model and bounds the X-type logical error of the output by 3.450e-12 with no deterministic premise. The entry lists how that bound differs from `upper` (5.121e-13), which the formal proof does not derive from the circuits.

- 2026-11-28. Certified the [six- and seven-gate shared-gauge Cuccaro midpoint](tools/ftqc_compose/PROTECTED_REVERSE.md), [three protected forward stages](tools/ftqc_compose/PROTECTED_FORWARD_THREE.md) and [whole 512-bit adders with a measured modular share](tools/ftqc_compose/MEASURED_SHARE_ADDER.md), including two consecutive calls.

- 2026-11-28. Certified a [native surface carry pair with measured feedback](tools/ftqc_compose/PROTECTED_PAIR.md), the [512-bit Cuccaro midpoint and reverse sum](tools/ftqc_compose/PROTECTED_PAIR_SUBSYSTEM.md), and [eight complete 512-bit commands](tools/ftqc_compose/CUCCARO_TOP_SLICE.md) on both menus.

- 2026-11-28. Certified a [512-bit radix polynomial adder](tools/ftqc_compose/RUNWAY_ADDER.md) at 5,060,880 qubit-ticks. The [Cuccaro comparison](tools/ftqc_compose/CUCCARO_COMPARISON.md) includes a physical non-Clifford handoff, a complete surface-based Toffoli, a long-duration quantum memory bank and lower bounds on the protected carry interface.

- 2026-11-28. The `closure` study of `ftqc_compose` reports a `formalization` field: the Lean theorem that proves its probabilistic step, how the formal bound differs from `upper`, and, for the banked two-level Steane example, the formally evaluated bound 5.299e-13 against the printed 5.121e-13 ([guide](tools/ftqc_compose/GUIDE.md)).

- 2026-11-28. Certified [four forward carries and a packed x₃ sum](tools/ftqc_compose/PACKED_FOUR_WINDOW.md) on a revised receiving bank using physical zero-bus preparations, terminal raw-bus readout, and a conditional Golay margin bound.

- 2026-11-28. Extended the [surface comparison](tools/ftqc_compose/CUCCARO_SCREEN.md) to reversible MAJ/UMA with native Toffolis and certified a [first physical gauge switch](tools/ftqc_compose/CUCCARO_GAUGE.md) in the surface-based T and H sequence.

- 2026-11-28. Verified the [original packed writeback](tools/ftqc_compose/PACKED_WRITEBACK.md) with a transported terminal decoder, a [complete polynomial-field adder](tools/ftqc_compose/POLYNOMIAL_ADDER.md) on 264,034 qubits, [mixed-distance Cuccaro resource bounds](tools/ftqc_compose/CUCCARO_SCREEN.md), and [physical gate joins](tools/ftqc_compose/CUCCARO_CLIFFORD_JOIN.md) for the baseline.

- 2026-11-28. Added a [two-pass square-lattice cyclic router](tools/ftqc_gadgets/CYCLIC_MESH.md) with fixed positions for arbitrary quantum symbols and a uniform 129-tick deadline through modulus 433. The [512-bit polynomial route audit](tools/ftqc_gadgets/examples/polynomial-routes-512.receipt.json) replays all 18,868 shifts through modulus 467.

- 2026-11-28. Added the [45-tick fused packed BCH fetch, carry and sum writeback](tools/ftqc_gadgets/BCH_FUSED.md) and a Golay/QR47 terminal decoder based on independent binary functions of the Pauli error.

- 2026-11-28. Added a [protected packed BCH fetch with three carry stages](tools/ftqc_compose/PACKED_FETCH.md), a selective writeback diagnostic, and a [complete 512-bit adder on a fixed CRT coset encoding](tools/ftqc_compose/CRT_ADDER.md) with exhaustive digit routing and terminal decoder bounds.

- 2026-11-28. Added [three consecutive carries with physical window transfer](tools/ftqc_compose/RAIL_WINDOW_SHIFT.md), signed intermediate-cut checks, a cyclic QR distance proof, and full spectator accounting at 512-bit occupancy.

- Added replayable [protected carry handoffs](tools/ftqc_compose/CARRY_HANDOFF.md), graded Reed–Muller decoder bounds, six-tick one-hot rail circuits with packed BCH spectator storage, a timed cross-grade Bell relay, and a 512-bit logical Fourier approximation budget.

- Zero-postselection Steane extended rectangles and multivariate renormalization. `ftqc_gadgets` adds explicit lookup-table and causal mid-circuit Pauli-frame decoders (`Decoder.rule` type `"table"` and `at_tick`), zero-postselection flagged Goto Steane preparations (`prep:steane,zero,goto`, `prep:steane,plus,goto`), unconditional Knill and Steane error correction (`anc=goto`), cross-sector-compensated logical `S` (`phase_s:steane,anc=goto`), extended rectangles (`exrec:steane,ROLE`), unconditional coherent channel certificates (`--coherent`), and exact two-location malignant-pair and rational depolarizing-pair enumerators (`--malignant-pairs`, `exrec_malignant_pairs`). `ftqc_compose` adds `"op": "verified-gadget"` in `level` studies (discharging Definition 4.8 without `assume-4.8` premises) and the `renormalize` study certifying positive rational threshold lower bounds, level-by-level rate trajectories and workload compilation coupled to `rm15-distill`, `staged-gadget` and `ftqc_uncompute` receipts.
- `ftqc_decoders` gains the `exact_eigenvalue` study: the exact logical eigenvalue of a small decoding problem to all orders, by the web expansion (every syndrome decoded once, Walsh transform of the decoder's sign), with the signed fault-set counts at every weight and the series of log λ; `per_round_series` extracts the coefficients of the logical decay rate per round from memories of consecutive length. The `closure` study and the guide now state that the two-level bound covers outer decoding events and outer ancillas.
- FTQC bounds without independence. `ftqc_compose` gains a filter calculus for purification trees under local-stochastic noise alone (`"noise": "local-stochastic"` on `filter-contract`; covers by sets of fault sources, and the first accepted attempt in place of conditioning), two-level `cone-bound` under the same noise with moment contracts, the `closure` study that chains trees and cones into one bound whose only probabilistic premise is the noise condition, and the `regions` study of several noise rates. `ftqc_decoders` gains the `localized` decoder and the `enclose_linked_cluster` study, a two-sided enclosure from a convergent cluster expansion. [`tools/FTQC.md`](tools/FTQC.md) now opens with the fault-tolerance problem as a perturbative problem and states the main theorem.
- FTQC documentation rewritten. [`tools/FTQC.md`](tools/FTQC.md) now goes from the argument the eight tools check to their conventions, a section on what they do not do, measured battery times, how receipts connect and worked examples ordered by size; its figure is redrawn by level. Every FTQC `GUIDE.md` follows the toolkit sections (KIND, PURPOSE, SCOPE, USE-WHEN, NOT-FOR, INVOKE, INPUTS, OUTPUTS, GATES, FOOTGUNS, KNOWN GAPS, CREDIT), with measured battery numbers and promotional wording removed. Documented gaps include the unverified radius input of the `ftqc_decoders` cluster bound, the heuristic surface-code error formula in `ftqc_magic` pipelines, and the 10⁻⁹ acceptance floor of `ftqc_magic` cultivation receipts when Lp ≥ 1. No code changed.
- The eight FTQC tools now share signed code-action receipts for permutations, local Cliffords and folds. Measurement orbit replay, installed schedules and single-fault spread, decoder ensembles, RM15 frames and reaction pricing are described in the [FTQC guide](tools/FTQC.md#code-automorphisms).
- The LP(8,4) comparison now verifies both implementations on the same ordered slots and records the single-fault counterexample for the translated schedule.
- The FTQC engines are reached only through `ftqc_faults`: the forwarding packages `tools/ftqc_audit` and `tools/ftqc_zx` and the flat shim `tools/qeccert.py` are removed, and the engine guides move to `tools/ftqc_faults/audit/` and `tools/ftqc_faults/zx/`. One `ftqc_faults` battery entry now runs the audit battery, the ZX battery and the bridge tests (58 entries in all). Receipt schemas are renamed `ftqc_faults-audit-receipt-1` and `ftqc_faults-zx-contract-1`; verifiers no longer read the pre-release `qeccert-`, `faultcert-` and `gadgetcert-` schemas, and the `QECCERT_*` environment variables are gone (use `FTQC_CODES_CADICAL`, `FTQC_CODES_LAKE`, `FTQC_CODES_LEANQEC`). `ftqc_uncompute` adapter names drop the old prefix (`audit_available`, `zx_available`, `kmx_clifford_to_audit_ticks`, `audit_clifford_hmr`, receipt field `audit_version`), and the ZX contract field `filter_calculus_v3a` is now `filter_calculus`.

## 1.0.2 (2026-10-22)

### Changed
- License of six files and one block. `tools/winnow/ibplapper/adapters/user_system.py`, `tools/kira-stack/parallel_kira_gen.py`, `tools/kira-stack/parallel_kira_gen_uds.py`, `tools/ffcapital/harvest_ffsave_eta.py` and `tools/ffcapital/harvest_ffsave_2var.py` move from MIT to GPL-3.0-or-later; `tools/eichler/genus2/conic_fast.py` moves to GPL-2.0-or-later; one block of `upgrades/Eichler.jl/src/siegel.jl` (the transvectant calls of `igusa_clebsch`) is LGPL-3.0-or-later. Because the package `ibplapper` imports `user_system.py`, `ibplapper` as imported is a combined work under GPL-3.0-or-later (see `tools/winnow/NOTICE`, which also says how to make an MIT-only build).
- Eight more files carry a compound license identifier, MIT and a second license for a derived portion (`upgrades/Eichler.jl/src/siegel.jl`, above, carries MIT AND LGPL-3.0-or-later): `__init__.py`, `attack_primitives.py`, `primitives.py` and `test_primitives.py` in `tools/baller/vendor/certlane/` (MIT AND CC-BY-4.0); `tools/baller/vendor/geo/mc.py`, `tools/nestor/ladder.py` and `tools/wayfinder/quad.py` (MIT AND BSD-3-Clause); `tools/terrier/lattice/genus_enum.jl` (MIT AND BSD-2-Clause); the license field of `tools/winnow/pyproject.toml` also changes, from MIT to MIT AND GPL-3.0-or-later.

### Fixed
Credits, notices and license headers for code and data derived from other authors' work. The edits are
comments, headers, documentation and notice files, with the hash tables of the files whose headers changed
regenerated. No computed result changes; the only changes to program output are printed messages and help
texts: two messages in `counterweight`, one in `pmflow detect`, three error messages of
`wayfinder/boundary.py`, the first line of the usage text of `leviathan.jl`, and the help texts of `pmflow`,
of `seedling/audit.py` and of `emit_receipt.py` in `frobenius-boundary`. The description string in
`tools/landau-alphabet/graph_specs/box1l.json` is also corrected; a program that reads that file can echo it.
The license changes are listed under Changed above.

- `leviathan`: the package is a Julia port of the Euler-characteristic-drop method of Chestnov, Crisanti and Giroux (arXiv:2606.29612), in part translated from their Mathematica code and from DiscKosky by Crisanti, Lippstreu, McLeod and Polackova; the statement that no code was copied or translated is withdrawn. README, `PATCHES.md` and source headers corrected, equation numbers corrected, a package `NOTICE` added.
- `dipstick`, `maxcut`: both name the Leviathan engine they call and its authors; `dipstick` credits Pak and Smirnov for the region enumeration.
- `SOFIA.jl`: the header of `src/effortless.jl` cites the Effortless thesis and states the differences from Effortless.m.
- `Eichler.jl`: one block of `src/siegel.jl` follows FLINT's `g2_covariants.c` (Jean Kieffer) and is marked LGPL-3.0-or-later, with `NOTICE` and the license text added.
- `eichler`: `genus2/conic_fast.py` carries six statements of SageMath's `mestre.py` and now has the GPL-2.0-or-later header that `mestre_port.py` has.
- `baller`: `vendor/certlane` is a port, into ball arithmetic, of the alert layer of INGV's matPTF (CC BY 4.0); `vendor/geo/mc.py` follows pyCSEP's Poisson L-test simulation (BSD-3-Clause); `pvand` is the Björck-Pereyra solver as coded by John Burkardt (MIT). File headers and `tools/baller/NOTICE` added.
- `wayfinder`: `boundary.py` states that its vacuum table, SingleMass prefactor and ending-value rule are a Python port of AMFlow.cpp routines (after AMFlow by Liu and Ma); the package ships their MIT notices and the mpmath notice in `tools/wayfinder/NOTICE`.
- `pmflow`: cites Z.-F. Liu and Y.-Q. Ma, arXiv:2201.11636, and says its fixed-point observation was made on our AMFlow.cpp build.
- `winnow`: the reader `ibplapper/adapters/user_system.py` follows Kira's parser and is now distributed under GPL-3.0-or-later with the Kira Developers' notice (`NOTICE`, `LICENSE-GPL-3.0`).
- `kira-stack`: `parallel_kira_gen.py` and `parallel_kira_gen_uds.py` follow Kira's source and are now distributed under GPL-3.0-or-later with the Kira Developers' notice (`NOTICE`, `LICENSE-GPL-3.0`).
- `ffcapital`: `harvest_ffsave_eta.py` and `harvest_ffsave_2var.py` carry the first 40 entries of FireFly's prime table and follow its state-file writer; they are now distributed under GPL-3.0-or-later with the FireFly authors' notice (`NOTICE`, `LICENSE-GPL-3.0`).
- `seedling`, `ratfit`: credits and wording corrected.
- `terrier`: the genus traversal in `lattice/genus_enum.jl` is credited as adapted from Hecke.jl (BSD-2-Clause), with the notice in `tools/terrier/NOTICE`; the license statement for the arXiv:2107.09064 data corrected.
- `popcorn`: `twowindow_sim.py` credits twosfs (Rice, Fenton, Novembre, Desai; MIT) for its seed-hash function and branch-spectrum call, and Fenton et al. for the two-site test; `tools/popcorn/NOTICE` added.
- `clinch`: the certpass adapter says which lines are copied from, and which follow, the etas package of Mizrahi, Nandan and Wiemer, and carries their copyright line.
- `posq`: credits OPQ (Gautschi; Laurie) for the Jacobi recurrence coefficients.
- `nestor`: `ladder.py` names mpmath as the source of its depth loop, and the package ships the mpmath notice in `tools/nestor/NOTICE`.
- `surd`: the cell data are stated to derive from the file P_qbp_qp_g_q.m on the authors' web page (Del Duca, Duhr, Haindl, Lazopoulos, Michel), which states no license; the CC BY 4.0 label is withdrawn.
- `landau-alphabet`: credits Fevola, Mizera and Telen and Mizera and Telen for the method of the numerical fallback; a statement about PLD.jl's output in one graph specification corrected.
- `blade`: lists all nine modules derived from Blade and describes `probe.py` as a counterpart of Blade's `ssolve`.
- `subtropica`: names the SubTropica authors in `Project.toml` and completes its `NOTICE`.
- `counterweight`: credits Lee and the public implementations of his algorithm, and states that its module `Fuchsia` is not the Fuchsia program of Gituliar and Magerya; two printed messages of `canonical_form.py` that named the wrong program and repository are corrected.
- `cosmoflow`: states that it is unrelated to the CosmoFlow package of Werth, Pinol and Renaux-Petel and lists its references.
- `annihilator`, `ansatzer`, `ellipticus`, `eras`, `frobenius-boundary`, `galois`, `gpl-eval`, `mixalot`, `nestor`, `numkin`, `tropical-sampler`, `trust`: credit paragraphs name the earlier programs and papers for each method, and claims of novelty are narrowed to what each package adds. The `nestor` guide now says high-precision quadrature, with digits measured by agreement between refinements, not a proven bound.
- Repository files (`THIRD_PARTY.md`, `NOTICE`, `REFERENCES.md`, `README.md`, the rosters under `toolkit/`, `tools/README.md`, `upgrades/README.md`, `upgrades/ENGINES.md`): rows and notices added for the items above; the ports under `upgrades/` are no longer described as engines of our own; the fork repositories are described as snapshots on the branch `main`, without upstream's commit history.
- Sibling repositories: `jackandjill` ships the PSF notice for its big-integer printer (after CPython's int_to_decimal by Tim Peters) and credits Sebastiano Vigna's generators; `amflow-cpp` names T. Peraro's LiteIBP as the origin of the derivative routines and lists the additions that `PATCHES.md` had left out; `blade` corrects two statements in `PATCHES.md` and adds a note on git authorship.

## 1.0.1 (2026-10-09)

### Added
- `cutbasis`: geometric master-basis selector on the maximal cut (arXiv:2511.15381
  Algorithms 1-3) writing Kira `preferred_masters` lists in three forms, with a certified
  reducer comparison (`evaluate`) and a self-test; worked example: the two-loop Møller
  double box with a massive loop.

### Fixed
- `run_selftests.py`: a crash in a data-gated package was reported as
  "REFUSED (by design)" and left the run green. A data-gated battery now
  signals a refusal only by exit code 4 (`DATA_GATED_REFUSAL_RC`) with a
  printed reason, kept in `selftest_results.json`; any other nonzero exit,
  an exit 4 without a reason, or one whose last line is an uncaught
  exception, is a FAIL. `ffcapital`, `frobenius-boundary` (was exit 3) and
  `galois` follow the contract; `galois` resolves its reference data before
  any check runs. Documented in `tools/README.md` (Verification classes)
  and `INSTALL.md`. Reported by @Aspect5 (BootLoops-ai/bootloops#3).
- `run_selftests.py`: a timeout in the Julia `Pkg.instantiate()` pre-step
  aborted the whole run and `selftest_results.json` was never written. The
  timeout now fails that one package (with the cause and the remedy in the
  record) and the run continues, exiting 1. Fix by @hzshen88
  (BootLoops-ai/bootloops#2), reported in BootLoops-ai/feedback#1.
- `nestor`: the farm's orphan guard compared each worker's parent pid with
  the pool parent's pid, which is wrong under the `forkserver` start method
  (Python 3.14's default on Linux): every worker exited at its first chunk
  and the farm self-test (P5) never finished. The guard now uses the parent
  pid seen from inside the worker and also checks that the pool parent is
  alive, so it behaves the same under `fork`, `forkserver` and `spawn`.
  Reported by @drdavidglew-afk (BootLoops-ai/feedback#2).

2026-12-02: added an optional full Golay resource-injection candidate and regression checking all logical outcome phases and the physical resource-Z propagation. It has a distinct recipe and receipt. Parity-bus receipts reproduce byte for byte.
