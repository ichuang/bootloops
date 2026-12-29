# Changelog

## Unreleased (PX1 vector experiment)

- Added opt-in ordered AVX2 check updates to the native PX1 decoder.
  The default scalar build is unchanged. Added differential tests for
  message bytes, short rows, ties, saturation and destination aliases.

## Unreleased (PBP3, 2026-12-29)

- Added the `pbp3` release preset for cached standalone two-pass PX1 on
  linked CSS detector models. The tiered candidate missed its accuracy gate.
  The `pbp3_research` preset reproduces that candidate and its controls,
  including configurable easy-shot checks, helper leg limits, integer-cost
  arbitration and correction witness traces.
- Added an opt-in one-process Guided Frontier driver, using the existing
  exact Frontier engines through shared libraries. Its build requires Boost
  headers and FLINT 3 with GMP and MPFR. The research profile enables
  tiers 1 and 3, uses stock PX1 with an unlimited helper, and sends eligible
  disagreements to Frontier up to 1,605 detectors. Larger models use BP-OSD
  and Telescope. The profile has no certified performance result.
- Registered the planted PBP3 tests in the decoder battery. Optional
  exact-library tests exercise kernel parity, Frontier admission and
  model-level stock fallback.

- Added the opt-in `px1_two_pass` proposer to the hybrid decoder’s
  `ARB_MULTI` arm. It uses a verified pure lift and the existing integer-cost
  arbiter. The default proposer list is unchanged.

## Unreleased (Ranger and two-pass PX1)

- Added the experimental native `dmem_relay_px1_two_pass` preset, sparse multiword input checks, opt-in per-shot timing and planted tests. Existing card wrappers need a rebuild and the new `px1_two_pass.hpp` header to select it.

- Added the opt-in two-pass Ranger driver: a frozen PX1 trace trigger, guided Frontier proposals, projected correction validation, and cost or retained-mass arbitration. The driver requires a matching single-sector projection; unsupported PX1 backup decoding raises an error. It does not certify full-model optimality or a price card. The optional Frontier witness target requires FLINT 3.

## Unreleased (Guided Frontier)

- Added the experimental `ftqc_decoders frontier` command, rational reference,
  integer pruning scores, optional FLINT enclosures and native BP and
  transfer kernels. Retained-mass certificates apply to the chosen model.
  The command does not produce a certified price card.

## Unreleased (feat/pp576-inblock-measurement-w2, 2026-12-27)

### Added
- `tools/ftqc_cards/uhr/css_surgery.py`: Rule-4 T6 general CSS single-product ancilla surgery (`synthesize_zheng_v3`, `synthesize_chord_single_product`), Heisenberg parity verifier (`verify_single_round_schedule`), PySAT interleaved scheduler (`solve_interleaved_css_schedule`), and P17/T7 Stim builder (`build_interleaved_surgery_stim`).
- `tools/ftqc_cards/uhr/tests/test_css_surgery.py`: Steane Z/X round-trips, broken-schedule negative controls, PP576 footprint regression, and zero-float/zero-div AST checks.
- `tools/ftqc_cards/uhr/examples/pp576_zw4_r16_demo.py`: T10 worked example demonstrating `css_surgery`.

### Changed
- `tools/ftqc_decoders/accel/{Makefile,proofreader.hpp,hybrid_card_decoder.cpp}` and `tools/ftqc_decoders/proofreader.py`: T5 concurrent multi-proposer `ARB_MULTI` arbiter (`ProposerWorkerPool`, `-pthread`, `propose_relay`, deterministic consideration order), rebased cleanly onto `06a2060` while preserving `RELAY_OSD` (`e7c525e`) and reusing PV2's `verify_cost_log` / `build_projected_dem_exact`.

## Unreleased (feat/sd-i10-contract, 2026-12-26)

### Added
- `tools/ftqc_cards/noise_profiles.py`: shared zero-float named noise profiles (`paper_2606_03507`, `contract_v2`, `sd_i10`, `idle_zero`) and contract mapping (`CONTRACT_TO_PROFILE`, `contract_name_to_profile`, `profile_p_and_idle`).
- `tools/ftqc_cards/uhr/tests/test_sd_i10_profiles.py`: unit tests covering shared profiles, zero-float/zero-div AST invariants, `ContractSpec.idle_ratio`, and `free_i10` exporters.

### Changed
- `tools/ftqc_cards/uhr/hgp_circuit_profiles.py`: re-exports shared profile table from `ftqc_cards.noise_profiles`.
- `tools/ftqc_cards/priced/gross_card_builder.py`: added `contract` parameter (`"free"` or `"free_i10"`) to `export_gross_card`.
- `tools/ftqc_cards/uhr/competition_export.py`: enabled `"free_i10"` alongside `"free"` in `SUPPORTED_FREE_CONTRACTS`.

## Unreleased (2026-12-26)

- High-rate factory hosting can reserve all retries per injection port. The exact budget helper reports the remaining measurement error and time margins for a fixed schedule.

- Sampled transversal delivery and joint source ports accept an idle probability ratio. The default keeps uniform noise. Both matchers use the same profile as the sampled source.

## Unreleased (feat/inblock-t-source, 2026-12-26)

### Added
- `tools/ftqc_magic/transversal_handoff.py`: delivery circuit followed by an explicit next stage (patch memory, or a merge into a noiseless second patch). Each kept shot is scored with all faults, with those before the cut and with those after it, so the error of adding the two rates can be measured. One output only.
- `tools/ftqc_magic/transversal_joint.py`: two-stage sampling of a transversal-T source together with a Clifford stage that consumes its patch. The full fault label is handed on, and the class is evaluated after both stages and the decoder frame are combined.
- `tools/ftqc_magic/merge_gap.py` and `merge_relay.cpp`: class gap of one observable for a merge of a surface patch into a qLDPC block, from relay belief propagation and matching. The gap is a difference of two upper bounds, not a bound. There is no fallback: a shot without a correction has gap -1.
- Battery `ftqc_magic/transversal_merge`; paragraph "Merging the patch onward" in `tools/ftqc_magic/GUIDE.md`; entries in `catalog.json`, `FTQC.md` and `README.md`.

### Changed
- `tools/ftqc_magic/selftest.py`: leg `L0` treats the three new modules as sampling modules (floats allowed, no other module may import them).
- The four example receipts of `ftqc_magic` are reissued because they bind the hash of the package sources. Only `source_sha256` changed.

## Unreleased (feat/pp576-inblock-measurement (Wave 1: T1-T4, T7-T9), 2026-12-26)

### Added
- `tools/ftqc_cards/uhr/schedules.py`: `NAMED_UHR_SCHEDULES["PP576"]` (`l10_k00`, `l8_s09`, `l8_s02`), `list_named_uhr_schedules`, `get_named_uhr_schedule`; wired `schedule_name` into `export_uhr_component_card` (T1).
- `tools/ftqc_cards/uhr/circuit_ir.py` & `competition_export.py`: `ContractSpec.idle_ratio`, `SD_I10_CONTRACT_ID`, `apply_contract_noise_to_stim`, `write_sparse_v1_dem_json` (T2).
- `tools/ftqc_cards/uhr/competition_export.py`: Control P17 export checks (`check_final_detectors_local`, `check_observable_independence`, `audit_circuit_export_p17`, `assert_circuit_export_p17`) (T7).
- `tools/ftqc_cards/priced/factory_hosting.py`: `load_factory_record`, `evaluate_gadget_budget_grid`, `reprice_factory_row_with_overrides`, `reprice_census_with_overrides` with selectable surface baselines, actual `INJ` footprints, and zero-float receipts (T8).
- `tools/ftqc_decoders/low_weight_probes.py`: weight-`w` DEM fault probes with exact DFS and weight-bounded Gurobi oracle, CLI decoder runner, and P18 selftest (T3).
- `tools/ftqc_decoders/decoder_loss_report.py`: exact Gate D family classifier (`classify_gate_d_family`, `evaluate_gate_d`, Kill K1) (T4).
- `tools/ftqc_codes/orbit_minweight.py`: `find_min_support_logical_product` with overlap-guided greedy + randomized multi-start stabilizer-coset weight reduction (T9).
- `tools/ftqc_cards/uhr/tests/test_pp4_wave1_tools.py` and battery `ftqc_cards/uhr/pp4_wave1`.

## Unreleased (feat/pp576-symmetric-schedule-search, 2026-12-25)

### Added
- `tools/ftqc_decoders/interleaved_schedules.py`: `search_exact_symmetric_pp_schedules` — exact zero-symmetry-breaking SAT search (via external `cadical`) for `Z_P`-equivariant interleaved CPM-PP schedules with BootLoops pullback verification and hook audit (PP3 Gate C PASS, `l8_s09` depth 8 / 10 ticks/round, `5.60x` lower `p=1e-3` failure rate than `l10_k00`; `S_BLOCK` in Gate S2). Note: `ARB_TEL` (`c904a95`) is held on branch `feat/pp576-arbiter-schedule-ppm` and NOT merged here because Gate PR2 `ok_time_2x` was `False` (`2.484x`/`2.679x` sequential).
- `tools/ftqc_decoders/test_lp_schedules.py`: `test_exact_symmetric_pp_sat_pp576` covering `MISSING-SOLVER` and `INVALID-SCHEDULE` refusals, `max_solutions=2` distinctness, `circuit_ticks_per_round == 10`, zero-float output, and `verify=True` pullback check.

## Unreleased (feat/transversal-source, 2026-12-25)

### Added
- `tools/ftqc_magic/transversal_block.py`: exact screen of a CSS block under a transversal T layer with ideal checks (logical action, twisted checks, distances, minimal check weights, acceptance and error per output for Z and depolarizing noise).
- `tools/ftqc_magic/transversal_source.py`: exact acceptance and output error of any configuration of Pauli faults in a circuit with one T tick, plus a code-level form for encoded magic states. Limits: one T tick, Pauli noise only, no record-conditioned Clifford gates. The theorem behind it is graded PROVISIONAL. `transversal_source_examples.py` holds small circuits.
- `tools/ftqc_magic/transversal_encoders.py` and `transversal_encoders_data.json`: encoders, Z-check schedules and stored designs for five codes, with exact sums over all single faults and pairs.
- `tools/ftqc_magic/transversal_delivery.py`, `transversal_multi.py`: surgery of one or several outputs into rotated patches, matching with an open complementary gap, two-stage sampling, per-output keeping and a gated patch start. Rates are Monte Carlo estimates, not certified bounds.
- Batteries `ftqc_magic/transversal` and `ftqc_magic/transversal_delivery`; section "Physical transversal-T sources" in `tools/ftqc_magic/GUIDE.md`; entries in `catalog.json`, `FTQC.md` and `README.md`.

### Changed
- `tools/ftqc_magic/selftest.py`: the no-float check of leg `L0` skips the three sampling modules and the transversal-T tests, and refuses any other module that imports a sampling module.
- The four example receipts of `ftqc_magic` are reissued because they bind the hash of the package sources. Only `source_sha256` changed.

## Unreleased (feat/magic-chain, 2026-12-25)

### Added
- `tools/ftqc_cards/priced/factory_hosting.py`: zero-float, zero-`ast.Div` magic-chain composition and delivery pricing (`price_delivery_into_stage2`, `compose_two_level_first_stage`), exact rational break-even solvers (`solve_breakeven_inj_error`, `solve_breakeven_delivery_frontier`), and strict MC1 P3 provenance/retry/whole-block/causality guards (`validate_injection_row`, `validate_injection_attempts`, `effective_factory_footprint`, `validate_chain_causality`).
- `tools/ftqc_cards/priced/factory_hosting_test.py`: added MC1 P3a–P3e clean + deliberate-corruption tests, two-level composition, and exact break-even forward checks; updated `tools/ftqc_cards/priced/GUIDE.md`.

## Unreleased (feat/season0-HGP11-trigger-v3, 2026-12-24)

### Changed
- `tools/ftqc_decoders/accel/hybrid_card_decoder.cpp`:
  - **Trigger v3 (`_th3`):** added `hybrid_mcl_escalate_hi = 55` (`UHR_HYBRID_MCL_ESCALATE_HI`) for components with `n_c > hybrid_mcl_max_dets` (`40,000`), fixing `XX_r16` `s00242:13` (`max_cl = 61`) while leaving `n_c <= 40,000` unchanged.
  - Verified Gate H2-v3 PASS (`b8077106`): `20/20` P9 mutants killed, `10/10` P0/P4, `241/241` P5 x86-64/arm64 `0` diffs, and exact 3-cluster Cannon/ORCD/Perlmutter SHA-256 parity on `_th3_330k`.
- `tools/ftqc_decoders/test_tesseract_hybrid.py`: added `test_trigger_v3_mcl_escalate_hi` and P9 mutants `M19-M20` (`20/20` total).

## Unreleased (feat/factory-hosting, 2026-12-24)

### Added
- `tools/ftqc_cards/priced/factory_hosting.py`: zero-float, zero-`ast.Div` L-PPM factory hypergraph validator, independent heuristic and exact HiGHS MILP block packers under exact per-cycle `<= k` capacity, host-neutral Season 0 / counterfactual multi-block compiler and pricer (with ancilla-bridge decomposition), and O(1) exact rational break-even `e_ppm*` solver (FH1).
- `tools/ftqc_cards/priced/factory_hosting_test.py`: AST zero-float/zero-Div, P2 BE1 D1, P3 corruption mutants, planted 2-cluster exact MILP, break-even forward-identity, and P9 invariant guard tests; wired into `tools/ftqc_cards/priced/selftest.py` and documented in `tools/ftqc_cards/priced/GUIDE.md` (`12/12` P9 mutants killed).

## Unreleased (feat/season0-proofreader-bb288-ppmx-2026-12-23)

### Added
- `tools/ftqc_decoders/accel/proofreader.hpp`: zero-dependency C++17 Proofreader verified-proposal Stage 2 (`ExactArbiter` C1 exact GF(2) parity + integer DEM cost monotonicity, C2 dominance anchored window extractor, C3 exact O-pin/V-pin reductions with Guards O-1/V-0/V-1, and C4 zero-float `int64_t` tree evaluator with Step-0 UB-free validator WF-1..WF-5).
- `tools/ftqc_decoders/accel/hybrid_card_decoder.cpp`: opt-in Proofreader stage (`UHR_PROOFREAD_ENABLE=0` default OFF, bit-identical to `origin/ftqc_integration`) supporting `V1`/`V2`/`VW`/`VAR`/`V3` (BP-OSD + V-pins + serial DMem-Relay + margin-guarded O-pin + symmetric horizon-2 window cleanup + anchored `VW(s, c0)`); also fixed missing `w_int` population in the `dropped_rows_out > 0` branch of `build_filtered_dem`.
- `tools/ftqc_decoders/proofreader.py`: zero-float exact-integer offline boosted tree trainer, P6 holdout-seed auditor, and C++17 model header exporter.
- `tools/ftqc_decoders/test_proofreader.py`: unit, white-box C++17 C1–C4, P3 corruption, P4 default-off, P4b counter/guard, and P6 seed-audit tests; wired into `tools/BATTERIES.json` (`ftqc_decoders`) and documented in `tools/ftqc_decoders/GUIDE.md` (`10/10` P9 single-defect mutants killed, P8 8 GiB referee check PASS).

## Unreleased (feat/season0-HGP11-trigger-v2)

### Changed
- `tools/ftqc_decoders/accel/tesseract_core.hpp`, `hybrid_card_decoder.cpp`:
  - **Trigger v2 (`M6 + Z6`, strictly `> 12000`-detector gated):** keeps TS1 Card-G (`<= 12000` dets) bit-exact (`100,000/100,000`, `0` diffs, exact stats, no `hy_ts_p2` leak when `0`). Guarded `hybrid_unproj_always` and `up_opts` with `!opts.use_dmem` so `PX1` `dmem_relay_*` presets remain invariant.
  - `M6` (`12000 < n_c <= 40000`): `UNPROJ_ALWAYS=1`, `UNPROJ_S0_LEGS=2`, `UNPROJ_LEGS=0(8)`, `MCL_ONLY_NONCONV=1`, `MCL_ESCALATE=39`, `MCL_MAX_DETS=40000`, `UNPROJ_LEGS_MAX_DETS=40000`, `P2_PQ_THRESH=1000000`, `P2_BEAM=20`, `P2_PQLIMIT=500000`, `P2_ORDERS=16`, `P2_BEAM_CLIMBING=1`, `P2_ON_LOW_CONF=1`.
  - `Z6` (`n_c > 40000`): `P2_PQ_THRESH_HI=1750000`, `P2_BEAM_HI=22`, `P2_PQLIMIT_HI=700000`, `P2_ORDERS_HI=16`.
  - Honored `config.num_det_orders` cap in `TesseractCore` (`active_n_ord`), added RAII `CfgGuard`, emitted `hy_ts_p2` in `TELE_STATS` only when `> 0`.
  - Default `UHR_HYBRID_MAX_DETS=100000` (for 13.7k-62.3k-det HGP DEMs).
  - Verified Gate H2-v2 `8/8` PASS (`f2512332`): `14/14` pre-merge P9 mutants killed, `100k` Card-G `0` diffs, `10,320` x86_64/arm64 `0` diffs, `3x2,000` held-out (`hy_oom=0`), `5/5` `RLIMIT_AS=8 GiB` batches, `3/3` `_th2` cards clean + corrupt checks.
- `tools/ftqc_decoders/test_tesseract_hybrid.py`: added Trigger v2 unit test and P9 mutants `M16-M18` (`18/18` total with `0046a96` `M1-M15`).

## Unreleased (feat/ftqc-consol, 2026-12-23): FTQC packages consolidated

No claim, schema name or verdict changed. Old imports keep working. Old file paths do not: see
`tools/ftqc/MIGRATION.tsv` (old path, new path). The tag `ftqc-pre-consolidation` is the last commit before this.

### Moved
- `ftqc_uhr_cards`, `ftqc_priced_cards` and the HGP1 package are now `ftqc_cards.uhr`, `.priced` and `.hgp`.
- `ftqc_lppm_factories`, `ftqc_lppm_peak`, `ftqc_qldpc_msd` and `lppm_reference` are now `ftqc_lppm.factories`,
  `.peak`, `.msd` and `.reference`. The in-block gadget package is now `ftqc_extractors.inblock`.
- Nine modules moved to the package their imports belong to. Finished experiments that no verifier uses moved
  to `ftqc_experimental`.

### Added
- Layers: a package imports only from its own layer or a lower one. `ftqc/test_layers.py` checks it (there were
  59 upward imports; there are none now). Shared exact arithmetic is in `ftqc/exact.py`.
- `ftqc/_forward.py` keeps old module names working; `ftqc/test_forward.py` checks each moved file.
- `ftqc/catalog.json` generates the tables in `FTQC.md`, the tools README and the package pages.
  `ftqc/test_catalog.py` fails if a package, module, schema, link or guide section is missing or out of date.

### Changed
- `FTQC.md` is rewritten as a short entry page; theory and theorems are in `tools/ftqc/docs/`. Every guide starts
  with the same four sections.
- Tests that need something outside this repository now skip with a named reason instead of crashing.
- `provenance` always records the source hash of `ftqc`, which now holds shared arithmetic.

### Fixed
- `run_selftests.py` runs a battery that covers one part of a package. The entries for `ftqc_extractors/lpu` and for
  GeneCS (`genecs_synth`, now `ftqc_extractors/inblock/genecs`) had no folder of their own and were always skipped.

- `ftqc verify --mode exact` rebuilds `ftqc_codes`, `ftqc_magic` and `ftqc_borrowed_id` receipts and prints `EXACT`
  only if the canonical bytes are the same. Before, any receipt that passed the package's own verifier was called
  `EXACT`, even with edited fields that the verifier does not read, such as `details` in a magic receipt. An `EXACT`
  printed earlier for these three formats shows no more than `CLAIM-EQUIVALENT`. The `claim` and `sound` modes are
  unchanged.

### Known, not changed
- `ftqc_lppm.reference` `test_cge_uncompute` fails with `KeyError: 422` when the competition files are present.
- `ftqc_extractors` refuses an `installed-hgp-adapter` receipt written at any other commit, because it compares a
  version stamp nested in the result.

## Unreleased (feat/season0-bb288-ppmx-closure-2026-12-23)

### Added
- `tools/ftqc_decoders/accel/hybrid_card_decoder.cpp`: optional disordered-memory Relay-BP Stage 1 (`UHR_TELE_DMEM`, `UHR_TELE_PAR`, `UHR_TELE_S0_EARLY`, named presets `UHR_TELE_PRESET=dmem_relay_v1|dmem_relay_serial|dmem_relay_px1`) reconciling IBG1 card-local `telescope_decoder.cpp` (`861fb554`) and fixing the `early_s2a` short-circuit bug, plus bounded-window exact-cost Tesseract fallback (`UHR_HYBRID_WINDOW`, default `0` = off; defaults bit-identical to `81b79899`).
- `tools/ftqc_decoders/relay_bp.py`: recorded frozen preset `PX1_DMEM_RELAY_PRESET` with SHA-256 and tuning provenance (`ANALYSIS-season0-bb288-ppmx-closure-2026-12-23`).
- `tools/ftqc_decoders/test_tesseract_hybrid.py`: added preset, P5 windowed monotonicity, P6 two-window locality tests, and extended P9 single-defect mutation audit (`15/15` mutants killed); documented in `tools/ftqc_decoders/GUIDE.md`.

## Unreleased (feat/season0-HGP11-tesseract-hybrid-hgp-cards-2026-12-23)

### Changed
- `tools/ftqc_decoders/accel/tesseract_core.hpp`, `hybrid_card_decoder.cpp` (frozen C++ commit `698bf20a`):
  - **Opt A:** generation-stamped reusable `StampedTuple` (16 B/error) and `det_cost_cache`.
  - **Opt B:** deterministic open-addressing hash merge in `TesseractCore::init()`.
  - **Opt C:** compact per-detector `dneighbors` with lazy on-demand `get_eneighbors(ei)` and BFS reading `dneighbors` directly (`ts_init` 17.9-23.3x faster, `VmPeak` 3.1-3.5x lower on HGP DEMs).
  - **Auto-BFS default (`hybrid_order_mode = 0`):** `DetOrderMethod::BFS` when `sp.n_c > 12000`, `DetOrderMethod::IndexAlternating` when `sp.n_c <= 12000` (overridable via `UHR_HYBRID_ORDER_METHOD=auto|bfs|index`). Preserves 100,000/100,000 bit-exact parity with `81b7989` on TS1 Card-G while fixing HGP link failures (`0/1,000` tuning, `O1` `308/316`).
  - **Component-size cap default:** `hybrid_max_comp_dets = 100000` (up from `12000`), required for HGP DEMs (`13,671-62,340` detectors).
  - Added opt-in `UHR_HYBRID_LOG_STAGE3` diagnostics.
- `tools/ftqc_decoders/test_tesseract_hybrid.py` (`771f673b`): retargeted `M2`/`M10`, added white-box `p9_opt_probe.cpp` killing `M10`/`M11` (`11/11` P9 mutants killed, `6/6` unit tests PASS).

## Unreleased (feat/season0-tesseract-decoder-comparison-2026-12-23)

### Added
- `tools/ftqc_decoders/accel/tesseract_core.hpp`, `tesseract_core_cli.cpp`: zero-dependency C++17 STL Tesseract A* search core (Apache-2.0, derived from Google LLC `tesseract-decoder` `c8f5e32`, preserving Opt 1–3, division-free `get_detcost`, PR #352 incremental `build_sparse_d2e`, and adding exact admissible upper-bound pruning `f(n) >= upper_bound`; bit-exact x86_64/arm64 determinism under `-O2 -ffp-contract=off`).
- `tools/ftqc_decoders/accel/hybrid_card_decoder.cpp`: 3-stage stateless card decoder (`Projected Telescope -> Unprojected Y-Correlated Telescope -> Unprojected TesseractCore` with strict lower-exact-DEM-cost acceptance; eliminates `tel`'s Card G `p=1e-3` failures at `~3–4×` Telescope mean cost while avoiding beam collapse on large interface/PPM DEMs).
- `tools/ftqc_decoders/test_tesseract_hybrid.py`: unit tests, `P0` weight-1 probes, Y-correlation check, and `P9` 8/8 single-defect mutation audit; wired into `tools/BATTERIES.json` (`ftqc_decoders`), `tools/ftqc_decoders/accel/Makefile`, `tools/ftqc_decoders/README.md`, `GUIDE.md`, `THIRD_PARTY.md`, and `NOTICE`.

## Unreleased (feat/season0-fb1-factory-source-breakeven-2026-12-22)

### Added
- `tools/ftqc_priced_cards/whatif_cards.py`: zero-float what-if card overlays for re-scoring competition entries with the real referee (factory re-pricing, F1 raw-injection DAG rewrite), plus unit tests.

## Unreleased (feat/season0-inblock-gadgets-lpu-genecs-2026-12-22)

### Added
- `tools/ftqc_extractors/lpu.py`, `lpu_cycle.py`, `lpu_probes.py`, `test_lpu.py`: IBM Logical Processing Unit (LPU, Yoder et al. `arXiv:2506.03094`) builders for gross `[[144,12,12]]` (90q) and two-gross `[[288,12,18]]` (158q), full and half-LPU modes, 9-tick embedded schedules, Stim export, and Yoder Eq. (84) `.lp` export (C2 verified, 16/16 pytest).
- `tools/season0_inblock_gadgets_lpu_genecs_2026_12_22/`: GeneCS synthesizer (`genecs.py`, `test_genecs.py`, 24/24 pytest), BB shift-automorphism operator coverage (`coverage.py`), gadget-to-DEM pipeline (`pipeline.py`), `P0`–`P8` selftests (`selftest.py`, 8/8 OK), and `GUIDE.md`.
- Registered in `tools/README.md` and `tools/BATTERIES.json`.

## Unreleased (HGP storage candidates)

- Add reciprocal-circulant HGP450 and HGP882 code loaders. Distance claims require independent certification.

## Unreleased (feat/season0-cd1-ftqc-distance-tools-2026-12-21)

### Added
- `tools/ftqc_distance/`: referee-DEM-native circuit-distance toolchain wrapping tropidist, QEDist (`qedist_exact`), SAT+LRAT, HiGHS, host-gated Gurobi (Cannon / `origami-vm`), BP-OSD random-eta, evolutionary ISD, and GPU sQetch with CSS lifting check, dual-lineage replay, triangular-root sharding, and strict zero-float `ftqc_distance-cert-1` receipts (`P2`, `P3`, `P4`, `P6`, `P7`, `P8`).
- `tools/ftqc_faults/audit/`: optional leg `T` (`tropidist`) and leg `Q` (`qedist`).

## Unreleased (feat/season0-hgp1-rebuild-and-reproduce-2026-12-20)

### Added
- `tools/season0_hgp1_rebuild_and_reproduce_2026_12_20/`: zero-float cyclic HGP code builders (`codes.py`), single-column extractor builder (`extractor_builder.py`), canonical fault-distance certifier (`canonical_cert.py`), compressed merged-surgery & 3-zone `TickCircuit` builder (`circuit_builder.py`), and two-stage open-source decoder (`two_stage_decoder.py`) with `RelayResidDecoder` (negative-gamma Relay-BP + residual `BpLsd`) and `BpLsd3WayDecoder`.

## Unreleased (feat/season0-hgp2-decoder-admissibility-2026-12-20)

### Added
- `tools/ftqc_decoders/relay_bp.py`: exact integer `memory_mode="dmem"` with `BLUE_2026_TABLE7_PARAMS`, `SplitMix64` PRNG, check-layered `serial`/`parallel` schedules, and strict `2^62` overflow guards (default `memory_mode="legacy"` unchanged).
- `tools/ftqc_decoders/accel/relay_bp_exact.cpp`: zero-float C++17 DMem Relay-BP + GF(2) column-RREF `osd_0`, `osd_cs_10`, `osd_e_10`, `--stage2 all` batch runner, and `T:<u64>` threshold support for merged Stim DEM probabilities (bit-exact with Python).
- `tools/ftqc_decoders/open_ilp.py`: zero-float untrusted-solver HiGHS / CP-SAT minimum-soft-weight decoder with connected-component decomposition, IEEE-754 `sum |c_j| <= 2^53` ceiling guard, and direct syndrome verification.
- `tools/ftqc_decoders/two_stage.py`, `hgp_benchmarks.py`, `test_hgp_two_stage.py` (registered in `tools/BATTERIES.json`, `tools/README.md`, `tools/ftqc_decoders/GUIDE.md`, and wired into `effective_distance.py`, `certify.py`, `__init__.py`).

## Unreleased (feat/uhr-competition-entries-2026-12-19)

### Added
- `tools/ftqc_priced_cards/uhr_hybrid_compiler.py` (zero float, zero `ast.Div`): `compile_matched_surface_control`, `compute_comp_waveform`, `compile_uhr_storage_hybrid` (exact prefix/suffix peak-clearance valley placement with transfer-spike tracking and `blk_freed_at` late-transfer extension), `compile_slot0_zz_hybrid` (`H`-conjugated `pre_clif`-append / `post_clif`-prepend with same-cycle shared-qubit collision guard), and `build_m03_theta_column_comp` (45-cycle Keccak-f[25] sharing `C`/`D`/`B`). Unit/P0-P6 suite in `uhr_hybrid_compiler_test.py` wired into `selftest.py`.
- `tools/ftqc_uhr_cards/competition_export.py`: `_reduce_coset_weight_multistart` and `export_uhr_surface_multislot_interface_card` emitting strict-`v2` multi-slot `ZZ` interface cards with shared `maps/{A,B}.json` and exact equal `footprint_qubits`/`duration_ticks` across all `3*k` contexts. Structural test added to `tools/ftqc_uhr_cards/tests/test_competition_export.py`.

## Unreleased (feat/rs-over-bb-for-uhr-ftqc-2026-12-17)

### Fixed
- `ftqc_compose.concat_card.circuit_card_text` wrote `INSTANCE_END` twice when an instance ended on the last `ZONE_BODY` tick (once after the tick, again at the zone change). It is now written once, and an instance that runs past the last body tick is refused (`INSTANCE-UNCLOSED`). Output for every context built by this package is byte-identical (no builder ends an instance on the last body tick). Tests: `TestCircuitCardTextInstanceMarkers` in `test_p9_concat_card_edges.py`.
- Removed hard-coded personal paths: `ftqc_compose` tests `test_rs_over_bb_gates`, `test_rs_over_bb` and `test_competition_exploits` now take the FTQC_Certificates checkout from `$FTQC_CERTIFICATES_ROOT` (else the sibling checkout) and an optional work registry from `$FTQC_WORK_REGISTRY_MANIFEST`. `ftqc_priced_cards` `export_surface_card` and `export_gross_card` default `repo_root` to `$UHR_COMPETITION_ROOT` (else the sibling `uhr_ftqc_arithmetic_competition`), and the gross builder's default decoder is the competition's bundled `bposd_decoder.cpp`.

- 2026-12-18. Tests only, from the P9 single-defect mutation audit of `yoke_bus`, `concat_card`,
  `yoked2d_card`, `rs_concat_card` and `stim_oracle_yoked`: `test_p9_yoke_bus_edges.py`,
  `test_p9_concat_card_edges.py`, `test_p9_yoked2d_edges.py`, `test_p9_rs_concat_card_edges.py`
  (each refusal fires with its own tag, accepted boundary values are accepted, consistency
  guards fire on planted faults) and `test_stim_oracle_yoked.py` (GF(2) solver and minimum-weight
  tables against brute force, pool builders and the ERR-5 epoch on planted pools; skipped without
  numpy, stim and pymatching). The `circuit_card_text` double-`INSTANCE_END` defect found by this audit is fixed below.

- 2026-12-18. Added `ftqc_compose/yoked2d_card.py`. `export_yoked2d_composed_card` writes the
  composed 2D-yoked concat card in the competition referee's format. Its components are a sampled
  surface `MEM` card and the X and Z yoke-check `PPM_IN` cards, bound by card digest, with no
  Peierls components. The schedule is the referee's `yoked2d` format, written as canonical JSON.
  The epoch length is chosen by a stated rule: it minimises the exact ERR-5 rate per tick. The
  digest is the referee's §3a structure. Tests are in `test_yoked2d_card.py`: the referee accepts
  the card, the bound and the digest agree exactly, two exports are byte-identical, and planted
  corruptions are refused. `concat_card.export_yoked2d_card` is unchanged but superseded for
  competition cards. The referee refuses its bundles: its digest hashes
  `{"card", "files", "components"}` and gzip bytes, and it binds Peierls components.

- 2026-12-18. Added `ftqc_compose/rs_concat_card.py`, the RS-over-gross `grs_qudit` concat-card
  exporter: GF(2^11) GRS outer spec with Cauchy `beta_hat`, the frozen `rs_round_schedule`
  generator in the referee's `rs_over_gross` format, the exact ERR-7 fallback bound (nu-mixed or
  Tier 1; flat or, informationally, [W] Claim 4 cat tails), the ERR-7 cap rule, and
  declared-component stubs. `MEM` only; `IO` is 1 and not priced. Tests in
  `test_rs_concat_card.py`, including exact agreement with the competition referee when its
  checkout is present.

- 2026-12-17. Added `ftqc_compose/yoke_bus.py`, grid Litinski-bus merged codes for w-patch Z and X
  products, linear and on a fixed w x w array, with a product-only audit and the exact merged
  distance. Added `ftqc_compose/concat_card.py`: padded yoke-check and patch-window contexts,
  sector-union `matching_peierls` pricing, the ERR-5 epoch bound with c2(4) = 90, and the
  `uhr-ftqc-concat-card-v1` exporter. Added `stim_oracle_yoked.py`, an uncertified Monte Carlo
  oracle. The `ftqc_uhr_cards` grid adjacency check now binds `ZONE_BODY` only, as the
  competition referee does.

## Unreleased (feat/magic-state-factories-for-surface-codes-2026-12-17)

- 2026-12-17. Added `tools/ftqc_priced_cards/factory_card_builder.py` and
  `lift_schedule_with_factory_card` in `lppm_lifter.py` for zero-Monte-Carlo
  `uhr-ftqc-factory-card-v1` Factory Price Cards (`analytical_peierls`,
  `analytical_exact_dm`, `composed_cards`, Claim 03-R Form B
  `audit_soft_surface_contract`), supporting direct magic-state consumers
  and `|T>`-fed L-PPM top-stage factory DAGs with optional ZZ interface
  handoffs.
## Unreleased (feat/uhr-closing-price-cards-2026-12-16)

- Upgraded `tools/ftqc_uhr_cards/` for end-to-end closed `Program-League` UHR price cards at `p = 1/1000`: added `compact_surgery.py` (`reduce_coset_weight`, `build_joint_low_weight_symplectic_basis`), `program_pricing.py` (exact `[[15,1,3]]` 2-stage factory & `Program-League` pricer), `schedule_bb_9tick` (Bravyi-Cross-Yoder 9-tick BB extraction), hook-preserving `schedule_merged_css_round`, local-corner `ps_radius=6` `INJ_HYBRID` retaining `D_rem`, strict 3-anchor Rule 7.6 (`u_1 <= 0.10`, `k_min >= 20`), expanded portfolio (`BB288`, `BB360`, `BB756`, `mitten540`, `mitten975`, holdout `PP232`, baselines `SURF19`/`SURF29`), and upgraded `accel/` (`uhr_telescope_dec`, `uhr_oracle_runner --mode mwpm|telescope|relay` with exact Kuo/Gabow Blossom and column-wise incremental GF(2) OSD-CS).

## Unreleased (feat/uhr-price-cards-for-competition-2026-12-15)

- 2026-12-17. Added fixed-start whole-lifetime surface placement for
  dedicated patches. Existing v1 witnesses can emit one-component
  controls or a mixed v2 schedule with the original logical trace and
  actual interface use. The default lifter behavior is unchanged.

- 2026-12-17. Extended the priced-card selftest with exact mixed-distance
  factory and transfer timing controls and an opt-in referee interface
  export check.

- 2026-12-17. Added opt-in mixed-distance surface lifts for QROM and LCU selection.
  The lifter emits v2 card bindings and schedules the factory-to-compute
  transfers through a supplied ZZ interface. Single-card callers retain the
  v1 format.

- Added `tools/ftqc_uhr_cards/` (`P0`–`P8`) closing the 7 UHR competition card gaps: 3-zone ticked Clifford IR & Choi certification, Tomita–Svore surface hooks + cached `PP248`/`PP576` interleaved schedules, Claim-C1 3-stage surgery compiler, Tanner-chord `PPM_X_HYBRID` bridge, `AUT_SHIFT`/`AUT_TCX`/`INJ_HYBRID`/`INJ_NATIVE`, DEM Rule 7.6 witness audit, zero-float 80-digit Clopper–Pearson referee bridge, and stateless C++17 `uhr_bposd_relay` / `uhr_oracle_runner`.

## 2026-12-15 — Priced QEC card builders & miniature L-PPM lifters

Added `tools/ftqc_priced_cards/` (`GUIDE.md`, `surface_card_builder.py`, `gross_card_builder.py`, `decoder_launcher.py`, `miniature_builders.py`, `lppm_lifter.py`, `selftest.py`): rotated surface-code and `[[144,12,12]]` bivariate-bicycle (`seq` 14-tick and `interleaved` 9-tick) priced QEC card builders with portable source-compiled C++ MWPM and BP+OSD decoder launchers, exact live-qubit factory primitive counting and timeline lifting, and all 8 Measured Board miniature benchmarks (`m01`–`m08`, including a 36-AND `GF((2^4)^2)` tower-field AES S-box verified across all 256 inputs).

## 2026-12-14 — Symmetry-certified MSD factories, dense RM(2,9) exterior packing & eBCH builders

Extended `tools/ftqc_qldpc_msd/` with extended-BCH triorthogonal builders (`ebch_triorth_builder.py` for `eBCH(256, 25)` and `eBCH(512, 28)`), dense `RM(2,9)` exterior packers (`MM_3X3X3`, `MM_2X3X6`, `SYM_PP_8`, graded partitions, `(A, B)` bilinear-dual, and 84-bit `H_84` ILS packing), output-CZ-tolerant stabilizer solvers (`solve_stabilizer_cz_free_powers` + proven `INIT "0"` star CZ cleanup), and Pure Z-Projection direct-readout optimizations (`_approx_pack_v` cycle swap polish, `coord_map` un-mapping, and exact 2-flat-over-`U` / 4-flat hole absorption). Verified via `P0`–`P8` `selftest.py` and dual-seed `verify_factory.py`.

## 2026-12-02 — Golay carry installation and contraction witness

Added the optional all-to-all parity-bus research profile. It installs eight-bit CQ/QQ adders and refuses the physical error budget using the joint depolarizing channel. Existing profiles retain their interfaces. See tools/ftqc_compose/GOLAY_CARRY_REPAIR.md.

All notable changes to BootLoops are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
[Semantic Versioning](https://semver.org/) (1.0.x = fixes and tool additions that change nothing existing, 1.x.0 = changes to existing tools).

## Unreleased

- 2026-12-15. Five-frontiers L-PPM co-design extensions (`ftqc_lppm_peak`, `ftqc_lppm_factories`, `ftqc_qldpc_msd`): added `optimize_factory_vrun` and `joint_optimize_vtotal` (`cli.py --mode v_min` / `--objective v_total`) in `tools/ftqc_lppm_peak/`; added per-port `explicit_routing` sensitivity arbitrage (`rank_g0_columns_by_sensitivity`, `pick_best_explicit_routing_t_doping`, `upgrade_factory_to_explicit_routing` in `mixed_fleet_opt.py`) and `search_f8_d4_multi_tof` (`symbol_search.py`) in `tools/ftqc_lppm_factories/`; and added `AGL(m,2)` Frobenius trace-orbit punctured `RM(2,m)` search (`affine_rm2_subspace_punctured`, `search_affine_punctured_rm`, `search_track1_affine_rm_d4` in `cyclic_sym_search.py`) in `tools/ftqc_qldpc_msd/`. All 3 packages remain zero-float and zero-`ast.Div`.
- 2026-12-14. Added `tools/ftqc_lppm_peak/` (zero-float, zero-`ast.Div` peak-qubit × duration `V_box` optimizer for L-PPM schedules and MSD factories): exact 80-digit & `Fraction` four-term `V_box` decomposition + spike diagnosis (`box_audit.py`), SHA-pinned leading empty-cycle trimming and peak-width simulated-annealing / cycle-splitting optimizer (`factory_peak_opt.py`), bundled `MAGIC_IN`/`INIT` JIT delays + fast linear-time hybridized-AST GF(2) `X`-PPM `|0>`-accumulator re-factorizer + causal wave/fanout staggering (`compute_peak_opt.py`), guarded factory ID consolidation (`dag_consolidate.py`), `O(|E|)` DAG longest-path + G7 coordinate-pull buffer retiming (`buffer_peak_opt.py`), CLI (`cli.py`), `GUIDE.md`, and `P0`–`P6` battery (`selftest.py`).
- 2026-12-15. Hardened `tools/ftqc_lppm_peak/` for Wave 1.5/2 (`buffer_peak_opt.py` interleaving-preserving chronological rewiring with `_check_independent_inputs` and zero-orphan outgoing batch guards, `_fast_buf_key` integer-only accumulation + `diff_arr` peak sweep yielding `>600x` large-DAG speedup, commuting-PPM factory swaps, and `shave_peak_magic_bursts`): 30/30 Open Champions verified & eligible (`22` dev + `8` blind holdouts, `75/75` standalone factory certs), `V_box` `17,459,620 -> 16,905,814` (`-3.17%`), eligible `Q_box` `546,696 -> 205,556` (`-62.4%`), floor `155,731` (`-71.5%`).
- 2026-12-14. Extended `tools/ftqc_qldpc_msd/` with zero-float symmetry-certified MSD factory synthesis and pure Z-projection direct-readout compilation: `sym_cert_builder.py` (`reviewed_enumerator`, `regular_orbit_macwilliams`, `symmetric_tail_upper_bound`, 80-digit evaluator), `rm2_exterior_packer.py` (84-bit $H_{84}$ monomial, sunflower, component-aware ABC, and non-uniform `RM(2,8)` exterior packing), `cyclic_sym_search.py` (cyclotomic/multi-block slot-transitive cyclic codes), `pure_z_projection_compiler.py` (pure Z-PPM basis + same-cycle `post_clif` retirement), `compile_symmetric_pure_z_lppm` in `sparse_lppm_compiler.py`, updated `GUIDE.md`, and `P0`–`P8` live verifier parity tests in `selftest.py`.
- 2026-12-14. Added `tools/ftqc_lppm_factories/` (exact zero-float, zero-`ast.Div` L-PPM factory compiler, `V_run` schedule compressor, and beyond-triorthogonal/qLDPC/catalytic auditing toolkit): `compile_css_factory` (`BinaryFactory`/`BorrowedIdentityFactory` -> `lppm-factory-v1`), `compile_symbol_ccz_factory` (`symbol_proof.py` `CCZ projection` compiler), exact DSATUR and `O(C * C!)` bitmask Z-PPM cycle-permutation optimizer `compress_lppm_schedule`, `GF(8)` Frobenius-triorthogonal even-weight `CCZ->TOF` code synthesizer and Track 1 `d>=4` `|T>` search (`symbol_search.py`), `SPEC §4.3`-compliant multi-port champion DAG rewirer (`champion_wiring.py`), exact `Q(omega_8)` statevector and CPTP `C2T`/`[[10,2,2]]` PTM channel auditors (`catalytic_lppm.py`), qLDPC/W1-EC/tricycle comparators (`qldpc_audit.py`), and `P0`–`P6` battery (`selftest.py`).
- 2026-12-13. Added `tools/ftqc_qldpc_msd/` (`tricycle_search.py`, `sparse_triorth.py`, `ag_ccz_proj.py`, `sparse_lppm_compiler.py`, `cultivation_audit.py`, `selftest.py`, `GUIDE.md`): zero-float qLDPC, 3D abelian group-algebra, `GF(2^s)` Klein/AG `CCZ -> TOF` parity-projection, and arbitrary-rank (`r >= 14`) sparse-basis/early-retire L-PPM factory compiler and Schur-square boundary auditor with `P0`-`P6` controls.
- 2026-12-13. Hardened `tools/ftqc_lang/`, `tools/ftqc/`, `tools/ftqc_compose/`, and `tools/ftqc_borrowed_id/` to FTQL v2.1 public-call readiness (`B1`–`B5`, `P1`–`P5`, `Q1`–`Q5`, `C147`–`C170`): enforced certified magic yields and canonical `T=1`/`CCZ=4` weights (`B1`), strict `qasm3-arith` binding and reserved `spec_extras` guards (`B2`, `ARITH-BINDING-*`, `SPEC-EXTRAS-RESERVED-KEY`), mechanical field-by-field `trust_boundary.py` provenance registry failing closed on `UNCLASSIFIED-CONTESTANT-FIELD` (`B3`), parameterized optional `max_int_bits=None` sandbox with operand-size-weighted `max_arith_gas` meter (`Q2`, `B4`: banned `%` formatting, bounded container `str()`, deterministic constant callable `repr`, `is` restricted to `None`/`bool`, metered `problem_meta`/`retry_cap_for_budget`, radix-16 trie containers), standalone judge provenance and cross-Python canonical hashing (`B5`, `P4`), enforced bridge count/latency floors, strict `retry_disjoint=True`, and unified `<=` (`strict_less=False`) semantics (`P5`), switched `placed_factory` general-`LS` Bayes/retry composition to sharp additive retention verified in Lean 4 (`Q1`), added `volume` + `latency` dual leaderboard tracks (`Q3`), hash-verified `cert_cache.py` (`Q4`, `MANIFEST-INTEGRITY-FAIL`), uniform `S3` containment across `percolation_cert` and `symplectic_cluster_cert` (`Q5`), expanded `tools/ftqc_lang/GUIDE.md`, and closed red-team exploits (`C147`–`C170`).
- 2026-12-13. Added `tools/lppm_reference/` (literature reference witnesses for the L-PPM arithmetic competition): L-PPM emitters for temporary logical AND with measurement-based uncomputation, unary iteration, QROM/QROAM and measurement unlookup, Gidney adders and comparators, integer and modular arithmetic, GF(2) logic networks and GF(2^n) arithmetic; 15 benchmark reference circuits; factory-stack enumeration (`select_order`, exact `Fraction` order) and type-checked factorial cells scored by the competition's own `verify.py`; exact JSON input (`load_json_exact` refuses float literals); selftest battery with planted corruptions against an independent statevector oracle, a SHA3 known-answer test of the Keccak round, byte-for-byte golden tests of the 15 benchmark compute witnesses and of all unit-test schedules, and directed boundary checks; single-defect mutation audit (P9) 132/134 caught, the two survivors equivalent.
- 2026-12-11. Upgraded `tools/ftqc_lang/` to `ftql-2` (`S1`–`S5`, `A1`–`A4`, `E1`–`E4`): closed remaining soundness loopholes (`S1` certificate-derived window duration floors via `WINDOW-DURATION-BELOW-CERT`; `S2` `ast_sandbox.py` and `units.py` big-int/rational/string growth caps `MAX_INT_BITS = 2^20`, `MAX_STR_LEN = 200_000` while preserving `sys.get_int_max_str_digits() == 4300` on import; `S3` per-cut Knill barrier attribution, CW/refresh memory containment, and extended magic+qLDPC `R6` Stim+PyMatching validation; `S4` standalone manifest-verified `ftqc_judge` bundle in `FTQC_Certificates/judge/`; `S5` `unit_rounds` vs physical `unit_ticks` normalization across factory certifiers via `MIXED-CLOCK-FACTORY-UNIT`), added `A1`–`A4` ergonomics (`A1` pure memoized sandbox oracle queries `problem_meta`/`derive_factory`/`derive_zone_window`/`cover_count`/`retry_cap_for_budget`/`knill_barrier_min_qubits`; `A2` judge-derivable declarations optional & `"auto"`-filled; `A3` itemized zero-float refusal explanations via `--explain-json` including `retry_exhaustion_upper`; `A4` hash-pinned `include_ftq` DAG and `stdlib:{common,surface,hybrid}.ftq`), added `E1` (`borrowed_id_factory` + `ftqc_codes.lrat` `d>=3` gate in `ftqc_borrowed_id/surface_compile.py`), `E2` (`receipt_contracts.py` + `receipt_ref` + L9 static-scope guard in `ftqc_judge.py`), `E3` (`placed_factory.py` + `schedule_placed_factories` under `P-FTQL-4`), `E4` (`Lean-FTQC/FTQC/Judge/ComposedZonesSoundness.lean` checked in Lean 4.30 with zero `sorry`/custom axioms), and adversarial controls `C105`–`C146` (`40/40` selftest suite passing).
- 2026-12-10. Added `tools/ftqc_lang/` (`FTQL` `.ftq` zero-float AST-sandboxed competition entry DSL, canonical `ftqc_cert_ir-1` IR, timer/scheduler synthesizer and verifier, lossless `9`-engine lifter/compiler, and orthogonal `composed-zones-1` multi-zone hybrid engine) wired into `ftqc_compose` and `ftqc.viz_model`, with `L0`-`L8` and `C105`-`C114` controls.
- 2026-12-09. Added `tools/ftqc_uhr_gadgets/` (`two_block_automorphisms.py`, `interleaved_schedules.py`, `convolved_seed.py`, `two_tier_uhr_factory.py`, `girth_and_ccz_codes.py`, `test_uhr_gadgets.py`) and integrated `concat-rs-uhr`, `group_lp_uhr_fast`, `uhr-transversal-cnot-distill`, `uhr-two-tier-rs-ccz`, `uhr-native-ccz`, `uhr_convolved_injection`, and `stage2_staged_prep` into `ftqc_decoders` and `ftqc_compose` with dual-sector registry checks, `WINDOW-TICKS-INFLATED`, live Tier-1 seed verification, sound Bayes `[8,1,2]_8` postselection, and `P0`–`P8` verification (all zero-float, zero-`ast.Div`).
- 2026-12-09. Added `ftqc_aft` and `aft-correlated-cert-1` (`tools/ftqc_aft/`, `ftqc_faults/audit/record_model.py`, `ftqc_compose/{algorithm_cert,lowering_audit,qasm_dag,test_aft_controls}.py`, `ftqc/{compat,verify,viz_model,registry}.py`, `ftqc_uncompute/adapters/qiskit_qasm3.py`): implements Algorithmic Fault Tolerance with correlated decoding — active-epoch spanning-tree LOP projector (`AFT-1-v7`, `AFT-2-v2`), global Resolvent Sub-Harmonic CW window partitions & split Placement-B Knill barriers (`AFT-3-v6`), extended QASM3 causal DAG depth (`AFT-4-v3`), two-stage inside-Bayes AFT magic factories (`AFT-5-v2`), `Rule P-B` qLDPC routing, and `P0`–`P8` / `C95`–`C104` controls.
- 2026-12-09. Added loosely coupled `tools/ftqc_borrowed_id/` package for zero-float certification of borrowed-identity, catalytic (`[[10,2,2]]`, `[[11,1,2]]`), compressed (`[[8,4,2]] -> [[12,3,2]]`), malleable parent (Prop. 6 `(2,4,2)`, `(3,5,2)`), and two-group/symmetric SGJ magic-state factories (`ftqc_borrowed_id-receipt-1`), check-symmetry-broken `d >= 3` SAT+LRAT synthesis (`ftqc_codes.lrat`), and 19 closed-box 2D `matching_peierls` surface factory schemes wired into `ftqc` (`compat`, `verify`) and `ftqc_compose` (`surface_magic_factory`, `qldpc_magic_factories`, `algorithm_cert`, `concat_2d_grid`), without modifying `tools/ftqc_magic/`.
- 2026-12-08. Upgraded `concat-rs-bb` to `concat-rs-bb-2` (`ftqc_compose/rs_over_bb_gates.py`, `rs_over_bb.py`, `lowering_audit.py`, `algorithm_cert.py`, `ftqc_decoders/cluster_cert.py`, `ftqc/registry.py`) implementing proved `LG-1` to `LG-5` executed logic gates on RS-over-BB (`path1_fetch_alu` and `path2_transversal_rs`), BB transversal `tcx` and `AuditModel` `fold_h` cluster certificates, self-dual `F_{2^6}` GRS and two-tier coherent `isqrt` `[8,1,2]_8` RS-CCZ distillation, mandatory `C77`-`C80` exploit guards, and `P0`-`P8` verification in `test_rs_over_bb_gates.py`.
- 2026-12-07. Added `concat-2d-grid-1` concatenated 2D-grid surface architecture (`ftqc_decoders/stitched_peierls.py`, `ftqc_compose/{stitched_surface,surface_hamming,yoked_surface,concat_2d_grid}.py`, and controls `P0`–`P5`, `P8`, `C61`–`C68` in `ftqc_compose/test_concat_2d_grid_controls.py` + `ftqc_decoders/test_stitched_peierls.py`), enforcing strict unified physical-tick clocks (`6` ticks/round), QASM3 path-coherent `R1+R2` depth and latency guards, all-orders periodic-epoch outer bounds with hook distance `2*d_in` and universal Markov carryover, `PatchSpan` unpack exclusion, and `C66` `yoked1d` retirement.
- 2026-12-07. Added `ftqc_algo_cert-4` depth-conservation, clock-normalization, and legitimate qLDPC magic-state factory certification (`tools/ftqc_compose/{qasm_dag,transversal_ccz_verify,qldpc_magic_factories,lowering_audit,algorithm_cert}.py`, `tools/ftqc/{compat,registry}.py`, `tools/ftqc_uncompute/arith_verify.py`): derives causal QASM3 `(T_dep, M_cond_comm)` DAG bounds (`D_v2`), anchored conditional dependencies, space-paid pipeline buffers, and per-sector Window Walls; enforces `clock_unit`/`clock_kappa` (`6` surface vs `1` physical) and `MIXED-CLOCK-FACTORY-UNIT`; enforces complete GF(2) transversal-CCZ IFF + circuit `t_cl >= 1` on `oratomic-5block-ccz` and compiled witnesses on `pinnacle-inblock-distill`; certifies multi-block transversal-CNOT, swapped 3D tricycle + bridge, triorthogonal/GF(2^s)-trace, and `soft-d3-twirled` Stage-0 qLDPC factories with controls `C85`–`C94` (`ftqc_algo_cert-3` unchanged).
- 2026-12-07. Added Track 1 symplectic cluster certification and hardened cross-code non-CSS composition across `ftqc_non_css`, `ftqc`, and `ftqc_compose`: implemented `two_round_symplectic.py` (flagged 2-round `SyncCircuit` + noisy terminal boundary `FaultBundleModel` + linear-time `audit_two_round_hooks`), `symplectic_cluster.py` + C++ `accel/symplectic_cluster_enum.cpp` (schema `ftqc_non_css-cluster-1`, $R = \max(r+1, 2r_{\mathrm{ball}})$ cluster enumeration & exact 5-rate KP remainder), `compile_verified_s2_spam_circuit` (offline-`per_cat` Mode S2 SPAM), `find_verified_fold_automorphisms`/`get_distance_symmetry_roots`, `verify_registry_symplectic_cluster_term` & `ftqc verify` replay, and `windowed-symplectic-cluster-cert` + cross-code `oratomic-5block-ccz`/`cross_code_bridge` and non-double-counting fixes in `algorithm_cert.py` and `lowering_audit.py` (`check_p9_symplectic_cluster_and_two_round`, `C77`-`C84`).

- 2026-12-06. Strengthened `ftqc_non_css`, `ftqc`, and `ftqc_compose` with Theorem D2 unbounded-footprint Stage-I completeness certificates (`ftqc_non_css-stage1-d2-1`, `local_mwd_stage1_solve`), Theorem E3 staggered parallel cut-set ancilla factories (`schedule_mode="parallel_e3"`, `retry_granularity="per_cat"`), and `two_round` unflagged control schedules, verified by `check_p8_uhr_d2_e3` and controls `C45`–`C52`.
- 2026-12-06. Strengthened 2D surface-code FTQC pipeline (`ftqc_decoders/matching_peierls.py`, `ftqc_compose/{windowed_cluster,surface_magic_factory,algorithm_cert,grid_layout,lowering_audit}.py`): added 5-rate J3 noise and exact Bernoulli Peierls MGF (`mgf_mode="bernoulli"`, `BERNOULLI-LS-FORBIDDEN`, `L14`), Theorem S1-C corner postselection and expansion (`certify_surface_t_injection_and_growth`), 11 compiled `Z[omega]`-replayed surface PPR/two-stage factories (`certify_surface_ppr_factory`, `certify_surface_two_stage_ccz_factory`), pooled factory retry banks (`retry_mode="pooled"`) with corridor mux/drain and per-band `magic_routes` checks, `min_spectator_memory_windows`, and tests `P0`–`P3` + `C53`–`C60`.
- 2026-12-06. Hardened competition judging and `ftqc_non_css` for J1-J4 (`tools/ftqc_non_css/{contraction,schedules,ancilla_factory}.py`, `tools/ftqc/{compat,registry,verify}.py`, `tools/ftqc_compose/algorithm_cert.py`, `FTQC_Certificates/judge/ftqc_judge.py`): enforced mandatory Stage-I LRAT completeness (`UNVERIFIED-STAGE1-COMPLETENESS`) with Theorem A connected-fault and trap-clause fixes and five compact `t_core = 1` fixtures; separated CSS 4-tick `steane_ec_<code>_dem`, fixed Knill wire-B `2 * ci` idle cost, and required scheduled Shor-cat Steane/Knill ancilla factories (`UNCOSTED-ANCILLA-SUPPLY`); added `ftqc_problem-3` explicit five-rate noise pinning and `ftqc_problem-2` uniform-`p` enforcement (`NOISE-RATE-MISMATCH`); added `--strict-clean` provenance verification (`DIRTY-PROVENANCE`) plus competition exploit controls `C38`–`C44`.
- 2026-12-06. `ftqc_non_css` + `ftqc`: cryptographically bound standalone and circuit percolation certificates (`ftqc_non_css-percolation-2` with `claim.distance_binding` and `diagnostics.d_lb_verified: true`), added `python3 -m ftqc_non_css prove-distance`, five deterministic `SBNB1` fixtures, gzip/zlib proof decompression in `ftqc verify` (`--dep-dir`), `DISTANCE-UNBOUND` default refusal in `certify` (with explicit `--trust-d-lb` / `CONDITIONAL: d_lb unproved` opt-out for `-1` receipts), tightened `Form B` orbit-LRAT/BnB guards in `distance_lrat.py`, duplicate-key checks on `ftqc_non_css-*` paths, registry distance-digest verification, and `ftqc_compose` `algorithm_cert` `distance_sha256s` provenance propagation.
- 2026-12-06. `ftqc_non_css`: `certify` receipts carry a `diagnostics` block (code, prior p, radii, `stage1_lrat_verified`, `d_lb_verified: false`), so `python3 -m ftqc verify` replays them; it refused them before with `EXECUTION-REFUSED: 'code'`. The CLI's default radii now match the ones `ftqc verify` replays, `certify` warns on stderr that `--d-lb` is taken on trust, and the selftest prints named `SKIP` lines when CaDiCaL or the C++ search is absent instead of passing silently. `FTQC.md` presents the package as a loosely coupled companion to the eight core tools (new section 10), and its guide is rewritten.
- 2026-12-06. Added `tools/ftqc_non_css/` (symplectic stabilizer halving folds, pure-Python `SBNB1`/LRAT distance proofs, Knill/Steane/2-flag fault-bundle schedules with Verified Mode S2 non-CSS SPAM, Stage-I LRAT trapping-core contraction, and rational equitable-orbit bipartite Kotecky-Preiss percolation bounds) and integrated narrow-waist `ftqc_non_css-*` schemas and `windowed-percolation-cert` into `tools/ftqc/` and `tools/ftqc_compose/`, with `C31`–`C36` exploit controls.

- 2026-12-05. Added SOFT reference enclosures, authenticated distance-five modular points, exact d3 physical replay, bare-T ports and exact framed surface fidelities in `ftqc_magic check/verify`. See the ftqc_magic guide.

- 2026-12-05. Added the opt-in `ftqc_uncompute ideal-census` command for the elementary gate, live-location and qubit-time cost of a verified arithmetic QASM program.

- 2026-12-05. Hardened `ftqc_decoders/cluster_cert.py` (`SHARD-DUPLICATE-COORDINATE` refusal on overlapping orbit subshards) and `ftqc_decoders/effective_distance.py` (forward `bp_fallback` in `run_decoder` for `local_mwd` bit-exact C++/Python parity); added `C27`–`C30` ultra-high-rate CSS adversarial controls in `ftqc_compose/test_competition_exploits.py` (all rejected with `0` leaked).

- 2026-12-05. Added CPM-PP and APM-CRT syndrome-extraction schedules (`ftqc_decoders/lp_schedules.py`, `cluster_cert.py`, `test_lp_schedules.py`) with banked hook-safe `CPM_PP_SAFE_BLOCK_ORDERS`, exact Heisenberg pullback verification, and full Z_P/CRT spacetime DEM automorphism lifting; added `ftqc_gadgets/conv_surgery.py` (`test_conv_surgery.py`) implementing Maskara et al. direct starters with Definition 2 logical-faithfulness checks, spatial chain-map convolution with fail-closed unit checks & Prop. 3 witnesses, homological-product temporal fault complexes, subgroup H<=G programmability tradeoffs, and certified parallel magic-state loading (`CULTIVATION-ESCAPE-GAP` enforced), refactoring `ftqc_extractors/addressable_surgery.py::build_pp256_orbit_surgery_study` to delegate to `conv_surgery.py` with bit-exact `PP256_Merged576` SHA parity.

- 2026-12-05. Extended `ftqc_codes` for Tier-1 ultra-high-rate CSS codes (`families_highrate.py`, `codes.py`, `orbit_minweight.py`, `packet_basis.py`, `test_packet_basis.py`): added `CPM_CSS_V1` loader (`load_cpm_text`/`load_cpm_file`), compact CSS CPM-PP frontier codes (`pp104`, `pps110a`, `pp160`, `pp180`, `pp232`, `pp248`, `pp276`), Zhao et al. Table A1/E1 APM codes (`apm2304_i1`, `apm2304_i2`, `apm4608_i1`, `apm4608_i2`) with exact CRT maximal-abelian subgroup linearization (`verify_apm_crt_linearization`, `apm_kasai_code`) and automatic APM automorphism inference in `orbit_minweight.infer_default_automorphisms`, plus `packet_basis.py` implementing odd-`P` finite-field & even-`P` primary-packet decomposition, canonical regular-orbit logical bases, and Maskara et al. group-algebra systematic standard form `(S_X, S_Z, L_info)`.

- 2026-12-04. Extended `cluster_cert.py` and `accel/orbit_cluster_enum.cpp` with `--subshard-depth 4` (`max_cluster_size >= 4`), optional deterministic `--max-witnesses-per-size K` (`failing_witnesses_by_size`) in both C++ and Python, and fail-closed `SHARD-DUPLICATE-COORDINATE` / `decode_failures_only` consistency checks in `aggregate_cluster_orbit_shards`. Added `tools/ftqc_decoders/orbit_pilot.py` (`complete_graph_orbit_coord_masses`, `validate_pilot_manifest_and_shards`, `stratified_srswor_summary`, `serfling_upper_margin`) and selftest leg `L13_orbit_depth4_witnesses_and_pilot`. Existing callers and default shard outputs are unchanged.

- 2026-12-04. Corrected cross-noise cluster polynomial evaluation for heterogeneous circuit mechanisms. Regenerate LS comparisons derived from depolarizing receipts.

- 2026-12-03. Added fail-closed `--subshard-depth 3` (`subshard_depth=3` in `cluster_cert.py` and `orbit_cluster_enum.cpp`) with bit-exact C++/Python parity and `SHARD-CONFIG-MISMATCH` enforcement across mixed depths, enabling uniform `(r_a, w, v)` load balancing across large `subshard_mod` values at `w >= 4` circuit and `w >= 6` static.

- 2026-12-02. Added zero-float C++17 orbit accelerators and orbit-compressed KP witnesses (`tools/ftqc_decoders/accel/orbit_cluster_enum.cpp`, `tools/ftqc_codes/accel/orbit_minweight_fast.cpp`, `cluster_cert.py`, `orbit_minweight.py`, `test_cpp_accel.py`): `solve_orbit_kp_tree_witness` compresses KP solving to mechanism orbits (`>480s -> ~64s` on `mitten150_circ_r2`), `aggregate_cluster_shards` / `aggregate_cluster_orbit_shards` bank `kp_witness` and `kp_threshold_witness` with fail-closed `FORGED-KP-WITNESS` replay verification in `evaluate_cluster_polynomial`, and `eval_cluster_orbit_shard_cpp` / `eval_orbit_minweight_cpp` provide sharded zero-float C++17 execution with bit-exact parity (`28–31x` speedup on `bb54`/`gb62`/`na2bga_72`).
- 2026-12-03. Added the opt-in twelve-tick addressed CCZ consumer with fixed primitive costs across measurement outcomes.

- 2026-12-03. Added explicit two-address feedback for scheduled Golay recovery and arbitrary-mask frame transport for CCZ injection.

- 2026-12-03. Added opt-in clocked Golay syndrome correction, parallel preparation, and consumption of scheduled CCZ resources. The existing offline compiler uses the same extraction of its injection layer and retains its wire order and costs.

- 2026-12-03. Fixed non-square cyclic LP modular indexing in `ftqc_decoders/lp_schedules.py` (`lp35_1122` X/Z pullback & orbit lifting); added exact bitmask `_mechanism_power_graph` in `ftqc_decoders/linked_cluster.py`; added 1-WL orbit-collapsed KP witness solver (`solve_kp_tree_witness_orbit`), cached `kp_witness`/`kp_threshold_witness` exports, and live rescaling in `ftqc_decoders/cluster_cert.py`; added closed-box `certify_inblock_distillation_factory` and `windowed-cluster-cert` / `block_packing` wiring in `ftqc_compose/{inblock_factory,algorithm_cert,lowering_audit}.py`.

- 2026-12-02. Added an opt-in rotated surface decode/compute grid baseline with an exact fault floor and primitive tape export.
- 2026-12-02. Added an optional physical two-sector correction schedule and CSS-decoded carry readout to the ordinary grid study. Its output retains the measured error exclusion.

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

2026-12-06: added exact GF(2^s) self-dual qudit basis arithmetic (`galois_qudits.py`), binarized quantum Reed--Solomon codes and exact all-orders MDS/cat-retry bounds (`quantum_rs.py`), `bb_steane_x`/`bb_steane_z` automorphism-reduced memory circuits in `cluster_cert.py`, and the concatenated RS-over-BB composer (`concat-rs-bb` in `rs_over_bb.py`, `rs_over_bb_bicycle.py`) with C69--C76 adversarial exploit controls and zero IEEE-754 floats.

## 2026-12-10 — `ftqc_aft` Placed-Window Certification (`aft-correlated-cert-2`, `C123`–`C130`)
- Added `placed_schema.py`, `placed_compiler.py`, `placed_verify.py` (strictly independent pure-stdlib verifier), and `baseline_all2all.py`.
- Fixed multi-`terminal_obs` pullback folding in `lop_projector.py`, dual-sector `XZ` CW partitions + `certify_surface_cw_periodic_bound` in `correlated_cert.py`, `active_support_size` checks in `registry.py`, and multi-block internal LOP factory certification in `aft_factories.py`.
- Kept `aft-correlated-cert-1` backward-compatible tagged `window_binding='unbound-legacy'`; added `P0`–`P7` and `C123`–`C130` in `ftqc_compose.test_aft_placed_controls`.

- **2026-12-20 (`ftqc_priced_cards`):** Added zero-float `timeline_relifter.py` (coupled EDF factory-cap scheduler, 2-pass backward right-shift buffer minimizer, and `FastTimelineModel` exact C2v2 evaluator) plus `timeline_relifter_test.py` (P0-P2, P7).

- **2026-12-24 (`ftqc_cards.uhr`, `ftqc_cards.hgp`, `ftqc_decoders` — HGP10):** Added `hgp_spec.py`, `circuit_diff.py`, `hgp_circuit_profiles.py`, `idle_aware_scheduler.py`, WalkSAT parity-repair compressor and symmetric ordering in `schedules.py`, `axis="X"` and `round_layers_override` in `competition_export.py`, `t_paths_override`/`cycles_override` order preservation in `extractor_builder.py`, `css_sector_split.py`, `decoder_loss_report.py`, `wave2_candidates.py`, `run_wave2_decoder.py`, and bit-exact pow2/fast-s1 upgrades in `accel/relay_bp_exact.cpp` (rebased onto `6a2115f` consolidation layout).

## 2026-12-26 — PV2 Proofreader close-out (`ftqc_decoders`)
- Merged `ARB_TEL` (`c904a95`) default OFF (~2.5x sequential cost), `UHR_TEL_EXACT_COMPAT`, `UHR_TELE_SEED`, and `RELAY_OSD` (`no_arbiter`).
- Added pluggable zero-float `run_proofreader_session<HostT>` (`proofreader.hpp`) with Host #1 `hybrid_card_decoder.cpp` and Host #2 `relay_bp_exact.cpp` (`--proofread-arm`).
- Added host-agnostic `accel/proofreader_cli.cpp`, `ExactArbiterPy` + `verify_cost_log` + `audit_generation_hygiene` (P17) in `proofreader.py`, and `python3 -m ftqc_decoders proofread`.
- Added Track N1 weight-excess trigger (`WEX_MODE=1/2`), Track N2 mechanism-flip proposer (`SF`, exact repair `e_hat = t ^ e_prime`), and `UHR_PROOFREAD_MODEL_FILE` JSON tree loader.
- Shipped `v3_on_px1` under `tools/ftqc_decoders/examples/proofreader/` as worked example only (`is_default: false`); updated `README.md`, `GUIDE.md`, `catalog.json`, `FTQC.md`.
