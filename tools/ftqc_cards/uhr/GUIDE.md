# ftqc_cards.uhr

## What it does

`ftqc_cards.uhr` builds price cards for high-rate codes. A price card gives, for each basic operation of a code block
(memory, input and output, measurement of a logical product, magic-state injection), the circuit that performs it,
its physical qubits, its ticks and a bound on its error.

For a listed code the package builds the syndrome-extraction and surgery circuits, checks them without noise, searches
for small sets of faults that flip a logical result without being detected, turns sampled failure counts into confidence bounds, and exports
the card. It ships C++ source for its decoders. It can also export a card for the interface between a high-rate block
and a surface-code patch.

## When to use it

Use it to price one block of a high-rate code, or a joint measurement between such a block and a surface patch.

Use a neighbour instead in these cases:

- Surface-code cards, the 144-qubit gross-code memory card, factory cards, or pricing a whole program:
  `ftqc_cards.priced`.
- The cyclic hypergraph-product extractors of one paper, with Stim circuits: `ftqc_cards.hgp`.
- The parameters or distance of the code: `ftqc_codes` and `ftqc_distance`. The roster here lists claimed distances.
- An error bound proved without sampling: `ftqc_decoders` or `ftqc_compose`.

## What the output means

- `footprint_by_primitive` is in physical qubits and `duration_by_primitive` is in ticks.
- Error bounds are one-sided confidence bounds computed from sampled counts, at a stated confidence. They are not
  proofs. A fault witness of weight `w` shows that `w` faults can cause a logical error.
- A card that has been exported but not scored carries no certified error. The competition's `verify_card.py`
  gives the verdict.
- Building a card with a circuit whose checks are not deterministic raises an error with a code, for example
  `BACKWARD-NONDET` or `TABLEAU-VERIFICATION-FAILED`.
- `rule_7_6_anchor_extrapolate` returns `"valid": "false"` with a `reason` when the sampled points do not support
  an extrapolation to the target noise rate.

## Before you believe it

The battery takes about 10 seconds. It checks circuits for several codes without noise, plants corruptions that must be
refused, and checks the confidence bounds and witness search:

```sh
python3 -B tools/ftqc_cards/uhr/selftest.py
```

It does not run the exporter tests. To see one export end to end, build a card for the 7-qubit Steane code:

```sh
PYTHONPATH=tools python3 -m ftqc_cards.uhr.competition_export component --code Steane \
  --out "$(mktemp -d)/steane" --allow-placeholder-decoder
```

It must report `n` = 7 and `k` = 1. A real card must then be sampled and scored by the referee in a checkout of
the card competition. That referee is the independent check.

## Usage

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

Zero-float (`Decimal` + `Fraction`, zero IEEE-754 floats, zero `ast.Div`) companion package closing the `ftqc_*` tool gaps required to compile, verify, witness-audit, decode, and price Ultra-High-Rate (UHR) FTQC competition price cards at physical depolarizing noise $p = 1/1000$ without `FUSE`.

### Supported Primitives & Modules

- **`circuit_ir.py`**: Three-zone (`ENCODE -> BODY -> READOUT`) ticked Clifford IR, mandatory uniform `D1` idling on untouched live body qubits, exact Rational `backward_sweep` and independent `forward_dem_crosscheck`, bitpacked `SignedTableau` (`verify_noiseless_tableau`), and `2k` entangled Choi encoder/readout (`symplectic_choi_rank`, `verify_choi_interface`).
- **`compact_surgery.py`**: Minimum-weight stabilizer coset representative reduction (`reduce_coset_weight`), single-pass joint low-weight symplectic logical basis completion (`build_joint_low_weight_symplectic_basis`), and bridge static distance / check-weight auditing (`verify_bridge_static_bounds`).
- **`schedules.py`**: Pullback-verified CSS CNOT scheduler (`schedule_css_round`), Bravyi–Cross–Yoder 9-tick interleaved bicycle schedule (`schedule_bb_9tick`), hook-preserving merged complex scheduler (`schedule_merged_css_round`), cached $Z_P$-equivariant schedules for `PP104`, `PP248`, `PP576` and `K4_P31_C1_D6_U5_29` while running generic $Z_P$ / `group_lifted_product` search symmetrically without size bypasses (excluding `PP184`/`PP232` holdouts from caches), König bipartite coloring for arbitrary merged complexes, and rotated surface `[[d^2, 1, d]]` 6-tick N/Z layers (`surface_round_layers`).
- **`surgery_compiler.py`**: Full 3-stage surgery compiler (`compile_three_stage_surgery`) with Claim-C1 merge/split determinism, hook-preserving merge scheduling (`preserve_merge_hooks=True`), split Pauli frame completion ($T_{\mathrm{anc}} p_\ell = s_\ell$) across all $k-m$ surviving spectators, and Claim-C3 `r_in + r_merge` unified split detector placement (`Delta_t_max == 1`). Also provides `compile_uhr_memory_context` (`MEM`) and `compile_uhr_io_context` (`IO`, supporting `round_layers_override`).
- **`hybrid_bridge.py`**: Tanner-Induced Chord-Split Ladder bridge `(G_0, F_0) \square P_m` (`build_tanner_chord_ladder_bridge`, `compile_hybrid_surface_uhr_ppm`, `make_rotated_surface_css`) coupling rotated surface patches or identical UHR blocks with bounded check weight and exact merged logical distance.
- **`aut_and_inj.py`**: Certified `AUT_SHIFT` (`<= 2`-involution SWAP network), `AUT_TCX` (parallel transversal `CX` with weight-2/3 crossing detectors), `INJ_HYBRID` (noisy Li corner preparation + local-corner `ps_radius=6` post-selection detectors `D_ps` retaining all outer `D_rem` + Tanner-chord surface->UHR loading), and `INJ_NATIVE` (simultaneous `k`-carrier encoder + `D_ps`).
- **`witness_audit.py`**: DEM-level fault-witness search (`find_fault_witness`: exact `w=1,2,3` + randomized sparse GF(2) information-set RREF) and independent XOR verifier (`verify_fault_witness`) producing Rule 7.6 slope caps $\lceil w/2 \rceil$.
- **`referee_bridge.py`**: 80-digit pure-`Decimal` (`ROUND_FLOOR` / `ROUND_CEILING`) Clopper–Pearson confidence bounds (`clopper_pearson_lower`, `clopper_pearson_upper`), Bonferroni adjustment (`bonferroni_alpha`), strict 3-anchor Rule 7.6 gate (`rule_7_6_anchor_extrapolate`: $u_1 \le 0.10$, $k_{\min} \ge 20$, spacing $\ge 1.3$, $p_3/p \ge 1.5$), sparse `DEM_UHR_V1` + `.rounds` exporter, and untrusted subprocess hex-syndrome referee driver (`run_untrusted_decoder`, `sample_and_score_dem`) + shuffled & batch-split statelessness verifier (`verify_decoder_statelessness`).
- **`program_pricing.py`**: Exact `Fraction` + 80-digit `Decimal` `[[15,1,3]]` MacWilliams polynomials (`exact_15to1_accept_prob`, `exact_15to1_error_prob`, `stage_15to1_bound` enforcing `"S_X"` twirl and domain $[0, 1/2]$), 2-stage `15:1 -> 15:1` UHR-hosted/Hybrid factory pricer (`price_two_stage_15to1_factory` with Stage-1 independence & Stage-2 residual guards), and `Program-League` evaluator (`evaluate_card_program_cost`, `compare_uhr_vs_surface`).
- **`uhr_cards.py`**: Roster (`UHR_ROSTER` / `UHR_BENCHMARK_CODES`: `HGP450`, `HGP882`, `PP104`, `PP248`, `PP576`, `mitten150`, `mitten540`, `mitten975`, `BB144`, `BB288`, `BB360`, `BB720`, `BB756`, `GB510`, cold holdouts `PP184` & `PP232`, Tier-E `APM1152` & `Halved_PP52`, surface baselines `SURF19`, `SURF29` & `SURF35`), basis completion, card assembly (`build_full_uhr_card`), and JSON bundle serialization.
- **`accel/`**: Standalone zero-dependency C++17 solver core (`uhr_solver_core.hpp`), untrusted CLI hex-syndrome decoders (`uhr_bposd_relay.cpp`, `uhr_telescope_dec.cpp`), and multi-threaded deterministic oracle runner (`uhr_oracle_runner.cpp`) supporting `--mode mwpm` (exact Kuo/Gabow integer weighted Blossom), `--mode telescope` (S0 fast NMS + S1 symmetric disordered-memory Relay-BP + S2 column-wise incremental GF(2) OSD-CS + S3 B&B `4096`-node cap), `--mode relay`, and Claim-C3 sliding-window decoding (`--windowed`).

- **`competition_export.py`** & **`tests/test_competition_export.py`**: Not run by the selftest. Strict competition `v2` (`uhr-ftqc-card-v1` / `uhr-ftqc-interface-v1` with `uhr-ftqc-card-receipt-v2`, `F01`–`F17`, zero-float AST hygiene) exporter for UHR component cards (`MEM`, `IO`, `PPM_IN`, optional `PPM_X`; `INJ` omitted per `U2-v2` fallback) and 3-context `(zz_z, zz_x, zz_x_wit)` UHR–Surface `ZZ` interfaces (`Claim U1` Regime-2 `X`-MEM encoder fix, exact `lcm(w_A, w_B)` seams, preserved `block_shifted_layers`, `m_layers & r_merge >= min(d_A, d_B)`, exact GF(2) `split_frame_Z` on all spectators, handling both product-state and Choi `mem_x` component cards).
- **`accel/uhr_competition_telescope.cpp`** & **`accel/run_telescope.py`**: Self-contained zero-dependency single-file C++17 decoder (shipped verbatim as `decoders/telescope_decoder.cpp` + `decoders/run_telescope.py`, zero `"bposd"` substring) adapting Fix D v2 with streaming `"sparse-v1"` JSON parsing, exact $O(1)$ open-addressing MAP weight-1 lookup (`F17`), dense-row guard (`deg > 1024`), automatic CSS sector projection, `S0` serial NMS -> `S2a-fast` UF-LSD-CS -> `S1` Relay-BP -> `S2c`/`S2b` OSD-CS -> `S3` BnB polish, and PID-unique atomic `$TMPDIR` compile/exec launcher.

### Running Self-Tests & Building C++17 Accelerators

```bash
# Python zero-float AST audit + P0-P7 structural suite (run from the repository root)
python3 -B tools/ftqc_cards/uhr/selftest.py --full

# Include cold holdout P8 check explicitly (after hyperparameter freeze)
python3 -B tools/ftqc_cards/uhr/selftest.py --include-p8-cold --holdout-code PP232

# Compile C++17 decoders and oracle (needs a C++17 compiler)
make -C tools/ftqc_cards/uhr/accel
```

### Negative Controls & Refusals

- Any IEEE-754 `float` / `complex` literal or `ast.Div` (`/` operator) fails the package AST gate (`FLOAT-FORBIDDEN`).
- Non-deterministic detectors or wrong split Pauli frames fail `backward_sweep` (`BACKWARD-NONDET`) and `SignedTableau`.
- Sliding-window decoding with `w_buf < Delta_t_max` fails explicitly (`REFUSE [C3-BUFFER-VIOLATION]`).
- Local-corner `ps_radius < 3` (X) or `< 4` (Z) fails (`INVALID-PS-RADIUS`); correlated Stage-1 inputs fail (`CORRELATED-STAGE1-FORBIDDEN`); wrong twirl gates fail (`INVALID-MAGIC-TWIRL`).

### Multi-Slot UHR–Surface Interface Export

`competition_export.py` provides `export_uhr_surface_multislot_interface_card` (with
multi-start coset reduction `_reduce_coset_weight_multistart`) to emit strict-`v2`
`uhr-ftqc-interface-v1` cards certifying `ZZ` across multiple logical slots `slots_a`
using a single shared `maps/{A,B}.json`. All `3 * |slots_a|` contexts are padded to
exact equal `footprint_qubits` (via disconnected `RX`/`MX` ancillas inside
`INSTANCE_START..INSTANCE_END`) and exact equal `duration_ticks` (via trailing idle
ticks), satisfying `verify_card.py` cross-context equality checks.

#### HGP storage candidates

`HGP450` and `HGP882` use the full circulant of the reciprocal check polynomial and `ftqc_codes.constructions.hgp`. Their distances remain claims pending independent certification.

## Modules

- `uhr_cards.py`: the list of codes, their logical bases, and assembly of a full card.
- `circuit_ir.py`: ticked circuits, fault propagation, and noiseless checks of the logical action.
- `schedules.py`: order of the CNOTs in each syndrome round.
- `compact_surgery.py`: low-weight logical operators and distance checks for the surgery ancilla.
- `surgery_compiler.py`: circuits for measuring logical products, and for memory and input or output.
- `hybrid_bridge.py`: joins a high-rate block to a surface patch or to another block.
- `aut_and_inj.py`: circuits for code automorphisms and for magic-state injection.
- `witness_audit.py`: finds and checks small sets of undetected faults that flip a logical result.
- `referee_bridge.py`: confidence bounds, the extrapolation rule, and running a decoder as an untrusted program.
- `program_pricing.py`: cost of two-stage 15-to-1 factories and of small programs on a card.
- `competition_export.py`: command that exports component and interface cards for the competition.
- `accel/uhr_solver_core.hpp`: C++ decoder core (matching, belief propagation and ordered statistics).
- `accel/uhr_bposd_relay.cpp`: command-line decoder, belief propagation mode.
- `accel/uhr_telescope_dec.cpp`: command-line decoder that tries fast methods first.
- `accel/uhr_oracle_runner.cpp`: multi-threaded sampler and scorer.
- `accel/uhr_competition_telescope.cpp`: single-file decoder shipped inside exported cards.
- `accel/run_telescope.py`: compiles and starts that decoder on first use.
- `selftest.py`: the acceptance battery.
- `hgp_spec.py`: restricted schema/loader for derived HGP extractor specs and Table-6 `build_extractor_from_spec`.
- `circuit_diff.py`: qubit-role, detector, mechanism, CNOT-layer, and idle-location circuit diff.
- `hgp_circuit_profiles.py`: named zero-float noise profiles (`paper_2606_03507`, `contract_v2`) and 20-Bell 3011q `P1` profile.
- `idle_aware_scheduler.py`: idle-aware CP-SAT and 9-tick 3-phase HGP syndrome-extraction scheduler.
- `css_surgery.py`: degree-capped single-product CSS surgery (`zheng_v3`, `chord`), PySAT interleaved scheduling, and P17/T7 Stim emitter.

## PP4 Wave 1 Extensions (T1, T2, T7; 2026-12-26)
- **Named schedules (T1):** Import `get_named_uhr_schedule` from `ftqc_cards.uhr.schedules` and `export_uhr_component_card` from `ftqc_cards.uhr.competition_export`. `get_named_uhr_schedule("PP576", "l8_s09")` returns a verified copy of `l10_k00`, `l8_s09`, or `l8_s02` (`tick_plan`, `depth_cnots`, `ticks_per_round`, `d_window`). Minimal `MEM_Z` rebuild recipe (returns in ~17 s with `include_ppm_in=False`, vs >2 min with `include_ppm_in=True`):
  ```python
  from fractions import Fraction
  from pathlib import Path
  import hashlib, stim
  from ftqc_cards.uhr.competition_export import (
      export_uhr_component_card, apply_contract_noise_to_stim,
  )
  export_uhr_component_card("PP576", Path("/tmp/pp576_l8_s09"), schedule_name="l8_s09", include_ppm_in=False)
  raw = Path("/tmp/pp576_l8_s09/circuits/mem_z.stim").read_text()
  # Exported files use custom 3-zone markers (#!REF_QUBITS, ZONE_ENCODE, ...);
  # pass through apply_contract_noise_to_stim before calling stim.Circuit(...).
  noisy = apply_contract_noise_to_stim(raw, p_gate=Fraction(1, 1000), idle_ratio=Fraction(1, 1))
  stim_sha = hashlib.sha256(noisy.encode()).hexdigest()  # l8_s09 MEM_Z: 6ae4475d...
  dem = stim.Circuit(noisy).detector_error_model(decompose_errors=False, allow_gauge_detectors=False)
  ```
  Note: `export_uhr_component_card` does not return `stim_sha256`/`dem_sha256` directly; hash the `apply_contract_noise_to_stim` output (and for `dem_sha256`, the canonical text or `sparse-v1` DEM matching the reference receipt).
- **Configurable idle noise (T2):** `ContractSpec(idle_ratio=Fraction(1, 10))` and `apply_contract_noise_to_stim(..., idle_ratio=...)` scale `DEPOLARIZE1` idle errors independently of gate/SPAM errors (`1` = `free`, `1/10` = `sd-i10`, `0` = zero-idle diagnostic). `write_sparse_v1_dem_json` (in `ftqc_cards.uhr.competition_export`) merges DEM mechanisms with `Decimal` arithmetic; note it is pure Python and takes >2 min on full `1.68M`-error `PP576` DEMs (fast on smaller gadgets). Believe it when: `idle_ratio=1` matches `free` digests bit-for-bit (P20) and `idle_ratio=1/10` matches an independent Stim builder mechanism-by-mechanism (P19).
- **Export check (T7):** `ftqc_cards.uhr.competition_export.assert_circuit_export_p17(stim_text, basis=..., n_final=..., flips_supp=..., expected_obs=..., run_neg_controls=True)` rejects nonlocal final detectors and redundant observables (`ValueError` or `pass=False`). **Caveat for single-observable (`k=1`) gadgets:** `build_interleaved_surgery_stim` populates `meta["flips_supp"]` strictly from `surv_flips_other` (omitting a flip vector for the measured ancilla observable `obs[0]`), and `_corrupt_redundant_observable` requires `>= 2` observables (`ValueError: Need >= 2 observables for P17b corruption`). For `k=1` circuits, supply a manual flip vector for `obs[0]` and pass `run_neg_controls=False`; for `k >= 2`, include the `obs[0]` flip vector alongside `meta["flips_supp"]` with `run_neg_controls=True`. Believe it when: clean passes and both synthetic corruptions raise/fail on `k >= 2`.

## Shared `sd_i10` Noise Profiles (2026-12-26)
- Shared profile definitions live in `tools/ftqc_cards/noise_profiles.py` (`sd_i10`, `contract_v2`, `paper_2606_03507`, `idle_zero`) and are re-exported by `hgp_circuit_profiles.py`.
- `competition_export.py` accepts `contract in ("free", "free_i10")` via `SUPPORTED_FREE_CONTRACTS`.

## PP4 Wave 2 Extensions (T6, T10; 2026-12-27)
- **General CSS single-product surgery (`css_surgery.py`, Rule-4 T6):**
  - `synthesize_zheng_v3(n_base, hx_base, hz_base, axis, op_mask, *, deg_cap=10, m_thick=2, max_anc_qubits=500, n_alg2_trials=128, seed=0)` builds a degree-capped CSS surgery ancilla (Zheng, Jiang, and Xu, `arXiv:2510.08523v1`, App. E Algs. 1-2 + Eq. E5) with greedy 2-XOR weight reduction; preserves `k_merged == k_base - 1` and zero-float/`ast.Div`-free AST.
  - `synthesize_chord_single_product(...)` wraps `hybrid_bridge.build_tanner_chord_ladder_bridge` for single-product chord-ladder merges.
  - `verify_single_round_schedule(...)`, `solve_interleaved_css_schedule(...)` (PySAT `Cadical153` with optional warm-start `fixed_layers` and Konig bipartite fallback), and `build_interleaved_surgery_stim(...)` (local final detectors, `2k - 1` observables, configurable `p_idle_str`).
  - Believe it when: `python3 -B -m unittest ftqc_cards.uhr.tests.test_css_surgery` passes (Steane Z/X round-trips, broken-schedule negative controls, PP576 footprint regression, zero-float/zero-div AST check).
- **Worked example (`examples/pp576_zw4_r16_demo.py`, T10):** Builds a single-product `PP576` Z surgery ancilla within the `2,600`-qubit budget and runs an end-to-end Steane round-trip with Stim determinism check.
