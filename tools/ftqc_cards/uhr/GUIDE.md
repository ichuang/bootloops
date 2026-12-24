# `ftqc_cards.uhr`: Certified Competition-Contract UHR Price-Card Builder & Verifier

Zero-float (`Decimal` + `Fraction`, zero IEEE-754 floats, zero `ast.Div`) companion package closing the `ftqc_*` tool gaps required to compile, verify, witness-audit, decode, and price Ultra-High-Rate (UHR) FTQC competition price cards at physical depolarizing noise $p = 1/1000$ without `FUSE`.

## Supported Primitives & Modules

- **`circuit_ir.py`**: Three-zone (`ENCODE -> BODY -> READOUT`) ticked Clifford IR, mandatory uniform `D1` idling on untouched live body qubits, exact Rational `backward_sweep` and independent `forward_dem_crosscheck`, bitpacked `SignedTableau` (`verify_noiseless_tableau`), and `2k` entangled Choi encoder/readout (`symplectic_choi_rank`, `verify_choi_interface`).
- **`compact_surgery.py`**: Minimum-weight stabilizer coset representative reduction (`reduce_coset_weight`), single-pass joint low-weight symplectic logical basis completion (`build_joint_low_weight_symplectic_basis`), and bridge static distance / check-weight auditing (`verify_bridge_static_bounds`).
- **`schedules.py`**: Pullback-verified CSS CNOT scheduler (`schedule_css_round`), Bravyi–Cross–Yoder 9-tick interleaved bicycle schedule (`schedule_bb_9tick`), hook-preserving merged complex scheduler (`schedule_merged_css_round`), cached $Z_P$-equivariant schedules for `PP104`, `PP248`, and `PP576` while running generic $Z_P$ / `group_lifted_product` search symmetrically without size bypasses (excluding `PP184`/`PP232` holdouts from caches), König bipartite coloring for arbitrary merged complexes, and rotated surface `[[d^2, 1, d]]` 6-tick N/Z layers (`surface_round_layers`).
- **`surgery_compiler.py`**: Full 3-stage surgery compiler (`compile_three_stage_surgery`) with Claim-C1 merge/split determinism, hook-preserving merge scheduling (`preserve_merge_hooks=True`), split Pauli frame completion ($T_{\mathrm{anc}} p_\ell = s_\ell$) across all $k-m$ surviving spectators, and Claim-C3 `r_in + r_merge` unified split detector placement (`Delta_t_max == 1`). Also provides `compile_uhr_memory_context` (`MEM`) and `compile_uhr_io_context` (`IO`, supporting `round_layers_override`).
- **`hybrid_bridge.py`**: Tanner-Induced Chord-Split Ladder bridge `(G_0, F_0) \square P_m` (`build_tanner_chord_ladder_bridge`, `compile_hybrid_surface_uhr_ppm`, `make_rotated_surface_css`) coupling rotated surface patches or identical UHR blocks with bounded check weight and exact merged logical distance.
- **`aut_and_inj.py`**: Certified `AUT_SHIFT` (`<= 2`-involution SWAP network), `AUT_TCX` (parallel transversal `CX` with weight-2/3 crossing detectors), `INJ_HYBRID` (noisy Li corner preparation + local-corner `ps_radius=6` post-selection detectors `D_ps` retaining all outer `D_rem` + Tanner-chord surface->UHR loading), and `INJ_NATIVE` (simultaneous `k`-carrier encoder + `D_ps`).
- **`witness_audit.py`**: DEM-level fault-witness search (`find_fault_witness`: exact `w=1,2,3` + randomized sparse GF(2) information-set RREF) and independent XOR verifier (`verify_fault_witness`) producing Rule 7.6 slope caps $\lceil w/2 \rceil$.
- **`referee_bridge.py`**: 80-digit pure-`Decimal` (`ROUND_FLOOR` / `ROUND_CEILING`) Clopper–Pearson confidence bounds (`clopper_pearson_lower`, `clopper_pearson_upper`), Bonferroni adjustment (`bonferroni_alpha`), strict 3-anchor Rule 7.6 gate (`rule_7_6_anchor_extrapolate`: $u_1 \le 0.10$, $k_{\min} \ge 20$, spacing $\ge 1.3$, $p_3/p \ge 1.5$), sparse `DEM_UHR_V1` + `.rounds` exporter, and untrusted subprocess hex-syndrome referee driver (`run_untrusted_decoder`, `sample_and_score_dem`) + shuffled & batch-split statelessness verifier (`verify_decoder_statelessness`).
- **`program_pricing.py`**: Exact `Fraction` + 80-digit `Decimal` `[[15,1,3]]` MacWilliams polynomials (`exact_15to1_accept_prob`, `exact_15to1_error_prob`, `stage_15to1_bound` enforcing `"S_X"` twirl and domain $[0, 1/2]$), 2-stage `15:1 -> 15:1` UHR-hosted/Hybrid factory pricer (`price_two_stage_15to1_factory` with Stage-1 independence & Stage-2 residual guards), and `Program-League` evaluator (`evaluate_card_program_cost`, `compare_uhr_vs_surface`).
- **`uhr_cards.py`**: Roster (`UHR_ROSTER` / `UHR_BENCHMARK_CODES`: `PP104`, `PP248`, `PP576`, `mitten150`, `mitten540`, `mitten975`, `BB144`, `BB288`, `BB360`, `BB756`, cold holdouts `PP184` & `PP232`, Tier-E `APM1152` & `Halved_PP52`, feasible baselines `SURF19` & `SURF29`), basis completion, card assembly (`build_full_uhr_card`), and JSON bundle serialization.
- **`accel/`**: Standalone zero-dependency C++17 solver core (`uhr_solver_core.hpp`), untrusted CLI hex-syndrome decoders (`uhr_bposd_relay.cpp`, `uhr_telescope_dec.cpp`), and multi-threaded deterministic oracle runner (`uhr_oracle_runner.cpp`) supporting `--mode mwpm` (exact Kuo/Gabow integer weighted Blossom), `--mode telescope` (S0 fast NMS + S1 symmetric disordered-memory Relay-BP + S2 column-wise incremental GF(2) OSD-CS + S3 B&B `4096`-node cap), `--mode relay`, and Claim-C3 sliding-window decoding (`--windowed`).

- **`competition_export.py`** & **`tests/test_competition_export.py`**: Strict competition `v2` (`uhr-ftqc-card-v1` / `uhr-ftqc-interface-v1` with `uhr-ftqc-card-receipt-v2`, `F01`–`F17`, zero-float AST hygiene) exporter for UHR component cards (`MEM`, `IO`, `PPM_IN`, optional `PPM_X`; `INJ` omitted per `U2-v2` fallback) and 3-context `(zz_z, zz_x, zz_x_wit)` UHR–Surface `ZZ` interfaces (`Claim U1` Regime-2 `X`-MEM encoder fix, exact `lcm(w_A, w_B)` seams, preserved `block_shifted_layers`, `m_layers & r_merge >= min(d_A, d_B)`, exact GF(2) `split_frame_Z` on all spectators, handling both product-state and Choi `mem_x` component cards).
- **`accel/uhr_competition_telescope.cpp`** & **`accel/run_telescope.py`**: Self-contained zero-dependency single-file C++17 decoder (shipped verbatim as `decoders/telescope_decoder.cpp` + `decoders/run_telescope.py`, zero `"bposd"` substring) adapting Fix D v2 with streaming `"sparse-v1"` JSON parsing, exact $O(1)$ open-addressing MAP weight-1 lookup (`F17`), dense-row guard (`deg > 1024`), automatic CSS sector projection, `S0` serial NMS -> `S2a-fast` UF-LSD-CS -> `S1` Relay-BP -> `S2c`/`S2b` OSD-CS -> `S3` BnB polish, and PID-unique atomic `$TMPDIR` compile/exec launcher.

## Running Self-Tests & Building C++17 Accelerators

```bash
# Python zero-float AST audit + P0-P7 structural suite (run from bootloops/ or PYTHONPATH=tools)
python3 -B tools/ftqc_cards/uhr/selftest.py --full

# Include cold holdout P8 check explicitly (after hyperparameter freeze)
python3 -B tools/ftqc_cards/uhr/selftest.py --include-p8-cold --holdout-code PP232

# Compile C++17 decoders and oracle (GCC 8.5+ / 11+ / 14+)
cd tools/ftqc_cards/uhr/accel
make
```

## Negative Controls & Refusals

- Any IEEE-754 `float` / `complex` literal or `ast.Div` (`/` operator) fails the package AST gate (`FLOAT-FORBIDDEN`).
- Non-deterministic detectors or wrong split Pauli frames fail `backward_sweep` (`BACKWARD-NONDET`) and `SignedTableau`.
- Sliding-window decoding with `w_buf < Delta_t_max` fails explicitly (`REFUSE [C3-BUFFER-VIOLATION]`).
- Local-corner `ps_radius < 3` (X) or `< 4` (Z) fails (`INVALID-PS-RADIUS`); correlated Stage-1 inputs fail (`CORRELATED-STAGE1-FORBIDDEN`); wrong twirl gates fail (`INVALID-MAGIC-TWIRL`).

## Multi-Slot UHR–Surface Interface Export

`competition_export.py` provides `export_uhr_surface_multislot_interface_card` (with
multi-start coset reduction `_reduce_coset_weight_multistart`) to emit strict-`v2`
`uhr-ftqc-interface-v1` cards certifying `ZZ` across multiple logical slots `slots_a`
using a single shared `maps/{A,B}.json`. All `3 * |slots_a|` contexts are padded to
exact equal `footprint_qubits` (via disconnected `RX`/`MX` ancillas inside
`INSTANCE_START..INSTANCE_END`) and exact equal `duration_ticks` (via trailing idle
ticks), satisfying `verify_card.py` cross-context equality checks.

### HGP storage candidates

`HGP450` and `HGP882` use the full circulant of the reciprocal check polynomial and `ftqc_codes.constructions.hgp`. Their distances remain claims pending independent certification.
