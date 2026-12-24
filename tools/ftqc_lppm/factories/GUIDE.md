# `ftqc_lppm.factories`: Exact L-PPM Factory Compiler, Open-Box Search & Verifier Bridges

Certified zero-float, zero-`ast.Div` (`P0`-compliant) package supporting L-PPM magic-state
distillation, compression, open-box binary cubic search, qLDPC / Clifford-check auditing,
catalytic channel certification, and multi-stage competition DAG wiring under the Unified
L-PPM model (`SPECIFICATION.md`).

## Modules

- `exact_math.py`: Pure integer / `Fraction` arithmetic (`frac_div`, integer `frac_to_dec_str`),
  exact $\mathbb{Q}(\omega_8)$ ring arithmetic (`QOmega8`), strict zero-float JSON loader/dumper,
  and AST purity scanner (`ast_zero_float_div_audit`).
- `compiler.py`:
  - `compile_css_factory`: Compiles any `BinaryFactory` / `BorrowedIdentityFactory` into a valid
    `lppm-factory-v1` L-PPM schedule (`affine_proof` compatible).
  - `compile_symbol_ccz_factory`: Compiles any `(A, B, cold_triples)` satisfying `P-Thm-2` Part (a)
    into a valid `symbol_proof.py` (`CCZ projection`) schedule with sparse `(G0+G1)^perp` Z-PPMs
    and delayed `MAGIC_IN`.
  - `compress_lppm_schedule`: Schedule & Z-PPM basis optimizer minimizing `V_run` on existing L-PPM
    factories (`Klein_25CCZ_3TOF_twins`, `L1_14T_2CCZ`, Track 1/2 CSS schedules).
  - `statevector_verify_lppm`: Exact $\mathbb{Q}(\omega_8)$ $2^n$ statevector oracle (`P3`).
- `symbol_search.py`: Exact `Fraction` symbol-MacWilliams evaluator, `Klein` compression + L1 feeder
  pairing search, `PG(2,8)` Denniston `(28;4)`-arc & `r=9`/`r=12` open-box search, Track 1 $d=4$
  `T` factory search, Tier B $\mathbb{F}_4$ `CS` receipts, and `d_2 >= 4` multi-TOF $\mathbb{F}_8$ symbol search (`search_f8_d4_multi_tof`).
- `qldpc_audit.py`: Orientation-fixed read-only wrapper around `ftqc_magic.qldpc_factory`,
  general abelian 3D tricycles (`[[21,3,(6,3)]]`, `[[27,3,(6,3)]]`, `[[36,3,(8,4)]]`, `[[81,3,(15,5)]]`,
  `[[114,3,(19,6)]]`), self-dual Clifford-check audits (`Steane`, `Dasu`, `Kanomata-Goto [[21,3,5]]`,
  `Min-Heo`, `HBW`), and Hybrid W1-EC bounds (`d_Z <= 5` exclusion vs `d_Z >= 6`).
- `catalytic_lppm.py`: Exact $\mathbb{Q}(\omega_8)$ CPTP oracle (`P6`) for `[[10,2,2]]` & acyclic
  $M$-round `C2T` (`{I, SX}` vs `{I, Z}`/untwirled) and Tier B individual $T$-marginal evaluation.
- `champion_wiring.py`: Multi-port / multi-stage DAG rewiring (`ftqc_lppm.reference.dag` compatible)
  with strict holdout guards (`04_chemistry_thc_512`, `06_antisym_sort_8x8`, `09_aes128_subbytes`,
  `12_shor_win_modmul_256`), untouched `verify.py` / `verify_factory.py` execution, and
  re-exported mixed-fleet primitives from `mixed_fleet_opt.py`.
- `mixed_fleet_opt.py`: Zero-float mixed-fleet DAG optimizer (`surgical_optimize_champion_dag`)
  combining strictly monotone buffer tightening (`tighten_dag_buffers_in_place`), exact 1D
  heterogeneous batch-granularity DP packing (`pack_1d_hetero_batches`), batch-preserving DAG
  rewiring (`rewire_mixed_fleet_dag`), `RAW_T`/`MAGIC_IN`-clean input port retargeting
  (`retarget_t_inputs`), GF(2)-independent syndrome-pivot asymmetric T-doping
  (`gf2_independent_syndrome_pivots`, `pick_best_asymmetric_t_doping`), non-uniform per-port `explicit_routing` sensitivity arbitrage (`rank_g0_columns_by_sensitivity`, `pick_best_explicit_routing_t_doping`, `upgrade_factory_to_explicit_routing`), shared-L1 sibling
  sweeps, and partial T-doped `L1_CCZ` ladders (`build_partial_t_doped_l1_ccz_ladder`).
- `selftest.py`: Independent `P0`-`P6` self-certification battery with deliberate red triggers.

## Acceptance Gates

Run from `bootloops/`:
```bash
python3 -B tools/ftqc_lppm/factories/selftest.py
```
To include live `P4` parity against untouched competition verifier `verify_factory.py`:
```bash
COMP_ROOT=/path/to/custom_msd_arithmetic_competition python3 -B tools/ftqc_lppm/factories/selftest.py
```
