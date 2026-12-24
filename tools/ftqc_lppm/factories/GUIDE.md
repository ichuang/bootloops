# ftqc_lppm.factories

## What it does

`ftqc_lppm.factories` turns a magic-state distillation code into a factory schedule in the L-PPM model, where a
program is a list of cycles of logical Pauli product measurements. It also shortens existing schedules, searches
small code families for new factories, audits a set of high-rate codes and catalytic protocols, and rewires the factory
part of a complete submission.

Arithmetic is exact. A schedule can be checked against an exact state-vector simulation.

## When to use it

Use it when you have a distillation code and need a schedule for it, or a schedule and want fewer qubit-cycles.

Use a neighbour instead in these cases:

- Large codes built from Reed-Muller or BCH codes, or many copies of a target packed into one code: `ftqc_lppm.msd`.
- The peak qubit count, or the volume of a whole submission: `ftqc_lppm.peak`.
- A published circuit and factory stack to compare against: `ftqc_lppm.reference`.
- The code's distance, error polynomial and acceptance, with no schedule: `ftqc_magic`.
- Physical qubits and ticks on a named error-correcting code: `ftqc_cards.priced`.

## What the output means

- A compiled factory is a dictionary in the competition's `lppm-factory-v1` form. `V_run` is its volume in
  qubit-cycles, `T_run` its length in cycles and `W_peak` its largest width in qubits. These are logical qubits and
  logical cycles, not physical ones.
- `ast-audit` prints `checked_files` and `violations`. `violations` must be 0.
- `audit-qldpc` writes one record for each code and protocol it audits.
- The compilers raise `ValueError` when a code does not meet the conditions they need. The rewiring functions
  raise `PermissionError` for the benchmarks that are held out.
- No file written here is a verified factory until the competition's own `verify_factory.py` accepts it.

## Before you believe it

The battery takes about 30 seconds. It recompiles known factories, simulates them exactly and checks that planted
defects are caught:

```sh
python3 -B tools/ftqc_lppm/factories/selftest.py
```

With `COMP_ROOT` pointing to a checkout of the L-PPM competition, the battery also runs that checkout's unmodified
`verify_factory.py` on two compiled factories. This is the independent check. It must report
`PASS P4_unmodified_verifier_parity`:

```sh
COMP_ROOT=/path/to/custom_msd_arithmetic_competition python3 -B tools/ftqc_lppm/factories/selftest.py
```

A quick first command that needs nothing else:

```sh
PYTHONPATH=tools python3 -m ftqc_lppm.factories ast-audit
```

## Usage

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

### Commands

Run from the repository root with `export PYTHONPATH=tools`. `FACTORY`, `OUT` and `KLEIN` are file paths.

```sh
python3 -m ftqc_lppm.factories compress --factory FACTORY --out OUT
python3 -m ftqc_lppm.factories audit-qldpc --out OUT
python3 -m ftqc_lppm.factories search-klein --klein-json KLEIN --out OUT
python3 -m ftqc_lppm.factories search-box9 --help
python3 -m ftqc_lppm.factories search-box12 --help
python3 -m ftqc_lppm.factories search-t1-d4 --help
```

Certified zero-float, zero-`ast.Div` (`P0`-compliant) package supporting L-PPM magic-state
distillation, compression, open-box binary cubic search, qLDPC / Clifford-check auditing,
catalytic channel certification, and multi-stage competition DAG wiring under the Unified
L-PPM model (`SPECIFICATION.md`).

### Module notes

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
  $M$-round `C2T` (`{I, SX}` vs `{I, Z}`/untwirled) and individual $T$-marginal evaluation.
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

### Acceptance Gates

Run from the repository root:
```bash
python3 -B tools/ftqc_lppm/factories/selftest.py
```
To include live `P4` parity against untouched competition verifier `verify_factory.py`:
```bash
COMP_ROOT=/path/to/custom_msd_arithmetic_competition python3 -B tools/ftqc_lppm/factories/selftest.py
```

## Modules

- `__main__.py`: entry point for `python3 -m ftqc_lppm.factories`.
- `cli.py`: the audit, compression and search commands.
- `exact_math.py`: exact rationals, arithmetic with eighth roots of unity, JSON that refuses floats, and the source-code float check.
- `compiler.py`: compiles codes into schedules, shortens schedules and checks them by exact simulation.
- `symbol_search.py`: evaluates and searches small codes that turn CCZ states into Toffoli states.
- `qldpc_audit.py`: audits high-rate and self-dual codes used as factories.
- `catalytic_lppm.py`: exact channel check of catalytic protocols that reuse a state.
- `champion_wiring.py`: inspects and rewires the factory graph of a submission and runs the competition's verifiers.
- `mixed_fleet_opt.py`: lowers the volume of a submission that mixes several factory types.
- `selftest.py`: the acceptance battery.
