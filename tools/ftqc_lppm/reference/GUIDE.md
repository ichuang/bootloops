# ftqc_lppm.reference

## What it does

`ftqc_lppm.reference` builds complete solutions to the fifteen L-PPM competition benchmarks from published
constructions: lookup tables, adders, modular arithmetic, Keccak, AES, finite-field arithmetic and others. Each
solution is a circuit plus a stack of magic-state factories, in the format that the competition accepts.

It also crosses reference circuits with other factory stacks, so that a gain can be traced to the circuit or to the
factories. `sim.py` is a separate simulator for small circuits, written from the competition specification alone.

## When to use it

Use it when you need a baseline from the literature, a working circuit to start from, or a check on a small circuit.

Use a neighbour instead in these cases:

- You want a better factory, not a published one: `ftqc_lppm.factories` or `ftqc_lppm.msd`.
- You want to shrink a submission you already have: `ftqc_lppm.peak`.
- You want to prove that an arithmetic circuit is correct at full width: `ftqc_uncompute`.
- You want physical cost on an error-correcting code: `ftqc_cards.priced`.

## What the output means

- `build` writes `compute.json.gz`, `dag.json.gz` and `build_info.json`, and prints `n_and`, `n_magic` and
  `T_comp` (logical cycles).
- This package never scores a solution itself. `enumerate_stacks` and `cellrun` run the competition's `verify.py` and
  record `passed` and `V_total_exact` (logical qubit-cycles).
- A solution that builds is not a solution that passes. A short factory stack can build cleanly and fail the error
  target. Read `passed`.
- Errors are ordinary Python exceptions. An unknown benchmark gives `KeyError`, and an input file with a
  floating-point number gives `ValueError`.

## Before you believe it

These tests finish in seconds and need nothing outside this repository. The first checks small gadgets against the
separate simulator and confirms that a planted corruption is detected. The second compares the Keccak circuit with
Python's own `hashlib`:

```sh
PYTHONPATH=tools python3 -B tools/ftqc_lppm/reference/tests/test_gadgets.py
PYTHONPATH=tools python3 -B tools/ftqc_lppm/reference/tests/test_keccak_kat.py
```

The full battery takes more than two minutes. Tests that need a competition checkout are skipped by name unless
`LPPM_COMP` points to one:

```sh
python3 tools/ftqc_lppm/reference/selftest.py
```

For a full benchmark, build it and run the checkout's own `verify.py` on the two files.

## Usage

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

KIND: library and CLI (`python3 -m ftqc_lppm.reference.<module>` with `tools/` on
`PYTHONPATH`), Python standard library only, no floating-point literals outside
the test oracle `sim.py`, exact JSON input (`dag.load_json_exact` refuses
IEEE-754 literals). Battery class: selftest (`selftest.py`).

### PURPOSE

Build **literature reference witnesses** for the L-PPM arithmetic competition
(`custom_msd_arithmetic_competition`, 15 benchmarks × 2 tracks) and measure where a
champion's lead over the reference comes from. A reference witness is an ordinary
competition submission (`compute.json.gz` + `dag.json.gz`) that the competition's
own `verify.py` scores; this package never computes a score itself.

1. **Circuit emitters.** `prog.Prog` lowers logical gadgets to L-PPM cycles with a
   fixed ASAP scheduler: temporary logical AND from one TOF state with
   measurement-based uncomputation (Gidney 2018), multi-target CNOT/CZ through one
   ancilla, Pauli-frame tracking with symbolic measurement expressions (`expr.py`).
   On top: unary iteration (`unary.py`, Babbush et al. 2018), QROM/QROAM lookup and
   measurement unlookup (`lookup.py`), Gidney adders, comparators and controlled
   adders (`arith.py`), integer and modular arithmetic (`intarith.py`,
   `modarith.py`), GF(2) logic networks (`gf2logic.py`: Keccak χ, AES S-box SLP,
   MQ monomials) and GF(2^n) multiplication, squaring, inversion and bilinear matrix
   products (`gfmul.py`). `benchmarks/bNN_*.py` assemble one reference circuit per
   benchmark, following the cited construction with the paper's own parameter
   rules.
2. **Factory stacks.** `dag.py` feeds a circuit's MAGIC_IN demand from a stack of
   commons factory schedules (bottom fed by RAW_T), with a fixed batching policy
   (a batch completes one cycle before first use; no parent batch takes two inputs
   from one child batch). `enumerate_stacks.py` enumerates every ≤ 3-level stack
   from the frozen menu and keeps the minimum `V_total` that `verify.py` accepts
   (`select_order`: pass filter, exact `Fraction` order, fewer levels, then ids).
3. **Factorial cells.** `factorial.py` crosses {reference, champion} circuit ×
   {reference menu, champion protocol pool} with the same batching policy, for any
   state types (TOF, CCZ, ...); type mismatches are refused before scoring.
   `cellrun.py` is the idempotent farm task (one candidate → `results/KEY.json`,
   atomic rename, optional patched verifier for `p_raw ≠ 1e-3` sensitivity runs).
4. **Cubic Ghost Exorcism (`cge_uncompute.py`).** Zero-float Stride-2 (and
   general Stride-B) carry-uncomputation primitives, small-width controlled
   modular adder builders, 80-digit `Decimal` DAG/buffer/factory cost
   reconciliation (`reconcile_exact_cost`, `analytic_cge_extension_80d`), and
   window-selective dual-chain schedule/factory DAG transformation
   (`transform_track2_cge`, `audit_track1_cge`) for `11_ecc_p256_cmodadd`.

### TRAPS IT CATCHES

- A fix-up gated on the wrong measurement bit or a dropped TOF input passes a
  computational-basis test but fails the statevector oracle (`sim.py`, written from
  the competition specification only) and the verifier's phase audit.
- Frame causality: a bit produced in cycle t is usable from t+1; `uncopy`/`unand`
  advance `free_at` so no conditional op reads a bit from its own cycle.
- Stack selection without the pass filter would pick an over-budget stack
  (`tests/test_select.py` plants one 1 % cheaper).
- Feeding a CCZ-consuming circuit from a TOF factory is refused by the builder and,
  if forced, by `verify.py` (`State type mismatch`).

### USE

Run from the repository root. Every command needs a competition checkout.

```bash
export PYTHONPATH=tools
COMP=/path/to/custom_msd_arithmetic_competition
# one reference witness with a given stack (bottom..top)
python3 -m ftqc_lppm.reference.build 02_lcu_select_256x64 T1_20T_4T_d2,T1_8T_1CCZ_d2 out/ --comp $COMP
# full stack enumeration (43 candidates), scored by the competition verifier; not a quick command
python3 -m ftqc_lppm.reference.enumerate_stacks 02_lcu_select_256x64 enum/02/ --comp $COMP
# list / build factorial candidates
python3 -m ftqc_lppm.reference.factorial list 13_gf2_inversion_24 track1 champ ref --comp $COMP
python3 -m ftqc_lppm.reference.cellrun KEY 13_gf2_inversion_24 track1 champ ref T1_8T_1CCZ_d2_cczout 0.001 --comp $COMP
```

`$COMP` is a checkout of the competition repository (the recorded scores use commit
`85910c9`). `data/menu/T1_8T_1CCZ_d2_cczout.json.gz` is the GF19 8T→CCZ schedule
with its final local H removed (CCZ output), accepted by `verify_factory.py`.

Benchmark 09 needs Boyar and Peralta's posted S-box circuit `AESDEPTH16SIZE125`
(https://www.cs.yale.edu/homes/peralta/CircuitStuff/CMT.html). The page states no license,
so BootLoops does not ship it: download it and set `LPPM_BP_AES` to its path; `b09_aes`
checks its sha256 on load, and the selftest skips the S-box test by name when it is absent.
The AlphaTensor factorizations in `data/` are CC BY 4.0 (see `THIRD_PARTY.md`).

### SELFTEST

`python3 tools/ftqc_lppm/reference/selftest.py` runs the unit tests against `sim.py`
(gadgets, adders, lookup, GF(2) logic, GF(2^n), integer and modular arithmetic,
each with a planted corruption that must fail), the stack-rule test and the
no-float check, plus:

- `test_dagpolicy.py`: batching invariants of the factory DAG builders;
- `test_keccak_kat.py`: SHA3-256/512 built from `keccak_round` against `hashlib`;
- `test_directed.py`: boundary cases (`unary_iterate`, the SLP parser, the
  norm-squared counters, frame algebra, cycle-1 scheduling floors);
- `test_minigolden.py`: one sha256 over all 1,973 schedules the unit tests emit
  (simulator stubbed), pinning scheduling details the functional tests cannot see;
- `test_golden.py`: the 15 benchmark compute witnesses, byte for byte (needs
  `LPPM_COMP`; benchmark 09 also needs `LPPM_BP_AES`).
- `test_cge_uncompute.py`: Stride-2 Cubic Ghost Exorcism (`cge_uncompute.py`)
  algebraic factorization/run/shift checks (P0), `n=4,6,8` controlled modular
  adder L-PPM circuits vs `sim.py` (P1, P2, P7), planted corruptions (P3, P4),
  80-digit exact cost reconciliation (P8), and (when `LPPM_COMP` is set)
  `11_ecc_p256_cmodadd/track2` Bot-45 transform + `track1` CGE audit.

Regenerate a golden digest only after an intended schedule change
(`LPPM_MINIGOLDEN_PRINT=1` prints the new one). Tests that need a competition checkout (benchmark data) run only
when `LPPM_COMP` points to one and are skipped by name otherwise.

### PROVENANCE

Campaign `ANALYSIS-msd-competition-benchmarks-2026-12-12` (research repository):
plan, citations, controls P0–P9, receipts, monograph.

## Modules

- `prog.py`: turns reversible logic into a cycle-by-cycle L-PPM circuit.
- `expr.py`: Boolean expressions over measurement results, used for conditional corrections.
- `sim.py`: separate simulator for small circuits, used by the tests.
- `arith.py`: adders, comparators and controlled adders.
- `intarith.py`: integer products and sums of squares.
- `modarith.py`: modular arithmetic and its lookup tables.
- `lookup.py`: table lookup and its measurement-based removal.
- `unary.py`: unary iteration over an index register.
- `gf2logic.py`: bit-level logic for Keccak, AES and quadratic systems.
- `gfmul.py`: multiplication, inversion and matrix products over binary fields.
- `cge_uncompute.py`: carry removal for controlled modular addition, and a schedule transform that uses it.
- `dag.py`: feeds a circuit's magic states from a stack of factories.
- `build.py`: command that builds one benchmark solution.
- `enumerate_stacks.py`: command that tries every factory stack from a fixed menu.
- `factorial.py`: command that crosses circuits with factory stacks.
- `cellrun.py`: command that builds and scores one such combination.
- `benchmarks/b01_qrom.py`: lookup of 4096 entries of 32 bits, select-swap version.
- `benchmarks/b01_qrom_unary.py`: the same lookup by unary iteration.
- `benchmarks/b02_select.py`: selection among 256 operators on 64 qubits.
- `benchmarks/b03_walk.py`: quantum-walk step for chemistry with 1024 terms.
- `benchmarks/b04_thc.py`: angle lookup and controlled additions for a tensor-factorized chemistry step.
- `benchmarks/b05_normsq.py`: squared norm of three 16-bit integers.
- `benchmarks/b06_sort.py`: sorting network on eight 8-bit values.
- `benchmarks/b07_mq.py`: evaluation of a system of quadratic equations over bits.
- `benchmarks/b08_keccak.py`: one round of Keccak on 1600 bits.
- `benchmarks/b09_aes.py`: sixteen AES S-boxes (needs a separately downloaded circuit file).
- `benchmarks/b10_kyber.py`: dot product of length 8 modulo 3329.
- `benchmarks/b11_cmodadd.py`: controlled addition modulo the P-256 prime.
- `benchmarks/b12_winmodmul.py`: windowed table addition modulo the P-256 prime.
- `benchmarks/b13_gfinv.py`: inversion in the binary field with 2^24 elements.
- `benchmarks/b14_mul.py`: product of two 32-bit integers.
- `benchmarks/b15_matmul.py`: product of two 12 by 12 bit matrices.
- `selftest.py`: runs every test of the package.
