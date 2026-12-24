# ftqc_distance guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc_distance` brackets the circuit distance of a detector error model: the smallest number of fault
mechanisms that fire no detector and flip an observable. It is meant for models too large for exhaustive
search in Python.

- It exports a Stim circuit or a competition card to an integer-only detector error model.
- It searches for low-weight undetected logical faults. Each one found is an upper bound.
- It asks external exact programs whether any undetected logical fault of weight at most W exists. A completed
  "no" gives a lower bound of W + 1.
- It splits one such question into shards, merges the results, and puts everything into one receipt.

The search programs are separate installations. Without them the package can still replay a witness, run one
built-in heuristic search (`isd`), and assemble and check receipts.

## When to use it

Use it for a whole memory or gadget circuit with thousands of detectors, where you want an interval for its
circuit distance and have at least one external engine.

Use another package for these cases:

- A small gadget, output errors, or strict fault tolerance: `ftqc_faults audit`. It needs no external solver.
  Its optional legs `T` and `Q` call this package.
- The distance of a code without a circuit: `ftqc_codes` for CSS codes, `ftqc_non_css` for the rest.
- Faults that a given decoder corrects, or a logical error rate: `ftqc_decoders`.

## What the output means

The unit is the number of fault mechanisms, which are the columns of the detector error model. It is not a
number of qubits.

`certify` writes an `interval` with these fields:

- `lower_two_engine`: the lower bound that two different engines agree on, or `null`.
- `lower_single_engine`: the lower bound from one engine. It is 1 when nothing was excluded.
- `lower_status`: `two_engine_certified`, `single_engine` or `unbounded`.
- `upper_witness`: the weight of the lightest replayed witness, or `null`.
- `exact`: true only when the two-engine lower bound equals the witness weight.

Each `lower` run records a `decision`: `excluded`, `found_witness`, `timeout`, `incomplete` or `error`. Only
a completed `excluded` raises the bound. A missing engine gives `error` or `incomplete`, names the missing
program, and **exits 0**. Read the record, not the exit code.

Refusals from `certify`, `verify` and `merge` print `REFUSED:` and exit 1. Examples: a missing shard, a hash
that does not match, engines that contradict each other, a floating-point number in a receipt.

## Before you believe it

This hand-written model has four mechanisms in a chain. Only all four together are undetected and flip the
observable, so its distance is 4:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
python3 -c "
import json, sys
json.dump({'n_det': 3, 'n_obs': 1, 'columns': [[[0], 0], [[0, 1], 0], [[1, 2], 0], [[2], 1]],
           'circuit_sha256': '0' * 64, 'dem_sha256': '0' * 64}, open(sys.argv[1], 'w'))" "$out/toy.json"
python3 -m ftqc_distance upper --input "$out/toy.json" --engine isd -o "$out/upper.json"
python3 -m ftqc_distance replay --input "$out/toy.json" --witness "$out/upper.json" -o "$out/replay.json"
python3 -m ftqc_distance lower --input "$out/toy.json" --engine sat_lrat --cutoff 3 -o "$out/lower.json"
```

`upper.json` must report weight 4, and `replay` must exit 0. With CaDiCaL installed, the last command should
exclude weight 3. Without it, the record says `incomplete`.

Then run the self-test. It uses no external engine, so it tests the bookkeeping and not the engines:

```sh
python3 -m unittest ftqc_distance.selftest
```

Know what the receipt check covers:

- `verify` checks the receipt's own hash and rebuilds the interval from the stored records. It does not run an
  engine and does not replay a witness. An exclusion is as good as the engine that reported it.
- Only `sat_lrat` produces a proof that is checked again, by the LRAT checker of `ftqc_codes`. The answers of
  `tropidist`, `qedist`, `highs` and `gurobi` are taken as given. `highs` and `gurobi` compute in floating
  point.
- Ask for two engines: `python3 -m ftqc_distance verify RECEIPT --require-two-engine` refuses a receipt whose
  lower bound rests on one.
- `certify` accepts a witness only if Stim has also checked it. That needs the `stim` package and an export made
  with `--include-stim-text`.

## Usage

KIND: certified circuit-distance toolchain wrapping external exact and heuristic engines behind a referee-DEM-native interface with strict zero-float receipts (`ftqc_distance-cert-1`), independent CSS lifting checks, dual-lineage witness replay, and idempotent cluster sharding.
Battery class: selftest (unit + planted-truth controls P2, P3, P4, P6, P7, P8 run with Python stdlib alone; external engines `tropidist`, `qedist_exact`, `stim`, `ldpc`, `highspy`, `gurobipy`, and `sqetch` are optional and are named in the result record when absent).

### PURPOSE

Compute proved lower bounds and replayable witnesses for the circuit fault distance of competition-scale Stim circuits (up to ~10^4–10^5 detectors and ~10^6 fault mechanisms, including hyperedge faults of degree >= 3) without trusting any single solver or an unverified sector split. A lower bound from one engine is labelled `single_engine`; the word certified is kept for two engines that agree.

### SUBCOMMANDS

Invoke from BootLoops root with `export PYTHONPATH="$PWD/tools"`:

- `export`: compile a competition card context (using the referee's exact `parse_card_circuit` + `build_noisy_and_noiseless_ops` + sparse backward sweep and exact `n_det > 512` vs `<= 512` column ordering) or a standalone `.stim` file to an integer-only sparse DEM with merged-mechanism provenance, optional Stim DEM symptom-set cross-check, and CSS sector split with independent lifting check.
- `upper`: heuristic witness search (`stim`, `bposd`, `isd`, `sqetch`). Every candidate witness is replayed before acceptance.
- `lower`: exact threshold decision ("no logical of weight <= W") for `tropidist`, `qedist`, `sat_lrat` (via `ftqc_codes` CaDiCaL + LRAT), `highs`, and host-gated `gurobi`. An interrupted or timed-out threshold never raises the lower bound (P7).
- `shard` / `lower-shard` / `merge`: split a `qedist` threshold decision across `K` disjoint, load-balanced triangular root intervals (`b_i = round(n_cols * (1 - sqrt(1 - i/K)))`), emit idempotent `remote-cluster` task lines with node-local `TMPDIR` and atomic writes, and strictly refuse any missing, incomplete, or hash-mismatched shard on `merge` (P3).
- `replay`: dual-lineage witness verification (referee exact integer XOR + distinct physical locations, plus a parity check against Stim's own detector error model when the export contains `stim_text`; noiseless forward Pauli propagation is available from Python as `replay.replay_stim_paulis`) and competition `{"dem_indices": [...], "weight": w}` challenge emission.
- `certify` / `verify`: strict zero-float (`parse_float` rejection, P6) receipt assembly and verification (`ftqc_distance-cert-1`), enforcing cross-engine agreement (P8) and distinguishing `two_engine_certified` from `single_engine` lower bounds.

### HOST GATES

- **Gurobi (`gurobi` engine):** refused unless the machine is on the allow-list in `lower.py`, which names the hosts with a license (cap <= 2 concurrent sessions). A refused run writes `decision: "error"`. Always sets `Threads` from `$SLURM_CPUS_PER_TASK`.
- **sQetch (`sqetch` engine):** requires PyTorch CUDA >= `sm_75` (RTX 4090 / A100 / H100 / H200); Pascal `sm_61` is unsupported by PyTorch 2.16+cu132.

### EXTERNAL ENGINE PINS (VALIDATED 2026-12-21)

- `tropidist`: `6dfdc653ae4e69e1b53489aa2182d63403acf255` (post-Oct-30 fixes; compiled with `-O3 -march=x86-64-v3 -fopenmp`, or `CDIST_CC=gcc` on Cannon).
- `QEDist`: `dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0` (v1.0.0; `cssdist/native_circuit/exact.cpp` compiled with `g++ -O3 -march=x86-64-v3 -std=c++17`).
- `yarn`/`sqetch`: `1b58edd24e19b6b5da6814fd3a74ebb376b6e90f` (v0.1.0; PyTorch 2.16.0+cu132).

### FTQC_FAULTS INTEGRATION

`python3 -m ftqc_faults audit analyze SPEC --legs A,B,S,T,Q` adds optional leg `T` (`tropidist`) and leg `Q` (`qedist`). Both skip with a named entry when `ftqc_distance` or the external binary is unavailable.

Engine locations: `CD1_TROPIDIST_DIR` or `--tropidist-dir` for `tropidist`; `CD1_QEDIST_BIN`, `CD1_QEDIST_CACHE` and the Python package `cssdist` for `qedist`; `PATH` or `FTQC_CODES_CADICAL` for CaDiCaL. `export --stim` needs the `stim` package and stops with an import error without it.

### GATES

Run `python3 -m unittest ftqc_distance.selftest -v` (9 unit and planted-truth tests: P2, P3, P4, P6, P7, P8, triangular partition, tamper refusal).

### License

MIT License. Copyright (c) 2026 MIT. Documentation is licensed CC BY 4.0.

## Modules

Test modules and `__init__.py` files are not listed.

- `__main__.py`: command line: `export`, `upper`, `lower`, `lower-shard`, `shard`, `merge`, `replay`, `certify`, `verify`
- `dem_export.py`: exports a card or a Stim circuit to an integer detector error model
- `lower.py`: runs the exact engines on "no logical fault of weight at most W"
- `receipts.py`: strict JSON, receipt assembly, receipt verification and engine agreement
- `replay.py`: replays a witness by integer XOR and, when Stim is present, against Stim
- `sectors.py`: splits a model into X and Z sectors and checks that the split is valid
- `selftest.py`: unit tests and planted controls
- `shard.py`: shard plans, task lines and the strict merge
- `upper.py`: heuristic witness searches
