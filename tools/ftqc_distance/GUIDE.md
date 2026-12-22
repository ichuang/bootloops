# ftqc_distance — GUIDE

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

KIND: certified circuit-distance toolchain wrapping external exact and heuristic engines behind a referee-DEM-native interface with strict zero-float receipts (`ftqc_distance-cert-1`), independent CSS lifting checks, dual-lineage witness replay, and idempotent cluster sharding.
Battery class: selftest (unit + planted-truth controls P2, P3, P4, P6, P7, P8 run with Python stdlib alone; external engines `tropidist`, `qedist_exact`, `stim`, `ldpc`, `highspy`, `gurobipy`, and `sqetch` are optional and skip cleanly with a named reason when absent).

## PURPOSE

Compute proved lower bounds and replayable witnesses for the circuit fault distance of competition-scale Stim circuits (up to ~10^4–10^5 detectors and ~10^6 fault mechanisms, including hyperedge faults of degree >= 3) without trusting any single solver, floating-point LP relaxation, or unverified sector split.

## SUBCOMMANDS

Invoke from BootLoops root with `export PYTHONPATH="$PWD/tools"`:

- `export`: compile a competition card context (using the referee's exact `parse_card_circuit` + `build_noisy_and_noiseless_ops` + sparse backward sweep and exact `n_det > 512` vs `<= 512` column ordering) or a standalone `.stim` file to an integer-only sparse DEM with merged-mechanism provenance, optional Stim DEM symptom-set cross-check, and CSS sector split with independent lifting check.
- `upper`: heuristic witness search (`stim`, `bposd`, `isd`, `sqetch`). Every candidate witness is replayed before acceptance.
- `lower`: exact threshold decision ("no logical of weight <= W") for `tropidist`, `qedist`, `sat_lrat` (via `ftqc_codes` CaDiCaL + LRAT), `highs`, and host-gated `gurobi`. An interrupted or timed-out threshold never raises the lower bound (P7).
- `shard` / `lower-shard` / `merge`: split a `qedist` threshold decision across `K` disjoint, load-balanced triangular root intervals (`b_i = round(n_cols * (1 - sqrt(1 - i/K)))`), emit idempotent `remote-cluster` task lines with node-local `TMPDIR` and atomic writes, and strictly refuse any missing, incomplete, or hash-mismatched shard on `merge` (P3).
- `replay`: dual-lineage witness verification (referee exact integer XOR + distinct physical locations, plus Stim noiseless forward Pauli propagation) and competition `{"dem_indices": [...], "weight": w}` challenge emission.
- `certify` / `verify`: strict zero-float (`parse_float` rejection, P6) receipt assembly and verification (`ftqc_distance-cert-1`), enforcing cross-engine agreement (P8) and distinguishing `two_engine_certified` from `single_engine` lower bounds.

## HOST GATES

- **Gurobi (`gurobi` engine):** strictly refused outside Cannon (`rc-fas`, `SLURM_CLUSTER_NAME == odyssey` / `holy*`) and `origami-vm` (user WLS license, cap <= 2 concurrent sessions). Always sets `Threads` from `$SLURM_CPUS_PER_TASK`.
- **sQetch (`sqetch` engine):** requires PyTorch CUDA >= `sm_75` (RTX 4090 / A100 / H100 / H200); Pascal `sm_61` is unsupported by PyTorch 2.16+cu132.

## EXTERNAL ENGINE PINS (VALIDATED 2026-12-21)

- `tropidist`: `6dfdc653ae4e69e1b53489aa2182d63403acf255` (post-Oct-30 fixes; compiled with `-O3 -march=x86-64-v3 -fopenmp`, or `CDIST_CC=gcc` on Cannon).
- `QEDist`: `dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0` (v1.0.0; `cssdist/native_circuit/exact.cpp` compiled with `g++ -O3 -march=x86-64-v3 -std=c++17`).
- `yarn`/`sqetch`: `1b58edd24e19b6b5da6814fd3a74ebb376b6e90f` (v0.1.0; PyTorch 2.16.0+cu132).

## FTQC_FAULTS INTEGRATION

`python3 -m ftqc_faults audit analyze SPEC --legs A,B,S,T,Q` adds optional leg `T` (`tropidist`) and leg `Q` (`qedist`). Both skip cleanly with a named entry when `ftqc_distance` or the external binary is unavailable.

## GATES

Run `python3 -m unittest ftqc_distance.selftest -v` (9 unit and planted-truth tests: P2, P3, P4, P6, P7, P8, triangular partition, tamper refusal).

## License

MIT License. Copyright (c) 2026 MIT. Documentation is licensed CC BY 4.0.
