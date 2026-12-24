# ftqc_aft

## What it does

`ftqc_aft` bounds the logical error of surface-code circuits in which transversal gates run with few
syndrome rounds between them and the blocks are decoded together. This is usually called algorithmic
fault tolerance with correlated decoding.

It has three jobs:

- `circuit`: bound the logical error of a small transversal Clifford circuit on rotated surface-code blocks.
- `factory`: bound the output error, acceptance and size of a transversal magic-state factory
  (15-to-1, 8-to-CCZ and two-stage versions), including factories on high-rate codes when the caller
  supplies the measured inputs.
- `compose`: price a whole program with the correlated-decoding engine.

All arithmetic is on exact rationals. Nothing is sampled.

## When to use it

Use it when the hardware has all-to-all connectivity and the program relies on transversal gates with
fewer than `d` syndrome rounds per gate. `compose` refuses other connectivity.

Use a neighbour instead in these cases:

- Lattice surgery, or a planar grid: `ftqc_compose`, study kind `windowed-cluster`.
- A complete algorithm with a schedule and a target error: `ftqc_compose`, study kind `algorithm-cert`.
  It calls this package when the spec names the engine `aft-correlated-cert` or `aft-correlated-cert-2`.
- Only a matching or cluster bound for a given decoding problem: `ftqc_decoders`.
- The distillation code itself, without physical cost: `ftqc_magic`.

## What the output means

Each command writes a JSON receipt with `schema`, `input_sha256`, `bootloops` (which code produced it)
and `result`. Probabilities are exact fractions written as strings. Fields ending in `_upper` are rounded up.

| Command | Main fields of `result` |
|---|---|
| `circuit` | `ler_hi_exact` (upper bound on logical error for the whole circuit), `d_circ` (circuit distance), `max_wdet`, `window_ticks` (ticks), `physical_qubits_per_block`, `subthreshold`, `rho_ub_exact` |
| `factory` | `output_error_exact`, `accept_prob_lower_exact`, `unit_qubits` (physical qubits), `unit_ticks` (ticks) |

`status` is `proved` for every receipt that is written. That means the bound is valid, not that it is
useful. Above threshold the bound is `1/1` with `subthreshold: false` and the status is still `proved`.
Read the number.

A refusal writes no receipt. It prints `ftqc_aft: CODE: reason` on stderr and exits 2. For example, an even
distance gives `AFT-DISTANCE-COLLAPSE`.

## Before you believe it

Run the selftest from the repository root. It takes a few seconds:

```sh
PYTHONPATH=tools python3 tools/ftqc_aft/selftest.py
```

It checks that zero noise gives exactly zero error, that the bound is at least the exact logical error found
by enumerating three small circuits, and that planted defects are refused.

Then make one receipt and have `ftqc verify` recompute it:

```sh
export PYTHONPATH=tools
out=$(mktemp -d)
cat > "$out/spec.json" <<'JSON'
{"distance": 3, "blocks": 2, "prep_bases": ["X", "Z"],
 "ops": [["SE", 1], ["H", 0], ["CX", 0, 1], ["SE", 1]],
 "meas_bases": ["Z", "Z"], "terminal_obs": [[1, "Z"]],
 "physical_p": "1/10000", "noise_model": "IID-Dep"}
JSON
python3 -m ftqc_aft circuit "$out/spec.json" -o "$out/receipt.json"
python3 -m ftqc verify "$out/receipt.json" --spec "$out/spec.json"
```

The last command must print `Verdict: EXACT`. It reruns this package's code, so it shows that the receipt
matches its input. It is not a second derivation. For placed windows, `placed_verify.py` is a separate checker
that imports only the standard library and the shared `placed_schema.py`. Its tests take under a minute:

```sh
PYTHONPATH=tools python3 -m unittest ftqc_compose.test_aft_controls ftqc_compose.test_aft_placed_controls
```

## Usage

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

Zero-float, exact-rational (`fractions.Fraction`) certification suite for Algorithmic Fault Tolerance (AFT) using correlated transversal LOP decoding, global/causal CW window partitions, Placement-B Knill barriers, `Rule P-B` qLDPC cluster bounds, and closed-box AFT magic-state factories.

### Core Theorems Implemented

1. **`AFT-1-v7` (`lop_projector.py`)**: Constructs the active spacetime block-epoch pullback multigraph $\mathcal{G}_{\text{pull}}^{\text{st}}(O)$, checks prep/meas compatibility, CSS separability, uniform coupled sector per active `CX`, canonical plaquette correspondence, and Zero Cycle Holonomy ($\Phi_\gamma^{\text{phys}} = \mathrm{id}_{\mathcal{P}}$), then extracts spanning-tree transported summed LOP sheets per `epoch_comps` into `matching_peierls` (`w_det <= 2`).
2. **`AFT-2-v2` (`circuits.py`, `lop_projector.py`)**: Enforces `r_se >= 1` interleaved SE rounds with frame-tracked `Zshape`/`Nshape` hooks (`row_is_lx=False`), refusing misaligned hook orders (`d_circ = max(ceil(d/2), d - r_se) < d`).
3. **`AFT-3-v6` (`correlated_cert.py`)**: Resolvent Sub-Harmonic CW Partition ($1 + T_{\text{glob}} u \le u$) with 60-bit upward-rounded 1-pass non-backtracking escape DP, split graphlike Placement-B Knill teleportation barriers (`max_wdet == 2` in both `Z` and `X`), and `Rule P-B` unsplit hypergraph routing through `ftqc_decoders.cluster_cert` (`AFT-MWD-CEILING-FORBIDDEN` refuses `hypergraph_peierls`).
4. **`AFT-4-v3` (`ftqc_uncompute/qasm_dag.py`)**: Commutation-relaxed OpenQASM 3.0 causal DAG supporting 15 gates (including `and` and `cswap`) and positive/negated conditional fixups.
5. **`AFT-5-v2` (`aft_factories.py`)**: Transversal magic-state factory certification with relative 48-bit `bayes_batch_contract`, Stage-1 exhaustion routed inside Stage-2's Bayesian denominator, and serial Stage-1 bank duration billing in physical ticks.

### Schemas & CLI

- Schemas: `ftqc_aft-circuit-1`, `ftqc_aft-factory-1`, `ftqc_aft-compose-1`, and composition engine `aft-correlated-cert` (`aft-correlated-cert-1`) inside `ftqc_algo_cert-4`. `placed_schema.py` also defines the name `ftqc_aft-placed-2`, but no receipt is written under it.
- CLI:
  - `PYTHONPATH=tools python3 tools/ftqc_aft/selftest.py`
  - `PYTHONPATH=tools python3 -m ftqc_aft circuit spec.json -o receipt.json`
  - `PYTHONPATH=tools python3 -m ftqc_aft factory spec.json -o receipt.json`
  - `PYTHONPATH=tools python3 -m ftqc_aft compose spec.json --registry manifest.json -o receipt.json`

### Placed-Window Certification (`aft-correlated-cert-2`)

- `placed_schema.py`: Explicit lowering templates (`ccz_teleport`, `jones_4t`, `t_teleport`, `cswap_gadget`) and `DIVISION-LABEL-MISMATCH` (`C130`).
- `placed_compiler.py`: 5-stage compiler (`Lower -> Pullback -> Barrier Cut -> Window Bind -> List Schedule`) + O(1) periodic dual-sector CW idle (`certify_surface_cw_periodic_bound`).
- `placed_verify.py`: Pure-stdlib independent verifier (`C123`–`C130`, zero imports from `placed_compiler` or `lowering_audit`).
- `baseline_all2all.py`: Same-hardware All-to-All `r_se = d` per-gate decoding baseline.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).

## Modules

- `__main__.py`: entry point for `python3 -m ftqc_aft`.
- `cli.py`: the `circuit`, `factory`, `compose` and `selftest` commands.
- `circuits.py`: builds rotated surface-code circuits with transversal gates and syndrome rounds.
- `lop_projector.py`: pulls each logical observable back through the circuit, builds its matching graph and bounds its error.
- `correlated_cert.py`: splits a long circuit into decoding windows and bounds the total, including teleportation barriers and high-rate blocks.
- `aft_factories.py`: error, acceptance and size of transversal magic-state factories.
- `aft_compose.py`: the program-level engine `aft-correlated-cert`.
- `placed_schema.py`: lowering templates and field checks for placed windows.
- `placed_compiler.py`: compiles a program into placed decoding windows (`aft-correlated-cert-2`).
- `placed_verify.py`: standard-library checker for placed windows, separate from the compiler.
- `baseline_all2all.py`: comparison baseline that spends `d` syndrome rounds on every gate.
- `selftest.py`: the acceptance battery.
