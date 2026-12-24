# ftqc_lppm.peak

## What it does

`ftqc_lppm.peak` takes a finished L-PPM factory or submission and rewrites its schedule to use less space-time.
It lowers either the bounding-box volume `V_box` (peak qubits times duration) or the total volume `V_total`
(compute plus buffers plus factories). It also breaks `V_box` into its parts so that you can see what sets the peak.

It moves and repacks operations. It does not look for new codes or new circuits.

## When to use it

Use it last, when the circuit and the factories are fixed and only the timing and allocation can still change.

Use a neighbour instead in these cases:

- You need a factory schedule in the first place: `ftqc_lppm.factories` or `ftqc_lppm.msd`.
- You need a circuit for the arithmetic: `ftqc_lppm.reference`.
- You want to change how many factories of each type are used: `mixed_fleet_opt.py` in `ftqc_lppm.factories`.
- You want physical volume on priced code blocks: `timeline_relifter.py` in `ftqc_cards.priced`.

## What the output means

- `V_box`, `V_total`, `V_compute`, `V_buffer` and `V_factories` are in logical qubit-cycles.
- `audit` writes `<dag>.box_audit.json` beside the DAG, with `V_box`, `V_total_80d` and the parts of the peak.
  `decomposition_residual_num` must be 0: the parts then add up exactly to the total.
- `opt-factory` and `opt-submission` write new files and leave the inputs alone.
- `audit` needs a checkout of the L-PPM competition, given by `--comp-root` or `COMP_ROOT`, or placed beside this
  repository. Without one it stops with an error.
- `audit` measures cost only. A submission can have a clean audit and still miss its error target.

## Before you believe it

The battery takes a few seconds. It recovers planted savings, catches planted corruptions and checks that rewritten
circuits act identically by exact simulation:

```sh
python3 -B tools/ftqc_lppm/peak/selftest.py
```

With a competition checkout it takes about 30 seconds and also compares two submissions with the unmodified
`verify.py` to 80 digits. It must print a line starting `P4 PASS`:

```sh
COMP_ROOT=/path/to/custom_msd_arithmetic_competition python3 -B tools/ftqc_lppm/peak/selftest.py
```

Run the competition's `verify.py` on every rewritten submission before using it.

## Usage

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

`ftqc_lppm.peak` optimizes L-PPM arithmetic competition submissions (`lppm-dag-v1` + `lppm-compute-v1`) and standalone MSD factories (`lppm-factory-v1`) for minimum bounding-box volume

$$V_{\text{box}} = \left(Q_{\text{comp,peak}} + Q_{\text{buf,peak}} + \sum_{F : \mathbb{E}[A(F)] > 0} K_F W_{\text{peak}}(F)\right) T_{\text{comp}},$$

with 100% Python stdlib, zero IEEE-754 float literals, and zero `ast.Div` (`/`).

### Acceptance Gates & Hazards

- **P0**: Verified zero floats and zero `ast.Div` (`ast_zero_float_div_audit`).
- **P1–P3, P5–P6**: Self-contained planted recoveries, loud corruption checks, and exact `Q(omega_8)` Kraus/statevector equivalence oracle.
- **P4 (data-gated)**: Exact 80-digit parity check against untouched `custom_msd_arithmetic_competition/verify.py` when `COMP_ROOT` is set, or `comp` or `custom_msd_arithmetic_competition` exists beside this repository (clean `SKIP P4` in cold clones).
- **Verified Invariants Enforced by Design:**
  - Factories that are never changed: `L1_8T_CCZ` and `L2_F8_24CCZ_4CCZ` always, plus every id in the competition's `proven_bundles.py` when a checkout is found. Also `symbol_macwilliams` last-cycle allocation ban (`G3`).
  - Whole-state bundled `MAGIC_IN` JIT delays (`functional_audit` per-cycle `stag` safety).
  - Bipartite `X`-PPM `|0>`-accumulator re-factorization with conflict-free `max_t d_y(t)` allocation (`G5`), GF(2) kickback closure across hybridized AST clauses, and chunked `LOCAL_CLIF X` (`<= 8` vars/op).
  - Guarded factory ID consolidation requiring uniform `p_acc` and descendant anti-dilution preservation (`G6`), plus `t_done` min-max + coordinate-pull retiming (`G7`).

### Quick Usage

Run from the repository root. The file names stand for your own submission.

```bash
COMP_ROOT=/path/to/comp python3 -B tools/ftqc_lppm/peak/selftest.py
export PYTHONPATH=tools
python3 -m ftqc_lppm.peak audit --dag dag.json.gz --compute compute.json.gz --comp-root /path/to/comp
python3 -m ftqc_lppm.peak opt-factory --factory factory.json.gz --out opt_factory.json
python3 -m ftqc_lppm.peak opt-submission --dag dag.json.gz --compute compute.json.gz --out-dag opt_dag.json.gz --out-compute opt_comp.json.gz
```

### Total-volume (`V_total`) extensions

- `factory_peak_opt.py`: `optimize_factory_vrun` (and `objective='v_min'` in `optimize_factory_peak` / `optimize_factory_commuting_pool` / `mode='v_min'` in `optimize_factory_commuting_ppm`) minimizes `(V_run, T_run, W_peak, FacSpk_unit)` under `symbol_macwilliams` `G3` last-cycle guards; exposed via `opt-factory --mode v_min`.
- `buffer_peak_opt.py`: `joint_optimize_vtotal` (with `objective='v_total'` in `_fast_buf_key`, `retime_dag_buffers`, `rewire_dag_chronological`, and `joint_optimize_buffer_and_jit`) minimizes total competition volume `V_total = V_compute + V_buffer + V_factories` with monotone safety checks; exposed via `opt-submission --objective v_total`.

## Modules

- `__main__.py`: entry point for `python3 -m ftqc_lppm.peak`.
- `cli.py`: the `audit`, `opt-factory` and `opt-submission` commands.
- `box_audit.py`: exact breakdown of the box volume, and the link to the competition's verifier.
- `factory_peak_opt.py`: trims and repacks one factory schedule.
- `buffer_peak_opt.py`: retimes factory batches to shorten how long states wait in buffers.
- `compute_peak_opt.py`: delays allocations, shares accumulators and staggers independent parts of the circuit.
- `dag_consolidate.py`: merges identical factories when acceptance and error allow it.
- `selftest.py`: the acceptance battery.
