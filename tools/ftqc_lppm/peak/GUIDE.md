# `ftqc_lppm.peak` — Peak-Qubit × Duration (`V_box`) Optimizer for L-PPM FTQC Schedules

`tools/ftqc_lppm/peak` optimizes L-PPM arithmetic competition submissions (`lppm-dag-v1` + `lppm-compute-v1`) and standalone MSD factories (`lppm-factory-v1`) for minimum bounding-box volume

$$V_{\text{box}} = \left(Q_{\text{comp,peak}} + Q_{\text{buf,peak}} + \sum_{F : \mathbb{E}[A(F)] > 0} K_F W_{\text{peak}}(F)\right) T_{\text{comp}},$$

with 100% Python stdlib, zero IEEE-754 float literals, and zero `ast.Div` (`/`).

## Acceptance Gates & Hazards

- **P0**: Verified zero floats and zero `ast.Div` (`ast_zero_float_div_audit`).
- **P1–P3, P5–P6**: Self-contained planted recoveries, loud corruption checks, and exact `Q(omega_8)` Kraus/statevector equivalence oracle.
- **P4 (data-gated)**: Exact 80-digit parity check against untouched `custom_msd_arithmetic_competition/verify.py` when `COMP_ROOT` or `../comp` exists (clean `SKIP P4` in cold clones).
- **Verified Invariants Enforced by Design:**
  - `proven_bundles.py` SHA-256 locks (`L1_8T_CCZ`, `L2_F8_24CCZ_4CCZ`) and `symbol_macwilliams` last-cycle allocation ban (`G3`).
  - Whole-state bundled `MAGIC_IN` JIT delays (`functional_audit` per-cycle `stag` safety).
  - Bipartite `X`-PPM `|0>`-accumulator re-factorization with conflict-free `max_t d_y(t)` allocation (`G5`), GF(2) kickback closure across hybridized AST clauses, and chunked `LOCAL_CLIF X` (`<= 8` vars/op).
  - Guarded factory ID consolidation requiring uniform `p_acc` and descendant anti-dilution preservation (`G6`), plus `t_done` min-max + coordinate-pull retiming (`G7`).

## Quick Usage

```bash
COMP_ROOT=/path/to/comp python3 -B tools/ftqc_lppm/peak/selftest.py
python3 -m ftqc_lppm.peak opt-submission --dag dag.json.gz --compute compute.json.gz --out-dag opt_dag.json.gz --out-compute opt_comp.json.gz
```

## Five-Frontiers `V_total` Extensions (`2026-12-15`)

- `factory_peak_opt.py`: `optimize_factory_vrun` (and `objective='v_min'` in `optimize_factory_peak` / `optimize_factory_commuting_pool` / `mode='v_min'` in `optimize_factory_commuting_ppm`) minimizes `(V_run, T_run, W_peak, FacSpk_unit)` under `symbol_macwilliams` `G3` last-cycle guards; exposed via `opt-factory --mode v_min`.
- `buffer_peak_opt.py`: `joint_optimize_vtotal` (with `objective='v_total'` in `_fast_buf_key`, `retime_dag_buffers`, `rewire_dag_chronological`, and `joint_optimize_buffer_and_jit`) minimizes total competition volume `V_total = V_compute + V_buffer + V_factories` with monotone safety checks; exposed via `opt-submission --objective v_total`.
