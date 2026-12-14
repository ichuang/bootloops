# ftqc_qldpc_msd — GUIDE

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

KIND: package (100% Python standard library; zero floating-point literals or
`ast.Div`; imports exact primitives from `ftqc_magic` without modifying any
`ftqc_magic/*.py` source file). Battery class: selftest.

## PURPOSE

`ftqc_qldpc_msd` searches, audits, and compiles qLDPC, abelian group-algebra,
binary-extension-field (`GF(2^s)`), quasi-cyclic/doubled triorthogonal, and
parity-projection (`CCZ -> TOF`) magic-state factories into zero-float
discrete-time L-PPM schedules compatible with `custom_msd_arithmetic_competition`
(`affine_proof.py` and `symbol_proof.py`) and audits high-rate cultivation /
single-shot qLDPC boundaries (`parent_capacity`, `SignedStabilizerFactory`).

## WHEN TO REACH FOR IT

- You want to search 3D abelian group-algebra cup-product CSS factories,
  quasi-cyclic/doubled high-rate triorthogonal codes (`d >= 3..6`), or
  binary / `GF(8)` `CCZ -> TOF` parity projections.
- You want to compile any CZ-free CSS `(G1, G0)` factory (including arbitrary
  check rank `r >= 14`) into a sparse-basis, early-retiring L-PPM schedule
  minimizing spacetime volume `V_run`.
- You want to audit whether a bicycle-chain, bivariate-bicycle, or Steane-like
  cultivation check matrix has nonzero Schur-square capacity and non-Clifford
  moments.
- Reach for `ftqc_magic` directly for exact single-factory `Z[omega_8]`
  collapse, `Caliper` escape bounds, or `ftqc_magic-receipt-1` receipts; reach
  for `ftqc_borrowed_id` for catalytic (`[[10,2,2]]`) or surface-compiled
  borrowed-identity factories.

## WHAT ITS OUTPUT MEANS

- `compile_sparse_css_lppm` returns `(factory_dict, {"V_run", "T_run", "W_peak", "z_layers"})`
  where `V_run` is exact inclusive qubit-cycles (`sum_q (t_free(q) - t_alloc(q) + 1)`)
  and `factory_dict["error_model"]["method"]` is automatically chosen as the
  tightest rigorous method (`macwilliams_exact` for `k+r <= 22`,
  `accepted_tail_upper_bound` for `r <= 24`, or `binomial_tail_upper_bound` for `r > 24`).
- `build_ccz_to_tof_stage` returns a `symbol_proof.py`-compliant Track 2 stage
  (`symbol_macwilliams`) or `None` if the phase identity or rank fails.
- All probabilities and bounds emitted by `evaluate_css_error_80d` and
  `evaluate_symbol_macwilliams_80d` are exact 80-digit `Decimal` strings (never
  IEEE-754 floats). Failure returns `None` or raises `ValueError`/`AssertionError`.

## WHAT TEST ITS ANSWER MUST PASS

Run from the BootLoops root with `export PYTHONPATH="$PWD/tools"`:

```bash
python3 tools/ftqc_qldpc_msd/selftest.py
```

The battery enforces `P0` (zero float literals and zero `/` AST nodes),
`P1` (landmark recovery including `r=16 > 14`), `P2` (loud failure on
planted weight-3 check leaks and corrupted `CCZ -> TOF` phase identities),
`P3`–`P4` (basis invariance and live parity against `verify_factory.py` when
present), and `P5` (Schur-square capacity and non-CSS Clifford-check bounds).
