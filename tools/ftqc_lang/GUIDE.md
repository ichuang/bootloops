# `ftqc_lang` — FTQL (`.ftq`) Competition Entry Language & `composed-zones`

Hermetic, zero-float, pure-stdlib Pythonic competition DSL (`ftql-2`) lowering to
canonical Core IR (`ftqc_cert_ir-1`) and `ftqc_compose` (`algorithm-cert` + orthogonal
`composed-zones-1` multi-zone hybrid composition engine, formally audited in
`Lean-FTQC/FTQC/Judge/ComposedZonesSoundness.lean`).

## Key Guarantees

- **Zero IEEE-754 floats & zero `ast.Div` (`/`):** Exact integers and `rat(p, q)` rationals only (`sys.get_int_max_str_digits() == 4300` preserved on import).
- **AST-sandboxed determinism (`S2`, `A4`, `C105`–`C108`, `C132`, `C139`, `C142`):** No imports, no I/O, no dunders, no `while`, no recursion, strict step/depth/allocation/power/big-int/string growth caps (`MAX_INT_BITS = 2^20`, `MAX_STR_LEN = 200_000`), and DAG-verified `include_ftq(..., sha256=...)` (`stdlib:{common,surface,hybrid}.ftq`).
- **Typed clock units, oracle queries & auto-fill (`S1`, `S3`–`S5`, `A1`–`A3`, `C109`–`C141`):** `ticks(n)` vs `rounds(r, kappa=6)` refuse implicit mixing (`MIXED-CLOCK-UNIT`); surface/BYO factories normalize `unit_rounds` vs physical `unit_ticks` (`unit_ticks >= 6 * unit_rounds`, `MIXED-CLOCK-FACTORY-UNIT`); `S1` enforces certificate-derived `window_ticks` floors (`WINDOW-DURATION-BELOW-CERT`); `S3` enforces per-cut Knill barrier attribution and CW/refresh memory containment; `S4` provides standalone manifest-verified `ftqc_judge` (`FTQC_Certificates/judge/`); `A1` exposes pure memoized queries (`problem_meta`, `derive_factory`, `derive_zone_window`, `cover_count`, `retry_cap_for_budget`, `knill_barrier_min_qubits`); `A2` makes judge-derivable fields optional/`"auto"`; `A3` emits itemized zero-float refusal budgets (`--explain-json`, including `retry_exhaustion_upper`).
- **Verified timers & spacetime scheduler (`C110`–`C112`):** Synthesizes/verifies pairwise disjoint 2D macro-boxes, 100% spectator `live_intervals` idles, QASM3 DAG `D_v2(tau_op, Delta_lat, k_pipe)`, anchored `[t_meas, t_fix]` reaction-latency timers, causal & pooled factories, and `2D-Grid` floorplans.
- **Open Physical Extensions (`E1`–`E4`, `C143`–`C146`):**
  - `E1` (`borrowed_id_factory`): arbitrary `(k, r, l, columns, coeffs)` certified via `certify_surface_borrowed_id_factory` (`d >= 2`, mandatory `ftqc_codes.lrat` proof if `d >= 3`, `batch_correlated=True` if `outputs_per_delivery > 1`).
  - `E2` (`receipt_ref` / `receipt_contracts`): live `ftqc.verify.verify_receipt` verification, 5-channel `noise_rates` dominance, connectivity & `d_eff >= target_d >= 3`, and L9 `model_scope == "static"` guard (`ftqc_judge.py`).
  - `E3` (`placed_factory` / `schedule_placed_factories`, `P-FTQL-4`): multi-stage placed-box factory netlists checking spacetime disjointness, stage/buffer distances, causal expansion intervals, summed delivery conservation, full patch-lifetime buffer coverage, Stage-2+ Bayes conditional error & fault-aware retry exhaustion (including pooled binomial tail).
  - `E4` (`Lean-FTQC`): machine-checked proofs of union soundness, window floor monotonicity, Knill epoch partition soundness, retry exhaustion, Stage-2 Bayes monotonicity, and `T1` exact arithmetic in `Lean 4.30`.

## CLI

```sh
PYTHONPATH=tools python3 -m ftqc_lang selftest
PYTHONPATH=tools python3 -m ftqc_lang check entry.ftq --explain-json
PYTHONPATH=tools python3 -m ftqc_lang compile entry.ftq --ir-out ir.json -o spec.json --explain-json
PYTHONPATH=tools python3 -m ftqc_lang lift spec.json -o entry.ftq
PYTHONPATH=tools python3 -m ftqc_lang verify entry.ftq --ir ir.json --spec spec.json --registry ../FTQC_Certificates/registry/registry_manifest.json
```

## License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).
