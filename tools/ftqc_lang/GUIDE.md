# `ftqc_lang` — FTQL (`.ftq`) Competition Entry Language & `composed-zones`

Hermetic, zero-float, pure-stdlib Pythonic competition DSL (`ftql-1`) lowering to
canonical Core IR (`ftqc_cert_ir-1`) and `ftqc_compose` (`algorithm-cert` + orthogonal
`composed-zones-1` hybrid engine).

## Key Guarantees

- **Zero IEEE-754 floats & zero `ast.Div` (`/`):** Exact integers and `rat(p, q)` rationals only.
- **AST-sandboxed determinism (`C105`–`C108`):** No imports, no I/O, no dunders, no `while`, no recursion, strict step/depth/allocation caps.
- **Typed clock units (`C109`):** `ticks(n)` vs `rounds(r, kappa=6)` refuse implicit mixing (`MIXED-CLOCK-UNIT`); surface factories under `physical_ticks` enforce `unit_ticks >= 6 * unit_rounds` (`MIXED-CLOCK-FACTORY-UNIT`).
- **Verified timers & spacetime scheduler (`C110`–`C112`):** Synthesizes/verifies pairwise disjoint 2D macro-boxes, 100% spectator `live_intervals` idles, QASM3 DAG `D_v2(tau_op, Delta_lat, k_pipe)`, anchored `[t_meas, t_fix]` reaction-latency timers, causal & pooled factories, and `2D-Grid` floorplans.
- **Orthogonal `composed-zones` (`C113`):** Composes certified `zones` (`cluster_cert`, `aft_lop_cw`, `surface_peierls`, `percolation_cert`, `symplectic_cluster_cert`, `concat_2d_grid`), `factories` (`aft_factory`, `surface_factory`, `qldpc_factory`), and mandatory costed `bridges` (`placement_b_knill`, `lattice_surgery_bus`, `teleport_ancilla`, `lg1_fetch_alu`).

## CLI

```sh
PYTHONPATH=tools python3 -m ftqc_lang selftest
PYTHONPATH=tools python3 -m ftqc_lang check entry.ftq
PYTHONPATH=tools python3 -m ftqc_lang compile entry.ftq --ir-out ir.json -o spec.json
PYTHONPATH=tools python3 -m ftqc_lang lift spec.json -o entry.ftq
PYTHONPATH=tools python3 -m ftqc_lang verify entry.ftq --ir ir.json --spec spec.json --registry registry/registry_manifest.json
```

## License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).
