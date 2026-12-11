# ftqc_borrowed_id — GUIDE

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

KIND: package (Python standard library + sibling `ftqc_codes` / `ftqc_compose` / `ftqc_decoders` for SAT/LRAT and surface compilation; zero IEEE-754 float literals or `float()`/`complex()` conversions; optional `cadical` for live UNSAT+LRAT proofs). Exact arithmetic: `cyclotomic.py` (`Z[omega_{2^p}]`, `Fraction`, outward-rounded `Decimal`), `phase_poly.py` (`LevelLPhasePoly` over `Z_{2^l}` and exact ANF). Factories & proofs: `borrowed_id.py` (`BorrowedIdentityFactory`, 22-entry SGJ catalog, symmetric, two-group, malleable cuts, distance & active-qubit BnB recycling), `catalytic.py` (SGJ Fig. 5(d) `[[10,2,2]]`, `[[11,1,2]]`, compressed `[[8,4,2]]`), `sat_d3.py` (check-symmetry-broken `d >= 3` SAT + `ftqc_codes.lrat` checker), `surface_compile.py` (19 single/two-stage SGJ schemes & Prop. 6 malleable parent grids priced strictly via `matching_peierls`), `certify.py`, `cli.py`, `selftest.py`, `examples/`. Battery class: selftest.

## PURPOSE

Independent zero-float verification of level-uniform borrowed-identity, catalytic, and malleable magic-state distillation factories from Singh, Gidney & Jones (arXiv:2606.28518v2), and closed-box 2D rotated surface-code compilation under `ftqc_compose`.

- **Exact Algebraic ANF Check (Theorem BI-1):** Represents phase polynomials in `Z_{2^l}` units on `k + r` wires, verifying check-wire moment decoupling across subsets of size `1..l` and exact target matching up to diagonal Cliffords (`S^j`, `CZ`). Refuses trivial stabilizer outputs (`TRIVIAL-STABILIZER-OUTPUT`) and uncancelled check couplings (`UNBALANCED-CHECK-MOMENT`).
- **Catalytic & Compressed Channel Auditing (Theorem BI-2 / BI-3):** Computes exact acceptance and error polynomials on `[[10,2,2]]` (Joint `13p^2`, marginal `9p^2`, proving `9p` impossible at `d=2` via orthogonal weight-1 collisions on `+-`, `-+`, `--` under strict `(++)`), `[[11,1,2]]` (`A_2 = 4`), and compressed `[[8,4,2]] -> [[12,3,2]]` (`A_2 = 28`).
- **Malleable Parent Cuts (SGJ Prop. 6):** Evaluates shared symmetric parent phase polynomials across all `r = 1 .. N-1` check/output partitions on fixed `3 x C_tiles` surface grids (`(2,4,2)` and `(3,5,2)`).
- **Check-Symmetry-Broken `d >= 3` SAT + LRAT (Theorem BI-5):** Encodes multi-output `l = 3` synthesis with check-row `S_r` lexicographic symmetry breaking (keeping output order asymmetric) and certifies UNSAT bounds with `ftqc_codes.lrat.check`.
- **Closed-Box Surface Compilation:** Compiles 19 SGJ single-stage and two-stage factories (`SGJ_ALL_SURFACE_SCHEMES`) into exact `matching_peierls` memory/surgery/growth schedules without heuristic `0.1(100p)^((d+1)/2)` shortcuts, integrating into `ftqc_compose` (`algorithm-cert` and `concat-2d-grid`) and `ftqc verify` (`ftqc_borrowed_id-receipt-1`).

## USAGE

```sh
python3 tools/ftqc_borrowed_id/selftest.py
python3 -m ftqc_borrowed_id catalog
python3 -m ftqc_borrowed_id check tools/ftqc_borrowed_id/examples/sgj_10_2_2_catalytic.json -o out_rec.json
python3 -m ftqc verify out_rec.json --spec tools/ftqc_borrowed_id/examples/sgj_10_2_2_catalytic.json --mode exact
```

## License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).
