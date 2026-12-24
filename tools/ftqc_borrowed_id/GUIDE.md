# ftqc_borrowed_id: guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc_borrowed_id` certifies the magic-state factories of Singh, Gidney and Jones
that use borrowed identities, catalysts or malleable cuts. It checks the output
phase exactly, computes the acceptance and error polynomials, finds how many
qubits the checks need, and compiles 19 named one-stage and two-stage schemes to
surface-code patches with proven error bounds. The catalog has 22 factories.

## When to use it

Use it for a factory from that family, or for a closed-box surface-code version
of one.

Use a neighbour instead in these cases:

| Case | Package |
|---|---|
| Other distillation factories, cultivation, pipelines | `ftqc_magic` |
| 15-to-1 T and 8-to-CCZ factories on surface patches | `ftqc_compose.surface_magic_factory` |
| L-PPM schedules for a factory | `ftqc_lppm.factories` |
| Factories on ultra-high-rate blocks | `ftqc_uhr_gadgets` |

## What the output means

`check` writes `ftqc_borrowed_id-receipt-1`. The spec `kind` is `borrowed_id`,
`malleable_parent`, `catalytic`, `surface_sgj` or `malleable_parent_surface`.

- Probabilities are exact fractions in the `_exact` fields and outward rounded
  decimals beside them. An error with `joint` in its name is for any error in the
  batch; `marginal` is for one output.
- `correlation_mode` is `BATCH_CORRELATED` when outputs of one accepted batch
  share errors. Do not multiply their marginals.
- Surface results give `unit_qubits` (physical qubits), `unit_rounds` and
  `unit_ticks`, for one delivery of `outputs_per_delivery` outputs.

The exit code is 0 for a certified spec and 2 for a refusal. A refusal is JSON on
stderr. Named codes include `TRIVIAL-STABILIZER-OUTPUT`,
`UNBALANCED-CHECK-MOMENT` and `SOURCE-SHA-MISMATCH`. A receipt is bound to the
package source, so reissue it after a code change. `python3 -m ftqc verify`
handles these receipts and needs `--spec`.

## Before you believe it

The known answer is the catalytic [[10,2,2]] factory: joint error 13p² and
marginal error 9p² to leading order. `--statevector` adds a second calculation
with a state vector, for up to 12 wires.

```sh
export PYTHONPATH="$PWD/tools"
spec=tools/ftqc_borrowed_id/examples/sgj_10_2_2_catalytic.json
python3 -m ftqc_borrowed_id check "$spec" --statevector -o /tmp/sgj.json
python3 -m ftqc_borrowed_id verify "$spec" /tmp/sgj.json
python3 -m ftqc verify /tmp/sgj.json --spec "$spec" --mode exact
python3 tools/ftqc_borrowed_id/selftest.py
```

The self-test takes about 4 seconds. A new UNSAT proof needs CaDiCaL; without it
that step is skipped.

## Usage

KIND: package (Python standard library + sibling `ftqc_codes` / `ftqc_compose` / `ftqc_decoders` for SAT/LRAT and surface compilation; zero IEEE-754 float literals or `float()`/`complex()` conversions; optional `cadical` for live UNSAT+LRAT proofs). Exact arithmetic: `cyclotomic.py` (`Z[omega_{2^p}]`, `Fraction`, outward-rounded `Decimal`), `phase_poly.py` (`LevelLPhasePoly` over `Z_{2^l}` and exact ANF). Factories & proofs: `borrowed_id.py` (`BorrowedIdentityFactory`, 22-entry SGJ catalog, symmetric, two-group, malleable cuts, distance & active-qubit BnB recycling), `catalytic.py` (SGJ Fig. 5(d) `[[10,2,2]]`, `[[11,1,2]]`, compressed `[[8,4,2]]`), `sat_d3.py` (check-symmetry-broken `d >= 3` SAT + `ftqc_codes.lrat` checker), `surface_compile.py` (19 single/two-stage SGJ schemes & Prop. 6 malleable parent grids priced strictly via `matching_peierls`), `certify.py`, `cli.py`, `selftest.py`, `examples/`. Battery class: selftest.

### PURPOSE

Independent zero-float verification of level-uniform borrowed-identity, catalytic, and malleable magic-state distillation factories from Singh, Gidney & Jones (arXiv:2606.28518v2), and closed-box 2D rotated surface-code compilation under `ftqc_compose`.

- **Exact Algebraic ANF Check (Theorem BI-1):** Represents phase polynomials in `Z_{2^l}` units on `k + r` wires, verifying check-wire moment decoupling across subsets of size `1..l` and exact target matching up to diagonal Cliffords (`S^j`, `CZ`). Refuses trivial stabilizer outputs (`TRIVIAL-STABILIZER-OUTPUT`) and uncancelled check couplings (`UNBALANCED-CHECK-MOMENT`).
- **Catalytic & Compressed Channel Auditing (Theorem BI-2 / BI-3):** Computes exact acceptance and error polynomials on `[[10,2,2]]` (Joint `13p^2`, marginal `9p^2`, proving `9p` impossible at `d=2` via orthogonal weight-1 collisions on `+-`, `-+`, `--` under strict `(++)`), `[[11,1,2]]` (`A_2 = 4`), and compressed `[[8,4,2]] -> [[12,3,2]]` (`A_2 = 28`).
- **Malleable Parent Cuts (SGJ Prop. 6):** Evaluates shared symmetric parent phase polynomials across all `r = 1 .. N-1` check/output partitions on fixed `3 x C_tiles` surface grids (`(2,4,2)` and `(3,5,2)`).
- **Check-Symmetry-Broken `d >= 3` SAT + LRAT (Theorem BI-5):** Encodes multi-output `l = 3` synthesis with check-row `S_r` lexicographic symmetry breaking (keeping output order asymmetric) and certifies UNSAT bounds with `ftqc_codes.lrat.check`.
- **Closed-Box Surface Compilation:** Compiles 19 SGJ single-stage and two-stage factories (`SGJ_ALL_SURFACE_SCHEMES`) into exact `matching_peierls` memory/surgery/growth schedules without heuristic `0.1(100p)^((d+1)/2)` shortcuts, integrating into `ftqc_compose` (`algorithm-cert` and `concat-2d-grid`) and `ftqc verify` (`ftqc_borrowed_id-receipt-1`).

### Commands

```sh
export PYTHONPATH="$PWD/tools"
python3 tools/ftqc_borrowed_id/selftest.py
python3 -m ftqc_borrowed_id catalog
python3 -m ftqc_borrowed_id check tools/ftqc_borrowed_id/examples/sgj_10_2_2_catalytic.json -o /tmp/out_rec.json
python3 -m ftqc verify /tmp/out_rec.json --spec tools/ftqc_borrowed_id/examples/sgj_10_2_2_catalytic.json --mode exact
```

The surface example, `examples/surface_sgj10_to_cube8_ccz.json`, takes about 80 seconds to check.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).

## Modules

- `__main__.py`: entry point for `python3 -m ftqc_borrowed_id`.
- `borrowed_id.py`: the borrowed-identity factory class, catalog, malleable cuts, distance and qubit recycling.
- `catalytic.py`: exact channel check of the catalytic [[10,2,2]] and [[11,1,2]] factories and the compressed [[8,4,2]].
- `certify.py`: builds and replays receipts.
- `cli.py`: command-line interface.
- `cyclotomic.py`: exact cyclotomic arithmetic and outward rounding.
- `phase_poly.py`: phase polynomials at any level of the Clifford hierarchy, and target matching up to diagonal Cliffords.
- `sat_d3.py`: SAT search with LRAT proofs for multi-output factories of distance at least 3. New proofs need CaDiCaL.
- `selftest.py`: the self-test.
- `surface_compile.py`: compiles factories to rotated surface-code patches and bounds their error.
