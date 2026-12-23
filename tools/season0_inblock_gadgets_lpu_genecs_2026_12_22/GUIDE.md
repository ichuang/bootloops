# `season0_inblock_gadgets_lpu_genecs_2026_12_22`

In-block Pauli measurement gadgets for bivariate bicycle (BB) codes: GeneCS expansion-guided
synthesis, operator-coverage tables under shift automorphisms, and the zero-float gadget-to-DEM
pipeline paired with `ftqc_extractors` LPU builders (`lpu.py`, `lpu_cycle.py`, `lpu_probes.py`).

## Modules

- `genecs.py`: self-contained GeneCS synthesizer (Zhou, Javadi-Abhari, Li, `arXiv:2605.21746`,
  Apache-2.0 reference design) with `--stop-check layer` / `edge`, thickening, and cellulation.
- `test_genecs.py`: 24 unit and planted-check tests (including Steane/BB invariants and negative
  controls).
- `coverage.py`: 36-element BB shift-automorphism quotient group (`A_2 = A_1^T`), BFS word lengths,
  single-shot LPU+shift orbits (`540` ops), Yoder Table 2 pricing, and `A = |E| + |V| + |C|` rows.
- `pipeline.py`: gadget export helpers, sparse DEM checks, and `.lp` emission helpers.
- `selftest.py`: `P0`, `P2`, `P3`, `P4`, `P6`, `P7`, `P8/C6`, and `W4` checks.

## Verification

```bash
PYTHONPATH=tools python3 -m unittest season0_inblock_gadgets_lpu_genecs_2026_12_22.selftest -v
PYTHONPATH=tools:tools/season0_inblock_gadgets_lpu_genecs_2026_12_22 pytest -v tools/season0_inblock_gadgets_lpu_genecs_2026_12_22/test_genecs.py
PYTHONPATH=tools pytest -v tools/ftqc_extractors/test_lpu.py
```

## Related files

- `tools/ftqc_extractors/lpu.py`, `lpu_cycle.py`, `lpu_probes.py`, `test_lpu.py`: IBM LPU
  builders for gross `[[144,12,12]]` (90q) and two-gross `[[288,12,18]]` (158q), full and half-LPU
  modes, 9-tick embedded schedules, Stim export, and Yoder Eq. (84) `.lp` export.
