# ftqc_extractors.inblock: guide

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md). Parent package:
[`ftqc_extractors`](../GUIDE.md).

## What it does

`ftqc_extractors.inblock` builds and studies gadgets that measure a logical Pauli
inside one bivariate bicycle (BB) block. It does three things:

- `genecs.py` synthesizes an ancilla graph for a chosen logical operator with
  the GeneCS method, and checks that the merged code measures it.
- `coverage.py` lists which logical operators a logical processing unit (LPU)
  reaches when combined with the shift symmetries of the code.
- `pipeline.py` turns a gadget into circuit text for a competition card and
  exports its detector error model.

## When to use it

Use it to design a new in-block measurement on the [[144,12,12]] or [[288,12,18]]
code, or to count what one LPU plus shifts can reach. `genecs.py` also accepts
other CSS check matrices, for example the Steane code.

Use a neighbour instead in these cases:

| Case | Package |
|---|---|
| The LPU circuits, their cycles and probes | `ftqc_extractors` (`lpu.py`, `lpu_cycle.py`, `lpu_probes.py`) |
| A replayable receipt for the BB144 logical Z measurement | `ftqc_extractors` (`gross_z`, `gross_circuit`) |
| Bounds on the circuit distance of an exported model | `ftqc_distance` |
| Extractors, distance and decoding for the cyclic HGP codes | `ftqc_cards.hgp` |
| A signed surgery instrument with a low-order fault receipt | `ftqc_gadgets` |

## What the output means

`coverage` writes JSON with schema `ibg1-w4-coverage-1`. For each code it lists
the 36 distinct logical shift actions, the operators reached in one LPU use, and
the exact cost figures. Error rates are exact fractions. An overhead `A` counts
ancilla qubits as edges plus vertices plus cycle checks. `content_sha256` is a
digest of the content, not a signature. No command verifies this file: run
`coverage` again and compare.

`genecs.verify_denotation` returns a dictionary with `valid` and a list of
`errors`. `pipeline.py` raises `ValueError` on a malformed gadget. There is no
certified circuit distance here. That comes from `ftqc_distance`.

## Before you believe it

The self-test holds planted cases: a detector error model of distance three, a
corrupted model that must be refused, and the known shift group. It does not run
`genecs.py`; the tests of that module are under [Verification](#verification). It
needs no optional package; three of its eight tests are skipped without Stim. It writes scratch files under
`TMPDIR` or `./tmp`.

```sh
export PYTHONPATH="$PWD/tools"
python3 -m unittest ftqc_extractors.inblock.selftest -v
```

## Usage

In-block Pauli measurement gadgets for bivariate bicycle (BB) codes: GeneCS expansion-guided
synthesis, operator-coverage tables under shift automorphisms, and the zero-float gadget-to-DEM
pipeline paired with `ftqc_extractors` LPU builders (`lpu.py`, `lpu_cycle.py`, `lpu_probes.py`).

### Coverage table

```sh
export PYTHONPATH="$PWD/tools"
python3 -m ftqc_extractors.inblock.coverage --out /tmp/coverage.json
```

### Verification

The GeneCS tests need pytest and NumPy, and the LPU tests need pytest and Stim.

```sh
PYTHONPATH=tools python3 -m unittest ftqc_extractors.inblock.selftest -v
PYTHONPATH=tools:tools/ftqc_extractors/inblock python3 -m pytest -v tools/ftqc_extractors/inblock/test_genecs.py
PYTHONPATH=tools python3 -m pytest -v tools/ftqc_extractors/test_lpu.py
```

`test_genecs.py` has 9 test functions, 25 cases with their parameters, including Steane and BB
invariants and negative controls. The self-test covers `P0`, `P2`, `P3`, `P4`, `P6`, `P7`,
`P8/C6` and `W4`. Some GeneCS cases read stored operator files, whose paths come from `IBG1_G0_PATH`
and `IBG1_C5_PATH`, and are skipped when the files are absent.

### What each module holds

- `genecs.py`: self-contained GeneCS synthesizer (Zhou, Javadi-Abhari, Li, `arXiv:2605.21746`,
  Apache-2.0 reference design) with `stop_check="layer"` or `"edge"`, thickening,
  and cellulation. The search uses
  floating-point eigenvalues from NumPy internally; everything it exports is integer and checked.
- `coverage.py`: 36-element BB shift-automorphism quotient group (`A_2 = A_1^T`), BFS word lengths,
  single-shot LPU+shift orbits (`540` ops), Yoder Table 2 pricing, and `A = |E| + |V| + |C|` rows.
- `pipeline.py`: gadget validation, circuit text for the card contexts, sparse DEM checks and
  export. `verify_card_structure` needs a checkout of the competition repository.

### Related files

- `tools/ftqc_extractors/lpu.py`, `lpu_cycle.py`, `lpu_probes.py`, `test_lpu.py`: IBM LPU
  builders for gross `[[144,12,12]]` (90q) and two-gross `[[288,12,18]]` (158q), full and half-LPU
  modes, 9-tick embedded schedules, Stim export, and Yoder Eq. (84) `.lp` export.

## Modules

- `coverage.py`: operator coverage under shift symmetries, and cost figures. Also a command.
- `genecs.py`: synthesizes and checks in-block measurement graphs. Needs NumPy.
- `pipeline.py`: gadget validation, card circuit text and detector-model export.
- `selftest.py`: the self-test.
