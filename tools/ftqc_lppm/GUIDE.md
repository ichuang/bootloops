# ftqc_lppm

## What it does

`ftqc_lppm` holds four tools for programs in the L-PPM model. In this model a program is a list of cycles of
Pauli product measurements on logical qubits, fed by magic-state factories. Cost is counted in logical qubit-cycles.

| Subpackage | Job |
|---|---|
| [`ftqc_lppm.factories`](factories/GUIDE.md) | turn a distillation code into a factory schedule, shorten it, search small codes |
| [`ftqc_lppm.msd`](msd/GUIDE.md) | design large factories from Reed-Muller, BCH and other algebraic codes |
| [`ftqc_lppm.peak`](peak/GUIDE.md) | reduce the peak qubits or volume of a finished schedule |
| [`ftqc_lppm.reference`](reference/GUIDE.md) | build published circuits and factory stacks for the fifteen benchmarks |

## When to use it

Choose by what you have and what you need:

- **You have a benchmark and need a circuit:** `reference`.
- **You have a small distillation code and need a schedule:** `factories`.
- **You need a large factory, or many target states from one code:** `msd`.
- **You have a complete factory or submission and want it smaller:** `peak`.

The usual order is `reference`, then `factories` or `msd`, then `peak`.

Use another package in these cases:

- Properties of a distillation code without a schedule: `ftqc_magic`.
- Physical qubits, ticks and error rates on real code blocks: `ftqc_cards`.
- Proof that a circuit computes the right function: `ftqc_uncompute`.
- An error bound for a whole physical algorithm: `ftqc_compose`.

## What the output means

All four use the same units. `V_run` is the volume of one factory run, and `V_box` and `V_total` are volumes of a whole
submission. All are in logical qubit-cycles. `T_run` and `T_comp` are in logical cycles, and `W_peak` is in logical qubits.

The files are the competition's own formats: `lppm-compute-v1` for a circuit, `lppm-factory-dag-v1` for the factories that
feed it, and a factory format known as `lppm-factory-v1`. They are inputs to a verifier, not receipts, and `python3 -m ftqc verify` does not handle them.
The verdict comes from `verify.py` and `verify_factory.py` in a checkout of the L-PPM competition, which reports
`passed` with a list of errors.

Refusals are Python exceptions, or `None` from a search that found nothing. Each subpackage guide says which.

## Before you believe it

Each subpackage has its own battery. These three need nothing outside this repository and take between a few seconds
and 40 seconds:

```sh
python3 -B tools/ftqc_lppm/peak/selftest.py
python3 -B tools/ftqc_lppm/factories/selftest.py
python3 -B tools/ftqc_lppm/msd/selftest.py
```

The battery of `reference` takes more than two minutes. This part of it takes seconds:

```sh
PYTHONPATH=tools python3 -B tools/ftqc_lppm/reference/tests/test_gadgets.py
```

The independent check is the competition's own verifier. With a checkout available, `factories` and `peak` compare
themselves with it:

```sh
COMP_ROOT=/path/to/custom_msd_arithmetic_competition python3 -B tools/ftqc_lppm/factories/selftest.py
COMP_ROOT=/path/to/custom_msd_arithmetic_competition python3 -B tools/ftqc_lppm/peak/selftest.py
```

## Usage

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

Run commands from the repository root with `export PYTHONPATH=tools`.

The subpackages used to be separate packages. The old names still work as forwarding names:

| Old name | New name |
|---|---|
| `ftqc_lppm_factories` | `ftqc_lppm.factories` |
| `ftqc_lppm_peak` | `ftqc_lppm.peak` |
| `ftqc_qldpc_msd` | `ftqc_lppm.msd` |
| `lppm_reference` | `ftqc_lppm.reference` |

The four differ in how they find a competition checkout. `factories` and `peak` read `COMP_ROOT`.
`msd` looks only beside this repository. `reference` takes `--comp` on the command line and `LPPM_COMP` in its tests.

## Modules

The package has no modules of its own. The modules are listed in the subpackage guides:

- [`factories`](factories/GUIDE.md#modules): compiler, compression, small-code search, code audits, factory rewiring.
- [`msd`](msd/GUIDE.md#modules): Reed-Muller and BCH packing, cyclic search, symmetry certificates, two compilers.
- [`peak`](peak/GUIDE.md#modules): volume audit and schedule rewriting.
- [`reference`](reference/GUIDE.md#modules): circuit emitters, benchmark circuits, factory stacks, simulator.
