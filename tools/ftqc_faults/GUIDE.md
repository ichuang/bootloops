# ftqc_faults guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc_faults` computes what faults do inside a scheduled Clifford circuit. It has two engines and one bridge:

- `audit` takes one circuit. It lists what every single fault does, finds the circuit distance and the fault
  distance, and tests strict fault tolerance at low order. See the [audit guide](audit/GUIDE.md).
- `zx` compares two circuits. It decides whether they behave the same under faults below a given weight, checks
  rewrite proofs of that statement, builds some standard gadgets, and bounds the acceptance and escape
  probabilities of one gadget. See the [ZX guide](zx/GUIDE.md).
- `steane` runs both engines on one Steane extractor and requires them to agree on every single fault.

Three library modules give fault responses to other packages: `action.py`, `staged.py` and `carry_sources.py`.

## When to use it

- A proof counts the fault locations of a concrete gadget, or claims that a check catches every single fault.
- A CNOT schedule changed, and hook errors may now line up with a logical operator.
- A shorter gadget should be shown fault-equivalent to its reference.

Use another package for these cases:

- Distance of a code without a circuit: `ftqc_codes`, or `ftqc_non_css` if the code is not CSS.
- Circuit distance of a large detector error model: `ftqc_distance`.
- What a decoder corrects, or a logical error rate: `ftqc_decoders`.
- A gadget on arbitrary inputs together with its decoders: `ftqc_gadgets`.

## What the output means

Fault weight is the number of faulty locations. One two-qubit Pauli after one CNOT is one fault. Output errors
are counted in qubits. The two engines count output errors differently: `audit` uses the joint Pauli weight, and
the ZX model `circuit_css` counts the X and Z sectors separately. Compare results only under one convention.

`audit` prints intervals with `proved` or `skipped` for each leg. `zx` prints a verdict such as
`FAULT-EQUIV-PASS`, `FAULT-EQUIV-FAIL`, `PROOF-VALID` or `CONTRACT-CERTIFIED`.

Exit 0 means that the command finished without a finding, exit 1 a finding (a counterexample, a disagreement or
a receipt that fails), and exit 2 malformed input or a refused question. An `audit analyze` run that finds a
low distance still exits 0. Read the number.

## Before you believe it

A distance-3 surface-code memory has circuit distance 3 with the standard CNOT order and 2 with the order that
lines up hook errors:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
python3 -m ftqc_faults audit analyze surface:3,2 -o "$out/good.json"
python3 -m ftqc_faults audit analyze surface:3,2,z,bad -o "$out/hook.json"
python3 -m ftqc_faults audit verify "$out/hook.json" --full
```

`verify` without `--full` replays the witnesses but takes the lower bounds from the recorded evidence. Use
`--full` when the lower bound matters.

For a check by a second program, run the bridge. It fails if the two engines differ on any single fault:

```sh
python3 -m ftqc_faults steane -o "$out/steane.json"
python3 -m ftqc_faults steane --verify "$out/steane.json"
```

The ZX contract receipt (`ftqc_faults-zx-contract-1`) has no verifier. To check one, build it again with the
same command and compare the two files.

## Usage

KIND: package with two engines and a bridge. `audit/` is the location-fault
engine ([guide](audit/GUIDE.md)); `zx/` is the ZX fault-equivalence
engine ([guide](zx/GUIDE.md)); `steane.py` checks the two engines
against each other on the five-ancilla Steane extractor; `action.py` gives the
single-fault spread of an installed Clifford route; `staged.py` gives the
one-location responses of a verified-cat Pauli check for the staged gates of
`ftqc_gadgets`; `carry_sources.py` tracks which elementary faults can reach
each wire through a stage of arithmetic gates. Python standard library; Stim and CaDiCaL are optional.
Battery class: partial (one entry that runs the audit battery, the ZX battery
and the bridge tests; the SAT leg needs cadical and the Stim leg needs the stim
package, and both skip with a named line otherwise).

### PURPOSE

What faults do inside a scheduled Clifford circuit, and whether two circuits
behave the same under faults.

- **Audit engine.** Input: one circuit of preparations, Clifford gates, idles,
  measurements and one-bit Z feed-forward, with declared detectors, logical
  observables and outputs. Output: for every location and every Pauli, which
  detectors fire, which observables flip and whether the output is wrong;
  circuit and fault distance as intervals with replayable witnesses; strict
  fault tolerance through a low order or its first counterexample; a census of
  locations. Fault weight is the number of faulty locations.
- **ZX engine.** Input: two Clifford circuits or ZX diagrams with explicit
  boundary, branch and noise conventions. Output: w-fault equivalence of the
  two, after Rodatz, Poór and Kissinger, checked by two independent
  computations; constructive ZX rewrite proofs checked in time linear in their
  size; synthesis of cat-state, Shor and Steane gadgets; flag-conditioned
  decoder tables; and exact-rational stochastic contracts for one scheduled
  gadget.
- **Steane bridge.** Runs both engines on the 15-CNOT, five-ancilla Steane
  extractor and requires them to agree on every single-location fault.

### SCOPE

Clifford circuits on qubits. Pauli faults at the listed locations: any
nonidentity Pauli after a preparation, gate or idle (all 15 two-qubit Paulis
after a CNOT are one location), a flipped outcome at a measurement. Statements
hold for every fault set up to a stated weight, usually small; the ZX engine
reaches large gadgets through rewrite proofs instead of enumeration.

### USE-WHEN

- A proof counts the locations of a concrete gadget that can leave a heavy
  error, or claims that a verification step catches every single fault.
- A CNOT schedule changed and hook errors may now align with a logical
  operator.
- A compact or rescheduled gadget should be shown fault-equivalent to its
  reference, or a flag gadget needs its decoder table.
- A logical construction in `ftqc_extractors`, `ftqc_gadgets` or
  `ftqc_uncompute` exports a Clifford circuit for a physical check.

### NOT-FOR

- Code distance (`ftqc_codes`), decoders (`ftqc_decoders`), or gadgets on
  unknown inputs with decoders (`ftqc_gadgets`).
- Non-Clifford gates in the audit and ZX engines, general adaptive programs,
  leakage, coherent errors and faults correlated across locations.
  (`carry_sources.py` follows fault support through T and CCZ, but computes
  no distance or probability.)
- Probabilities beyond the single-fault level, except the ZX contract, which
  charges every multi-fault event as a failure.

### INVOKE

From the BootLoops root with `export PYTHONPATH="$PWD/tools"`:

    out=$(mktemp -d)
    python3 -m ftqc_faults audit analyze surface:3,2,z,bad -o "$out/hook.json"
    python3 -m ftqc_faults audit verify "$out/hook.json" --full
    python3 -m ftqc_faults audit export surface:3,2 -o "$out/probe.json"
    python3 -m ftqc_faults audit records "$out/probe.json"          # add --stim if the stim package is installed
    python3 -m ftqc_faults zx equiv steane_5anc steane_spec --w 3 --noise-model circuit_css --code steane_7_1_3
    python3 -m ftqc_faults zx contract steane_5anc --p 1/10000 --idle-ratio 1/10 --noise-model circuit_css --code steane_7_1_3
    python3 -m ftqc_faults steane -o "$out/steane.json"
    python3 -m ftqc_faults steane --verify "$out/steane.json"

`audit` and `zx` take the subcommands documented in their guides.
Library: `ftqc_faults.audit`, `ftqc_faults.zx`, `ftqc_faults.action`.

Exit codes: 0 ok; 1 a finding (counterexample, disagreement, receipt
mismatch); 2 usage or malformed input.

### INPUTS

A circuit JSON file or a library gadget name for the audit engine, and a
Clifford circuit or ZX diagram as JSON, or a preset name, for the ZX engine; the formats are
in the [audit guide](audit/GUIDE.md#inputs) and the
[ZX guide](zx/GUIDE.md#inputs). `steane` takes no input: it builds both
extractors itself.

### OUTPUTS

`ftqc_faults-audit-receipt-1`, `ftqc_faults-zx-contract-1`, and the Steane
bridge receipt `ftqc_faults-steane-1`, which binds both probe circuits and the
ordered response ledger by digest. `steane --verify` rebuilds the receipt and
refuses any difference. `ftqc_faults-audit-receipt-1` includes a deterministic
`bootloops` provenance block (`verify` remains backward-compatible with v1).

### GATES

Measured on a four-core Linux virtual machine with Python 3.10, without Stim
or CaDiCaL: the audit battery runs 5,637 checks in 0.7 s (two named skips),
the ZX battery 10 legs in 5 s, and the Steane bridge tests in 0.5 s. The
bridge tests run the Steane bridge on both sectors and check that a changed
output Pauli or a changed measurement record is detected. The same entry also
runs the carry-source tests (`test_carry_sources`). The engine guides list
their own gates.

### FOOTGUNS

- Both engines count one faulty location as one fault, but they measure the
  damage differently. The audit engine's strict fault tolerance uses the joint
  Pauli weight of the output error; the ZX `circuit_css` model counts the X and
  Z sectors separately. One CNOT fault that leaves X on one qubit and Z on the
  other is an output error of weight two in the first and of weight one per
  sector in the second. Compare results only under the same convention.
- Detectors decide what is undetected. With discovered detectors every
  deterministic parity counts as a check.
- Idles exist only where written. The Steane bridge writes every live idle;
  library circuits write the idles their builders insert.
- Audit numbers measurements in tick order and ZX in circuit order; the
  bridge matches labeled records before comparing them.

### KNOWN GAPS

- The Steane bridge covers single faults. Agreement at higher weight is
  tested only on random circuits inside each engine's battery.
- The single-fault spread of an installed route (`action.py`) is a count of
  data weights, not a circuit distance; that would need a detection or
  recovery protocol.

CREDIT: the engines credit their sources in their own guides: Chen et al.
(CAV 2025) and Aaronson–Gottesman for the audit engine, Rodatz, Poór and
Kissinger for the ZX engine, Stim (Gidney) for the optional cross-checks.

### Five-ancilla Steane extractor

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
python3 -m ftqc_faults zx equiv steane_5anc steane_spec --w 3 --noise-model circuit_css --code steane_7_1_3
python3 -m ftqc_faults steane -o "$out/steane.json"
python3 -m ftqc_faults steane --verify "$out/steane.json"
```

For each of the X and Z syntheses, the bridge checks the ZX rewrite proof and
equivalence in both directions on the Steane codespace, with the independent
ZX frame oracle enabled. The `w=3` comparison uses the CSS-sector convention
and tests fault classes of weight below three.

The physical comparison takes the synthesized 15-CNOT circuit and its
ten-tick schedule, with every live idle explicit. The audit probes begin with
an ideal encoded zero and end with ideal measurements of all seven data
qubits, once in Z and once in X. They declare the flag and the three syndrome
parities as detectors, and keep all five raw record displacements before
recovery, relative to the same fault-free branch.

Each sector has 95 noisy locations: five preparations, 15 CNOTs, five
measurements and 70 idles. The model tests all 15 nonidentity Paulis after
each CNOT, all three Paulis after each preparation or idle, and one outcome
flip per measurement. For each of the 455 modes, the ZX scheduled propagator
must agree with the audit adjoint signatures and with forward replay on the
four detectors, all raw record flips and the X and Z masks of the seven
outputs. A changed result fails replay.

### Import names and receipts

The engines are imported as `ftqc_faults.audit` and `ftqc_faults.zx` and run
as `python3 -m ftqc_faults audit` and `python3 -m ftqc_faults zx`. Circuit
receipts and stochastic contracts have their own schemas and verifiers.
Published injection cases and decoder sampling belong to `ftqc_extractors`
(`python3 -m ftqc_extractors injection bb-uniform`); the audit engine's
`injection` command, including its `--decode` option, forwards there. [Injection guide](../ftqc_extractors/INJECTION.md)

### Code automorphisms

The installed-action verifier uses `ftqc_faults.action` to propagate each
signed data X and Z generator through physical Clifford ticks. Its
single-fault model inserts each nonidentity Pauli after a gate and X, Y or Z
on every idle site per tick, and counts the resulting data weights, including
faults that spread from spectators. See the
[installation workflow](../FTQC.md#code-automorphisms). The cat-check
responses in `staged.py` serve the [staged logical gates](../ftqc_gadgets/STAGED.md).

### Carry-stage fault sources

`carry_sources.advance` accepts a fully occupied physical stage and the preceding
stage's per-wire X/Z source sets. It propagates Pauli-expansion support through
H, X, T, T-dagger, CX and CCZ, inserting one named source per gate or idle
after ideal action. A CCZ can propagate an incoming X into a CZ on the other
legs. Both resulting phase supports inherit the original source. A source
occurring on multiple wires still denotes one elementary fault. Distinct stage
instance IDs keep successive physical ticks separate. The output is an
envelope for correlated errors on data, including arbitrary entangled inputs.
`python3 -m unittest ftqc_faults.test_carry_sources` tests control direction,
phase spread, idle coverage, source aliasing and preservation of input cuts.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root.

## Modules

Test modules and `__init__.py` files are not listed.

- `__main__.py`: command line: `audit`, `zx`, `steane`
- `action.py`: residual data errors of a single fault in a routed Clifford circuit
- `carry_sources.py`: tracks which single faults can reach each wire of an arithmetic stage
- `staged.py`: one-fault responses of a verified-cat Pauli check
- `steane.py`: cross-check of both engines on the five-ancilla Steane extractor (`ftqc_faults-steane-1`)
- `audit/`: the audit engine; its modules are listed in the [audit guide](audit/GUIDE.md#modules)
- `zx/`: the ZX engine; its modules are listed in the [ZX guide](zx/GUIDE.md#modules)
