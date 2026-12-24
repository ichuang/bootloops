# Examples: `ftqc_faults`

Back to the [FTQC guide](../../FTQC.md).

Find a harmful pair of faults in a schedule, and compare two circuits. The reference is the [`ftqc_faults` guide](../../ftqc_faults/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Find a hook in a surface-code schedule

```sh
python3 -m ftqc_codes certify rotated_surface:3 -o "$out/code.json"
python3 -m ftqc_faults audit analyze surface:3,2,z -o "$out/standard.json"
python3 -m ftqc_faults audit analyze surface:3,2,z,bad -o "$out/hook.json"
```

The distance-3 rotated surface code has static distance 3. Two rounds of
syndrome extraction (174 locations) with the standard CNOT order have circuit
distance 3. With the hook-aligned order (`bad`) the circuit distance drops to
2, and the receipt gives a two-fault set that passes all 16 detectors and
flips the logical. The encoded input and final measurement are ideal.

## Compare two circuits: the five-ancilla Steane extractor

```sh
python3 -m ftqc_faults zx equiv steane_5anc steane_spec --w 3 --noise-model circuit_css --code steane_7_1_3
python3 -m ftqc_faults steane -o "$out/steane-bridge.json"
python3 -m ftqc_faults steane --verify "$out/steane-bridge.json"
```

The 15-CNOT, five-ancilla X-syndrome extractor of Rodatz, Poór and Kissinger
is 3-fault-equivalent to its specification on the Steane codespace when X
and Z faults are counted separately (`circuit_css`). The bridge then checks
the two engines against each other: for all 455 single-location fault modes,
the ZX propagator and the audit engine must agree on the detectors, the five
raw measurement records and the output Pauli.
[Model, boundaries and fault weights](../../ftqc_faults/GUIDE.md#five-ancilla-steane-extractor)
