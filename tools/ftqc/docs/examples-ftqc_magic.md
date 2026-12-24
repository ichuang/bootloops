# Examples: `ftqc_magic`

Back to the [FTQC guide](../../FTQC.md).

Check a distillation factory and a cultivation pipeline, and carry a factory bound into a logical T gate. The reference is the [`ftqc_magic` guide](../../ftqc_magic/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Factories and cultivation

```sh
ex=tools/ftqc_magic/examples
python3 -m ftqc_magic check $ex/bh49_recycled_5qubits.json -o "$out/bh49.json"
python3 -m ftqc_magic verify $ex/bh49_recycled_5qubits.json "$out/bh49.json"
python3 -m ftqc_magic check $ex/flagged_cultivation_caliper_15to1.json -o "$out/pipe.json"
python3 -m ftqc_magic verify $ex/flagged_cultivation_caliper_15to1.json "$out/pipe.json"
```

The Bravyi–Haah 49-to-1 factory has distance 5 and leading error 1411p⁵, and
check-qubit recycling reduces its 14 logical wires to 5 active qubits
(independent input errors, ideal Clifford checks). For magic-state
cultivation (MSC-3), an exact simulation of the Clifford errors that arise
when a Pauli fault passes a T check finds four weight-two fault sets that
corrupt |T⟩ undetected: the unflagged |T⟩ distance is 2, although a Clifford
proxy of the same schedule has distance 3. Two Z-flag qubits restore distance
3. The pipeline example uses a heuristic surface-code error per rotation; the
[closed-box surface factories](all-orders.md#closed-box-surface-magic-factories) replace it.
[Magic guide](../../ftqc_magic/GUIDE.md)

The [SOFT physical checker](../../ftqc_magic/GUIDE.md#physical-soft-preparations)
replays standalone distance-3 noisy cultivation, produces the law of a bare
T output and computes the exact encoded overlap at two physical surface
handoffs; its distance-5 checker rebuilds rational points from modular
characters.

## Carry a distillation bound into a logical T gate

```sh
python3 -m unittest ftqc_compose.test_logical_t
```

A correcting 15-to-1 factory feeds an eight-qubit HGP memory into the
extractor's logical T gate. All four adaptive branches are checked with exact
eighth-root phases, and half the diamond distance of the logical channel is
bounded by 21/2000 at p = 1/100.
[Logical T study](../../ftqc_compose/GUIDE.md#from-a-distilled-qubit-to-logical-t)
