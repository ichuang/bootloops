# Examples: `ftqc_gadgets`

Back to the [FTQC guide](../../FTQC.md).

Check gadgets on unknown inputs, trace faults through a schedule, and check non-Clifford gates built in stages. The reference is the [`ftqc_gadgets` guide](../../ftqc_gadgets/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Check a gadget on unknown inputs

```sh
python3 -m ftqc_gadgets analyze knill:steane,anc=spec --check ec:1 --close 1 -o "$out/gadget.json"
python3 -m ftqc_gadgets verify "$out/gadget.json" --full
```

Teleportation-based (Knill) error correction on Steane has the
error-correction properties through order one: for any input and one fault
or one incoming error, the output is within the fault weight of the ideal
state. The input enters as half of an encoded Bell pair, which makes "for
every input" a property of one stabilizer state.

Enumeration does not reach the radius of QR-47. A locality certificate
proves instead that every fault and every incoming error stays on its own
coordinate, and it re-proves the decoder radius on the check matrix:

```sh
python3 -m ftqc_codes certify qr:47 -o "$out/qr47.json"
python3 -m ftqc_gadgets analyze steane_ec:qr:47,anc=spec --local --code-receipt "$out/qr47.json" --no-tables -o "$out/outer.json"
python3 -m ftqc_gadgets verify "$out/outer.json"
```

The properties then hold whenever faults and input errors touch at most five
of the 47 coordinates, however many faults lie inside them. Read with each
coordinate as a column of inner blocks, this is the outer half of a two-level
argument.

The ancillas of these gadgets are specifications. A purification tree that
makes one is certified separately:

```sh
python3 -m ftqc_gadgets analyze prep:qr:47,zero,tree=XZXZ,rounds=2 --tree --strict --light --wmin 11 -o "$out/zero.json"
python3 -m ftqc_gadgets verify "$out/zero.json"
```

The 16-leaf tree (8,867 locations) acts as its specification unless four
leaves in one sector hold a fault that can spread.

## Trace a fault through a correction schedule

A decoder sees the faults that can reach its block and Pauli sector by the
time it runs. `ftqc_gadgets cones` follows these sources through transversal
gates, idles, measurements and corrections, at one or two levels:

```sh
python3 -m ftqc_gadgets cones tools/ftqc_gadgets/examples/two-level-cones.json -o "$out/cones.json"
python3 -m ftqc_gadgets verify "$out/cones.json"
```

The seven-layer example has eight inner and four outer decoding events. In
the X sector the outer correction sees inner events 0 and 2, and the output
after it sees events 2, 4 and 6: once the correction succeeds, the earlier
error stops contributing. Three `ftqc_compose` studies continue from there:
`cone-bound` turns cones into a bound on decoding failure, `filter-contract`
derives ancilla contracts from a certified purification tree, and `volume`
prices a schedule in expected physical locations (65,578 for the banked
two-level example).

```sh
python3 -m ftqc_compose check tools/ftqc_compose/examples/filter-contract-golay.json -o "$out/filter.json"
python3 -m ftqc_compose check tools/ftqc_compose/examples/volume-two-level.json -o "$out/volume.json"
```

The `closure` study chains these under local-stochastic noise alone; see
[the closure theorem](theorems.md).
[Tail bounds](../../ftqc_compose/GUIDE.md#tail-bounds-over-fault-cones) ·
[Filter calculus](../../ftqc_compose/GUIDE.md#filter-calculus-for-purification-trees) ·
[Volume](../../ftqc_compose/GUIDE.md#volume-of-a-schedule)

## Non-Clifford gates without magic states

```sh
python3 -m ftqc_gadgets staged tools/ftqc_gadgets/examples/staged-pieceable-ccz.json -o "$out/ccz.json"
python3 -m ftqc_gadgets verify "$out/ccz.json"
python3 -m ftqc_compose check tools/ftqc_compose/examples/switched-t.json -o "$out/t.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/switched-t.json "$out/t.json"
```

The first study applies CCZ to three Steane blocks in four pieces with
syndrome readings between them (Yoder, Takagi and Chuang). The second raises
a Steane qubit into the 15-qubit punctured Reed–Muller code, applies
transversal T† and lowers it again (Anderson, Duclos-Cianci and Poulin).
Every single fault is recovered, with coherence kept on every basis column.
Under pairwise joint failure probability p², the switched T fails with
probability at most 44431/10¹² at p = 10⁻⁶. Cat seeds, classical control and
the final syndrome measurement are ideal.
[Protocols, model and replay](../../ftqc_gadgets/STAGED.md)
