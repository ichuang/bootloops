# ftqc_compose

Joins operations certified by the other FTQC tools and computes what follows
for the whole: typed joins of wires, codes, logical bases and decoders;
bad-support families and level reduction after He, Nguyen and Pattison
(including `verified-gadget` discharge from zero-postselection coherent gadget
receipts); all-level extended-rectangle renormalization and threshold lower
bounds (`renormalize`); probability bounds under declared local-stochastic or
independent noise; tail bounds over the fault cones of a correction schedule;
contracts for purification trees, under independent faults or under
local-stochastic noise alone; the closure of a two-level program, a bound whose
only probabilistic premise is the noise condition (its receipt reports the Lean
theorems that prove the probabilistic step and, for the banked Steane example,
the deterministic premises as well, at a weaker bound); regions of several noise
rates; schedule volumes; and factory bounds carried into a logical T. Every
result is a receipt that lists the premises it rests on, and is marked
conditional when it rests on a quoted theorem, a supplied contract or a
declared noise law.

The [512-bit comparison](CUCCARO_COMPARISON.md) includes the [54-tick polynomial adder](RUNWAY_ADDER.md), [surface-based Toffoli](surface_universal.md), [protected phase-gate handoff](CUCCARO_CONTROL_TAIL.md), [active memory](CUCCARO_MEMORY.md), and [carry conversion limits](CUCCARO_ROLE_BOUNDS.md). The [reverse Toffoli and following sum](PROTECTED_REVERSE.md) and [three forward stages](PROTECTED_FORWARD_THREE.md) certify contiguous intervals of the conventional ripple. The [complete modular-share circuit](MEASURED_SHARE_ADDER.md) runs a measured Cuccaro evaluator for every 512-bit public addend.

The [carry examples](CARRY_HANDOFF.md) compare two physical implementations of a carry pair with all 512 data and 510 scratch slots reserved.

From the BootLoops root:

```sh
export PYTHONPATH=tools
out=$(mktemp -d)
echo '{"kind":"hgp-repeat","variant":"edge-extractor"}' > "$out/spec.json"
python3 -m ftqc_compose check "$out/spec.json" -o "$out/receipt.json"
python3 -m ftqc_compose verify "$out/spec.json" "$out/receipt.json"
python3 -m ftqc_compose check tools/ftqc_compose/examples/renormalize-steane-knill.json -o "$out/renorm.json"
python3 -m ftqc_compose verify tools/ftqc_compose/examples/renormalize-steane-knill.json "$out/renorm.json"
python3 run_selftests.py ftqc_compose
```

The example checks two nondestructive measurements of logical Z on the same
eight-qubit HGP memory and their composition; `edge-hook` replays the negative
control. See the [guide](GUIDE.md) for every study kind, its premises and its
limits, and [`../FTQC.md`](../FTQC.md) for how the tools fit together.

The [four-carry BCH prefix](PACKED_FOUR_WINDOW.md) covers the revised eight-bit receiving bank, 36 physical bus preparations per coordinate, and the packed x₃ sum.
