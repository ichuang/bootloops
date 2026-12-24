# Examples: `ftqc_uncompute`

Back to the [FTQC guide](../../FTQC.md).

Check measurement-based uncomputation in a reversible circuit. The reference is the [`ftqc_uncompute` guide](../../ftqc_uncompute/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Measurement-based uncomputation

```sh
dqi=tools/ftqc_uncompute/examples/dqi_rs_tiny_mbuc.kmx
python3 -m tools.ftqc_uncompute check "$dqi" -o "$out/dqi.json"
python3 -m tools.ftqc_uncompute verify "$out/dqi.json" --target "$dqi"
python3 -m tools.ftqc_uncompute blocks tools/ftqc_uncompute/examples/block_adder_4bit.json -o "$out/add4.json"
```

The symbolic check proves that scratch is restored, resets are clean, public
outputs do not depend on measurement outcomes, and every outcome-dependent
phase is cancelled. Wide programs that exceed the global budget are proved
block by block with `blocks`, which states the arithmetic as an exact integer
relation and binds the program to a correction schedule.
[Cuts and block programs](../../ftqc_uncompute/GUIDE.md#wide-arithmetic-cuts-and-block-programs)
