# Examples: `ftqc_compose`

Back to the [FTQC guide](../../FTQC.md).

Turn a surgery receipt into a probability, and find the larger studies. The reference is the [`ftqc_compose` guide](../../ftqc_compose/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Price a decoded surgery receipt

`ftqc_compose` is the hub. Its studies include typed joins of wires, codes,
bases and decoders; level reduction after He, Nguyen and Pattison;
local-stochastic and fault-cone tail bounds; purification-tree contracts;
the two-level `closure` and all-level `renormalize` chains ([theorems](theorems.md));
`regions` of several noise rates; schedule volumes; and the surface-code and
algorithm engines ([bounds to all orders](all-orders.md),
[whole algorithms](algorithms.md)). A decoded surgery receipt can be
priced directly:

```sh
python3 -m ftqc_extractors.surgery_bench surface-zz -o "$out/zz.json"
python3 -m ftqc_extractors check "$out/zz.json" -o "$out/zz-proof.json"
python3 - "$out" <<'PY'
import json, pathlib, sys
d = pathlib.Path(sys.argv[1])
gadget = json.loads((d / "zz-proof.json").read_text())["result"]["gadget"]
study = dict(kind="decoded-surgery", receipt=gadget, incoming_weight=0, p="1/100000")
(d / "channel.json").write_text(json.dumps(study))
PY
python3 -m ftqc_compose check "$out/channel.json" -o "$out/bound.json"
python3 -m ftqc_compose verify "$out/channel.json" "$out/bound.json"
```

No single-location fault among the 1,542 locations of the ZZ surgery causes a
wrong bit, but the pair union bound charges every pair and gives about
1.2 × 10⁻⁴ at p = 10⁻⁵. That gap between "fault-tolerant at low order" and
"small to all orders" is what the
[all-order bounds](all-orders.md) close for surface codes.

The arithmetic case studies of `ftqc_compose` (512-bit Cuccaro, CRT, runway
and polynomial-digit adders, protected carries, packed fetch and writeback)
are indexed in the [compose README](../../ftqc_compose/README.md), starting from
the [two-stage carry comparison](../../ftqc_experimental/compose/CARRY_HANDOFF.md). The
[Golay carry installation](../../ftqc_experimental/compose/GOLAY_CARRY_REPAIR.md) binds logical
ports to an all-to-all physical tape and gives a quantitative obstruction
from noisy concentrated parity.
