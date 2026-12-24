# Examples: `ftqc_decoders`

Back to the [FTQC guide](../../FTQC.md).

Certify the radius of a decoder, and find a pattern that breaks it. The reference is the [`ftqc_decoders` guide](../../ftqc_decoders/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Certify and break a decoder

```sh
python3 -m ftqc_decoders certify-radius --code golay --decoder bp_osd --osd-order 2 --radius 2 -o "$out/golay2.json"
python3 -m ftqc_decoders certify-radius --code golay --decoder bp_osd --osd-order 2 --radius 3 -o "$out/golay3.json"
python3 -m ftqc_decoders verify "$out/golay3.json"
```

The Golay code [[23,1,7]] can correct three errors. BP+OSD of order two
corrects all 277 X-sector patterns of weight at most two. The second command
finds a weight-three pattern that it decodes to a logical error, exits 1 (as it
should) and writes the witness. The operational radius of this decoder on this code is
two.

```sh
python3 -m ftqc_decoders check tools/ftqc_decoders/examples/bb72_trapping_set.json -o "$out/bb_ts.json"
python3 -m ftqc_decoders verify "$out/bb_ts.json"
```

On the gross code, plain belief propagation does not converge on a
weight-three half of a weight-six stabilizer, while Relay-BP, BP+LSD and
BP+OSD each correct it. This is one witness, not a radius certificate.

## Bounds to all orders

Radius certificates stop at small weight. Three studies give logical error
bounds to all orders. They are described in
[bounds to all orders](all-orders.md):

- `matching_peierls`: surface codes and other graphlike circuits;
- `cluster_cert`: qLDPC codes, under a provably local decoder;
- `enclose_linked_cluster`: a two-sided enclosure for independent faults,
  exact at leading order
  ([guide](../../ftqc_decoders/GUIDE.md#linked-cluster-enclosure)).
