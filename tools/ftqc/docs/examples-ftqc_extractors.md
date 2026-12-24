# Examples: `ftqc_extractors`

Back to the [FTQC guide](../../FTQC.md).

Measure logical qubits of qLDPC and surface-code memories, and supply states from inside a memory. The reference is the [`ftqc_extractors` guide](../../ftqc_extractors/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

## Measure a logical qubit of the gross code

```sh
spec=tools/ftqc_extractors/examples/gross-circuit.json
python3 -m ftqc_extractors check "$spec" -o "$out/distance.json"
python3 -m ftqc_extractors verify "$spec" "$out/distance.json"
```

This is the logical Z measurement of the [[144,12,12]] bivariate bicycle
gross code with the 18-edge partial extractor of Cross, He, Rall and Yoder,
compiled to a seven-round schedule on 319 qubits. The merged [[162,11,12]]
code keeps static distance 12. Each of the two CSS probes has 25,048 noisy
locations, and the receipt proves exact circuit distance **7**: a projected
search excludes every harmful set of at most six faults, and flipping one
port measurement in every round changes the result while passing every
detector. With twelve rounds the exact distance is 10
([details](../../ftqc_extractors/GROSS_CIRCUIT.md)).

## Lattice surgery on surface-code patches

```sh
for axis in xx zz; do
    python3 -m ftqc_extractors.surgery_bench "surface-$axis" -o "$out/$axis.json"
    python3 -m ftqc_extractors check "$out/$axis.json" -o "$out/$axis-proof.json"
    python3 -m ftqc_extractors verify "$out/$axis.json" "$out/$axis-proof.json"
done
```

Two distance-3 rotated patches are merged with nearest-neighbour couplers.
For each axis the receipt checks that every ideal measurement branch measures
the signed parity, excludes all one- and two-location faults, and replays a
three-fault witness: the circuit distance is exactly 3. These low-order
receipts use ideal boundaries; the all-order, reset-free version is in
[bounds to all orders](all-orders.md).

## Supply states from inside a CSS memory

The simultaneous injection checker verifies a fresh CSS source from the
signed logical action on its carriers, following Liu et al., on BB144 and
HGP225 inputs. Sampled histograms reproduce published figures but do not
certify a noisy T source.
[Injection study](../../ftqc_extractors/INJECTION.md)
