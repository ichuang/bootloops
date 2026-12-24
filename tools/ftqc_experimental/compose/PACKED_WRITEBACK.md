# Packed x₃ fetch, carries and writeback under one physical noise model

The original 66-tick/59-tick elementary circuit meets the whole-segment target on the three-level Golay encoding already used for the fetch. At p = 0.0001 the worst half-diamond distance is at most **6.5636146 × 10⁻¹⁶**, including all 1,984 idle memory sites. The fixed 512-bit allocation occupies **25,696,704 physical qubits** for at most **1,695,982,464 qubit-ticks**. This covers all eight settings of the public stage bits and any encoded input entangled with a reference.

The verifier checks the [physical fetch](PACKED_FETCH.md) and three forward carries against the compiler, transfers the carry-dependent sum into slot 3 and preserves all other slots and the dirty borrower. It concatenates both original tapes, with ideal input encoding and one mathematical decoder at the external output. The immediate writeback is a separate valid sum update. A reversible adder that later needs the original x₃ must schedule its cleanup accordingly. [Selective update and previous decoder](../gadgets/BCH_WRITEBACK.md).

The decoder uses one common frame per circuit, after tick 41 for a third public bit of zero and after tick 38 for one. It infers the syndrome in that frame at the end and compares physical weights of both logical classes at every Golay level. Under the permitted independent location indicators, the largest single-sector cone is 581 or 558 locations respectively. The bound includes faults occurring after the chosen frame. No physical measurements, correction, or new qubits are inserted between the operations. An extension must include its own later faults in the analysis. [Decoder and proof](../decoders/TRANSPORTED_GOLAY.md).

A [45-tick fused implementation](../gadgets/BCH_FUSED.md) uses 2,283,072 physical qubits and also passes the three-carry target. The [certified four-carry window](PACKED_FOUR_WINDOW.md) places x₄ in the receiver at input and explicitly prepares its temporary sites.

From the BootLoops root run

```sh
PYTHONPATH=tools python3 -m ftqc_compose verify tools/ftqc_compose/examples/packed-writeback-512.json tools/ftqc_compose/examples/packed-writeback-512.receipt.json
```

The [receipt](../../ftqc_compose/examples/packed-writeback-512.receipt.json) includes all eight resource counts, physical tape and code digests, the idle contribution, and the limiting decoder evidence. The [input](../../ftqc_compose/examples/packed-writeback-512.json) fixes both cuts before evaluating the fault bound.
