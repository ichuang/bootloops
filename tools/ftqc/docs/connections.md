# How the tools connect

Back to the [FTQC guide](../../FTQC.md).

This page says which package reads which receipt, and how several packages combine to certify a
whole algorithm. The figure shows the eight packages the toolkit started with.

## How the receipts connect

![How receipts flow between the eight FTQC tools, level by level](../../figures/ftqc-tools.svg)

Each arrow is a check: the consumer re-verifies the producer's receipt or
rebuilds the evidence it needs.

- **Code to circuit.** `ftqc_faults`, `ftqc_gadgets` and `ftqc_extractors`
  build circuits from `ftqc_codes` constructions and reuse its GF(2) algebra,
  CNF encoding and LRAT checker.
- **Logical measurement to circuit audit.** `ftqc_extractors` exports X and Z
  probe circuits; the audit engine computes their fault model.
  [Comparison guide](../../ftqc_extractors/AUDIT.md)
- **Circuit to gadget.** `ftqc_gadgets` adds encoded Bell inputs, reference
  qubits and decoders to the audit propagator, so a property holds for every
  input state. Its signed surgery instruments are installed on shared
  hardware by `ftqc_extractors`. [Surgery interface](../../ftqc_gadgets/SURGERY.md)
- **Distance to decoding.** `ftqc_decoders` checks concrete decoders against
  the distances, supplies procedural decoders to `ftqc_gadgets`, and turns
  circuits into the matching graphs and cluster problems behind its Peierls
  bounds.
- **Gadgets and decoders to bounds.** `ftqc_compose` reads gadget,
  extractor, decoder and factory receipts, checks typed joins, turns fault
  cones or windows into tail bounds, and prices schedules in physical
  locations.
- **Factories to consumers.** `ftqc_magic` exports contracts with an explicit
  correlation mode. `ftqc_compose` refuses to treat correlated outputs as
  independent.
- **Logical circuits to physical audit.** `ftqc_uncompute` lowers logical
  circuits to the audit and ZX engines and binds wide arithmetic to a
  correction schedule. [Bridge](../../ftqc_uncompute/adapters/ftqc_bridge.py)
- **The companion.** `ftqc_non_css` reuses the LRAT checker of
  `ftqc_codes` and the provenance of `ftqc`. Its distance and percolation
  receipts are replayed by `python3 -m ftqc verify` and the registry, and
  enter `ftqc_compose` through the engine `windowed-percolation-cert`.
  `ftqc_cards` also reads its code roster.

## From an algorithm to a receipt

![The four-stage certification pipeline](../../figures/ftqc-cert-pipeline.png)

Used together, the tools certify an algorithm in four stages: (1) state the
logical circuit and its exact algorithmic error, with cleanup proved by
`ftqc_uncompute`; (2) lay out a physical tick schedule of disjoint
space-time boxes on a stated connectivity, with idles on every waiting wire;
(3) certify the components (codes, circuits, decoders, gadgets, factories);
(4) compose them in `ftqc_compose`, which writes one receipt that `verify`
replays from scratch. The judge shown in the figure belongs to the
certification study that used the tools, not to BootLoops.
