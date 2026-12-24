# ftqc_priced_cards — Priced FTQC Primitive Cards & L-PPM Lifter

Standalone exact-integer / 80-digit-rational builders and physical-cost compilers for
the Open Champions FTQC Arithmetic competition (`uhr_ftqc_arithmetic_competition`).

## Components

- `surface_card_builder.py` — Rotated `[[d^2, 1, d]]` surface-code generators for all five
  priced primitives (`MEM`, `IO`, `PPM_IN`, `PPM_X`, `INJ`) under `grid` (`rot_xy` Manhattan-1)
  and `free` contracts, with perpendicular hook-error CNOT ordering and paired Z/X Choi + E02
  anticommuting witness contexts, plus `export_surface_card`.
- `gross_card_builder.py` — `[[144, 12, 12]]` bivariate bicycle gross-code `MEM` & `IO`
  circuit builders (`seq` 14-tick & `interleaved` 9-tick Bravyi et al. schedules) on `free`.
- `decoder_launcher.py` — Portable source-hashed Python launcher (`run_mwpm.py` /
  `run_bposd.py`) compiling `.cpp` decoders once per host SHA into cache for cluster portability.
- `miniature_builders.py` — Eight Measured Board miniature benchmark builders (`m01`–`m08`)
  reusing `ftqc_lppm.reference` reversible arithmetic gadgets.
- `lppm_lifter.py` — Compiles logical L-PPM compute & factory DAG schedules onto certified
  Price Cards and Factory Price Cards (`lift_schedule`, `lift_schedule_with_factory_card`) with
  conflict-free block/tile scheduling, reaction-latency (`ell=10`) timing, mandatory `M_T=S*X` twirl
  annotations, and factory `physical_primitive_counts`.
- `factory_card_builder.py` — Zero-Monte-Carlo `uhr-ftqc-factory-card-v1` Factory Price Card
  builders (`export_peierls_factory_card`, `export_exact_dm_factory_card`, `export_composed_factory_card`,
  `solve_peierls_cw_witness`, `audit_soft_surface_contract`) wrapping `matching_peierls` CW bounds,
  exact `Q(omega_8)` DM replay, and Claim 03-R Form B composition.

- `whatif_cards.py` - What-if card replay: re-scores a competition entry with chosen certified
  fields overlaid on its registry cards (`overlay_referee`, `run_entry`), without touching card
  files or digests; re-prices composed factory cards exactly on an overlaid code card
  (`reprice_composed_factory`); and rewrites a factory DAG so leaf T factories are replaced by raw
  injection (`rewrite_dag_f1`). Overlays are decimal strings only; an overlay naming a card outside
  the entry's set, or a field with no price meaning, is refused. Results are hypothetical prices, not
  certified ones. Tests: `python3 -m unittest tools.ftqc_cards.priced.whatif_cards_test`.

## Staging a surface interface

With the competition repository on the Python import path, call
`export_surface_interface(out_dir, party_a, party_b)` from `surface_card_builder`.
The input paths are existing rotated surface card directories on one contract.
Give the larger odd distance first and a fresh output directory. The three
contexts check the ZZ outcome, joint XX survival, and a single-X disturbance.
The output contains maps, circuits and decoder sources. It carries no price
until the referee certifies each primary and verifies the receipt. Anchor
counts are sampling parameters and require pilots for the chosen geometry.
The default shot count is only a starting point.

## Mixed-distance QROM and LCU lifts

Pass `factory_card` and `interface_card` to `lift_schedule` to use two surface code
cards. The interface must certify logical `ZZ` on slot 0 of both cards.
The lifter places `MAGIC_IN` on the factory card and transfers each output qubit
to a fresh compute patch via that interface, with X readout and conditional
Pauli corrections. It emits a v2 physical card set and retimes logical cycles
and factory completions. Timings are in contract ticks and factory primitive
counts describe the factory card. Card certification and acceptance remain the
referee's responsibility.

The acceptance battery compares an ordinary QROM lift and a mixed-distance
one on a coherent two-branch input, and checks the factory placement of each
source and the routing of each transfer.

## Fixed-start lifetime placement

Use `placement_groups(compute)` on a homogeneous surface timeline with a
dedicated slot-zero patch for each qubit. It groups prepared and measured
scratch connected by products that cannot cross an unconditional ZZ
interface. With `include_io=True`, it also admits I/O patches that are
present at the start and survive to the output. Raw injections and
factory deliveries stay on the high-distance card.

Call `place_lifetimes(compute, dag, high, low, interface, selected)` with
a union of complete groups. The output pair uses v2 card declarations
and inserts `via` on each existing cross-card ZZ product. Pass the same
`include_io` option to place an I/O group. An empty selection emits a
one-component v2 control. Original logical operations, grid tile
declarations and physical starts are shared read-only. A legacy batch
completion of 1 becomes 0 when its first use is at physical tick 1 and
the batch is logically available. Other completion ticks are preserved.

An incomplete group, invalid card binding or a mixed selection without
an interface use raises `ValueError`. Run the referee to check window
overlap, reaction timing and exact cost on the resulting candidate.
The opt-in tests compare each legal small selection to a dense tick tally
under both contracts and check the slot, binding and allocation guards.

## Acceptance Battery

Run from the BootLoops repository root:

```bash
python3 tools/ftqc_cards/priced/selftest.py
```

The battery (~5 s) checks rotated surface-code Manhattan-1 adjacency and CNOT tick collision
freedom (`d = 3, 5, 7`), gross-code stabilizer/logical counts (`seq` & `interleaved`), all eight
miniature schedules (`m01`–`m08`) against `ftqc_lppm.reference.sim`, and physical lifting invariants.

The mixed-distance checks pin guard failures, factory-card injection and
memory prices, and the timing of a transfer followed by a conditional
measurement. To also check the exported d=5/3 grid interface with an
independent referee and run the placement controls, use:

```bash
python3 tools/ftqc_cards/priced/selftest.py --competition /path/to/competition
```

The referee test builds both parties and the interface in a temporary
directory and checks their binding, geometry, and noiseless channel.

## UHR Hybrid Entry Compiler (`uhr_hybrid_compiler.py`)

Zero-float (`Decimal` + `Fraction`, zero `ast.Div`) compiler for competition-verified
strict-`v2` UHR-surface hybrid entries and matched all-surface controls:

- `compile_matched_surface_control`: emits causal all-surface `v2` controls for any factory
  mode (`none`, `recycled_l0`, `single_ccz`) and optional `target_d_ticks` (`C_0^{equal-D}`).
- `compile_uhr_storage_hybrid`: packs persistent idle I/O qubits onto UHR `role="storage"`
  block(s) with exact prefix/suffix peak-clearance valley placement (`S -> C` transfers),
  handling transfer-window occupancy spikes and `blk_freed_at` late-transfer extensions.
- `compile_slot0_zz_hybrid`: strict `slot=0`, zero-transfer direct `via="iface"` `ZZ`
  entries with `H`-conjugation (`pre_clif`-append / `post_clif`-prepend) and same-cycle
  shared-qubit collision guards.
- `build_m03_theta_column_comp`: compact 45-cycle `m03_keccak_f25` builder sharing
  `C[0..4]`, `D[0..4]`, and `B[0..24]` with 0-T HMR uncomputation (`25` TOF gates).

Run `python3 -m unittest tools/ftqc_cards/priced/uhr_hybrid_compiler_test.py` (also run
automatically inside `selftest.py`).

## Factory-Occupancy Timeline Re-Lifter (`timeline_relifter.py`)

- **What it does:** Zero-float (`int`, `Decimal`, `Fraction`) coupled forward EDF list scheduler with two-pass backward right-shift buffer minimization that compiles an existing valid `v1` or `v2` Season 0 `(compute, dag)` pair onto explicit per-factory instance caps `K_f` (`dag.instances`, `t_start_phys`, `t_done_phys`) under monotonic cycle shifts (Claim C2v2).
- **When to reach for it:** Re-scheduling an entry to minimize standing-factory spacetime volume `V_phys_timeline` without altering the logical circuit or sampling new price cards. Use `lppm_lifter.py` instead for initial logical-to-physical lifting.
- **What its output means:** `FastTimelineModel.evaluate_fast(cap)` returns exact integers `D_ticks`, `Q_peak_present`, `V_phys_present`, `Q_peak_timeline`, `V_phys_timeline`, `peak_factory_qubits`, `peak_concurrent_copies`, `eps_total`, and boolean `feasible` (`eps_total <= target_eps`). A `feasible == False` output means the stretched idle MEM gaps exceeded the board error budget; escalate to a higher-distance registry card.
- **Acceptance test:** Run `python3 -m unittest tools/ftqc_cards/priced/timeline_relifter_test.py` (included in `selftest.py`), and always validate materialized winners through unmodified `verify.py`.
