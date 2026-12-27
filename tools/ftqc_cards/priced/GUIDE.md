# ftqc_cards.priced

## What it does

`ftqc_cards.priced` does two jobs for the card competition:

- It builds price cards for rotated surface-code patches, for the memory and input or output of the 144-qubit gross
  code, and for magic-state factories.
- It takes a logical program in the L-PPM model and rewrites it onto priced code blocks. Each logical cycle becomes
  physical operations with a start tick, a block and a card.

It can also move idle qubits to a cheaper block, reschedule factories, and answer what a program would cost if a
card's numbers were different.

## When to use it

Use it when you have a logical program and want its physical space-time cost, or when you need a surface-code or factory
card.

Use a neighbour instead in these cases:

- Cards for other high-rate codes, or interfaces to them: `ftqc_cards.uhr`.
- The logical program itself, or its factories: `ftqc_lppm`.
- A certified error for a whole algorithm rather than a competition price: `ftqc_compose`, study kind
  `algorithm-cert`.

## What the output means

- Lifting functions return a compute schedule and a factory graph with physical start times in ticks. Volumes are in
  physical qubit-ticks.
- A newly exported surface card carries the placeholder `"0.5"` as its certified error. That is not a result. The
  number is set when the competition referee scores the card.
- `whatif_cards.py` gives hypothetical prices. They are not certified and must be labelled that way.
- `timeline_relifter.py` returns `feasible`. `False` means the new timing exceeds the error target.
- A refusal is a `ValueError` with a sentence saying what is wrong. Mixed-distance lifting, for example, is refused for
  any program outside its short list. A missing competition checkout raises `FileNotFoundError`.

## Before you believe it

The battery takes about a second. It checks the circuits of surface cards at distances 3, 5 and 7, compares eight small
programs with a separate simulator, and checks lifted timings:

```sh
python3 tools/ftqc_cards/priced/selftest.py
```

These tests check the what-if and rescheduling tools against small cases with known answers:

```sh
PYTHONPATH=tools python3 -m unittest ftqc_cards.priced.whatif_cards_test ftqc_cards.priced.timeline_relifter_test
```

The independent check is the referee in a checkout of the card competition: `verify_card.py` for a card and `verify.py`
for a lifted program. Exporting a card needs that checkout too. Give its path as an argument, set
`UHR_COMPETITION_ROOT`, or place `uhr_ftqc_arithmetic_competition` beside this repository.

## Usage

Overview of the FTQC tools: [`../../FTQC.md`](../../FTQC.md).

Standalone exact-integer / 80-digit-rational builders and physical-cost compilers for
the Open Champions FTQC Arithmetic competition (`uhr_ftqc_arithmetic_competition`).

### Components

- `surface_card_builder.py`: Rotated `[[d^2, 1, d]]` surface-code generators for all five
  priced primitives (`MEM`, `IO`, `PPM_IN`, `PPM_X`, `INJ`) under `grid` (`rot_xy` Manhattan-1)
  and `free` contracts, with perpendicular hook-error CNOT ordering and paired Z/X Choi + E02
  anticommuting witness contexts, plus `export_surface_card`.
- `gross_card_builder.py`: `[[144, 12, 12]]` bivariate bicycle gross-code `MEM` & `IO`
  circuit builders (`seq` 14-tick & `interleaved` 9-tick Bravyi et al. schedules) on `free`.
- `decoder_launcher.py`: Portable source-hashed Python launcher (`run_mwpm.py` /
  `run_bposd.py`; the source of the second comes from a competition checkout) compiling `.cpp` decoders once per host SHA into cache for cluster portability.
- `miniature_builders.py`: Eight Measured Board miniature benchmark builders (`m01`–`m08`)
  using the reversible arithmetic gadgets of `ftqc_lppm.reference`.
- `lppm_lifter.py`: Compiles logical L-PPM compute & factory DAG schedules onto certified
  Price Cards and Factory Price Cards (`lift_schedule`, `lift_schedule_with_factory_card`) with
  conflict-free block/tile scheduling, reaction-latency (`ell=10`) timing, mandatory `M_T=S*X` twirl
  annotations, and factory `physical_primitive_counts`.
- `factory_card_builder.py`: Zero-Monte-Carlo `uhr-ftqc-factory-card-v1` Factory Price Card
  builders (`export_peierls_factory_card`, `export_exact_dm_factory_card`, `export_composed_factory_card`,
  `solve_peierls_cw_witness`, `audit_soft_surface_contract`) wrapping `matching_peierls` CW bounds,
  exact `Q(omega_8)` DM replay, and Claim 03-R Form B composition.

- `whatif_cards.py`: What-if card replay: re-scores a competition entry with chosen certified
  fields overlaid on its registry cards (`overlay_referee`, `run_entry`), without touching card
  files or digests; re-prices composed factory cards exactly on an overlaid code card
  (`reprice_composed_factory`); and rewrites a factory DAG so leaf T factories are replaced by raw
  injection (`rewrite_dag_f1`). Overlays are decimal strings only; an overlay naming a card outside
  the entry's set, or a field with no price meaning, is refused. Results are hypothetical prices, not
  certified ones. Tests: `PYTHONPATH=tools python3 -m unittest tools.ftqc_cards.priced.whatif_cards_test`.

### Staging a surface interface

With the competition repository on the Python import path, call
`export_surface_interface(out_dir, party_a, party_b)` from `surface_card_builder`.
The input paths are existing rotated surface card directories on one contract.
Give the larger odd distance first and a fresh output directory. The three
contexts check the ZZ outcome, joint XX survival, and a single-X disturbance.
The output contains maps, circuits and decoder sources. It carries no price
until the referee certifies each primary and verifies the receipt. Anchor
counts are sampling parameters and require pilots for the chosen geometry.
The default shot count is only a starting point.

### Mixed-distance QROM and LCU lifts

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

### Fixed-start lifetime placement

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

### Acceptance Battery

Run from the repository root:

```bash
python3 tools/ftqc_cards/priced/selftest.py
```

The battery (about a second) checks rotated surface-code Manhattan-1 adjacency and CNOT tick collision
freedom (`d = 3, 5, 7`), gross-code stabilizer/logical counts (`seq` & `interleaved`), all eight
miniature schedules (`m01`–`m08`) against `ftqc_lppm.reference.sim`, and physical lifting invariants.

The mixed-distance checks pin guard failures, factory-card injection and
memory prices, and the timing of a transfer followed by a conditional
measurement. To also check the exported d=5/3 grid interface with an
independent referee and run the placement controls, use:

```bash
python3 tools/ftqc_cards/priced/selftest.py --competition /path/to/competition
```

A referee that accepts only decoders listed in its `verifier/pinned_decoders.json` refuses this check with code `F18`
if the decoder it uses is not on that list.

The referee test builds both parties and the interface in a temporary
directory and checks their binding, geometry, and noiseless channel.

### UHR Hybrid Entry Compiler (`uhr_hybrid_compiler.py`)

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

Run `PYTHONPATH=tools python3 -m unittest tools/ftqc_cards/priced/uhr_hybrid_compiler_test.py` (also run
automatically inside `selftest.py`).

### Factory-Occupancy Timeline Re-Lifter (`timeline_relifter.py`)

- **Job:** Zero-float (`int`, `Decimal`, `Fraction`) coupled forward EDF list scheduler with two-pass backward right-shift buffer minimization that compiles an existing valid `v1` or `v2` `(compute, dag)` pair onto explicit per-factory instance caps `K_f` (`dag.instances`, `t_start_phys`, `t_done_phys`) under monotonic cycle shifts (Claim C2v2).
- **When to reach for it:** Re-scheduling an entry to minimize standing-factory spacetime volume `V_phys_timeline` without altering the logical circuit or sampling new price cards. Use `lppm_lifter.py` instead for initial logical-to-physical lifting.
- **What its output means:** `FastTimelineModel.evaluate_fast(cap)` returns exact integers `D_ticks`, `Q_peak_present`, `V_phys_present`, `Q_peak_timeline`, `V_phys_timeline`, `peak_factory_qubits`, `peak_concurrent_copies`, `eps_total`, and boolean `feasible` (`eps_total <= target_eps`). A `feasible == False` output means the stretched idle MEM gaps exceeded the board error budget; escalate to a higher-distance registry card.
- **Acceptance test:** Run `PYTHONPATH=tools python3 -m unittest tools/ftqc_cards/priced/timeline_relifter_test.py` (included in `selftest.py`), and always validate materialized winners through unmodified `verify.py`.

### High-Rate Factory Hosting & Packing (`factory_hosting.py`)

For a measured high-rate block, `compile_and_price_hosted_factory`
can reserve the complete retry budget. Pass `reserve_retries=True`
and `ports_per_block=N`. A block that receives five inputs through
two ports in three attempts per input needs three waves of three
attempts each. A port stays occupied for the full retry budget.
Charge incremental qubits for each active port. The caller must
check the layout and confirm that the ports can run concurrently.
The default remains a single port with one attempt in the timing
calculation. Surface controls require their own capacity check.

Use `required_factory_box` on a fixed candidate schedule to find the
largest common measurement error allowed by both the cost ceiling
and the error target. Use exact `Fraction` values for probabilities
and the qubit-tick ceiling. Include memory, transport and all other
fixed faults in `other_error`. The function adds the raw injection
exhaustion bound. A negative margin means the proposed schedule
misses even with perfect measurements. With zero measurements no
per-call limit is defined. For multiple outputs, justify the joint
error bound and downstream uses separately. A feasible box does
not establish that a circuit attains it.


- **Job:** Zero-float, zero-`ast.Div` (`int`, `Fraction`, `Decimal`) L-PPM factory hypergraph validator (`extract_factory_hypergraph`), dual-route block packer (`pack_heuristic` + exact HiGHS `pack_exact_milp` under per-cycle `<= k` capacity with interval-coloring slot reuse), host-neutral compiler/pricer (`compile_and_price_hosted_factory`), O(1) closed-form break-even per-PPM error solver (`solve_breakeven_ppm_error`), and multi-stage magic-chain / delivery pricing (`price_delivery_into_stage2`, `compose_two_level_first_stage`, `solve_breakeven_inj_error`, `solve_breakeven_delivery_frontier`, plus provenance/retry/whole-block/causality guards `validate_injection_row`, `validate_injection_attempts`, `effective_factory_footprint`, `validate_chain_causality`).
- **When to reach for it:** Pricing single-stage or two-stage magic-state chains hosted on multi-qubit high-rate blocks (`k > 1`, e.g. BB288 or PP576) with explicit injection and inter-stage delivery fees against matched surface twins, or sweeping counterfactual parallel/multi-block measurement primitives. Use `factory_card_builder.py` for zero-MC certified factory cards and `whatif_cards.py` for card overlays on existing entries.
- **What its output means:** Returns exact integer `w_peak_phys`, `t_run_phys`, primitive `counts`, `ancilla_blocks_added`, `n_decomposed_ppms`, delivery overhead (`deliv_ticks_total`, `deliv_extra_q`, `deliv_mem_windows`), and rational `(p_acc_total, eps_out, qt_per_state, chain_qt_per_out_steady, chain_qt_per_out_discrete)`. Counterfactual F4 rows must be labelled `NON_SEASON_0`; pilot injection rows must be labelled `PILOT_NOT_CERTIFIED`. Refusals (`ValueError`) fire loudly on protocol digest mismatches, extra qubits, overlapping same-cycle PPMs, capacity violations, illegal direct `> m`-block pricing, dropped cross-block delivery fees, half-block amortization under whole-block mode, undercounted injection attempts, causal T-state deficits, and mislabelled pilot rows.
- **Acceptance test:** `PYTHONPATH=tools python3 -m unittest ftqc_cards.priced.factory_hosting_test` (included in `selftest.py`), plus `P1` 122/122 surface parity against `verifier/factory_costs.py` and `P9` single-defect mutation audit.

## Modules

- `surface_card_builder.py`: circuits and cards for rotated surface-code patches, and interfaces between two patches.
- `gross_card_builder.py`: memory and input or output cards for the 144-qubit gross code.
- `factory_card_builder.py`: cards for magic-state factories, without sampling.
- `decoder_launcher.py`: writes a launcher that compiles a card's C++ decoder on first use (needs a compiler).
- `lppm_lifter.py`: rewrites a logical program and its factories onto priced blocks.
- `placement.py`: moves whole qubit lifetimes to a lower-distance surface card.
- `uhr_hybrid_compiler.py`: programs that store idle qubits on a high-rate block, and matching surface-only controls.
- `timeline_relifter.py`: reschedules a lifted program to use fewer standing factories.
- `whatif_cards.py`: prices a program again with chosen card numbers changed.
- `factory_hosting.py`: packs L-PPM factory schedules onto multi-qubit high-rate blocks (heuristic + exact MILP), compiles Season 0 legal and counterfactual multi-block schedules, and solves exact rational break-even per-PPM error.
- `miniature_builders.py`: eight small benchmark programs.
- `reference_decoders/mwpm_decoder.cpp`: C++ matching decoder shipped with surface cards.
- `reference_decoders/run_mwpm.py`: compiles and starts that decoder.
- `selftest.py`: the acceptance battery.

## PP4 Wave 1 Extension: Overrides & Gadget Budget Grids (T8; 2026-12-26)
- **What it does:** `ftqc_cards.priced.factory_hosting.reprice_census_with_overrides` and `evaluate_gadget_budget_grid` re-price a factory census list with host card overrides, selectable surface baseline overrides (using that distance's actual `INJ` footprint when `"INJ"` is present in `baseline_override`), and `(footprint, duration)` break-even grids.
- **Required inputs & self-contained smoke test:** External FH1 census files (`f0_factory_list.json`, `f0_hosts.json`, `f2_packings.json`, `f3_distill_baselines.json`) live outside `bootloops/`. For standalone testing, use the shipped factory record `tools/ftqc_cards/priced/data/T1_15T_1T_d3.json.gz` with `pack_heuristic(hg, k)` and pass `comp_root=data_dir, msd_root=data_dir`. Call signature:
  `reprice_census_with_overrides(label, entries, pack_by_id, distill_by_id, hosts_doc, host_override={...}, baseline_override={...}, baseline_card_id="surface_d19_free_measured", comp_root=..., msd_root=..., run_f4_grid=True, workers=1)`.
- **Important dict-key caveat:** `reprice_factory_row_with_overrides` looks up baseline cards under the fixed keys `hosts["surface_d19"]`, `inj_boxes["surface_d19_inj"]`, and `pack_row["hosts"]["surface_d19"]`; setting `baseline_card_id` alone only updates output metadata. Always pass the replacement baseline primitives in `baseline_override` (including `"INJ"` when changing surface distance).
- **When to reach for it:** Sweeping gadget budgets or comparing against alternative surface baseline distances (`d=11..19`). Zero IEEE-754 floats, zero `ast.Div`.
- **Believe it when:** With empty overrides it reproduces FH1's 122/122 verdicts (`0` mismatches, P14), and `MEM` times 100 flips `f3_meets_eff_meas_target` / legal-win verdicts loudly.

## `free_i10` Gross Card Export (2026-12-26)
- `gross_card_builder.export_gross_card(..., contract="free_i10")` loads the `free/sd-i10` contract and tags the exported card with `contract="free_i10"`.
