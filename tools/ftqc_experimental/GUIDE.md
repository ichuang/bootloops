# ftqc_experimental: finished experiments

## What it does

Holds experiments and one-off studies that no verifier uses, so that their results can be repeated. Each
folder holds what used to sit in the package of the same name: `compose/` came from `ftqc_compose`, and so
on. Tests, notes and data files sit beside the module.

## When to use it

Use it to repeat or cite one of these studies. For a new result, start from the core packages in
[FTQC.md](../FTQC.md). A module moves back to a core package if a verifier ever needs it.

```sh
PYTHONPATH=tools python3 -m unittest discover -s tools/ftqc_experimental -t tools
```

## What the output means

Most modules print one study's result as JSON. Ten study kinds are listed in `studies.py`;
`python3 -m ftqc_compose` accepts them, and their receipts also record the hash of this package. Old import
names still work.

## Before you believe it

- A study says what was found for one construction, at the noise values it names. It is not a general bound.
- Nothing outside this package may import it. `ftqc/test_layers.py` checks imports; the study kinds are the
  one exception, and they are looked up by name in `ftqc/services.py`.

## Modules

- `codes/concatenated_idle.py`: idle cost of BCH memory over an interval, optionally with five-qubit inner blocks
- `compose/active_cut.py`: a decoder-independent moving-carry obstruction in the actively monitored two-Toffoli circuit.
- `compose/active_cut_cat.py`: distributed cold-cat gauge measurement between two surface-based carry gates.
- `compose/active_cut_pair_audit.py`: independent native-carry-pair audit using exact CCZ Walsh spectra and rank recurrences.
- `compose/active_cut_slice_audit.py`: independent signed-operation and probability audit for the 512-bit top-slice commands.
- `compose/active_six.py`: syndrome checks of six-qubit plaquettes run during two carry gates.
- `compose/active_six_subsystem_audit.py`: independent exhaustive tests of the joint high-to-low reverse-sum encoding.
- `compose/active_six_three.py`: three consecutive carry gates on surface patches with two active handoffs.
- `compose/active_six_width.py`: a column-count lower bound for an entire ripple built from pointwise CSS carries.
- `compose/carry_comparison.py`: price and certify both two-stage implementations at the same live workload width.
- `compose/carry_handoff.py`: replay a protected carry pair without inserting recovery at its internal cut.
- `compose/carry_relay.py`: carry pair followed by an online degree-changing Bell transfer.
- `compose/compare_autdec.py`: optional comparison of two decoders on the same faults (needs AutDEC).
- `compose/compare_bicycle_compiler.py`: optional run of an external gross-code compiler (needs Qiskit).
- `compose/crt_adder.py`: physical end-to-end certificate for a known addend in a fixed CRT coset code.
- `compose/cuccaro_carry_cut.py`: test a systematic carry decode/re-encode against the complete Cuccaro increment.
- `compose/cuccaro_clifford_join.py`: one-shot study receipt for two physical surface-gadget Hadamard consumers.
- `compose/cuccaro_control_tail.py`: joint circuit certificate for the last four gates of the seven-T Toffoli.
- `compose/cuccaro_four_root.py`: a constant-specialized four-bit carry circuit on surface corners with a cold work qubit.
- `compose/cuccaro_gauge.py`: first measurement-free gauge pivot on dual RM15 over physical dual d3 patches.
- `compose/cuccaro_measured_eval.py`: a physical Cuccaro evaluation on reliable classical input and output records.
- `compose/cuccaro_measured_share.py`: uniform single- and two-call encoded channels for a measured-share surface Cuccaro.
- `compose/cuccaro_memory.py`: finite arbitrary-input memory bound for repeated six-tick rotated-patch rounds.
- `compose/cuccaro_midpoint.py`: resource floor from logical phase ambiguity at the forward MAJ checkpoint.
- `compose/cuccaro_public_frame.py`: compile a public constant into the end gates of one fixed Cuccaro carry path.
- `compose/cuccaro_reverse.py`: lower bound from reversible MAJ/UMA order, allowing native Toffolis and mixed patches.
- `compose/cuccaro_reversible_degrees.py`: grade requirements for the unchanged product encodings in reversible MAJ/UMA.
- `compose/cuccaro_role_bounds.py`: exact distance, circuit-depth, and information bounds for RM carry-role re-entry.
- `compose/cuccaro_runway.py`: compare a replayed radix polynomial circuit with two certified Cuccaro resource floors.
- `compose/cuccaro_screen.py`: necessary resources for uniform-distance rotated-patch ripple schedules.
- `compose/cuccaro_share_memory.py`: surface memory and physical I/O for a measured cyclic share of a quantum word.
- `compose/cuccaro_six_pivots.py`: complete physical role conversion between two Toffoli gates.
- `compose/cuccaro_top_slice.py`: end-to-end constant-specialized Cuccaro addition on the top three of 512 input bits.
- `compose/cuccaro_uniform_passive.py`: a broadcast-channel obstruction to an unprotected input during serial carries.
- `compose/cuccaro_uniform_storage.py`: exact short memory witnesses for distance-three surface leaves and a noisy CNOT join.
- `compose/forward_four_interface.py`: two exact interface witnesses for appending a fourth monitored surface carry.
- `compose/forward_three_audit.py`: audit both active monitors and the all-orders risk of three forward carries.
- `compose/four_root_audit.py`: signed independent check of the four-bit surface sum and its causal cones.
- `compose/four_root_cyclic.py`: protect four-bit surface carry cells with a quantum Shor code over the cyclic alphabet.
- `compose/four_root_input_audit.py`: independent physical-cone and coherent-gauge audit for sixteen public shifts.
- `compose/golay_addressed_carry.py`: runs addressed carry instructions as Golay-block Toffolis.
- `compose/golay_carry_repair.py`: install a Golay carry circuit and exhibit the information loss of its parity bus.
- `compose/golay_clocked.py`: clocked Steane correction for the signed positive single-level Golay ports.
- `compose/golay_injection_frame.py`: transport an arbitrary Pauli on a prepared, otherwise ideal Golay CCZ source.
- `compose/golay_resource_repair.py`: physical Golay CCZ preparation and injection with a noisy offline parity source.
- `compose/graded_carry_reentry.py`: exact syndrome conversion for the actual grade-six to grade-two pair interface.
- `compose/grid_carry_cycles.py`: alternative physical memory schedule for the ordinary-patch carry grid.
- `compose/grid_carry_repair.py`: compile pilot arithmetic on ordinary rotated patches and audit its live storage.
- `compose/measured_share_ledger_audit.py`: independent composition of the continuous surface-memory and voted-share costs.
- `compose/packed_fetch.py`: end-to-end physical bound for a named packed-memory fetch and its carry consumer.
- `compose/packed_four_window.py`: four joined forward carries and a packed sum, with physically prepared buses.
- `compose/packed_writeback.py`: joined packed BCH fetch, three forward carries and selective slot-3 writeback.
- `compose/polynomial_adder.py`: protected complete constant addition with polynomial field digits on two-pass meshes.
- `compose/protected_forward_three.py`: three surface carry stages with the second active check concurrent with the third gate.
- `compose/protected_pair.py`: two surface-patch Toffolis with active carry checks and graded outer codes.
- `compose/protected_pair_subsystem.py`: the first reverse Cuccaro sum enters a joint graded CSS output code.
- `compose/protected_pair_turn.py`: a physical top-bit CNOT between the forward and reverse carry Toffolis.
- `compose/protected_reverse.py`: certify the reverse Toffoli on the shared carry and sum at a Cuccaro midpoint.
- `compose/rail_window_shift.py`: bind three physical carries, their receiving data port, and the reserved workload.
- `compose/reverse_shared_audit.py`: independent computational-column audit for the shared-gauge reverse CCX.
- `compose/reverse_shared_noise_audit.py`: independent signed-Walsh fault audit for the physical reverse CCX.
- `compose/share_channel_audit.py`: exact signed-column audit of public addition by measuring one additive share.
- `compose/standard_decode_grid.py`: compile a CSS decode/compute/encode grid baseline and prove its information-loss floor.
- `compose/surface_universal.py`: nearest-neighbour Toffoli on three surface-patch registers.
- `compose/surface_universal_check.py`: independent phase-polynomial and CSS-coset check of the surface Toffoli leaf.
- `decoders/carry_readout.py`: gate-level circuit for a destructive logical readout
- `decoders/character_basis.py`: recovery of linear functions of endpoint Pauli errors
- `decoders/rail_shift_bound.py`: fault cones and terminal recovery for rail windows
- `decoders/transported_golay.py`: terminal decoding of a whole Golay tape
- `decoders/window_margin.py`: margin bound for concatenated Golay windows
- `extractors/ion_decoder.py`: syndrome differences and a BP+OSD decoder for published trapped-ion circuits.
- `extractors/surgery_ion.py`: replays a published trapped-ion circuit and its shot histograms.
- `gadgets/bch_fetch_tape.py`: physical fetch from 63 BCH coordinates into a separate bank.
- `gadgets/bch_fused.py`: one physical transfer that does both Pauli operators of a packed BCH sum update.
- `gadgets/bch_writeback.py`: nearest-neighbour update of a packed slot from a live rail carry.
- `gadgets/carry_tape.py`: a five-site tape for two consecutive carry updates by constant bits.
- `gadgets/crt_audit.py`: replays every distinct digit rotation of a fixed CRT adder. Also a command.
- `gadgets/crt_rotation.py`: routes a cyclic shift of a one-hot register on a square grid.
- `gadgets/folded_rail_shift.py`: carry transfer by exchanging a folded rail parity with a binary port.
- `gadgets/graded_teleport.py`: Bell teleportation between code grades on separate three-site lines.
- `gadgets/packed_four_window.py`: four arithmetic carries with a BCH sum in an eight-bit receiving bank.
- `gadgets/packed_fourth.py`: physical fourth-carry circuit and a single fault that breaks it.
- `gadgets/polynomial_route_audit.py`: replays every shift of a polynomial CRT adder on its meshes. Also a command.
- `gadgets/rail_shift_tape.py`: loads a separate receiving rail window and performs its carry.
- `studies.py`: Compose study kinds that belong to an experiment; `ftqc_compose` asks for them through `ftqc.hooks`
- `uncompute/carry_workload.py`: clean constant addition and a degree check for a Reed-Muller ripple adder.
- `uncompute/crt_coset.py`: error bound for modular addition in a fixed CRT coset encoding.
- `uncompute/rail_shift.py`: checks the signed logical columns of the two-window carry circuit.
