# ftqc_compose

Joins operations certified by the other FTQC tools and computes what follows
for the whole: whether each output meets the next input's requirements, and
what failure probability follows under a stated noise law. Every study is one
JSON input to `check`, which writes a receipt that `verify` replays; the
receipt lists the premises it rests on and is marked conditional when it rests
on a quoted theorem, a supplied contract or a declared noise law.

The studies fall into four groups:

- **Composition after He, Nguyen and Pattison**: bad-support families, typed
  contracts, level reduction (with `verified-gadget` discharge) and all-level
  extended-rectangle renormalization with threshold lower bounds.
- **Probability and cost**: local-stochastic and fault-cone tail bounds,
  purification-tree contracts, the closure of a two-level program (whose
  receipt names the Lean theorems behind its probabilistic step), regions of
  several noise rates, schedule volumes, and factory bounds carried into a
  logical T.
- **Surface codes and whole algorithms**: windowed lattice surgery without
  ideal resets between operations (`windowed-cluster`), closed-box surface
  magic factories, and `algorithm-cert`, which puts a physical space-time
  volume and a total error bound in one receipt.
- **Arithmetic case studies**: 512-bit adders and their parts, indexed below.

The [guide](GUIDE.md) describes every study kind, its premises and its limits;
[`../FTQC.md`](../FTQC.md) explains how the tools fit together.

## Quick start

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

The first study checks two nondestructive measurements of logical Z on the
same eight-qubit HGP memory and their composition; the variant `edge-hook`
replays the negative control. The second certifies all-level renormalization
for a Steane Knill-Goto scheme with 15-to-1 distillation.

## Arithmetic case studies

Each page states one result, its scope and its receipt. Most concern the
addition of a public 512-bit addend into a quantum register; error figures
are at independent elementary fault rate 10⁻⁴ unless the page says otherwise.

**Comparisons and whole adders**

- [The 512-bit comparison at a whole-channel tolerance of 10⁻¹⁰](../ftqc_experimental/compose/CUCCARO_COMPARISON.md): the summary table of the adders below against the Cuccaro baseline.
- [Known 512-bit addition in 54 ticks](RUNWAY_ADDER.md): the runway polynomial adder. The [eight-bit carry-output pilot](RUNWAY_ADDER.md#eight-bit-public-addition-with-an-overflow-output) binds two physical tapes to one native encoding. The development profile accepts entrant-defined factorizations on the same encoding.
- [A 264,034-qubit addition of a known 512-bit integer](../ftqc_experimental/compose/POLYNOMIAL_ADDER.md): the earlier polynomial-field adder.
- [Protected addition of a known 512-bit integer](../ftqc_experimental/compose/CRT_ADDER.md): the CRT coset adder.
- [Space–time lower bounds for a surface-code Cuccaro ripple](../ftqc_experimental/compose/CUCCARO_SCREEN.md): the lower bounds the comparison uses.
- [A complete surface-memory Cuccaro adder on two modular shares](../ftqc_experimental/compose/MEASURED_SHARE_ADDER.md), with [a measured Cuccaro circuit for a classical share](../ftqc_experimental/compose/CUCCARO_MEASURED_EVAL.md), [a stored quantum share through a measured 512-bit ripple](../ftqc_experimental/compose/CUCCARO_SHARE_MEMORY.md) and [a fixed phase recovery for a measured additive share](../ftqc_experimental/compose/SHARE_CHANNEL_AUDIT.md).
- [Eight complete 512-bit constant additions on surface patches](../ftqc_experimental/compose/CUCCARO_TOP_SLICE.md) and [sixteen complete 512-bit additions with cyclic four-bit words](../ftqc_experimental/compose/four_root_cyclic.md), with the [four-bit surface-coordinate cell](../ftqc_experimental/compose/CUCCARO_FOUR_ROOT.md) they build on.

**Protected carries**

- [Two consecutive protected carry stages](../ftqc_experimental/compose/CARRY_HANDOFF.md) and [a carry pair with a physical cross-grade Bell relay](../ftqc_experimental/compose/CARRY_RELAY.md).
- [Three consecutive protected carries at 512-bit occupancy](../ftqc_experimental/compose/RAIL_WINDOW_SHIFT.md) (rail-window shift).
- [Returning the protected pair's outgoing carry to its input encoding](../ftqc_experimental/compose/GRADED_CARRY_REENTRY.md).

**Packed BCH memory**

- [Three carries with a protected fetch from packed BCH memory](../ftqc_experimental/compose/PACKED_FETCH.md).
- [Packed x₃ fetch, carries and writeback under one physical noise model](../ftqc_experimental/compose/PACKED_WRITEBACK.md).
- [Four forward carries with a packed x₃ sum](../ftqc_experimental/compose/PACKED_FOUR_WINDOW.md).

**Surface-patch Toffolis and the Cuccaro ripple**

- [A protected Toffoli on three surface-patch registers](../ftqc_experimental/compose/surface_universal.md).
- [Two surface-patch Toffolis with active carry checks](../ftqc_experimental/compose/PROTECTED_PAIR.md), with an [independent check of the native two-carry channel](../ftqc_experimental/compose/active_cut_pair_audit.md).
- [Crossing the top of the surface-patch Cuccaro ripple](../ftqc_experimental/compose/PROTECTED_PAIR_TURN.md), [a reverse Cuccaro sum with two correlated gauge registers](../ftqc_experimental/compose/PROTECTED_PAIR_SUBSYSTEM.md), [the reverse Toffoli on the shared Cuccaro carry](../ftqc_experimental/compose/PROTECTED_REVERSE.md) and [the logical state after reversing the first carry](../ftqc_experimental/compose/REVERSE_SHARED_AUDIT.md).
- [Three forward Cuccaro carries with concurrent active protection](../ftqc_experimental/compose/PROTECTED_FORWARD_THREE.md).
- [Two protected non-Clifford gates between physical CNOTs](../ftqc_experimental/compose/CUCCARO_CONTROL_TAIL.md), [Hadamard consumers on two installed surface-code tapes](../ftqc_experimental/compose/CUCCARO_CLIFFORD_JOIN.md) and [the physical first step of Reed–Muller code re-entry after T and H](../ftqc_experimental/compose/CUCCARO_GAUGE.md).
- [Physical limits on returning a dual carry to an ordinary control](../ftqc_experimental/compose/CUCCARO_ROLE_BOUNDS.md).
- [Two surface-code carry gates with a complete physical role conversion](../ftqc_experimental/compose/CUCCARO_SIX_PIVOTS.md).
- [Active surface checks during two carry gates and their physical handoff](../ftqc_experimental/compose/ACTIVE_SIX.md), [three successive surface-patch Toffolis with two active handoffs](../ftqc_experimental/compose/ACTIVE_SIX_THREE.md) and [a fixed-column product ladder needs exponentially many surface patches](../ftqc_experimental/compose/ACTIVE_SIX_WIDTH.md).
- [The carry has a four-location logical at a monitored arithmetic cut](../ftqc_experimental/compose/active_cut.md) and [cold distributed gauge measurements between consecutive Toffolis](../ftqc_experimental/compose/active_cut_cat.md).

**Memory and the midpoint**

- [An actively protected surface-patch register bank](../ftqc_experimental/compose/CUCCARO_MEMORY.md).
- [A phase test on the live Cuccaro carries](../ftqc_experimental/compose/CUCCARO_MIDPOINT.md) and [one carry circuit for every public addend](../ftqc_experimental/compose/CUCCARO_PUBLIC_FRAME.md).
- [A passive input cannot survive the serial native 512-bit forward ripple](../ftqc_experimental/compose/cuccaro_uniform_passive.md) and [active storage followed by a physical top-sum CNOT](../ftqc_experimental/compose/cuccaro_uniform_storage.md).

The logical approximation budget of the Fourier adder is in
[`../ftqc_uncompute/FOURIER_ADD.md`](../ftqc_uncompute/FOURIER_ADD.md).

**Concatenated 2D-Grid Surface Storage (`concat-2d-grid-1`)**

- [Stitched Surface, Surface-Hamming, and 2D-Yoked cold storage](GUIDE.md#concatenated-2d-grid-surface-codes-concat-2d-grid-1): `stitched_surface.py`, `surface_hamming.py`, `yoked_surface.py`, `concat_2d_grid.py`, and adversarial controls `C61`–`C68` (`test_concat_2d_grid_controls.py`), running in unified `6`-tick/round physical ticks (`R1` + `R2`).
