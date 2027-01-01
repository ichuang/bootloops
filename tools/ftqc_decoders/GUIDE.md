# ftqc_decoders guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc_decoders` measures what a decoder really corrects. A decoder that runs in polynomial time can fail on
fewer faults than half the distance. The package has its own decoders in exact arithmetic (belief propagation
with ordered or localized post-processing, relay belief propagation, union-find, matching, small-set flip, and
others) and answers these questions about them:

- Does this decoder correct every fault set up to weight R? (`certify-radius`)
- Is there a light fault set that it gets wrong? (`trapping-set`)
- What is an upper bound on the logical error rate at physical rate p? (`enclose`)
- What does it do with these particular faults? (`decode`)

It also reads and writes Stim `.dem` files, and it checks the corrections returned by external decoders.

## When to use it

- An argument needs a decoder that corrects all faults up to some weight.
- You need a logical error bound for a memory. Use `matching_peierls` when each fault flips at most two
  detectors, as in surface codes. Use `cluster_cert` for qLDPC codes. Use `exact_eigenvalue` when there are at
  most about sixteen detectors.

Use another package for these cases:

- The distance of a code: `ftqc_codes`. The distance of a circuit: `ftqc_faults` or `ftqc_distance`.
- A code that is not CSS, or a rate near one half where `cluster_cert` gives nothing useful: `ftqc_non_css`.
- The error of a whole algorithm or of surgery windows: `ftqc_compose`, which calls the bounds here.
- Large Monte Carlo runs: export with `convert-dem` and sample elsewhere.

## What the output means

A radius counts fault mechanisms. Rates are probabilities for the whole problem that was given, for example one
Pauli sector of a memory over all its rounds. They are not per round unless the problem is one round. `exact_eigenvalue` and
`enclose_linked_cluster` treat one observable parity. `ler_lo` and
`ler_hi` are decimal strings rounded outward, so the true value lies between them if the stated assumptions hold.

Values of `status`:

- `proved`: every case was checked, or the bound was derived.
- `counterexample`: a fault set within the radius is decoded wrongly. It is listed.
- `budget_reached`: the search stopped early. `holds_through` says how far it got.
- `trapping_set_found` or `no_failure_found`: the result of a targeted search. The second is not a proof.

A bound of 1, or `subthreshold_condition_met: false`, means that the method says nothing at this p. It does not
mean that the code is bad.

Exit codes: 0 done, 1 for a radius counterexample or a decode that does not converge, 2 for `REFUSED:` with a
code in brackets. `trapping-set` and `enclose` exit 0 whatever they find, and `certify-radius` exits 0 on
`budget_reached`, so read the output. Common refusals: `FLOAT-INPUT-REFUSED`, `NON-LOCAL-DECODER-REFUSED`,
`NON-GRAPHLIKE-MECHANISM`, `BACKEND-NOT-INSTALLED`, `CADICAL-NOT-FOUND`, and `RECEIPT-REPLAY-MISMATCH` from
`verify`. A study file that does not exist ends in a Python traceback.

## Before you believe it

The distance-3 toric code is small enough for an exact answer, and the bound must lie above it:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
python3 -m ftqc_decoders check tools/ftqc_decoders/examples/toric3_exact_eigenvalue.json -o "$out/exact.json"
python3 -m ftqc_decoders enclose --code toric:3 --mode matching_peierls --p 1/100 -o "$out/bound.json"
grep '"ler_hi"' "$out/exact.json" "$out/bound.json"
```

The exact flip probability at p = 1/100 is about 0.00107, and the bound is about 0.0174.

BP+OSD of order 2 corrects every pair of errors on the Golay code but not every triple. The first command must
exit 0 and the second must exit 1:

```sh
python3 -m ftqc_decoders certify-radius --code golay --decoder bp_osd --osd-order 2 --radius 2 -o "$out/r2.json"
python3 -m ftqc_decoders certify-radius --code golay --decoder bp_osd --osd-order 2 --radius 3 -o "$out/r3.json"
python3 -m ftqc_decoders verify "$out/r2.json"
```

`verify` runs the whole study again and compares. That shows that the result is reproducible. It is not a second
method. For a second method, compare a bound with `exact_eigenvalue` on a small case, as above, and run the
self-test, which does this and also plants defects:

```sh
python3 tools/ftqc_decoders/selftest.py
```

Always name the mode in `enclose`. The default mode is `peierls_cluster`, which takes its `--radius` as an
unchecked assumption. `cluster_cert` checks the radius itself.

## Experimental Frontier CLI

From the repository root, set `PYTHONPATH=tools` and run
`python3 -m ftqc_decoders frontier INPUT.json [--arm fr_plain] [--precision BITS]`.
For example, the input may be
`{"columns": [[1, 1, "1/4"], [1, 0, "1/8"]], "detector_count": 1, "observable_count": 1, "syndrome": 1}`.
Supply masks and counts as integers and exact priors as strings. Optional `--binary`, `--bp-binary` and `--transfer-binary` select native executables.
Use `fr_exact` for an unpruned rational sweep on small inputs. The `fr_plain`
arm scores residual checks separately. The `fr_guided_single` arm uses BP
messages from outside each block. The `fr_guided` arm also uses a helper
sector and can exit on a confident BP decision. It requires a verified split.
A sweep encloses the joint mass of the retained paths under the indicated
model. Pruning can remove the true winner. A settled interval only resolves
the retained ranking. A BP exit carries no class-mass certificate. Arb
escalation requires python-flint or a FLINT-enabled native binary. Native
sum-product BP requires FLINT as well. `make -C tools/ftqc_decoders/accel frontier-test` discovers the
Frontier battery; native test coverage requires `GFI_BINARY`, `GFI_BP`,
`GFI_TRANSFER` and python-flint linked to the same FLINT version.

The GFI surgery benchmark used 100,000 fresh shots on the 12-step gross
X1 circuit at physical error probability 0.003. Single guidance failed
584 times, full guidance 184 times and stock Relay 989 times. Full
guidance took 11.765 seconds per shot versus 0.293 for stock Relay on
the same host. The ratio from unrounded totals was 40.21, missing the
target of parity. Frontier timing excludes construction. Relay timing
includes batch process startup and I/O. These measurements at Frontier
revision `baa4c35` are specific to this circuit, machine and configuration.
The decoder accepts at most 64 observable bits. Avoid truncating wider
logical labels, since that can hide errors.

The initial sweep keeps at most 8192 states within 13 natural-log units
of the best score. An empty result in both directions triggers a wider
window of 22 and doubles the cap after truncation. The score uses
integer log units of 2^-16. A key consists of the residual syndrome
and accumulated logical label. Both directions combine by maximum
for each label. A tie between lower bounds goes to the smaller label.
Our choices for unresolved details include a deterministic block
partition of at most four checks, ascending parent traversal and
63-bit outward endpoints. Intervals for a model conditioned using BP
refer only to that model. Consult `settled` before interpreting a
prediction. The Python Arb backend changes the FLINT precision context,
so use independent processes for parallel decoding.


## Experimental Ranger two-pass decoder

Ranger is an opt-in, two-pass driver for one observable-relevant sector. It
runs the `dmem_relay_px1` hybrid decoder on every syndrome, applies a frozen
integer tree to PX1 trace features, and calls guided Frontier for flagged
shots. PX1 keeps its configured Tesseract window. Ranger is not enabled by
installing the package or by selecting an ordinary PX1 preset.

For a flagged shot, Ranger validates the projected PX1 correction and the
Frontier witness against the projected syndrome and raw observable label.
In `cost` mode it accepts a witness only when its integer cost is strictly
lower than PX1's. In `mass` mode it accepts only when the proposal's retained
scored-class lower bound exceeds the base class's retained upper bound. The
mass comparison sums the reported raw-class intervals after applying
`combinations`, and uses the maximum of the two sweep-direction bounds.
Absent retained classes contribute zero; overlapping intervals reject. A
BP exit supplies no retained-mass comparison. These bounds describe only
retained paths in the chosen model and do not bound discarded paths or prove
that the proposal is the most probable class. `mass` mode is not a
verified-lower-cost proposal rule.

The driver currently requires one linked observable sector and matching
projected columns. It raises an error if PX1 enters its unprojected backup;
it does not silently substitute a projected correction. The cost check is
for PX1's projected model, not an optimality certificate for the full detector
error model. A malformed proposal is rejected and recorded as `invalid`; an
unsupported setup or missing native transport is an error. `unsettled` is a
Frontier margin diagnostic; it does not change arbitration and is `null` for
BP exits. Ranger does not issue a certified price card or a general accuracy,
latency, or logical-error guarantee.

### Build and invoke

Build the instrumented hybrid decoder and Frontier executables from the same
checkout. The optional `frontier_witness` target requires FLINT 3 through
`pkg-config`; `frontier_bp` and `frontier_transfer` supply the other native
Frontier operations. The normal `all` target is unchanged.

```sh
make -C tools/ftqc_decoders/accel hybrid_card_decoder frontier_witness frontier_bp frontier_transfer
PYTHONPATH=tools python3 -m ftqc_decoders.ranger INPUT.json \
  --hybrid tools/ftqc_decoders/accel/hybrid_card_decoder --card CARD.json \
  --witness tools/ftqc_decoders/accel/frontier_witness \
  --bp tools/ftqc_decoders/accel/frontier_bp \
  --transfer tools/ftqc_decoders/accel/frontier_transfer --mode cost > OUTPUT.json
```

Use `--mode mass` to request retained-mass arbitration; `cost` is the CLI
default. `INPUT.json` is an object with these required fields:

```json
{
  "detectors": 2,
  "observables": 1,
  "columns": [[1, 1, 1, 100], [2, 0, 1, 200]],
  "syndromes": [1, 2],
  "combinations": [[0]],
  "projection": {"detectors": [0, 1], "mechanisms": [[4595120, [0], 1], [5293305, [1], 0]]}
}
```

This illustrates the shape only; use a card, projection and native executables
constructed for the same detector model. Each `columns` row is
`[detector_mask, raw_observable_mask, prior_numerator, prior_denominator]`,
with integer masks and an exact rational prior. Counts and syndrome bitmasks
are nonnegative integers. Each `combinations` row lists raw observable bit
indices XORed to produce one scored bit. `projection.detectors` lists original
detector indices, and each projected `mechanisms` row is
`[integer_cost, projected_detector_indices, raw_observable_mask]`, where the
indices refer to positions in that detector list. Supply the actual PX1
projected columns and integer costs, in PX1's order, for the exact card and
build. The driver checks the projection against Frontier's linked model, but
it does not construct or authenticate the projection from the card. A general
projection-export command is not part of this interface. Do not substitute
full-model columns, floating-point costs, or a different projection.

The JSON output has `mode`, `shots`, and `invalid` (the number of rejected
invalid proposals). Each shot includes `base_prediction`, `prediction`,
`flag`, `proposal` (raw label or `null`), `accepted`, `invalid`, `unsettled`,
`base_ns` and `ranger_ns`. Flagged shots also report `base_cost`, `stage`
and `proposal_cost` (or `null` for an invalid witness). Timings are per-shot
instrumentation and do not include all process startup, input/output and
batch overhead; measure the full driver separately for end-to-end comparison.
The programmatic `run(..., force=False)` and `run(..., force=True)` options
are controls; the CLI uses the frozen trigger.

## Usage

KIND: package (Python standard library for the default tier; no
floating-point literals in the Python modules; the optional C++ card decoder uses floating point). Decoders: `bp_osd.py` (BP+OSD and BP+LSD),
`relay_bp.py`, `union_find.py`, `mwpm.py`, `ssf_metacheck.py`,
`tanner_local.py`, `sat_mwd.py`. Certificates and bounds:
`effective_distance.py`, `enclosures.py`, `web_series.py`, `linked_cluster.py`,
`matching_peierls.py`, `cluster_cert.py`, `local_cluster_decoders.py`,
`hypergraph_peierls.py`, `lp_schedules.py` (2BGA, cyclic/group LP, CPM-PP, and APM-CRT schedules), `orbit_pilot.py`, `decimal_bounds.py`. Interchange:
`dem.py`, `adapters/` (Stim/sinter and external decoders). Two-stage decoding: `two_stage.py`,
`open_ilp.py`, `hgp_benchmarks.py`. Models with hyperedges: `stitched_peierls.py`. Graded carries and
symbols: `carry_bound.py`, `carry_readout.py`, `character_basis.py`, `polynomial_symbols.py`,
`rail_shift_bound.py`, `runway_symbols.py`, `transported_golay.py`, `window_margin.py`. Bridges to the
other tools: `bridges.py`, `surface_memory.py`, `surgery_signatures.py`,
`automorphisms.py`, `staged.py`. `certify.py`, `cli.py`, `selftest.py`,
`examples/`. Optional: `stim`, `sinter`, `tesseract-decoder`, `pymatching`,
`ldpc`, `chromobius`, `cadical`, each probed at run time. Battery class:
selftest.

### PURPOSE

Code distance and circuit distance describe what an exponential-time
minimum-weight decoder or postselection achieves. A real fault-tolerance
scheme uses a polynomial-time decoder, which can fail on patterns well below
half the distance. This package checks concrete decoders and writes
`ftqc_decoders-receipt-1` receipts:

- **Decoders in exact arithmetic**: BP with normalized min-sum on scaled
  integers or sum-product on rationals, followed by OSD (orders 0 and CS(w)) or
  by localized statistics decoding (LSD); disordered-memory Relay-BP;
  half-edge Union-Find and BeliefFind; Edmonds Blossom matching with exact
  rational duals and an LP optimality check; small-set-flip and two-stage
  metacheck repair for single-shot codes and surgery; local decoding for
  quantum Tanner codes; a SAT minimum-weight decoder whose optimality proof is
  re-checked with the LRAT checker of `ftqc_codes`.
- **Radius certificates** (`certify-radius`): every pattern up to weight R is
  decoded and checked; the first failure, if any, is returned as a witness.
- **Trapping-set witnesses** (`trapping-set`): targeted probes (split
  stabilizer supports, logical midpoints) that find patterns a decoder fails
  on, and comparisons showing which other decoders correct them.
- **Logical-error enclosures** (`enclose` and study kinds): exact weight
  shells, sampled weight shells, the exact eigenvalue of small problems, a
  two-sided linked-cluster enclosure, and two bounds to all orders:
  `matching_peierls` for graphlike circuits such as surface-code memory and
  `cluster_cert` for qLDPC codes under a provably local decoder. All are
  rounded outward and labelled analytical or empirical. The older
  connected-cluster bound (`peierls_cluster`) takes its cluster radius as an
  unverified input; `cluster_cert` replaces it.
- **Interchange**: a Stim `.dem` parser and writer, a `sinter` decoder class,
  and wrappers that run Tesseract, PyMatching, ldpc and Chromobius and audit
  every returned correction against the syndrome.
- **Bridges**: procedural decoders for `ftqc_gadgets` where lookup tables are
  too large, decoding of `ftqc_extractors` gross-code probes and surgery
  metachecks, single-fault decoding of surface-code memory, decoder-latency
  estimates for `ftqc_uncompute`, automorphism ensembles from verified code
  actions, and the terminal recovery table of the staged pieceable CCZ.

### SCOPE

Static codes (one Pauli sector at a time), detector error models, scheduled
surface-code memory circuits projected onto one Pauli sector, and qLDPC
memory circuits in one basis, with independent mechanisms of given priors
or, for the two Peierls bounds, local-stochastic noise. Surgery across
windows is priced in `ftqc_compose` (`windowed-cluster`), which calls these
bounds. Radius certificates are exhaustive at the
stated radius. Enclosures hold under the assumptions they print.

### USE-WHEN

- A proof needs a polynomial-time decoder to correct every pattern up to some
  radius, or a witness that it does not.
- `ftqc_gadgets` must analyse a code whose syndrome table is too large
  (`qr:47`, BCH, BB72).
- An external decoder's output should be audited before it is trusted.
- A logical error rate must be bounded to all orders: a surface-code or other
  graphlike memory (`matching_peierls`), a qLDPC block or circuit under a
  local decoder (`cluster_cert`), or a problem with at most about twenty
  detectors (`exact_eigenvalue`).

### NOT-FOR

- Distance proofs: use `ftqc_codes`, `ftqc_faults` or `ftqc_extractors`.
- Monte Carlo threshold sweeps: export `.dem` (`convert-dem`) or use the
  sinter decoder class in an environment with the decoders installed.

### INVOKE

From the BootLoops root with `export PYTHONPATH="$PWD/tools"`:

    out=$(mktemp -d)
    python3 -m ftqc_decoders certify-radius --code golay --decoder bp_osd --osd-order 2 --radius 2 -o "$out/r.json"
    python3 -m ftqc_decoders trapping-set --code bb144 --decoder bp_only --compare relay_bp,bp_lsd,bp_osd -o "$out/ts.json"
    python3 -m ftqc_decoders enclose --code surface:13,13,Z --mode matching_peierls --p 1/10000
    python3 -m ftqc_decoders enclose --code bb72 --sector Z --mode cluster_cert --p 1/10000 --radius 2 --max-weight 2
    python3 -m ftqc_decoders enclose --code bb144 --mode peierls_cluster --p 1/10000 --radius 5
    python3 -m ftqc_decoders check tools/ftqc_decoders/examples/bb72_trapping_set.json -o "$out/receipt.json"
    python3 -m ftqc_decoders verify "$out/receipt.json"
    python3 -m ftqc_decoders decode --code bb72 --faults 2,19 --decoder bp_osd
    python3 -m ftqc_decoders decode --code bb72 --faults 2,19 --decoder external:tesseract    # needs stim and tesseract-decoder, else refused
    python3 -m ftqc_decoders convert-dem --code bb144 -o "$out/bb144.dem"
    python3 -m ftqc_decoders backends
    python3 -m ftqc_decoders.surface_memory --distance 3 --rounds 3 --basis Z

`--code` accepts a named code from `ftqc_codes` (`steane`, `golay`, `qr:47`,
`bb72`, ...), `toric:L`, `repetition:d`, a `.dem` file, or
`surface:d[,rounds[,basis[,bad]]]` for a scheduled surface-code memory. The
meaning of `enclose --radius` depends on the mode: for `cluster_cert` it is the
detector range of a localized BP+OSD-2 decoder and `--max-weight` is the largest
cluster enumerated; for `peierls_cluster` it is the assumed cluster radius; for
the shell modes it is the verified radius; `matching_peierls` ignores it. The
first two `enclose` lines take about 4 s and 2 s; the third is the older,
unverified bound (see FOOTGUNS).

Exit codes: 0 proved or verified, and also a `trapping-set` run that finds a
witness (read `status`); 1 a radius counterexample or a decode that does not
converge; 2 refusal: malformed or floating-point input, a receipt that does
not replay, a missing optional backend (`CADICAL-NOT-FOUND`), a non-local
decoder given to `cluster_cert` (`NON-LOCAL-DECODER-REFUSED`), a non-graphlike
problem given to `matching_peierls` (`NON-GRAPHLIKE-MECHANISM`).

### INPUTS

A study is a JSON object with `study`, `problem`, usually `decoder` and
`physical_p`, and study-specific fields. Probabilities are exact strings such
as `"1/10000"`; floating-point numbers are refused.

- Study kinds: `decode`, `certify_radius`, `trapping_set`,
  `enclose_exact_shells`, `enclose_stratified_shells`,
  `enclose_peierls_cluster`, `exact_eigenvalue`, `enclose_linked_cluster`,
  `matching_peierls`, `cluster_cert`, `hypergraph_peierls`, `metacheck_decode`,
  `reaction_latency`.
- Problem kinds: `css_code` (any named `ftqc_codes` code, with `sector`),
  `bb72` and `bb144` (shortcuts), `repetition`, `toric`, `stim_dem`,
  `matrices`, `surface_memory` (`distance`, `rounds`, `basis`, `bad`),
  `qldpc_memory` (`code`, `rounds`, `basis`, `flagged`, `bad_hook`),
  `hgp_capacity`, `hgp_phenom`, `extractor_gross_probe`, `surgery_cone`.
- Decoders are named by string (`bp_osd`, `bp_lsd`, `relay_bp`, `union_find`,
  `belief_find`, `mwpm`, `ssf`, `sat_mwd`, `external:NAME`) or by an object
  such as `{"algorithm": "localized", "base": ..., "detector_range": r}` or
  `{"algorithm": "automorphism_ensemble", ...}`.
- `noise` (the two Peierls bounds): `depolarizing` (independent faults) or
  `local-stochastic`; `adversarial-pauli` is also accepted.

### OUTPUTS

Receipts with the study, the decoder configuration, `status` (`proved`,
`counterexample`, `trapping_set_found`, ...), `holds_through`, witnesses as
fault-mechanism lists with the decoder's output and the flipped observables,
and for enclosures `ler_lo`, `ler_hi`, the assumption text and the plain union
bound for comparison. `matching_peierls` adds `d_circ`, `witness_d_circ`,
`l_exact`, `rho_ub` and `subthreshold_condition_met`; `cluster_cert` adds
`certified_component_radius`, `failing_counts_by_size`, `first_failure`,
`interaction_degree`, `certified_threshold_p` and
`asymptotic_subthreshold_at_p`. Both give `ler_hi_exact` as a fraction.
`ftqc_decoders-receipt-1` receipts carry a deterministic `bootloops` provenance
block (`verify_receipt` ignores `bootloops` for backward compatibility).

### GATES

`python3 tools/ftqc_decoders/selftest.py` runs 19 legs in about 8 s on a laptop.
The registered battery then runs 17 unit-test modules, `ftqc_decoders.test_automorphisms`
among them (90 tests, about 40 s). `test_cpp_accel` is separate: it needs a C++ compiler and
takes about 100 s.

- `L0` no floats or complex numbers in the package; disjoint lineage of
  `mwpm.py`.
- `L1` `.dem` round trip (`repeat`, `shift_detectors`); Blossom against a
  bitmask dynamic program and LP duality on repetition, toric 4×4 and 30
  random odd-blossom graphs.
- `L2` the BP family, OSD-CS(2), BP+LSD and Relay-BP on Steane, Golay,
  QR-47, BB72 and BB144.
- `L3` Union-Find, BeliefFind, SSF, surgery metachecks from
  `ftqc_extractors`, SAT minimum-weight decoding.
- `L4` the BB144 trapping set; the Golay OSD-1 versus OSD-2 witness.
- `L5` outward rounding, exact shells, the Peierls bound, sampled shells, the
  gadget bridge, all examples, optional live external decoders.
- `L6` quantum Tanner radius-1 certificates and single-shot rounds; sparse
  handoff on PP256 and APM1152.
- `surface_memory` both hook orders of a distance-3 surface-code memory
  replayed against sector matching in X and Z.
- `L7` `matching_peierls`: the bound on `toric:3` lies above the exact
  eigenvalue; the bad hook order drops d_circ from 3 to 2; BB72 is refused as
  non-graphlike and a forged spectral-radius witness is refused.
- `L8` `cluster_cert`: the bound on Steane lies above the exact eigenvalue;
  sharded and single-process BB18 runs agree; a global `bp_osd` and a forged
  symmetry permutation are refused.
- `L9`–`L15` weighted tail witnesses and parallel schedules, the ideal-decoder
  bound, symmetric local decoders, heterogeneous polynomials, depth-4 shards,
  five-rate noise, and regressions for three fixed defects.
- `N1–N6` floats, invalid metachecks, non-graphlike matching, forged LRAT
  proofs and tampered receipts are refused.
- `M1–M4` mutations in `bp_osd.py`, `union_find.py`, `mwpm.py` and
  `decimal_bounds.py` are caught.

### FOOTGUNS

- **The older connected-cluster bound takes its radius on faith.** In
  `enclose --mode peierls_cluster` (study `enclose_peierls_cluster`),
  `--radius` (the study field `verified_component_radius`) is the size of
  connected clusters the decoder is *assumed* to correct; the name
  notwithstanding, nothing verifies it. The bound also assumes that disjoint
  clusters decode independently, which a global decoder such as OSD does not
  guarantee. Use `cluster_cert`, which enumerates the clusters and requires a
  provably local decoder. The radius 5 assumed by
  `examples/bb144_peierls_cluster.json` is false: `cluster_cert` finds 144
  failing clusters of weight three on BB144 (localized BP+OSD-2, detector
  range 2), so the certified radius is 2. Closed-box `algorithm-cert` in
  `ftqc_compose` refuses a fault-tolerance bound that contains
  `verified_component_radius`.
- **The old bound is not always better than a union bound.** On the BB144
  example at p = 10⁻⁴ and radius 5 it gives 1.6 × 10⁻¹⁴ against 1.1 × 10⁻¹⁴
  for the plain union bound C(n, 6)p⁶ printed beside it. Both share the false
  radius assumption.
- **`cluster_cert` accepts only `localized` decoders.** Any other decoder,
  including a bare `bp_lsd` or `union_find`, is refused with
  `NON-LOCAL-DECODER-REFUSED`; wrap it as the `base` of a `localized`
  decoder. The bare string `"localized"` means Union-Find at detector range 1.
  On the BB codes, range 1 fails on weight-two patterns that range 2 corrects.
- A trapping-set receipt is a witness, not a radius: it shows one failure and
  which decoders fix it.
- Sampled-shell enclosures are empirical and labelled so.
- Static-code studies decode one sector under independent flips; they are
  code-capacity statements, not circuit-level ones, unless the input is a
  circuit detector error model.
- **A localized decoder gives up distance.** `{"algorithm": "localized", "base": ..., "detector_range": r}`
  decodes every group of fired detectors on its own, so two faults whose detectors are
  farther apart than r are never corrected together. At a range well below the code
  distance it fails on low-weight sets that the base decoder corrects (`rep7` with
  range 1 fails on two faults). The `enclose_linked_cluster` receipt reports the size
  through which every connected set is corrected; read it before the bounds.
- **An exact eigenvalue needs every syndrome.** `exact_eigenvalue` is exact but costs
  2^D decodes; it is for problems with at most about twenty detectors.
- **The linked-cluster radius is small.** The enclosure holds for activities below
  1 / (e (D + 1) + e² D) with D the degree of the mechanism graph at range r + 1, and a
  nonzero lower bound needs rates far below that (`toric3`: p = 10⁻⁷).

### KNOWN GAPS

- Radius certificates are exhaustive and so limited to small radii (277
  patterns for Golay at radius 2; Golay BP+OSD-2 fails at radius 3).
- `sat_mwd` proves optimality for syndromes of weight at least two only with
  `cadical` installed; otherwise it refuses with `CADICAL-NOT-FOUND`.
- External Chromobius returns observable flips without a mechanism vector, so
  its receipts say `syndrome_verified: false`; Tesseract, PyMatching and ldpc
  return full corrections that are audited.
- The decoder-latency estimate for `ftqc_uncompute` covers single-fault
  syndromes and supplied tick costs.
- `matching_peierls` needs graphlike fault modes and equal-weight matching;
  weighted matching is not covered.
- `cluster_cert` certifies only small cluster sizes exhaustively (three on
  BB144 took about 500,000 decodes), so t_cl is small and the bound for a
  qLDPC block scales as a low power of p. On circuit-level qLDPC memories the
  interaction degree reaches several hundred and the certified threshold
  falls below 10⁻⁴, so the scalar tail certifies no circuit-level qLDPC
  memory at p = 10⁻⁴. This is the main open barrier for qLDPC codes.
- Neither Peierls bound has a Lean counterpart.

### Exact eigenvalue by the web expansion

The study kind `exact_eigenvalue` (module `web_series.py`) decodes every syndrome of a
small problem once and returns the exact logical eigenvalue λ and flip probability
(1 − λ)/2 of an observable parity, to all orders in the fault probabilities. It uses
the dual of the sum over fault sets: λ = 2^−D Σ_u ĝ(u) Π (1 − 2p_m) over the mechanisms
that the web u crosses, with ĝ the Walsh transform of the decoder's sign. Nothing about
the decoder is assumed and no weight is truncated; the cost is 2^D decodes, so the
default cap is 16 detectors (`max_detectors`). Given `physical_p`, every mechanism has
that probability and the receipt adds the signed count of fault sets at every weight,
the weight through which all faults are corrected, and the coefficients of log λ in the
activity p/(1 − p); the fault and web expansions are compared before the receipt is
written. Without `physical_p` the problem's own priors are used. `per_round_series`
takes the series of memories with consecutive round numbers and returns the
coefficients of the logical decay rate per round, marking those that have settled; they
settle when the decoder acts independently on separated fault clusters.

```json
{"study": "exact_eigenvalue", "problem": {"kind": "toric", "length": 3}, "decoder": "mwpm",
 "physical_p": "1/100", "series_order": 6}
```

### Linked-cluster enclosure

The study kind `enclose_linked_cluster` (module `linked_cluster.py`) bounds the
probability that an observable parity is flipped from both sides, for a base decoder
localized at `detector_range`. A localized decoder acts independently on fault sets that
are separate at mechanism range r + 1; the module proves this. The flip probability is
then (1 − λ)/2 with log λ a convergent sum over connected clusters of fault sets, whose
first term is −2 times the sum of x^|C| over failing connected sets C. The receipt
enumerates and decodes every connected set through `max_cluster_size`, reports the
failing ones by size and the size through which all are corrected, and gives `ler_lo`
and `ler_hi` from that sum and the remainder. Setting `heterogeneous=True` uses
mechanism-dependent activities `x_m = q_m / (1 - q_m)` with a rational
heterogeneous Kotecký–Preiss tree witness (`_solve_het_linked_kp`, giving 6.5–7.8×
tighter enclosures on `steane` and `bb18`), and `use_orbits=True` with verified
`permutations` compresses the failing cluster sum via Burnside multiplicities
when the automorphism group preserves the selected parity `kappa` (refusing
otherwise with `ORBIT-NOT-KAPPA-INVARIANT`). Nothing about the decoder is
assumed. Faults are independent.

```json
{"study": "enclose_linked_cluster", "problem": {"kind": "bb72"}, "base_decoder": "bp_osd",
 "detector_range": 2, "max_cluster_size": 2, "physical_p": "1/100000000"}
```

### Matching-graph Peierls enclosure (`matching_peierls`)

The study kind `matching_peierls` (module `matching_peierls.py`) gives an upper
bound, to all orders, on the probability that equal-weight minimum-weight
matching flips a logical observable. The idea is the Peierls argument: a
logical failure needs a connected path of faults across the matching graph, at
least half of whose edges carry a fault, and the number of such paths grows
only exponentially with their length. The input is either a graphlike problem
(a static code, `toric`, `repetition` or a Stim `.dem`) or a scheduled
`surface_memory` circuit, which is projected onto one Pauli sector. Every
fault mode must flip at most two detectors; anything else is refused with
`NON-GRAPHLIKE-MECHANISM` (use `cluster_cert` for qLDPC codes). The study then

1. computes the exact circuit distance `d_circ` by a shortest-path search on a
   two-sheet cover of the matching graph, and records the path as a replayable
   fault witness (`witness_d_circ`);
2. sums, in exact fixed-point arithmetic rounded upward, the weights of all
   non-backtracking odd-parity walks of length up to `l_exact` (default the
   larger of 40 and d_circ + 15), each charged by a Chernoff bound for half of
   its edges being faulty;
3. bounds all longer walks by a geometric tail. An explicit positive vector u
   certifies, by the Collatz–Wielandt inequality, that the spectral radius of
   the non-backtracking transfer matrix is at most `rho_ub`. When
   `rho_ub` < 1 the tail converges.

`ler_hi` is the outward-rounded sum. If `rho_ub` ≥ 1, `subthreshold_condition_met`
is false and `ler_hi` is 1: the bound is vacuous at this p, which says nothing
about the code's actual threshold. Noise is `depolarizing` (independent faults)
or `local-stochastic`. Under local-stochastic noise the default walk length
leaves a plateau at large d; raise `l_exact` (to 75–85) to restore exponential
decay.

Use it for repetition and rotated surface-code memories, and other strictly
graphlike detector error models, at distances where the global union bound
C(N, t + 1) p^(t+1) exceeds one. At p = 10⁻⁴ the surface-code memory bound per
sector falls below 10⁻¹⁰ at d = 13 (1.315 × 10⁻¹¹, depolarizing) and d = 17
(3.799 × 10⁻¹¹, local-stochastic). The example below (d = 13, 13 rounds,
18,512 locations) gives d_circ = 13, `rho_ub` ≈ 0.267 and that 1.315 × 10⁻¹¹ in
about 4 s.

```json
{"study": "matching_peierls", "physical_p": "1/10000", "noise": "depolarizing",
 "problem": {"kind": "surface_memory", "distance": 13, "rounds": 13, "basis": "Z"}}
```

`verify` recomputes the whole study and compares receipts; the standalone
function `verify_collatz_wielandt_witness` refuses a spectral-radius claim
that the vector u does not support. The selftest leg `L7` checks the bound
against the exact eigenvalue on `toric:3`, checks that the bad hook order
(`"bad": true`) drops d_circ from 3 to 2, and checks both refusals. The
surface/qLDPC certification study (outside this repository) also compared
the bound with `exact_eigenvalue` and `enclose_exact_shells` on `rep3`,
`rep5`, `toric:3` and static `rotated_surface:3`, and swept surface-code
memory from d = 3 to 27. The same engine prices the surgery windows of
`windowed-cluster` and the surface factories of `ftqc_compose`.

### Hypergraph cluster-Peierls enclosure (`cluster_cert`)

The study kind `cluster_cert` (module `cluster_cert.py`) bounds the logical
error of codes whose fault mechanisms flip three or more detectors, such as
qLDPC codes, where `matching_peierls` does not apply. It replaces the older
`enclose_peierls_cluster`, which takes its cluster radius on faith. The decoder
must be provably local: a `localized` decoder with a detector range r ≥ 1 acts
independently on clusters of mechanisms that are separate at range r + 1, so
only connected clusters can fail. Every other decoder is refused with
`NON-LOCAL-DECODER-REFUSED`; any base decoder, including BP+OSD, may be wrapped
in `localized`.

The study enumerates every connected cluster of mechanisms up to
`max_cluster_size`, counting each once at its smallest mechanism, decodes each,
and records failures by size. `certified_component_radius` (t_cl) is the
largest size through which no cluster fails. `ler_hi` is the sum of the
weights of the failing clusters of size t_cl + 1 through `max_cluster_size`,
plus a remainder for all larger clusters: the minimum of a uniform binomial bound,
an exact heterogeneous elementary symmetric polynomial bound `het_binom`
(`e_{s_rem}(q_1, ..., q_n)` computed in exact rational DP, valid under both
`depolarizing` and `local-stochastic` noise), an unweighted lattice-animal
bound N (e D)^(s−1) q^s (where D is `interaction_degree`), and an exact-rational
heterogeneous weighted BFS-tree / Kotecký–Preiss witness (`solve_kp_tree_witness`, `solve_kp_tree_witness_orbit`,
`verify_kp_tree_witness`, using an O(N) prefix/suffix pass on large complete
graphs) that charges each mechanism by its actual probability q_m rather than q_max.
`evaluate_cluster_polynomial` evaluates exact bounds from a single certified
cluster receipt across a grid of physical error rates whenever mechanism priors
scale linearly with `p` (`NONLINEAR-PRIOR-SCALING` otherwise).
For a different noise model with proportional mechanism weights the coefficients
rescale exactly. With heterogeneous ratios the evaluator bounds each size-s
failure sum by the stored sum times the maximum weight ratio to power s.
It omits checked-mass subtraction in that case. The result field
`failure_weight_method` distinguishes `exact` from `max_mechanism_ratio_upper`.
Use a native target-model enumeration when exact failure coefficients are needed.
Because the remainder is truncated at one size, the bound stays finite even
above the convergence threshold of the animal series; `certified_threshold_p`
reports `max(scalar_threshold_p, kp_threshold_p)`, with
`asymptotic_subthreshold_at_p` saying whether p lies below it. Noise is
`depolarizing` or `local-stochastic`.

Memory circuits built in Python (`cluster_cert.build_qldpc_memory_circuit`) take a `schedule` argument. A
`qldpc_memory` problem in a JSON study does not: only `code`, `rounds`, `basis`, `flagged` and `bad_hook`
are read, and a `"schedule"` field there is ignored without a message. The schedules are `"flagged"` (default),
`"bb_parallel"` (7-CNOT-tick cyclic BB schedule after Bravyi et al. 2024,
generalized to GBB), `"colored"` (bipartite edge-colored CSS schedule), and `"group_lp"` (`lp_schedules.build_group_lp_memory_circuit`: depth-7/12/24 group-algebraic schedules for `two_block_ga`, `lifted_product`, and non-Abelian `group_lifted_product` Mitten codes, plus `circuit_automorphism_generators` spacetime DEM symmetry lifting and `audit_single_round_hooks`), with
optional sector projection in `problem_from_circuit_for_cluster(..., sector=...)`.
For an optimal equal-weight MWD ceiling on G_mech^1 (Kovalev–Pryadko), use
`study: "hypergraph_peierls"` (`hypergraph_peierls.py`), which is explicitly tagged
`decoder_class: "optimal_mwd_theoretical_ceiling"` and checked against `d_circ`.
`matching_peierls` (`certify_matching_peierls`) defaults to `auto_l_exact=True`,
extending walk DP until the spectral tail is at most 1% of the leading sum (or
`max_l_exact`).

Problems are static CSS codes (any named `ftqc_codes` code through
`{"kind": "css_code", "code": ...}`, for example `bb18`, `bb54`, `bb72` or
`bb144`; `bb72` and `bb144` also exist as problem kinds) and multi-round
memory circuits (`qldpc_memory`, with one-flag checks by default). Unnamed
codes, such as hypergraph products, are built in Python with
`DecodingProblem.from_css_code(ftqc_codes.codes.hgp(...))`. In Python, large
runs can be split by root: `eval_cluster_shard` evaluates the clusters whose
smallest mechanism lies in a given range, and `aggregate_cluster_shards`
refuses gaps or mismatched shards before combining them, so the shards can run
on a batch cluster and be replayed one by one.
`verify_problem_orbits` checks a supplied symmetry permutation against the
checks, the logical quotient and the priors, and refuses a forged one (`FORGED-ORBIT-PERMUTATION`).

To lift local decoder radius and enumeration speed on symmetric qLDPC codes
and periodic circuits, `local_cluster_decoders.py` provides exact local
minimum-weight decoding (`local_mwd`, falling back to localized BP+OSD above
`max_exact_dim`), breadth-first cluster growth (`cluster_grow`), `local_bp_lsd`,
check-automorphism group enumeration (`generate_check_automorphism_group`),
and G-equivariant localization (`equivariant_localized`). Pairing
`equivariant_localized` with `eval_cluster_orbit_shard` and
`aggregate_cluster_orbit_shards` (`use_orbits=True`, `permutations=[...]`)
compresses connected-cluster enumeration by Burnside orbit multiplicity with
exact rational counts and bitwise equality against full-root runs (e.g., 27.4×
compression on `bb144_static` up to weight 5 across 498.7M clusters, certifying
`t_cl = 4` and `ler_hi = 1.221e-14` at `p = 1/10000`, and 25–34× compression
through weight 3 on `bb54_par_r2` and `bb72_par_r2` certifying `t_cl = 2`).
Any non-equivariant decoder is refused with `NON-EQUIVARIANT-DECODER-REFUSED`.

```json
{"study": "cluster_cert", "physical_p": "1/10000", "noise": "depolarizing",
 "decoder": {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2},
 "max_cluster_size": 3, "problem": {"kind": "css_code", "code": "bb54", "sector": "Z"}}
```

This enumerates 26,289 clusters in about 20 s on one core and certifies
t_cl = 2 with `ler_hi` = 1.6636251 × 10⁻⁹. With clusters up to size three the
static bounds at p = 10⁻⁴ are 1.664 × 10⁻⁹ (BB54), 8.469 × 10⁻¹⁰ (BB72) and
1.862 × 10⁻⁹ (BB144); on BB144, 144 clusters of weight three fail, so t_cl = 2.
A circuit-level memory uses
`{"kind": "qldpc_memory", "code": "bb18", "rounds": 2, "basis": "Z", "flagged": true}`.
Such problems have far more mechanisms and a large interaction degree (581 for
BB18 over four rounds, 630 for HGP58 over two), which pushes
`certified_threshold_p` below 10⁻⁴; run them sharded and read
`asymptotic_subthreshold_at_p`.

The selftest leg `L8` checks the bound against the exact eigenvalue on
Steane, checks that sharded and single-process BB18 runs agree, and checks the
refusal of a global `bp_osd` and of a forged permutation. The surface/qLDPC
certification study (outside this repository) added more evidence: the bound
lies above the exact eigenvalue on static Steane, HGP8 and BB18 and on a
two-round Steane circuit; on roots 0–5 the flagged two-round BB18 circuit has
no failing weight-two cluster while the unflagged circuit with
`"bad_hook": true` has 68; and cold replays of shards run on a batch cluster
reproduced their counts exactly.

#### Orbit-Compressed KP Solver & C++17 Accelerator (`orbit_cluster_enum`)

- `solve_orbit_kp_tree_witness` in `cluster_cert.py` lifts Kotecký–Preiss rational
  threshold/tail fixed points to the quotient graph over vertex orbits before running
  `verify_kp_tree_witness` on the full mechanism graph, cutting `mitten150_circ_r2`
  threshold solving from `>480s` to `~64s`.
- `aggregate_cluster_shards` and `aggregate_cluster_orbit_shards` store `kp_threshold_p_exact`,
  `kp_threshold_witness`, and `kp_witness`; `evaluate_cluster_polynomial` replays those
  stored witnesses directly in rational arithmetic and refuses tampered witnesses with
  `RefusalError("FORGED-KP-WITNESS", ...)`.
- `tools/ftqc_decoders/accel/orbit_cluster_enum.cpp` (`eval_cluster_orbit_shard_cpp` and
  `export_orbit_shard_problem`) implements zero-float bit-exact C++17 cluster enumeration,
  local MWD, serial NMS + OSD-2 fallback, equivariant canonicalization, and 256-bit
  Burnside multiplicity accumulation (`~28–31x` faster than Python; supports `--subshard-depth` in
  `{2, 3, 4}` for uniform splitting at sizes 2, 3, and 4 when `max_cluster_size >= subshard_depth`,
  plus optional `--max-witnesses-per-size K` lexicographic failure witness capture; build via
  `make -C tools/ftqc_decoders/accel`, tested by `python3 -m unittest ftqc_decoders.test_cpp_accel`).
  `aggregate_cluster_orbit_shards` rejects duplicate coordinates (`SHARD-DUPLICATE-COORDINATE`) and
  mixed `decode_failures_only` flags (`SHARD-CONFIG-MISMATCH`).
- `orbit_pilot.py` provides stratified coordinate-sampling utilities for complete-graph cluster
  surveys too large for full enumeration. **What it does:** computes exact zero-decoding rational
  checked counts and weights per coordinate across depths `{2, 3, 4}` via bivariate orbit-suffix DP
  (`complete_graph_orbit_coord_masses`), validates sample manifests and returned shards
  (`validate_pilot_manifest_and_shards`), and summarizes stratified without-replacement draws
  (`stratified_srswor_summary`, `serfling_upper_margin`). **When to reach for it:** use `orbit_pilot`
  to price and bound stratified coordinate pilots when full `cluster_cert` enumeration exceeds budget;
  use full `cluster_cert` / `aggregate_cluster_orbit_shards` whenever complete coverage is affordable.
  **Output meaning & refusals:** outputs are exact `Fraction` values (`exact`) with outward decimal
  intervals (`lo`/`hi`) for deterministic bounds `[deterministic_lo, deterministic_hi]`, SRSWOR
  estimates, and Serfling (1974) bounds; fails loudly on `MANIFEST-COVERAGE-GAP`,
  `MANIFEST-DUPLICATE-COORDINATE`, `MANIFEST-OVERLAP-ERROR`, `SHARD-DUPLICATE-COORDINATE`, and
  `DECODE-FAILURES-ONLY-FORBIDDEN`. **Acceptance test:** verified in selftest leg `L13` against
  brute-force subset enumeration, `eval_cluster_orbit_shard`, and planted negative controls.

### Code automorphisms

Select `{"algorithm":"automorphism_ensemble","base":"bp_osd","permutations":[...]}` in a decoder study or pass it with `decode --decoder-spec FILE`. Permutations push original mechanism indices to new indices. A static CSS study can supply `actions` containing verified code-action receipts in place of `permutations`. Each action must preserve single-qubit errors in the selected sector. For DEMs, provide explicit mechanism maps. The verifier checks priors, weights, check row space and the joint check/observable row space. It inverse-transports each candidate, tests its original syndrome, and selects a valid minimum-soft-weight candidate including the identity member. See [reference results](../FTQC.md#code-automorphisms).

The [staged logical gate guide](../ftqc_gadgets/STAGED.md) describes the Steane/RM15 switch, pieceable CCZ, single-fault model and cross-tool replay.

### Decoding graded carries

The [support bound](CARRY_BOUND.md) counts logical supports that can defeat minimum-weight decoding, including a conservative charge covering every higher weight. The [classical readout circuit](../ftqc_experimental/decoders/CARRY_READOUT.md) supplies the clock for a destructive logical measurement.

[Rail-window decoding](../ftqc_experimental/decoders/RAIL_SHIFT_BOUND.md) propagates Pauli observables through the physical handoff and prices the corresponding terminal recovery.

The [transported Golay decoder](../ftqc_experimental/decoders/TRANSPORTED_GOLAY.md) computes a whole-tape bound at a single terminal boundary. The [symbol error/erasure bound](POLYNOMIAL_SYMBOLS.md) accounts for a physical SWAP fault affecting two symbols.

### Exact Bernoulli Peierls MGF & 5-Rate J3 Noise (`matching_peierls`)

`matching_peierls.certify_matching_peierls` supports 5-rate J3 noise dictionaries
(`p_2q`, `p_1q`, `p_idle`, `p_prep`, `p_meas`) and an exact Bernoulli MGF mode
(`mgf_mode="bernoulli"` using `1 + (t - 1) q_e` for non-negative `q_e` under
`noise="depolarizing"`, while refusing `local-stochastic` with
`BERNOULLI-LS-FORBIDDEN`). Fixed rational `sqrt_t_grid` / `optimize_chernoff_t`
and `fixed_cw_u` options allow monotone convex Chernoff upper bounds verified by
battery leg `L14_bernoulli_5rate_peierls` in `tools/ftqc_decoders/selftest.py`.

### CREDIT

The decoders here are implemented from the published literature below;
external decoders are called through optional adapters and are not bundled.

- **Iterative quantum BP & trapping sets**: D. Poulin and Y. Chung, *Quantum Inf. Comput.*
  **8**(10), 987–1000 (2008), [arXiv:0801.1241](https://arxiv.org/abs/0801.1241);
  N. Raveendran and B. Vasić, *Quantum* **5**, 562 (2021),
  [arXiv:2012.15297](https://arxiv.org/abs/2012.15297); J. Chen et al., *IEEE Trans.
  Commun.* **53**(8), 1288–1299 (2005).
- **`BP+OSD`, `BP+LSD`, & `Relay-BP`**: M. P. C. Fossorier and S. Lin, *IEEE Trans. Inf.
  Theory* **41**(5), 1379–1396 (1995); P. Panteleev and G. Kalachev, *Quantum* **5**,
  585 (2021), [arXiv:1904.02703](https://arxiv.org/abs/1904.02703); J. Roffe, D. R.
  White, S. Burton, and E. Campbell, *Phys. Rev. Research* **2**, 043423 (2020),
  [arXiv:2005.07016](https://arxiv.org/abs/2005.07016); T. Hillmann, L. Berent, A. O.
  Quintavalle, J. Eisert, R. Wille, and J. Roffe, *Nature Commun.* **16**, 8214 (2025),
  [arXiv:2406.18655](https://arxiv.org/abs/2406.18655); S. Bravyi et al., *Nature*
  **627**, 778–782 (2024), [arXiv:2308.07915](https://arxiv.org/abs/2308.07915);
  T. Müller et al., [arXiv:2506.01779](https://arxiv.org/abs/2506.01779) (2025).
- **Search, Matching, & Union-Find decoders**: L. A. Beni et al., *"Tesseract: A
  Search-Based Decoder for Quantum Error Correction"*,
  [arXiv:2503.10988](https://arxiv.org/abs/2503.10988) (2025) and
  [arXiv:2602.02985](https://arxiv.org/abs/2602.02985) (2026); J. Edmonds, *Can. J.
  Math.* **17**, 449–467 (1965); E. Dennis, A. Kitaev, A. Landahl, and J. Preskill,
  *J. Math. Phys.* **43**(9), 4452–4505 (2002),
  [quant-ph/0110143](https://arxiv.org/abs/quant-ph/0110143); O. Higgott and C. Gidney,
  *Quantum* **9**, 1600 (2025), [arXiv:2303.15933](https://arxiv.org/abs/2303.15933);
  Y. Wu and L. Zhong, [arXiv:2305.08307](https://arxiv.org/abs/2305.08307); Y. Wu et al.,
  [arXiv:2508.04969](https://arxiv.org/abs/2508.04969); C. Gidney and C. Jones,
  [arXiv:2312.08813](https://arxiv.org/abs/2312.08813); N. Delfosse and G. Zémor, *Phys.
  Rev. Research* **2**, 033042 (2020), [arXiv:1703.01517](https://arxiv.org/abs/1703.01517);
  N. Delfosse and N. H. Nickerson, *Quantum* **5**, 595 (2021),
  [arXiv:1709.06218](https://arxiv.org/abs/1709.06218); N. Delfosse, V. Londe, and M. E.
  Beverland, *IEEE Trans. Inf. Theory* **68**(5), 3187–3199 (2022),
  [arXiv:2103.08049](https://arxiv.org/abs/2103.08049).
- **Single-shot `SSF`, Metachecks, SAT/LRAT, Cluster Bounds & Backlog**: A. Leverrier,
  J.-P. Tillich, and G. Zémor, *FOCS* 2015, [arXiv:1504.00822](https://arxiv.org/abs/1504.00822);
  O. Fawzi, A. Grospellier, and A. Leverrier, *FOCS* 2018 / *Commun. ACM* **64**(1)
  (2020), [arXiv:1808.03821](https://arxiv.org/abs/1808.03821); E. T. Campbell, *Quantum
  Sci. Technol.* **4**, 025006 (2019), [arXiv:1805.09271](https://arxiv.org/abs/1805.09271);
  A. Cowtan, Z. He, D. J. Williamson, and T. J. Yoder,
  [arXiv:2510.14895](https://arxiv.org/abs/2510.14895); L. Berent et al., *Quantum*
  **8**, 1506 (2024), [arXiv:2303.14237](https://arxiv.org/abs/2303.14237); C. Sinz,
  *CP* 2005; A. A. Kovalev and L. P. Pryadko, *Phys. Rev. A* **87**, 020304(R) (2013),
  [arXiv:1208.2317](https://arxiv.org/abs/1208.2317); D. Gottesman, *Quantum Inf.
  Comput.* **14**, 1338 (2014), [arXiv:1310.2984](https://arxiv.org/abs/1310.2984);
  S. Bravyi and A. Vargo, *Phys. Rev. A* **88**, 062308 (2013),
  [arXiv:1308.6270](https://arxiv.org/abs/1308.6270); B. M. Terhal, *Rev. Mod. Phys.*
  **87**, 307 (2015), [arXiv:1302.3428](https://arxiv.org/abs/1302.3428).


### Stitched Surface & Hyperedge Peierls Bounds (`stitched_peierls.py`)

`stitched_peierls.py` certifies exact rational upper bounds on detector error models
with degree-$\ge 3$ hyperedges (e.g., `[[4t^2, 2, 2t]]` Stitched Surface GHZ
corridors) while strictly forbidding naive hyperedge edge-splitting and probability
duplication (`C61-UNSOUND-HYPEREDGE-SPLIT`):
- `decoder="hybrid_mwpm"`: partitions $\mathcal{E} = \mathcal{E}_{\le 2} \sqcup \mathcal{E}_{>2}$,
  bounds each logical observable via `matching_peierls.certify_matching_peierls`,
  and adds $\sum_{h \in \mathcal{E}_{>2}} q_h$ once per block. Sound for polynomial-time MWPM.
- `decoder="hypergraph_mwd"`: invokes `hypergraph_peierls.certify_hypergraph_mwd_peierls`
  directly on unsplit $\mathcal{E}$ (handling 5-rate `dep_multiplicities` and integer
  `location_multiplicities`), explicitly tagged `bound_valid_for_mwpm=False`.


### Two-Stage HGP Relay-BP + Open ILP/OSD (`two_stage.py`, `open_ilp.py`, `hgp_benchmarks.py`)

Implements the zero-float disordered-memory Relay-BP parameterization of Table 7 of
Blue, He, Zhou, and Chuang (arXiv:2606.03507v2) paired with auditable open-source
Stage-2 decoders (replacing commercial Gurobi):

- `relay_bp.py` (`memory_mode="dmem"`, `BLUE_2026_TABLE7_PARAMS`): exact integer
  DMem-BP with `SplitMix64` (or `SHA-256`) PRNG, `serial`/`parallel` schedules,
  clamped posteriors, and strict `2^62` signed overflow guards.
- `accel/relay_bp_exact.cpp`: clean-room C++17 engine with bit-exact parity
  against `relay_bp.py`, GF(2) column-RREF `osd_0`, `osd_cs_10`, `osd_e_10`,
  `--stage2 all` shared Stage-1 batch mode, and `T:<u64>` bounded-precision
  Bernoulli thresholds for merged Stim DEM rational probabilities.
- `open_ilp.py`: zero-float untrusted-solver wrapper over HiGHS
  (`scipy.optimize.milp`) and OR-Tools CP-SAT (`ortools.sat.python.cp_model`)
  with active connected-component decomposition, IEEE-754 binary64 objective
  ceiling (`sum |c_j| <= 2^53` for HiGHS), and independent syndrome re-check.
- `hgp_benchmarks.py`: cyclic HGP Table 2 builders (`[[450,32,8]]`,
  `[[882,50,10]]`, `[[1922,50,16]]`) and code-capacity / phenomenological memory
  problem generators.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root.

### Zero-Dependency Hybrid Telescope + Tesseract C++17 Decoder (`accel/tesseract_core.hpp`, `accel/hybrid_card_decoder.cpp`)

`accel/tesseract_core.hpp` provides a zero-dependency C++17 STL implementation of the
Tesseract A* hypergraph search decoder (Apache-2.0, derived from Google LLC's
`tesseract-decoder` commit `c8f5e32`, preserving `eneighbors` delta updates, `detector_cost_cache`,
`error_chain_arena`, division-free `get_detcost`, incremental `build_sparse_d2e`, and adding
exact admissible upper-bound pruning `f(n) >= upper_bound`).

`accel/hybrid_card_decoder.cpp` combines BootLoops's Stateless Telescope decoder with
`TesseractCore` in a 3-stage stateless cascade compatible with the competition referee CLI
(`./hybrid_card_decoder DEM.json`):
1. **Stage 1 (Fast path):** Projected CSS Telescope (`S0/S1` BP convergence exits immediately).
2. **Stage 2 (Y-correlated rescue):** On projected BP non-convergence, runs full unprojected
   Telescope preserving X/Z Y-error correlations.
3. **Stage 3 (Exact-cost Tesseract fallback):** On unprojected/projected `S2c` rescue, failure
   to solve, or Stage-1/Stage-2 observable disagreement, lazy-initializes `TesseractCore` on the
   unprojected component (`<= UHR_HYBRID_MAX_DETS`, default `12000`) with `upper_bound = C_tel`
   and accepts strictly when `ts_cost + 1e-9 < tel_cost`.

Build with `-O2 -ffp-contract=off -std=c++17` (`make -C tools/ftqc_decoders/accel`) for bit-exact
x86_64/arm64 determinism (`P5`). Controlled via environment variables `UHR_HYBRID_DISABLE`,
`UHR_HYBRID_BEAM`, `UHR_HYBRID_PQLIMIT`, `UHR_HYBRID_ORDERS`, `UHR_HYBRID_SPARSIFY_K`,
`UHR_HYBRID_MAX_DETS`, `UHR_HYBRID_QUANT_SCALE`, and `UHR_HYBRID_FORCE_ALL`.

**Trigger v2 defaults (HGP11, strictly gated on `filtered.n_dets > 12000` / `usp.n_c > 12000`):** `M6` (`12000 < n_c <= 40000`) enables always-on unprojected rescue (guarded by `!opts.use_dmem` so `dmem_relay_*` presets remain invariant), `s0_legs=2`, `unproj_legs=0(8)`, `mcl_escalate=39` (`mcl_only_nonconv=1`), and Pass-2 `pq_thresh=1e6`, `beam=20`, `pq_limit=5e5`, `orders=16`, `beam_climbing=1`, `on_low_conf=1`. `Z6` (`n_c > 40000`) sets Pass-2 `pq_thresh_hi=1.75e6`, `beam_hi=22`, `pq_limit_hi=7e5`, `orders_hi=16` while keeping `mcl` and `unproj_legs` capped at `40000` detectors. `hy_ts_p2` is emitted in `TELE_STATS` only when non-zero; DEMs with `<= 12000` detectors remain bit-exact with `81b7989`.

### Proofreader Verified-Proposal Stage (`accel/proofreader.hpp`, `proofreader.py`, `test_proofreader.py`)

Opt-in verified-proposal Stage 2 (`UHR_PROOFREAD_ENABLE=1`, default `0` = bit-identical to
`origin/ftqc_integration`) wired into `accel/hybrid_card_decoder.cpp`:

- **C1 Exact Integer Arbiter (`ExactArbiter`):** verifies exact GF(2) parity on the unfiltered,
  unprojected sector DEM and strictly lower exact integer DEM cost (`cand_cost + min_margin < best_cost`)
  with load-time UB-free overflow checks (`W_j >= 1`, `sum(W_j) <= INT64_MAX`).
- **C2 Dominance (`V3`):** combines bounded BP-OSD, Chase V-pins (`V2`), serial DMem-Relay,
  margin-guarded O-pin (`UHR_PROOFREAD_V3_OPIN_MARGIN`, default `10000000`), symmetric horizon-2
  window cleanup on coset-flipping winners, and an anchored `VW(s, c0)` window proposal whenever
  `vw_trigger` fires, guaranteeing `K(V3) <= K(VW) <= K(c0)`.
- **C3 Exact Pinning (`build_pinned_system`):** O-pin (observable row exempt from `dense_row_limit`)
  and V-pin (`P1 cap P0 = empty` conflict guard and degree-0 UNSAT guard).
- **C4 Zero-Float Integer Trees (`proofreader.py` / `validate_int_tree_model`):** deterministic
  exact-integer gradient-boosted tree trainer and C++17 header exporter with Step-0 UB-free
  acyclicity, bounds, and cumulative L1 overflow validation (`WF-1..WF-5`).
- Controlled via `UHR_PROOFREAD_ENABLE` (default `0`), `UHR_PROOFREAD_ARM` (`V1|V2|VW|VAR|V3`),
  `UHR_PROOFREAD_VPIN_M`, `UHR_PROOFREAD_OPIN_LEGS`, `UHR_PROOFREAD_VPIN_LEGS`,
  `UHR_PROOFREAD_V3_OPIN_MARGIN`, `UHR_PROOFREAD_TRIG_MIN_CL`, and `UHR_PROOFREAD_STATS`.

## Modules

Test modules and `__init__.py` files are not listed.

- `frontier.py` implements exact joint class masses and sweep order.
- `frontier_decode.py` dispatches the four Frontier arms.
- `frontier_evidence.py` validates retained-path witnesses.
- `ranger.py` runs PX1, guided Frontier and the arbiter.
- `ranger_trigger.py` parses PX1 traces and evaluates the frozen trigger.
- `frontier_guidance.py` computes belief messages and fault priors.
- `frontier_native.py` connects Python to the native kernels.
- `frontier_library.py` loads the optional exact Frontier shared library.
- `pbp3_frontier.py` runs PBP3 and the exact Guided Frontier proposer in one process.
- `frontier_numeric.py` provides directed arithmetic and Arb contexts.
- `frontier_search.py` selects retained states and compares class intervals.
- `frontier_sectors.py` preserves fault identities across linked sectors.
- `__main__.py`: entry point
- `adapters/external_decoders.py`: runs Tesseract, PyMatching, ldpc, Chromobius and others, and checks what they return
- `adapters/sinter_bridge.py`: a `sinter` decoder class
- `automorphisms.py`: decoder ensemble over verified code symmetries
- `bp_osd.py`: belief propagation with ordered (OSD) or localized (LSD) statistics decoding
- `bridges.py`: connections to `ftqc_gadgets`, `ftqc_faults`, `ftqc_extractors`, `ftqc_compose` and `ftqc_uncompute`
- `carry_bound.py`: support bound for decoding punctured Reed-Muller blocks
- `certify.py`: runs a study, writes `ftqc_decoders-receipt-1` and verifies it
- `cli.py`: command line
- `cluster_cert.py`: `cluster_cert`: cluster bound for qLDPC codes, with shards and orbits
- `decimal_bounds.py`: exact rationals and outward rounding
- `dem.py`: the decoding problem type, and the `.dem` reader and writer
- `effective_distance.py`: decoder dispatch, radius certificates and trapping-set search
- `enclosures.py`: weight-shell and older cluster enclosures
- `hgp_benchmarks.py`: cyclic hypergraph-product benchmark problems
- `hypergraph_peierls.py`: bound for ideal minimum-weight decoding of hypergraph models
- `interleaved_schedules.py`: searches and checks interleaved syndrome schedules with cyclic symmetry.
- `linked_cluster.py`: two-sided enclosure for localized decoders
- `local_cluster_decoders.py`: local exact and cluster-growth decoders, and symmetric wrappers
- `lp_schedules.py`: extraction schedules for group-algebra and lifted-product codes
- `matching_peierls.py`: `matching_peierls`: bound for graphlike circuits under matching
- `mwpm.py`: minimum-weight perfect matching with an optimality check
- `open_ilp.py`: minimum-weight decoding through HiGHS or OR-Tools (optional)
- `orbit_pilot.py`: sampling plans and margins for cluster surveys too large to enumerate
- `polynomial_symbols.py`: symbol error and erasure decoder, and its bound
- `proofreader.py`: zero-float offline integer-tree trainer and C++17 model exporter for the Proofreader verified-proposal stage
- `relay_bp.py`: relay belief propagation with disordered memory
- `sat_mwd.py`: minimum-weight decoder with an LRAT-checked optimality proof (needs CaDiCaL above weight one)
- `selftest.py`: the test battery
- `ssf_metacheck.py`: small-set flip and metacheck repair for single-shot decoding
- `staged.py`: syndrome table for the staged gates, with collision witnesses
- `stitched_peierls.py`: bounds for models with a few hyperedges
- `stored_witness.py`: re-verify a stored matching-graph witness
- `surface_memory.py`: surface-code memory circuits and their single-fault replay; has its own command line
- `surgery_signatures.py`: joint record and Pauli-frame recovery for surgery
- `tanner_local.py`: local decoder for quantum Tanner codes
- `two_block_cnot.py`: the two-block transversal CNOT circuit with parallel syndrome extraction
- `two_stage.py`: relay belief propagation followed by an ILP or OSD stage
- `union_find.py`: union-find and BeliefFind decoders
- `web_series.py`: `exact_eigenvalue`: exact logical error of small problems
- `accel/orbit_cluster_enum.cpp`: optional C++ cluster enumeration (needs a compiler)
- `accel/relay_bp_exact.cpp`: optional C++ relay belief propagation (needs a compiler)
- `accel/hybrid_card_decoder.cpp`: optional C++ decoder for competition cards; not a source of certificates (needs a compiler)
- `accel/proofreader.hpp`: zero-dependency C++17 Proofreader verified-proposal stage (ExactArbiter, O-pin/V-pin reductions, anchored window extractor, zero-float int64 tree evaluator; default OFF)
- `accel/tesseract_core.hpp`: C++ hypergraph search decoder used by the hybrid decoder
- `accel/tesseract_core_cli.cpp`: command line for that search decoder (needs a compiler)
- `css_sector_split.py`: exact CSS sector decomposition and singleton absorption for large DEMs.
- `decoder_loss_report.py`: zero-float non-convergence, `suboptimal`, and `realization_beating` loss reporter.
- `wave2_candidates.py`: admissible seeded/sub-MIP/LSD/check-neighborhood decoder candidates.
- `run_wave2_decoder.py`: CLI wrapper emitting `RELAY_EXACT_V1` problems for `relay_bp_exact`.
- `accel/proofreader_cli.cpp`: host-agnostic standalone C++17 Proofreader CLI and T4 JSON tree evaluator (needs a compiler)
- `low_weight_probes.py`: deterministic weight-`w` fault probes and collision checks (P18)
- `tests_wave2_gate_gb.py`: wave-2 Gate GB regression checks

## PP4 Wave 1 Extensions: Low-Weight Probes & Gate D (T3, T4; 2026-12-26)
- **Low-weight fault probes (T3, `low_weight_probes.py`):** Draws deterministic weight-`w` mechanism subsets from a `sparse-v1` DEM (exported via `ftqc_cards.uhr.competition_export.write_sparse_v1_dem_json`), checks exact weight-`<= w` logical collisions via `ExactLowWeightIndex` / `exact_check_weight_le_w_dfs` (or optional Gurobi `MIPGap=0`), and runs CLI decoders (`<exe> <dem_path>`, `s:d1,d2` / `0` stdin). Public entry points: `load_sparse_v1_dem`, `sample_weight_w_fault_sets`, `ExactLowWeightIndex`, `exact_check_weight_le_w_dfs`, `evaluate_cli_decoder_on_probes`, `summarize_first_failing_weight`, `selftest_p18`. Note: `ExactLowWeightIndex.check_weight_le_w` defaults to `gurobi_fallback_on_empty_syn=True` (pass `False` when `gurobipy` is absent and `max_weight >= 3`). Minimal example:
  ```python
  from ftqc_decoders.low_weight_probes import (
      load_sparse_v1_dem, sample_weight_w_fault_sets,
      ExactLowWeightIndex, summarize_first_failing_weight, selftest_p18,
  )
  assert selftest_p18()["pass"]
  dem = load_sparse_v1_dem("gadget.dem.json")
  idx = ExactLowWeightIndex(dem["mechanisms"])
  probes = sample_weight_w_fault_sets(dem["mechanisms"], 2, 50, seed=7200002)
  rows = [idx.check_weight_le_w(p["syn_dets"], p["obs_mask"], max_weight=2, gurobi_fallback_on_empty_syn=False) for p in probes]
  print(summarize_first_failing_weight(rows))
  ```
  **Believe it when:** `selftest_p18()` passes clean and catches the planted weight-2 and weight-3 logical pairs.
- **Gate D diagnosis (T4, `decoder_loss_report.py`):** `classify_gate_d_family` and `evaluate_gate_d` emit exact `IDLE_LIMITED`, `DECODER_LIMITED`, `FAULT_LIMITED`, `DISTANCE_CONTRADICTED` labels and `kill_k1_fired` with zero-float `Fraction`/integer rules.


## Decoder Map & Proofreader Reference (PV2 T0/T1)

### Complete Decoder Map

| Decoder / Engine | Module (Language) | Arithmetic | Input | Role | Named Presets / Notes | Campaigns |
|---|---|---|---|---|---|---|
| `bp_osd` | `bp_osd.py` (Python) | exact Q/int | CSS / DEM | certifying | `OSD-0`, `OSD-CS` | baseline |
| `bp_lsd` | `bp_osd.py` (Python) | exact Q/int | CSS / DEM | certifying | localized clusters | baseline |
| `relay_bp` | `relay_bp.py` (Python) | exact int | CSS / DEM | certifying | `memory_mode="dmem"` | PP1, PV2 |
| `relay_bp_exact` | `accel/relay_bp_exact.cpp` (C++17) | exact int (zero-float) | `RELAY_EXACT_V1` | certifying / Host #2 | bit-exact w/ `relay_bp.py`; `--proofread-arm` | PP1, PV2 (`relay_exact`, `pr_bposd_exact`) |
| `two_stage` | `two_stage.py` (Python) | exact int | CSS / DEM | certifying | Relay-BP -> ILP/OSD | PP1, PV2 |
| `union_find` / `belief_find` | `union_find.py` (Python) | exact int | CSS / DEM | certifying | half-edge peeling | baseline |
| `mwpm` | `mwpm.py` (Python) | exact int | graphlike DEM | certifying | Blossom + LP dual | baseline |
| `ssf` / `metacheck_decode` | `ssf_metacheck.py` (Python) | exact int | HGP / surgery | certifying | single-shot repair | baseline |
| `sat_mwd` | `sat_mwd.py` (Python) | exact int | CSS / DEM | certifying | Sinz-CNF + LRAT | baseline |
| `open_ilp` | `open_ilp.py` (Python) | exact/MILP (opt.) | CSS / DEM | external adapter | HiGHS / OR-Tools | forensics |
| `hybrid_card_decoder` | `accel/hybrid_card_decoder.cpp` (C++17) | float/double BP + exact int arbiter | `sparse-v1` DEM | card decoder / Host #1 | Stages S0, S1, S2a, S2b, S2c, S3; presets `dmem_relay_v1`, `dmem_relay_serial`, `dmem_relay_px1` | PV1, PP1–PP3, PV2 |
| `tesseract_core` | `accel/tesseract_core.hpp`, `accel/tesseract_core_cli.cpp` (C++17) | double A* | hypergraph DEM | card decoder | admissible pruning | PV1, PP1–PP3 |
| `proofreader` | `proofreader.py` (Python zero-float), `accel/proofreader.hpp` (C++17 zero-float), `accel/proofreader_cli.cpp` (C++17) | exact int64 | `sparse-v1` DEM + shots + cands | verified-proposal stage (default OFF) | presets: `off`, `bposd_default`, `relay_osd_fallback`, `arb_tel`, `v3_portfolio`, `wex_paper_d`, `sf_stage1`, `g2_learned` | PV1, PP1–PP3, PV2 |
| `external:*` | `adapters/external_decoders.py`, `adapters/sinter_bridge.py` | external | `.dem` | external adapter | Tesseract, PyMatching, ldpc, Chromobius | baseline |
| `orbit_cluster_enum` | `accel/orbit_cluster_enum.cpp` (C++17) | exact int (zero-float) | orbit spec | accelerator | cluster bounds | PP4 |
| Not included | Neural decoders (e.g. Hu et al., Bilgin et al. NNs) | — | — | external literature | studied in PV2 `READING_NOTES/` only; not shipped | — |

**Two Relay-BP Implementations:** `relay_bp.py` / `accel/relay_bp_exact.cpp` use exact integer fixed-point arithmetic (zero IEEE-754 floats), while `accel/hybrid_card_decoder.cpp` uses `float`/`double` message passing. Do not conflate them; PV2 measures both head-to-head (`relay` vs `relay_exact`).

### Card-Decoder Cascade & Proofreader Hook Points

```
syndrome s -> [W1 exact MAP lookup] -> (hit) output obs
                   | (miss)
                   v
           [S0 fast NMS / dmem leg 0]  <-- records iter0_wt, post_iter0 (if Proofreader ON)
                   | (not converged or s_stop not met)
                   v
           [S1 DMem-Relay legs] -> [S2a UF-LSD / S2b full OSD-CS / S2c rescue] -> [S3 BnB]
                   |
                   v (per component, default OFF)
           [Proofreader: ExactArbiter + triggers (unlearned / wex / int64 tree)]
              |- Host #1: HybridCardHost (BPOSD, RELAY_OSD, V1 O-pin, V2 V-pin, VW, VAR, V3, ARB_TEL, SF, WEX, G2, ALL)
              |- Host #2: RelayExactHost (BPOSD, RELAY_OSD, V2, SF, WEX, ALL; zero-float)
              +- CLI: proofreader_cli / python3 -m ftqc_decoders proofread
                   |
                   v (strictly cheaper valid correction, or fallback-only in RELAY_OSD)
              output obs (+ optional UHR_PROOFREAD_COST_LOG / UHR_PROOFREAD_FEATURE_LOG)
```

### Proofreader Arms

`V0` (base only), `V1` (O-pin), `V2` (V-pin), `VW` (anchored Tesseract window), `BPOSD` (BP-OSD proposal + arbiter), `RELAY_OSD` (BP-OSD fallback on non-convergence WITHOUT cost comparison), `VAR` (BP-OSD + serial DMem-Relay variant), `V3` (portfolio + horizon-2 window + margin-guarded O-pin), `ARB_TEL` (Telescope + `pr_bposd`, cheaper kept; ~2.5x sequential cost, default OFF), `SF` (mechanism-flip proposer + exact repair `e_hat = t ^ e_prime`), `WEX` (weight-excess trigger), `G2` (learned generation tree), `ALL` (full portfolio).

### Worked Example Model (NOT a Default)

`tools/ftqc_decoders/examples/proofreader/v3_on_px1_model.json` (plus `v3_on_px1_test_vectors.json` and `accel/examples/v3_on_px1_model.hpp`) ships PV1 `v3_on_px1` (`manifest_sha256: 901ceeee...`, `seed_bases_used: [2605200]`) as a worked example ONLY (`example_only: true, is_default: false`).

### Environment Variables Read by `hybrid_card_decoder.cpp` / `proofreader.hpp`

- **`UHR_PROOFREAD_*`:** `UHR_PROOFREAD_ENABLE`, `UHR_PROOFREAD_FORCE_ALL`, `UHR_PROOFREAD_NO_ARBITER`, `UHR_PROOFREAD_ARM`, `UHR_PROOFREAD_K`, `UHR_PROOFREAD_HORIZON`, `UHR_PROOFREAD_VPIN_M`, `UHR_PROOFREAD_OPIN_BIT`, `UHR_PROOFREAD_OPIN_LEGS`, `UHR_PROOFREAD_VPIN_LEGS`, `UHR_PROOFREAD_WIN_DETS`, `UHR_PROOFREAD_MAX_DETS`, `UHR_PROOFREAD_WIN_BEAM`, `UHR_PROOFREAD_WIN_PQLIMIT`, `UHR_PROOFREAD_WIN_ORDERS`, `UHR_PROOFREAD_WIN_BFS`, `UHR_PROOFREAD_TRIG_MIN_CL`, `UHR_PROOFREAD_TRIG_S2A_ONLY`, `UHR_PROOFREAD_MARGIN`, `UHR_PROOFREAD_V3_OPIN_MARGIN`, `UHR_PROOFREAD_STATS`, `UHR_PROOFREAD_COST_LOG`, `UHR_PROOFREAD_FEATURE_LOG`, `UHR_PROOFREAD_MODEL_FILE`, `UHR_PROOFREAD_WITHHOLD_TEL`, `UHR_PROOFREAD_PLANT_CORR`, `UHR_PROOFREAD_DUMP_TEL_CORR`, `UHR_PROOFREAD_DUMP_BASE_CORR`, `UHR_PROOFREAD_WEX_MODE`, `UHR_PROOFREAD_WEX_TAU`, `UHR_PROOFREAD_SF_ENABLE`, `UHR_PROOFREAD_SF_POOL`, `UHR_PROOFREAD_SF_SINGLE`, `UHR_PROOFREAD_SF_PAIR`, `UHR_PROOFREAD_SF_TRIPLE`, `UHR_PROOFREAD_SF_STAGE2`, `UHR_PROOFREAD_SF_STAGE2_POOL`, `UHR_PROOFREAD_SF_QUAD_CAP`, `UHR_PROOFREAD_SF_MAX_EVALS`, `UHR_PROOFREAD_SF_RANK`. Also `UHR_DUMP_CORR_PATH` and `UHR_TEL_EXACT_COMPAT`.
- **`UHR_TELE_*`:** `UHR_TELE_PRESET`, `UHR_TELE_SEED`, `UHR_TELE_S0_ITERS`, `UHR_TELE_BP_ITERS`, `UHR_TELE_N_LEGS`, `UHR_TELE_S_STOP`, `UHR_TELE_ALPHA`, `UHR_TELE_S0_DAMP`, `UHR_TELE_S1_DAMP`, `UHR_TELE_G0`, `UHR_TELE_GMIN`, `UHR_TELE_GMAX`, `UHR_TELE_CAP`, `UHR_TELE_OSD_CAND`, `UHR_TELE_HARD_CL`, `UHR_TELE_BNB_MAX`, `UHR_TELE_RESCUE_LEGS`, `UHR_TELE_NO_PROJ`, `UHR_TELE_NO_BNB`, `UHR_TELE_NO_RESCUE`, `UHR_TELE_NO_EARLY_S2A`, `UHR_TELE_S0_EARLY`, `UHR_TELE_DMEM`, `UHR_TELE_PAR`, `UHR_TELE_STATS`.
- **`UHR_HYBRID_*`:** `UHR_HYBRID_DISABLE`, `UHR_HYBRID_FORCE_ALL`, `UHR_HYBRID_BEAM`, `UHR_HYBRID_PQLIMIT`, `UHR_HYBRID_ORDERS`, `UHR_HYBRID_SPARSIFY_K`, `UHR_HYBRID_MAX_DETS` (default `100000`), `UHR_HYBRID_QUANT_SCALE`, `UHR_HYBRID_ORDER_METHOD`, `UHR_HYBRID_LOG_STAGE3`, `UHR_HYBRID_UNPROJ_ALWAYS`, `UHR_HYBRID_UNPROJ_LEGS`, `UHR_HYBRID_UNPROJ_LEGS_MAX_DETS`, `UHR_HYBRID_UNPROJ_S0_LEGS`, `UHR_HYBRID_MCL_ESCALATE`, `UHR_HYBRID_MCL_ESCALATE_HI`, `UHR_HYBRID_MCL_MAX_DETS`, `UHR_HYBRID_MCL_ONLY_NONCONV`, `UHR_HYBRID_MCL_UNPROJ_ONLY`, `UHR_HYBRID_P2_PQ_THRESH`, `UHR_HYBRID_P2_PQ_THRESH_HI`, `UHR_HYBRID_P2_BEAM`, `UHR_HYBRID_P2_BEAM_CLIMBING`, `UHR_HYBRID_P2_BEAM_HI`, `UHR_HYBRID_P2_ON_LOW_CONF`, `UHR_HYBRID_P2_ORDERS`, `UHR_HYBRID_P2_ORDERS_HI`, `UHR_HYBRID_P2_PQLIMIT`, `UHR_HYBRID_P2_PQLIMIT_HI`, `UHR_HYBRID_WINDOW`, `UHR_HYBRID_WINDOW_MODE`, `UHR_HYBRID_WINDOW_TRIGGER`, `UHR_HYBRID_WINDOW_LEGS`, `UHR_HYBRID_WINDOW_CONF_LOCK`, `UHR_HYBRID_WINDOW_BEAM`, `UHR_HYBRID_WINDOW_ORDERS`, `UHR_HYBRID_WINDOW_PQLIMIT`.

### PP4 Wave 2 Concurrent Multi-Proposer Arbiter (T5; 2026-12-27)
- Adds `ARB_MULTI` (`proposers = bposd,tel,relay` by default) and persistent `ProposerWorkerPool` (`-pthread`) to `hybrid_card_decoder.cpp` + `proofreader.hpp` on top of PV2's `HybridCardHost` and `run_proofreader_session` (preserving `RELAY_OSD` and reusing `proofreader.verify_cost_log` / `build_projected_dem_exact` without duplication).
- Proposals from concurrent worker threads are considered in a strictly fixed deterministic order (`tel`, `relay`, `relay_serial`), so output bits and cost logs match sequential execution identically regardless of thread finish order.
- New env vars: `UHR_PROOFREAD_CONCURRENT` (default `1`), `UHR_PROOFREAD_PROPOSERS`, `UHR_ARB_RELAY_N_LEGS`, `UHR_ARB_RELAY_S_STOP`, `UHR_ARB_RELAY_BP_ITERS`, `UHR_ARB_RELAY_S1_DAMP_MILLI`, `UHR_ARB_RELAY_ALPHA_MILLI`, `UHR_ARB_RELAY_EARLY_S2A`, `UHR_ARB_RELAY_OSD_CAND`.
- Python helper: `proofreader.ARB_MULTI_ARM`, `PROOFREAD_PRESETS["arb_multi"]`, and optional `concurrent` / `proposers` / `arb_relay_*` keyword arguments on `proofreader.arbiter_env(...)`.

## Two-pass PX1

Use the checked-in Make target to build the hybrid binary and track
its local headers. This opt-in experimental preset uses the same
sparse decoder interface as PX1. Keep the original mechanism
probabilities, detector lists and observable masks in their original
order. A projection made before launch may discard the helper links.

```sh
make -C tools/ftqc_decoders/accel hybrid_card_decoder
UHR_TELE_PRESET=dmem_relay_px1_two_pass \
  tools/ftqc_decoders/accel/hybrid_card_decoder model.json < syndromes.txt
```

A card wrapper sets the same environment variable before executing
the binary with the verifier's model path. Clear unrelated UHR
overrides. The shipped PX1 window is active by default. Set
`UHR_HYBRID_WINDOW=0` to disable it. The normal output is one
hexadecimal observable mask for each input syndrome. Wide labels
may span multiple machine words. The stock preset remains
`dmem_relay_px1`.

The split must identify two check components. The component owning
pure labelled mechanisms is the target. The other supplies the
helper syndrome. For an X-basis readout, checks of the readout basis
carry the target observables and the opposite checks supply the
helper. The roles reverse for Z readout. Ownership comes from the
model, independent of component order or names. Every mixed
mechanism needs compatible pure projections. Unsupported layouts
or dense-row filtering of a sector fail closed. Do not enable
Proofreader or request a full correction dump with this preset.

Both passes run in one process. The helper solution estimates
mechanism-group parities. For odd parity the updated marginal is
p times the probability of even parity among the other mechanisms
divided by the probability of odd group parity. Reverse the parities
for an even estimate. Regroup the updated marginals as independent
in the target sector. This approximation ignores induced correlations.
The solver uses binary64 products in input order. For probabilities
above one half it complements the variable and offsets both the
syndrome and observable label. Exactly one half is passed as the
next representable value toward zero before the usual PX1 clipping.

An inconsistent helper correction triggers ordinary PX1 on the
original syndrome. An inconsistent target correction retains the
experimental target prediction and records the invalidity in the
diagnostics. A decoder using those predictions needs a separate
accuracy test. Neither pass supplies a verified joint witness.

Set `UHR_RG_TIMING=1` to print initialization and per-shot nanoseconds,
window and proposer activity, complement counts, invalidity and
fallback indicators on stderr. Per-shot time excludes model loading
and does not measure an entire verifier call. Use
`python3 tools/ftqc_decoders/test_px1_two_pass.py` for planted
controls. Set `TWO_PASS_BINARY` to an absolute binary path to skip
the test build. Replay a new wrapper in its intended card environment
before using any reported performance. This preset has no price
or certification attached.

## PX1-2P as an Arbiter Multi proposer

Append `px1_two_pass` to the proposer list of an existing `ARB_MULTI`
configuration. For the PP576 arb3 configuration:

```sh
export UHR_TELE_PRESET=dmem_relay_px1
export UHR_HYBRID_WINDOW=0
export UHR_PROOFREAD_ENABLE=1
export UHR_PROOFREAD_ARM=ARB_MULTI
export UHR_PROOFREAD_PROPOSERS=bposd,tel,relay,px1_two_pass
tools/ftqc_decoders/accel/hybrid_card_decoder model.json < syndromes.txt
```

Use the published tuning overrides when replaying a card. The Python
`arbiter_env(arm="ARB_MULTI", proposers=("bposd", "tel", "relay", "px1_two_pass"))`
helper sets the proposer environment. The nested solver uses the stock PX1
solver and window settings. Disable the outer hybrid and window stages so
the integer-cost arbiter determines each selected component correction.

The proposer lifts both sector corrections to pure original mechanisms and
checks detector and observable parity in the full and active models. The
component arbiter compares the verified offer after its existing proposals.
Equal cost keeps the incumbent. An invalid or missing lift leaves the
current arbiter result available. The empty and single-mechanism fast
paths can return before the proposer runs. A deferred observable beyond
the stock loader's 256-bit limit is kept in the raw witness, where it
must match the active model before becoming an offer.

`UHR_RG_TIMING=1` emits `trial_status`, `trial_offered` and `trial_selected`
in each `RG_SHOT` row. Counts are per component. `trial_prediction` is the
standalone raw label of a verified full offer. The emitted answer combines
the winning component labels. `UHR_PROOFREAD_COST_LOG` records strict
improvements at stage `arb_px1_two_pass`. `UHR_PROOFREAD_STATS=1` shows the
aggregate `trial_two_pass_offered` and `trial_two_pass_wins` counts.

`B4_CONFIG_UNSUPPORTED`, `B4_MODEL_UNSUPPORTED` and
`B4_SECTOR_UNSUPPORTED` diagnose incompatible configuration, active model
or sector layout at startup, before the driver reads syndromes. The
executable and sparse-card protocol are the ordinary hybrid decoder's.
The default Arbiter Multi proposer list is `bposd,tel,relay`.

Run `ftqc_decoders.test_px1_two_pass` to check multiword parity, a
two-component tie, projected and missing lifts, and startup refusal.
The archived PP576 replay also checks whether the accepted cost witness
matches the pinned O1 trial.

## PBP3

| Proofreader iteration | Entry point | What it evaluates |
| --- | --- | --- |
| Proofreader BP (PV1) | `UHR_PROOFREAD_ENABLE=1` in the hybrid decoder | Local proposals with verified detector parity and integer cost |
| Multi-proposer arbiter (PP4) | `UHR_PROOFREAD_ARM=ARB_MULTI` with Proofreader enabled | BP-OSD, Telescope and Relay proposals through the shared arbiter |
| PBP3 release (PV3) | `UHR_TELE_PRESET=pbp3` | Cached two-pass PX1 |
| PBP3 research (PV3) | `UHR_TELE_PRESET=pbp3_research` | Stock and conditioned PX1 with disagreement arbitration |

The tiered candidate missed the prospective accuracy gate. The release
preset `pbp3` therefore runs cached PX1-2P directly with an unlimited
helper pass. It uses the same sparse model and hexadecimal shot output
as `dmem_relay_px1_two_pass`, the uncached parity reference.

```sh
make -C tools/ftqc_decoders/accel hybrid_card_decoder
UHR_TELE_PRESET=pbp3 tools/ftqc_decoders/accel/hybrid_card_decoder \
  model.json < syndromes.txt
```

The target graph is reused when its support and weights permit an
in-place update. Only priors touched by changes in helper parity are
recomputed, preserving the original multiplication order. An invalid
helper returns the established stock fallback. The target prediction
follows the PX1-2P convention even when the target validity flag is
clear. The existing strict sector checks run before input is consumed.
With `UHR_RG_TIMING=1`, the public preset emits
`two_pass_attempted`, `target_graph_reused` and
`target_graph_rebuilt`. Both graph counters are zero when helper
validation fails. The public preset uses the standard C++ build.

### Tiered research profile

Use `pbp3_research` to compare joint and scored-sector corrections on a sparse
linked CSS model or to measure how often another pass earns its cost.
Use the stock or two-pass preset as the reference decoder in paired
checks on the same syndromes.

The experimental `pbp3_research` preset starts with stock PX1. Tier 1 runs
the linked helper and conditioned target unless the configured easy
rule returns the stock answer. Tier 2 compares verified integer
costs on disagreements. Tier 3 consults another proposer when the
cost decision remains open.

The candidate profile enables tiers 1 and 3. The three
easy-shot limits default to `-1`, the helper leg cap defaults to
`0` (unlimited), and `UHR_PBP3_COST=off` disables tier 2.
On a raw disagreement, tier 3 runs the eligible proposer pool and
selects the verified candidate with the lowest target-sector integer
cost. It retains the earlier candidate on a tie.

For a large model, or a model outside Frontier's observable width,
run the research profile through the native CLI.

```sh
make -C tools/ftqc_decoders/accel hybrid_card_decoder
UHR_TELE_PRESET=pbp3_research tools/ftqc_decoders/accel/hybrid_card_decoder \
  model.json < syndromes.txt
```

For an eligible small model, use the exact driver below. The native
CLI reports `PBP3_FRONTIER_UNAVAILABLE` for an eligible model if
tier 3 requires an exact Frontier callback. An explicit
`UHR_PBP3_FRONTIER_MAX_DETS=0` selects BP-OSD and Telescope instead,
including on small synthetic models.

Set `UHR_PBP3_TIER1=0` to use the stock parsing and decoding path.
For the unconditional two-pass control, set `UHR_PBP3_TIER3=0` and
keep the easy-shot limits at `-1` and the cost rule at `off`.
`UHR_PBP3_EASY_LEGS`, `UHR_PBP3_EASY_CLASSES` and
`UHR_PBP3_EASY_FINAL_WEIGHT` are inclusive upper limits when enabled.
`UHR_PBP3_HELPER_LEGS` bounds helper BP legs and returns stock when
the capped helper cannot settle. To enable a tier-2 decision, set
`UHR_PBP3_COST` to `target` or `joint` and use
`UHR_PBP3_COST_MARGIN` to set the minimum separation.

Input uses the hybrid decoder’s sparse model and syndrome protocols.
Each input syndrome produces one hexadecimal observable mask on stdout.
An unsupported sector split reports `PBP3_SECTOR_UNSUPPORTED` before
the decoder consumes any syndromes. A failed helper correction returns
the stock prediction. In the unconditional two-pass control, an invalid
target correction can still produce a prediction for parity with PX1-2P.
Check the trace validity flags when using that control.

`UHR_PBP3_TRACE_PATH` records JSONL predictions, integer stock
features, linked correction groups and verified joint witnesses.
Costs are integer log-odds weights scaled by one million. JSON
`null` marks an unavailable witness or cost.
The joint construction pairs eligible mixed mechanisms by descending
cost savings and uses pure lifts for the remaining groups. Its cost
belongs to the emitted witness. `UHR_PBP3_STATS=1` reports tier
activity and fallbacks.

### Exact Guided Frontier in the same process

The optional build uses Python's standard `ctypes` module and the
existing exact Frontier engines. It shares the CLI versions'
probability transfer, BP, sweep ranking, interval retries and
retained-path verification. The PBP3 driver and the three Frontier
kernels run synchronously in one process.

```sh
make -C tools/ftqc_decoders/accel frontier_library.so pbp3_library.so
PYTHONPATH=tools python3 -m ftqc_decoders.pbp3_frontier model.json \
  --decoder-library tools/ftqc_decoders/accel/pbp3_library.so \
  --frontier-library tools/ftqc_decoders/accel/frontier_library.so < syndromes.txt
```

Build the Frontier library using Boost headers and FLINT 3, with
FLINT's GMP and MPFR dependencies. The target discovers FLINT through
`pkg-config` by default. Use `GFI_CPPFLAGS` and `GFI_LDLIBS`
for a prepared toolchain. The shared library must load with the
target host's C and C++ runtimes. The referee's clean environment
requires that any linked runtime be available at its declared load
path. A source-card deployment requires native dependency provenance
and cold/cache verification on each intended platform.

The candidate Frontier limit is 1,605 detectors. A positive
`UHR_PBP3_FRONTIER_MAX_DETS` sets the eligibility ceiling for an intact
two-sector model. The existing Frontier arm also requires at most
65,536 detectors, 1 to 64 observables, and raw priors strictly between
zero and one. BP-OSD and Telescope serve larger and otherwise
ineligible models.
The driver accepts `--stock-on-unsupported-sector` for the
referee's model-level fallback and logs when it uses stock PX1.

### Controls and replay

From the repository root, run the planted PBP3 and two-pass controls.

```sh
PYTHONPATH=tools python3 -m unittest \
  ftqc_decoders.test_pbp3 ftqc_decoders.test_px1_two_pass
```

The controls compare the public cached path with uncached PX1-2P
across reordered and multiword shots and check the public activity,
graph reuse and helper fallback counters. They also exercise research
tier-off stock parity, linked-graph reuse, planted repair
and regression decisions, helper validation and its leg cap, and
tier activity on a planted disagreement. Set `PBP3_BINARY` and
`TWO_PASS_BINARY` to reuse an existing hybrid binary.

For the opt-in driver, build `frontier_library.so`, `pbp3_library.so`,
`frontier_witness`, `frontier_bp` and `frontier_transfer`. Set
`GFI_LIBRARY`, `PBP3_LIBRARY`, `GFI_WITNESS`, `GFI_BP` and
`GFI_TRANSFER` to those paths, respectively, and run
`PYTHONPATH=tools python3 -m unittest ftqc_decoders.test_frontier_library`.
The test compares the library with the standalone exact engines and
exercises an eligible PBP3 proposal and the pre-input stock fallback.
The standard decoder battery discovers this optional test and skips
cases whose build artifacts are unavailable.

Before interpreting a result for a new context, replay paired stock
and two-pass controls and independently check the reported syndrome,
label and integer cost from the recorded correction IDs. Measure the
timing on the intended machine and exercise both cold and prepared
cache runs before staging a card.

### Bit-exact fast path (`px1_simd.hpp`, `px1_batch_soa.hpp`)

The two-pass C++ driver (`hybrid_card_decoder.cpp` + `px1_two_pass.hpp` +
`px1_simd.hpp` + `px1_batch_soa.hpp`) includes bit-exact structural and
SIMD optimizations (DS1 Track A, compiled with `-O2 -ffp-contract=off
-std=c++17 -pthread -DBOOTLOOPS_PX1_AVX2`):

- **Flat CSR / open-addressing split and gated lazy stock fallback:**
  `split_two_pass()` uses flat open-addressing hash tables (`FlatSigTable`,
  `FlatColIndex`) and CSR `LinkedSector` storage, cutting startup time
  and peak RSS by 3–4x with bit-identical column and mechanism order.
  When reading a regular DEM file (`S_ISREG`) in plain two-pass mode,
  stock fallback structures are built lazily on the first `fallback == 1`
  shot with full deferred observable width preserved.
- **Portable runtime SIMD dispatch (`UHR_PBP3_SIMD`):**
  Single-shot BP kernels (`bp_var_top`, `check_sweep_single`,
  `bp_bottom_and_eval`) dispatch at runtime via `__builtin_cpu_supports`
  (`avx512f` -> `avx2` -> `scalar`) on x86_64 and NEON on ARM64, using
  cached `SubProblem::c_rows_unique`, single-pass cached `row_in`,
  ordered `< 0.0f` sign comparisons, and strict `-ffp-contract=off`
  operation ordering. Override with `UHR_PBP3_SIMD=auto|scalar|sse|avx2|avx512`.
- **Optional cross-shot SoA batching (`UHR_PBP3_BATCH`):**
  S0-first cross-shot SoA (`px1_batch_soa.hpp`) defaults to `0` (OFF) on
  all architectures (`x86_64` and `ARM64`). On x86_64, intra-row
  AVX2/AVX-512 single-shot kernels are faster and accelerate isolated
  `B = 1` tail shots; on ARM64, `UHR_PBP3_BATCH=1` gives 1.3–1.7× on
  typical `PPM_X` batches but restarts non-converged extreme tail shots
  in scalar mode, so keeping the default OFF guarantees no tail
  regression on any platform. Override with `UHR_PBP3_BATCH=0|1`.
- **FP-contraction guard (`-ffp-contract=off`):**
  `px1_simd.hpp` rejects `-ffast-math` at compile time (`#error`) and
  runs a zero-cost startup probe (`px1_simd::assert_no_fp_contraction`)
  that aborts with exit code 2 (`ERROR: FP_CONTRACT_ENABLED`) if the
  binary was compiled with FP contraction enabled on an FMA-capable CPU.
- **Deterministic bounded-iteration preset (`UHR_TELE_PRESET=pbp3_bounded`, DS1 Track B):**
  Opt-in CPU-clock-independent bounded-iteration variant (`helper_n_legs=120`,
  `helper_s_stop=10`, `target_n_legs=200`, `target_s_stop=20`; overridable via
  `UHR_PBP3_HELPER_N_LEGS`, `UHR_PBP3_HELPER_S_STOP`, `UHR_PBP3_TARGET_N_LEGS`,
  `UHR_PBP3_TARGET_S_STOP`). When a pass hits its leg cap with at least one
  valid leg, it returns the lowest-cost valid leg found plus S3 BnB polish;
  otherwise it falls through deterministically to S2a/S2b/S2c/S3 (and to stock
  PX1 if Pass 1 helper fails validation). Under `UHR_RG_TIMING=1`, bounded mode
  appends `b_trig=0|1 h_trig=0|1 t_trig=0|1` to `RG_SHOT` (shots with `b_trig=0`
  are bit-identical to `pbp3`). **Note:** `pbp3_bounded` is a distinct decoder
  object from `pbp3` and `dmem_relay_px1_two_pass`; never mix its shard counts
  with frozen or Track A shards.
- **Unit and regression tests:**
  ```sh
  PYTHONPATH=tools python3 -m unittest \
    ftqc_decoders.test_pbp3 ftqc_decoders.test_px1_two_pass ftqc_decoders.test_px1_simd
  ```

## Bounded-iteration two-pass preset (`pbp3_bounded`)

`UHR_TELE_PRESET=pbp3_bounded` is an opt-in deterministic bounded-iteration two-pass
preset (`helper_s_stop=10`, `helper_n_legs=120`, `target_s_stop=20`, `target_n_legs=200`).
It is off by default and must be selected explicitly. Cross-shot batching is disabled
whenever bounded caps are active.

- **Distinct decoder object:** `pbp3_bounded` changes predictions relative to frozen `pbp3`
  and output-identical Track A. Never mix shards decoded with `pbp3_bounded` into a card
  whose shards were decoded with frozen `pbp3` or Track A. Any card using `pbp3_bounded`
  must start from shard zero with its own `card_digest`, per-platform `--prepare-cache`,
  and external trusted `--cache-stamp`.
- **Validated scope (`BB288` and exploration):** In paired holdout testing on `BB288`,
  `pbp3_bounded` produced `0` regressions in `6,000,000` pairs across all six contexts
  (one-sided 95% Clopper-Pearson upper bound on added regressions `4.99e-7` over `6.0M`
  pairs, `7.49e-7` over `4.0M` `PPM_X` pairs, and `1.50e-6` per `2.0M` basis).
- **Not valid for `PP576` certification:** In `1,000,000` paired `PP576 PPM_X` shots,
  `pbp3_bounded` had `9` failures against `3` for the uncapped reference (`7` regressions
  against `1` repair, net `+6.0e-6`, exact one-sided McNemar `p = 0.0352`, two-sided
  `p = 0.0703`), breaching the pre-registered net-added-rate limit. Do not use
  `pbp3_bounded` for `PP576` certification.
- **Code-size refusal guard:** Both `hybrid_card_decoder` and the card launcher refuse
  `pbp3_bounded` on models exceeding the validated `BB288` envelope
  (`num_detectors <= 32768`, `num_observables <= 64`, `num_mechanisms <= 1500000`) with
  exit code `2` and `ERROR: PBP3_BOUNDED_SIZE_REFUSED` unless
  `UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED=1` (or `--allow-unvalidated-size` in the launcher)
  is passed explicitly for exploration.
