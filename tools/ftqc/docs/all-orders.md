# Surface codes and qLDPC codes to all orders

Back to the [FTQC guide](../../FTQC.md).

Radius certificates stop at small numbers of faults. This page explains the engines that bound the
logical error rate for any number of faults, with an example of each.

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

![Status of three code families under closed-box exact-rational certification at p = 10⁻⁴](../../figures/ftqc-code-family-verdict.png)

The methods in the example pages count faults globally: a block fails when more than
t faults land anywhere in it. That works for concatenated codes, whose blocks
are small. It fails for surface codes and qLDPC codes, for five reasons:

1. **The global binomial wall.** A distance-19 surface-code memory has about
   57,000 locations. At p = 10⁻⁴ the expected number of faults (about 5.7)
   already exceeds what any global count can tolerate. The binomial tail never
   falls below 2 × 10⁻⁴ and rises with d (to 6 × 10⁻² at d = 19), although
   the faults are far apart and harmless.
2. **Hooks and time boundaries.** Syndrome extraction uses CNOTs inside the
   block over many rounds, so single faults spread ([hook example](examples-ftqc_faults.md#find-a-hook-in-a-surface-code-schedule)).
3. **Degeneracy.** The lightest stabilizers weigh no more than d, which breaks
   the locality lemma used for Steane, Golay and QR-47, and qLDPC blocks hold
   several logical qubits.
4. **Decoder non-locality.** Cluster factorization needs a local decoder, and
   global decoders such as BP+OSD do not have one.
5. **Ideal boundaries and heuristic magic.** Surgery receipts assumed clean
   inputs and resets, and factory pipelines used the unproved formula
   0.1(100p)^((d+1)/2).

Four engines replace global counting with Peierls-type sums over connected
fault structures. The physical idea is that a logical failure needs a
*connected* chain of faults spanning the code, and the number of such chains
of length L grows only exponentially in L while each costs p^(L/2). Below a
certified spectral radius the sum converges, and the bound decays
exponentially in d instead of saturating.

## Surface-code memory: `matching_peierls`

`ftqc_decoders.matching_peierls` takes a scheduled circuit, projects it onto
one Pauli sector, checks that every fault mode is graphlike (it flips at most
two detectors), and builds the matching graph. It then:

1. computes the exact circuit distance d_circ by a shortest-path search on a
   two-sheet cover of the graph, with a replayable fault witness;
2. sums the weights of all non-backtracking odd-parity walks of length
   d_circ … ℓ by dynamic programming in rational arithmetic, where a walk of
   length L is charged by a Chernoff bound for ⌈L/2⌉ of its faults occurring;
3. bounds every longer walk with a geometric tail, using an explicit rational
   vector u > 0 that certifies a Collatz–Wielandt spectral radius
   ρ_ub = max (Tᵀu)_e / u_e < 1 for the non-backtracking transfer matrix T.

`verify` replays the whole computation, and the self-test checks that a
forged spectral bound is refused. The bound
holds for equal-weight minimum-weight matching, under independent
depolarizing noise or under local-stochastic noise.

```sh
echo '{"study": "matching_peierls", "physical_p": "1/10000", "noise": "depolarizing",
       "problem": {"kind": "surface_memory", "distance": 7, "rounds": 7, "basis": "Z"}}' > "$out/mp.json"
python3 -m ftqc_decoders check "$out/mp.json" -o "$out/mp-receipt.json"
python3 -m ftqc_decoders verify "$out/mp-receipt.json"
```

For a distance-7, seven-round memory (2,996 locations) this certifies
d_circ = 7, ρ_ub ≈ 0.236 and a Z-sector logical error rate of at most
9.8 × 10⁻⁷ at p = 10⁻⁴, in under a second. Changing the schedule to the
hook-aligned order of the [hook example](examples-ftqc_faults.md#find-a-hook-in-a-surface-code-schedule) drops d_circ from 3 to 2.

![Certified logical error upper bound against surface-code distance at p = 10⁻⁴](../../figures/ftqc-surface-peierls-scaling.png)

*Certified logical error upper bound (vertical axis, p = 10⁻⁴) against
rotated surface-code distance d, for memory and two-patch surgery. Under
local-stochastic noise the default walk length (ℓ ≈ 40) leaves a plateau;
extending it to ℓ = 75–85 restores exponential decay.*

Across a sweep of d = 3 … 27, memory crosses 10⁻¹⁰ per sector at **d = 13**
(1.3 × 10⁻¹¹, depolarizing) and **d = 17** (3.8 × 10⁻¹¹,
local-stochastic). The global binomial bound at the same p is above 10⁻⁴ for
every d.
[Guide](../../ftqc_decoders/GUIDE.md#matching-graph-peierls-enclosure-matching_peierls)

## qLDPC codes: `cluster_cert`

qLDPC checks have weight six or more, so fault modes are hyperedges and
`matching_peierls` refuses them (`NON-GRAPHLIKE-MECHANISM`).
`ftqc_decoders.cluster_cert` instead requires a decoder that is provably
local: a base decoder such as BP+OSD or BP+LSD wrapped in `localized(...)`
with a stated detector range (a bare global decoder is refused). It enumerates every connected cluster
of fault mechanisms up to a stated size, each counted once at its smallest
root. The largest size with no failing cluster is the certified cluster
radius t_cl. Larger clusters are charged by a lattice-animal tail. The
enumeration shards over roots, so it can be spread across a batch cluster
and the shards replayed.

```sh
echo '{"study": "cluster_cert", "physical_p": "1/10000", "noise": "depolarizing",
       "decoder": {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2},
       "max_cluster_size": 2, "problem": {"kind": "bb72", "sector": "Z"}}' > "$out/cc.json"
python3 -m ftqc_decoders check "$out/cc.json" -o "$out/cc-receipt.json"
python3 -m ftqc_decoders verify "$out/cc-receipt.json"
```

On [[72,12,6]] this enumerates 2,628 clusters in a few seconds and certifies
t_cl = 2. Earlier global-OSD runs on BB144 enumerated 497,712 clusters of
size at most three and found **144 failing clusters of weight three** (`t_cl = 2`,
`ler_hi = 1.862e-9`), which were single-group BP+OSD trapping sets. With exact
local minimum-weight decoding (`local_mwd`) wrapped in G-equivariant
localization (`equivariant_localized`) and Burnside automorphism orbit
compression (`use_orbits=True`), all weight-three and weight-four failures on
static BB144 disappear: enumerating 498,685,116 clusters through size five
(`18,220,518` raw orbit-compressed evaluations, 27.4× compression) certifies
**t_cl = 4** and tightens the BB144 static bound at p = 10⁻⁴ by five orders of
magnitude to **1.221 × 10⁻¹⁴**. For circuit-level qLDPC memories
(`qldpc_memory`), the unweighted scalar tail falls below 10⁻⁴ when degree D
reaches several hundred, whereas the heterogeneous Kotecký–Preiss tree verifier
(`kp_threshold_p`) paired with depth-optimal parallel BB/colored schedules
(`schedule="bb_parallel"`) lifts certified circuit-level thresholds above
10⁻⁴ (`4.0 × 10⁻⁴` on `bb54_parallel_r2`, `3.0 × 10⁻⁴` on `bb72_parallel_r2`,
`1.5 × 10⁻⁴` on `bb144_parallel_r2` under depolarizing noise) and certifies
`t_cl = 2` (`0` fails through weight two) through weight three on `bb54_parallel_r2`
(`34.9M` clusters) and `bb72_parallel_r2` (`82.8M` clusters) as well as
`gb54_parallel_r2` (`w = 2`). Combining exact failing cluster weights with the
exact heterogeneous elementary symmetric remainder `het_binom` (`e_{s_rem}(q)`)
and `evaluate_cluster_polynomial` tightens `p = 10⁻⁴` circuit bounds by `62–65×`
on `bb54_parallel_r2` (**3.088 × 10⁻⁶**, within `1.54×` of independent Stim+`ldpc`
BP+OSD Monte Carlo `2.0 × 10⁻⁶`) and `bb72_parallel_r2` (**9.447 × 10⁻⁶**), and
`7.3×` on `bb144_parallel_r2` (**2.466 × 10⁻³**). By contrast, the irregular
non-Abelian two-round colored `HGP58` circuit exposes weight-one failures
(`t_cl = 0`) at detector range two (`1.247e-2` bound vs `1.10e-2` same-decoder
MC, `1.13×` tightness). `hypergraph_peierls` provides the companion
optimal-MWD Peierls bound on G_mech^1 (`optimal_mwd_theoretical_ceiling`), and
`matching_peierls` auto-extends `l_exact` to suppress local-stochastic
truncation plateaus.
[Guide](../../ftqc_decoders/GUIDE.md#hypergraph-cluster-peierls-enclosure-cluster_cert)

Stored Kotecký–Preiss witnesses (`kp_witness`, `kp_threshold_witness`) let
`evaluate_cluster_polynomial` check a bound below threshold without solving
the condition again (`FORGED-KP-WITNESS` on tamper), and
`solve_orbit_kp_tree_witness` searches for a threshold over mechanism orbits.
Optional C++17 orbit-shard searches (`ftqc_decoders/accel/orbit_cluster_enum.cpp`,
`ftqc_codes/accel/orbit_minweight_fast.cpp`) agree bit for bit with the
Python reference (`python3 -m unittest ftqc_decoders.test_cpp_accel`).

The cluster bound has a ceiling. When every fault mechanism of a window
interacts with every other, which happens once three steps on the
interaction graph cover the block, the Kotecký–Preiss condition holds only
while the whole window carries less than about e⁻¹ ≈ 0.37 expected fault
weight. Registry thresholds of 18 of 26 static codes sit within 5% of that
line. Codes of rate near one half at n ≥ 1000 are past it; the companion
package [`ftqc_non_css`](examples-ftqc_non_css.md)
handles them with a different decoder.

## Lattice surgery without ideal resets: `windowed-cluster`

A computation is a sequence of surgery operations, and in a real schedule no
operation starts from a freshly reset code. The `windowed-cluster` study of
`ftqc_compose` cuts the space-time schedule into overlapping windows, each a
commit region plus a buffer of at least d rounds, and prices each window with
`matching_peierls` (surface) or `cluster_cert` (qLDPC). Adaptive choices are
covered by taking the worst history for each window. The study refuses a
schedule with a qubit collision, a non-nearest-neighbour gate on the 2D grid,
a waiting wire without an idle, feed-forward used before its latency has
elapsed, or a buffer shorter than d. One construction matters: the gauge
fix-ups after a split are tracked in the classical Pauli frame instead of
being applied as gates. That keeps both sectors graphlike, which
`matching_peierls` needs.

Certified results at p = 10⁻⁴: a two-patch surgery crosses 10⁻¹⁰ at
**d = 17** (2.0 × 10⁻¹¹), and a continuous three-patch ZZ → XX sequence with
no intermediate reset crosses at **d = 19** (5.1 × 10⁻¹²), both under
depolarizing noise. Adaptive two-window surgery on HGP8, BB18, and 7-tick
`bb_parallel` BB54 is verified under Burnside orbit compression to leave the
spectator logical qubits untouched while keeping `kp_threshold_p > 10⁻⁴`
(`4.00 × 10⁻⁴` on BB54 `bb_parallel` with local MWD, yielding convex two-window
total error `3.880 × 10⁻⁴` at `w = 2`).

```sh
python3 -m unittest ftqc_compose.test_windowed_cluster
```

[Guide](../../ftqc_compose/GUIDE.md#windowed-spacetime-composition-windowed-cluster) ·
[Surgery interface](../../ftqc_gadgets/SURGERY.md)

## Closed-box surface magic factories

`ftqc_compose.surface_magic_factory` builds non-Clifford resources for
surface codes without the heuristic formula. It certifies an explicit
corner injection of |T⟩ on the 2D grid, with idles on every untouched qubit,
then feeds it through 15-to-1 Reed–Muller distillation and an 8-to-CCZ stage,
pricing every memory and surgery window in each stage with `matching_peierls`.
It reports a lower bound p_acc on acceptance, and `algorithm-cert` charges
the retry-exhaustion tail (1 − p_acc)^K for the declared retry cap K. At p = 10⁻⁴ (depolarizing), a
`surface-ccz` factory with distances (11, 17, 21) delivers a CCZ with error at
most **3.1 × 10⁻¹³** and acceptance at least 0.9165, in 60,692 qubits and 310
ticks. Magic-state cultivation (`msc3_z_flagged`) is refused in closed-box
mode (`CULTIVATION-ESCAPE-GAP`): its distance-3 check is exact, but the escape
to a large patch has no all-order bound yet.

Strengthened surface-code competition pipelines extend this framework with
Theorem S1-C corner-postselected injection and expansion (`certify_surface_t_injection_and_growth`),
eleven compiled recycled-PPR and two-stage factories verified by exact $\mathbb{Z}[\omega]$
replay (`certify_surface_ppr_factory`, `certify_surface_two_stage_ccz_factory`),
exact binomial pooled retry banks with corridor mux/drain and spectator `surface_memory`
accounting (`retry_mode="pooled"`, `min_spectator_memory_windows`), and J3 5-rate
exact Bernoulli Peierls bounds (`matching_peierls`, `mgf_mode="bernoulli"`),
guarded by controls `C53`–`C60`.

```sh
python3 -m unittest ftqc_compose.test_surface_magic_factory
```

[Guide](../../ftqc_compose/GUIDE.md#closed-box-surface-magic-factory--algorithm-cert-engines)
