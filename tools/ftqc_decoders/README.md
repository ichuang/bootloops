# ftqc_decoders

Code and circuit distance describe an ideal minimum-weight decoder.
`ftqc_decoders` checks concrete polynomial-time decoders instead. Given a CSS
code from `ftqc_codes`, a circuit record model from `ftqc_faults` or
`ftqc_extractors`, a surgery cone with metachecks, or a Stim `.dem` file, it
runs decoders in exact arithmetic, certifies that every pattern up to a small
radius is corrected or returns the pattern that is not, finds trapping-set
witnesses, computes logical-error bounds under printed assumptions, a
two-sided linked-cluster enclosure for localized decoders and two bounds to
all orders (`matching_peierls` for surface-code memory and other graphlike
circuits, `cluster_cert` for qLDPC codes under a provably local decoder), and
audits the output of external decoders such as Tesseract. Results are
`ftqc_decoders-receipt-1` receipts.

## Optional native acceleration

The [AVX2 sweep](GUIDE.md#optional-avx2-check-sweep) processes independent
destinations within each PX1 check. Build explicitly with
`-DBOOTLOOPS_PX1_AVX2`. Verify scalar parity on each intended platform.

## Experimental Frontier decoder

`python3 -m ftqc_decoders frontier INPUT.json` decodes the integer syndrome of
an explicit column model. Priors must be quoted exact strings such as `"1/100"`.
The optional native backends can be built with `make -C tools/ftqc_decoders/accel
frontier_exact frontier_bp`; each of `frontier_transfer` and `frontier_arb` additionally requires FLINT 3 via
`pkg-config`. Run the Frontier battery with `make -C tools/ftqc_decoders/accel
frontier-test`; native parity tests require the corresponding `GFI_BINARY`, `GFI_TRANSFER` and
`GFI_BP` environment variables. This experimental decoder has no certified price card.
See [GUIDE.md](GUIDE.md#experimental-frontier-cli).

## Quickstart

From the BootLoops repository root:

```sh
export PYTHONPATH=tools
work=$(mktemp -d)

# 1. Run the battery (a few seconds)
python3 tools/ftqc_decoders/selftest.py

# 2. Expose a weight-3 symmetric split-stabilizer trapping set on BB144 [[144,12,12]]
#    under plain BP, and check that Relay-BP, BP+LSD and BP+OSD each correct it.
#    The fixture retains its original filename. Its problem.kind field selects bb144.
python3 -m ftqc_decoders check tools/ftqc_decoders/examples/bb72_trapping_set.json -o "$work/bb144-trap.json"
python3 -m ftqc_decoders verify "$work/bb144-trap.json"

# 3. Export BB144 [[144,12,12]] to Stim .dem and decode with audited Tesseract
#    Run this optional example with stim and tesseract-decoder installed.
python3 -m ftqc_decoders convert-dem --code bb144 -o "$work/bb144.dem"
python3 -m ftqc_decoders decode \
  --code "$work/bb144.dem" --faults 0,18,41 --decoder external:tesseract
```

## Included Decoders & Verifiers

| Algorithm / Study | Module | Primary References |
|---|---|---|
| `bp_osd` (`NMS` & exact-$\mathbb{Q}$ Sum-Product + `OSD-0`/`OSD-CS`) | `bp_osd.py` | [Panteleev & Kalachev 2021](https://arxiv.org/abs/1904.02703) · [Roffe et al. 2020](https://arxiv.org/abs/2005.07016) |
| `bp_lsd` (Localized Statistics Decoding, on-the-fly cluster `GF(2)`) | `bp_osd.py` | [Hillmann et al. 2025](https://arxiv.org/abs/2406.18655) |
| `fr_exact`, `fr_plain`, `fr_guided_single`, `fr_guided` (class sums) | `frontier_decode.py` | [Frontier](https://arxiv.org/abs/2606.20513) and [Guided Frontier](https://arxiv.org/abs/2612.15295) |
| `relay_bp` (Disordered-memory message passing without `OSD`) | `relay_bp.py` | [Müller et al. 2025](https://arxiv.org/abs/2506.01779) · [Bravyi et al. 2024](https://arxiv.org/abs/2308.07915) |
| `union_find` & `belief_find` (Half-edge peeling + hypergraph `GF(2)`) | `union_find.py` | [Delfosse & Nickerson 2021](https://arxiv.org/abs/1709.06218) · [Delfosse, Londe & Beverland 2022](https://arxiv.org/abs/2103.08049) |
| `mwpm` (Disjoint-lineage Blossom with LP strong-duality check) | `mwpm.py` | [Dennis et al. 2002](https://arxiv.org/abs/quant-ph/0110143) · Edmonds (1965) |
| `ssf` & `metacheck_decode` (Single-shot HGP + 2-stage surgery repair) | `ssf_metacheck.py` | [Leverrier, Tillich & Zémor 2015](https://arxiv.org/abs/1504.00822) · [Cowtan et al. 2025](https://arxiv.org/abs/2510.14895) |
| `sat_mwd` (Inhomogeneous Sinz-CNF + `ftqc_codes.lrat` optimality proof) | `sat_mwd.py` | [Berent et al. 2024](https://arxiv.org/abs/2303.14237) · Sinz (2005) |
| `hybrid_card_decoder` + `tesseract_core.hpp` (3-stage Projected Telescope -> Unprojected Y-Correlated Telescope -> zero-dep C++17 Tesseract A* with admissible `f(n) >= C_tel` pruning) | `accel/tesseract_core.hpp`, `accel/hybrid_card_decoder.cpp` | [Beni et al. 2025](https://arxiv.org/abs/2503.10988) · [Grbic et al. 2026](https://arxiv.org/abs/2602.02985) |
| `external:tesseract`, `pymatching`, `ldpc_*`, `chromobius` + `Sinter` | `adapters/` | [Beni et al. 2025](https://arxiv.org/abs/2503.10988) · [Higgott & Gidney 2025](https://arxiv.org/abs/2303.15933) |
| `matching_peierls` (non-backtracking walk sum with a Collatz–Wielandt spectral tail, for graphlike circuits) | `matching_peierls.py` | [Dennis et al. 2002](https://arxiv.org/abs/quant-ph/0110143) |
| `stitched_peierls` (`hybrid_mwpm` on $\mathcal{E}_{\le 2} + \sum q_h$ and unsplit `hypergraph_mwd` on $G_{\text{mech}}^1$; forbids edge splitting `C61`) | `stitched_peierls.py` | Shalby et al. `2610.21357` · Kovalev & Pryadko `1208.2317` |
| `cluster_cert` (exhaustive connected-cluster enumeration under a `localized` decoder, lattice-animal tail) | `cluster_cert.py` | [Kovalev & Pryadko 2013](https://arxiv.org/abs/1208.2317) · [Gottesman 2014](https://arxiv.org/abs/1310.2984) |
| `relay_bp_exact` (exact-integer disordered-memory Relay-BP + GF(2) OSD-0/CS/E + Proofreader Host #2) | `accel/relay_bp_exact.cpp` (C++17, zero-float) | [Müller et al. 2025](https://arxiv.org/abs/2506.01779) |
| `two_stage` (Relay-BP followed by ILP or OSD Stage 2) | `two_stage.py` (Python, exact) | [Müller et al. 2025](https://arxiv.org/abs/2506.01779) |
| `open_ilp` (optional HiGHS / OR-Tools minimum-weight decoder) | `open_ilp.py` (Python, optional solver) | — |
| `proofreader` (verified-proposal exact-integer cost arbiter, triggers, `pr_sf`, `int64` trees, pluggable Host #1 `hybrid_card_decoder` & Host #2 `relay_bp_exact`, standalone CLI) | `proofreader.py`, `accel/proofreader.hpp`, `accel/proofreader_cli.cpp` | PV1 · PP1–PP3 · PV2 |
| `tanner_local`, `local_cluster_decoders`, `automorphisms`, `wave2_candidates`, `run_wave2_decoder`, `orbit_cluster_enum`, `tesseract_core_cli` | `tanner_local.py`, `local_cluster_decoders.py`, `automorphisms.py`, `wave2_candidates.py`, `run_wave2_decoder.py`, `accel/orbit_cluster_enum.cpp`, `accel/tesseract_core_cli.cpp` | Campaign utilities & C++17 accelerators |
| `certify_radius`, `trapping_set`, `enclose_*`, & sibling bridges | `effective_distance.py`, `enclosures.py`, `bridges.py` | [Poulin & Chung 2008](https://arxiv.org/abs/0801.1241) · [Raveendran & Vasić 2021](https://arxiv.org/abs/2012.15297) · [Gottesman 2014](https://arxiv.org/abs/1310.2984) |

The [joint carry decoder bound](CARRY_BOUND.md) certifies perfect minimum-weight CSS recovery for punctured Reed–Muller blocks sharing faulty coordinates. It includes coherent inter-block residuals and a composable local stochastic or independent-mark bound.

See [GUIDE.md](GUIDE.md) for full CLI options, receipt fields, operational-vs-postselected semantics, and the complete bibliography, and [../FTQC.md](../FTQC.md) for cross-tool workflows with `ftqc_codes`, `ftqc_faults.audit`, `ftqc_extractors`, `ftqc_gadgets`, `ftqc_compose`, and `ftqc_uncompute`.

The [terminal decoder for binary functions of Pauli errors](../ftqc_experimental/gadgets/BCH_FUSED.md#terminal-error-correction) uses measured stabilizers, minimum-weight Golay/QR cosets and a verified full-rank binary system.

The [four-carry decoder](../ftqc_experimental/compose/PACKED_FOUR_WINDOW.md) combines physical zero-bus readout with a Golay margin bound conditioned on the number of negative children.

## Two Relay-BP Implementations & External Decoders Not Included

Two distinct Relay-BP implementations live in `ftqc_decoders`:
1. **Exact-integer Relay-BP** (`relay_bp.py` and `accel/relay_bp_exact.cpp`, bit-exact parity, zero IEEE-754 floats; supports Proofreader Host #2 via `--proofread-arm`).
2. **Double/float card-decoder Relay-BP** (inside `accel/hybrid_card_decoder.cpp` stages S0–S3, supporting presets `dmem_relay_v1`, `dmem_relay_serial`, `dmem_relay_px1`, and Proofreader Host #1).

Other external/campaign decoders studied in literature or separate repos are not included in this package. See [GUIDE.md](GUIDE.md) for the complete decoder map, cascade diagram, all Proofreader arms, presets, and environment variables.
