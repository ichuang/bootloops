# Non-CSS and rate-one-half codes: `ftqc_non_css`

Back to the [FTQC guide](../../FTQC.md).

Why this package is separate, how it works, an example, and the conditions on its bounds. The reference is the [`ftqc_non_css` guide](../../ftqc_non_css/GUIDE.md).

Run the commands from the repository root, in the order shown, after this setup:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
```

The eight core packages are built around CSS codes. Non-CSS stabilizer codes
are a far larger family and much less explored, and the codes of highest
rate push the core bounds past their limit. `ftqc_non_css` covers that
ground as a separate, loosely coupled package: it edits none of the eight,
borrows only the LRAT checker of `ftqc_codes` and the receipt provenance of
`ftqc`, and connects to the rest at two points.

## Why a separate tool

Two things stop the core tools.

1. **The CSS split.** The core tools treat a Pauli error as an X part and a Z
   part. A Y fault then counts twice, or as two independent events, and a
   code whose checks mix X and Z (for example one made by folding a CSS code
   onto half as many qubits) cannot be written that way at all.
2. **The complete-graph ceiling.** A code of rate near one half with checks
   of weight 12–16 and girth six reaches nearly every qubit within three
   steps on its interaction graph. Any local decoder that needs range two or
   more then has a complete interaction graph, the Kotecký–Preiss condition
   requires p below about 1/(e n), and `cluster_cert` certifies nothing at
   n ≥ 1000 ([end of the `cluster_cert` section](all-orders.md#qldpc-codes-cluster_cert)).

## How it works

The package uses one fault per location from an exclusive set (X, Y or Z on
a qubit; one of 15 two-qubit Paulis on a gate), so a Y fault counts once,
and a two-stage decoder whose failure can be bounded.

- **Stage I** removes, inside a fixed radius, every connected cluster of at
  most t_core faults. That it never leaves such a cluster behind is a
  finite statement, checked by an LRAT refutation.
- **Stage II** handles what remains. A surviving failure now needs a
  connected cluster of at least t_core + 1 faults in a graph of bounded
  range, so the Kotecký–Preiss sum, evaluated on the orbit quotient of that
  graph, converges below a threshold that depends on the check degrees and
  t_core but not on n. The bound falls roughly as n (p/p_th)^(t_core+1).

Distances are proved as Pauli weights over the full stabilizer group, by
CaDiCaL LRAT proofs or by `SBNB1` branch-and-bound proofs sharded over
symmetry orbits, and replayed in pure Python. Extraction circuits include
Knill (teleportation) error correction for any code, Steane error
correction for CSS codes, flagged check measurement, and a verified,
priced preparation and readout for non-CSS blocks, which have no product
state to start from.

The search needs a small C++ program, which the first two commands build and select:

```sh
g++ -O3 -std=c++17 -pthread tools/ftqc_non_css/accel/symplectic_minweight.cpp -o "$out/symplectic_minweight"
export BOOTLOOPS_NON_CSS_ACCEL_BIN="$out/symplectic_minweight"
python3 -m ftqc_non_css list-codes
python3 -m ftqc_non_css prove-distance --code halved_pp52 --d-lb 7 --method bnb --out "$out/pp52.dist.json"
python3 -m ftqc_non_css certify --code halved_pp52 --d-lb 7 --t-core 2 --p 1/10000 --distance-receipt "$out/pp52.dist.json" --out "$out/pp52.json"
python3 -m ftqc verify "$out/pp52.json" --dep-dir "$out" --mode sound
```

For the non-CSS [[52,15]] code at p = 10⁻⁴ this proves `d >= 7` into a
standalone `ftqc_non_css-distance-1` receipt and binds it into a
`ftqc_non_css-percolation-2`, `ftqc_non_css-cluster-1` (`windowed-symplectic-cluster-cert`) receipt (`9.23 × 10⁻⁷` per window at `t_core = 2`,
and `1.29 × 10⁻⁸` at `t_core = 3`). `ftqc verify` replays both the KP witness
and the cited distance proof(s); unbound `--trust-d-lb` (`-1`) receipts are
flagged `CONDITIONAL: d_lb unproved` and refused under `--mode sound`.
See the [`ftqc_non_css` guide](../../ftqc_non_css/GUIDE.md#invoke) for CSS
`X`/`Z` sector binding and CaDiCaL LRAT options.

## How it connects to the core

- `python3 -m ftqc verify` and the registry replay its schemas
  (`ftqc_non_css-distance-1`, `-trapping-1`, `-percolation-1`,
  `-percolation-2`); bound `-2` receipts verify cited distance receipts
  standalone via `--dep-dir` and inside the registry without exemption,
  while legacy `-1` registry entries of kind `percolation_cert` require a
  registered distance proof when d > 3 or n > 150.
- `ftqc_compose`'s `algorithm-cert` accepts registered percolation bounds
  through the engine `windowed-percolation-cert` (receipt `ftqc_algo_cert-3`),
  which also prices verified non-CSS preparation and ancilla retries and
  counts Knill and Steane ancilla blocks in the qubit total. Controls C31–C36
  in `ftqc_compose/test_competition_exploits.py` check that forged
  automorphisms, unproved distances, forged witnesses, free preparation and
  uncosted retries are refused.

## What it has shown

Results obtained with the package:

- 84 distance proofs over 23 codes up to n = 4608: for example d ≥ 10 for the
  non-CSS Halved-PP1038 [[1038,521]], d ≥ 12 for APM1152 [[1152,580]], and
  d = 12 exactly for Halved-PP2082.
- The bound falls by a factor of 14.5 (APM1152, Steane EC) to 16.1
  (Halved-PP1038, Knill EC) per order of contraction at p = 5 × 10⁻⁶, an
  effective threshold of about 7–8 × 10⁻⁵ at n ≈ 1000, where the cluster
  bound has none.
- 48 arithmetic entries built on PP576, APM1152 and the non-CSS Halved-PP186
  [[186,65]] were certified at p = 5 × 10⁻⁶ and ε < 10⁻⁶; five entries built
  to exceed the budget were refused. Against the best earlier entries (BB72
  and GB62 with fully priced two-round extraction) they win 10 of 16 adder
  and multiplier benchmarks by 1.54–3.81× and lose six.

An audit of those scores in the companion monograph on rate and certified
threshold qualifies them. A factor 2.58 in every ratio comes from the 5-tick
Knill or Steane cycle, whose verified ancilla supply is a contract priced
as a retry tail rather than scheduled in the box. Priced the same way, the
earlier entries still lose eight benchmarks, by 1.33–2.15×, and win the
64-bit adders by 10–15%.

## Conditions to read before quoting a bound

- **Strict competition judging enforces Stage-I completeness (LRAT or Theorem D2).**
  Entries under `windowed-percolation-cert` require either a verified Stage-I
  LRAT trapping proof or a Theorem D2 `stage1_d2_cert` (`r_ball >= t_core`,
  unbounded-footprint `local_mwd_stage1_solve`, zero-spill commit) and are
  otherwise refused (`UNVERIFIED-STAGE1-COMPLETENESS`). Opt-in
  `schedule_mode="parallel_e3"` with `retry_granularity="per_cat"` provides
  verified concurrent cut-set ancilla factories (Theorem E3).
- **On `--trust-d-lb` (`-1`) receipts only, the distance is an unproved
  hypothesis** (`CONDITIONAL: d_lb unproved` in `claim` mode, refused in
  `sound` mode); default `certify` emits `ftqc_non_css-percolation-2`
  and demands verified distance receipts.
- **Circuit noise rates are pinned by the problem schema**: `ftqc_problem-3`
  supplies explicit `(p_2q, p_1q, p_idle, p_prep, p_meas)` rates and
  `ftqc_problem-2` pins uniform `p` across all five location types (refusing
  lower `p/10` rates with `NOISE-RATE-MISMATCH`); `steane_ec` uses a
  dedicated 4-tick CSS circuit (`steane_ec_<code>_dem`).
- **Scheduled ancilla factories are required for non-exhibition EC**:
  `ancilla_factory.py` compiles Shor-cat Steane/Knill preparation factories
  into `Q_peak`, `D_ticks`, residual output error, and retry tails
  (`UNCOSTED-ANCILLA-SUPPLY` if omitted).
- **Provenance and decoder**: `--strict-clean` in `ftqc_judge.py` and
  `audit_registry_provenance` refuse dirty or unpinned `bootloops` commits
  (`DIRTY-PROVENANCE`) on percolation receipts; at small n, the two-stage
  decoder bound stays 10⁴–10⁵ looser than `cluster_cert`.

[`ftqc_non_css` guide](../../ftqc_non_css/GUIDE.md)
