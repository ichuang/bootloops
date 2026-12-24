# ftqc_non_css guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md), where this package
is described in [section 10](../FTQC.md#10-non-css-and-rate-one-half-codes-ftqc_non_css).

## What it does

`ftqc_non_css` proves upper bounds on the logical failure probability of stabilizer codes that the CSS tools
cannot handle: codes whose checks mix X and Z, and codes of rate near one half with a thousand qubits or more.
It has two kinds of result:

- a lower bound on the distance of a stabilizer code, with a proof that can be replayed;
- an upper bound on the failure probability of a specific two-stage decoder at physical rate p. Stage I removes
  small connected clusters of faults, up to weight `t_core`. Stage II bounds the probability that anything larger
  is left.

The codes come from a built-in list, or from check matrices in Python. The command line covers static codes. Models
of extraction circuits, ancilla factories and preparation are reached from Python or through the component
registry of `ftqc`.

## When to use it

- The code is not CSS.
- The code is CSS, but `cluster_cert` in `ftqc_decoders` gives nothing useful at your p. This is typical at rate
  near one half and several hundred qubits or more.
- You need a replayable distance bound for a code with a symmetry group.

Use another package for these cases:

- CSS codes of small or moderate length: `ftqc_decoders` (`cluster_cert`), whose bounds are much tighter there.
- Surface codes: `ftqc_decoders` (`matching_peierls`).
- Distance intervals of CSS codes with several proof methods: `ftqc_codes`.
- One gadget on arbitrary inputs: `ftqc_gadgets`.

The bound is about this package's own decoder. It says nothing about BP+OSD or another practical decoder.

## What the output means

Distances are Pauli weights in qubits, with Y counting one. `t_core` and `w_fail` = `t_core` + 1 are numbers of
faulty locations. `ler_hi_exact` is a probability, as an exact fraction, for one block and one use of the model.
`ler_hi_dec30` and `ler_hi_dec60` are the same number rounded up.

The schema tells how much is proved:

- `ftqc_non_css-distance-1`: the distance is at least `d_lb`, with the proof inside the receipt.
- `ftqc_non_css-percolation-2`: the bound, tied by hash to distance receipts that were checked.
- `ftqc_non_css-percolation-1`: the bound under a distance that was only declared. `python3 -m ftqc verify` marks
  it `CONDITIONAL: d_lb unproved`, and refuses it in `--mode sound`.

A second condition is separate. If `claim.stage1_sha256` is empty, the bound also assumes that Stage I is complete.
Receipts from the `certify` command always have it empty.

Every refusal of the command line prints `ftqc_non_css: ` and a named reason, and exits 2. Examples:
`DISTANCE-UNBOUND` (no distance receipt was given), `DISTANCE-BUDGET-EXCEEDED` (`t_core` is too large for `d_lb`),
`KP-INFEASIBLE` (p is too large for the method), `ACCEL-NOT-FOUND` and `CADICAL-NOT-FOUND` (a missing program).

## Before you believe it

These commands need no compiler and no solver. They use a stored distance proof for the [[52,15]] code:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d); F=tools/ftqc_non_css/fixtures
python3 -m ftqc verify $F/dist_halved_pp52_d7.json
python3 -m ftqc_non_css certify --code halved_pp52 --d-lb 7 --t-core 2 --p 1/10000 --distance-receipt $F/dist_halved_pp52_d7.json --out "$out/pp52.json"
python3 -m ftqc verify "$out/pp52.json" --dep-dir $F --mode sound
python3 -m ftqc verify "$out/pp52.json"
```

The first three pass. The bound in the receipt is about 9.23e-7. The last command must be refused with
`DEPENDENCY-MISSING`, because the distance receipt was not supplied.

`verify` rebuilds the model and checks the stored bound in exact arithmetic, and it replays the distance proof in
Python. It does not prove Stage I complete.

The self-test compares the bound with the exact failure probability of the decoder on the five-qubit code and on the
Steane code, and it refuses planted defects. It needs a C++ compiler. Build both helpers first:

```sh
A=tools/ftqc_non_css/accel
g++ -O3 -std=c++17 -pthread $A/symplectic_minweight.cpp -o $A/symplectic_minweight
g++ -O3 -std=c++17 -pthread $A/symplectic_cluster_enum.cpp -o $A/symplectic_cluster_enum
BOOTLOOPS_NON_CSS_ACCEL_BIN=$PWD/$A/symplectic_minweight python3 tools/ftqc_non_css/selftest.py
```

Without `symplectic_cluster_enum` the self-test stops with an error in its last part. The checks before that part
have then passed, but no `PASS` line is printed.

## Usage

KIND: package (Python 3.10+ standard library; no floating-point literals or
`/` divisions anywhere in the package, which the selftest checks). Optional:
`cadical` for live LRAT distance proofs, and the C++17 search
`accel/symplectic_minweight.cpp` for symmetry-reduced distance proofs.
Modules: `symplectic.py` (codes and folds), `roster.py` (built-in codes),
`distance_lrat.py` (distance proofs), `bundle_dem.py` (fault model),
`schedules.py` (extraction circuits and SPAM), `contraction.py` (Stage I),
`percolation_kp.py` (Stage II), `certify.py` (driver), `selftest.py`.
`ancilla_factory.py` (ancilla factories), `symplectic_cluster.py` with
`accel/symplectic_cluster_enum.cpp` (cluster bound), `two_round_symplectic.py` (two-round
extraction). Battery class: selftest (two legs skip with a named line when CaDiCaL or
`symplectic_minweight` is absent; the last leg stops with an error when
`accel/symplectic_cluster_enum` has not been built).

`ftqc_non_css` is loosely coupled to the eight core FTQC packages. It edits
none of them, it borrows only the receipt provenance and the registry's model
builder of `ftqc`, and the LRAT checker, GF(2) algebra and code list of `ftqc_codes`, and it reaches the rest through two narrow
interfaces: its receipt schemas are replayed by `python3 -m ftqc verify`
and the registry, and its percolation bounds enter whole-algorithm
certificates through one engine of `ftqc_compose` (`windowed-percolation-cert`).

### PURPOSE

Exact upper bounds on the logical failure probability of stabilizer codes
that the core tools cannot reach: codes that are not CSS, and CSS codes of
rate near one half at block lengths n ≥ 1000.

The core tools stop there for two reasons. They split every Pauli error into
an X part and a Z part, which loses the correlation between X, Y and Z on
one qubit and has no meaning for a code whose checks mix X and Z. And their
cluster bound (`ftqc_decoders.cluster_cert`) needs the graph of interacting
faults to be sparse. In a rate-one-half code of girth six, three steps on
that graph reach almost the whole block, the Kotecký–Preiss condition then
requires p below about 1/(e n), and the bound is empty at any useful p.

This package works with the full stabilizer group and decodes in two stages.

- **Codes.** `SymplecticCode` holds a stabilizer code as pairs of X and Z
  bit masks and checks commutation, rank and logical operators exactly.
  Halving folds (plain, reversing and twisted) build non-CSS codes from
  pair-partition CSS parents; a checker verifies that a qubit permutation
  with local Cliffords is an automorphism.
- **Distance.** A lower bound d_lb by a CaDiCaL LRAT proof, or by an
  `SBNB1` branch-and-bound proof sharded over the orbits of a symmetry
  group. Both proofs are replayed in pure Python; the LRAT replay uses
  `ftqc_codes.lrat`.
- **Fault model.** Each location carries one fault from an exclusive set
  ({X, Y, Z} on a qubit, the 15 non-identity two-qubit Paulis on a gate,
  flips on a readout), so a Y fault counts once. Extraction circuits:
  Knill (teleportation) error correction for any code, Steane error
  correction for CSS codes, two-flag and cat-split check measurement, and
  verified encoded preparation and readout for non-CSS codes. Ancilla
  verification retries are priced by an explicit rejection rate and retry
  cap.
- **Stage I (contraction).** A deterministic local decoder that removes
  every connected fault cluster of weight at most t_core within a fixed
  radius. Its completeness, that no such cluster is left behind or
  mis-corrected, is a finite table checked by an LRAT refutation
  (`ftqc_non_css-trapping-1`).
- **Stage II (percolation).** Whatever survives Stage I has weight at least
  t_core + 1 in a graph of bounded range. A Kotecký–Preiss bound on the
  orbit quotient of that graph gives an exact rational U(p) whose threshold
  depends on the check degrees and t_core but not on n, and which falls
  roughly as n (p/p_th)^(t_core+1) (`ftqc_non_css-percolation-2` when
  cryptographically bound to distance receipts; `-1` when declared on trust).

### SCOPE

Qubit stabilizer codes given as check matrices, with static depolarizing
noise or one of the compiled extraction circuits above. Noise is independent
depolarizing (`iid-dep`) or local-stochastic. The decoder whose failure is
bounded is the two-stage decoder of this package, not BP+OSD or any decoder
used in practice. Built-in codes (`python3 -m ftqc_non_css list-codes`): small
references ([[5,1,3]], Steane, Shor), CSS pair-partition codes PP104, PP248
and PP576, affine-permutation-matrix codes APM1152, APM2304 and APM4608, and
halved non-CSS codes from n = 10 to n = 2082.

### USE-WHEN

- The code is not CSS (for example a halved pair-partition code).
- The code is CSS but `cluster_cert` gives nothing at the p you need because
  the interaction graph is nearly complete: typically rate near 1/2 and
  n of several hundred or more.
- You need a Pauli distance lower bound for a code of n up to a few thousand
  with a symmetry group, as a proof a verifier can replay.
- You need the cost of preparing and reading out a non-CSS block, which has
  no product-state seed and so cannot reuse CSS preparation.

### NOT-FOR

- CSS codes at small or moderate n where exhaustive cluster enumeration is
  feasible: `ftqc_decoders.cluster_cert` is 10⁴–10⁵ times tighter there
  (PP104, PP248).
- Surface codes: `ftqc_decoders.matching_peierls`.
- CSS distance intervals with several independent proof legs: `ftqc_codes`.
- Fault-tolerance properties of a single gadget on arbitrary inputs:
  `ftqc_gadgets`.
- Statements about a practical decoder such as BP+OSD. The certificate
  bounds the failure of the two-stage decoder only.

### INVOKE

From the repository root:

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d)
A=tools/ftqc_non_css/accel
# the C++ search is needed by prove-distance --method bnb, and the enumerator by selftest (a compiler is needed)
g++ -O3 -std=c++17 -pthread $A/symplectic_minweight.cpp -o $A/symplectic_minweight
g++ -O3 -std=c++17 -pthread $A/symplectic_cluster_enum.cpp -o $A/symplectic_cluster_enum
export BOOTLOOPS_NON_CSS_ACCEL_BIN=$PWD/$A/symplectic_minweight
python3 -m ftqc_non_css list-codes
python3 -m ftqc_non_css prove-distance --code halved_pp52 --d-lb 7 --method bnb --out "$out/pp52.dist.json"
python3 -m ftqc_non_css certify --code halved_pp52 --d-lb 7 --t-core 2 --p 1/10000 --distance-receipt "$out/pp52.dist.json" --out "$out/pp52.json"
python3 -m ftqc verify "$out/pp52.json" --dep-dir "$out"
python3 -m ftqc_non_css selftest
```

`prove-distance` (`--method {bnb,orbit-lrat,lrat}`, optional `--css-sector {X,Z}`,
`--threads`, `--out`; binary found via `BOOTLOOPS_NON_CSS_ACCEL_BIN`,
`BOOTLOOPS_CADICAL_BIN`, or `PATH`) proves and serializes a standalone
`ftqc_non_css-distance-1` receipt. `certify` refuses with `DISTANCE-UNBOUND`
unless `--distance-receipt PATH` (repeatable: supply both `--css-sector X` and
`--css-sector Z` receipts for CSS sector coverage, or one full-Pauli receipt) proves
`d >= d_lb`; passing `--trust-d-lb` emits an explicit conditional `-1` receipt
(accepted in `--mode claim`/`exact` with `CONDITIONAL: d_lb unproved`, and
refused in `--mode sound` with `DISTANCE-UNBOUND`). On [[52,15]] at p = 10⁻⁴,
`certify` returns U = 9.23 × 10⁻⁷ with t_core = 2 (failure needs weight ≥ 3),
and 1.29 × 10⁻⁸ with `--t-core 3`. `ftqc verify` rebuilds the fault model,
replays the KP witness, and under `-2` resolves every cited distance receipt via
`--dep-dir` (`DEPENDENCY-MISSING` if omitted); a lowered bound is refused with
`FORGED-BIPARTITE-KP-WITNESS`.

To invoke the C++ distance prover from Python (built as above
and found through `BOOTLOOPS_NON_CSS_ACCEL_BIN` or `PATH`):

```python
from ftqc_non_css.roster import get_code, get_cyclic_symmetry
from ftqc_non_css.distance_lrat import prove_orbit_distance_bnb, verify_orbit_distance_bnb_receipt

code, aux = get_code("halved_pp52")
gens, roots = get_cyclic_symmetry(code, aux)
receipt, shards = prove_orbit_distance_bnb(code, 7, gens, roots)      # C++ search, SBNB1 proof per orbit root
print(verify_orbit_distance_bnb_receipt(code, receipt, shards)["d_lb"])  # pure-Python replay: 7
```

`prove_distance_lrat` (CaDiCaL, found through `BOOTLOOPS_CADICAL_BIN` or
`PATH`) does the same without symmetry for small codes. Circuit-level
models come from `schedules.build_knill_ec_schedule`,
`build_steane_ec_schedule`, `build_two_flag_schedule` and
`build_closed_box_spam`; `certify.certify_code_percolation` accepts orbit
partitions and a Stage-I trapping receipt (`verify_lrat_trap=True`).

To use a bound in a whole-algorithm certificate, register the distance and
percolation receipts (`kind: non_css_distance`, `kind: percolation_cert`)
and name them in an `algorithm-cert` spec with
`"engine": "windowed-percolation-cert"` and `certified_percolation_terms`.
The fields each registry entry needs are checked in
`verify_registry_percolation_term` and `verify_registry_distance_entry` of
[`ftqc/registry.py`](../ftqc/registry.py); the refusals are exercised by
controls C31–C36 in `ftqc_compose/test_competition_exploits.py`.

### INPUTS

- A roster name, or a `SymplecticCode` built from (X mask, Z mask) pairs.
- p as an exact rational string (`1/10000`); floats are refused.
- d_lb, the proved distance lower bound, and t_core ≤ ⌊(d_lb − 1)/2⌋
  (`DISTANCE-BUDGET-EXCEEDED` otherwise).
- `--form`: `gint_quotient` (default, tightest), `bipartite_r_int` or
  `bipartite_r1`. `--noise`: `local-stochastic` (default) or `iid-dep`.
- Radii `--r-trap`, `--r-ball`: by default max(1, t_core) and
  max(1, ⌈t_core/2⌉), the values `ftqc verify` uses when it replays.

### OUTPUTS

JSON receipts with exact rationals and SHA-256 provenance:

| Schema | Claim |
|---|---|
| `ftqc_non_css-stabilizer-1` | a code's checks commute and have the stated n, k |
| `ftqc_non_css-distance-1` | d ≥ `d_lb`, with `proof_method` LRAT or `SBNB1`, one shard per orbit root |
| `ftqc_non_css-trapping-1` | the Stage-I table is complete up to t_core (LRAT) |
| `ftqc_non_css-percolation-1` | legacy/conditional bound (`d_lb` unproved); superseded by `-2` |
| `ftqc_non_css-percolation-2` | logical failure ≤ `ler_hi_exact` per window at p, cryptographically bound to verified `ftqc_non_css-distance-1` receipt(s) via `claim.distance_binding` |
| `ftqc_non_css-cluster-1` | cluster bound for a stabilizer code from exact enumeration up to a size, plus a tail |
| `ftqc_non_css-ancilla-factory-1` | a compiled ancilla factory: its schedule, cost, rejection rate and output error |
| `ftqc_non_css-stage1-d2-1` | Stage I is complete by a distance condition; normally embedded in a percolation receipt as `claim.stage1_d2_cert` |

`python3 -m ftqc verify` replays all of these except `-stabilizer-1`, which has no verifier, and
`-stage1-d2-1`, which is checked inside a percolation receipt or by
`contraction.verify_stage1_d2_completeness`.

In a percolation receipt, `ler_hi_exact` is the bound; `ler_hi_dec30` and
`ler_hi_dec60` are the same number rounded upward to 30 and 60 digits;
`w_fail` = t_core + 1 is the smallest failing cluster weight assumed;
`theta` and the `witness` are the Kotecký–Preiss certificate.

**Two fields decide what a percolation bound is conditional on.**
`claim.stage1_sha256` is empty unless a Stage-I completeness receipt (LRAT, or
`-stage1-d2-1`) was bound; with it empty, the bound assumes Stage I is complete.
`claim.distance_binding` (in `ftqc_non_css-percolation-2`, paired with
`diagnostics.d_lb_verified: true`) records `d_lb_proved`, `coverage`
(`"full"` or `"css_xz"`), and the SHA-256 digests and selectors of the
bound distance receipt(s). Under `--trust-d-lb` (`ftqc_non_css-percolation-1`,
`diagnostics.d_lb_verified: false`), `d_lb` was not proved and `ftqc verify`
flags `CONDITIONAL: d_lb unproved` (`REFUSED` under `--mode sound`). The
registry path (`percolation_cert`) enforces `DISTANCE-BINDING-REQUIRED` when
d_lb > 3 or n > 150 on `-1` entries and enforces full distance receipt
verification on every `-2` entry without exemption.

The CLI refuses invalid invocations cleanly with exit code 2 and a named reason.
Python API refusals raise `ValueError` with a named reason including
`DISTANCE-UNBOUND`, `CODE-RECEIPT-UNVERIFIED`, `CODE-BINDING-MISMATCH`,
`CODE-DISTANCE-UNDERPROVED`, `CSS-SECTOR-UNCOVERED`,
`NON-COMMUTING-STABILIZERS`, `NON-WEIGHT-PRESERVING-AUTOMORPHISM`,
`TRIVIAL-STABILIZER-WITNESS`, `INCOMPLETE-ORBIT-ROOTS`, `DISTANCE-REFUTED`,
`MISSING-LIVE-IDLE`, `UNCOSTED-NONCSS-SPAM`, `UNVERIFIED-NONCSS-SPAM`,
`HOOK-DISTANCE-DROP`, `UNCOSTED-RETRY-EXHAUSTION`, `NON-CSS-REQUIRES-KNILL`,
`AMBIGUOUS-TRAPPING-TABLE`, `DISTANCE-BUDGET-EXCEEDED`, `KP-INFEASIBLE` and
`FORGED-BIPARTITE-KP-WITNESS`.

### GATES

Believe a percolation bound when:

- the receipt uses `ftqc_non_css-percolation-2` (`d_lb_verified: true`) and
  `python3 -m ftqc verify <receipt> --dep-dir <dir> --mode sound` returns
  `CLAIM-EQUIVALENT` (which cryptographically replays every referenced
  `ftqc_non_css-distance-1` receipt alongside the KP witness; omitting
  `--dep-dir` or supplying a missing/tampered receipt fails with
  `DEPENDENCY-MISSING` or `CODE-RECEIPT-UNVERIFIED`, and `-1` conditional
  receipts fail with `DISTANCE-UNBOUND`);
- in Python or through the registry (`percolation_cert`), all cited distance
  receipts match both the schema `distance_binding` digests and manifest
  entry SHA-256 digests and cover the code (`full` or CSS `X` + `Z`) at
  `d_lb_proved >= d_lb`;
- for an unconditional Stage-I statement, `stage1_sha256` is non-empty
  (by LRAT this has been done only for t_core ≤ 2; the
  distance condition of `-stage1-d2-1` has no such limit).

The selftest (`python3 tools/ftqc_non_css/selftest.py`, about 7 s with both C++
helpers built)
checks:

- **Exact oracle.** On [[5,1,3]] at ten rates from 10⁻⁵ to 2 × 10⁻³, and on
  Steane at 10⁻³, U(p) is at least the decoder's exact failure probability
  computed by summing over all 4ⁿ Pauli errors, by code that does not import
  the bound solver. U(0) = 0.
- **Planted defects.** A non-commuting code, a non-automorphism, a
  stabilizer offered as a logical, an incomplete orbit-root set, a missing
  idle, free or unverified non-CSS preparation, a missing retry cap, an
  unflagged weight-12 check, Steane EC on a non-CSS code, an ambiguous
  Stage-I table, t_core too large for d_lb, a forged witness and a lowered
  bound in `ftqc verify`: each is refused with its named reason. Turning off
  Stage-I rollback on a planted false correction makes the decoder fail.
- **Monotonicity and rounding.** U falls from t_core = 1 to 2 to 3 on
  Halved-PP52, and the 60-digit bound is at most the 30-digit one.
- **Distance binding & Form B (`-2` checks, always run without C++):** bound
  `-2` round trips on [[5,1,3]], Steane (`X+Z` and `full`) and `halved_pp52`
  `SBNB1` fixture verification, `DISTANCE-UNBOUND` on unbound `certify`, `-1`
  conditional vs `--mode sound` refusal, and adversarial controls (tampered
  digests, wrong code, partial CSS `X`-only and duplicate `[X, X]`, missing/
  tampered `--dep-dir` dependency, Hadamard CSS orbit-LRAT automorphism
  rejection, duplicate orbit `roots` rejection).
- **Distance proofs** (C++ search needed): `SBNB1` proofs for [[5,1,3]],
  Shor, Halved-PP52 (d ≥ 7) and the X sector of PP104 replay; a flipped
  byte, a forged pack, a dropped shard and an inflated d_lb are refused; a
  false d = 4 on Shor is refuted. A live CaDiCaL proof and a one-bit
  tamper run when `cadical` is installed.
- **Ancilla factories and Stage-I fixtures.** `ancilla_factory.py` compiles and verifies Shor-cat Steane and Knill ancilla preparation factories with zero weight-1 spread leaks; `fixtures/stage1_*.json` replay `t_core = 1` Stage-I LRAT completeness proofs.
- **Hygiene.** No float literal, `float` name or `/` division in the
  package, and no host or user names.

The research campaign that built the package also ran 15 single-defect
mutants against the package and its four integration hooks; all 15 were
caught. That audit is not part of the battery.

### FOOTGUNS

- **`--trust-d-lb` emits an unbound `-1` conditional receipt.** `certify`
  now refuses unproved `--d-lb` by default (`DISTANCE-UNBOUND`); passing
  `--trust-d-lb` writes `ftqc_non_css-percolation-1` (`d_lb_verified: false`),
  which `ftqc verify` flags `CONDITIONAL: d_lb unproved` in `claim`/`exact`
  mode and refuses (`DISTANCE-UNBOUND`) in `--mode sound`.
- **Stage-I LRAT completeness is required in strict competition judging.**
  In `windowed-percolation-cert` (strict v3 competition mode), every
  percolation term must carry a verified Stage-I completeness proof (LRAT, or `-stage1-d2-1`)
  or it is refused with `UNVERIFIED-STAGE1-COMPLETENESS`.
- **Circuit noise rates are explicit in `ftqc_problem-3`.** Problem schemas
  may specify five explicit rates (`p_2q`, `p_1q`, `p_idle`, `p_prep`,
  `p_meas`); `ftqc_problem-2` pins uniform `p` across all five location
  types and rejects lower rates with `NOISE-RATE-MISMATCH`. Steane EC now
  uses a dedicated CSS 4-tick extraction circuit (`steane_ec_<code>_dem`).
- **Scheduled ancilla factories are required for non-exhibition EC.**
  `steane_ec` and `knill_ec` terms in strict v3 mode require compiled
  Shor-cat `steane-ancilla-factory` / `knill-ancilla-factory` boxes in
  `qldpc_factories` (contributing to `Q_peak`, `D_ticks`, residual output
  error, and `(1 - rho_rej)^(-1)` retry-tail bounds), refusing bare
  contracts with `UNCOSTED-ANCILLA-SUPPLY`.
- **Two-flag models are effective.** `two_flag_12` and `two_flag_16` raise p
  by the qubit degree and lower the distance by the hook bound; an
  unflagged weight-2 hook halves the effective distance.
- **Radii must match the replay.** Passing other `--r-trap`/`--r-ball`
  values gives a receipt `ftqc verify` may refuse.
- **Skipped legs still print PASS.** With `symplectic_cluster_enum` built but without the C++ search or CaDiCaL, the
  selftest prints `SKIP` lines and `PASS (…, n named skips)`; the distance
  proofs were then not exercised.

### KNOWN GAPS

- Stage-I LRAT completeness exists only for t_core ≤ 2 on small/halved
  codes (including 5 compact `fixtures/stage1_*.json` fixtures). Deeper
  orders (`t_core >= 3`) have no LRAT proof; in strict judging they need a
  `-stage1-d2-1` certificate.
- The bound is loose: within 7–9× of the exact failure probability on the
  smallest codes, and 10⁴–10⁵ above cluster enumeration on PP104 and PP248.
  At n ≈ 1000 its convergence stops near p ≈ 10⁻⁴.
- Distance gaps are wide above n = 1000 (Halved-PP1038: 10 ≤ d ≤ 58;
  APM4608: 11 ≤ d ≤ 290), which caps t_core.
- No Lean statements. No percolation certificate for the fully priced
  two-round extraction circuits used by the core qLDPC entries.
- `certify` builds the static model only; circuit models are reached from
  Python or through the registry.

### Results

From the campaign that built the package (December 2026; the monographs
*Non-CSS percolation FTQC* and *Rate on trial* in the research repository):

- **Distances.** 84 proofs over 23 codes up to n = 4608, including d ≥ 10
  for Halved-PP1038, d ≥ 12 for APM1152, d ≥ 11 for APM2304 and APM4608,
  and d = 12 exactly for Halved-PP2082.
- **Percolation.** The bound falls by a fixed factor per contraction order:
  14.5 for APM1152 with Steane EC and 16.1 for Halved-PP1038 with Knill EC
  at p = 5 × 10⁻⁶, an effective threshold of about 7–8 × 10⁻⁵ at n ≈ 1000.
- **Whole algorithms.** 48 arithmetic entries using PP576 [[576,148]],
  APM1152 [[1152,580]] and the non-CSS Halved-PP186 [[186,65]] were accepted
  at p = 5 × 10⁻⁶ and five over-budget entries were refused. They beat the
  earlier best entries on 10 of 16 adder and multiplier benchmarks by
  1.54–3.81× and lose the other six. A factor 2.58 of every ratio comes from
  the 5-tick Knill/Steane cycle with its ancilla supply under contract
  (FOOTGUNS); priced the same way, the earlier entries still lose 8
  benchmarks by 1.33–2.15× and win A3 and B3 by 10–15%. With a surface-code
  CCZ factory instead of a PP576 one, Halved-PP186 costs 199–437× the
  earlier best entry.

### Change log

- 2026-12-07. Symplectic cluster certificates, flagged 2-round non-CSS extraction, compiled Mode S2 SPAM, and cross-code composition (Theorems N1-N4):
  - **Theorem N1 (`symplectic_cluster.py`, `accel/symplectic_cluster_enum.cpp`, schema `ftqc_non_css-cluster-1`)**: exact $G^R_{\mathrm{loc}}$ ($R = \max(r+1, 2r_{\mathrm{ball}})$) connected-cluster enumeration & channel-monomial polynomial evaluation with `w_l = q_l` Kotecky-Preiss remainder (`evaluate_symplectic_cluster_polynomial`, C++/Python `diffs == []` parity).
  - **Theorem N2 (`two_round_symplectic.py`)**: `build_two_round_symplectic_circuit` and `audit_two_round_hooks` compiling $k_{\mathrm{flag}}$-flagged 2-round extraction `SyncCircuit`s with noisy initial `PREP` and 1-tick terminal stabilizer/observable boundary readout (`d_circ >= 3`, zero undetectable weight-1/2 hooks).
  - **Theorem N3 (`compile_verified_s2_spam_circuit` in `schedules.py`)**: compiles offline-`per_cat` Verified Mode S2 SPAM over $\mathcal{S} \cup \{\overline{Z}_1, \dots, \overline{Z}_{k_{\mathrm{used}}}\}$ (`noncat_p_sum < 1/2`, `max_rho_cat < 1/2`), enforces cross-code CSS `oratomic-5block-ccz` pinned rates, bridge footprint $\ge \max(2n_{\mathrm{data}}, n_{\mathrm{fac}})$, non-double-counted data allocation, and explicit `cross_code_bridge` error accounting in `windowed-percolation-cert` and new engine `windowed-symplectic-cluster-cert`.
  - **Symmetry helpers (`symplectic.py`, `roster.py`)**: `find_verified_fold_automorphisms` and `get_distance_symmetry_roots` with honest full-root fallback on asymmetric reversing folds.
  - **Tests (`check_p9_symplectic_cluster_and_two_round`, `C77`-`C84`)**: verified exact $4^5$ dominance, C++/Python shard parity, hook audits, Mode S2 refusals, cross-code bridge bounds, and Form N4-A recycled `parallel_e3` causality.

- 2026-12-06. Ultra-high-rate competition strengthening (Theorem D2 & Theorem E3):
  - **Theorem D2 (`local_mwd_cert`, schema `ftqc_non_css-stage1-d2-1`)**: added `require_complete_ball` on `StageIConfig` (`r_ball >= t_core`), `local_mwd_stage1_solve` (unbounded-footprint Stage-I decode over `candidate_pool`), `certify_stage1_local_mwd_completeness` (checking zero-spill commit and enumerating all ball clusters `<= t_core`), and `verify_stage1_d2_completeness`. Both `certify_code_percolation` (`stage1_completeness_mode="local_mwd_cert"`) and `ftqc.registry` accept verified Theorem D2 certificates for arbitrary `t_core` alongside Stage-I LRAT proofs.
  - **Theorem E3 (`parallel_e3` & `per_cat` retries)**: extended `ancilla_factory.py` with edge-colored parallel cut-set verification (`DEFAULT_CUTSET_12`, `default_cutset_for_weight` using a 5-cut for `w=8` so `max_w[k] <= k` for all `k <= 4`, `check_e3c_precondition`, `verify_cat_cutset_spread`) and JIT-pipelined `schedule_mode="parallel_e3"` / `retry_granularity="per_cat"` compilation for Steane and Knill ancilla factories.
  - **Two-round unflagged control (`build_two_round_percolation_schedule`)**: added `model_scope="two_round"` in `schedules.py`, `certify.py`, and `ftqc/registry.py` with zero ancilla contract (`rho_rej = 0`).
- 2026-12-06. Competition judge hardening (J1-J4): fixed Theorem A Stage-I
  connected-fault symmetry & full trap-observable clauses in
  `contraction.py`; separated CSS 4-tick `build_steane_ec_schedule`
  (`steane_ec_<code>_dem`) and fixed `2 * ci` Knill wire-B idle in
  `schedules.py`; added compiled/verified `ancilla_factory.py` with
  Shor-cat spread-1 checks and Ng-Preskill retry budgeting; generated five
  `t_core = 1` Stage-I LRAT fixtures in `fixtures/stage1_*.json`; enforced
  `UNVERIFIED-STAGE1-COMPLETENESS`, `UNCOSTED-ANCILLA-SUPPLY`, and
  `NOISE-RATE-MISMATCH` (`ftqc_problem-3` / `ftqc_problem-2` uniform `p`).
- 2026-12-06. Package added (`3ab2d8f`, `3215559`, `841e319`) and wired
  into `ftqc` and `ftqc_compose` (`30fb234`).
- 2026-12-06. `certify` receipts now carry a `diagnostics` block (code,
  prior p, radii, `stage1_lrat_verified`, `d_lb_verified: false`), so
  `ftqc verify` can replay them; before, it refused them with
  `EXECUTION-REFUSED: 'code'`. The CLI radii default to the values `ftqc
  verify` replays (they were fixed at 1, which mismatched for t_core ≥ 2),
  `certify` warns that d_lb is trusted, and the selftest names its skipped
  legs instead of passing silently.
- 2026-12-06. Bound standalone percolation receipts via schema
  `ftqc_non_css-percolation-2` (`claim.distance_binding`, `d_lb_verified:
  true`), added `python3 -m ftqc_non_css prove-distance` and deterministic
  `SBNB1` test fixtures, required `--distance-receipt` (or explicit
  `--trust-d-lb`) in `certify`, wired standalone distance receipt
  verification and `--dep-dir` resolution into `python3 -m ftqc verify`
  (accepting both gzip and zlib compressed proofs and flagging `-1`
  receipts as `CONDITIONAL: d_lb unproved` / refusing them under `--mode
  sound`), and tightened Form B orbit guards in `distance_lrat.py` (CSS
  sector generator checks in orbit-LRAT, `code.is_css` check in orbit-BnB,
  strict integer strictly-increasing `roots`, canonical shard keys, and
  exact `VALID_DISTANCE_PROOF_METHODS`). External callers invoking `certify`
  without `distance_receipts` (e.g. legacy static-model mutation scripts)
  must pass `--trust-d-lb` / `trust_d_lb=True`.

### CREDIT

The tail bound is the cluster expansion of Kotecký and Preiss (Commun.
Math. Phys. 103, 491, 1986). Teleportation error correction follows Knill
(Nature 434, 39, 2005). Local-stochastic noise follows Aliferis, Gottesman
and Preskill (arXiv:quant-ph/0504218). Small-set flip decoding of expander
codes follows Fawzi, Grospellier and Leverrier (arXiv:1808.03821).
The pair-partition lifted codes follow Lee, Okada, Maskara, Kasai and Zhou,
*Design principles for ultra-high-rate quantum codes* (arXiv:2609.30069).
LRAT proofs are produced by CaDiCaL (Pollitt, Fleury and Biere, SAT 2023)
and checked by `ftqc_codes.lrat`.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is licensed
CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository root.

## Modules

Test modules and `__init__.py` files are not listed.

- `__main__.py`: command line: `list-codes`, `prove-distance`, `certify`, `selftest`
- `ancilla_factory.py`: Steane and Knill ancilla factories with verification and retry cost (`ftqc_non_css-ancilla-factory-1`)
- `bundle_dem.py`: the fault model: one exclusive set of faults per location, and the circuit compiler
- `certify.py`: driver that joins the distance, Stage I and Stage II
- `contraction.py`: Stage I: the local decoder and its completeness proofs (`ftqc_non_css-trapping-1`, `-stage1-d2-1`)
- `distance_lrat.py`: distance proofs by LRAT or branch and bound, and their replay (`ftqc_non_css-distance-1`)
- `percolation_kp.py`: Stage II: the Kotecky-Preiss bound and its checker (`ftqc_non_css-percolation-1`, `-2`)
- `reconstruct.py`: rebuild a non-CSS fault model from its registry parameters
- `roster.py`: the built-in codes and their symmetries
- `schedules.py`: extraction circuits, and preparation and readout of codes that are not CSS
- `selftest.py`: the test battery
- `symplectic.py`: stabilizer codes as X and Z masks, folds and automorphism checks (`ftqc_non_css-stabilizer-1`)
- `symplectic_cluster.py`: cluster enumeration bound for these codes (`ftqc_non_css-cluster-1`)
- `two_round_symplectic.py`: flagged two-round extraction circuit and its hook check
- `accel/symplectic_minweight.cpp`: C++ distance search used by `prove-distance --method bnb` (needs a compiler)
- `accel/symplectic_cluster_enum.cpp`: C++ cluster enumeration, needed by the self-test (needs a compiler)
