# ftqc guide

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

## What it does

`ftqc` is the shared layer for the receipts that the FTQC packages write. It stamps receipts with the
BootLoops version, commit and source hashes. It re-verifies a receipt by calling the package that owns its
schema, compares the result with what was stored, and returns one verdict. It also replays a
`ftqc_compose` receipt at an old commit, converts old specs to content-addressed dependencies, reads the
organizers' component registry, and draws receipts as text, SVG, HTML or Markdown.

It proves nothing by itself. The mathematics is in the package that wrote the receipt. `ftqc` writes no
receipt schema of its own. It reads one manifest schema, `ftqc_registry-1`.

`python3 -m ftqc verify` handles these schemas and refuses every other one with `UNSUPPORTED-SCHEMA`:

| Package | Schemas | Needs `--spec` |
|---|---|---|
| `ftqc_compose` | `ftqc_compose-1`, `-2`, `ftqc_algo_cert-1` to `-4` | yes |
| `ftqc_codes` | `ftqc_codes-receipt-1` | no |
| `ftqc_faults` | `ftqc_faults-audit-receipt-1` | no |
| `ftqc_decoders` | `ftqc_decoders-receipt-1` | no |
| `ftqc_extractors` | `ftqc_extractors-1` | yes |
| `ftqc_gadgets` | `ftqc_gadgets-cones-1`, `ftqc_gadgets-surgery-1` | no |
| `ftqc_magic` | `ftqc_magic-receipt-1` | yes |
| `ftqc_uncompute` | `ftqc_uncompute-receipt-1`; `ftqc_uncompute-blocks-1` | only `-blocks-1` |
| `ftqc_borrowed_id` | `ftqc_borrowed_id-receipt-1` | yes |
| `ftqc_aft` | `ftqc_aft-circuit-1`, `-factory-1`, `-compose-1` | yes |
| `ftqc_non_css` | `-distance-1`, `-trapping-1`, `-percolation-1`, `-percolation-2`, `-cluster-1`, `-ancilla-factory-1` | only `-trapping-1` |

A schema listed in `SCHEMA_REGISTRY` (`compat.py`) is known for display and comparison. That does not mean
`verify` can replay it.

## When to use it

- You received a receipt and want to know whether the current code still supports it.
- A receipt is refused and you want the reason, or a replay at the commit that wrote it.
- You want to look at a receipt, or put several side by side.

Use another package for these cases:

- To compute a new bound or receipt, use the package that owns the quantity: `ftqc_codes` for code distance,
  `ftqc_faults` for circuit faults, `ftqc_decoders` for decoders, `ftqc_compose` for whole algorithms.
- For a schema that is not in the table, use the verifier of the package that wrote it. Examples:
  `python3 -m ftqc_codes verify` for `ftqc_codes-construction-1`, `-basis-1` and `-action-1`;
  `python3 -m ftqc_faults steane --verify` for `ftqc_faults-steane-1`; `python3 -m ftqc_distance verify` for
  `ftqc_distance-cert-1`.
- `replay-at` only replays `ftqc_compose` receipts.

## What the output means

`verify` prints one verdict:

- `EXACT`: the recomputed receipt has the same canonical JSON, provenance included. For `ftqc_codes`, `ftqc_magic` and
  `ftqc_borrowed_id` this is tested only with `--mode exact`; the other modes print `CLAIM-EQUIVALENT`. An
  `ftqc_codes` receipt is rebuilt from the code and the command line stored in it, so those two are copied, not
  checked. One that used the SAT or Lean leg contains solver times and is always refused in this mode.
- `CLAIM-EQUIVALENT`: every claim matches. Provenance or diagnostic fields may differ, and the differences
  are listed. For most packages this verdict means that the package's own verifier accepted the receipt.
- `SOUND-STRONGER`: the other claims match and the recomputed error bounds are at most the stored ones, with
  at least one lower. It needs `--mode sound`. Without that flag the receipt is refused as `BOUND-TIGHTENED`.
- `REFUSED`: a category and a reason follow, for example `UNSUPPORTED-SCHEMA`, `SPEC-REQUIRED`,
  `INPUT-DIGEST-MISMATCH`, `CLAIM-MISMATCH`, `FLOAT-LITERAL`, `SECURITY-UPGRADE`, `DIRTY-PROVENANCE`, or
  `<PACKAGE>-REFUSED` with the package's own message.

A line starting with `CONDITIONAL` names an assumption that nothing proves. A conditional receipt can still
get a passing verdict.

`verify` exits 0 when verified and 1 when refused. An unreadable, missing or malformed receipt is also a
refusal with exit 1. Exit 2 comes from a bad command line, or from an input error in the other commands.

Units are those of the receipt. In whole-algorithm receipts, `Q_peak` counts physical qubits, `D_ticks`
counts ticks, `V_QxD` is their product, and the `eps_*` fields are probabilities.

## Before you believe it

Check that the tool accepts a known good receipt and refuses a known bad one:

```sh
export PYTHONPATH="$PWD/tools"
G=tools/ftqc/golden_receipts
python3 -m ftqc verify $G/legacy_v1_cone_tail.receipt.json --spec $G/legacy_v1_cone_tail.spec.json
python3 -m ftqc verify $G/legacy_v1_unbound_cache.receipt.json --spec $G/legacy_v1_unbound_cache.spec.json
```

The first prints `CLAIM-EQUIVALENT` and lists differences in diagnostic fields only. The second must print
`REFUSED` with `SECURITY-UPGRADE` and `UNBOUND-CACHE-RECEIPT`, and exit 1: its spec points to a file without
giving its hash.

Then run the tests, which tamper with claims, bounds and digests and require each to be refused:

```sh
python3 -m unittest discover -s tools/ftqc -t tools
```

A verdict covers what the owning package's verifier checks, and some verifiers check less by default. For
`ftqc_codes` and `ftqc_faults` receipts add `--full` to repeat the searches behind the lower bounds; the
guides of those packages say which bounds even `--full` does not repeat.

## Usage

KIND: package (Python 3.10+ standard library only; zero IEEE-754 floating-point
literals). Modules: `registry.py` (organizer component manifests), `provenance.py`, `compat.py`, `verify.py`, `replay.py`,
`migrate.py`, `viz_model.py`, `viz_svg.py`, `viz_html.py`, `viz.py`,
`__main__.py`, `test_ftqc.py`, `golden_receipts/`. Battery class: selftest.

### PURPOSE

Shared provenance, schema compatibility, tiered cross-version verification,
historical commit replay, spec migration, and human-friendly visualization across
the eight core BootLoops FTQC tools (`ftqc_codes`, `ftqc_faults`, `ftqc_extractors`,
`ftqc_gadgets`, `ftqc_decoders`, `ftqc_compose`, `ftqc_magic`, `ftqc_uncompute`) and
`ftqc_non_css`, `ftqc_aft` and `ftqc_borrowed_id`.

1. **Deterministic version provenance (`bootloops_provenance`).** Stamps every
   newly issued FTQC receipt with BootLoops SemVer (`VERSION`), `git_commit`,
   `git_branch`, `git_dirty`, emitting `package_source_sha256`,
   `dependency_source_sha256`, and `python_version`, with zero wall-clock
   timestamps, hostnames, or local paths.
2. **Normative `claim` vs. non-normative `diagnostics`.** Separates decisive
   certified quantities (`status`, `Q_peak`, `D_ticks`, `V_QxD`, `V_active`,
   `eps_alg`, `eps_ft_upper`, `eps_total_upper`, `target_eps`, `premises`,
   `competition_eligible`) from additive reporting fields (`schedule_summary`,
   `schedule_layout`, `resource_breakdown`, `ft_engine_version`) in
   `ftqc_compose-2` / `ftqc_algo_cert-2`, while projecting legacy v1 schemas onto
   the exact same canonical claim via `SCHEMA_REGISTRY`.
3. **Four-tier verifier (`python3 -m ftqc verify`).**
   - **`EXACT`**: canonical JSON matches byte-for-byte.
   - **`CLAIM-EQUIVALENT`**: `input_sha256` and every normative `claim` field
     match identically; only `bootloops` provenance or additive `diagnostics`
     fields differ.
   - **`SOUND-STRONGER`** (requires `--mode sound`): non-bound claim fields
     match, and recomputed error bounds are strictly tighter (`<=` stored on all
     bounds, `<` on at least one).
   - **`REFUSED`** (exit 1): any input digest mismatch, weakened bound,
     resource/status change, float literal, or security-invariant refusal
     (`UNBOUND-CACHE-RECEIPT`, `CACHE-RECEIPT-DIGEST-MISMATCH`, etc.).
4. **Historical replay (`replay-at`) and migration (`migrate-spec`).** Replays
   an `ftqc_compose` receipt at its recorded (or `--commit`-supplied) BootLoops commit inside an
   isolated `git worktree` under a workspace-local `tmp/` directory, or upgrades
   legacy path-bound `receipt_cache_paths` specs to content-addressed
   `{phaseN_id, phaseN_sha256}` entries resolved via `--dep-dir`.
5. **Standard visualization & inspection (`inspect`, `render`, `compare`).**
   Produces Terminal Cards (`text`), publication-grade 4-panel SVG Certificate
   Sheets (`svg`: Passport Banner + 6 anti-loophole pills, 2D Space-Time Box
   Diagram `Q x D`, Outward-Rounded Log-Scale Error Budget Waterfall, and Trust
   & Dependency DAG + Premises), offline Interactive HTML Inspectors (`html`),
   Markdown Cards (`md`), and multi-receipt trade-off comparisons (`compare`).

### SCOPE

Covers compatibility projection and deterministic visualization for every schema in
`SCHEMA_REGISTRY`, receipt verification for the schemas in the table under
[What it does](#what-it-does), and historical git-worktree replay and spec migration
for `ftqc_compose` receipts. The registry lists, among others, `ftqc_compose-1`/`-2`, `ftqc_algo_cert-1`/`-2`,
`ftqc_codes-*`, `ftqc_faults-*`, `ftqc_extractors-*`, `ftqc_gadgets-*`,
`ftqc_decoders-*`, `ftqc_magic-receipt-1`, `ftqc_uncompute-*`. All numeric
display formatting and threshold ratios use exact `Fraction` and high-precision
`Decimal` arithmetic with outward rounding.

### USE-WHEN

- Verifying historical FTQC receipts against current BootLoops without losing
  reproducibility to additive diagnostic fields.
- Checking why an older receipt refuses under newer security invariants (for
  example `UNBOUND-CACHE-RECEIPT`) and replaying it at its recorded commit or
  migrating its spec to content-addressed dependencies.
- Inspecting any FTQC receipt visually (space-time box occupancy, factory
  qubit share, error budget margins, trust chain, and premises) or comparing
  competing FTQC architectures side by side.

### NOT-FOR

- Authoring new FTQC bounds or replacing per-tool mathematical checks: `ftqc`
  dispatches replay to the underlying `ftqc_*` package and never relaxes any
  security or soundness invariant.
- Running `replay-at` without a BootLoops git repository containing the target
  commit: `replay-at` refuses loudly if no commit SHA is recorded or supplied.

### INVOKE

```sh
export PYTHONPATH="$PWD/tools"
out=$(mktemp -d); G=tools/ftqc/golden_receipts
S=$G/legacy_v1_cone_tail.spec.json; R=$G/legacy_v1_cone_tail.receipt.json
python3 -m ftqc verify $R --spec $S
python3 -m ftqc replay-at $S $R --commit HEAD
python3 -m ftqc migrate-spec $S -o "$out/new.spec.json" --recertify "$out/new.receipt.json" --old-receipt $R
python3 -m ftqc inspect $R --spec $S --verify
python3 -m ftqc render $R --spec $S --format svg -o "$out/sheet.svg"
python3 -m ftqc compare $R "$out/new.receipt.json" --format html -o "$out/cmp.html"
python3 -m ftqc provenance
```

`replay-at` needs a git checkout that contains the commit. Options:

- `verify`: `--mode exact|claim|sound`, `--dep-dir DIR`, `--strict-clean`, `--full` (for `ftqc_codes` and
  `ftqc_faults`), `--json`.
- `replay-at`: `--commit SHA`, `--repo PATH`, `--dep-dir DIR`, `--timeout SECONDS`, `--json`.
- `migrate-spec`: `--dep-dir DIR` (needed when the spec has path-bound dependencies), `-o`, `--recertify`,
  `--old-receipt`.
- `inspect`: `--spec`, `--verify`, `--mode`, `--dep-dir`. `render` adds `--format svg|html|md|text` and `-o`.
- `compare`: two or more receipts, `--format html|svg|md|text`, `-o`.
- `provenance`: `--package NAME` (default `ftqc_compose`).

### INPUTS

Strict JSON files parsed with `parse_strict_json` (IEEE-754 float literals and
`NaN`/`Infinity` are refused). The command line does not refuse duplicate object
keys, except in `ftqc_non_css` receipts given to `verify` by path; there the last
value of a repeated key is used. Never feed untrusted
JSON when running legacy `replay-at` commits.

### OUTPUTS

- `verify`: JSON report (with `--json`) or structured text listing `verdict`,
  `provenance_comparison`, `claim_diffs`, `diagnostics_diffs`, and
  `refusal_category` + actionable `hint` on failure. Exit codes: `0` verified,
  `1` refused (including an unreadable or malformed receipt), `2` usage error.
- `render`: deterministic `svg` / `html` / `md` / `text`; SVG and HTML carry
  `data-cert-*` attributes verified by `audit_rendered_output`.

### GATES

`python3 -m unittest discover -s tools/ftqc -t tools` (13 tests, about 5 s on a
laptop):

- **Positive controls:** v2 `EXACT` replay, banked legacy v1 `CLAIM-EQUIVALENT`
  replay (with diagnostics diffs reported and `--mode exact` refusal), planted
  tightened bound `SOUND-STRONGER` under `--mode sound`, worktree `replay-at`,
  `migrate-spec` + `--dep-dir` round trip, cross-tool provenance and verification
  across all 8 `ftqc_*` packages, and SVG/HTML/MD/text rendering with
  `audit_rendered_output`.
- **Planted negative controls:** tampered `Q_peak`, weakened `eps_ft_upper`
  (refused even under `--mode sound`), tampered `input_sha256`, tampered
  `claim_sha256`, injected float literal, unpinned `receipt_cache_paths`
  (`SECURITY-UPGRADE`), `git_dirty: true` under `--strict-clean`, corrupted SVG
  `data-cert-q-peak` caught by `audit_rendered_output`, and an AST scan
  enforcing zero `float` literals across `tools/ftqc/*.py`.

### FOOTGUNS

- **`git_dirty` in receipts.** Editing any file under `tools/` or `VERSION`
  without committing sets `bootloops.git_dirty = true` on newly generated
  receipts; competition judges using `--strict-clean` refuse dirty receipts.
- **Cached sub-receipts stay conditional.** Migrating a legacy path-bound
  surface spec to `{phaseN_id, phaseN_sha256}` makes it portable and verifiable
  under current BootLoops, but `status` becomes `conditional-certified`
  (`competition_eligible: false`) because `verify` trusts the sweep file by
  SHA-256 rather than recomputing every Peierls bound live (whereas Organizers' Registry cluster entries checked via `verify_registry_cluster_term` evaluate exact polynomials and KP witnesses live and keep `competition_eligible: true`).

- **Optional C++17 shard accelerators:** `ftqc_decoders.cluster_cert.eval_cluster_orbit_shard_cpp`
  and `ftqc_codes.orbit_minweight.eval_orbit_minweight_cpp` execute strict zero-float C++17
  binaries checked by `test_cpp_accel.py`, while stored `kp_witness` fast-replay remains
  tamper-refusing (`FORGED-KP-WITNESS`).

### KNOWN GAPS

- Visual `schedule_layout` for `explicit-ticks` and legacy v1 receipts without
  `--spec` displays aggregated phase/resource rectangles rather than per-tick
  gate grids; pass `--spec` when rendering v1 `macro-boxes` receipts for full
  box-level detail.

### CREDIT

Designed for the BootLoops FTQC certification framework and the Division C
Certified Fault-Tolerant Quantum Algorithms competition.

### Organizer component registry

Use `registry_scope(manifest_path)` from the judge for a frozen offline registry. The manifest remains an organizer input. One scope serves one verification at a time; it stores active state in the process. Each referenced component file is constrained to that registry root and checked by SHA-256. For a qLDPC term the evaluator reconstructs its decoding problem and evaluates the archived failing-weight polynomial and tail at the requested physical rate. Generic registered bounds check the claimed artifact kind and the parameters supplied by the caller. The offline enumeration and its review remain a separately identified trust assumption.

The resulting `ler_exact` is a per-term error upper bound in the recorded model. A static data-noise term, a circuit-memory term and an installed entangling gadget have different subjects. A whole algorithm needs a separate channel, physical placement and composition theorem. Inspect `model_scope`, sector, decoder, rounds, code and receipt identity before reusing a component. Re-time registry loading and bound evaluation separately on the actual machine. A pass on a stored hash is an integrity check.

Known-answer exercise: evaluate one frozen BB54 Z-sector circuit-memory term from FTQC_Certificates at certificate commit 398a975 and confirm both its canonical decoding problem and exact rational bound against the independently reconstructed case. The carry pilot recorded 24248450341/1500000000000000000 for its specified term at p=1/200000. Treat missing components, mismatched digests or scopes, and unverified gate handoffs as separate failure classes. See the [composition guide](../ftqc_compose/GUIDE.md) for the complete certificate boundary.

### License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).

## Modules

Test modules and `__init__.py` files are not listed.

- `__main__.py`: command line: `verify`, `replay-at`, `migrate-spec`, `inspect`, `render`, `compare`, `provenance`
- `_forward.py`: old import names of moved FTQC packages and modules, in one table
- `catalog.py`: the catalog of FTQC packages, and the documentation generated from it
- `compat.py`: schema registry, claim extraction and tiered comparison of two receipts
- `exact.py`: exact rational helpers used by every layer: outward rounding, binomial tails, probabilities, field checks
- `hooks.py`: services that a low layer calls and a high layer provides
- `migrate.py`: converts path-bound `ftqc_compose` specs to content-addressed dependencies
- `provenance.py`: version stamp, strict JSON parser, canonical digests and source hashes
- `registry.py`: reads and checks the organizers' component registry (`ftqc_registry-1`)
- `replay.py`: replays an `ftqc_compose` receipt in an isolated worktree at a recorded commit
- `services.py`: providers for `ftqc.hooks`: each looks up its function when called, so installing them is cheap
- `testing.py`: named skips for tests that need something outside this repository
- `verify.py`: dispatches a receipt to its package verifier and returns the verdict
- `viz.py`: render, inspect and compare entry points, and the audit of rendered output
- `viz_html.py`: offline HTML inspector
- `viz_model.py`: common view model for all receipt schemas
- `viz_svg.py`: SVG certificate sheet
