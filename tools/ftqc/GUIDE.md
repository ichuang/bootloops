# ftqc — GUIDE

Overview of the FTQC tools: [`../FTQC.md`](../FTQC.md).

KIND: package (Python 3.10+ standard library only; zero IEEE-754 floating-point
literals). Modules: `registry.py` (organizer component manifests), `provenance.py`, `compat.py`, `verify.py`, `replay.py`,
`migrate.py`, `viz_model.py`, `viz_svg.py`, `viz_html.py`, `viz.py`,
`__main__.py`, `test_ftqc.py`, `golden_receipts/`. Battery class: selftest.

## PURPOSE

Shared provenance, schema compatibility, tiered cross-version verification,
historical commit replay, spec migration, and human-friendly visualization across
all eight BootLoops FTQC tools (`ftqc_codes`, `ftqc_faults`, `ftqc_extractors`,
`ftqc_gadgets`, `ftqc_decoders`, `ftqc_compose`, `ftqc_magic`, `ftqc_uncompute`).

1. **Deterministic version provenance (`bootloops_provenance`).** Stamps every
   newly issued FTQC receipt with BootLoops SemVer (`VERSION`), `git_commit`,
   `git_branch`, `git_dirty`, emitting `package_source_sha256`,
   `dependency_source_sha256`, and `python_version` — with zero wall-clock
   timestamps, hostnames, or local paths.
2. **Normative `claim` vs. non-normative `diagnostics`.** Separates decisive
   certified quantities (`status`, `Q_peak`, `D_ticks`, `V_QxD`, `V_active`,
   `eps_alg`, `eps_ft_upper`, `eps_total_upper`, `target_eps`, `premises`,
   `competition_eligible`) from additive reporting fields (`schedule_summary`,
   `schedule_layout`, `resource_breakdown`, `ft_engine_version`) in
   `ftqc_compose-2` / `ftqc_algo_cert-2`, while projecting legacy v1 schemas onto
   the exact same canonical claim via `SCHEMA_REGISTRY`.
3. **Four-tier verifier (`python3 -m ftqc verify`).**
   - **`EXACT`** — canonical JSON matches byte-for-byte.
   - **`CLAIM-EQUIVALENT`** — `input_sha256` and every normative `claim` field
     match identically; only `bootloops` provenance or additive `diagnostics`
     fields differ.
   - **`SOUND-STRONGER`** (requires `--mode sound`) — non-bound claim fields
     match, and recomputed error bounds are strictly tighter (`<=` stored on all
     bounds, `<` on at least one).
   - **`REFUSED`** (exit 1) — any input digest mismatch, weakened bound,
     resource/status change, float literal, or security-invariant refusal
     (`UNBOUND-CACHE-RECEIPT`, `CACHE-RECEIPT-DIGEST-MISMATCH`, etc.).
4. **Historical replay (`replay-at`) and migration (`migrate-spec`).** Replays
   a receipt at its recorded (or `--commit`-supplied) BootLoops commit inside an
   isolated `git worktree` under a workspace-local `tmp/` directory, or upgrades
   legacy path-bound `receipt_cache_paths` specs to content-addressed
   `{phaseN_id, phaseN_sha256}` entries resolved via `--dep-dir`.
5. **Standard visualization & inspection (`inspect`, `render`, `compare`).**
   Produces Terminal Cards (`text`), publication-grade 4-panel SVG Certificate
   Sheets (`svg`: Passport Banner + 6 anti-loophole pills, 2D Space-Time Box
   Diagram `Q x D`, Outward-Rounded Log-Scale Error Budget Waterfall, and Trust
   & Dependency DAG + Premises), offline Interactive HTML Inspectors (`html`),
   Markdown Cards (`md`), and multi-receipt trade-off comparisons (`compare`).

## SCOPE

Covers receipt verification, compatibility projection, historical git-worktree
replay, spec migration, and deterministic visualization for every schema in
`SCHEMA_REGISTRY` (`ftqc_compose-1`/`-2`, `ftqc_algo_cert-1`/`-2`,
`ftqc_codes-*`, `ftqc_faults-*`, `ftqc_extractors-*`, `ftqc_gadgets-*`,
`ftqc_decoders-*`, `ftqc_magic-receipt-1`, `ftqc_uncompute-*`). All numeric
display formatting and threshold ratios use exact `Fraction` and high-precision
`Decimal` arithmetic with outward rounding.

## USE-WHEN

- Verifying historical FTQC receipts against current BootLoops without losing
  reproducibility to additive diagnostic fields.
- Checking why an older receipt refuses under newer security invariants (for
  example `UNBOUND-CACHE-RECEIPT`) and replaying it at its recorded commit or
  migrating its spec to content-addressed dependencies.
- Inspecting any FTQC receipt visually (space-time box occupancy, factory
  qubit share, error budget margins, trust chain, and premises) or comparing
  competing FTQC architectures side by side.

## NOT-FOR

- Authoring new FTQC bounds or replacing per-tool mathematical checks: `ftqc`
  dispatches replay to the underlying `ftqc_*` package and never relaxes any
  security or soundness invariant.
- Running `replay-at` without a BootLoops git repository containing the target
  commit: `replay-at` refuses loudly if no commit SHA is recorded or supplied.

## INVOKE

```sh
export PYTHONPATH="$PWD/tools"
python3 -m ftqc verify receipt.json --spec spec.json [--mode exact|claim|sound] [--dep-dir DIR] [--strict-clean] [--json]
python3 -m ftqc replay-at spec.json receipt.json [--commit SHA] [--dep-dir DIR] [--json]
python3 -m ftqc migrate-spec spec.json --dep-dir DIR [-o new.spec.json] [--recertify new.receipt.json] [--old-receipt old.receipt.json]
python3 -m ftqc inspect receipt.json [--spec spec.json] [--verify] [--dep-dir DIR]
python3 -m ftqc render receipt.json [--spec spec.json] --format svg|html|md|text [-o out.svg] [--verify]
python3 -m ftqc compare r1.receipt.json r2.receipt.json --format html|svg|md|text [-o cmp.html]
python3 -m ftqc provenance
```

## INPUTS

Strict JSON files parsed with `parse_strict_json` (IEEE-754 float literals,
`NaN`/`Infinity`, and duplicate object keys are refused). Never feed untrusted
JSON when running legacy `replay-at` commits.

## OUTPUTS

- `verify`: JSON report (with `--json`) or structured text listing `verdict`,
  `provenance_comparison`, `claim_diffs`, `diagnostics_diffs`, and
  `refusal_category` + actionable `hint` on failure. Exit codes: `0` verified,
  `1` refused, `2` malformed input.
- `render`: deterministic `svg` / `html` / `md` / `text`; SVG and HTML carry
  `data-cert-*` attributes verified by `audit_rendered_output`.

## GATES

`python3 -m unittest discover -s tools/ftqc -t tools` (10 tests, ~11 s on a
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

## FOOTGUNS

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

## KNOWN GAPS

- Visual `schedule_layout` for `explicit-ticks` and legacy v1 receipts without
  `--spec` displays aggregated phase/resource rectangles rather than per-tick
  gate grids; pass `--spec` when rendering v1 `macro-boxes` receipts for full
  box-level detail.

## CREDIT

Designed for the BootLoops FTQC certification framework and the Division C
Certified Fault-Tolerant Quantum Algorithms competition.

## Organizer component registry

Use `registry_scope(manifest_path)` from the judge for a frozen offline registry. The manifest remains an organizer input. One scope serves one verification at a time; it stores active state in the process. Each referenced component file is constrained to that registry root and checked by SHA-256. For a qLDPC term the evaluator reconstructs its decoding problem and evaluates the archived failing-weight polynomial and tail at the requested physical rate. Generic registered bounds check the claimed artifact kind and the parameters supplied by the caller. The offline enumeration and its review remain a separately identified trust assumption.

The resulting `ler_exact` is a per-term error upper bound in the recorded model. A static data-noise term, a circuit-memory term and an installed entangling gadget have different subjects. A whole algorithm needs a separate channel, physical placement and composition theorem. Inspect `model_scope`, sector, decoder, rounds, code and receipt identity before reusing a component. Re-time registry loading and bound evaluation separately on the actual machine. A pass on a stored hash is an integrity check.

Known-answer exercise: evaluate one frozen BB54 Z-sector circuit-memory term from FTQC_Certificates at certificate commit 398a975 and confirm both its canonical decoding problem and exact rational bound against the independently reconstructed case. The carry pilot recorded 24248450341/1500000000000000000 for its specified term at p=1/200000. Treat missing components, mismatched digests or scopes, and unverified gate handoffs as separate failure classes. See the [composition guide](../ftqc_compose/GUIDE.md) for the complete certificate boundary.

## License

MIT License. Copyright (c) 2026 MIT. Documentation is
licensed CC BY 4.0. See LICENSE, LICENSE-CONTENT and NOTICE at the repository
root; third-party components keep their own licenses (THIRD_PARTY.md).
