# Receipts in detail

Back to the [FTQC guide](../../FTQC.md).

The [FTQC guide](../../FTQC.md#receipts) says what a receipt is and how to verify one. This page gives
the conventions, the exit codes, versioning, replay at an old commit, and rendering.
The code is described in the [`ftqc` guide](../GUIDE.md).

## What every receipt has in common

- **It is bound to its input.** A receipt carries the SHA-256 digest of the
  canonical input. `verify` recomputes the result and refuses a receipt whose
  input, evidence or result has been edited.
- **Bounds are intervals.** An upper end comes with a witness that a separate
  code path replays (a logical operator, a fault set, a failing syndrome). A
  lower end names its proof: exhaustive enumeration, a SAT refutation whose
  LRAT proof is re-checked by `ftqc_codes`, a structural lemma whose
  hypotheses are checked on the instance, or, for code distance, a Lean 4
  theorem. A value is exact when the two ends meet.
- **A failed claim is a result.** A counterexample exits 1 and is written out
  with its witness. A search that exhausts its budget leaves the claim open; it
  is not a counterexample.
- **Premises are listed.** Ideal boundaries, declared noise laws, supplied
  contracts and theorems quoted from papers are written into the receipt, and
  a result that depends on them is marked conditional.
- **Arithmetic is exact.** Bits over GF(2), integers, rationals, and exact
  algebraic numbers in Z[ω₈] and Q(√2). The newer engines refuse
  floating-point literals in their inputs. Decimal output is rounded outward.

Exit codes are shared by the package commands: 0 proved or verified, 1 counterexample or refused
receipt, 2 malformed input. `python3 -m ftqc verify` returns 1 for every refusal, including a file
it cannot parse. `ftqc_extractors` and the surgery commands of
`ftqc_gadgets` use 3 for a search that ended without a decision.

Most tools have the same pattern: `check` (or `certify`, `analyze`) writes a
receipt, and `verify` replays it. Many receipts carry a
deterministic `bootloops` provenance block (`version`, `git_commit`, `git_dirty`,
and `package_source_sha256`). These schemas do not carry it yet: `ftqc_codes-action-1`,
`ftqc_codes-basis-1`, `ftqc_codes-construction-1`, `ftqc_faults-steane-1`,
`ftqc_gadgets-receipt-1`, `ftqc_gadgets-staged-1` and `ftqc_magic-receipt-1`. Use `python3 -m ftqc` for cross-version verification
(`EXACT`, `CLAIM-EQUIVALENT`, `SOUND-STRONGER`, `REFUSED`), historical worktree
replay (`replay-at`), spec migration (`migrate-spec`), and visual inspection
(`inspect`, `render`, `compare`). See [Receipt versioning, reproducibility and inspection](#receipt-versioning-reproducibility-and-inspection)
and [`ftqc/GUIDE.md`](../../ftqc/GUIDE.md). The example pages assume that `PYTHONPATH` and `out` are set as
shown at the top of each page. Optional extras: CaDiCaL on `PATH` (or
`FTQC_CODES_CADICAL`) for SAT legs, Stim for cross-checks, and a built
Lean-QEC checkout for Lean distance proofs (see the
[code guide](../../ftqc_codes/GUIDE.md)). To run every battery, see
[Run all FTQC batteries](../../FTQC.md#run-all-ftqc-batteries).

## Receipt versioning, reproducibility and inspection

![Sample FTQC Certificate Sheet](../../figures/ftqc-receipt-sheet.svg)

*A self-contained SVG certificate sheet (`python3 -m ftqc render --format svg --verify`)
showing the Passport Banner and six anti-loophole pills, the 2D space-time box
layout (`Q × D`), the outward-rounded error-budget waterfall, and the trust DAG.*

`ftqc_compose` emits schema `ftqc_compose-2` (`ftqc_algo_cert-2`), separating the
mathematically decisive `claim` (`claim_sha256`) and `bootloops` provenance from
non-normative `diagnostics` (`schedule_summary`, `schedule_layout`,
`resource_breakdown`, `ft_engine_version`), while remaining backward-compatible
with legacy `ftqc_compose-1` / `ftqc_algo_cert-1` receipts. The file names below are placeholders for your own receipt and its input:

```text
python3 -m ftqc verify "$out/cert.json" --spec "$out/spec.json"        # claim-equivalent by default
python3 -m ftqc verify "$out/cert.json" --spec "$out/spec.json" --mode exact
python3 -m ftqc verify "$out/cert.json" --spec "$out/spec.json" --mode sound
python3 -m ftqc replay-at spec.json old_receipt.json --dep-dir deps/
python3 -m ftqc migrate-spec old_spec.json --dep-dir deps/ -o new_spec.json --recertify new_receipt.json
python3 -m ftqc inspect "$out/cert.json" --spec "$out/spec.json" --verify
python3 -m ftqc render "$out/cert.json" --spec "$out/spec.json" --format html -o "$out/inspect.html" --verify
python3 -m ftqc compare cert_a.json cert_b.json --format html -o "$out/compare.html"
```
