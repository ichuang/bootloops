"""Unified CLI for BootLoops FTQC receipt provenance, verification, replay, and visualization.

Subcommands:
  verify        Recompute & check a receipt (`EXACT`, `CLAIM-EQUIVALENT`, `SOUND-STRONGER`, `REFUSED`)
  replay-at     Replay a receipt in an isolated git worktree at its recorded (or given) commit
  migrate-spec  Convert legacy path-bound specs to content-addressed dependencies and v2 receipts
  inspect       Print a human-readable terminal inspection card for any FTQC receipt
  render        Render a receipt as `svg`, `html`, `md`, or `text`
  compare       Compare multiple receipts side-by-side (`html`, `svg`, `md`, `text`)
  provenance    Print the current BootLoops provenance header
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .migrate import migrate_spec
from .provenance import bootloops_provenance, parse_strict_json
from .replay import replay_at_commit
from .verify import verify_receipt


def _format_verify_text(rep: dict) -> str:
    lines = [f"Verdict: {rep['verdict']} (schema={rep.get('schema')})"]
    details = rep.get("details")
    if isinstance(details, dict) and details.get("conditional"):
        lines.append(f"CONDITIONAL: {'; '.join(str(c) for c in details['conditional'])}")
    if rep.get("recomputed_schema"):
        lines.append(f"Recomputed schema: {rep['recomputed_schema']}")
    pc = rep.get("provenance_comparison", {})
    sbl = pc.get("stored_bootloops")
    cbl = pc.get("current_bootloops")
    if isinstance(sbl, dict):
        lines.append(
            f"Stored BootLoops: v{sbl.get('version')} commit={str(sbl.get('git_commit'))[:12]} dirty={sbl.get('git_dirty')}"
        )
    else:
        lines.append("Stored BootLoops: <unrecorded legacy v1 receipt>")
    if isinstance(cbl, dict):
        lines.append(
            f"Current BootLoops: v{cbl.get('version')} commit={str(cbl.get('git_commit'))[:12]} dirty={cbl.get('git_dirty')}"
        )
    if rep.get("claim_diffs"):
        lines.append(f"Claim diffs ({len(rep['claim_diffs'])}):")
        for d in rep["claim_diffs"][:10]:
            lines.append(f"  - [{d['kind']}] {d['path']}: stored={d['stored']!r} recomputed={d['recomputed']!r}")
    if rep.get("diagnostics_diffs"):
        lines.append(f"Non-normative diagnostics diffs ({len(rep['diagnostics_diffs'])}):")
        for d in rep["diagnostics_diffs"][:10]:
            lines.append(f"  - [{d['kind']}] {d['path']}")
    if not rep["verified"]:
        lines.append(f"Refusal ({rep.get('refusal_category')}): {rep.get('reason')}")
        if rep.get("hint"):
            lines.append(f"Hint: {rep['hint']}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m ftqc", description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_ver = sub.add_parser("verify", help="verify a receipt with tiered compatibility")
    p_ver.add_argument("receipt", type=Path)
    p_ver.add_argument("--spec", type=Path, help="input specification JSON")
    p_ver.add_argument("--mode", choices=("exact", "claim", "sound"), default="claim")
    p_ver.add_argument("--dep-dir", type=Path, help="directory of content-addressed external receipts")
    p_ver.add_argument("--strict-clean", action="store_true", help="refuse receipts from dirty git trees")
    p_ver.add_argument("--full", action="store_true", help="full verification for ftqc_codes/ftqc_faults")
    p_ver.add_argument("--json", action="store_true", help="emit JSON report")

    p_rep = sub.add_parser("replay-at", help="replay a receipt at its recorded (or given) BootLoops commit")
    p_rep.add_argument("spec", type=Path)
    p_rep.add_argument("receipt", type=Path)
    p_rep.add_argument("--repo", type=Path, help="BootLoops git repository path")
    p_rep.add_argument("--commit", help="override git commit SHA")
    p_rep.add_argument("--dep-dir", type=Path, help="directory of dependency receipts")
    p_rep.add_argument("--timeout", type=int, default=900)
    p_rep.add_argument("--json", action="store_true")

    p_mig = sub.add_parser("migrate-spec", help="upgrade legacy path-bound spec to content-addressed dependencies")
    p_mig.add_argument("spec", type=Path)
    p_mig.add_argument("--dep-dir", type=Path)
    p_mig.add_argument("-o", "--out-spec", type=Path)
    p_mig.add_argument("--recertify", type=Path, help="write new v2 receipt to path")
    p_mig.add_argument("--old-receipt", type=Path, help="legacy receipt to compare claim against")

    p_ins = sub.add_parser("inspect", help="print a terminal inspection card for a receipt")
    p_ins.add_argument("receipt", type=Path)
    p_ins.add_argument("--spec", type=Path)
    p_ins.add_argument("--verify", action="store_true", help="run live verification and include verdict")
    p_ins.add_argument("--mode", choices=("exact", "claim", "sound"), default="claim")
    p_ins.add_argument("--dep-dir", type=Path)

    p_ren = sub.add_parser("render", help="render a receipt as svg, html, md, or text")
    p_ren.add_argument("receipt", type=Path)
    p_ren.add_argument("--spec", type=Path)
    p_ren.add_argument("--format", choices=("svg", "html", "md", "text"), default="svg")
    p_ren.add_argument("-o", "--out", type=Path)
    p_ren.add_argument("--verify", action="store_true", help="run live verification and embed verdict")
    p_ren.add_argument("--mode", choices=("exact", "claim", "sound"), default="claim")
    p_ren.add_argument("--dep-dir", type=Path)

    p_cmp = sub.add_parser("compare", help="compare multiple receipts side-by-side")
    p_cmp.add_argument("receipts", nargs="+", type=Path)
    p_cmp.add_argument("--format", choices=("html", "svg", "md", "text"), default="text")
    p_cmp.add_argument("-o", "--out", type=Path)

    p_prov = sub.add_parser("provenance", help="print current BootLoops provenance JSON")
    p_prov.add_argument("--package", default="ftqc_compose")

    args = parser.parse_args(argv)

    try:
        if args.cmd == "provenance":
            print(json.dumps(bootloops_provenance(args.package), indent=2, sort_keys=True))
            return 0

        if args.cmd == "verify":
            rep = verify_receipt(
                args.receipt,
                spec_obj_or_path=args.spec,
                mode=args.mode,
                dep_dir=args.dep_dir,
                strict_clean=args.strict_clean,
                full=args.full,
            )
            if args.json:
                print(json.dumps(rep, indent=2, sort_keys=True))
            else:
                print(_format_verify_text(rep))
            return 0 if rep["verified"] else 1

        if args.cmd == "replay-at":
            rep = replay_at_commit(
                args.spec,
                args.receipt,
                repo_path=args.repo,
                commit=args.commit,
                dep_dir=args.dep_dir,
                timeout=args.timeout,
            )
            if args.json:
                print(json.dumps(rep, indent=2, sort_keys=True))
            else:
                print(f"Replay at {rep.get('commit', '?')[:12]}: {rep['verdict']}")
                if rep.get("reason"):
                    print(f"Reason: {rep['reason']}")
            return 0 if rep.get("verified") else 1

        if args.cmd == "migrate-spec":
            res = migrate_spec(
                args.spec,
                dep_dir=args.dep_dir,
                out_spec=args.out_spec,
                recertify_out=args.recertify,
                old_receipt=args.old_receipt,
            )
            print(json.dumps({k: v for k, v in res.items() if k != "migrated_spec"}, indent=2, sort_keys=True))
            return 0

        if args.cmd in ("inspect", "render"):
            from .viz import render_receipt

            rec = parse_strict_json(args.receipt.read_text(encoding="utf-8"), allow_duplicate_keys=True)
            spec = (
                parse_strict_json(args.spec.read_text(encoding="utf-8"), allow_duplicate_keys=True)
                if args.spec
                else None
            )
            vrep = (
                verify_receipt(rec, spec_obj_or_path=spec, mode=args.mode, dep_dir=args.dep_dir)
                if args.verify
                else None
            )
            fmt = "text" if args.cmd == "inspect" else args.format
            out_txt = render_receipt(rec, spec=spec, fmt=fmt, verify_report=vrep)
            if args.cmd == "render" and args.out:
                args.out.write_text(out_txt, encoding="utf-8")
            else:
                sys.stdout.write(out_txt)
                if not out_txt.endswith("\n"):
                    sys.stdout.write("\n")
            return 0

        if args.cmd == "compare":
            from .viz import render_compare

            recs = [
                (p.stem, parse_strict_json(p.read_text(encoding="utf-8"), allow_duplicate_keys=True))
                for p in args.receipts
            ]
            out_txt = render_compare(recs, fmt=args.format)
            if args.out:
                args.out.write_text(out_txt, encoding="utf-8")
            else:
                sys.stdout.write(out_txt)
                if not out_txt.endswith("\n"):
                    sys.stdout.write("\n")
            return 0

    except (ValueError, KeyError, TypeError, OSError) as exc:
        print(f"ftqc: {exc}", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
