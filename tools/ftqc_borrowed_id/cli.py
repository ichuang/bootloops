"""CLI for `python3 -m ftqc_borrowed_id`."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from .borrowed_id import BorrowedIdRefusalError, SGJ_CATALOG_NAMES
from .certify import build_receipt, reject_floats, verify_receipt
from ftqc_magic.sgj_schemes import SGJ_ALL_SURFACE_SCHEMES


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m ftqc_borrowed_id")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_chk = sub.add_parser("check", help="Certify a borrowed-identity / catalytic / surface spec")
    p_chk.add_argument("spec", type=Path)
    p_chk.add_argument("-o", "--output", type=Path, required=True)
    p_chk.add_argument("--statevector", action="store_true")

    p_ver = sub.add_parser("verify", help="Verify a stored ftqc_borrowed_id-receipt-1 receipt")
    p_ver.add_argument("spec", type=Path)
    p_ver.add_argument("receipt", type=Path)
    p_ver.add_argument("--ignore-source-sha", action="store_true")

    sub.add_parser("catalog", help="List built-in SGJ catalog factories and surface schemes")

    args = parser.parse_args(argv)
    try:
        if args.cmd == "catalog":
            print(
                json.dumps(
                    {
                        "catalog_factories": list(SGJ_CATALOG_NAMES),
                        "surface_schemes": sorted(SGJ_ALL_SURFACE_SCHEMES),
                    },
                    indent=2,
                )
            )
            return 0
        if args.cmd == "check":
            spec = json.loads(args.spec.read_text(encoding="utf-8"), parse_float=lambda s: (_ for _ in ()).throw(ValueError(f"Float literal {s!r} forbidden")))
            reject_floats(spec, "spec")
            rec = build_receipt(spec, crosscheck_statevector=bool(args.statevector))
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            print(json.dumps({"status": "ok", "kind": rec["kind"], "spec_sha256": rec["spec_sha256"]}))
            return 0
        if args.cmd == "verify":
            spec = json.loads(args.spec.read_text(encoding="utf-8"), parse_float=lambda s: (_ for _ in ()).throw(ValueError(f"Float literal {s!r} forbidden")))
            rec = json.loads(args.receipt.read_text(encoding="utf-8"), parse_float=lambda s: (_ for _ in ()).throw(ValueError(f"Float literal {s!r} forbidden")))
            res = verify_receipt(spec, rec, strict_source_sha=not bool(args.ignore_source_sha))
            print(json.dumps(res))
            return 0
    except (BorrowedIdRefusalError, ValueError, TypeError) as exc:
        err = exc.to_dict() if isinstance(exc, BorrowedIdRefusalError) else {"error": type(exc).__name__, "detail": str(exc)}
        print(json.dumps(err), file=sys.stderr)
        return 2
    return 1
