"""Command-line interface for `ftqc_aft`.

Provides `circuit`, `factory`, `compose`, and `selftest` subcommands with strict
IEEE-754 float literal rejection and canonical JSON output.

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from ftqc.provenance import canonical, parse_strict_json, reject_floats

from .aft_compose import certify_aft_compose
from .aft_factories import certify_aft_factory
from .lop_projector import certify_lop_circuit


def _load_spec(path: Path) -> dict[str, Any]:
    obj = parse_strict_json(path.read_text(encoding="utf-8"))
    if not isinstance(obj, dict):
        raise ValueError(f"{path}: expected JSON object")
    reject_floats(obj, str(path))
    return obj


def _write_out(receipt: dict[str, Any], out_path: Path | None) -> None:
    reject_floats(receipt, "receipt")
    txt = json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if out_path is not None:
        out_path.write_text(txt, encoding="utf-8")
    else:
        sys.stdout.write(txt)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m ftqc_aft", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_circ = sub.add_parser("circuit", help="Certify an AFT surface-LOP circuit spec (`ftqc_aft-circuit-1`).")
    p_circ.add_argument("spec", type=Path)
    p_circ.add_argument("-o", type=Path, default=None)

    p_fac = sub.add_parser("factory", help="Certify an AFT magic-state factory spec (`ftqc_aft-factory-1`).")
    p_fac.add_argument("spec", type=Path)
    p_fac.add_argument("-o", type=Path, default=None)

    p_cmp = sub.add_parser("compose", help="Certify an end-to-end AFT algorithm spec (`ftqc_aft-compose-1`).")
    p_cmp.add_argument("spec", type=Path)
    p_cmp.add_argument("-o", type=Path, default=None)
    p_cmp.add_argument("--registry", type=Path, default=None, help="Optional Organizers' Registry manifest.json")
    p_cmp.add_argument("--dep-dir", type=Path, default=None, help="Optional dependency directory")

    sub.add_parser("selftest", help="Run internal P0-P4 verification checks.")

    args = parser.parse_args(argv)
    try:
        if args.command == "selftest":
            from . import selftest

            return int(selftest.main([]))

        spec = _load_spec(args.spec)
        if args.command == "circuit":
            rec = certify_lop_circuit(spec)
        elif args.command == "factory":
            rec = certify_aft_factory(spec)
        elif args.command == "compose":
            from contextlib import ExitStack
            from ftqc.registry import registry_scope
            from ftqc_compose.surface_magic_factory import dependency_dir_scope

            with ExitStack() as stack:
                if args.registry is not None:
                    stack.enter_context(registry_scope(args.registry))
                if args.dep_dir is not None:
                    stack.enter_context(dependency_dir_scope(str(args.dep_dir)))
                rec = certify_aft_compose(spec)
        else:
            raise ValueError(f"Unknown command {args.command!r}")

        _ = canonical(rec)
        _write_out(rec, args.o)
        return 0
    except (ValueError, KeyError, TypeError, OSError) as exc:
        print(f"ftqc_aft: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
