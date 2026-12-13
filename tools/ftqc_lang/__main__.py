"""CLI entry point for `python3 -m ftqc_lang` (`check`, `compile`, `lift`, `verify`, `fmt`, `selftest`)."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

from .ir import canonical_json, compile_ftq_file, eval_ftq_to_ir, sha256_obj, verify_ftq_ir_binding
from .lift import lift_spec_to_ftq
from .units import DEFAULT_MAX_ARITH_GAS, MAX_INT_BITS


def _load_json(path: Path) -> dict:
    def _no_float(tok: str):
        raise ValueError(f"FLOAT-FORBIDDEN: float token {tok!r} in {path}")

    obj = json.loads(path.read_text(encoding="utf-8"), parse_float=_no_float)
    if not isinstance(obj, dict):
        raise ValueError(f"{path}: expected JSON object")
    return obj


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m ftqc_lang", description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_check = sub.add_parser("check", help="Validate sandbox, units, timers, and IR without writing files")
    p_check.add_argument("ftq", type=Path)
    p_check.add_argument("--max-int-bits", type=int, default=MAX_INT_BITS)
    p_check.add_argument("--max-arith-gas", type=int, default=DEFAULT_MAX_ARITH_GAS)

    p_comp = sub.add_parser("compile", help="Compile .ftq -> ir.json and spec.json")
    p_comp.add_argument("ftq", type=Path)
    p_comp.add_argument("--ir-out", type=Path, default=None)
    p_comp.add_argument("-o", "--spec-out", type=Path, required=True)
    p_comp.add_argument("--max-int-bits", type=int, default=MAX_INT_BITS)
    p_comp.add_argument("--max-arith-gas", type=int, default=DEFAULT_MAX_ARITH_GAS)

    p_lift = sub.add_parser("lift", help="Lift legacy spec.json -> concise .ftq")
    p_lift.add_argument("spec", type=Path)
    p_lift.add_argument("-o", "--ftq-out", type=Path, required=True)
    p_lift.add_argument("--extract-qasm", action="store_true")

    p_ver = sub.add_parser("verify", help="Verify .ftq <-> ir.json <-> spec.json cryptographic hashes & evaluate via ftqc_compose")
    p_ver.add_argument("ftq", type=Path)
    p_ver.add_argument("--ir", type=Path, default=None)
    p_ver.add_argument("--spec", type=Path, default=None)
    p_ver.add_argument("--registry", type=Path, default=None)
    p_ver.add_argument("--receipt-out", type=Path, default=None)
    p_ver.add_argument("--max-int-bits", type=int, default=MAX_INT_BITS)
    p_ver.add_argument("--max-arith-gas", type=int, default=DEFAULT_MAX_ARITH_GAS)

    p_fmt = sub.add_parser("fmt", help="Print canonical IR JSON summary for a .ftq file")
    p_fmt.add_argument("ftq", type=Path)
    p_fmt.add_argument("--max-int-bits", type=int, default=MAX_INT_BITS)
    p_fmt.add_argument("--max-arith-gas", type=int, default=DEFAULT_MAX_ARITH_GAS)

    sub.add_parser("selftest", help="Run ftqc_lang selftest battery (L0-L8 & C105-C114)")

    args = parser.parse_args(argv)
    try:
        if args.cmd == "check":
            ir_doc, _ = eval_ftq_to_ir(args.ftq.read_text(encoding="utf-8"), entry_dir=args.ftq.resolve().parent, max_int_bits=args.max_int_bits, max_arith_gas=args.max_arith_gas)
            print(json.dumps({
                "status": "OK",
                "schema": ir_doc["schema"],
                "engine": ir_doc["architecture"]["engine"],
                "ir_sha256": ir_doc["ir_sha256"],
                "entry_source_sha256": ir_doc["entry_source_sha256"],
            }, indent=2, sort_keys=True))
            return 0

        if args.cmd == "compile":
            ir_doc, spec = compile_ftq_file(args.ftq, max_int_bits=args.max_int_bits, max_arith_gas=args.max_arith_gas)
            args.spec_out.write_text(json.dumps(spec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            if args.ir_out is not None:
                args.ir_out.write_text(json.dumps(ir_doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            print(json.dumps({
                "status": "COMPILED",
                "spec": str(args.spec_out),
                "spec_sha256": sha256_obj(spec),
                "ir_sha256": ir_doc["ir_sha256"],
                "entry_source_sha256": ir_doc["entry_source_sha256"],
            }, indent=2, sort_keys=True))
            return 0

        if args.cmd == "lift":
            spec = _load_json(args.spec)
            ftq_txt = lift_spec_to_ftq(spec, entry_dir=args.spec.resolve().parent, extract_qasm=args.extract_qasm)
            args.ftq_out.write_text(ftq_txt, encoding="utf-8")
            print(json.dumps({"status": "LIFTED", "ftq": str(args.ftq_out), "bytes": len(ftq_txt)}, indent=2))
            return 0

        if args.cmd == "verify":
            ir_doc, spec = compile_ftq_file(args.ftq, max_int_bits=args.max_int_bits, max_arith_gas=args.max_arith_gas)
            if args.ir is not None:
                stored_ir = _load_json(args.ir)
                stored_spec = _load_json(args.spec) if args.spec is not None else None
                verify_ftq_ir_binding(args.ftq, stored_ir, stored_spec)
            elif args.spec is not None:
                stored_spec = _load_json(args.spec)
                if canonical_json(spec) != canonical_json(stored_spec):
                    raise ValueError("HASH-MISMATCH: compiled spec.json disagrees with stored --spec")
            from ftqc.registry import registry_scope
            from ftqc_compose.__main__ import receipt as compose_receipt

            with registry_scope(args.registry):
                rec = compose_receipt(spec)
            if args.receipt_out is not None:
                args.receipt_out.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            res = rec["result"]
            print(json.dumps({
                "status": res["status"],
                "engine": res["ft_bound_summary"]["engine"],
                "Q_peak": res["Q_peak"],
                "D_ticks": res["D_ticks"],
                "V_QxD": res["V_QxD"],
                "eps_total_sci": res["eps_total_sci"],
                "ir_sha256": ir_doc["ir_sha256"],
                "receipt_sha256": hashlib.sha256(canonical_json(rec).encode("utf-8")).hexdigest(),
            }, indent=2, sort_keys=True))
            return 0

        if args.cmd == "fmt":
            ir_doc, _ = eval_ftq_to_ir(args.ftq.read_text(encoding="utf-8"), entry_dir=args.ftq.resolve().parent, max_int_bits=args.max_int_bits, max_arith_gas=args.max_arith_gas)
            print(json.dumps(ir_doc, indent=2, sort_keys=True))
            return 0

        if args.cmd == "selftest":
            from .selftest import run_selftest

            return run_selftest()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
