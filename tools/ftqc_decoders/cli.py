"""Command-line interface for `ftqc_decoders`.

Exit codes (BootLoops convention):
  * `0`: PASS / certified / receipt verified
  * `1`: Counterexample / trapping-set failure witness found / verification mismatch
  * `2`: Refusal (`RefusalError`, invalid input, float input, missing optional backend)
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any

from .adapters.external_decoders import probe_external_backends
from .certify import build_receipt, load_problem_from_spec, verify_receipt
from .decimal_bounds import RefusalError


def _parse_code_shorthand(code_arg: str, prior: str = "1/1000", sector: str = "X") -> dict[str, Any]:
    if code_arg == "bb72":
        return {"kind": "bb72", "sector": sector, "prior": prior}
    if code_arg == "bb144":
        return {"kind": "bb144", "sector": sector, "prior": prior}
    if code_arg.startswith("toric:"):
        return {"kind": "toric", "length": int(code_arg.split(":", 1)[1]), "prior": prior}
    if code_arg.startswith("repetition:"):
        return {"kind": "repetition", "distance": int(code_arg.split(":", 1)[1]), "prior": prior}
    if code_arg.startswith("surface:"):
        parts = [p for p in code_arg.split(":", 1)[1].split(",") if p]
        d = int(parts[0])
        r = int(parts[1]) if len(parts) > 1 else d
        basis = parts[2].upper() if len(parts) > 2 else sector
        bad = "bad" in parts
        return {"kind": "surface_memory", "distance": d, "rounds": r, "basis": basis, "bad": bad, "prior": prior}
    if code_arg.endswith(".dem") or Path(code_arg).is_file():
        return {"kind": "stim_dem", "path": code_arg, "prior": prior}
    return {"kind": "css_code", "code": code_arg, "sector": sector, "prior": prior}


def _emit_json(data: Any, out_path: Path | None) -> None:
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if out_path is not None:
        out_path.write_text(text)
    else:
        sys.stdout.write(text)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="ftqc_decoders",
        description="Certified zero-float QEC decoders, trapping-set / d_eff verifiers, Stim .dem IO, and audited backends.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # 1. check SPEC.json [-o RECEIPT.json]
    p_check = sub.add_parser("check", help="Run a declarative JSON study and emit an ftqc_decoders-receipt-1")
    p_check.add_argument("spec", type=Path, help="Input JSON study specification")
    p_check.add_argument("-o", "--output", type=Path, default=None, help="Output receipt path")

    # 2. verify RECEIPT.json [--target SPEC.json]
    p_ver = sub.add_parser("verify", help="Deterministically replay and verify an ftqc_decoders-receipt-1")
    p_ver.add_argument("receipt", type=Path, help="Receipt JSON file")
    p_ver.add_argument("--target", type=Path, default=None, help="Optional original study JSON to verify against")

    # 2b. decode
    p_dec = sub.add_parser("decode", help="Decode a syndrome or injected fault list with any stdlib or external decoder")
    p_dec.add_argument("--code", required=True, help="Code spec (steane, golay, qr:47, bb72, bb144, toric:5, FILE.dem)")
    p_dec.add_argument("--sector", default="X", choices=["X", "Z"])
    p_dec.add_argument("--decoder", default="bp_osd", help="Decoder (bp_osd, bp_lsd, relay_bp, union_find, mwpm, ssf, sat_mwd, external:tesseract, ...)")
    p_dec.add_argument("--decoder-spec", type=Path, help="JSON decoder configuration, including ensemble permutations")
    p_dec.add_argument("--faults", default="", help="Comma-separated injected fault mechanism indices (e.g. 0,18,41)")
    p_dec.add_argument("--syndrome", type=int, default=None, help="Integer syndrome bitmask (if --faults omitted)")
    p_dec.add_argument("-o", "--output", type=Path, default=None)

    # 3. certify-radius
    p_rad = sub.add_parser("certify-radius", help="Certify operational decoding radius through weight R")
    p_rad.add_argument("--code", required=True, help="Code spec (e.g. steane, golay, qr:47, bb72, bb144, toric:5, FILE.dem)")
    p_rad.add_argument("--sector", default="X", choices=["X", "Z"])
    p_rad.add_argument("--decoder", default="bp_osd", help="Algorithm (bp_osd, bp_lsd, relay_bp, union_find, belief_find, mwpm, ssf, sat_mwd, external:tesseract, ...)")
    p_rad.add_argument("--osd-order", type=int, default=2)
    p_rad.add_argument("--radius", type=int, default=1)
    p_rad.add_argument("--budget", type=int, default=200_000)
    p_rad.add_argument("-o", "--output", type=Path, default=None)

    # 4. trapping-set
    p_ts = sub.add_parser("trapping-set", help="Search for split-stabilizer & midpoint trapping-set witnesses")
    p_ts.add_argument("--code", required=True)
    p_ts.add_argument("--sector", default="X", choices=["X", "Z"])
    p_ts.add_argument("--decoder", default="bp_only")
    p_ts.add_argument("--compare", default="relay_bp,bp_lsd,bp_osd", help="Comma-separated decoders to test on found witness")
    p_ts.add_argument("--max-exhaustive-weight", type=int, default=0)
    p_ts.add_argument("-o", "--output", type=Path, default=None)

    # 5. enclose
    p_enc = sub.add_parser("enclose", help="Compute zero-float outward-rounded logical error rate enclosures")
    p_enc.add_argument("--code", required=True)
    p_enc.add_argument("--sector", default="X", choices=["X", "Z"])
    p_enc.add_argument("--mode", default="peierls_cluster", choices=["exact_shells", "peierls_cluster", "stratified_shells", "matching_peierls", "cluster_cert"])
    p_enc.add_argument("--noise", default="depolarizing", choices=["depolarizing", "local-stochastic", "adversarial-pauli"])
    p_enc.add_argument("--decoder", default="bp_osd")
    p_enc.add_argument("--p", default="1/1000", help="Exact rational or decimal physical error probability string")
    p_enc.add_argument("--radius", type=int, default=1, help="Verified operational / component radius")
    p_enc.add_argument("--max-weight", type=int, default=2, help="Max shell weight for exact_shells / stratified_shells")
    p_enc.add_argument("-o", "--output", type=Path, default=None)

    # 6. convert-dem
    p_dem = sub.add_parser("convert-dem", help="Export any code / DEM spec to canonical Stim .dem text")
    p_dem.add_argument("--code", required=True)
    p_dem.add_argument("--sector", default="X", choices=["X", "Z"])
    p_dem.add_argument("--prior", default="1/1000")
    p_dem.add_argument("-o", "--output", type=Path, default=None)

    # 7. backends
    sub.add_parser("backends", help="List available stdlib and optional external QEC decoder backends")

    # 8. selftest
    sub.add_parser("selftest", help="Run the self-contained <2s cold-clone verification & mutant battery")

    # 9. proofread (T3 host-agnostic Proofreader CLI & presets)
    p_pr = sub.add_parser("proofread", help="Run host-agnostic Proofreader arbitration, P7 cost verification, or preset export")
    p_pr.add_argument("--preset", default="", help="Named preset (off, bposd_default, relay_osd_fallback, arb_tel, v3_portfolio, wex_paper_d, sf_stage1, g2_learned)")
    p_pr.add_argument("--print-env", action="store_true", help="Print preset env dict as zero-float JSON")
    p_pr.add_argument("--dem", type=Path, default=None, help="sparse-v1 DEM JSON file")
    p_pr.add_argument("--shots", type=Path, default=None, help="Syndrome lines file (or - for stdin)")
    p_pr.add_argument("--candidates", type=Path, default=None, help="Semicolon-separated candidate mechanism lists per shot")
    p_pr.add_argument("--triggers", type=Path, default=None, help="Optional 0/1 trigger flag per shot")
    p_pr.add_argument("--margin", type=int, default=0, help="Exact integer cost margin (0 = strict <)")
    p_pr.add_argument("--scale", type=int, default=1_000_000, help="Integer weight scale")
    p_pr.add_argument("--no-arbiter", action="store_true", help="Fallback only without cost comparison (RELAY_OSD)")
    p_pr.add_argument("--backend", choices=("python", "cpp"), default="python", help="Arbiter implementation")
    p_pr.add_argument("--verify-cost-log", nargs="+", default=None, help="Run P7 exact check on UHR_PROOFREAD_COST_LOG file(s)")
    p_pr.add_argument("--eval-model", type=Path, default=None, help="Evaluate zero-float JSON tree model on --vectors")
    p_pr.add_argument("--vectors", type=Path, default=None, help="Test vectors JSON for --eval-model")
    p_pr.add_argument("-o", "--output", type=Path, default=None)

    p_frontier = sub.add_parser("frontier", help="Experimental Frontier class decoding")
    p_frontier.add_argument("input", type=Path, help="JSON columns, detector_count, observable_count and syndrome")
    p_frontier.add_argument("--arm", default="fr_plain", help="Frontier decoding arm")
    p_frontier.add_argument("--precision", type=int, default=None, help="Optional Arb precision in bits")
    p_frontier.add_argument("--binary", type=Path, default=None, help="Optional Frontier executable")
    p_frontier.add_argument("--transfer-binary", type=Path, help="Optional native parity regrouping executable")
    p_frontier.add_argument("--bp-binary", type=Path, default=None, help="Optional BP executable")
    p_frontier.add_argument("-o", "--output", type=Path, default=None)

    args = parser.parse_args(argv)

    try:
        if args.command == "frontier":
            from fractions import Fraction
            def reject_float(token: str) -> None:
                raise RefusalError("FLOAT-INPUT-REFUSED", f"Float literal {token} forbidden; quote exact priors")

            try:
                text = args.input.read_text(encoding="utf-8")
            except OSError as exc:
                raise RefusalError("FRONTIER-INPUT-UNAVAILABLE", str(exc)) from exc
            raw = json.loads(text, parse_float=reject_float, parse_constant=reject_float)
            if not isinstance(raw, dict) or not isinstance(raw.get("columns"), list):
                raise ValueError("input must be an object with a columns array")
            columns = []
            for column in raw["columns"]:
                if (not isinstance(column, list) or len(column) != 3
                        or type(column[0]) is not int or type(column[1]) is not int
                        or not isinstance(column[2], str)):
                    raise ValueError("each column must be [detector mask, logical mask, exact prior string]")
                try:
                    prior = Fraction(column[2])
                except ZeroDivisionError as exc:
                    raise ValueError("prior denominator must be nonzero") from exc
                columns.append((column[0], column[1], prior))
            for key in ("detector_count", "observable_count", "syndrome"):
                if type(raw.get(key)) is not int:
                    raise ValueError(f"{key} must be an integer")
            try:
                from .frontier_decode import Decoder
                decoder = Decoder(columns, raw["detector_count"], raw["observable_count"],
                                  binary=str(args.binary) if args.binary else None,
                                  transfer_binary=str(args.transfer_binary) if args.transfer_binary else None,
                                  bp_binary=str(args.bp_binary) if args.bp_binary else None)
                result = decoder.decode(raw["syndrome"], arm=args.arm, precision=args.precision)
            except (ImportError, OSError) as exc:
                raise RefusalError("FRONTIER-BACKEND-UNAVAILABLE", str(exc)) from exc

            def check_zero_float(value: Any) -> None:
                if type(value) not in (str, bool, int, dict, list, tuple, type(None)):
                    raise ValueError("Frontier output contains a float")
                if isinstance(value, dict):
                    for item in value.values():
                        check_zero_float(item)
                elif isinstance(value, (list, tuple)):
                    for item in value:
                        check_zero_float(item)
            check_zero_float(result)
            _emit_json(result, args.output)
            return 0

        if args.command == "proofread":
            import subprocess
            from . import proofreader as pr_mod

            if args.print_env or (args.preset and args.dem is None and args.eval_model is None and args.verify_cost_log is None):
                if args.preset not in pr_mod.PROOFREAD_PRESETS:
                    raise RefusalError("UNKNOWN-PRESET", f"Unknown preset {args.preset!r}; choose from {sorted(pr_mod.PROOFREAD_PRESETS)}")
                _emit_json({"preset": args.preset, "env": pr_mod.PROOFREAD_PRESETS[args.preset]}, args.output)
                return 0
            if args.verify_cost_log is not None:
                if args.dem is None:
                    raise RefusalError("MISSING-DEM", "--verify-cost-log requires --dem")
                rep = pr_mod.verify_cost_log(str(args.dem), args.verify_cost_log, scale=args.scale)
                _emit_json(rep, args.output)
                return 0 if rep["status"] == "PASS" else 1
            if args.eval_model is not None:
                if args.vectors is None:
                    raise RefusalError("MISSING-VECTORS", "--eval-model requires --vectors")
                meta, models = pr_mod.load_int_tree_json(str(args.eval_model))
                vdata = json.loads(args.vectors.read_text(encoding="utf-8"), parse_float=lambda tok: (_ for _ in ()).throw(RefusalError("FLOAT-INPUT-REFUSED", f"Float {tok} forbidden")))
                checked = 0
                mismatches = 0
                for vec in vdata["vectors"]:
                    feats = [int(x) for x in vec["features"]]
                    for mn, expv in vec["expected"].items():
                        got = models[mn].predict_one(feats)
                        checked += 1
                        if got != int(expv):
                            mismatches += 1
                rep = {"checked": checked, "mismatches": mismatches, "manifest_sha256": str(meta.get("manifest_sha256", ""))}
                _emit_json(rep, args.output)
                return 0 if mismatches == 0 else 1
            if args.dem is None or args.candidates is None:
                raise RefusalError("MISSING-ARGS", "proofread requires --dem and --candidates (or --preset / --verify-cost-log / --eval-model)")
            if args.backend == "cpp":
                exe = Path(__file__).resolve().parent / "accel" / "proofreader_cli"
                if not exe.is_file():
                    raise RefusalError("MISSING-BINARY", f"Build {exe} with make -C tools/ftqc_decoders/accel proofreader_cli")
                cmd = [str(exe), "--dem", str(args.dem), "--shots", str(args.shots) if args.shots else "-", "--candidates", str(args.candidates), "--margin", str(args.margin), "--scale", str(args.scale)]
                if args.triggers is not None:
                    cmd.extend(["--triggers", str(args.triggers)])
                if args.no_arbiter:
                    cmd.append("--no-arbiter")
                proc = subprocess.run(cmd, capture_output=True, text=True)
                if proc.returncode != 0:
                    raise RefusalError("CLI-FAILED", proc.stderr.strip())
                if args.output is not None:
                    args.output.write_text(proc.stdout, encoding="utf-8")
                else:
                    sys.stdout.write(proc.stdout)
                return 0
            # Exact Python reference backend
            dem_obj = json.loads(args.dem.read_text(encoding="utf-8"), parse_float=lambda tok: (_ for _ in ()).throw(RefusalError("FLOAT-INPUT-REFUSED", f"Float {tok} forbidden")))
            w_int, _ = pr_mod.exact_dem_weights(dem_obj["mechanisms"], scale=args.scale)
            arb = pr_mod.ExactArbiterPy(dem_obj["num_detectors"], dem_obj["num_observables"], dem_obj["mechanisms"], w_int)
            shot_lines = [ln.strip() for ln in (sys.stdin.read() if (args.shots is None or str(args.shots) == "-") else args.shots.read_text(encoding="utf-8")).splitlines() if ln.strip()]
            cand_lines = [ln.strip() for ln in args.candidates.read_text(encoding="utf-8").splitlines() if ln.strip()]
            trig_lines = [ln.strip() for ln in args.triggers.read_text(encoding="utf-8").splitlines() if ln.strip()] if args.triggers is not None else ["1"] * len(shot_lines)
            if len(cand_lines) != len(shot_lines) or len(trig_lines) != len(shot_lines):
                raise RefusalError("LINE-COUNT-MISMATCH", "shots/candidates/triggers lengths differ")
            out_lines = []
            for sl, cl, tl in zip(shot_lines, cand_lines, trig_lines):
                body = sl[2:] if sl.startswith("s:") else sl
                dets = [] if (not body or body == "0") else [int(x) for x in body.split(",") if x.strip()]
                cands = []
                for part in cl.split(";"):
                    pt = part.strip()
                    cands.append([] if (not pt or pt in ("-", "none")) else [int(x) for x in pt.split(",") if x.strip()])
                widx, ok, cost, obs_m = arb.arbitrate_candidates(dets, cands, trigger=(int(tl) != 0), min_margin=args.margin, no_arbiter=args.no_arbiter)
                out_lines.append(f"{format(obs_m, 'x')} {1 if ok else 0} {cost if ok else -1} {widx}")
            text = "\n".join(out_lines) + "\n"
            if args.output is not None:
                args.output.write_text(text, encoding="utf-8")
            else:
                sys.stdout.write(text)
            return 0

        if args.command == "selftest":
            from .selftest import run_all

            return run_all()

        if args.command == "backends":
            info = {
                "stdlib_zero_float_decoders": [
                    "bp_only",
                    "bp_osd",
                    "bp_lsd",
                    "relay_bp",
                    "union_find",
                    "belief_find",
                    "mwpm",
                    "ssf",
                    "sat_mwd",
                ],
                "external_optional_backends": probe_external_backends(),
            }
            _emit_json(info, None)
            return 0

        if args.command == "convert-dem":
            prob = load_problem_from_spec(_parse_code_shorthand(args.code, prior=args.prior, sector=args.sector))
            dem_txt = prob.to_stim_dem_text()
            if args.output is not None:
                args.output.write_text(dem_txt)
            else:
                sys.stdout.write(dem_txt)
            return 0

        if args.command == "check":
            raw_spec = json.loads(args.spec.read_text(), parse_float=lambda s: (_ for _ in ()).throw(RefusalError("FLOAT-INPUT-REFUSED", f"Float literal {s} forbidden in JSON spec; quote as string")))
            rec = build_receipt(raw_spec, base_dir=args.spec.parent)
            _emit_json(rec, args.output)
            st = rec["result"].get("status", "proved")
            return 1 if st in ("counterexample", "failed", "non_converged") else 0

        if args.command == "verify":
            raw_rec = json.loads(args.receipt.read_text(), parse_float=lambda s: (_ for _ in ()).throw(RefusalError("FLOAT-INPUT-REFUSED", f"Float literal {s} forbidden in receipt")))
            target_obj = None
            base_d = args.receipt.parent
            if args.target is not None:
                target_obj = json.loads(args.target.read_text(), parse_float=lambda s: (_ for _ in ()).throw(RefusalError("FLOAT-INPUT-REFUSED", f"Float literal {s} forbidden in target")))
                base_d = args.target.parent
            rep = verify_receipt(raw_rec, target_study=target_obj, base_dir=base_d)
            _emit_json(rep, None)
            return 0

        if args.command == "decode":
            study_d: dict[str, Any] = {
                "study": "decode",
                "problem": _parse_code_shorthand(args.code, sector=args.sector),
                "decoder": json.loads(args.decoder_spec.read_text()) if args.decoder_spec else args.decoder,
            }
            if args.faults.strip():
                study_d["fault_mechanisms"] = [int(x.strip()) for x in args.faults.split(",") if x.strip()]
            else:
                study_d["syndrome"] = int(args.syndrome or 0)
            rec = build_receipt(study_d)
            _emit_json(rec, args.output)
            return 0 if rec["result"]["converged"] else 1

        if args.command == "certify-radius":
            dec_spec: str | dict[str, Any] = (
                {"algorithm": args.decoder, "osd_order": args.osd_order}
                if args.decoder in ("bp_osd", "bp_lsd")
                else args.decoder
            )
            study = {
                "study": "certify_radius",
                "problem": _parse_code_shorthand(args.code, sector=args.sector),
                "decoder": dec_spec,
                "target_radius": args.radius,
                "budget_cap": args.budget,
            }
            rec = build_receipt(study)
            _emit_json(rec, args.output)
            return 1 if rec["result"]["status"] == "counterexample" else 0

        if args.command == "trapping-set":
            comps = [c.strip() for c in args.compare.split(",") if c.strip()]
            study = {
                "study": "trapping_set",
                "problem": _parse_code_shorthand(args.code, sector=args.sector),
                "decoder": args.decoder,
                "max_exhaustive_weight": args.max_exhaustive_weight,
                "compare_decoders": comps,
            }
            rec = build_receipt(study)
            _emit_json(rec, args.output)
            return 0

        if args.command == "enclose":
            mode_map = {
                "exact_shells": "enclose_exact_shells",
                "peierls_cluster": "enclose_peierls_cluster",
                "stratified_shells": "enclose_stratified_shells",
                "matching_peierls": "matching_peierls",
                "cluster_cert": "cluster_cert",
            }
            study = {
                "study": mode_map[args.mode],
                "problem": _parse_code_shorthand(args.code, sector=args.sector),
                "decoder": args.decoder,
                "physical_p": args.p,
            }
            if args.mode == "matching_peierls":
                study["noise"] = args.noise
            elif args.mode == "cluster_cert":
                study["noise"] = args.noise
                study["max_cluster_size"] = args.max_weight
                study["decoder"] = {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": args.radius}
            elif args.mode == "peierls_cluster":
                study["verified_component_radius"] = args.radius
            elif args.mode == "exact_shells":
                study["verified_radius"] = args.radius
                study["max_exact_weight"] = args.max_weight
            else:
                study["verified_radius"] = args.radius
                study["max_shell_weight"] = args.max_weight
            rec = build_receipt(study)
            _emit_json(rec, args.output)
            return 0

    except RefusalError as exc:
        sys.stderr.write(f"REFUSED: {exc}\n")
        return 2
    except (KeyError, ValueError, json.JSONDecodeError) as exc:
        sys.stderr.write(f"ERROR: {exc}\n")
        return 2

    return 0
