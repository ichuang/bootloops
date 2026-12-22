"""CLI for ftqc_distance: python3 -m ftqc_distance <subcommand> ..."""
from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

from .dem_export import (
    export_card_context,
    export_stim_circuit_dem,
    save_export,
)
from .lower import (
    run_gurobi_lower,
    run_highs_lower,
    run_qedist_native,
    run_sat_lrat_lower,
    run_tropidist_lower,
    triangular_root_bounds,
)
from .receipts import (
    ReceiptError,
    assemble_certificate,
    dump_json_strict,
    load_json_strict,
    verify_certificate,
)
from .replay import replay_dual_witness, write_challenge_json
from .shard import emit_shard_plan, merge_shard_receipts, write_task_file
from .upper import (
    search_bposd_random_eta,
    search_isd_evolutionary,
    search_sqetch_gpu,
    search_stim_undetectable,
)


def _load_columns_for_sector(
    export_obj: Dict[str, Any], sector: str
) -> Tuple[int, int, List[Tuple[List[int], int]]]:
    sec = sector.strip().upper()
    if sec == "FULL":
        return (
            int(export_obj["n_det"]),
            int(export_obj["n_obs"]),
            [(list(d), int(o)) for d, o in export_obj["columns"]],
        )
    split = export_obj.get("css_sector_split", {})
    if not split.get("valid"):
        raise ValueError(f"Sector {sec!r} requested, but CSS sector split invalid: {split.get('reason')}")
    if sec == "X":
        return (
            int(split["n_det_x"]),
            int(split["n_obs_x"]),
            [(list(d), int(o)) for d, o in split["cols_x"]],
        )
    if sec == "Z":
        return (
            int(split["n_det_z"]),
            int(split["n_obs_z"]),
            [(list(d), int(o)) for d, o in split["cols_z"]],
        )
    raise ValueError(f"Unknown sector {sector!r}; expected FULL, X, or Z")


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="ftqc_distance")
    sub = ap.add_subparsers(dest="cmd", required=True)

    # export
    pe = sub.add_parser("export")
    pe.add_argument("--card-dir")
    pe.add_argument("--context")
    pe.add_argument("--competition-root")
    pe.add_argument("--stim")
    pe.add_argument("--p", help="exact Fraction override, e.g. 1/1000")
    pe.add_argument("--no-stim-crosscheck", action="store_true")
    pe.add_argument("--summary-only", action="store_true")
    pe.add_argument("--include-stim-text", action="store_true")
    pe.add_argument("-o", "--out", required=True)

    # upper
    pu = sub.add_parser("upper")
    pu.add_argument("--input", required=True, help="exported DEM JSON")
    pu.add_argument("--sector", default="FULL")
    pu.add_argument("--engine", required=True, choices=["stim", "bposd", "isd", "sqetch"])
    pu.add_argument("--trials", type=int, default=200)
    pu.add_argument("--seed", type=int, default=0)
    pu.add_argument("--seconds", type=int, default=60)
    pu.add_argument("-o", "--out", required=True)

    # lower
    pl = sub.add_parser("lower")
    pl.add_argument("--input", required=True, help="exported DEM JSON")
    pl.add_argument("--sector", default="FULL")
    pl.add_argument("--engine", required=True, choices=["tropidist", "qedist", "sat_lrat", "highs", "gurobi"])
    pl.add_argument("--cutoff", type=int, required=True)
    pl.add_argument("--threads", type=int, default=1)
    pl.add_argument("--seconds", type=int, default=600)
    pl.add_argument("--tropidist-dir")
    pl.add_argument("-o", "--out", required=True)

    # lower-shard
    pls = sub.add_parser("lower-shard")
    pls.add_argument("--input", required=True)
    pls.add_argument("--sector", default="FULL")
    pls.add_argument("--engine", required=True, choices=["qedist"])
    pls.add_argument("--cutoff", type=int, required=True)
    pls.add_argument("--shard-id", type=int, required=True)
    pls.add_argument("--num-shards", type=int, required=True)
    pls.add_argument("--frontier-depth", type=int, default=1)
    pls.add_argument("--plan-id", required=True)
    pls.add_argument("--instance-sha256", required=True)
    pls.add_argument("--dem-sha256", required=True)
    pls.add_argument("--engine-pin", required=True)
    pls.add_argument("--seconds", type=int, default=1800)
    pls.add_argument("--out", required=True)

    # shard
    psh = sub.add_parser("shard")
    psh.add_argument("--input", required=True)
    psh.add_argument("--sector", default="FULL")
    psh.add_argument("--engine", required=True, choices=["qedist"])
    psh.add_argument("--engine-pin", required=True)
    psh.add_argument("--cutoff", type=int, required=True)
    psh.add_argument("--num-shards", type=int, required=True)
    psh.add_argument("--frontier-depth", type=int, default=1)
    psh.add_argument("--results-dir", required=True)
    psh.add_argument("--python-bin", default="python3")
    psh.add_argument("--plan-out", required=True)
    psh.add_argument("--tasks-out", required=True)

    # merge
    pm = sub.add_parser("merge")
    pm.add_argument("--plan", required=True)
    pm.add_argument("--shard-dir", required=True)
    pm.add_argument("-o", "--out", required=True)

    # replay
    pr = sub.add_parser("replay")
    pr.add_argument("--input", required=True, help="exported DEM JSON")
    pr.add_argument("--witness", required=True, help="JSON with dem_indices")
    pr.add_argument("--challenge-out")
    pr.add_argument("-o", "--out", required=True)

    # certify
    pc = sub.add_parser("certify")
    pc.add_argument("--instance-id", required=True)
    pc.add_argument("--instance-sha256", required=True)
    pc.add_argument("--dem-sha256", required=True)
    pc.add_argument("--sector", default="FULL")
    pc.add_argument("--threshold", action="append", default=[])
    pc.add_argument("--witness", action="append", default=[])
    pc.add_argument("-o", "--out", required=True)

    # verify
    pv = sub.add_parser("verify")
    pv.add_argument("receipt")
    pv.add_argument("--require-two-engine", action="store_true")

    args = ap.parse_args(argv)

    if args.cmd == "export":
        if args.stim:
            obj = export_stim_circuit_dem(Path(args.stim), include_columns=not args.summary_only)
        else:
            if not (args.card_dir and args.context and args.competition_root):
                ap.error("card export requires --card-dir, --context, and --competition-root")
            p_ov = Fraction(args.p) if args.p else None
            obj = export_card_context(
                Path(args.card_dir),
                args.context,
                Path(args.competition_root),
                p_override=p_ov,
                stim_crosscheck=not args.no_stim_crosscheck,
                include_columns=not args.summary_only,
                include_stim_text=args.include_stim_text,
            )
        save_export(obj, Path(args.out))
        if obj.get("stim_crosscheck", {}).get("status") == "DISAGREES":
            print(f"DISAGREES: {obj['stim_crosscheck']['reason']}", file=sys.stderr)
            return 1
        return 0

    if args.cmd == "upper":
        exp = load_json_strict(Path(args.input))
        n_det, n_obs, cols = _load_columns_for_sector(exp, args.sector)
        if args.engine == "stim":
            st = exp.get("stim_text")
            if not st:
                raise ValueError("stim upper search requires export with --include-stim-text")
            res = search_stim_undetectable(st, cols, n_det, n_obs)
        elif args.engine == "bposd":
            res = search_bposd_random_eta(n_det, n_obs, cols, num_trials=args.trials, seed=args.seed, max_seconds=args.seconds)
        elif args.engine == "isd":
            res = search_isd_evolutionary(n_det, n_obs, cols, trials=args.trials, seed=args.seed, max_seconds=args.seconds)
        else:
            res = search_sqetch_gpu(n_det, n_obs, cols, num_trials=args.trials, seed=args.seed)
        res["instance_sha256"] = exp["circuit_sha256"]
        res["dem_sha256"] = exp["dem_sha256"]
        res["sector"] = args.sector.upper()
        dump_json_strict(res, Path(args.out))
        return 0

    if args.cmd == "lower":
        exp = load_json_strict(Path(args.input))
        n_det, n_obs, cols = _load_columns_for_sector(exp, args.sector)
        if args.engine == "tropidist":
            res = run_tropidist_lower(
                n_det, n_obs, cols,
                cutoff=args.cutoff,
                threads=args.threads,
                time_limit_s=args.seconds,
                tropidist_dir=Path(args.tropidist_dir) if args.tropidist_dir else None,
            )
        elif args.engine == "qedist":
            res = run_qedist_native(n_det, n_obs, cols, cutoff=args.cutoff, seconds=args.seconds)
        elif args.engine == "sat_lrat":
            res = run_sat_lrat_lower(n_det, n_obs, cols, cutoff=args.cutoff, timeout_s=args.seconds)
        elif args.engine == "highs":
            res = run_highs_lower(n_det, n_obs, cols, cutoff=args.cutoff, time_limit_s=args.seconds)
        else:
            res = run_gurobi_lower(n_det, n_obs, cols, cutoff=args.cutoff, time_limit_s=args.seconds)
        res["instance_sha256"] = exp["circuit_sha256"]
        res["dem_sha256"] = exp["dem_sha256"]
        res["sector"] = args.sector.upper()
        dump_json_strict(res, Path(args.out))
        return 0

    if args.cmd == "lower-shard":
        exp = load_json_strict(Path(args.input))
        n_det, n_obs, cols = _load_columns_for_sector(exp, args.sector)
        rb, re_ = triangular_root_bounds(len(cols), args.num_shards, args.shard_id)
        res = run_qedist_native(
            n_det, n_obs, cols,
            cutoff=args.cutoff,
            seconds=args.seconds,
            root_begin=rb,
            root_end=re_,
        )
        res.update(
            {
                "plan_id": args.plan_id,
                "instance_sha256": args.instance_sha256,
                "dem_sha256": args.dem_sha256,
                "sector": args.sector.upper(),
                "engine": args.engine,
                "engine_pin": args.engine_pin,
                "cutoff": int(args.cutoff),
                "shard_id": int(args.shard_id),
                "num_shards": int(args.num_shards),
                "frontier_depth": int(args.frontier_depth),
                "root_begin": rb,
                "root_end": re_,
            }
        )
        dump_json_strict(res, Path(args.out))
        return 0 if res.get("completed") is True else 1

    if args.cmd == "shard":
        exp = load_json_strict(Path(args.input))
        res = emit_shard_plan(
            instance_id=exp.get("card_id", exp.get("source_path", "unknown")) + ":" + exp.get("context_id", "full"),
            instance_sha256=exp["circuit_sha256"],
            dem_sha256=exp["dem_sha256"],
            sector=args.sector.upper(),
            engine=args.engine,
            engine_pin=args.engine_pin,
            cutoff=args.cutoff,
            num_shards=args.num_shards,
            frontier_depth=args.frontier_depth,
            input_path=args.input,
            results_dir=args.results_dir,
            python_bin=args.python_bin,
        )
        dump_json_strict(res["plan"], Path(args.plan_out))
        write_task_file(res["task_lines"], Path(args.tasks_out))
        return 0

    if args.cmd == "merge":
        try:
            merged = merge_shard_receipts(Path(args.plan), Path(args.shard_dir))
        except ReceiptError as exc:
            print(f"REFUSED: {exc}", file=sys.stderr)
            return 1
        dump_json_strict(merged, Path(args.out))
        return 0

    if args.cmd == "replay":
        exp = load_json_strict(Path(args.input))
        wit = load_json_strict(Path(args.witness))
        idxs = [int(i) for i in wit["dem_indices"]]
        cols = [(list(d), int(o)) for d, o in exp["columns"]]
        prov = exp.get("provenance")
        res = replay_dual_witness(
            cols,
            int(exp["n_det"]),
            int(exp["n_obs"]),
            idxs,
            provenance=prov,
            stim_text_noiseless=exp.get("stim_text"),
        )
        dump_json_strict(res, Path(args.out))
        if args.challenge_out and res["replay_referee_ok"]:
            write_challenge_json(idxs, Path(args.challenge_out))
        return 0 if res["replay_referee_ok"] else 1

    if args.cmd == "certify":
        thresholds = [load_json_strict(Path(p)) for p in args.threshold]
        witnesses = [load_json_strict(Path(p)) for p in args.witness]
        try:
            rec = assemble_certificate(
                instance_id=args.instance_id,
                instance_sha256=args.instance_sha256,
                dem_sha256=args.dem_sha256,
                sector=args.sector.upper(),
                thresholds=thresholds,
                witnesses=witnesses,
            )
        except ReceiptError as exc:
            print(f"REFUSED: {exc}", file=sys.stderr)
            return 1
        dump_json_strict(rec, Path(args.out))
        return 0

    if args.cmd == "verify":
        try:
            rec = load_json_strict(Path(args.receipt))
        except ReceiptError as exc:
            print(f"REFUSED: {exc}", file=sys.stderr)
            return 1
        ok, msg = verify_certificate(rec, require_two_engine=args.require_two_engine)
        if not ok:
            print(f"REFUSED: {msg}", file=sys.stderr)
            return 1
        print(f"ok {rec['instance_id']} {rec['interval']}")
        return 0

    return 2


if __name__ == "__main__":
    sys.exit(main())
