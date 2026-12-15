"""CLI front door for tools/ftqc_lppm_peak."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

_TOOLS_ROOT = str(Path(__file__).resolve().parent.parent)
if _TOOLS_ROOT not in sys.path:
    sys.path.insert(0, _TOOLS_ROOT)

from ftqc_lppm_factories.exact_math import dump_json_strict, reject_float_json_load  # noqa: E402

from .box_audit import audit_box_decomposition, audit_factory_peak_metrics  # noqa: E402
from .buffer_peak_opt import joint_optimize_buffer_and_jit  # noqa: E402
from .compute_peak_opt import refactor_xppm_accumulators, stagger_independent_waves  # noqa: E402
from .dag_consolidate import consolidate_identical_factories  # noqa: E402
from .factory_peak_opt import optimize_factory_peak, optimize_factory_vrun, pinned_factory_ids  # noqa: E402


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m ftqc_lppm_peak", description="Peak-qubit * duration (V_box) L-PPM optimizer")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_aud = sub.add_parser("audit", help="Exact 80-digit V_box decomposition")
    p_aud.add_argument("--dag", required=True)
    p_aud.add_argument("--compute", required=True)
    p_aud.add_argument("--comp-root", default=None)

    p_fac = sub.add_parser("opt-factory", help="Optimize standalone factory for W_peak * T_run")
    p_fac.add_argument("--factory", required=True)
    p_fac.add_argument("--out", required=True)
    p_fac.add_argument("--sa-steps", type=int, default=256)
    p_fac.add_argument("--seed", type=int, default=20261212)
    p_fac.add_argument("--try-compress", action="store_true")
    p_fac.add_argument("--mode", choices=["wt", "v_min"], default="wt")

    p_sub = sub.add_parser("opt-submission", help="Jointly optimize DAG + compute for V_box")
    p_sub.add_argument("--dag", required=True)
    p_sub.add_argument("--compute", required=True)
    p_sub.add_argument("--out-dag", required=True)
    p_sub.add_argument("--out-compute", required=True)
    p_sub.add_argument("--k-cycles", type=int, default=12)
    p_sub.add_argument("--waves", type=int, default=1)
    p_sub.add_argument("--sa-steps", type=int, default=64)
    p_sub.add_argument("--seed", type=int, default=20261212)
    p_sub.add_argument("--comp-root", default=None)
    p_sub.add_argument("--objective", choices=["v_box", "v_total"], default="v_box")

    args = parser.parse_args(argv)
    if args.cmd == "audit":
        dag_doc = reject_float_json_load(args.dag)
        comp_doc = reject_float_json_load(args.compute)
        rep = audit_box_decomposition(dag_doc, comp_doc, comp_root=args.comp_root)
        rep_clean = {k: v for k, v in rep.items() if k != "_exact"}
        dump_json_strict(rep_clean, args.dag + ".box_audit.json")
        return 0
    if args.cmd == "opt-factory":
        fac_doc = reject_float_json_load(args.factory)
        facs = fac_doc.get("factories", [fac_doc])
        pinned = pinned_factory_ids(facs)
        opt_facs = [
            (optimize_factory_vrun(f, sa_steps=args.sa_steps, pinned_ids=pinned) if args.mode == "v_min"
             else optimize_factory_peak(f, seed=args.seed, sa_steps=args.sa_steps, try_compress=args.try_compress, pinned_ids=pinned))
            for f in facs
        ]
        out_doc = dict(fac_doc, factories=opt_facs) if "factories" in fac_doc else opt_facs[0]
        dump_json_strict(out_doc, args.out, gzip_out=str(args.out).endswith(".gz"))
        return 0
    if args.cmd == "opt-submission":
        dag_doc = reject_float_json_load(args.dag)
        comp_doc = reject_float_json_load(args.compute)
        pinned = pinned_factory_ids(dag_doc.get("factories", []), comp_root=args.comp_root)
        dag_doc["factories"] = [
            (optimize_factory_vrun(f, sa_steps=args.sa_steps, pinned_ids=pinned) if args.objective == "v_total"
             else optimize_factory_peak(f, seed=args.seed, sa_steps=args.sa_steps, pinned_ids=pinned))
            for f in dag_doc["factories"]
        ]
        comp_doc, _ = refactor_xppm_accumulators(comp_doc, k_cycles=args.k_cycles)
        if args.waves > 1:
            comp_doc, _ = stagger_independent_waves(comp_doc, n_waves=args.waves)
        dag_doc, _ = consolidate_identical_factories(dag_doc, comp_doc, comp_root=args.comp_root)
        dag_doc, comp_doc, _ = joint_optimize_buffer_and_jit(
            dag_doc, comp_doc, objective=args.objective, comp_root=args.comp_root
        )
        dump_json_strict(dag_doc, args.out_dag, gzip_out=str(args.out_dag).endswith(".gz"))
        dump_json_strict(comp_doc, args.out_compute, gzip_out=str(args.out_compute).endswith(".gz"))
        return 0
    return 1
