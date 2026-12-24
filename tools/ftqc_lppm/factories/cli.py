"""Command-line interface for `ftqc_lppm.factories` (pilots, search workers, compile, & replay)."""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path
import sys
from typing import Any, Dict, List

from .catalytic_lppm import audit_c2t_catalytic_lppm, audit_catalytic_10_2_2_lppm, evaluate_individual_t_marginals
from .champion_wiring import evaluate_on_competition_verifier, inspect_champion_dag
from .compiler import compress_lppm_schedule
from .exact_math import ast_zero_float_div_audit, dump_json_strict, frac_div, reject_float_json_load
from .qldpc_audit import (
    audit_clifford_check_factory,
    audit_hybrid_w1_ec,
    compare_tricycle_vs_klein,
    standard_tricycle_catalog,
    wrap_ftqc_magic_tricycle,
)
from .symbol_search import (
    build_f4_cs_factory_receipts,
    search_klein_compression_and_feeders,
    search_open_box_r12_even,
    search_open_box_r9,
    search_track1_d4_t,
)


def main(argv: List[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python3 -m ftqc_lppm_factories", description="Exact zero-float L-PPM factory toolkit")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_audit = sub.add_parser("ast-audit", help="Verify P0 zero-float and zero-ast.Div compliance")
    p_audit.add_argument("--pkg-dir", default=str(Path(__file__).resolve().parent))

    p_comp = sub.add_parser("compress", help="Optimize V_run on an existing lppm-factory-v1 JSON")
    p_comp.add_argument("--factory", required=True)
    p_comp.add_argument("--out", required=True)
    p_comp.add_argument("--restarts", type=int, default=32)
    p_comp.add_argument("--seed", type=int, default=20261212)

    p_box9 = sub.add_parser("search-box9", help="Search r=9 open CCZ->TOF boxes (26->4, 28->4, 30->4, 21->3)")
    p_box9.add_argument("--m-in", type=int, default=28)
    p_box9.add_argument("--m-out", type=int, default=4)
    p_box9.add_argument("--trials", type=int, default=200)
    p_box9.add_argument("--seed", type=int, default=20261212)
    p_box9.add_argument("--out", required=True)

    p_box12 = sub.add_parser("search-box12", help="Search r=12 even m_in -> 2 d_sym>=4 CCZ->TOF box")
    p_box12.add_argument("--m-in", type=int, default=16)
    p_box12.add_argument("--trials", type=int, default=200)
    p_box12.add_argument("--seed", type=int, default=20261212)
    p_box12.add_argument("--out", required=True)

    p_t1 = sub.add_parser("search-t1-d4", help="Search Track 1 d=4 T codes beating 51.30 qc/T")
    p_t1.add_argument("--n-min", type=int, default=90)
    p_t1.add_argument("--n-max", type=int, default=135)
    p_t1.add_argument("--r-min", type=int, default=11)
    p_t1.add_argument("--r-max", type=int, default=15)
    p_t1.add_argument("--trials", type=int, default=200)
    p_t1.add_argument("--seed", type=int, default=20261212)
    p_t1.add_argument("--out", required=True)

    p_qldpc = sub.add_parser("audit-qldpc", help="Emit zero-float P-Thm-1/3/4 qLDPC & catalytic receipts")
    p_qldpc.add_argument("--out", required=True)

    p_klein = sub.add_parser("search-klein", help="Optimize Klein_25CCZ_3TOF_twins L2 compression & L1 feeders")
    p_klein.add_argument("--klein-json", required=True)
    p_klein.add_argument("--restarts", type=int, default=48)
    p_klein.add_argument("--seed", type=int, default=20261212)
    p_klein.add_argument("--out", required=True)

    args = ap.parse_args(argv)
    if args.cmd == "ast-audit":
        res = ast_zero_float_div_audit(args.pkg_dir)
        print(res)
        return 0
    if args.cmd == "compress":
        doc = reject_float_json_load(args.factory)
        fac = doc["factories"][-1] if "factories" in doc else doc
        comp = compress_lppm_schedule(fac, restarts=args.restarts, seed=args.seed)
        if "factories" in doc:
            doc_out = dict(doc)
            doc_out["factories"] = list(doc["factories"][:-1]) + [comp]
        else:
            doc_out = comp
        dump_json_strict(doc_out, args.out)
        return 0
    if args.cmd == "search-box9":
        res = search_open_box_r9(args.m_in, args.m_out, seed=args.seed, trials=args.trials)
        dump_json_strict(res, args.out)
        return 0
    if args.cmd == "search-box12":
        res = search_open_box_r12_even(args.m_in, seed=args.seed, trials=args.trials)
        dump_json_strict(res, args.out)
        return 0
    if args.cmd == "search-t1-d4":
        res = search_track1_d4_t(
            args.n_min, args.n_max, args.r_min, args.r_max, seed=args.seed, trials=args.trials
        )
        dump_json_strict(res, args.out)
        return 0
    if args.cmd == "search-klein":
        doc = reject_float_json_load(args.klein_json)
        res = search_klein_compression_and_feeders(doc, restarts=args.restarts, seed=args.seed)
        dump_json_strict(res, args.out)
        return 0
    if args.cmd == "audit-qldpc":
        cat = standard_tricycle_catalog()
        receipt: Dict[str, Any] = {
            "wrapped_ftqc_magic_koszul_2x2x2": {
                k: v for k, v in wrap_ftqc_magic_tricycle(2, 2, 2).items() if k not in ("hx_rows", "hz_rows", "mz_rows")
            },
            "tricycles_vs_klein": {nm: compare_tricycle_vs_klein(tr, fanout=False) for nm, tr in cat.items()},
            "tricycles_fanout_vs_klein": {nm: compare_tricycle_vs_klein(tr, fanout=True) for nm, tr in cat.items()},
            "clifford_checks": {
                nm: audit_clifford_check_factory(nm)
                for nm in ("steane_15", "dasu_14", "kg_21_3_5_2layer", "min_heo_cs_6_2_4", "min_heo_ccz_7_3_4", "hbw_xsdg_gauging")
            },
            "hybrid_w1_ec": {
                "bh_49_1_5_t": audit_hybrid_w1_ec(5, 1411, 49, name="bh_49_1_5_t"),
                "jvbs_165_1_5_t": audit_hybrid_w1_ec(5, 784245, 165, name="jvbs_165_1_5_t"),
                "rm_126_2_6_t2": audit_hybrid_w1_ec(6, 651, 126, name="rm_126_2_6_t2"),
                "rm_127_1_7_t": audit_hybrid_w1_ec(7, 11811, 127, name="rm_127_1_7_t"),
            },
            "catalytic_10_2_2_I_SX": audit_catalytic_10_2_2_lppm("1/1000", twirl="I_SX"),
            "catalytic_10_2_2_I_Z": audit_catalytic_10_2_2_lppm("1/1000", twirl="I_Z"),
            "c2t_klein_50rounds_I_SX": audit_c2t_catalytic_lppm(
                ccz_z_probs=[Fraction(1, 1) - Fraction(59291, 10**21)] + [frac_div(Fraction(59291, 10**21), 7)] * 7,
                seed_err="1/100000000000000000",
                m_rounds=50,
                v_ccz_eff_qc="31956/100",
                twirl="I_SX",
            ),
            "c2t_raw_1e3_50rounds_I_SX": audit_c2t_catalytic_lppm(
                p_ccz_wire="1/1000",
                seed_err="1/1000",
                m_rounds=50,
                v_ccz_eff_qc="31956/100",
                twirl="I_SX",
            ),
            "f4_cs_tier_b": build_f4_cs_factory_receipts(),
        }
        dump_json_strict(receipt, args.out)
        return 0
    return 1
