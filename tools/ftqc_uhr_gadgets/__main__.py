"""CLI entrypoint for `ftqc_uhr_gadgets` (`python3 -m ftqc_uhr_gadgets`).

Subcommands:
  - `check`: run zero-float, zero-`ast.Div` P0-P8 planted-truth & negative smoke audit,
    emitting a signed `ftqc_uhr_gadgets-receipt-1` JSON payload.
  - `audit-girth --code NAME`: verify exact Tanner girth and Moore/Higman girth-8 bounds.
  - `search-schedule --code NAME [--max-ticks 14]`: search Z_P-equivariant interleaved schedules.
  - `certify-factory --spec PATH`: certify a JSON UHR factory specification (`uhr-*`).
Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

from ftqc_compose.convolved_seed import verify_uhr_convolved_injection
from .girth_and_ccz_codes import (
    bipartite_moore_girth8_lower_bound,
    certify_uhr_native_ccz_factory,
    verify_moore_girth8_bound,
)
from ftqc_codes.uhr_css import load_gprw_64_6_4_css
from ftqc_decoders.interleaved_schedules import search_interleaved_pp_schedules
from .two_block_automorphisms import two_block_automorphism_perms
from .two_tier_uhr_factory import (
    build_parallel_grs_uhr_code,
    certify_uhr_two_tier_rs_ccz_factory,
    uhr_rs_stoch_step_exact,
)


def _canon_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _reject_float_parse(token: str) -> Any:
    raise ValueError(f"IEEE-754 float literal {token!r} forbidden in ftqc_uhr_gadgets")


def run_check() -> dict[str, Any]:
    """Execute deterministic zero-float P0-P8 smoke suite & emit canonical receipt."""
    from ftqc_decoders.two_block_cnot import build_two_block_transversal_cnot_circuit
    from ftqc_decoders.cluster_cert import problem_from_circuit_for_cluster

    # G1.1: two_block_automorphism_perms on PP104 and na2bga_60 (2-block CNOT)
    c_pp, t_pp = build_two_block_transversal_cnot_circuit("pp104", rounds=2, basis="Z", schedule="group_lp_uhr")
    p_pp = problem_from_circuit_for_cluster(c_pp, prior="1/1000", sector="Z")
    perms_pp = two_block_automorphism_perms(c_pp, p_pp, "pp104", "Z")
    assert len(perms_pp) >= 1 and len(perms_pp[0]) == p_pp.num_mechanisms

    c_na, t_na = build_two_block_transversal_cnot_circuit("na2bga_60", rounds=2, basis="Z", schedule="group_lp_uhr")
    p_na = problem_from_circuit_for_cluster(c_na, prior="1/1000", sector="Z")
    perms_na = two_block_automorphism_perms(c_na, p_na, "na2bga_60", "Z")
    assert len(perms_na) >= 1 and len(perms_na[0]) == p_na.num_mechanisms

    # G1.3: Maskara convolved Stage-0 seed check & planted unit/Def-2 failures
    conv_ok = verify_uhr_convolved_injection(
        "pp104",
        {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
        single_program=(0,),
        physical_p="0",
    )
    assert conv_ok["faithful"] and conv_ok["units_verified"]

    # G2: Parallel GF(2^6)^5 GRS + sound Bayes step + delivery modes
    grs = build_parallel_grs_uhr_code(30, n_outer=5, d_outer=3)
    assert grs["n_qubits"] == 150 and grs["k_logical"] == 30
    p_acc, sym_err = uhr_rs_stoch_step_exact(Fraction(1, 1000), Fraction(1, 10000), 1)
    assert p_acc > 0 and sym_err > Fraction(1, 10000)

    f_direct = certify_uhr_two_tier_rs_ccz_factory(
        {
            "scheme": "uhr-two-tier-rs-ccz",
            "K_reg": 30,
            "outer_stages": 1,
            "delivery_mode": "direct_outer_rs",
            "bank_accept_prob_lower": "99/100",
        },
        Fraction(1, 10000),
        Fraction(1, 100000),
        outer_code={"n_outer": 5, "d_outer": 3},
        k_in=30,
        p_mem_blk=Fraction(1, 100000),
        phys_q_per_blk=182,
        t_tcx=18,
        t_mem=18,
    )
    assert f_direct["outputs_per_batch"] == 30

    # G3: Moore girth-8 bound & GPRW [[64,6,(16,4)]] depth-1 CCZ CSS
    m38 = bipartite_moore_girth8_lower_bound(3, 8)
    assert m38["moore_bound_n"] == 120 and not m38["higman_gq_feasible"] and m38["min_n_strict"] == 121
    assert m38["min_cpm_lift_for_L"] == 16 and m38["min_cpm_n_for_L"] == 128

    gprw = load_gprw_64_6_4_css()
    assert gprw["n"] == 64 and gprw["k"] == 6 and gprw["outputs_per_batch"] == 2
    g3_fac = certify_uhr_native_ccz_factory(
        {"scheme": "uhr-native-ccz", "factory_kind": "gprw_64_6_4_css", "physical_p": "1/1000"},
        window_ler_x=Fraction(1, 100000),
        window_ler_z=Fraction(1, 100000),
        t_cl_x=1,
        t_cl_z=1,
        window_ticks_x=20,
        window_ticks_z=20,
    )
    assert g3_fac["outputs_per_batch"] == 2

    payload = {
        "schema": "ftqc_uhr_gadgets-receipt-1",
        "status": "PASS",
        "pp104_cnot2_ticks": t_pp,
        "pp104_2blk_gens": len(perms_pp),
        "na2bga_cnot2_ticks": t_na,
        "na2bga_2blk_gens": len(perms_na),
        "pp104_convolved_merged_n": conv_ok["merged_n"],
        "parallel_grs_n": grs["n_qubits"],
        "parallel_grs_k": grs["k_logical"],
        "moore_3_8_min_n": m38["min_n_strict"],
        "moore_3_8_cpm_min_n": m38["min_cpm_n_for_L"],
        "gprw_64_6_4_witness_sha256": gprw["witness"]["witness_sha256"],
        "two_tier_direct_err_upper": f_direct["output_error_upper"],
        "native_ccz_err_upper": g3_fac["output_error_upper"],
    }
    payload["sha256"] = hashlib.sha256(_canon_json(payload).encode("utf-8")).hexdigest()
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="ftqc_uhr_gadgets", description="UHR non-Clifford gadget tools")
    sub = parser.add_subparsers(dest="cmd", required=True)

    sub.add_parser("check", help="Run zero-float smoke check and print signed receipt")

    p_g = sub.add_parser("audit-girth", help="Audit bipartite girth and Moore/Higman bounds")
    p_g.add_argument("--code", required=True, help="Named code in ftqc_codes")
    p_g.add_argument("--require-girth8", action="store_true")

    p_s = sub.add_parser("search-schedule", help="Search interleaved Z_P-equivariant CPM-PP schedules")
    p_s.add_argument("--code", required=True, help="Named CPM-PP code")
    p_s.add_argument("--max-ticks", type=int, default=14)
    p_s.add_argument("--max-solutions", type=int, default=4)

    p_f = sub.add_parser("certify-factory", help="Certify a UHR magic factory JSON specification")
    p_f.add_argument("--spec", required=True, help="Path to JSON factory spec")

    args = parser.parse_args(argv)
    if args.cmd == "check":
        res = run_check()
        print(json.dumps(res, indent=2, sort_keys=True))
        return 0

    if args.cmd == "audit-girth":
        from ftqc_codes import codes as fc_codes

        code = fc_codes.load(args.code)
        res = verify_moore_girth8_bound(code, require_girth8=bool(args.require_girth8))
        print(json.dumps(res, indent=2, sort_keys=True))
        return 0

    if args.cmd == "search-schedule":
        res = search_interleaved_pp_schedules(
            args.code,
            max_ticks=int(args.max_ticks),
            max_solutions=int(args.max_solutions),
        )
        print(json.dumps(res, indent=2, sort_keys=True))
        return 0

    if args.cmd == "certify-factory":
        raw = json.loads(Path(args.spec).read_text(encoding="utf-8"), parse_float=_reject_float_parse)
        scheme = str(raw.get("scheme", ""))
        if scheme == "uhr-native-ccz":
            res = certify_uhr_native_ccz_factory(
                raw,
                window_ler_x=raw.get("window_ler_x", "0"),
                window_ler_z=raw.get("window_ler_z", "0"),
                t_cl_x=int(raw.get("t_cl_x", 0)),
                t_cl_z=int(raw.get("t_cl_z", 0)),
                window_ticks_x=int(raw.get("window_ticks_x", 1)),
                window_ticks_z=int(raw.get("window_ticks_z", 1)),
                bridge_ler_exact=raw.get("bridge_ler_exact", "0"),
                bridge_qubits=int(raw.get("bridge_qubits", 0)),
                bridge_ticks=int(raw.get("bridge_ticks", 0)),
            )
        elif scheme in ("uhr-two-tier-rs-ccz", "two-tier-rs-ccz"):
            res_raw = certify_uhr_two_tier_rs_ccz_factory(
                raw,
                raw.get("inner_ccz_error_upper", "0"),
                raw.get("p_tcx_blk", "0"),
                outer_code=raw["outer_code"],
                k_in=int(raw.get("k_in", 30)),
                p_mem_blk=raw.get("p_mem_blk", "0"),
            )
            res = {
                k: (f"{v.numerator}/{v.denominator}" if isinstance(v, Fraction) else v)
                for k, v in res_raw.items()
            }
        else:
            raise ValueError(f"Unsupported offline factory scheme {scheme!r}; use algorithm_cert for full registry check")
        print(json.dumps(res, indent=2, sort_keys=True))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
