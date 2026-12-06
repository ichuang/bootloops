"""CLI entrypoint for `python3 -m ftqc_non_css`."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .certify import certify_code_percolation
from .distance_lrat import (
    pack_distance_receipt,
    prove_distance_lrat,
    prove_orbit_distance_bnb,
    prove_orbit_distance_lrat,
    serialize_receipt_bytes,
    verify_distance_receipt_payload,
)
from .roster import get_code, get_cyclic_symmetry, list_codes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="ftqc_non_css", description="Symplectic non-CSS & percolation FTQC certifier")
    sub = parser.add_subparsers(dest="cmd", required=True)

    sub.add_parser("list-codes", help="List built-in CSS & non-CSS roster codes")

    sp = sub.add_parser("certify", help="Certify a roster code analytically via percolation KP")
    sp.add_argument("--code", required=True, help="roster name (see list-codes)")
    sp.add_argument("--d-lb", type=int, required=True, help="proved distance lower bound")
    sp.add_argument("--t-core", type=int, required=True, help="Stage-I contraction order, at most (d_lb-1)//2")
    sp.add_argument("--p", required=True, help="Exact rational error rate numerator/denominator string")
    sp.add_argument("--noise", default="local-stochastic", choices=["local-stochastic", "iid-dep"])
    sp.add_argument(
        "--form",
        default="gint_quotient",
        choices=["gint_quotient", "bipartite_r_int", "bipartite_r1"],
        help="KP witness form (gint_quotient is the tightest)",
    )
    sp.add_argument("--r-trap", type=int, default=None, help="trapping radius (default max(1, t_core), as ftqc verify replays)")
    sp.add_argument("--r-ball", type=int, default=None, help="ball radius (default max(1, (t_core+1)//2), as ftqc verify replays)")
    sp.add_argument(
        "--distance-receipt",
        action="append",
        default=[],
        metavar="PATH",
        help="self-contained ftqc_non_css-distance-1 receipt (repeatable for CSS X/Z)",
    )
    sp.add_argument(
        "--trust-d-lb",
        action="store_true",
        help="emit a conditional ftqc_non_css-percolation-1 receipt without a distance proof",
    )
    sp.add_argument("--out", default="")

    pd = sub.add_parser("prove-distance", help="Produce a self-contained ftqc_non_css-distance-1 receipt")
    pd.add_argument("--code", required=True, help="roster name (see list-codes)")
    pd.add_argument("--d-lb", type=int, required=True, help="target distance lower bound")
    pd.add_argument(
        "--method",
        default="bnb",
        choices=["bnb", "orbit-lrat", "lrat"],
        help="distance proof backend (bnb uses C++17 search; lrat/orbit-lrat use CaDiCaL)",
    )
    pd.add_argument("--css-sector", default=None, choices=["X", "Z"], help="optional CSS sector (X or Z)")
    pd.add_argument("--threads", type=int, default=2, help="thread count for SBNB1 C++ search")
    pd.add_argument("--out", default="")

    sub.add_parser("selftest", help="Run zero-float planted-truth battery")

    args = parser.parse_args(argv)
    try:
        if args.cmd == "list-codes":
            for nm in list_codes():
                c, _ = get_code(nm)
                print(f"{nm:24s} n={c.n:4d} k={c.k:4d} css={c.is_css}")
            return 0

        if args.cmd == "certify":
            rec = certify_code_percolation(
                args.code,
                d_lb=args.d_lb,
                t_core=args.t_core,
                prior_p=args.p,
                noise_model=args.noise,
                form=args.form,
                r_trap=args.r_trap if args.r_trap is not None else max(1, args.t_core),
                r_ball=args.r_ball if args.r_ball is not None else max(1, (args.t_core + 1) // 2),
                distance_receipts=args.distance_receipt,
                trust_d_lb=bool(args.trust_d_lb),
            )
            if args.trust_d_lb and not args.distance_receipt:
                print(
                    f"note: --d-lb {args.d_lb} is taken on trust; this receipt is conditional and sound only "
                    "with a distance proof (ftqc_non_css-distance-1, or a registry distance entry)",
                    file=sys.stderr,
                )
            raw = serialize_receipt_bytes(rec)
            if args.out:
                Path(args.out).write_bytes(raw)
            else:
                sys.stdout.write(raw.decode("utf-8"))
            return 0

        if args.cmd == "prove-distance":
            code, aux = get_code(args.code)
            if args.method == "lrat":
                rec, _, proof_bytes = prove_distance_lrat(code, args.d_lb, css_sector=args.css_sector)
                packed = pack_distance_receipt(rec, proof_bytes)
            else:
                try:
                    gens, roots = get_cyclic_symmetry(code, aux)
                except ValueError as sym_exc:
                    if "NO-REGISTERED-SYMMETRY" in str(sym_exc):
                        gens, roots = [], list(range(code.n))
                    else:
                        raise
                if args.method == "orbit-lrat":
                    rec, shard_arts = prove_orbit_distance_lrat(
                        code, args.d_lb, gens, roots, css_sector=args.css_sector
                    )
                    packed = pack_distance_receipt(rec, shard_arts)
                else:
                    rec, shard_proofs = prove_orbit_distance_bnb(
                        code,
                        args.d_lb,
                        gens,
                        roots,
                        css_sector=args.css_sector,
                        num_threads=args.threads,
                    )
                    packed = pack_distance_receipt(rec, shard_proofs)
            verify_distance_receipt_payload(code, packed)
            raw = serialize_receipt_bytes(packed)
            if args.out:
                Path(args.out).write_bytes(raw)
            else:
                sys.stdout.write(raw.decode("utf-8"))
            return 0

        if args.cmd == "selftest":
            from .selftest import main as run_selftest
            return run_selftest()
    except (ValueError, KeyError, FileNotFoundError) as exc:
        print(f"ftqc_non_css: {exc}", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
