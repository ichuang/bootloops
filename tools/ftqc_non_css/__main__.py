"""CLI entrypoint for `python3 -m ftqc_non_css`."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .certify import certify_code_percolation
from .roster import get_code, list_codes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="ftqc_non_css", description="Symplectic non-CSS & percolation FTQC certifier")
    sub = parser.add_subparsers(dest="cmd", required=True)

    sub.add_parser("list-codes", help="List built-in CSS & non-CSS roster codes")

    sp = sub.add_parser("certify", help="Certify a roster code analytically via percolation KP")
    sp.add_argument("--code", required=True, help="roster name (see list-codes)")
    sp.add_argument("--d-lb", type=int, required=True, help="proved distance lower bound (taken on trust here)")
    sp.add_argument("--t-core", type=int, required=True, help="Stage-I contraction order, at most (d_lb-1)//2")
    sp.add_argument("--p", required=True, help="Exact rational error rate numerator/denominator string")
    sp.add_argument("--noise", default="local-stochastic", choices=["local-stochastic", "iid-dep"])
    sp.add_argument("--form", default="gint_quotient", choices=["gint_quotient", "bipartite_r_int", "bipartite_r1"],
                    help="KP witness form (gint_quotient is the tightest)")
    sp.add_argument("--r-trap", type=int, default=None, help="trapping radius (default max(1, t_core), as ftqc verify replays)")
    sp.add_argument("--r-ball", type=int, default=None, help="ball radius (default max(1, (t_core+1)//2), as ftqc verify replays)")
    sp.add_argument("--out", default="")

    st = sub.add_parser("selftest", help="Run zero-float planted-truth battery")

    args = parser.parse_args(argv)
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
        )
        print(
            f"note: --d-lb {args.d_lb} is taken on trust; this receipt is sound only with a "
            "distance proof for it (ftqc_non_css-distance-1, or a registry distance entry)",
            file=sys.stderr,
        )
        txt = json.dumps(rec, indent=2, sort_keys=True) + "\n"
        if args.out:
            Path(args.out).write_text(txt, encoding="utf-8")
        else:
            print(txt)
        return 0
    if args.cmd == "selftest":
        from .selftest import main as run_selftest
        return run_selftest()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
