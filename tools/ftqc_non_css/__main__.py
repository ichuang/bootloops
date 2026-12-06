"""CLI entrypoint for `python3 -m ftqc_non_css`."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .certify import certify_code_percolation
from .roster import get_code, list_codes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="ftqc_non_css", description="Symplectic non-CSS & percolation FTQC certifier")
    sub = parser.add_subparsers(dest="cmd", required=True)

    sub.add_parser("list-codes", help="List built-in CSS & non-CSS roster codes")

    sp = sub.add_parser("certify", help="Certify a roster code analytically via percolation KP")
    sp.add_argument("--code", required=True)
    sp.add_argument("--d-lb", type=int, required=True)
    sp.add_argument("--t-core", type=int, required=True)
    sp.add_argument("--p", required=True, help="Exact rational error rate numerator/denominator string")
    sp.add_argument("--noise", default="local-stochastic")
    sp.add_argument("--form", default="gint_quotient")
    sp.add_argument("--r-trap", type=int, default=1)
    sp.add_argument("--r-ball", type=int, default=1)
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
            r_trap=args.r_trap,
            r_ball=args.r_ball,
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
