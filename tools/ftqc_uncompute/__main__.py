"""CLI entry point (`python3 -m tools.ftqc_uncompute`)."""

from __future__ import annotations

import sys


def main(argv: list[str] | None = None) -> int:
    try:
        from .cli import main as cli_main
    except ImportError as exc:
        # A broken install must not look like success.
        print(f"ftqc_uncompute: cannot import the command line ({exc})", file=sys.stderr)
        return 2
    return cli_main(argv)


if __name__ == "__main__":
    raise SystemExit(main())
