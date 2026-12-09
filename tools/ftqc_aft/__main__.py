"""CLI entrypoint wrapper for `python3 -m ftqc_aft`."""

from __future__ import annotations

from .cli import main


if __name__ == "__main__":
    raise SystemExit(main())
