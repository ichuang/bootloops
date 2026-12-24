"""Module entrypoint for `python3 -m ftqc_lppm.factories`."""
from __future__ import annotations

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
