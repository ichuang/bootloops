"""Moved to tools/ftqc_extractors/inblock/selftest.py; running this file still works."""

import runpy
import sys
from pathlib import Path

if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "ftqc_extractors/inblock" / "selftest.py"
    sys.argv[0] = str(path)
    sys.path[0] = str(path.parent)
    runpy.run_path(str(path), run_name="__main__")
