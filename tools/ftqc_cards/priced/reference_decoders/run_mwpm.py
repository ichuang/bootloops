#!/usr/bin/env python3
"""Auto-compiling source-hashed launcher for pinned mwpm C++ decoder (E07 stateless)."""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def main() -> None:
    here = Path(__file__).resolve().parent
    src = here / "mwpm_decoder.cpp"
    sha = hashlib.sha256(src.read_bytes()).hexdigest()[:16]
    cache_dir = Path(os.environ.get("TMPDIR") or tempfile.gettempdir())
    bin_path = cache_dir / f"uhr_mwpm_{sha}"
    if not bin_path.exists():
        tmp_bin = cache_dir / f"uhr_mwpm_{sha}.{os.getpid()}"
        subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(tmp_bin)], check=True)
        os.replace(tmp_bin, bin_path)
    os.execv(str(bin_path), [str(bin_path)] + sys.argv[1:])


if __name__ == "__main__":
    main()
