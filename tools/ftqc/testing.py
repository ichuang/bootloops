"""Named skips for tests that need something outside this repository.

A cold clone has no CaDiCaL, no compiled helpers and no certificates checkout. Tests that need one
say so by name and skip, so that a failure always means a defect.
"""

from __future__ import annotations

import os
import shutil
import unittest
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[1]


def find_cadical() -> str | None:
    """The CaDiCaL binary: either environment variable, then PATH, then ~/.local/bin."""
    for var in ("FTQC_CODES_CADICAL", "BOOTLOOPS_CADICAL_BIN"):
        p = os.environ.get(var)
        if p and os.access(p, os.X_OK):
            return p
    home = Path.home() / ".local" / "bin" / "cadical"
    return shutil.which("cadical") or (str(home) if os.access(home, os.X_OK) else None)


def certificates_root() -> Path | None:
    """The FTQC_Certificates checkout beside this repository, where the tests look for it."""
    p = TOOLS.parents[1] / "FTQC_Certificates"
    return p if (p / "registry" / "registry_manifest.json").is_file() else None


needs_certificates = unittest.skipUnless(certificates_root(), "needs a FTQC_Certificates checkout beside this repository")
needs_cadical = unittest.skipUnless(find_cadical(), "needs CaDiCaL (set FTQC_CODES_CADICAL and BOOTLOOPS_CADICAL_BIN)")
needs_compiler = unittest.skipUnless(
    shutil.which("make") and (os.environ.get("CXX") or shutil.which("g++")), "needs make and a C++ compiler"
)


def needs_built(rel: str):
    """Skip unless the compiled helper `rel` (a path under tools/) exists."""
    return unittest.skipUnless(os.access(TOOLS / rel, os.X_OK), f"needs the compiled helper tools/{rel}")
