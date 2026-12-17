"""Portable source-hashed C++ decoder wrapper generator for Price Cards."""
from __future__ import annotations

from pathlib import Path
from typing import Dict


LAUNCHER_TEMPLATE = '''#!/usr/bin/env python3
"""Auto-compiling source-hashed launcher for {kind} C++ decoder (E07 stateless)."""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def main() -> None:
    here = Path(__file__).resolve().parent
    src = here / {cpp_name!r}
    sha = hashlib.sha256(src.read_bytes()).hexdigest()[:16]
    cache_dir = Path(os.environ.get("TMPDIR") or tempfile.gettempdir())
    bin_path = cache_dir / f"uhr_{kind}_{{sha}}"
    if not bin_path.exists():
        tmp_bin = cache_dir / f"uhr_{kind}_{{sha}}.{{os.getpid()}}"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(src), "-o", str(tmp_bin)],
            check=True,
        )
        os.replace(tmp_bin, bin_path)
    os.execv(str(bin_path), [str(bin_path)] + sys.argv[1:])


if __name__ == "__main__":
    main()
'''


def write_cpp_decoder_bundle(card_dir: Path, cpp_source: Path, *, kind: str) -> Dict[str, object]:
    """Copy C++ decoder source and portable Python self-compiler into card_dir/decoders/."""
    dec_dir = card_dir / "decoders"
    dec_dir.mkdir(parents=True, exist_ok=True)
    cpp_name = f"{kind}_decoder.cpp"
    run_name = f"run_{kind}.py"
    (dec_dir / cpp_name).write_text(cpp_source.read_text(encoding="utf-8"), encoding="utf-8")
    run_path = dec_dir / run_name
    run_path.write_text(LAUNCHER_TEMPLATE.format(kind=kind, cpp_name=cpp_name), encoding="utf-8")
    run_path.chmod(0o755)
    return {
        "deterministic": True,
        "command": ["python3", f"decoders/{run_name}"],
        "source_files": [f"decoders/{run_name}", f"decoders/{cpp_name}"],
    }
