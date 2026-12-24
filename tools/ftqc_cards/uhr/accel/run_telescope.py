#!/usr/bin/env python3
"""Auto-compiling source-hashed launcher for the stateless C++17 telescope decoder (E07)."""
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def _cxx_candidates():
    out = []
    seen = set()
    for name in ("g++", "/usr/bin/g++", "clang++", "/usr/bin/clang++"):
        cand = name if os.path.isabs(name) else shutil.which(name)
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            real = os.path.realpath(cand)
            if real not in seen:
                seen.add(real)
                out.append(cand)
    return out


def _compile(src, bin_path, cache_dir, sha):
    cands = _cxx_candidates()
    if not cands:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found")
    errors = []
    for cxx in cands:
        tmp_bin = cache_dir / ("uhr_tele_{}.{}".format(sha, os.getpid()))
        try:
            proc = subprocess.run(
                [cxx, "-O3", "-std=c++17", str(src), "-o", str(tmp_bin)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            if proc.returncode == 0 and tmp_bin.exists():
                os.replace(str(tmp_bin), str(bin_path))
                return
            errors.append("{} rc={}: {}".format(cxx, proc.returncode, (proc.stderr or "").strip()[:300]))
        except OSError as exc:
            errors.append("{}: {}".format(cxx, exc))
        finally:
            if tmp_bin.exists():
                try:
                    tmp_bin.unlink()
                except OSError:
                    pass
    raise RuntimeError("All C++17 compilers failed: " + " | ".join(errors))


def main():
    here = Path(__file__).resolve().parent
    src = here / "telescope_decoder.cpp"
    if not src.exists():
        alt = here / "uhr_competition_telescope.cpp"
        if alt.exists():
            src = alt
        else:
            raise FileNotFoundError("Cannot locate telescope_decoder.cpp next to run_telescope.py")

    sha = hashlib.sha256(src.read_bytes()).hexdigest()[:16]
    cache_dir = Path(os.environ.get("TMPDIR") or tempfile.gettempdir())
    bin_path = cache_dir / ("uhr_tele_" + sha)

    if not (bin_path.exists() and os.access(str(bin_path), os.X_OK)):
        _compile(src, bin_path, cache_dir, sha)

    os.execv(str(bin_path), [str(bin_path)] + sys.argv[1:])


if __name__ == "__main__":
    main()
