"""Deterministic BootLoops provenance, strict JSON parsing, and source hashing.

Zero IEEE-754 floats; Python 3.10+ standard library only.
Never includes wall-clock timestamps, hostnames, usernames, or local paths.
"""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
from functools import lru_cache
from pathlib import Path
from typing import Any

from ._forward import resolve

TOOLS_ROOT = Path(__file__).resolve().parent.parent
REPO_ROOT = TOOLS_ROOT.parent


def canonical(value: Any) -> str:
    """Canonical deterministic JSON string (sorted keys, compact separators, no NaN)."""
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value: Any) -> str:
    """SHA-256 hex digest of canonical JSON representation."""
    return hashlib.sha256(canonical(value).encode("utf-8")).hexdigest()


def parse_strict_json(text: str, *, allow_duplicate_keys: bool = False) -> Any:
    """Parse JSON while strictly rejecting IEEE-754 float literals and non-finite constants."""

    def _reject_float(token: str) -> None:
        raise ValueError(
            f"FLOAT-LITERAL-FORBIDDEN: IEEE-754 float literal {token!r} forbidden in certified JSON"
        )

    def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"DUPLICATE-KEY: duplicate JSON key {k!r}")
            out[k] = v
        return out

    kwargs: dict[str, Any] = {
        "parse_float": _reject_float,
        "parse_constant": _reject_float,
    }
    if not allow_duplicate_keys:
        kwargs["object_pairs_hook"] = _unique_object
    return json.loads(text, **kwargs)


def reject_floats(obj: Any, path: str = "root") -> None:
    """Recursively verify an in-memory object tree contains no IEEE-754 float or complex values."""
    if type(obj).__name__ in ("float", "complex"):
        raise ValueError(f"{path}: IEEE-754 {type(obj).__name__} literal {obj!r} forbidden")
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            reject_floats(v, f"{path}[{i}]")


@lru_cache(maxsize=1)
def read_bootloops_version() -> str:
    """Read the BootLoops SemVer string from `VERSION` or vendored provenance metadata."""
    vpath = REPO_ROOT.joinpath("VERSION")
    if vpath.is_file():
        txt = vpath.read_text(encoding="utf-8").strip()
        if txt:
            return txt
    for cand in (
        REPO_ROOT.joinpath("VENDOR_PROVENANCE.json"),
        TOOLS_ROOT.joinpath("VENDOR_PROVENANCE.json"),
        TOOLS_ROOT.parent.joinpath("VENDOR_PROVENANCE.json"),
    ):
        if cand.is_file():
            try:
                vp = parse_strict_json(cand.read_text(encoding="utf-8"))
                if isinstance(vp, dict):
                    ver = str(vp.get("version") or "").strip()
                    if ver:
                        return ver
            except Exception:
                pass
    return "0.0.0-unknown"


@lru_cache(maxsize=32)
def compute_package_source_sha256(pkg_name: str) -> str:
    """Deterministic SHA-256 over all `.py` files of a package or `package.subpackage`; an old name means the new place."""
    pkg_root = TOOLS_ROOT / (resolve(pkg_name) or pkg_name).replace(".", "/")
    if not pkg_root.is_dir():
        return ""
    h = hashlib.sha256()
    for p in sorted(pkg_root.rglob("*.py")):
        if "__pycache__" in p.parts:
            continue
        rel = p.relative_to(pkg_root).as_posix()
        h.update(rel.encode("utf-8") + b"\0")
        h.update(p.read_bytes() + b"\0")
    return h.hexdigest()


@lru_cache(maxsize=4)
def _git_info_for_root(repo_root_str: str) -> dict[str, Any]:
    root = Path(repo_root_str)
    if not (root / ".git").exists():
        for cand in (root.joinpath("VENDOR_PROVENANCE.json"), TOOLS_ROOT.joinpath("VENDOR_PROVENANCE.json"), TOOLS_ROOT.parent.joinpath("VENDOR_PROVENANCE.json")):
            if cand.is_file():
                try:
                    vp = parse_strict_json(cand.read_text(encoding="utf-8"))
                    if isinstance(vp, dict):
                        return {
                            "git_commit": vp.get("git_commit"),
                            "git_branch": vp.get("git_branch"),
                            "git_dirty": vp.get("git_dirty"),
                        }
                except Exception:
                    pass
        return {"git_commit": None, "git_branch": None, "git_dirty": None}

    def _run_git(args: list[str]) -> tuple[int, str]:
        try:
            proc = subprocess.run(
                ["git", "-C", str(root), *args],
                capture_output=True,
                text=True,
                timeout=5,
                check=False,
            )
            return proc.returncode, proc.stdout.strip()
        except (OSError, subprocess.TimeoutExpired):
            return 1, ""

    rc, commit = _run_git(["rev-parse", "HEAD"])
    if rc != 0 or len(commit) != 40:
        return {"git_commit": None, "git_branch": None, "git_dirty": None}

    rc_b, branch = _run_git(["rev-parse", "--abbrev-ref", "HEAD"])
    branch_val = branch if (rc_b == 0 and branch and branch != "HEAD") else None

    # Check tracked changes and untracked files inside tools/ and VERSION only,
    # so workspace-local tmp/ or output scratch files do not falsely mark code dirty.
    rc_s, status_out = _run_git(["status", "--porcelain", "--", "tools", "VERSION"])
    dirty_val: bool | None = None
    if rc_s == 0:
        dirty_val = bool(status_out.strip())

    return {
        "git_commit": commit,
        "git_branch": branch_val,
        "git_dirty": dirty_val,
    }


def clear_provenance_caches() -> None:
    """Clear in-process provenance caches (useful in tests after modifying files)."""
    read_bootloops_version.cache_clear()
    compute_package_source_sha256.cache_clear()
    _git_info_for_root.cache_clear()


def bootloops_provenance(
    package: str,
    *,
    dependencies: tuple[str, ...] = (),
    external_engines: dict[str, str | None] | None = None,
) -> dict[str, Any]:
    """Build deterministic BootLoops provenance metadata for any FTQC receipt."""
    ginfo = _git_info_for_root(str(REPO_ROOT))
    dep_hashes = {}
    # The base package holds the exact arithmetic every other package rounds with, so it is always hashed.
    for dep in sorted(set(dependencies) | {"ftqc"} - {package}):
        sha = compute_package_source_sha256(dep)
        if sha:
            dep_hashes[dep] = sha

    prov: dict[str, Any] = {
        "version": read_bootloops_version(),
        "git_commit": ginfo["git_commit"],
        "git_branch": ginfo["git_branch"],
        "git_dirty": ginfo["git_dirty"],
        "package": package,
        "package_source_sha256": compute_package_source_sha256(package),
        "dependency_source_sha256": dep_hashes,
        "python_version": platform.python_version(),
    }
    if external_engines:
        prov["external_engines"] = {str(k): external_engines[k] for k in sorted(external_engines)}
    return prov
