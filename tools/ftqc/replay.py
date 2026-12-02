"""Isolated historical replay of an FTQC receipt at its recorded BootLoops commit.

Creates a temporary detached git worktree under a workspace-local `tmp/` directory
(never `/tmp`), replays the spec against that historical commit's `tools/` tree,
reports `EXACT`, `CLAIM-EQUIVALENT`, or `REFUSED`, and removes the worktree.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

from .compat import compare_claims, extract_claim
from .provenance import REPO_ROOT, canonical, parse_strict_json


def _resolve_commit(receipt: dict[str, Any], commit: str | None) -> str:
    if commit:
        return str(commit).strip()
    bl = receipt.get("bootloops")
    if isinstance(bl, dict) and bl.get("git_commit"):
        return str(bl["git_commit"]).strip()
    raise ValueError(
        "NO-COMMIT-PIN: receipt does not carry bootloops.git_commit and no --commit SHA was supplied"
    )


def replay_at_commit(
    spec_path: str | Path,
    receipt_path: str | Path,
    *,
    repo_path: str | Path | None = None,
    commit: str | None = None,
    worktree_base: str | Path | None = None,
    dep_dir: str | Path | None = None,
    timeout: int = 900,
) -> dict[str, Any]:
    """Replay `spec_path` using BootLoops at `commit` in an isolated git worktree."""
    sp = Path(spec_path).resolve()
    rp = Path(receipt_path).resolve()
    repo = Path(repo_path).resolve() if repo_path else REPO_ROOT

    stored = parse_strict_json(rp.read_text(encoding="utf-8"), allow_duplicate_keys=True)
    spec_obj = parse_strict_json(sp.read_text(encoding="utf-8"), allow_duplicate_keys=True)
    target_commit = _resolve_commit(stored, commit)

    # Resolve full SHA in repo
    rev = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "--verify", f"{target_commit}^{{commit}}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if rev.returncode != 0:
        raise ValueError(f"UNKNOWN-COMMIT: commit {target_commit!r} not found in {repo}")
    full_sha = rev.stdout.strip()

    wt_parent = Path(worktree_base).resolve() if worktree_base else (repo / "tmp")
    wt_parent.mkdir(parents=True, exist_ok=True)
    wt_dir = wt_parent / f"replay_{full_sha[:10]}_{os.getpid()}"
    if wt_dir.exists():
        shutil.rmtree(wt_dir, ignore_errors=True)

    out_json = wt_parent / f"replay_out_{full_sha[:10]}_{os.getpid()}.json"
    spec_work = wt_parent / f"replay_spec_{full_sha[:10]}_{os.getpid()}.json"

    try:
        # Substitute path-bound dependencies from dep_dir into a temporary spec copy if provided,
        # without mutating the caller's spec file.
        effective_spec = spec_obj
        if dep_dir is not None:
            from ftqc_compose.surface_magic_factory import _resolve_dependency_file, dependency_dir_scope

            ftb = effective_spec.get("ft_bound", {}) if isinstance(effective_spec, dict) else {}
            rcache = ftb.get("receipt_cache_paths")
            if isinstance(rcache, dict):
                with dependency_dir_scope(str(dep_dir)):
                    new_rc = dict(rcache)
                    for tag in ("phase1", "phase3"):
                        want = rcache.get(f"{tag}_sha256") or ""
                        pval = rcache.get(f"{tag}_path")
                        ival = rcache.get(f"{tag}_id")
                        if pval or ival or want:
                            resolved = _resolve_dependency_file(pval, ival, want)
                            if resolved is not None and resolved.is_file():
                                new_rc[f"{tag}_path"] = str(resolved.resolve())
                    effective_spec = dict(effective_spec)
                    effective_spec["ft_bound"] = dict(ftb, receipt_cache_paths=new_rc)
        spec_work.write_text(json.dumps(effective_spec), encoding="utf-8")

        add_proc = subprocess.run(
            ["git", "-C", str(repo), "worktree", "add", "--detach", str(wt_dir), full_sha],
            capture_output=True,
            text=True,
            check=False,
        )
        if add_proc.returncode != 0:
            raise ValueError(f"WORKTREE-ADD-FAILED: {add_proc.stderr.strip()}")

        driver = (
            "import json, sys; "
            "from ftqc_compose.__main__ import receipt; "
            "spec = json.load(open(sys.argv[1])); "
            "out = receipt(spec); "
            "open(sys.argv[2], 'w').write(json.dumps(out))"
        )
        env = dict(os.environ)
        env["PYTHONPATH"] = str(wt_dir / "tools")
        proc = subprocess.run(
            [sys.executable, "-c", driver, str(spec_work), str(out_json)],
            cwd=str(wt_dir),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        if proc.returncode != 0 or not out_json.is_file():
            err = (proc.stderr or proc.stdout).strip().splitlines()
            return {
                "verified": False,
                "verdict": "REFUSED",
                "commit": full_sha,
                "reason": err[-1] if err else f"exit code {proc.returncode}",
            }

        recomp = parse_strict_json(out_json.read_text(encoding="utf-8"), allow_duplicate_keys=True)
        # Note: if dep_dir rewrote local cache paths inside spec, input_sha256 in recomp
        # reflects the substituted spec while result/claim reflect the exact computation.
        same_input = recomp.get("input_sha256") == stored.get("input_sha256")
        if canonical(recomp) == canonical(stored):
            return {
                "verified": True,
                "verdict": "EXACT",
                "commit": full_sha,
                "input_sha256_match": same_input,
            }
        tier, diffs = compare_claims(extract_claim(stored), extract_claim(recomp))
        return {
            "verified": tier == "CLAIM-EQUIVALENT",
            "verdict": tier,
            "commit": full_sha,
            "input_sha256_match": same_input,
            "claim_diffs": diffs,
        }
    finally:
        subprocess.run(
            ["git", "-C", str(repo), "worktree", "remove", "--force", str(wt_dir)],
            capture_output=True,
            text=True,
            check=False,
        )
        if wt_dir.exists():
            shutil.rmtree(wt_dir, ignore_errors=True)
        if out_json.exists():
            out_json.unlink()
        if spec_work.exists():
            spec_work.unlink()
