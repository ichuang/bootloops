"""One farm task: build one factorial / sensitivity cell candidate and score it with verify.py.

python -m ftqc_lppm.reference.cellrun KEY BENCH TRACK CIRCUIT POOL STACK P_RAW --comp C [--vroot V] [--full SEED]

CIRCUIT/POOL in {ref, champ}; STACK comma-separated pool ids, or "asis" to score the
champion's own witness unchanged (only CIRCUIT=POOL=champ) with dag p_raw set to P_RAW.
P_RAW != 0.001 requires --vroot (campaign-local patched verifier, sensitivity only).
Writes results/KEY.json atomically; skips if it exists; deletes the built witness
unless --keep DIR is given.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from .factorial import _jload, build, champion_dir


def main() -> None:
    ap = argparse.ArgumentParser()
    for k in ("key", "bench", "track", "circuit", "pool", "stack", "p_raw"):
        ap.add_argument(k)
    ap.add_argument("--comp", required=True)
    ap.add_argument("--vroot", default=None)
    ap.add_argument("--full", default=None, help="run the full functional audit with this seed")
    ap.add_argument("--keep", default=None)
    a = ap.parse_args()
    res = Path("results")
    res.mkdir(exist_ok=True)
    out = res / f"{a.key}.json"
    if out.exists() and out.stat().st_size > 0:
        print("skip", a.key)
        return
    comp_root = Path(a.comp).resolve()
    vroot = Path(a.vroot).resolve() if a.vroot else comp_root
    if a.p_raw != "0.001":
        assert a.vroot, "p_raw != 0.001 needs the patched verifier"
    t0 = time.time()
    rec = {"key": a.key, "benchmark": a.bench, "track": a.track, "circuit": a.circuit, "pool": a.pool,
           "stack": a.stack, "p_raw": a.p_raw, "host": socket.gethostname()}
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
        wd = Path(td)
        try:
            if a.stack == "asis":
                assert a.circuit == "champ" and a.pool == "champ"
                src = champion_dir(comp_root, a.bench, a.track)
                shutil.copy(src / "compute.json.gz", wd / "compute.json.gz")
                dag = _jload(src / "dag.json.gz")
                dag["p_raw"] = a.p_raw
                with gzip.open(wd / "dag.json.gz", "wt") as f:
                    json.dump(dag, f, separators=(",", ":"))
            else:
                build(a.bench, a.track, a.circuit, a.pool, a.stack.split(","), wd, comp_root, a.p_raw)
            cmd = [sys.executable, "verify.py", "--benchmark", a.bench, "--track", a.track,
                   "--dag", str(wd / "dag.json.gz"), "--compute", str(wd / "compute.json.gz"),
                   "--json-out", str(wd / "v.json")]
            cmd += ["--seed", a.full] if a.full else ["--skip-functional"]
            r = subprocess.run(cmd, cwd=vroot, capture_output=True, text=True,
                               env=dict(os.environ, LPPM_P_RAW=a.p_raw))
            if (wd / "v.json").exists():
                d = json.loads((wd / "v.json").read_text())
                m = d.get("metrics", {})
                rec.update(passed=d["passed"], errors=d.get("errors", [])[:3],
                           V_total_exact=m.get("V_total_exact"), metrics=m)
            else:
                rec.update(passed=False, errors=[r.stderr[-600:]])
            if a.keep and rec.get("passed"):
                kd = Path(a.keep)
                kd.mkdir(parents=True, exist_ok=True)
                for fn in ("compute.json.gz", "dag.json.gz"):
                    shutil.copy(wd / fn, kd / fn)
        except Exception as e:
            rec.update(passed=False, errors=[f"build: {e!r}"[:600]])
    rec["wall_s"] = f"{time.time() - t0:.1f}"
    tmp = res / f"{a.key}.tmp"
    tmp.write_text(json.dumps(rec))
    tmp.rename(out)
    print(a.key, rec.get("passed"), rec.get("V_total_exact"))


if __name__ == "__main__":
    main()
