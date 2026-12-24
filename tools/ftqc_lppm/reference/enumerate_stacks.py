"""Exhaustive factory-stack enumeration, scored by the competition's own verify.py.

python -m ftqc_lppm.reference.enumerate_stacks BENCH OUTDIR --comp COMP_ROOT [--menu track1]

Frozen rule (CONTROLS_AND_GATES.md): every stack of <= 3 levels drawn from the
menu whose top level emits TOF; lower levels emit T. Each candidate is built and
statically verified (--skip-functional); the minimum V_total among passing
candidates wins; ties -> fewer levels, then lexicographic ids. The winner is
written to OUTDIR/best and the full table to OUTDIR/stacks.json.
"""
from __future__ import annotations

import argparse
import itertools
import json
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

from .build import build_compute, write_witness

MENUS = {
    "track1": {
        "top": ["T1_8T_1CCZ_d2"],
        "t": ["T1_15T_1T_d3", "T1_14T_2T_d2", "T1_20T_4T_d2", "T1_26T_6T_d2",
              "T1_32T_8T_d2", "T1_38T_10T_d2"],
    },
}


def candidates(menu: dict):
    for top in menu["top"]:
        yield [top]
        for a in menu["t"]:
            yield [a, top]
        for a, b in itertools.product(menu["t"], repeat=2):
            yield [a, b, top]


def score(bench: str, comp_root: Path, wdir: Path, track: str, verifier_root: Path = None, p_raw: str = "0.001"):
    import os
    env = dict(os.environ, LPPM_P_RAW=p_raw)
    out = wdir / "verify.json"
    r = subprocess.run([sys.executable, "verify.py", "--benchmark", bench, "--track", track,
                        "--dag", str(wdir / "dag.json.gz"), "--compute", str(wdir / "compute.json.gz"),
                        "--skip-functional", "--json-out", str(out)],
                       cwd=verifier_root or comp_root, capture_output=True, text=True, env=env)
    if not out.exists():
        return {"passed": False, "errors": [r.stderr[-400:]]}
    d = json.loads(out.read_text())
    m = d.get("metrics", {})
    return {"passed": d["passed"], "errors": d.get("errors", [])[:3],
            "V_total_exact": m.get("V_total_exact"), "eps_routed": m.get("eps_routed_exact")}


def select_order(rows):
    """Frozen stack rule: passing rows only, min exact V_total, then fewer levels, then ids."""
    ok = [r for r in rows if r["passed"]]
    ok.sort(key=lambda r: (Fraction(r["V_total_exact"]), len(r["stack"]), r["stack"]))
    return ok


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("bench")
    ap.add_argument("outdir")
    ap.add_argument("--comp", required=True)
    ap.add_argument("--menu", default="track1")
    ap.add_argument("--track", default="track1")
    ap.add_argument("--p-raw", default="0.001")
    ap.add_argument("--verifier-root", default=None, help="patched verifier copy (sensitivity only)")
    a = ap.parse_args()
    vroot = Path(a.verifier_root).resolve() if a.verifier_root else None
    comp_root = Path(a.comp).resolve()
    outdir = Path(a.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for stack in candidates(MENUS[a.menu]):
        prog = build_compute(a.bench, comp_root)  # fresh: build_dag patches magic events in place
        with tempfile.TemporaryDirectory(dir=outdir) as td:
            wd = Path(td)
            try:
                info = write_witness(prog, a.bench, stack, comp_root, wd, a.track, a.p_raw)
                s = score(a.bench, comp_root, wd, a.track, vroot, a.p_raw)
            except Exception as e:  # illegal DAG shape for this stack
                info, s = {}, {"passed": False, "errors": [f"build: {e!r}"[:400]]}
        rows.append({"stack": stack, **s, "n_and": info.get("n_and")})
        print(json.dumps(rows[-1]), flush=True)
    ok = select_order(rows)
    (outdir / "stacks.json").write_text(json.dumps({"benchmark": a.bench, "menu": a.menu, "p_raw": a.p_raw, "rows": rows,
                                                    "best": ok[0]["stack"] if ok else None}, indent=1))
    if ok:
        prog = build_compute(a.bench, comp_root)
        write_witness(prog, a.bench, ok[0]["stack"], comp_root, outdir / "best", a.track, a.p_raw)
        print("BEST", ok[0]["stack"], ok[0]["V_total_exact"])
    else:
        print("NO PASSING STACK")
        sys.exit(1)


if __name__ == "__main__":
    main()
