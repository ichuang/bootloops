"""Build a reference witness: python -m ftqc_lppm.reference.build BENCH STACK OUTDIR --comp COMP_ROOT

STACK is a comma-separated list of commons factory schedule ids, bottom to top,
e.g. T1_15T_1T_d3,T1_15T_1T_d3,T1_8T_1CCZ_d2.
"""
from __future__ import annotations

import argparse
import gzip
import importlib
import json
from pathlib import Path

from .dag import build_dag, load_factory

MODULES = {
    "01_qrom_4096x32": "b01_qrom",
    "02_lcu_select_256x64": "b02_select",
    "03_chemistry_walk_1024": "b03_walk",
    "04_chemistry_thc_512": "b04_thc",
    "05_chemistry_normsq3d_16": "b05_normsq",
    "06_antisym_sort_8x8": "b06_sort",
    "07_pqc_mq_48x96": "b07_mq",
    "08_keccak_round_1600": "b08_keccak",
    "09_aes128_subbytes": "b09_aes",
    "10_pqc_kyber_dot8": "b10_kyber",
    "11_ecc_p256_cmodadd": "b11_cmodadd",
    "12_shor_win_modmul_256": "b12_winmodmul",
    "13_gf2_inversion_24": "b13_gfinv",
    "14_int_mul_32": "b14_mul",
    "15_gf2_matmul_12": "b15_matmul",
}


def build_compute(bench: str, comp_root: Path):
    mod = importlib.import_module(f"ftqc_lppm.reference.benchmarks.{MODULES[bench]}")
    prog = mod.build(comp_root)
    return prog


def write_witness(prog, bench: str, stack_ids, comp_root: Path, outdir: Path, track: str = "track1",
                  p_raw: str = "0.001") -> dict:
    stack = [load_factory(str(comp_root / "factories" / "schedules" / "track1" / f"{s}.json.gz")) for s in stack_ids]
    dag = build_dag(prog.magic_events, stack, track=track)
    dag["p_raw"] = p_raw
    comp = prog.finish(bench, f"reference:{bench}")
    outdir.mkdir(parents=True, exist_ok=True)
    with gzip.open(outdir / "compute.json.gz", "wt") as f:
        json.dump(comp, f, separators=(",", ":"))
    with gzip.open(outdir / "dag.json.gz", "wt") as f:
        json.dump(dag, f, separators=(",", ":"))
    info = {"benchmark": bench, "track": track, "stack": list(stack_ids), "n_and": prog.n_and,
            "n_magic": len(prog.magic_events), "T_comp": comp["T_comp"], "p_raw": p_raw}
    (outdir / "build_info.json").write_text(json.dumps(info, indent=1))
    return info


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("bench")
    ap.add_argument("stack")
    ap.add_argument("outdir")
    ap.add_argument("--comp", required=True)
    ap.add_argument("--track", default="track1")
    a = ap.parse_args()
    comp_root = Path(a.comp)
    prog = build_compute(a.bench, comp_root)
    info = write_witness(prog, a.bench, a.stack.split(","), comp_root, Path(a.outdir), a.track)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
