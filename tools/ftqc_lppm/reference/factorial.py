"""Factorial cross cells (PLAN Workstream F, deliverable D4).

Four cells per slot: {reference, champion} circuit x {reference, champion} factories.
The circuit factor is a compute schedule; the factory factor is a *protocol pool*:

  * reference pool = the frozen menu (commons track1 schedules, PLAN §4.1);
  * champion pool  = the distinct single-input-port factory definitions found in the
    champion's own dag.json.gz (multi-port "mix" re-sourcings are dropped: they are
    the same codes fed from two sources).

A cross cell feeds the circuit's MAGIC_IN demand from the pool with the same fixed
batching policy as the references (ftqc_lppm.reference.dag), enumerating every chain of
<= 3 levels whose top emits the consumed state type and whose bottom is fed by RAW_T,
and keeps the minimum V_total scored by verify.py.  The (champion, champion) cell is
the champion's own witness, scored unchanged (control P7).

Usage (one task = one cell candidate, so the farm can shard it):
  python -m ftqc_lppm.reference.factorial list   BENCH TRACK CIRCUIT POOL --comp C
  python -m ftqc_lppm.reference.factorial build  BENCH TRACK CIRCUIT POOL STACK OUTDIR --comp C
CIRCUIT in {ref, champ}; POOL in {ref, champ}; STACK = comma-separated factory ids.
"""
from __future__ import annotations

import argparse
import copy
import gzip
import json
from pathlib import Path
from typing import Dict, List, Sequence

from .dag import input_tau, load_factory, load_json_exact

REF_MENU = {
    "track1": ["T1_8T_1CCZ_d2", "T1_15T_1T_d3", "T1_14T_2T_d2", "T1_20T_4T_d2", "T1_26T_6T_d2",
               "T1_32T_8T_d2", "T1_38T_10T_d2"],
}


def _jload(p: Path):
    return load_json_exact(p)


def champion_dir(comp_root: Path, bench: str, track: str) -> Path:
    return comp_root / "champions" / bench / track


def out_type(fac: dict) -> str:
    ts = {s["state_type"] for s in fac["outputs"]["states"]}
    assert len(ts) == 1, ts
    return ts.pop()


def in_type(fac: dict) -> str:
    return fac["inputs"][0].get("state_type", "T")


def is_raw(fac: dict) -> bool:
    return all(i["source"] == "RAW_T" for i in fac["inputs"])


def pool(kind: str, bench: str, track: str, comp_root: Path) -> Dict[str, dict]:
    if kind == "ref":
        d = {}
        for s in REF_MENU["track1"]:
            f = load_factory(str(comp_root / "factories" / "schedules" / "track1" / f"{s}.json.gz"))
            d[s] = f
        # Clifford-equivalent CCZ-output form of the GF19 8T protocol (final local H
        # dropped; verify_factory passes), used only when a circuit consumes CCZ.
        for fp in sorted((Path(__file__).parent / "data" / "menu").glob("*.json.gz")):
            f = load_factory(str(fp))
            d[f["id"]] = f
        return d
    dag = _jload(champion_dir(comp_root, bench, track) / "dag.json.gz")
    by_id = {f["id"]: f for f in dag["factories"]}
    d = {}
    for f in dag["factories"]:
        if len(f["inputs"]) != 1:
            continue  # multi-source re-sourcing of a code already present
        g = copy.deepcopy(f)
        src = g["inputs"][0]["source"]
        if src != "RAW_T":
            g["inputs"][0]["state_type"] = out_type(by_id[src])
        d[f["id"]] = g
    return d


def chains(p: Dict[str, dict], consumer_type: str, max_levels: int = 3) -> List[List[str]]:
    """All bottom-to-top chains of <= max_levels whose top emits consumer_type."""
    res: List[List[str]] = []

    def grow(chain: List[str]):  # chain is top..down
        cur = p[chain[-1]]
        if is_raw(cur):
            res.append(list(reversed(chain)))
        if len(chain) == max_levels:
            return
        need = in_type(cur)
        for cid, c in sorted(p.items()):
            if out_type(c) == need:
                grow(chain + [cid])

    for tid, t in sorted(p.items()):
        if out_type(t) == consumer_type:
            grow([tid])
    # raw-fed requirement only at the bottom; a raw-fed factory also accepts a child
    # (rewired), matching the reference enumerator.
    return res


def rewire(fac: dict, new_id: str, child_id: str, child_type: str) -> dict:
    f = copy.deepcopy(fac)
    f["id"] = new_id
    assert len(f["inputs"]) == 1
    assert in_type(f) == child_type or (f["inputs"][0]["source"] == "RAW_T" and child_type == "T"), \
        (in_type(f), child_type)
    f["inputs"][0]["source"] = child_id
    f["inputs"][0]["state_type"] = child_type
    for cyc in f["schedule"]["cycles"]:
        new_alloc = []
        for op in cyc.get("alloc", []):
            if op["op"] == "RAW_T":
                new_alloc.append({"op": "MAGIC_IN", "qubits": [op["q"]], "state_type": "T",
                                  "input_port": op["input_port"], "input_idx": op["input_idx"]})
            else:
                new_alloc.append(op)
        cyc["alloc"] = new_alloc
    return f


def build_dag_general(magic_events, stack: Sequence[dict], track: str, p_raw: str = "0.001") -> dict:
    """Same batching policy as ftqc_lppm.reference.dag.build_dag, any state types."""
    ids = [f"L{i}_{fac['id']}" for i, fac in enumerate(stack)]
    facs: List[dict] = []
    for i, fac in enumerate(stack):
        if i == 0:
            assert is_raw(fac), "bottom level must be fed by RAW_T"
            f = copy.deepcopy(fac)
            f["id"] = ids[0]
        else:
            f = rewire(fac, ids[i], ids[i - 1], out_type(stack[i - 1]))
        facs.append(f)
    top = facs[-1]
    m_top = int(top["outputs"]["m_F"])
    want = {e[2]["state_type"] for e in magic_events}
    assert want == {out_type(top)}, f"type mismatch: compute consumes {want}, top emits {out_type(top)}"
    batches, links, level_batches = [], [], []
    ev = sorted(magic_events, key=lambda e: e[0])
    for k in range(0, len(ev), m_top):
        grp = ev[k:k + m_top]
        bid = f"{ids[-1]}_b{k // m_top}"
        td = min(e[0] for e in grp) - 1
        batches.append({"batch_id": bid, "factory_id": ids[-1], "t_done": td})
        level_batches.append((bid, td))
        for si, (_, _, op) in enumerate(grp):
            op["batch_id"] = bid
            op["state_idx"] = si
    for lvl in range(len(facs) - 1, 0, -1):
        par, child = facs[lvl], facs[lvl - 1]
        n = int(par["inputs"][0]["count"])
        m = int(child["outputs"]["m_F"])
        tau = input_tau(par)
        T_par = int(par["schedule"]["T_run"])
        slots = [(pb, ptd, idx) for idx in range(n) for (pb, ptd) in level_batches]
        child_batches, cur = [], []
        for pb, ptd, idx in slots:
            t_use = ptd - T_par + tau[idx]
            if len(cur) == m or any(c[0] == pb for c in cur):
                child_batches.append(cur)
                cur = []
            cur.append((pb, idx, t_use))
        if cur:
            child_batches.append(cur)
        new_level = []
        for j, grp in enumerate(child_batches):
            bid = f"{ids[lvl - 1]}_b{j}"
            td = min(c[2] for c in grp) - 1
            batches.append({"batch_id": bid, "factory_id": ids[lvl - 1], "t_done": td})
            new_level.append((bid, td))
            for si, (pb, idx, _) in enumerate(grp):
                links.append({"from_batch": bid, "from_state_idx": si, "to_batch": pb,
                              "to_input_port": 0, "to_input_idx": idx})
        level_batches = new_level
    return {"schema_version": "lppm-factory-dag-v1", "track": track, "p_raw": p_raw,
            "target_epsilon": "1e-13", "factories": facs, "batches": batches,
            "inter_stage_links": links}


def circuit(kind: str, bench: str, track: str, comp_root: Path):
    """Return (compute_dict, magic_events) with MAGIC_IN ops editable in place."""
    if kind == "champ":
        comp = _jload(champion_dir(comp_root, bench, track) / "compute.json.gz")
        ev = []
        for cyc in comp["cycles"]:
            for op in cyc.get("alloc", []):
                if op["op"] == "MAGIC_IN":
                    ev.append((int(cyc["t"]), op["qubits"], op))
        return comp, ev
    from .build import build_compute
    prog = build_compute(bench, comp_root)
    ev = prog.magic_events
    comp = None
    return prog, ev


def build(bench, track, ckind, pkind, stack_ids, outdir: Path, comp_root: Path, p_raw="0.001") -> dict:
    p = pool(pkind, bench, track, comp_root)
    obj, ev = circuit(ckind, bench, track, comp_root)
    stack = [p[s] for s in stack_ids]
    dag = build_dag_general(ev, stack, track, p_raw)
    comp = obj if ckind == "champ" else obj.finish(bench, f"reference:{bench}")
    outdir.mkdir(parents=True, exist_ok=True)
    with gzip.open(outdir / "compute.json.gz", "wt") as f:
        json.dump(comp, f, separators=(",", ":"))
    with gzip.open(outdir / "dag.json.gz", "wt") as f:
        json.dump(dag, f, separators=(",", ":"))
    info = {"benchmark": bench, "track": track, "circuit": ckind, "pool": pkind,
            "stack": list(stack_ids), "n_magic": len(ev), "p_raw": p_raw}
    (outdir / "build_info.json").write_text(json.dumps(info, indent=1))
    return info


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["list", "build"])
    ap.add_argument("bench")
    ap.add_argument("track")
    ap.add_argument("circuit", choices=["ref", "champ"])
    ap.add_argument("pool", choices=["ref", "champ"])
    ap.add_argument("rest", nargs="*")
    ap.add_argument("--comp", required=True)
    ap.add_argument("--p-raw", default="0.001")
    a = ap.parse_args()
    comp_root = Path(a.comp).resolve()
    if a.cmd == "list":
        p = pool(a.pool, a.bench, a.track, comp_root)
        # consumer type: champion circuits may consume several types (Track 2) -> N/A
        if a.circuit == "champ":
            _, ev = circuit("champ", a.bench, a.track, comp_root)
            types = sorted({e[2]["state_type"] for e in ev})
        else:
            types = ["TOF"]
        if len(types) != 1:
            print(json.dumps({"NA": f"circuit consumes {types}"}))
            return
        for ch in chains(p, types[0]):
            print(",".join(ch))
    else:
        stack_ids, outdir = a.rest[0].split(","), Path(a.rest[1])
        print(json.dumps(build(a.bench, a.track, a.circuit, a.pool, stack_ids, outdir, comp_root, a.p_raw)))


if __name__ == "__main__":
    main()
