"""Build a competition factory DAG (lppm-factory-dag-v1) for a compute schedule.

A *stack* is a list of commons factory definitions, bottom (fed by RAW_T) to top
(emitting the TOF states consumed by MAGIC_IN in the compute schedule). Each level
above the bottom has its RAW_T inputs re-wired to the level below.

Scheduling policy (fixed for all references, no tuning):
  * top-level states are assigned to batches in order of use; a batch completes
    one cycle before its first state is used (t_done = min t_use - 1);
  * a lower-level batch completes one cycle before the first of its outputs is
    consumed by a parent batch;
  * child states are dealt to parent inputs so that no parent batch takes two
    inputs from the same child batch (SPECIFICATION §4.3), opening a new child
    batch whenever the current one already feeds that parent.
"""
from __future__ import annotations

import copy
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Tuple


def _reject_float(tok: str):
    raise ValueError(f"floating-point literal {tok!r} in an exact-arithmetic input")


def load_json_exact(path) -> dict:
    """json.load that refuses IEEE-754 literals (certified inputs are integers/strings)."""
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as f:
        return json.load(f, parse_float=_reject_float, parse_constant=_reject_float)


def load_factory(path: str) -> dict:
    d = load_json_exact(path)
    if "schedule" not in d and "factories" in d:
        assert len(d["factories"]) == 1
        d = d["factories"][0]
    return d


def rewire(fac: dict, new_id: str, child_id: str) -> dict:
    f = copy.deepcopy(fac)
    f["id"] = new_id
    assert len(f["inputs"]) == 1 and f["inputs"][0]["source"] == "RAW_T", "stack levels must take one T input port"
    f["inputs"][0]["source"] = child_id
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


def input_tau(fac: dict) -> Dict[int, int]:
    tau: Dict[int, int] = {}
    for cyc in fac["schedule"]["cycles"]:
        for op in cyc.get("alloc", []):
            if op["op"] in ("MAGIC_IN", "RAW_T"):
                tau[int(op["input_idx"])] = int(cyc["t"])
    return tau


def build_dag(magic_events: Sequence[Tuple[int, List[str], dict]], stack: Sequence[dict],
              track: str = "track1") -> dict:
    assert stack, "empty stack"
    ids = [f"L{i}_{fac['id']}" for i, fac in enumerate(stack)]
    facs: List[dict] = []
    for i, fac in enumerate(stack):
        if i == 0:
            f = copy.deepcopy(fac)
            f["id"] = ids[0]
        else:
            f = rewire(fac, ids[i], ids[i - 1])
        facs.append(f)
    top = facs[-1]
    out_types = {s["state_type"] for s in top["outputs"]["states"]}
    assert out_types == {"TOF"}, f"top level must emit TOF, got {out_types}"
    m_top = int(top["outputs"]["m_F"])

    batches: List[dict] = []
    links: List[dict] = []
    ev = sorted(magic_events, key=lambda e: e[0])
    # --- top level ---
    level_batches: List[Tuple[str, int]] = []  # (batch_id, t_done) of current level
    for k in range(0, len(ev), m_top):
        grp = ev[k:k + m_top]
        bid = f"{ids[-1]}_b{k // m_top}"
        td = min(e[0] for e in grp) - 1
        batches.append({"batch_id": bid, "factory_id": ids[-1], "t_done": td})
        level_batches.append((bid, td))
        for si, (_, _, op) in enumerate(grp):
            op["batch_id"] = bid
            op["state_idx"] = si
    # --- lower levels ---
    for lvl in range(len(facs) - 1, 0, -1):
        par, child = facs[lvl], facs[lvl - 1]
        n = int(par["inputs"][0]["count"])
        m = int(child["outputs"]["m_F"])
        tau = input_tau(par)
        T_par = int(par["schedule"]["T_run"])
        # slots in order: for each input index, all parent batches
        slots = [(pb, ptd, idx) for idx in range(n) for (pb, ptd) in level_batches]
        child_batches: List[List[Tuple[str, int, int]]] = []  # list of (parent_bid, idx, t_use)
        cur: List[Tuple[str, int, int]] = []
        for pb, ptd, idx in slots:
            t_use = ptd - T_par + tau[idx]
            if len(cur) == m or any(c[0] == pb for c in cur):
                child_batches.append(cur)
                cur = []
            cur.append((pb, idx, t_use))
        if cur:
            child_batches.append(cur)
        new_level: List[Tuple[str, int]] = []
        for j, grp in enumerate(child_batches):
            bid = f"{ids[lvl - 1]}_b{j}"
            td = min(c[2] for c in grp) - 1
            batches.append({"batch_id": bid, "factory_id": ids[lvl - 1], "t_done": td})
            new_level.append((bid, td))
            for si, (pb, idx, _) in enumerate(grp):
                links.append({"from_batch": bid, "from_state_idx": si, "to_batch": pb,
                              "to_input_port": 0, "to_input_idx": idx})
        level_batches = new_level
    return {
        "schema_version": "lppm-factory-dag-v1",
        "track": track,
        "p_raw": "0.001",
        "target_epsilon": "1e-13",
        "factories": facs,
        "batches": batches,
        "inter_stage_links": links,
    }
