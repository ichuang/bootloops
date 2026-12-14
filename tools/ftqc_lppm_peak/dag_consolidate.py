"""Pass 2A: Guarded Factory ID consolidation with uniform-p_acc & descendant anti-dilution checks."""
from __future__ import annotations

import copy
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

_TOOLS_ROOT = str(Path(__file__).resolve().parent.parent)
if _TOOLS_ROOT not in sys.path:
    sys.path.insert(0, _TOOLS_ROOT)

from ftqc_lppm_factories.exact_math import parse_exact_fraction  # noqa: E402

from .box_audit import audit_box_decomposition  # noqa: E402
from .factory_peak_opt import pinned_factory_ids  # noqa: E402


def _factory_template_key(fac: Dict[str, Any]) -> str:
    payload = {
        "inputs": fac.get("inputs", []),
        "outputs": fac.get("outputs", {}),
        "schedule": fac.get("schedule", {}),
        "error_model": fac.get("error_model", {}),
    }
    return json.dumps(payload, sort_keys=True, separators=(",", ":"))


def _anti_dilution_ok(box: Dict[str, Any]) -> bool:
    ex = box["_exact"]
    for fid, b_acc in ex["B_acc"].items():
        if ex["B_sched"].get(fid, 0) > b_acc:
            return False
    return True


def consolidate_identical_factories(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    comp_root: str | Path | None = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Theorem 3.2 + Guard G6: safely merge identical-template non-pinned factory IDs."""
    cur_dag = copy.deepcopy(dag_doc)
    pinned = pinned_factory_ids(cur_dag.get("factories", []), comp_root=comp_root)

    groups_map: Dict[str, List[str]] = {}
    for fac in cur_dag.get("factories", []):
        fid = str(fac["id"])
        if fid in pinned:
            continue
        groups_map.setdefault(_factory_template_key(fac), []).append(fid)

    candidate_groups = [ids for ids in groups_map.values() if len(ids) > 1]
    if not candidate_groups:
        return cur_dag, {"merged_groups": [], "dropped_ids": []}

    base_box = audit_box_decomposition(cur_dag, compute_doc, batch_errs=batch_errs, comp_root=comp_root)
    merged_groups: List[List[str]] = []
    dropped_ids: List[str] = []

    for ids in candidate_groups:
        keep_id = ids[0]
        drop_set: Set[str] = set(ids[1:])
        # Guard: uniform p_acc across all used batches in group when batch_errs provided
        if batch_errs is not None:
            p_set = {
                parse_exact_fraction(str(batch_errs[str(b["batch_id"])]["p_acc"]))
                for b in cur_dag.get("batches", [])
                if str(b["factory_id"]) in ids and str(b["batch_id"]) in batch_errs
            }
            if len(p_set) > 1:
                continue

        cand_dag = copy.deepcopy(cur_dag)
        for b in cand_dag.get("batches", []):
            if str(b["factory_id"]) in drop_set:
                b["factory_id"] = keep_id
        for fac in cand_dag.get("factories", []):
            for inp in fac.get("inputs", []):
                if str(inp["source"]) in drop_set:
                    inp["source"] = keep_id
        cand_dag["factories"] = [f for f in cand_dag["factories"] if str(f["id"]) not in drop_set]

        cand_box = audit_box_decomposition(cand_dag, compute_doc, batch_errs=batch_errs, comp_root=comp_root)
        # Guard G6: if a descendant factory C had B_acc(C) drop below B_sched(C), try pruning unconsumed orphan batches first
        if not _anti_dilution_ok(cand_box):
            used_bids = {
                str(op["batch_id"])
                for cyc in compute_doc["cycles"]
                for op in cyc.get("alloc", [])
                if op.get("op") == "MAGIC_IN"
            } | {str(lnk["from_batch"]) for lnk in cand_dag.get("inter_stage_links", [])}
            cand_dag["batches"] = [b for b in cand_dag["batches"] if str(b["batch_id"]) in used_bids]
            cand_box = audit_box_decomposition(cand_dag, compute_doc, batch_errs=batch_errs, comp_root=comp_root)
            if not _anti_dilution_ok(cand_box):
                continue

        # Accept merge if total E_A or K_F sum did not regress
        if sum(cand_box["K_F"].values()) <= sum(base_box["K_F"].values()):
            cur_dag = cand_dag
            base_box = cand_box
            merged_groups.append(list(ids))
            dropped_ids.extend(ids[1:])

    return cur_dag, {"merged_groups": merged_groups, "dropped_ids": dropped_ids}
