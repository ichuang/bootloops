"""Competition champion DAG inspector, multi-port rewiring, holdout guard & verifier runner."""
from __future__ import annotations

import copy
from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .exact_math import dump_json_strict, frac_div, frac_to_dec_str, parse_exact_fraction, reject_float_json_load


HOLDOUT_BENCHMARKS = frozenset({
    "04_chemistry_thc_512",
    "06_antisym_sort_8x8",
    "09_aes128_subbytes",
    "12_shor_win_modmul_256",
})

TRAINING_BENCHMARKS = frozenset({
    "01_qrom_4096x32",
    "02_lcu_select_256x64",
    "03_chemistry_walk_1024",
    "05_chemistry_normsq3d_16",
    "07_pqc_mq_48x96",
    "08_keccak_round_1600",
    "10_pqc_kyber_dot8",
    "11_ecc_p256_cmodadd",
    "13_gf2_inversion_24",
    "14_int_mul_32",
    "15_gf2_matmul_12",
})


def _ceil_div_int(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError("Denominator must be positive")
    return (num + den - 1) // den


def inspect_champion_dag(dag_path: str | Path) -> Dict[str, Any]:
    """Read-only structural summary of a competition champion or submission DAG."""
    dag = reject_float_json_load(dag_path)
    facs = []
    for f in dag.get("factories", []):
        sch = f["schedule"]
        out_types = sorted({st["state_type"] for st in f["outputs"]["states"]})
        facs.append({
            "id": f["id"],
            "inputs": list(f["inputs"]),
            "m_F": int(f["outputs"]["m_F"]),
            "out_types": out_types,
            "T_run": int(sch["T_run"]),
            "method": f.get("error_model", {}).get("method"),
        })
    return {
        "schema_version": dag.get("schema_version"),
        "track": dag.get("track"),
        "num_factories": len(facs),
        "factories": facs,
        "num_batches": len(dag.get("batches", [])),
        "num_links": len(dag.get("inter_stage_links", [])),
    }


def _find_descendants(factories: Sequence[Dict[str, Any]], root_id: str) -> set[str]:
    """Identify upstream child factories feeding `root_id`."""
    by_id = {f["id"]: f for f in factories}
    needed: set[str] = {root_id}
    queue = [root_id]
    while queue:
        cur = queue.pop()
        f = by_id.get(cur)
        if not f:
            continue
        for inp in f["inputs"]:
            src = inp["source"]
            if src != "RAW_T" and src not in needed:
                needed.add(src)
                queue.append(src)
    return needed


def _extract_input_tau(fac: Dict[str, Any]) -> Dict[Tuple[int, int], int]:
    """Return earliest cycle t at which input (port, idx) allocates in `fac`."""
    tau: Dict[Tuple[int, int], int] = {}
    for cyc in fac["schedule"]["cycles"]:
        ct = int(cyc["t"])
        for op in cyc.get("alloc", []):
            if op["op"] in ("MAGIC_IN", "RAW_T"):
                port = int(op.get("input_port", 0))
                idx = int(op["input_idx"])
                key = (port, idx)
                if key not in tau or ct < tau[key]:
                    tau[key] = ct
    return tau


def _pack_demands_no_dilution(
    items: Sequence[Any],
    m_cap: int,
    t_fn: Any,
    p_fn: Any,
) -> List[List[Any]]:
    """Pack demands into <= ceil(|items| / m_cap) min-span batches via König critical-parent wave scheduling."""
    from collections import deque

    n_tot = len(items)
    if n_tot == 0:
        return []
    b_acc = _ceil_div_int(n_tot, m_cap)
    sorted_items = sorted(items, key=lambda it: (t_fn(it), str(p_fn(it) or "")))
    if all(p_fn(it) is None for it in sorted_items):
        return [sorted_items[i : i + m_cap] for i in range(0, n_tot, m_cap)]

    by_pid: Dict[str, deque[Any]] = {}
    for idx, it in enumerate(sorted_items):
        pid = p_fn(it)
        key = str(pid) if pid is not None else f"__none_{idx:08d}"
        if key not in by_pid:
            by_pid[key] = deque()
        by_pid[key].append(it)

    max_mult = max(len(dq) for dq in by_pid.values())
    if max_mult > b_acc:
        raise ValueError(f"Hall condition violated: parent multiplicity {max_mult} > b_acc={b_acc}")

    active_keys = sorted(by_pid.keys(), key=lambda k: (int(t_fn(by_pid[k][0])), k))
    groups: List[List[Any]] = []
    rem_items = n_tot

    for g in range(b_acc):
        if not active_keys:
            break
        rem_batches = b_acc - g
        slack = rem_batches * m_cap - rem_items
        sz = min(m_cap, len(active_keys))
        t_0 = min(int(t_fn(by_pid[k][0])) for k in active_keys)
        t_wave = t_0 + 4

        crit: List[str] = []
        non_crit: List[Tuple[int, int, int, str]] = []
        for k in active_keys:
            dq = by_pid[k]
            if len(dq) >= rem_batches:
                crit.append(k)
                continue
            tf = int(t_fn(dq[0]))
            dt = tf - t_0
            tier = 0 if dt <= 1 else (1 if dt <= 4 else (2 if dt <= 10 else dt))
            if dt <= 4:
                wc = 0
                for x in dq:
                    if int(t_fn(x)) <= t_wave:
                        wc += 1
                    else:
                        break
            else:
                wc = 0
            non_crit.append((tier, -wc, tf, k))

        if len(crit) > sz:
            raise ValueError(f"Critical parent overflow: {len(crit)} > batch cap {sz}")
        non_crit.sort()
        need = sz - len(crit)
        chosen = list(crit)
        for item in non_crit[:need]:
            if rem_batches > 1 and len(chosen) >= m_cap - slack and (item[2] - t_0) > 4:
                break
            chosen.append(item[3])
        rem_items -= len(chosen)

        grp: List[Any] = []
        next_active: List[str] = []
        chosen_set = set(chosen)
        for k in chosen:
            grp.append(by_pid[k].popleft())
        for k in active_keys:
            if len(by_pid[k]) > 0:
                next_active.append(k)
            else:
                del by_pid[k]
        groups.append(grp)
        active_keys = next_active

    if active_keys or len(groups) > b_acc:
        raise ValueError(f"König packer invariant violated: leftover={len(active_keys)}, len(groups)={len(groups)} > b_acc={b_acc}")
    return groups


def _collect_comp_magic_demands(
    comp: Dict[str, Any],
    batch_ids: set[str],
) -> List[Tuple[int, str, Any]]:
    """Collect compute MAGIC_IN demands targeting `batch_ids`."""
    magic_by_batch_slot: Dict[Tuple[str, int], List[Tuple[int, Dict[str, Any]]]] = {}
    for cyc in comp["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
            if op.get("op") == "MAGIC_IN" and op.get("batch_id") in batch_ids:
                key = (op["batch_id"], int(op["state_idx"]))
                magic_by_batch_slot.setdefault(key, []).append((tc, op))
    demands: List[Tuple[int, str, Any]] = []
    for (_, _), evs in magic_by_batch_slot.items():
        t_use = min(tc for tc, _ in evs)
        demands.append((t_use, "comp", [op for _, op in evs]))
    demands.sort(key=lambda item: item[0])
    return demands


def swap_factory_in_champion_dag(
    champion_dag: Dict[str, Any],
    compute_sched: Dict[str, Any],
    target_factory_id: str,
    replacement_stack: Sequence[Dict[str, Any]],
    *,
    track: str | None = None,
    allow_fast_path: bool = True,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Replace `target_factory_id` (and exclusively-owned upstream stages) in a multi-stage champion DAG.

    Preserves all unrelated factory stages, uses a zero-overhead same-interface fast path when
    replacing a factory with matching inputs/outputs, shares unchanged kept ancestors across
    siblings, and re-schedules modified stages without anti-dilution or SPEC §4.3 violations.
    """
    if not replacement_stack:
        raise ValueError("replacement_stack cannot be empty")
    dag = copy.deepcopy(champion_dag)
    comp = copy.deepcopy(compute_sched)
    if track is not None:
        dag["track"] = track

    old_facs = {f["id"]: f for f in dag["factories"]}
    if target_factory_id not in old_facs:
        matches = [fid for fid in old_facs if target_factory_id in fid]
        if len(matches) == 1:
            target_factory_id = matches[0]
        else:
            raise ValueError(f"Target factory {target_factory_id!r} not in DAG (have {sorted(old_facs)})")

    old_top = old_facs[target_factory_id]
    raw_stack = copy.deepcopy(list(replacement_stack))
    raw_top = raw_stack[-1]

    # Fast path: same-interface factory swap (identical inputs & output state types/widths/m_F)
    def _in_sig(fac: Dict[str, Any]) -> List[Tuple[str, int, str, int]]:
        return [
            (str(inp["source"]), int(inp["count"]), str(inp["state_type"]), int(inp["width"]))
            for inp in fac.get("inputs", [])
        ]

    def _out_sig(fac: Dict[str, Any]) -> Tuple[int, List[Tuple[str, int]]]:
        outs = fac["outputs"]
        return (
            int(outs["m_F"]),
            [(str(s["state_type"]), len(s["qubits"])) for s in outs["states"]],
        )

    upstream_match = all(
        rf["id"] in old_facs
        and rf["id"] != target_factory_id
        and old_facs[rf["id"]]["inputs"] == rf["inputs"]
        and old_facs[rf["id"]]["outputs"] == rf["outputs"]
        and old_facs[rf["id"]]["schedule"] == rf["schedule"]
        for rf in raw_stack[:-1]
    )
    if allow_fast_path and upstream_match and _in_sig(raw_top) == _in_sig(old_top) and _out_sig(raw_top) == _out_sig(old_top):
        new_top_id = str(raw_top["id"])
        if new_top_id in old_facs and new_top_id != target_factory_id:
            new_top_id = f"{new_top_id}_rep"
        raw_top["id"] = new_top_id
        dag["factories"] = [
            raw_top if f["id"] == target_factory_id else f
            for f in dag["factories"]
        ]
        for f in dag["factories"]:
            for inp in f.get("inputs", []):
                if inp.get("source") == target_factory_id:
                    inp["source"] = new_top_id
        for b in dag.get("batches", []):
            if b.get("factory_id") == target_factory_id:
                b["factory_id"] = new_top_id
        # Re-tighten t_done on strict ancestors in reverse topological order
        subtree_fast = _find_descendants(dag["factories"], new_top_id)
        strict_ancs = subtree_fast - {new_top_id}
        if strict_ancs:
            fac_map_fast = {f["id"]: f for f in dag["factories"]}
            topo_ancs: List[str] = []
            seen_ancs: set[str] = set()

            def _visit_anc(afid: str) -> None:
                if afid in seen_ancs or afid not in strict_ancs or afid not in fac_map_fast:
                    return
                seen_ancs.add(afid)
                for inp in fac_map_fast[afid].get("inputs", []):
                    src = inp.get("source", "RAW_T")
                    if src != "RAW_T":
                        _visit_anc(src)
                topo_ancs.append(afid)

            for afid in strict_ancs:
                _visit_anc(afid)

            comp_min_use: Dict[str, int] = {}
            for cyc in comp.get("cycles", []):
                tc = int(cyc["t"])
                for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
                    if op.get("op") == "MAGIC_IN":
                        bid_op = op.get("batch_id")
                        if bid_op is not None and (bid_op not in comp_min_use or tc < comp_min_use[bid_op]):
                            comp_min_use[bid_op] = tc
            tau_fast = {f["id"]: _extract_input_tau(f) for f in dag["factories"]}
            batch_fast = {b["batch_id"]: b for b in dag.get("batches", [])}
            links_from_fast: Dict[str, List[Dict[str, Any]]] = {}
            for lnk in dag.get("inter_stage_links", []):
                links_from_fast.setdefault(lnk["from_batch"], []).append(lnk)

            for afid in reversed(topo_ancs):
                for b in dag.get("batches", []):
                    if b.get("factory_id") != afid:
                        continue
                    bid = b["batch_id"]
                    t_uses: List[int] = []
                    if bid in comp_min_use:
                        t_uses.append(comp_min_use[bid])
                    for lnk in links_from_fast.get(bid, []):
                        pb = batch_fast[lnk["to_batch"]]
                        pfid = pb["factory_id"]
                        pfac = fac_map_fast[pfid]
                        tp, ti = int(lnk["to_input_port"]), int(lnk["to_input_idx"])
                        t_par = int(pfac["schedule"]["T_run"])
                        td_par = int(pb["t_done"])
                        t_uses.append(td_par - t_par + tau_fast[pfid][(tp, ti)])
                    if t_uses:
                        b["t_done"] = min(t_uses) - 1
        return dag, comp

    # Determine which old factories can be retired (those exclusively feeding target_factory_id subtree)
    subtree = _find_descendants(dag["factories"], target_factory_id)
    retained_facs = [f for f in dag["factories"] if f["id"] not in subtree]
    used_by_retained: set[str] = set()
    for f in retained_facs:
        for inp in f["inputs"]:
            src = inp["source"]
            if src != "RAW_T" and src != target_factory_id:
                used_by_retained.update(_find_descendants(dag["factories"], src))
    retired_ids = (subtree - used_by_retained) | {target_factory_id}
    kept_facs = [f for f in dag["factories"] if f["id"] not in retired_ids]
    kept_fac_map = {f["id"]: f for f in kept_facs}

    # Collect compute MAGIC_IN events and inter_stage_links targeting old `target_factory_id` batches
    old_batch_fac = {b["batch_id"]: b["factory_id"] for b in dag.get("batches", [])}
    target_batches = {bid for bid, fid in old_batch_fac.items() if fid == target_factory_id}
    parent_links = [lnk for lnk in dag.get("inter_stage_links", []) if lnk["from_batch"] in target_batches]
    demands: List[Tuple[int, str, Any]] = _collect_comp_magic_demands(comp, target_batches)

    kept_batch_map = {b["batch_id"]: b for b in dag.get("batches", []) if b["factory_id"] not in retired_ids}
    for lnk in parent_links:
        tb = lnk["to_batch"]
        pfid = kept_batch_map[tb]["factory_id"]
        pfac = kept_fac_map[pfid]
        ptau = _extract_input_tau(pfac)
        tp, ti = int(lnk["to_input_port"]), int(lnk["to_input_idx"])
        t_par = int(pfac["schedule"]["T_run"])
        td_par = int(kept_batch_map[tb]["t_done"])
        t_use = td_par - t_par + ptau[(tp, ti)]
        demands.append((t_use, "link", lnk))

    demands.sort(key=lambda item: item[0])
    if not demands:
        raise ValueError(f"No compute MAGIC_IN events or inter_stage_links consumed from {target_factory_id!r}")

    # Assign replacement IDs; reuse identical kept shared feeders rather than forking private copies
    existing_ids = {f["id"] for f in kept_facs}
    identical_kept: set[str] = set()
    rename_map: Dict[str, str] = {}
    rep_facs: List[Dict[str, Any]] = []
    for idx_r, rf in enumerate(raw_stack):
        base_id = rf["id"]
        is_top = idx_r == len(raw_stack) - 1
        if not is_top and base_id in kept_fac_map:
            kf = kept_fac_map[base_id]
            if (
                kf["inputs"] == rf["inputs"]
                and kf["outputs"] == rf["outputs"]
                and kf["schedule"] == rf["schedule"]
            ):
                identical_kept.add(base_id)
                rename_map[base_id] = base_id
                continue
        new_id = f"{base_id}_rep{idx_r}" if base_id in existing_ids else base_id
        rename_map[base_id] = new_id
        rep_facs.append(rf)
    for rf in rep_facs:
        rf["id"] = rename_map[rf["id"]]
        for inp in rf["inputs"]:
            if inp["source"] in rename_map:
                inp["source"] = rename_map[inp["source"]]
    rep_top = rep_facs[-1]
    rep_top_id = rep_top["id"]
    m_top = int(rep_top["outputs"]["m_F"])

    # Check if top output matches old target state_type/width
    old_top = old_facs[target_factory_id]
    old_out0 = old_top["outputs"]["states"][0]
    new_out0 = rep_top["outputs"]["states"][0]
    if old_out0["state_type"] != new_out0["state_type"] or len(old_out0["qubits"]) != len(new_out0["qubits"]):
        raise ValueError(
            f"Replacement output mismatch: {new_out0['state_type']} (w={len(new_out0['qubits'])}) vs "
            f"{old_out0['state_type']} (w={len(old_out0['qubits'])})"
        )

    # Identify shared kept ancestors that either fed retired batches or are consumed by `rep_facs`
    retired_batches = {bid for bid, fid in old_batch_fac.items() if fid in retired_ids}
    touched_kept: set[str] = set()
    for lnk in dag.get("inter_stage_links", []):
        if lnk["to_batch"] in retired_batches:
            sfid = old_batch_fac.get(lnk["from_batch"])
            if sfid and sfid in kept_fac_map:
                touched_kept.add(sfid)
    for rf in rep_facs:
        for inp in rf["inputs"]:
            src = inp["source"]
            if src in kept_fac_map:
                touched_kept.add(src)
    # Propagate upstream through kept ancestors so every feeding stage stays consistent
    tk_queue = list(touched_kept)
    while tk_queue:
        cur = tk_queue.pop()
        for inp in kept_fac_map[cur]["inputs"]:
            src = inp["source"]
            if src in kept_fac_map and src not in touched_kept:
                touched_kept.add(src)
                tk_queue.append(src)

    # Filter out retired batches and links from kept DAG
    new_batches = [b for b in dag.get("batches", []) if b["batch_id"] not in retired_batches]
    new_links = [
        lnk for lnk in dag.get("inter_stage_links", [])
        if lnk["from_batch"] not in retired_batches and lnk["to_batch"] not in retired_batches
    ]

    # Update parent factory input source if target_factory had parent links
    for pf in kept_facs:
        for inp in pf["inputs"]:
            if inp["source"] == target_factory_id:
                inp["source"] = rep_top_id

    # Allocate top batches preserving SPEC §4.3 (no parent batch consumes 2 slots from same child batch)
    # and strictly honoring B_sched <= B_acc = ceil(|demands| / m_top) (anti-dilution).
    top_groups = _pack_demands_no_dilution(
        demands,
        m_top,
        lambda item: item[0],
        lambda item: item[2]["to_batch"] if item[1] == "link" else None,
    )

    top_batches_info: List[Tuple[str, int]] = []
    for b_idx, grp in enumerate(top_groups):
        bid = f"{rep_top_id}_b{b_idx}"
        t_done = min(item[0] for item in grp) - 1
        new_batches.append({"batch_id": bid, "factory_id": rep_top_id, "t_done": t_done})
        top_batches_info.append((bid, t_done))
        for si, (_, kind, payload) in enumerate(grp):
            if kind == "comp":
                for op in payload:
                    op["batch_id"] = bid
                    op["state_idx"] = si
            else:
                lnk_copy = dict(payload)
                lnk_copy["from_batch"] = bid
                lnk_copy["from_state_idx"] = si
                new_links.append(lnk_copy)

    # Propagate upstream replacement stages top-down (reverse topological order), supporting multiple ports!
    demands_by_fac: Dict[str, List[Tuple[str, int, int, int, int]]] = {}
    for bid, td in top_batches_info:
        tau_p = _extract_input_tau(rep_top)
        T_p = int(rep_top["schedule"]["T_run"])
        for ip, inp in enumerate(rep_top["inputs"]):
            src = inp["source"]
            if src == "RAW_T":
                continue
            cnt = int(inp["count"])
            for ii in range(cnt):
                t_use = td - T_p + tau_p[(ip, ii)]
                demands_by_fac.setdefault(src, []).append((bid, ip, ii, t_use, 0))

    # Process remaining NEW rep_facs in reverse order (excluding rep_top which is already scheduled)
    for lvl_fac in reversed(rep_facs[:-1]):
        fid = lvl_fac["id"]
        slots = demands_by_fac.get(fid, [])
        if not slots:
            continue
        m_ch = int(lvl_fac["outputs"]["m_F"])
        tau_ch = _extract_input_tau(lvl_fac)
        T_ch = int(lvl_fac["schedule"]["T_run"])
        ch_batches = _pack_demands_no_dilution(
            [(pb, ip, ii, t_use) for pb, ip, ii, t_use, _ in slots],
            m_ch,
            lambda item: item[3],
            lambda item: item[0],
        )

        for j, grp in enumerate(ch_batches):
            bid = f"{fid}_b{j}"
            td = min(item[3] for item in grp) - 1
            new_batches.append({"batch_id": bid, "factory_id": fid, "t_done": td})
            for si, (pb, ip, ii, _) in enumerate(grp):
                new_links.append({
                    "from_batch": bid,
                    "from_state_idx": si,
                    "to_batch": pb,
                    "to_input_port": ip,
                    "to_input_idx": ii,
                })
            for u_ip, inp in enumerate(lvl_fac["inputs"]):
                src = inp["source"]
                if src == "RAW_T":
                    continue
                for u_ii in range(int(inp["count"])):
                    t_u = td - T_ch + tau_ch[(u_ip, u_ii)]
                    demands_by_fac.setdefault(src, []).append((bid, u_ip, u_ii, t_u, 0))

    # Topological sort of factories (all upstream sources before downstream consumers)
    all_facs_map: Dict[str, Dict[str, Any]] = {f["id"]: f for f in kept_facs + rep_facs}
    topo_facs: List[Dict[str, Any]] = []
    seen_topo: set[str] = set()

    def _visit_fac(fid: str) -> None:
        if fid in seen_topo or fid not in all_facs_map:
            return
        seen_topo.add(fid)
        for inp in all_facs_map[fid]["inputs"]:
            if inp["source"] != "RAW_T":
                _visit_fac(inp["source"])
        topo_facs.append(all_facs_map[fid])

    for f in kept_facs + rep_facs:
        _visit_fac(f["id"])

    # Re-schedule touched shared kept ancestors globally in reverse topological order
    # so both untouched siblings and newly scheduled `rep_facs` share their pool cleanly.
    tau_cache: Dict[str, Dict[Tuple[int, int], int]] = {}
    empty_kept: set[str] = set()
    for kfid in reversed([f["id"] for f in topo_facs]):
        if kfid not in touched_kept:
            continue
        kfac = kept_fac_map[kfid]
        old_k_batches = {b["batch_id"] for b in new_batches if b["factory_id"] == kfid}
        k_demands: List[Tuple[int, str, Any]] = _collect_comp_magic_demands(comp, old_k_batches)
        new_batches = [b for b in new_batches if b["factory_id"] != kfid]
        new_links = [
            lnk for lnk in new_links
            if lnk["from_batch"] not in old_k_batches and lnk["to_batch"] not in old_k_batches
        ]
        # Gather demands from every remaining consumer batch in `new_batches` whose factory inputs reference `kfid`
        for cb in new_batches:
            cfid = cb["factory_id"]
            cfac = all_facs_map[cfid]
            ptau = tau_cache.setdefault(cfid, _extract_input_tau(cfac))
            T_c = int(cfac["schedule"]["T_run"])
            td_c = int(cb["t_done"])
            cbid = cb["batch_id"]
            for ip, inp in enumerate(cfac["inputs"]):
                if inp["source"] == kfid:
                    for ii in range(int(inp["count"])):
                        t_use = td_c - T_c + ptau[(ip, ii)]
                        k_demands.append((t_use, "link", (cbid, ip, ii)))
        if not k_demands:
            empty_kept.add(kfid)
            continue
        m_k = int(kfac["outputs"]["m_F"])
        k_groups = _pack_demands_no_dilution(
            k_demands,
            m_k,
            lambda item: item[0],
            lambda item: item[2][0] if item[1] == "link" else None,
        )
        for j, grp in enumerate(k_groups):
            bid = f"{kfid}_rb{j}"
            td = min(item[0] for item in grp) - 1
            new_batches.append({"batch_id": bid, "factory_id": kfid, "t_done": td})
            for si, (_, kind, payload) in enumerate(grp):
                if kind == "comp":
                    for op in payload:
                        op["batch_id"] = bid
                        op["state_idx"] = si
                else:
                    cbid, ip, ii = payload
                    new_links.append({
                        "from_batch": bid,
                        "from_state_idx": si,
                        "to_batch": cbid,
                        "to_input_port": ip,
                        "to_input_idx": ii,
                    })

    if empty_kept:
        topo_facs = [f for f in topo_facs if f["id"] not in empty_kept]
    dag["factories"] = topo_facs
    dag["batches"] = new_batches
    dag["inter_stage_links"] = new_links
    return dag, comp


def score_champion_replacement(
    comp_root: str | Path,
    benchmark_id: str,
    track: str,
    candidate_dag: Dict[str, Any],
    candidate_compute: Dict[str, Any],
    *,
    work_dir: str | Path,
    allow_single_shot_holdout: bool = False,
    seeds: Sequence[int] = (20261212, 42),
    quick: bool = False,
) -> Dict[str, Any]:
    """Verify and score a rewired candidate DAG/compute pair using untouched `verify.py`."""
    if benchmark_id in HOLDOUT_BENCHMARKS and not allow_single_shot_holdout:
        raise PermissionError(
            f"Benchmark {benchmark_id!r} is in frozen HOLDOUT_BENCHMARKS; pass allow_single_shot_holdout=True only in P8!"
        )
    wd = Path(work_dir)
    wd.mkdir(parents=True, exist_ok=True)
    dag_p = wd.joinpath(f"{benchmark_id}_{track}_dag.json.gz")
    comp_p = wd.joinpath(f"{benchmark_id}_{track}_compute.json.gz")
    dump_json_strict(candidate_dag, dag_p, gzip_out=True)
    dump_json_strict(candidate_compute, comp_p, gzip_out=True)
    return evaluate_on_competition_verifier(
        comp_root,
        benchmark_id,
        track,
        dag_p,
        comp_p,
        seeds=seeds,
        allow_single_shot_holdout=allow_single_shot_holdout,
        quick=quick,
    )


def evaluate_on_competition_verifier(
    comp_root: str | Path,
    benchmark_id: Optional[str],
    track: Optional[str],
    dag_or_factory_path: str | Path,
    compute_path: Optional[str | Path] = None,
    *,
    seeds: Sequence[int] = (20261212, 42),
    allow_single_shot_holdout: bool = False,
    quick: bool = False,
    timeout: int = 1800,
) -> Dict[str, Any]:
    """Run untouched `verify.py` or `verify_factory.py` as subprocess and parse exact results."""
    croot = Path(comp_root)
    if compute_path is None:
        # Standalone factory verification via verify_factory.py
        vf_py = croot.joinpath("verify_factory.py")
        runs: List[Dict[str, Any]] = []
        for s in seeds:
            proc = subprocess.run(
                [sys.executable, "-B", str(vf_py), "--factory", str(dag_or_factory_path), "--seed", str(s)],
                capture_output=True,
                text=True,
                timeout=timeout,
            )
            if not proc.stdout.strip():
                raise RuntimeError(f"verify_factory.py empty stdout (rc={proc.returncode}): {proc.stderr[-1000:]}")
            rep = json.loads(proc.stdout)
            if proc.returncode != 0 or not rep.get("passed"):
                raise ValueError(f"verify_factory.py failed seed={s}: {rep.get('errors', proc.stderr[-500:])}")
            runs.append(rep)
        r0 = runs[0]
        return {
            "mode": "verify_factory",
            "passed": True,
            "factory_id": r0["factory_id"],
            "V_run": int(r0["V_run"]),
            "T_run": int(r0["T_run"]),
            "W_peak": int(r0["W_peak"]),
            "m_F": int(r0["m_F"]),
            "track1_eligible": bool(r0["track1_eligible"]),
            "p_acc_1e3": str(r0["error_curve"]["1e-3"]["p_acc"]),
            "P_block_exact_1e3": str(r0["error_curve"]["1e-3"]["P_block_exact"]),
            "E_V_batch_1e3": str(r0["error_curve"]["1e-3"]["E_V_batch"]),
            "seeds_verified": list(seeds),
        }

    if not benchmark_id or not track:
        raise ValueError("benchmark_id and track required when verifying full submission")
    if benchmark_id in HOLDOUT_BENCHMARKS and not allow_single_shot_holdout:
        raise PermissionError(f"Refusing holdout {benchmark_id!r} without allow_single_shot_holdout=True")

    v_py = croot.joinpath("verify.py")
    runs_sub: List[Dict[str, Any]] = []
    for s in seeds:
        cmd = [
            sys.executable,
            "-B",
            str(v_py),
            "--benchmark",
            benchmark_id,
            "--track",
            track,
            "--dag",
            str(dag_or_factory_path),
            "--compute",
            str(compute_path),
            "--seed",
            str(s),
        ]
        if quick:
            cmd.append("--quick")
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if not proc.stdout.strip():
            raise RuntimeError(f"verify.py empty stdout (rc={proc.returncode}): {proc.stderr[-1000:]}")
        rep = json.loads(proc.stdout)
        if proc.returncode != 0 or not rep.get("passed"):
            raise ValueError(f"verify.py failed {benchmark_id} ({track}, seed={s}): {rep.get('errors', proc.stderr[-500:])}")
        runs_sub.append(rep)

    m0 = runs_sub[0]["metrics"]
    return {
        "mode": "verify_submission",
        "passed": True,
        "benchmark_id": benchmark_id,
        "track": track,
        "V_total_exact": str(m0["V_total_exact"]),
        "V_compute": str(m0.get("V_compute", "")),
        "V_buffer": str(m0.get("V_buffer", "")),
        "V_factories": str(m0.get("V_factories", "")),
        "eps_routed_exact": str(m0["eps_routed_exact"]),
        "seeds_verified": list(seeds),
    }

from .mixed_fleet_opt import (
    build_partial_t_doped_l1_ccz_ladder,
    pack_1d_hetero_batches,
    pick_best_asymmetric_t_doping,
    retarget_t_inputs,
    rewire_mixed_fleet_dag,
    surgical_optimize_champion_dag,
    tighten_dag_buffers_in_place,
)  # noqa: E402,F401
