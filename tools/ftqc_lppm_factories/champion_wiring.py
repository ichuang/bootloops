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
    """Pack demands into ceil(|items| / m_cap) chronological batches preserving SPEC §4.3 distinct-parent constraint."""
    n_tot = len(items)
    if n_tot == 0:
        return []
    b_acc = _ceil_div_int(n_tot, m_cap)
    # Fast contiguous chronological slicing when all demands are single-consumer compute slots (`p_fn(x) is None`)
    if all(p_fn(it) is None for it in items):
        sorted_items = sorted(items, key=t_fn)
        return [sorted_items[i : i + m_cap] for i in range(0, n_tot, m_cap)]

    # Group non-None parent batches by parent ID and place largest multiplicity parents first into least-loaded nearby buckets
    t_vals = sorted(t_fn(it) for it in items)
    t_min, t_span = t_vals[0], max(1, t_vals[-1] - t_vals[0])
    by_parent: Dict[str, List[Any]] = {}
    none_items: List[Any] = []
    for it in items:
        pid = p_fn(it)
        if pid is None:
            none_items.append(it)
        else:
            by_parent.setdefault(pid, []).append(it)

    groups: List[List[Any]] = [[] for _ in range(b_acc)]
    p_sets: List[set[str]] = [set() for _ in range(b_acc)]
    # Target bucket sums to maintain chronological proximity per group
    ranked_parents = sorted(
        by_parent.items(),
        key=lambda kv: (-len(kv[1]), min(t_fn(x) for x in kv[1])),
    )
    for pid, p_items in ranked_parents:
        p_items_sorted = sorted(p_items, key=t_fn)
        for it in p_items_sorted:
            ti = t_fn(it)
            pref_g = ((ti - t_min) * (b_acc - 1)) // t_span if b_acc > 1 else 0
            best_g = -1
            best_k: Tuple[int, int] | None = None
            for g in range(b_acc):
                if len(groups[g]) < m_cap and pid not in p_sets[g]:
                    key = (len(groups[g]), abs(g - pref_g))
                    if best_k is None or key < best_k:
                        best_k = key
                        best_g = g
            if best_g >= 0:
                groups[best_g].append(it)
                p_sets[best_g].add(pid)
            else:
                groups.append([it])
                p_sets.append({pid})
    for it in sorted(none_items, key=t_fn):
        ti = t_fn(it)
        pref_g = ((ti - t_min) * (b_acc - 1)) // t_span if b_acc > 1 else 0
        best_g = min(
            (g for g in range(len(groups)) if len(groups[g]) < m_cap),
            key=lambda g: (abs(g - pref_g), len(groups[g])),
            default=-1,
        )
        if best_g >= 0:
            groups[best_g].append(it)
        else:
            groups.append([it])
    return [g for g in groups if g]


def swap_factory_in_champion_dag(
    champion_dag: Dict[str, Any],
    compute_sched: Dict[str, Any],
    target_factory_id: str,
    replacement_stack: Sequence[Dict[str, Any]],
    *,
    track: str | None = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Replace `target_factory_id` (and exclusively-owned upstream stages) in a multi-stage champion DAG.

    Preserves all unrelated factory stages and re-schedules replacement top & upstream batches
    directly against compute `MAGIC_IN` deadlines (`t_done = min(t_use) - 1`, avoiding anti-dilution
    `B_sched <= B_acc` violations and complying with SPECIFICATION §4.3 disjoint child-batch dealing).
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

    # Collect compute MAGIC_IN events targeting old `target_factory_id` batches (or via parent links!)
    old_batch_fac = {b["batch_id"]: b["factory_id"] for b in dag.get("batches", [])}
    target_batches = {bid for bid, fid in old_batch_fac.items() if fid == target_factory_id}

    # Verify target_factory is top-level (feeds compute directly); if consumed by a parent factory, collect inter_stage_links too!
    # Check both compute ops and inter-stage links referencing `target_batches`
    parent_links = [lnk for lnk in dag.get("inter_stage_links", []) if lnk["from_batch"] in target_batches]
    comp_events: List[Tuple[int, str, int, Dict[str, Any]]] = []
    # Scan compute schedule `cycles` for `MAGIC_IN` referencing `target_batches`:
    magic_by_batch_slot: Dict[Tuple[str, int], List[Tuple[int, Dict[str, Any]]]] = {}
    for cyc in comp["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) + cyc.get("magic_in", []):
            if op.get("op") == "MAGIC_IN" and op.get("batch_id") in target_batches:
                key = (op["batch_id"], int(op["state_idx"]))
                magic_by_batch_slot.setdefault(key, []).append((tc, op))

    # Build ordered list of demanded states `(deadline_t_use, kind='comp'|'link', payload)`:
    demands: List[Tuple[int, str, Any]] = []
    for (bid, si), evs in magic_by_batch_slot.items():
        t_use = min(tc for tc, _ in evs)
        demands.append((t_use, "comp", [op for _, op in evs]))

    # For intermediate factory replacement (`parent_links` non-empty):
    kept_batch_map = {b["batch_id"]: b for b in dag.get("batches", []) if b["factory_id"] not in retired_ids}
    kept_fac_map = {f["id"]: f for f in kept_facs}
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

    # Assign unique replacement IDs (rewiring linear/multi-port sources matching replacement_stack order)
    rep_facs = copy.deepcopy(list(replacement_stack))
    rep_top = rep_facs[-1]
    rep_top_id = rep_top["id"]
    m_top = int(rep_top["outputs"]["m_F"])
    existing_ids = {f["id"] for f in kept_facs}
    # Ensure no ID collision with kept factories (suffix if needed, except keep names clean)
    rename_map: Dict[str, str] = {}
    for idx_r, rf in enumerate(rep_facs):
        base_id = rf["id"]
        new_id = base_id
        if new_id in existing_ids:
            new_id = f"{base_id}_rep{idx_r}"
        rename_map[base_id] = new_id
    for rf in rep_facs:
        rf["id"] = rename_map[rf["id"]]
        for inp in rf["inputs"]:
            if inp["source"] in rename_map:
                inp["source"] = rename_map[inp["source"]]
    rep_top_id = rep_facs[-1]["id"]
    rep_by_id = {rf["id"]: rf for rf in rep_facs}

    # Check if top output matches old target state_type/width
    old_top = old_facs[target_factory_id]
    old_out0 = old_top["outputs"]["states"][0]
    new_out0 = rep_top["outputs"]["states"][0]
    if old_out0["state_type"] != new_out0["state_type"] or len(old_out0["qubits"]) != len(new_out0["qubits"]):
        raise ValueError(
            f"Replacement output mismatch: {new_out0['state_type']} (w={len(new_out0['qubits'])}) vs "
            f"{old_out0['state_type']} (w={len(old_out0['qubits'])})"
        )

    # Filter out retired batches and links from kept DAG
    retired_batches = {bid for bid, fid in old_batch_fac.items() if fid in retired_ids}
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

    # Process remaining rep_facs in reverse order (excluding rep_top which is already scheduled)
    for lvl_fac in reversed(rep_facs[:-1]):
        fid = lvl_fac["id"]
        slots = demands_by_fac.get(fid, [])
        if not slots:
            continue
        m_ch = int(lvl_fac["outputs"]["m_F"])
        tau_ch = _extract_input_tau(lvl_fac)
        T_ch = int(lvl_fac["schedule"]["T_run"])
        # SPEC §4.3: one parent batch cannot consume two slots from the same child batch;
        # Also keep len(ch_batches) <= ceil(len(slots) / m_ch) to guarantee B_sched <= B_acc!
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
    timeout: int = 580,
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
