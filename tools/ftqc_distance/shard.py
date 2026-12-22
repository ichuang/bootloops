"""Idempotent sharding, remote-cluster task emission, and strict shard merge.

Supports:
  - QEDist frontier-hash sharding (shard_id / num_shards, fixed frontier_depth)
  - tropidist subtree sharding (fixed split depth / root partition)
Enforces P3: merge refuses any missing shard, incomplete shard, tampered
instance_sha256 / dem_sha256 / cutoff / engine_pin, or IEEE-754 float.
"""
from __future__ import annotations

import shlex
from pathlib import Path
from typing import Any, Dict, List, Sequence

from . import SHARD_SCHEMA
from .receipts import ReceiptError, assert_no_floats, dump_json_strict, load_json_strict, sha256_json


def emit_shard_plan(
    *,
    instance_id: str,
    instance_sha256: str,
    dem_sha256: str,
    sector: str,
    engine: str,
    engine_pin: str,
    cutoff: int,
    num_shards: int,
    frontier_depth: int = 2,
    input_path: str,
    results_dir: str,
    python_bin: str = "python3",
    extra_args: Sequence[str] = (),
) -> Dict[str, Any]:
    """Create a deterministic shard plan and remote-cluster task lines."""
    if num_shards < 1:
        raise ValueError("num_shards must be >= 1")
    if cutoff < 0:
        raise ValueError("cutoff must be >= 0")

    plan_id = sha256_json(
        {
            "instance_sha256": instance_sha256,
            "dem_sha256": dem_sha256,
            "sector": sector,
            "engine": engine,
            "engine_pin": engine_pin,
            "cutoff": cutoff,
            "num_shards": num_shards,
            "frontier_depth": frontier_depth,
        }
    )[:16]

    shards: List[Dict[str, Any]] = []
    task_lines: List[str] = []
    for sid in range(num_shards):
        out_file = f"{results_dir}/shard_{plan_id}_{sid:04d}_of_{num_shards:04d}.json"
        shards.append({"shard_id": sid, "out_file": out_file})
        cmd_parts = [
            python_bin,
            "-m",
            "ftqc_distance",
            "lower-shard",
            "--engine",
            engine,
            "--input",
            input_path,
            "--sector",
            sector,
            "--cutoff",
            str(cutoff),
            "--shard-id",
            str(sid),
            "--num-shards",
            str(num_shards),
            "--frontier-depth",
            str(frontier_depth),
            "--plan-id",
            plan_id,
            "--instance-sha256",
            instance_sha256,
            "--dem-sha256",
            dem_sha256,
            "--engine-pin",
            engine_pin,
            "--out",
            out_file,
        ]
        cmd_parts.extend(extra_args)
        # Idempotent wrapper: skip if output file exists; clean node-local temp dir via trap.
        q_out = shlex.quote(out_file)
        q_cmd = " ".join(shlex.quote(x) for x in cmd_parts)
        line = (
            f"test -s {q_out} && exit 0; "
            f"TD=$(mktemp -d \"${{SLURM_TMPDIR:-${{TMPDIR:-/tmp}}}}/cd1_sh_{sid}.XXXXXX\") && "
            f"trap 'rm -rf \"$TD\"' EXIT && "
            f"TMPDIR=\"$TD\" {q_cmd}"
        )
        task_lines.append(line)

    plan = {
        "schema": SHARD_SCHEMA,
        "plan_id": plan_id,
        "instance_id": instance_id,
        "instance_sha256": instance_sha256,
        "dem_sha256": dem_sha256,
        "sector": sector,
        "engine": engine,
        "engine_pin": engine_pin,
        "cutoff": int(cutoff),
        "num_shards": int(num_shards),
        "frontier_depth": int(frontier_depth),
        "shards": shards,
    }
    assert_no_floats(plan)
    return {"plan": plan, "task_lines": task_lines}


def merge_shard_receipts(
    plan_path: Path,
    shard_dir: Path,
) -> Dict[str, Any]:
    """Merge shard receipts strictly (P3).

    Refuses:
      - any missing shard in 0..num_shards-1
      - any shard with completed != True
      - any shard with mismatched plan_id, instance_sha256, dem_sha256,
        sector, cutoff, engine, engine_pin, num_shards, or frontier_depth
      - any IEEE-754 float in any shard receipt
    """
    plan = load_json_strict(plan_path)
    if plan.get("schema") != SHARD_SCHEMA:
        raise ReceiptError(f"Bad shard plan schema: {plan.get('schema')!r}")

    plan_id = plan["plan_id"]
    num_shards = int(plan["num_shards"])
    shard_dir = Path(shard_dir)

    total_nodes = 0
    total_elapsed_ms = 0
    max_elapsed_ms = 0
    found_witnesses: List[Dict[str, Any]] = []
    shard_hashes: List[str] = []

    for sid in range(num_shards):
        fname = f"shard_{plan_id}_{sid:04d}_of_{num_shards:04d}.json"
        spath = shard_dir / fname
        if not spath.is_file():
            raise ReceiptError(f"Missing shard receipt (P3): {fname}")
        rec = load_json_strict(spath)
        # Strict identity check across every shard (P3).
        for field in (
            "plan_id",
            "instance_sha256",
            "dem_sha256",
            "sector",
            "engine",
            "engine_pin",
            "cutoff",
            "num_shards",
            "frontier_depth",
        ):
            if rec.get(field) != plan.get(field):
                raise ReceiptError(
                    f"Shard {sid} field {field!r} mismatch (P3): {rec.get(field)!r} vs {plan.get(field)!r}"
                )
        if int(rec.get("shard_id", -1)) != sid:
            raise ReceiptError(f"Shard {sid} reported wrong shard_id={rec.get('shard_id')!r}")
        if rec.get("completed") is not True:
            raise ReceiptError(f"Shard {sid} not completed (P7): status={rec.get('status')!r}")

        dec = rec.get("decision")
        if dec == "found_witness":
            found_witnesses.append(
                {
                    "shard_id": sid,
                    "weight": int(rec["witness_weight"]),
                    "dem_indices": sorted(int(i) for i in rec["witness_dem_indices"]),
                }
            )
        elif dec != "excluded":
            raise ReceiptError(f"Shard {sid} unknown decision: {dec!r}")

        total_nodes += int(rec.get("nodes_visited", 0))
        ems = int(rec.get("elapsed_ms", 0))
        total_elapsed_ms += ems
        if ems > max_elapsed_ms:
            max_elapsed_ms = ems
        shard_hashes.append(sha256_json({k: v for k, v in rec.items() if k != "elapsed_ms"}))

    if found_witnesses:
        # Pick lightest witness deterministically (tie-break by dem_indices)
        found_witnesses.sort(key=lambda w: (w["weight"], w["dem_indices"]))
        decision = "found_witness"
        best_wit = found_witnesses[0]
    else:
        decision = "excluded"
        best_wit = None

    # Canonical timing-free merged hash enables byte-identical comparison across 1/16/256 shards!
    merged_core: Dict[str, Any] = {
        "schema": SHARD_SCHEMA,
        "instance_sha256": plan["instance_sha256"],
        "dem_sha256": plan["dem_sha256"],
        "sector": plan["sector"],
        "engine": plan["engine"],
        "engine_pin": plan["engine_pin"],
        "cutoff": int(plan["cutoff"]),
        "completed": True,
        "decision": decision,
        "sharded": True,
    }
    if best_wit is not None:
        merged_core["witness_weight"] = best_wit["weight"]
        merged_core["witness_dem_indices"] = best_wit["dem_indices"]

    merged = dict(merged_core)
    merged["merged_core_sha256"] = sha256_json(merged_core)
    merged["shard_manifest"] = {
        "plan_id": plan_id,
        "num_shards": num_shards,
        "completed_shards": num_shards,
        "frontier_depth": int(plan["frontier_depth"]),
        "all_hashes_match": True,
        "manifest_sha256": sha256_json(shard_hashes),
    }
    merged["timing_info"] = {
        "total_nodes": total_nodes,
        "total_elapsed_ms": total_elapsed_ms,
        "max_shard_elapsed_ms": max_elapsed_ms,
    }
    assert_no_floats(merged)
    return merged


def write_task_file(task_lines: Sequence[str], out_path: Path) -> None:
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(task_lines) + "\n", encoding="utf-8")
