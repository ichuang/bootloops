"""Exact threshold decision engines ("no logical of weight <= W") and sharded runners.

Backends:
  - tropidist:  C/OpenMP rank DP + weight-bounded search (isolated arch copy)
  - qedist:     QEDist native C++17 circuit fault-distance engine (with exact
                root-begin / root-end triangular sharding!)
  - sat:        BootLoops ftqc_codes.cnf + CaDiCaL + independent LRAT checker
  - highs:      Exact binary MILP via highspy (auxiliary integer parity variables)
  - gurobi:     Same exact binary MILP, STRICTLY HOST-GATED to origami-vm or
                rc-fas Cannon (holy* / SLURM_CLUSTER_NAME == odyssey)

Soundness rule (P7): an interrupted, timed-out, node-limited, or failed run
NEVER sets completed=True and NEVER raises the lower bound.
"""
from __future__ import annotations

import json
import math
import os
import platform
import shutil
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .dem_export import write_mtx_files
from .receipts import assert_no_floats, dump_json_strict
from .replay import replay_referee_dem


def _default_tropidist_dir() -> Path:
    env = os.environ.get("CD1_TROPIDIST_DIR")
    if env:
        return Path(env)
    arch = platform.machine().lower()
    if arch in ("aarch64", "arm64"):
        p = Path("/cluster/work/cd1-ftqc-distance/ext-arm64/tropidist")
    else:
        p = Path("/cluster/work/cd1-ftqc-distance/ext-x86_64/tropidist")
    return p


def _check_gurobi_host_allowed() -> Tuple[bool, str]:
    host = socket.gethostname().lower()
    cluster = os.environ.get("SLURM_CLUSTER_NAME", "").lower()
    if host.startswith("origami-vm"):
        return True, f"allowed host {host} (user license, cap <= 2 concurrent)"
    if cluster == "odyssey" or host.startswith("holy"):
        return True, f"allowed host {host} / cluster={cluster} (FASRC site license)"
    return (
        False,
        f"Gurobi host gate refused execution on host={host!r}, cluster={cluster!r}. "
        "Allowed ONLY on Cannon (rc-fas) or origami-vm.",
    )


def _write_qedist_model(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    out_path: Path,
) -> Path:
    """Write QEDist circuit_run JSON model from referee DEM columns."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    # Build QEDist circuit model format: detector_rows (or fault columns)
    faults = []
    for dets, o in columns:
        obs_list = [j for j in range(n_obs) if (int(o) >> j) & 1]
        faults.append({"detectors": [int(d) for d in dets], "observables": obs_list})
    payload = {
        "schema": "qedist-circuit-model-1",
        "num_detectors": int(n_det),
        "num_observables": int(n_obs),
        "faults": faults,
    }
    out_path.write_text(json.dumps(payload), encoding="utf-8")
    return out_path


def _write_qedist_native_txt(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    out_path: Path,
) -> Path:
    """Write QEDist native_circuit plain-text input matching cssdist/circuit.py."""
    from cssdist.circuit import CircuitFaultModel

    col_det = [tuple(int(d) for d in dets) for dets, _ in columns]
    col_obs = [tuple(j for j in range(n_obs) if (int(o) >> j) & 1) for _, o in columns]
    # Construct via CircuitFaultModel helper if available; otherwise format directly
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines: List[str] = [f"{n_det} {n_obs} {len(columns)} 0"]
    # Format: detector rows first or columns? Let cssdist serialize directly for guaranteed parity.
    model = CircuitFaultModel(
        num_detectors=n_det,
        num_observables=n_obs,
        columns=[(tuple(int(d) for d in dets), tuple(j for j in range(n_obs) if (int(o) >> j) & 1)) for dets, o in columns],
        neutral_rows=(),
    )
    out_path.write_text(model.to_native_text(), encoding="utf-8")
    return out_path


def triangular_root_bounds(n_cols: int, num_shards: int, shard_id: int) -> Tuple[int, int]:
    """Load-balanced disjoint partition of [0, n_cols) across num_shards.

    Since root r includes r and forbids 0..r-1, work per root decreases roughly
    linearly with r. Inverting the triangular CDF yields:
      b_i = round(n_cols * (1 - sqrt(1 - i / num_shards)))
    Clamping b_0 = 0, b_K = n_cols guarantees exact disjoint coverage of all roots.
    """
    if num_shards < 1 or not (0 <= shard_id < num_shards):
        raise ValueError(f"Invalid shard {shard_id}/{num_shards}")
    def _b(i: int) -> int:
        if i <= 0:
            return 0
        if i >= num_shards:
            return n_cols
        val = int(round(n_cols * (1.0 - math.sqrt(1.0 - i / num_shards))))
        return max(0, min(n_cols, val))
    return _b(shard_id), _b(shard_id + 1)


def run_tropidist_lower(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    cutoff: int,
    threads: int = 1,
    time_limit_s: int = 600,
    tropidist_dir: Optional[Path] = None,
    stim_path: Optional[Path] = None,
    workdir: Optional[Path] = None,
    extra_config: str = "",
) -> Dict[str, Any]:
    """Run tropidist on H/L matrices (or Stim circuit) and return an integer-only threshold receipt."""
    t0 = time.time_ns()
    tdir = Path(tropidist_dir) if tropidist_dir else _default_tropidist_dir()
    if not (tdir / "cdist" / "__main__.py").is_file():
        return {
            "engine": "tropidist",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "error",
            "error": f"tropidist not found at {tdir}",
            "elapsed_ms": 0,
        }

    own_tmp = None
    if workdir is None:
        own_tmp = tempfile.mkdtemp(prefix="cd1_trop_")
        wd = Path(own_tmp)
    else:
        wd = Path(workdir)
        wd.mkdir(parents=True, exist_ok=True)

    try:
        rec_path = wd / "trop_rec.json"
        if stim_path is not None:
            cmd = [
                sys.executable, "-m", "cdist", str(stim_path),
                "--out", str(rec_path),
                "--threads", str(threads),
                "--time-limit", str(time_limit_s),
            ]
        else:
            h_path = wd / "H.mtx"
            l_path = wd / "L.mtx"
            write_mtx_files(n_det, n_obs, columns, h_path, l_path)
            cmd = [
                sys.executable, "-m", "cdist",
                "--matrices", str(h_path), str(l_path),
                "--out", str(rec_path),
                "--threads", str(threads),
                "--time-limit", str(time_limit_s),
            ]
        cfg = f"kmax={cutoff}"
        if extra_config:
            cfg = cfg + "," + extra_config
        cmd.extend(["--config", cfg])

        proc = subprocess.run(
            cmd,
            cwd=str(tdir),
            capture_output=True,
            text=True,
            timeout=max(60, int(time_limit_s) + 120),
        )
        elapsed_ms = (time.time_ns() - t0) // 1_000_000
        if not rec_path.is_file():
            return {
                "engine": "tropidist",
                "cutoff": int(cutoff),
                "completed": False,
                "decision": "error",
                "error": f"no output json (rc={proc.returncode}): {proc.stderr[-300:]}",
                "elapsed_ms": elapsed_ms,
            }

        raw = json.loads(rec_path.read_text(encoding="utf-8"))
        status = str(raw.get("status", "unknown"))
        lb = raw.get("lower_bound")
        ub = raw.get("upper_bound")
        wit = raw.get("witness")

        # Strict P7 rule: only completed exclusion proves no logical <= cutoff.
        if ub is not None and int(ub) <= int(cutoff):
            return {
                "engine": "tropidist",
                "cutoff": int(cutoff),
                "completed": True,
                "decision": "found_witness",
                "witness_weight": int(ub),
                "witness_dem_indices": sorted(int(i) for i in wit) if isinstance(wit, list) else [],
                "reported_lower_bound": int(lb) if lb is not None else None,
                "raw_status": status,
                "elapsed_ms": elapsed_ms,
            }
        if lb is not None and int(lb) > int(cutoff):
            return {
                "engine": "tropidist",
                "cutoff": int(cutoff),
                "completed": True,
                "decision": "excluded",
                "reported_lower_bound": int(lb),
                "reported_upper_bound": int(ub) if ub is not None else None,
                "raw_status": status,
                "elapsed_ms": elapsed_ms,
            }
        return {
            "engine": "tropidist",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "incomplete",
            "reported_lower_bound": int(lb) if lb is not None else None,
            "reported_upper_bound": int(ub) if ub is not None else None,
            "raw_status": status,
            "elapsed_ms": elapsed_ms,
        }
    except subprocess.TimeoutExpired:
        return {
            "engine": "tropidist",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "timeout",
            "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
        }
    finally:
        if own_tmp is not None:
            shutil.rmtree(own_tmp, ignore_errors=True)


def run_qedist_native(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    cutoff: int,
    seconds: int = 600,
    root_begin: int = 0,
    root_end: Optional[int] = None,
    node_cap: int = 10_000_000_000,
    workdir: Optional[Path] = None,
) -> Dict[str, Any]:
    """Run QEDist's native C++17 circuit fault-distance engine directly (supports sharded root range)."""
    t0 = time.time_ns()
    n_cols = len(columns)
    re = n_cols if root_end is None else int(root_end)
    rb = int(root_begin)
    if rb < 0 or re > n_cols or rb > re:
        raise ValueError(f"Invalid root range [{rb}, {re}) for n_cols={n_cols}")
    if rb == re:
        return {
            "engine": "qedist",
            "cutoff": int(cutoff),
            "root_begin": rb,
            "root_end": re,
            "completed": True,
            "decision": "excluded",
            "nodes_visited": 0,
            "elapsed_ms": 0,
        }

    own_tmp = None
    if workdir is None:
        own_tmp = tempfile.mkdtemp(prefix="cd1_qed_")
        wd = Path(own_tmp)
    else:
        wd = Path(workdir)
        wd.mkdir(parents=True, exist_ok=True)

    try:
        # Write QEDIST_CIRCUIT_V1 plain-text model matching cssdist/native_circuit/common.hpp
        model_txt = wd / "model.txt"
        lines = [f"QEDIST_CIRCUIT_V1 {n_cols} {n_det} {n_obs} 0"]
        det_rows: List[List[int]] = [[] for _ in range(n_det)]
        obs_rows: List[List[int]] = [[] for _ in range(n_obs)]
        for c_idx, (dets, o) in enumerate(columns):
            for d in dets:
                det_rows[int(d)].append(c_idx)
            for j in range(n_obs):
                if (int(o) >> j) & 1:
                    obs_rows[j].append(c_idx)
        for row in det_rows:
            row.sort()
            lines.append(f"{len(row)}" + ("" if not row else " " + " ".join(str(x) for x in row)))
        for row in obs_rows:
            row.sort()
            lines.append(f"{len(row)}" + ("" if not row else " " + " ".join(str(x) for x in row)))
        model_txt.write_text("\n".join(lines) + "\n", encoding="utf-8")

        # Prefer precompiled arch-specific qedist_exact binary (zero compile overhead!)
        env_bin = os.environ.get("CD1_QEDIST_BIN")
        binary: Optional[Path] = Path(env_bin) if env_bin else None
        if binary is None or not binary.is_file():
            arch = platform.machine().lower()
            cand_bin = Path(
                "/cluster/work/cd1-ftqc-distance/ext-arm64/bin/qedist_exact"
                if arch in ("aarch64", "arm64")
                else "/cluster/work/cd1-ftqc-distance/ext-x86_64/bin/qedist_exact"
            )
            if cand_bin.is_file():
                binary = cand_bin
        if binary is None or not binary.is_file():
            # Fallback: compile native_circuit/exact.cpp on the fly into cache
            cache_dir = Path(os.environ.get("CD1_QEDIST_CACHE", str(wd / "cache")))
            cache_dir.mkdir(parents=True, exist_ok=True)
            binary = cache_dir / "qedist_exact"
            if not binary.is_file():
                import cssdist
                src_cpp = Path(cssdist.__file__).resolve().parent / "native_circuit" / "exact.cpp"
                subprocess.run(
                    ["g++", "-O3", "-march=x86-64-v3", "-std=c++17", str(src_cpp), "-o", str(binary)],
                    check=True,
                    capture_output=True,
                    text=True,
                )

        cmd = [
            str(binary),
            str(model_txt),
            str(int(cutoff)),
            str(max(1, int(seconds))),
            str(int(node_cap)),
            "weighted=on",
            "neutral=off",
            "even-repairs=4",
            "repair-depth=8",
            f"root-begin={rb}",
            f"root-end={re}",
        ]
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=max(60, int(seconds) + 60),
        )
        elapsed_ms = (time.time_ns() - t0) // 1_000_000

        witnesses: List[List[int]] = []
        terminal: Optional[Dict[str, Any]] = None
        for line in proc.stdout.splitlines():
            line = line.strip()
            if not line.startswith("{"):
                continue
            try:
                ev = json.loads(line)
            except json.JSONDecodeError:
                continue
            if ev.get("event") == "witness":
                sup = [int(x) for x in ev.get("support", [])]
                witnesses.append(sorted(sup))
            elif ev.get("event") in ("done", "result", "complete", "summary", "stopped", "timeout", "limit") or "roots_completed" in ev:
                terminal = ev

        if witnesses:
            witnesses.sort(key=lambda w: (len(w), w))
            best = witnesses[0]
            ok, msg, _ = replay_referee_dem(columns, n_det, n_obs, best)
            if not ok:
                return {
                    "engine": "qedist",
                    "cutoff": int(cutoff),
                    "root_begin": rb,
                    "root_end": re,
                    "completed": False,
                    "decision": "error",
                    "error": f"QEDist witness failed replay: {msg}",
                    "elapsed_ms": elapsed_ms,
                }
            return {
                "engine": "qedist",
                "cutoff": int(cutoff),
                "root_begin": rb,
                "root_end": re,
                "completed": True,
                "decision": "found_witness",
                "witness_weight": len(best),
                "witness_dem_indices": best,
                "nodes_visited": int(terminal.get("nodes", 0)) if terminal else 0,
                "elapsed_ms": elapsed_ms,
            }

        expected_roots = re - rb
        if (
            proc.returncode == 0
            and terminal is not None
            and terminal.get("timedout") is not True
            and terminal.get("node_limit") is not True
            and terminal.get("interrupted") is not True
            and int(terminal.get("roots_completed", -1)) == expected_roots
        ):
            return {
                "engine": "qedist",
                "cutoff": int(cutoff),
                "root_begin": rb,
                "root_end": re,
                "completed": True,
                "decision": "excluded",
                "nodes_visited": int(terminal.get("nodes", 0)),
                "roots_completed": expected_roots,
                "elapsed_ms": elapsed_ms,
            }

        return {
            "engine": "qedist",
            "cutoff": int(cutoff),
            "root_begin": rb,
            "root_end": re,
            "completed": False,
            "decision": "incomplete",
            "rc": proc.returncode,
            "nodes_visited": int(terminal.get("nodes", 0)) if terminal else 0,
            "stderr_tail": proc.stderr[-300:],
            "elapsed_ms": elapsed_ms,
        }
    except subprocess.TimeoutExpired:
        return {
            "engine": "qedist",
            "cutoff": int(cutoff),
            "root_begin": rb,
            "root_end": re,
            "completed": False,
            "decision": "timeout",
            "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
        }
    except Exception as exc:
        return {
            "engine": "qedist",
            "cutoff": int(cutoff),
            "root_begin": rb,
            "root_end": re,
            "completed": False,
            "decision": "error",
            "error": str(exc)[:300],
            "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
        }
    finally:
        if own_tmp is not None:
            shutil.rmtree(own_tmp, ignore_errors=True)


def run_sat_lrat_lower(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    cutoff: int,
    timeout_s: int = 600,
) -> Dict[str, Any]:
    """Run BootLoops ftqc_codes SAT+LRAT exact exclusion through `cutoff`."""
    t0 = time.time_ns()
    try:
        from ftqc_codes import cnf, sat
    except ImportError as exc:
        return {
            "engine": "sat_lrat",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "error",
            "error": f"ftqc_codes unavailable: {exc}",
            "elapsed_ms": 0,
        }

    n_cols = len(columns)
    det_rows: List[int] = [0] * n_det
    obs_rows: List[int] = [0] * n_obs
    for c_idx, (dets, o) in enumerate(columns):
        bit = 1 << c_idx
        for d in dets:
            det_rows[int(d)] ^= bit
        for j in range(n_obs):
            if (int(o) >> j) & 1:
                obs_rows[j] ^= bit
    P = [r for r in det_rows if r]
    D = [r for r in obs_rows if r]
    if not D:
        return {
            "engine": "sat_lrat",
            "cutoff": int(cutoff),
            "completed": True,
            "decision": "excluded",
            "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
        }

    own_tmp = tempfile.mkdtemp(prefix="cd1_sat_")
    try:
        f = cnf.Formula(n_cols, P, D, int(cutoff))
        out = sat.solve(f, own_tmp, f"cd1_le{int(cutoff)}", timeout_s)
        status = out[0]
        elapsed_ms = (time.time_ns() - t0) // 1_000_000
        if status == "unsat":
            return {
                "engine": "sat_lrat",
                "cutoff": int(cutoff),
                "completed": True,
                "decision": "excluded",
                "lrat_verified": True,
                "elapsed_ms": elapsed_ms,
            }
        if status == "sat":
            vec = int(out[1])
            wit = [i for i in range(n_cols) if (vec >> i) & 1]
            ok, msg, _ = replay_referee_dem(columns, n_det, n_obs, wit)
            if not ok:
                return {
                    "engine": "sat_lrat",
                    "cutoff": int(cutoff),
                    "completed": False,
                    "decision": "error",
                    "error": f"SAT witness failed replay: {msg}",
                    "elapsed_ms": elapsed_ms,
                }
            return {
                "engine": "sat_lrat",
                "cutoff": int(cutoff),
                "completed": True,
                "decision": "found_witness",
                "witness_weight": len(wit),
                "witness_dem_indices": wit,
                "elapsed_ms": elapsed_ms,
            }
        return {
            "engine": "sat_lrat",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "incomplete",
            "raw_status": str(status),
            "reason": str(out[1]) if len(out) > 1 else "",
            "elapsed_ms": elapsed_ms,
        }
    except Exception as exc:
        return {
            "engine": "sat_lrat",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "error",
            "error": str(exc)[:300],
            "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
        }
    finally:
        shutil.rmtree(own_tmp, ignore_errors=True)


def run_highs_lower(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    cutoff: int,
    time_limit_s: int = 300,
) -> Dict[str, Any]:
    """Exact binary MILP lower-bound check via HiGHS (zero floats in receipt)."""
    t0 = time.time_ns()
    try:
        import highspy
    except ImportError as exc:
        return {
            "engine": "highs",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "error",
            "error": f"highspy missing: {exc}",
            "elapsed_ms": 0,
        }

    n_cols = len(columns)
    det_rows: List[List[int]] = [[] for _ in range(n_det)]
    obs_rows: List[List[int]] = [[] for _ in range(n_obs)]
    for c_idx, (dets, o) in enumerate(columns):
        for d in dets:
            det_rows[int(d)].append(c_idx)
        for j in range(n_obs):
            if (int(o) >> j) & 1:
                obs_rows[j].append(c_idx)

    active_obs = [r for r in obs_rows if r]
    if not active_obs:
        return {"engine": "highs", "cutoff": int(cutoff), "completed": True, "decision": "excluded", "elapsed_ms": 0}

    # Test each logical observable bit j: min sum x_c s.t. H x = 2 y, l_j^T x = 2 z + 1
    best_wit: Optional[List[int]] = None
    all_excluded = True
    for o_row in active_obs:
        remaining_s = max(1.0, float(time_limit_s) - (time.time_ns() - t0) / 1e9)
        h = highspy.Highs()
        h.silent()
        h.setOptionValue("time_limit", remaining_s)
        h.setOptionValue("mip_abs_gap", 0.0)
        h.setOptionValue("mip_rel_gap", 0.0)
        h.setOptionValue("threads", int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))

        # Binary variables x_0..x_{n_cols-1}
        x_vars = [h.addVariable(lb=0.0, ub=1.0, obj=1.0, type=highspy.HighsVarType.kInteger) for _ in range(n_cols)]
        # Parity constraints on detectors
        for row in det_rows:
            if not row:
                continue
            y = h.addVariable(lb=0.0, ub=float(len(row) // 2), obj=0.0, type=highspy.HighsVarType.kInteger)
            h.addConstr(sum(x_vars[c] for c in row) - 2 * y == 0)
        # Odd parity on this observable bit
        z = h.addVariable(lb=0.0, ub=float((len(o_row) - 1) // 2), obj=0.0, type=highspy.HighsVarType.kInteger)
        h.addConstr(sum(x_vars[c] for c in o_row) - 2 * z == 1)
        # Cutoff constraint: sum x <= cutoff
        h.addConstr(sum(x_vars) <= cutoff)

        h.run()
        ms = h.getModelStatus()
        if ms == highspy.HighsModelStatus.kOptimal:
            sol = h.getSolution().col_value
            wit = [c for c in range(n_cols) if sol[c] > 0.5]
            ok, msg, _ = replay_referee_dem(columns, n_det, n_obs, wit)
            if ok and (best_wit is None or len(wit) < len(best_wit)):
                best_wit = wit
            all_excluded = False
            break
        elif ms == highspy.HighsModelStatus.kInfeasible:
            continue
        else:
            all_excluded = False
            return {
                "engine": "highs",
                "cutoff": int(cutoff),
                "completed": False,
                "decision": "incomplete",
                "raw_status": str(ms),
                "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
            }

    elapsed_ms = (time.time_ns() - t0) // 1_000_000
    if best_wit is not None:
        return {
            "engine": "highs",
            "cutoff": int(cutoff),
            "completed": True,
            "decision": "found_witness",
            "witness_weight": len(best_wit),
            "witness_dem_indices": best_wit,
            "elapsed_ms": elapsed_ms,
        }
    return {
        "engine": "highs",
        "cutoff": int(cutoff),
        "completed": all_excluded,
        "decision": "excluded" if all_excluded else "incomplete",
        "elapsed_ms": elapsed_ms,
    }


def run_gurobi_lower(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    cutoff: int,
    time_limit_s: int = 300,
) -> Dict[str, Any]:
    """Exact binary MILP via Gurobi (STRICT HOST GATE: Cannon or origami-vm ONLY)."""
    t0 = time.time_ns()
    allowed, reason = _check_gurobi_host_allowed()
    if not allowed:
        return {
            "engine": "gurobi",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "error",
            "error": reason,
            "elapsed_ms": 0,
        }
    try:
        import gurobipy as gp
        from gurobipy import GRB
    except ImportError as exc:
        return {
            "engine": "gurobi",
            "cutoff": int(cutoff),
            "completed": False,
            "decision": "error",
            "error": f"gurobipy missing: {exc}",
            "elapsed_ms": 0,
        }

    n_cols = len(columns)
    det_rows: List[List[int]] = [[] for _ in range(n_det)]
    obs_rows: List[List[int]] = [[] for _ in range(n_obs)]
    for c_idx, (dets, o) in enumerate(columns):
        for d in dets:
            det_rows[int(d)].append(c_idx)
        for j in range(n_obs):
            if (int(o) >> j) & 1:
                obs_rows[j].append(c_idx)

    active_obs = [r for r in obs_rows if r]
    if not active_obs:
        return {"engine": "gurobi", "cutoff": int(cutoff), "completed": True, "decision": "excluded", "elapsed_ms": 0}

    threads = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    for o_row in active_obs:
        remaining_s = max(1.0, float(time_limit_s) - (time.time_ns() - t0) / 1e9)
        try:
            m = gp.Model("cd1_dist")
            m.setParam("OutputFlag", 0)
            m.setParam("Threads", threads)
            m.setParam("TimeLimit", remaining_s)
            m.setParam("MIPGap", 0.0)
            m.setParam("MIPGapAbs", 0.0)
            x = m.addVars(n_cols, vtype=GRB.BINARY, name="x")
            m.setObjective(gp.quicksum(x[i] for i in range(n_cols)), GRB.MINIMIZE)
            for ri, row in enumerate(det_rows):
                if not row:
                    continue
                y = m.addVar(lb=0, ub=len(row) // 2, vtype=GRB.INTEGER, name=f"y_{ri}")
                m.addConstr(gp.quicksum(x[c] for c in row) - 2 * y == 0)
            z = m.addVar(lb=0, ub=(len(o_row) - 1) // 2, vtype=GRB.INTEGER, name="z")
            m.addConstr(gp.quicksum(x[c] for c in o_row) - 2 * z == 1)
            m.addConstr(gp.quicksum(x[i] for i in range(n_cols)) <= cutoff)
            m.optimize()
            st = int(m.Status)
            if st == GRB.OPTIMAL:
                wit = [i for i in range(n_cols) if x[i].X > 0.5]
                ok, msg, _ = replay_referee_dem(columns, n_det, n_obs, wit)
                if not ok:
                    return {
                        "engine": "gurobi",
                        "cutoff": int(cutoff),
                        "completed": False,
                        "decision": "error",
                        "error": f"Gurobi witness failed replay: {msg}",
                        "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
                    }
                return {
                    "engine": "gurobi",
                    "cutoff": int(cutoff),
                    "completed": True,
                    "decision": "found_witness",
                    "witness_weight": len(wit),
                    "witness_dem_indices": wit,
                    "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
                }
            elif st == GRB.INFEASIBLE:
                continue
            else:
                return {
                    "engine": "gurobi",
                    "cutoff": int(cutoff),
                    "completed": False,
                    "decision": "incomplete",
                    "raw_status": st,
                    "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
                }
        except Exception as exc:
            # License error or solver failure -> failed task, NEVER a result.
            return {
                "engine": "gurobi",
                "cutoff": int(cutoff),
                "completed": False,
                "decision": "error",
                "error": str(exc)[:300],
                "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
            }

    return {
        "engine": "gurobi",
        "cutoff": int(cutoff),
        "completed": True,
        "decision": "excluded",
        "elapsed_ms": (time.time_ns() - t0) // 1_000_000,
    }
