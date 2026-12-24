"""Pure-stdlib circuit and DEM structural diff tool (item 2).

Strictly zero IEEE-754 floats and zero `ast.Div` (`/`).
Compares two Stim circuits (qubits by role, detectors, observables, gate counts,
ticks, CNOT layers, idle locations) or a topology degree histogram against Table 6,
and parses RELAY_EXACT_V1 / HGP1_DEM_V1 headers and degree statistics.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
from typing import Any


_TWO_Q_GATES = {"CX", "CNOT", "CY", "CZ", "SWAP", "ISWAP", "CXSWAP"}
_SINGLE_Q_NOISE = {"DEPOLARIZE1", "X_ERROR", "Y_ERROR", "Z_ERROR"}
_TWO_Q_NOISE = {"DEPOLARIZE2"}


def _parse_targets_qubits(tokens: list[str]) -> list[int]:
    out: list[int] = []
    for tok in tokens:
        if tok == "*" or tok.startswith("rec[") or tok.startswith("!"):
            continue
        if tok[0] in "XYZ" and tok[1:].isdigit():
            out.append(int(tok[1:]))
        elif tok.isdigit():
            out.append(int(tok))
    return out


def summarize_stim_circuit_text(
    stim_text: str,
    *,
    role_ranges: dict[str, tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Summarize a flattened Stim circuit text purely via stdlib (zero float)."""
    gate_counts: Counter[str] = Counter()
    max_q = -1
    num_det = 0
    num_obs = 0
    num_ticks = 0
    cnot_ticks = 0
    idle_noise_locs = 0
    cz_count = 0
    cx_count = 0
    cy_count = 0
    tick_has_2q = False
    qubits_seen: set[int] = set()

    for raw in stim_text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if line.startswith("REPEAT "):
            raise ValueError("summarize_stim_circuit_text expects flattened Stim circuit (no REPEAT)")
        # Split gate name (strip optional parenthesized args)
        head_end = line.find("(")
        sp_end = line.find(" ")
        if head_end != -1 and (sp_end == -1 or head_end < sp_end):
            gate = line[:head_end].strip()
            close = line.find(")", head_end)
            rest = line[close + 1 :].strip().split() if close != -1 else []
        elif sp_end != -1:
            gate = line[:sp_end].strip()
            rest = line[sp_end + 1 :].strip().split()
        else:
            gate = line
            rest = []

        if gate == "TICK":
            num_ticks += 1
            if tick_has_2q:
                cnot_ticks += 1
            tick_has_2q = False
            continue
        if gate == "DETECTOR":
            num_det += 1
            continue
        if gate == "OBSERVABLE_INCLUDE":
            if head_end != -1:
                close = line.find(")", head_end)
                oid = int(line[head_end + 1 : close].strip())
                if oid + 1 > num_obs:
                    num_obs = oid + 1
            continue
        if gate in ("SHIFT_COORDS", "QUBIT_COORDS"):
            continue

        qs = _parse_targets_qubits(rest)
        if qs:
            local_max = max(qs)
            if local_max > max_q:
                max_q = local_max
            qubits_seen.update(qs)

        if gate in _TWO_Q_GATES:
            n_pairs = len(qs) >> 1
            gate_counts[gate] += n_pairs
            tick_has_2q = True
            if gate in ("CX", "CNOT"):
                cx_count += n_pairs
            elif gate == "CY":
                cy_count += n_pairs
            elif gate == "CZ":
                cz_count += n_pairs
        elif gate == "DEPOLARIZE1":
            gate_counts[gate] += len(qs)
            idle_noise_locs += len(qs)
        elif gate in _SINGLE_Q_NOISE:
            gate_counts[gate] += len(qs)
        elif gate in _TWO_Q_NOISE:
            gate_counts[gate] += len(qs) >> 1
        elif gate == "MPP":
            gate_counts[gate] += 1
        else:
            gate_counts[gate] += len(qs) if qs else 1

    if tick_has_2q:
        cnot_ticks += 1

    by_role: dict[str, int] = {}
    if role_ranges:
        for role, (lo, hi) in sorted(role_ranges.items()):
            by_role[role] = sum(1 for q in qubits_seen if lo <= q < hi)

    return {
        "num_qubits": max_q + 1 if max_q >= 0 else 0,
        "num_qubits_touched": len(qubits_seen),
        "qubits_by_role": by_role,
        "num_detectors": num_det,
        "num_observables": num_obs,
        "num_ticks": num_ticks,
        "twoq_ticks": cnot_ticks,
        "cx_gates": cx_count,
        "cy_gates": cy_count,
        "cz_gates": cz_count,
        "depolarize1_locs": idle_noise_locs,
        "gate_counts": dict(sorted(gate_counts.items())),
    }


def summarize_dem_problem(path: str | Path) -> dict[str, Any]:
    """Summarize a RELAY_EXACT_V1 or HGP1_DEM_V1 problem file purely via stdlib."""
    p = Path(path)
    with p.open("r", encoding="utf-8", buffering=1 << 20) as fh:
        hdr = fh.readline().split()
        if not hdr:
            raise ValueError(f"Empty DEM file: {p}")
        fmt = hdr[0]
        if fmt == "RELAY_EXACT_V1":
            m, n, k_obs = int(hdr[1]), int(hdr[2]), int(hdr[3])
            row_deg = [0] * m
            max_col = 0
            nnz = 0
            for j in range(n):
                toks = fh.readline().split()
                kd = int(toks[3])
                if kd > max_col:
                    max_col = kd
                nnz += kd
                for t in range(kd):
                    row_deg[int(toks[4 + t])] += 1
        elif fmt == "HGP1_DEM_V1":
            m, k_obs, n = int(hdr[1]), int(hdr[2]), int(hdr[3])
            row_deg = [0] * m
            max_col = 0
            nnz = 0
            for j in range(n):
                toks = fh.readline().split()
                kd = int(toks[1])
                if kd > max_col:
                    max_col = kd
                nnz += kd
                for t in range(kd):
                    row_deg[int(toks[2 + t])] += 1
        else:
            raise ValueError(f"Unknown DEM format {fmt!r} in {p}")
    return {
        "format": fmt,
        "file": p.name,
        "num_checks": m,
        "num_mechanisms": n,
        "num_observables": k_obs,
        "nnz_det": nnz,
        "max_check_deg": max(row_deg) if row_deg else 0,
        "max_col_deg": max_col,
    }


def diff_circuit_reports(
    a: dict[str, Any],
    b: dict[str, Any],
    *,
    label_a: str = "A",
    label_b: str = "B",
) -> dict[str, Any]:
    """Compare two circuit summary dicts and return exact integer deltas."""
    fields = (
        "num_qubits",
        "num_detectors",
        "num_observables",
        "num_ticks",
        "twoq_ticks",
        "cx_gates",
        "cy_gates",
        "cz_gates",
        "depolarize1_locs",
    )
    deltas: dict[str, int] = {}
    diffs: list[str] = []
    for k in fields:
        va, vb = int(a.get(k, 0)), int(b.get(k, 0))
        deltas[k] = vb - va
        if va != vb:
            diffs.append(f"{k}: {label_a}={va} vs {label_b}={vb} (delta={vb - va:+d})")
    role_deltas: dict[str, int] = {}
    all_roles = sorted(set(a.get("qubits_by_role") or {}) | set(b.get("qubits_by_role") or {}))
    for r in all_roles:
        va = int((a.get("qubits_by_role") or {}).get(r, 0))
        vb = int((b.get("qubits_by_role") or {}).get(r, 0))
        role_deltas[r] = vb - va
        if va != vb:
            diffs.append(f"role.{r}: {label_a}={va} vs {label_b}={vb} (delta={vb - va:+d})")
    return {
        "label_a": label_a,
        "label_b": label_b,
        "identical": len(diffs) == 0,
        "deltas_b_minus_a": deltas,
        "role_deltas_b_minus_a": role_deltas,
        "differences": diffs,
    }


def diff_topology_vs_table6(
    degree_hist: dict[int, int],
    n_tot: int,
    table6_degrees: dict[int, int],
    table1_ntot: int,
) -> dict[str, Any]:
    """Compare a built extractor degree histogram and n_tot against published Table 6."""
    all_degs = sorted(set(int(k) for k in degree_hist) | set(int(k) for k in table6_degrees))
    deg_deltas: dict[str, int] = {}
    diffs: list[str] = []
    if int(n_tot) != int(table1_ntot):
        diffs.append(f"n_tot: built={n_tot} vs table6={table1_ntot} (delta={n_tot - table1_ntot:+d})")
    for d in all_degs:
        vb = int(degree_hist.get(d, 0))
        vt = int(table6_degrees.get(d, 0))
        deg_deltas[str(d)] = vb - vt
        if vb != vt:
            diffs.append(f"deg[{d}]: built={vb} vs table6={vt} (delta={vb - vt:+d})")
    return {
        "identical": len(diffs) == 0,
        "n_tot_built": int(n_tot),
        "n_tot_table6": int(table1_ntot),
        "n_tot_delta": int(n_tot) - int(table1_ntot),
        "degree_deltas": deg_deltas,
        "differences": diffs,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="ftqc_cards.uhr.circuit_diff")
    ap.add_argument("a", type=Path)
    ap.add_argument("b", type=Path)
    ap.add_argument("--mode", choices=("stim", "dem"), default="stim")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    if args.mode == "stim":
        ra = summarize_stim_circuit_text(args.a.read_text(encoding="utf-8"))
        rb = summarize_stim_circuit_text(args.b.read_text(encoding="utf-8"))
        rep = {"a": ra, "b": rb, "diff": diff_circuit_reports(ra, rb, label_a=args.a.name, label_b=args.b.name)}
    else:
        ra = summarize_dem_problem(args.a)
        rb = summarize_dem_problem(args.b)
        diffs = [f"{k}: {ra[k]} vs {rb[k]}" for k in ("num_checks", "num_mechanisms", "num_observables", "max_check_deg", "max_col_deg") if ra[k] != rb[k]]
        rep = {"a": ra, "b": rb, "identical": not diffs, "differences": diffs}
    txt = json.dumps(rep, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(txt, encoding="utf-8")
    else:
        print(txt, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
