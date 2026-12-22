"""Extractor-as-data loader and validator for cyclic HGP codes (item 1).

Strictly zero IEEE-754 floats and zero `ast.Div` (`/`).
Consumes derived JSON specs (`nodes`, `edges`, `T`, `cycle_edge_lists`, `pcm_txt`,
`source_pickle_sha256`) and optional derived measurement schedules (`data = [data_times,
bell_prep_time, T]`) without importing pickles or private extractor scripts.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any


class HgpSpecError(ValueError):
    """Raised when a derived HGP extractor spec or schedule JSON is malformed."""


def _reject_float(tok: str) -> Any:
    raise HgpSpecError(f"IEEE-754 float literal forbidden in HGP spec: {tok!r}")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_hgp_extractor_spec(path: str | Path) -> dict[str, Any]:
    """Load and validate a derived HGP extractor spec JSON (strict zero-float)."""
    p = Path(path)
    raw = p.read_text(encoding="utf-8")
    obj = json.loads(raw, parse_float=_reject_float)
    if not isinstance(obj, dict):
        raise HgpSpecError(f"Expected JSON object in {p}")
    req = ("code_id", "n", "nodes", "edges", "T", "cycle_edge_lists", "pcm_txt", "source_pickle_sha256")
    for k in req:
        if k not in obj:
            raise HgpSpecError(f"Missing required field {k!r} in {p}")

    n_val = int(obj["n"])
    nodes = [int(x) for x in obj["nodes"]]
    if len(nodes) != n_val or sorted(nodes) != list(range(n_val)):
        raise HgpSpecError(f"nodes must be 0..{n_val - 1} in {p}")

    edges_raw = obj["edges"]
    if not isinstance(edges_raw, list) or not edges_raw:
        raise HgpSpecError(f"edges must be a non-empty list in {p}")
    edges: list[tuple[int, int]] = []
    for i, e in enumerate(edges_raw):
        u, v = int(e["u"]), int(e["v"])
        idx = int(e["index"])
        if idx != i:
            raise HgpSpecError(f"edge index {idx} != {i} in {p}")
        if not (0 <= u < n_val and 0 <= v < n_val and u != v):
            raise HgpSpecError(f"invalid edge ({u}, {v}) in {p}")
        edges.append((u, v))

    t_mat = [[int(x) for x in row] for row in obj["T"]]
    if not t_mat or any(len(row) != len(edges) for row in t_mat):
        raise HgpSpecError(f"T matrix shape must be (k_c, |E|={len(edges)}) in {p}")

    cycles = [[int(x) for x in cyc] for cyc in obj["cycle_edge_lists"]]
    if any(idx < 0 or idx >= len(edges) for cyc in cycles for idx in cyc):
        raise HgpSpecError(f"cycle_edge_lists references out-of-range edge in {p}")

    pcm_rows = [
        "".join(str(int(x)) for x in r) if isinstance(r, list) else str(r).strip()
        for r in obj["pcm_txt"]
    ]
    if len(pcm_rows) != n_val or any(len(r) != n_val or set(r) - {"0", "1"} for r in pcm_rows):
        raise HgpSpecError(f"pcm_txt must be {n_val} binary rows of length {n_val} in {p}")

    src_sha = str(obj["source_pickle_sha256"]).lower()
    if len(src_sha) != 64 or any(c not in "0123456789abcdef" for c in src_sha):
        raise HgpSpecError(f"Invalid source_pickle_sha256 in {p}")

    return {
        "code_id": str(obj["code_id"]),
        "spec_file_sha256": _sha256_file(p),
        "source_pickle_sha256": src_sha,
        "n_c": n_val,
        "k_c": len(t_mat),
        "n_data": 2 * n_val * n_val,
        "nodes": nodes,
        "edges": edges,
        "T": t_mat,
        "t_support_rows": [[c for c, val in enumerate(row) if val & 1] for row in t_mat],
        "cycle_edge_lists": cycles,
        "pcm_rows": pcm_rows,
    }


def load_measurement_schedule(path: str | Path) -> dict[str, Any]:
    """Load and validate a derived measurement schedule JSON (`data = [data_times, bell_prep_time, T]`)."""
    p = Path(path)
    raw = p.read_text(encoding="utf-8")
    obj = json.loads(raw, parse_float=_reject_float)
    if not isinstance(obj, dict) or "data" not in obj or "sha256" not in obj:
        raise HgpSpecError(f"Expected dict with data and sha256 in {p}")
    data = obj["data"]
    if not isinstance(data, list) or len(data) != 3:
        raise HgpSpecError(f"schedule data must be 3-list [data_times, bell_prep_time, T] in {p}")
    data_times, bell_prep, t_steps = data[0], data[1], int(data[2])
    if not isinstance(data_times, list) or not isinstance(bell_prep, list):
        raise HgpSpecError(f"data_times and bell_prep_time must be lists in {p}")
    if len(data_times) != len(bell_prep):
        raise HgpSpecError(f"data_times len {len(data_times)} != bell_prep_time len {len(bell_prep)}")
    if t_steps <= 0:
        raise HgpSpecError(f"T must be > 0, got {t_steps}")

    bell_count = 0
    for i, (dt_row, bp) in enumerate(zip(data_times, bell_prep)):
        if len(dt_row) not in (1, 2):
            raise HgpSpecError(f"check {i} has {len(dt_row)} halves (expected 1 or 2)")
        if len(dt_row) == 2:
            bell_count += 1
            if bp is None:
                raise HgpSpecError(f"Bell check {i} missing bell_prep_time")
        elif bp is not None:
            raise HgpSpecError(f"Non-Bell check {i} has bell_prep_time={bp!r}")
        for half in dt_row:
            for tick in half:
                tv = int(tick)
                if tv < 0 or tv >= t_steps:
                    raise HgpSpecError(f"check {i} tick {tv} out of range 0..{t_steps - 1}")

    return {
        "file_name": str(obj.get("file", p.name)),
        "schedule_file_sha256": _sha256_file(p),
        "source_pickle_sha256": str(obj["sha256"]).lower(),
        "n_checks": len(data_times),
        "bell_split_count": bell_count,
        "cnot_ticks": t_steps,
        "data_times": data_times,
        "bell_prep_time": bell_prep,
    }


def verify_spec_topology(spec: dict[str, Any]) -> dict[str, Any]:
    """Check graph degrees, edge connectivity (BFS), and check counts using pure stdlib."""
    n_c = int(spec["n_c"])
    edges = spec["edges"]
    adj: list[set[int]] = [set() for _ in range(n_c)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    # BFS connectivity check
    seen = {0}
    queue = [0]
    while queue:
        cur = queue.pop()
        for nb in adj[cur]:
            if nb not in seen:
                seen.add(nb)
                queue.append(nb)
    degs = sorted(len(a) for a in adj)
    return {
        "code_id": spec["code_id"],
        "n_c": n_c,
        "k_c": int(spec["k_c"]),
        "n_vertices": n_c,
        "n_edges": len(edges),
        "connected": len(seen) == n_c,
        "min_deg": degs[0] if degs else 0,
        "max_deg": degs[-1] if degs else 0,
        "n_cycles_listed": len(spec["cycle_edge_lists"]),
        "t_rows_nonempty": all(bool(r) for r in spec["t_support_rows"]),
    }


def build_extractor_from_spec(
    spec_path: str | Path,
    *,
    keep_info_z_coupler: bool = True,
) -> tuple[Any, dict[str, Any]]:
    """Load a derived extractor spec JSON and build an exact Table-6-matching FullExtractor."""
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.codes import build_cyclic_hgp
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.extractor_builder import build_full_extractor

    spec = load_hgp_extractor_spec(spec_path)
    code = build_cyclic_hgp(spec["code_id"])
    cycle_masks: list[int] = []
    for cyc in spec["cycle_edge_lists"]:
        mask = 0
        for ei in cyc:
            mask |= 1 << int(ei)
        cycle_masks.append(mask)
    t_masks: list[int] = []
    for row in spec["t_support_rows"]:
        mask = 0
        for ei in row:
            mask |= 1 << int(ei)
        t_masks.append(mask)
    ext = build_full_extractor(
        code,
        edges=spec["edges"],
        cycles_override=cycle_masks,
        t_paths_override=t_masks,
        keep_info_z_coupler=keep_info_z_coupler,
    )
    return ext, spec
