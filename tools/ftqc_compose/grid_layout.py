"""Planar Z^2 floorplan and surgery/factory routing validation for 2D-Grid macro-boxes.

Closes the 2D-Grid locality loophole where macro-box schedules could declare empty
`grid.couplings` or arbitrary qubit intervals without embedding patches, factories, and
surgery/distillation buses onto disjoint regions of a rows x cols 2D lattice.

Zero IEEE-754 floats; integer and Fraction arithmetic only.
"""

from __future__ import annotations

from typing import Any


def _pos_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"INVALID-GRID-FLOORPLAN: {where}: expected positive int, got {val!r}")
    return val


def _nonneg_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"INVALID-GRID-FLOORPLAN: {where}: expected nonnegative int, got {val!r}")
    return val


def _manhattan(a: tuple[int, int], b: tuple[int, int]) -> int:
    return abs(a[0] - b[0]) + abs(a[1] - b[1])


def _rects_overlap(r1: tuple[int, int, int, int], r2: tuple[int, int, int, int]) -> bool:
    return not (r1[2] <= r2[0] or r2[2] <= r1[0] or r1[3] <= r2[1] or r2[3] <= r1[1])


def _rects_adjacent_manhattan1(r1: tuple[int, int, int, int], r2: tuple[int, int, int, int]) -> bool:
    """Return True if two disjoint axis-aligned integer rectangles share a Manhattan-distance-1 boundary edge."""
    if _rects_overlap(r1, r2):
        return False
    # Horizontal touch: vertical sides share a row interval and cols touch
    if (r1[2] == r2[0] or r2[2] == r1[0]) and min(r1[3], r2[3]) > max(r1[1], r2[1]):
        return True
    # Vertical touch: horizontal sides share a col interval and rows touch
    if (r1[3] == r2[1] or r2[3] == r1[1]) and min(r1[2], r2[2]) > max(r1[0], r2[0]):
        return True
    return False


def validate_grid_floorplan(
    sched: dict[str, Any],
    sched_info: dict[str, Any],
    *,
    strict: bool = True,
) -> dict[str, Any]:
    """Validate Z^2 grid couplings and disjoint per-tick-band planar floorplan for 2D-Grid schedules."""
    grid = sched.get("grid")
    if not isinstance(grid, dict) or "rows" not in grid or "cols" not in grid:
        raise ValueError("INVALID-GRID-FLOORPLAN: 2D-Grid macro-boxes requires schedule.grid {rows, cols, couplings}")
    rows = _pos_int(grid["rows"], "grid.rows")
    cols = _pos_int(grid["cols"], "grid.cols")
    q_peak = int(sched_info["Q_peak"])
    d_ticks = int(sched_info["D_ticks"])
    if rows * cols < q_peak:
        raise ValueError(f"INVALID-GRID-FLOORPLAN: {rows}x{cols} site count < Q_peak={q_peak}")

    couplings = grid.get("couplings")
    if not isinstance(couplings, list):
        raise ValueError("INVALID-GRID-FLOORPLAN: grid.couplings must be a list")
    if strict and q_peak >= 2 and len(couplings) == 0:
        raise ValueError("INVALID-GRID-FLOORPLAN: 2D-Grid schedule has empty grid.couplings")
    for idx, edge in enumerate(couplings):
        if (
            not isinstance(edge, list)
            or len(edge) != 2
            or any(not isinstance(pt, list) or len(pt) != 2 for pt in edge)
        ):
            raise ValueError(f"INVALID-GRID-FLOORPLAN: grid.couplings[{idx}] must be [[r1,c1],[r2,c2]]")
        (r1, c1), (r2, c2) = edge[0], edge[1]
        if any(type(x) is not int for x in (r1, c1, r2, c2)):
            raise ValueError(f"INVALID-GRID-FLOORPLAN: grid.couplings[{idx}] coordinates must be integers")
        if not (0 <= r1 < rows and 0 <= c1 < cols and 0 <= r2 < rows and 0 <= c2 < cols):
            raise ValueError(f"INVALID-GRID-FLOORPLAN: grid.couplings[{idx}] out of bounds")
        if _manhattan((r1, c1), (r2, c2)) != 1:
            raise ValueError(f"INVALID-GRID-FLOORPLAN: non-adjacent coupling {(r1, c1)} <-> {(r2, c2)}")

    fp = sched.get("grid_floorplan")
    if fp is None:
        if strict:
            raise ValueError("INVALID-GRID-FLOORPLAN: 2D-Grid competition schedule requires schedule.grid_floorplan")
        return {"validated": False, "reason": "legacy-no-floorplan"}

    if not isinstance(fp, dict):
        raise ValueError("INVALID-GRID-FLOORPLAN: schedule.grid_floorplan must be a dict")
    fp_rows = _pos_int(fp.get("rows", rows), "grid_floorplan.rows")
    fp_cols = _pos_int(fp.get("cols", cols), "grid_floorplan.cols")
    if fp_rows != rows or fp_cols != cols:
        raise ValueError("INVALID-GRID-FLOORPLAN: grid_floorplan dimensions != schedule.grid dimensions")

    bands = fp.get("tick_bands")
    if not isinstance(bands, list) or not bands:
        raise ValueError("INVALID-GRID-FLOORPLAN: grid_floorplan requires non-empty tick_bands")

    pooled_ranges = [
        (int(b["t_start"]), int(b["t_end"]))
        for b in sched.get("boxes", [])
        if b.get("kind") == "factory"
        and isinstance(b.get("produces"), dict)
        and b["produces"].get("retry_mode") == "pooled"
    ]
    covered_bands: list[tuple[int, int]] = []
    peak_band_sites = 0
    seam_count = 0
    route_count = 0

    for b_idx, band in enumerate(bands):
        if not isinstance(band, dict):
            raise ValueError(f"INVALID-GRID-FLOORPLAN: tick_bands[{b_idx}] must be a dict")
        ts = _nonneg_int(band["t_start"], f"tick_bands[{b_idx}].t_start")
        te = _pos_int(band["t_end"], f"tick_bands[{b_idx}].t_end")
        if te <= ts or te > d_ticks:
            raise ValueError(f"INVALID-GRID-FLOORPLAN: tick_bands[{b_idx}] invalid interval [{ts}, {te})")
        covered_bands.append((ts, te))

        regions = band.get("regions")
        if not isinstance(regions, list) or not regions:
            raise ValueError(f"INVALID-GRID-FLOORPLAN: tick_bands[{b_idx}] missing non-empty regions")

        rect_by_name: dict[str, tuple[int, int, int, int]] = {}
        role_by_name: dict[str, str] = {}
        placed_rects: list[tuple[str, tuple[int, int, int, int]]] = []
        band_sites = 0
        band_q_budget = 0

        for r_idx, reg in enumerate(regions):
            if not isinstance(reg, dict) or not isinstance(reg.get("name"), str) or not reg["name"]:
                raise ValueError(f"INVALID-GRID-FLOORPLAN: tick_bands[{b_idx}].regions[{r_idx}] missing name")
            rname = reg["name"]
            if rname in rect_by_name:
                raise ValueError(f"INVALID-GRID-FLOORPLAN: duplicate region {rname!r} in tick_bands[{b_idx}]")
            role = str(reg.get("role", "patch"))
            if role not in ("patch", "factory", "router", "ancilla", "idle"):
                raise ValueError(f"INVALID-GRID-FLOORPLAN: unknown region role {role!r}")
            raw_rect = reg.get("rect")
            if not isinstance(raw_rect, list) or len(raw_rect) != 4:
                raise ValueError(f"INVALID-GRID-FLOORPLAN: region {rname!r} rect must be [r0, c0, r1, c1]")
            r0, c0, r1, c1 = [int(x) for x in raw_rect]
            if not (0 <= r0 < r1 <= rows and 0 <= c0 < c1 <= cols):
                raise ValueError(f"INVALID-GRID-FLOORPLAN: region {rname!r} rect {raw_rect} out of bounds")
            area = (r1 - r0) * (c1 - c0)
            q_cnt = _pos_int(reg.get("qubits", area), f"{rname}.qubits")
            if area < q_cnt:
                raise ValueError(f"INVALID-GRID-FLOORPLAN: region {rname!r} area {area} < qubits {q_cnt}")

            rect = (r0, c0, r1, c1)
            for other_name, other_rect in placed_rects:
                if _rects_overlap(rect, other_rect):
                    raise ValueError(
                        f"INVALID-GRID-FLOORPLAN: tick_bands[{b_idx}] spatial overlap between {other_name!r} and {rname!r}"
                    )
            placed_rects.append((rname, rect))
            rect_by_name[rname] = rect
            role_by_name[rname] = role
            band_sites += area
            band_q_budget += q_cnt

        if band_sites > rows * cols or band_q_budget > q_peak:
            raise ValueError(
                f"INVALID-GRID-FLOORPLAN: tick_bands[{b_idx}] uses {band_q_budget} qubits > Q_peak={q_peak}"
            )
        peak_band_sites = max(peak_band_sites, band_sites)

        # Verify surgery seams touch orthogonally on Z^2
        for s_idx, seam in enumerate(band.get("surgery_seams", [])):
            a = str(seam["a"])
            b = str(seam["b"])
            if a not in rect_by_name or b not in rect_by_name:
                raise ValueError(f"INVALID-GRID-FLOORPLAN: surgery_seams[{s_idx}] references unknown region")
            if not _rects_adjacent_manhattan1(rect_by_name[a], rect_by_name[b]):
                raise ValueError(
                    f"INVALID-GRID-FLOORPLAN: surgery_seams[{s_idx}] {a!r} and {b!r} are not adjacent on Z^2"
                )
            seam_count += 1

        # Verify connected magic-delivery / bridge routes along adjacent regions
        band_routes = 0
        band_fac_routes = 0
        for rt_idx, route in enumerate(band.get("magic_routes", [])):
            path = route.get("path")
            if not isinstance(path, list) or len(path) < 2:
                raise ValueError(f"INVALID-GRID-FLOORPLAN: magic_routes[{rt_idx}] must list >= 2 region names")
            for k in range(len(path) - 1):
                u, v = str(path[k]), str(path[k + 1])
                if u not in rect_by_name or v not in rect_by_name:
                    raise ValueError(f"INVALID-GRID-FLOORPLAN: magic_routes[{rt_idx}] unknown region {u!r}/{v!r}")
                if not _rects_adjacent_manhattan1(rect_by_name[u], rect_by_name[v]):
                    raise ValueError(
                        f"INVALID-GRID-FLOORPLAN: magic_routes[{rt_idx}] hop {u!r}->{v!r} is not Manhattan-adjacent"
                    )
            route_count += 1
            band_routes += 1
            if any(role_by_name.get(str(x)) == "factory" for x in path):
                band_fac_routes += 1
        if strict and pooled_ranges and any(max(ts, ps) < min(te, pe) for ps, pe in pooled_ranges):
            if band_routes == 0 or ("factory" in role_by_name.values() and band_fac_routes == 0):
                raise ValueError(
                    "INVALID-GRID-FLOORPLAN: pooled factory tick_band requires verified factory-connected magic_routes corridor"
                )

    # Check tick coverage of all active schedule boxes
    covered_bands.sort()
    for b in sched.get("boxes", []):
        if b.get("kind") not in ("active", "factory"):
            continue
        cursor = int(b["t_start"])
        end = int(b["t_end"])
        for start, stop in covered_bands:
            if start > cursor or cursor >= end:
                break
            cursor = max(cursor, stop)
        if cursor < end:
            raise ValueError(
                f"INVALID-GRID-FLOORPLAN: box {b.get('name', '?')!r} tick {cursor} "
                "uncovered by grid_floorplan.tick_bands"
            )

    if strict and any(fb.get("retry_mode") == "pooled" for fb in sched_info.get("factories", [])) and route_count == 0:
        raise ValueError("INVALID-GRID-FLOORPLAN: pooled factory requires verified magic_routes corridor")

    return {
        "validated": True,
        "rows": rows,
        "cols": cols,
        "band_count": len(bands),
        "peak_band_sites": peak_band_sites,
        "surgery_seams_verified": seam_count,
        "magic_routes_verified": route_count,
    }
