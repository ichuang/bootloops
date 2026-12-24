"""Merged-code constructor for w-patch yoke checks (Litinski-style routing bus).

A yoke check measures the single product `Zbar_1 ... Zbar_w` (or `Xbar_1 ... Xbar_w`) of w
rotated surface patches `[[d^2, 1, d]]`.  Every patch uses the orientation of
`ftqc_cards.uhr.schedules.surface_layout`: horizontal boundaries carry weight-2 X checks and
`Zbar` is the bottom data row; vertical boundaries carry weight-2 Z checks and `Xbar` is the left
data column.  A routing strip ("bus") of fresh data qubits abuts the boundary along which the
measured logical runs (horizontal for Z, vertical for X).  The merged lattice is the rotated
surface code on the union region with these boundary rules:

  * every plaquette of every patch stays (boundary plaquettes facing the bus become weight 4);
  * a new plaquette with 4 region neighbours is kept;
  * a new partial plaquette (2 or 3 neighbours, not inside one patch) is kept iff its type equals
    the surgery axis, so the bus carries Z-type (resp. X-type) outer boundaries.

The merged code then has `k = w - 1`; the product of the w logicals is a merged stabilizer and no
proper sub-product is (checked by `audit_yoke_bus`).  Geometry is on the doubled checkerboard of
`surface_layout` (data at odd-odd, ancillas at even-even), mapped to the integer grid by
`rot_xy`, so every CX of the 6-tick N/Z schedule is Manhattan-1 on the `grid` contract.

Layouts:
  * `linear_yoke_bus`: w patches in one line, pitch d+1 (one gap column), bus of height
    `bus_height` (default d) on the measured boundary.  Axis Z: patches in a row, bus above.
    Axis X: the transpose (patches in a column, bus to the right).
  * `array_yoke_bus`: a fixed w x w array of patches with lanes of width d+2 between rows and
    columns (pitch 2d+2).  Row and column checks for both axes; a bus is a straight strip in one
    lane when it can abut every patch directly, else a spine in the cross lane with one tooth per
    patch (same strip height d).

Zero IEEE-754 floats and zero `ast.Div`.
"""

from __future__ import annotations

from typing import Any, Sequence

from ftqc_codes import gf2
from ftqc_codes.minweight import min_weight

# Data-unit offsets of a plaquette's neighbours in CX order (surface_layout `xo` / `zo`).
_XO = ((0, 0), (-1, 0), (0, -1), (-1, -1))
_ZO = ((0, 0), (0, -1), (-1, 0), (-1, -1))


class YokeBusError(ValueError):
    """Refusal with a structured tag."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code


def rot_xy(px: int, py: int) -> tuple[int, int]:
    """Doubled checkerboard -> Z^2 (diagonal neighbours become Manhattan-1)."""
    return (px + py) // 2, (px - py) // 2


def _ptype(a: int, b: int) -> str:
    return "X" if (a + b) % 2 else "Z"


def _nbrs(a: int, b: int) -> list[tuple[int, int]]:
    return [(a - 1, b - 1), (a, b - 1), (a - 1, b), (a, b)]


def _patch_plaquettes(i0: int, j0: int, d: int) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """X and Z plaquettes of one patch, in `surface_layout` order (global plaquette units)."""
    xs: list[tuple[int, int]] = []
    zs: list[tuple[int, int]] = []
    for x in range(d + 1):
        for y in range(d + 1):
            par = (x % 2) != (y % 2)
            if (x == 0 or x == d) and par:
                continue
            if (y == 0 or y == d) and not par:
                continue
            (xs if par else zs).append((i0 + x, j0 + y))
    return xs, zs


def _mask(cells: Sequence[tuple[int, int]], index: dict[tuple[int, int], int]) -> int:
    m = 0
    for c in cells:
        m |= 1 << index[c]
    return m


def _new_plaquettes(
    region: set[tuple[int, int]],
    patch_of: dict[tuple[int, int], int],
    base_set: set[tuple[int, int]],
    axis: str,
) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    cand: set[tuple[int, int]] = set()
    for i, j in region:
        for da in (0, 1):
            for db in (0, 1):
                cand.add((i + da, j + db))
    new_x: list[tuple[int, int]] = []
    new_z: list[tuple[int, int]] = []
    for pq in sorted(cand - base_set):
        nb = [c for c in _nbrs(*pq) if c in region]
        t = _ptype(*pq)
        keep = len(nb) == 4
        if len(nb) in (2, 3) and t == axis:
            owners = {patch_of.get(c, -1) for c in nb}
            keep = not (len(owners) == 1 and -1 not in owners)
        if keep:
            (new_x if t == "X" else new_z).append(pq)
    return new_x, new_z


def build_bus_code(
    d: int,
    patch_origins: Sequence[tuple[int, int]],
    bus_cells: Sequence[tuple[int, int]],
    axis: str,
    *,
    name: str = "yoke_bus",
) -> dict[str, Any]:
    """Merged CSS code of `len(patch_origins)` patches plus a bus region (data-unit cells).

    Qubit order: patch data (patch by patch, `surface_layout` order), then bus data.  Merged
    check rows: the base checks of every patch first (block order, extended onto the bus), then
    the new plaquettes, so `compile_three_stage_surgery` can reuse base MEM ancillas.

    Convex bus corners join two boundaries of the axis type; the corner cell is then in no check
    of the other type (a weight-1 logical).  Such bus cells are trimmed (cut corners) until every
    bus cell is covered by both check types; the trimmed cells are reported in `trimmed_cells`.
    """
    if type(d) is not int or d < 3 or d % 2 == 0:
        raise YokeBusError("INVALID-DISTANCE", f"need odd d >= 3, got {d!r}")
    if axis not in ("Z", "X"):
        raise YokeBusError("INVALID-AXIS", f"axis must be 'Z' or 'X', got {axis!r}")
    w = len(patch_origins)
    if w < 1:
        raise YokeBusError("NO-PATCHES", "need at least one patch")
    for i0, j0 in patch_origins:
        if (i0 + j0) % 2:
            raise YokeBusError("CHECKERBOARD-PARITY", f"patch origin {(i0, j0)} breaks the global checkerboard")

    index: dict[tuple[int, int], int] = {}
    patch_of: dict[tuple[int, int], int] = {}
    for p, (i0, j0) in enumerate(patch_origins):
        for x in range(d):
            for y in range(d):
                c = (i0 + x, j0 + y)
                if c in index:
                    raise YokeBusError("PATCH-OVERLAP", f"cell {c} in two patches")
                index[c] = len(index)
                patch_of[c] = p
    n_base = len(index)
    bus = set(bus_cells)
    for c in sorted(bus):
        if c in index:
            raise YokeBusError("BUS-OVERLAPS-PATCH", f"bus cell {c} lies in a patch")
    base_set0: set[tuple[int, int]] = set()
    for i0, j0 in patch_origins:
        xs0, zs0 = _patch_plaquettes(i0, j0, d)
        base_set0.update(xs0)
        base_set0.update(zs0)
    other = "X" if axis == "Z" else "Z"
    trimmed: list[tuple[int, int]] = []
    while True:
        region0 = set(index) | bus
        nx0, nz0 = _new_plaquettes(region0, patch_of, base_set0, axis)
        covered: set[tuple[int, int]] = set()
        for pq in list(base_set0) + nx0 + nz0:
            if _ptype(*pq) == other:
                covered.update(c for c in _nbrs(*pq) if c in region0)
        bad = sorted(c for c in bus if c not in covered)
        if not bad:
            break
        trimmed.extend(bad)
        bus.difference_update(bad)
    for c in sorted(bus):
        index[c] = len(index)
    n_merged = len(index)
    region = set(index)

    base_x: list[tuple[int, int]] = []
    base_z: list[tuple[int, int]] = []
    hx_blocks: list[list[int]] = []
    hz_blocks: list[list[int]] = []
    x_bars: list[int] = []
    z_bars: list[int] = []
    for p, (i0, j0) in enumerate(patch_origins):
        xs, zs = _patch_plaquettes(i0, j0, d)
        base_x.extend(xs)
        base_z.extend(zs)
        local = {(i0 + x, j0 + y): x * d + y for x in range(d) for y in range(d)}
        hx_blocks.append([_mask([c for c in _nbrs(*pq) if c in local], local) for pq in xs])
        hz_blocks.append([_mask([c for c in _nbrs(*pq) if c in local], local) for pq in zs])
        x_bars.append(_mask([(i0, j0 + y) for y in range(d)], index))
        z_bars.append(_mask([(i0 + x, j0) for x in range(d)], index))
    base_set = set(base_x) | set(base_z)
    new_x, new_z = _new_plaquettes(region, patch_of, base_set, axis)

    plaq_x = base_x + new_x
    plaq_z = base_z + new_z
    hx_m = [_mask([c for c in _nbrs(*pq) if c in region], index) for pq in plaq_x]
    hz_m = [_mask([c for c in _nbrs(*pq) if c in region], index) for pq in plaq_z]

    n_bx = len(base_x)
    n_bz = len(base_z)
    hx_base = [r for r in hx_m[:n_bx]]
    hz_base = [r for r in hz_m[:n_bz]]
    # Base rows restricted to base data (the extension onto the bus is the merged part).
    base_mask = (1 << n_base) - 1
    hx_base = [r & base_mask for r in hx_base]
    hz_base = [r & base_mask for r in hz_base]

    prod = 0
    for v in (z_bars if axis == "Z" else x_bars):
        prod ^= v
    return {
        "name": name,
        "d": d,
        "w": w,
        "axis": axis,
        "n_base": n_base,
        "n_merged": n_merged,
        "hx_base": hx_base,
        "hz_base": hz_base,
        "hx_blocks": hx_blocks,
        "hz_blocks": hz_blocks,
        "x_bars": x_bars,
        "z_bars": z_bars,
        "hx_merged": hx_m,
        "hz_merged": hz_m,
        "target_ops": [prod],
        "patch_origins": [tuple(o) for o in patch_origins],
        "cells": sorted(index, key=lambda c: index[c]),
        "plaq_x": plaq_x,
        "plaq_z": plaq_z,
        "n_base_x": n_bx,
        "n_base_z": n_bz,
        "trimmed_cells": trimmed,
        "_index": index,
    }


def merged_tuple(bc: dict[str, Any]) -> tuple[int, list[int], list[int], list[int]]:
    """`(n_merged, hx_merged, hz_merged, target_ops)` for `compile_three_stage_surgery`."""
    return bc["n_merged"], list(bc["hx_merged"]), list(bc["hz_merged"]), list(bc["target_ops"])


def surgery_layers(bc: dict[str, Any]) -> dict[str, Any]:
    """Geometric 4-CX-layer schedules and grid coordinates for the surgery compiler's qubit layout.

    Compiler layout: data `[0, n_merged)`, merged X ancillas `n_merged + i`, merged Z ancillas
    `n_merged + |hx_m| + j`; base MEM ancillas reuse the first `|hx_b|` / `|hz_b|` of them, in
    block order (exactly the order of `build_bus_code`'s base rows).
    """
    index = bc["_index"]
    n_m = bc["n_merged"]
    xa0 = n_m
    za0 = n_m + len(bc["plaq_x"])
    coords: dict[int, tuple[int, int]] = {}
    for (i, j), q in index.items():
        coords[q] = rot_xy(2 * i + 1, 2 * j + 1)
    for k, (a, b) in enumerate(bc["plaq_x"]):
        coords[xa0 + k] = rot_xy(2 * a, 2 * b)
    for k, (a, b) in enumerate(bc["plaq_z"]):
        coords[za0 + k] = rot_xy(2 * a, 2 * b)

    def layers(x_ids: Sequence[int], z_ids: Sequence[int], allowed: set[tuple[int, int]]) -> list[list[tuple[str, int, int]]]:
        out: list[list[tuple[str, int, int]]] = []
        for k in range(4):
            lay: list[tuple[str, int, int]] = []
            for xi in x_ids:
                a, b = bc["plaq_x"][xi]
                c = (a + _XO[k][0], b + _XO[k][1])
                if c in allowed:
                    lay.append(("CX", xa0 + xi, index[c]))
            for zi in z_ids:
                a, b = bc["plaq_z"][zi]
                c = (a + _ZO[k][0], b + _ZO[k][1])
                if c in allowed:
                    lay.append(("CX", index[c], za0 + zi))
            out.append(lay)
        return out

    merge = layers(range(len(bc["plaq_x"])), range(len(bc["plaq_z"])), set(index))
    blocks: list[list[list[tuple[str, int, int]]]] = []
    ox = 0
    oz = 0
    d = bc["d"]
    for p, (i0, j0) in enumerate(bc["patch_origins"]):
        nx = len(bc["hx_blocks"][p])
        nz = len(bc["hz_blocks"][p])
        cells = {(i0 + x, j0 + y) for x in range(d) for y in range(d)}
        blocks.append(layers(range(ox, ox + nx), range(oz, oz + nz), cells))
        ox += nx
        oz += nz
    return {"merge_layers": merge, "block_layers": blocks, "coords": coords}


def block_partitions(bc: dict[str, Any]) -> list[tuple[int, int, list[int], list[int]]]:
    d2 = bc["d"] * bc["d"]
    return [(d2, p * d2, list(bc["hx_blocks"][p]), list(bc["hz_blocks"][p])) for p in range(bc["w"])]


# ----------------------------------------------------------------------------------- layouts


def _transpose(cells: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    return [(j, i) for i, j in cells]


def _rect(i_lo: int, i_hi: int, j_lo: int, j_hi: int) -> list[tuple[int, int]]:
    return [(i, j) for i in range(i_lo, i_hi) for j in range(j_lo, j_hi)]


def linear_yoke_bus(w: int, d: int, axis: str = "Z", *, bus_height: int | None = None) -> dict[str, Any]:
    """w patches in a line (pitch d+1) with a bus of height `bus_height` (default 2d-1).

    The bus is cut by a string from a gap face to the far boundary, of length `bus_height`, which
    runs along the hooks of the N/Z schedule (Z hooks are vertical pairs).  Height d already gives
    merged code distance d; height 2d-1 is needed for circuit distance d."""
    if type(w) is not int or w < 2:
        raise YokeBusError("INVALID-W", f"need w >= 2, got {w!r}")
    h = 2 * d - 1 if bus_height is None else int(bus_height)
    if h < 1:
        raise YokeBusError("INVALID-BUS-HEIGHT", f"bus height must be >= 1, got {h}")
    pitch = d + 1
    origins = [(p * pitch, 0) for p in range(w)]
    bus = _rect(0, (w - 1) * pitch + d, d, d + h)
    if axis == "X":
        origins = [(j, i) for i, j in origins]
        bus = _transpose(bus)
    return build_bus_code(d, origins, bus, axis, name=f"linear_yoke_w{w}_d{d}_{axis.lower()}")


def array_layout(w: int, d: int, strip: int | None = None) -> dict[str, Any]:
    """Fixed w x w patch array; lanes of width strip+2 between (and after) rows and columns.

    `strip` (default 2d-1, odd) is the thickness of a bus strip cut along the hook direction
    (horizontal strips for Z products, vertical strips for X products); strips cut across the
    hooks (spines) are d thick."""
    if type(w) is not int or w < 2:
        raise YokeBusError("INVALID-W", f"need w >= 2, got {w!r}")
    t = 2 * d - 1 if strip is None else int(strip)
    if t < d or t % 2 == 0:
        raise YokeBusError("INVALID-STRIP", f"strip must be odd and >= d, got {t}")
    lane = t + 2
    pitch = d + lane
    origins = {(r, c): (c * pitch, r * pitch) for r in range(w) for c in range(w)}
    return {"w": w, "d": d, "pitch": pitch, "lane": lane, "strip": t, "origins": origins}


def _array_z_bus(w: int, d: int, line: str, index: int, strip: int | None = None) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """Z-axis bus cells in the array.  Patch (r, c) spans i in [cP, cP+d), j in [rP, rP+d);
    row lane r spans j in [rP+d, (r+1)P) (above row r, height T+2); column lane c spans
    i in [cP+d, (c+1)P).  Teeth are T rows high and abut patch tops; a spine (d wide) runs in a
    column lane one column away from the patches; the bi-row connector (T high) runs in a row lane
    with one free row on each side.  `line`: row r, col c, bicol (i, rho) = index 2i+rho, birow (j, gamma) =
    index 2j+gamma (the [G] yoked checks {c//2=i, r%2=rho} and {r//2=j, c%2=gamma})."""
    lay = array_layout(w, d, strip)
    P = lay["pitch"]
    O = lay["origins"]
    T = lay["strip"]
    cells: set[tuple[int, int]] = set()

    def tooth(r: int, c_lo: int, c_hi_excl: int) -> None:
        cells.update(_rect(c_lo, c_hi_excl, r * P + d, r * P + d + T))

    def spine(c: int, j_lo: int, j_hi: int) -> None:
        cells.update(_rect(c * P + d + 1, c * P + 2 * d + 1, j_lo, j_hi))

    if line == "row":
        r = index
        sel = [(r, c) for c in range(w)]
        tooth(r, 0, (w - 1) * P + d)
    elif line == "col":
        c = index
        sel = [(r, c) for r in range(w)]
        for r in range(w):
            tooth(r, c * P, c * P + 2 * d + 1)
        spine(c, d, (w - 1) * P + d + T)
    elif line == "bicol":
        if w % 2:
            raise YokeBusError("INVALID-W", "bi-column checks need even w")
        i, rho = divmod(index, 2)
        rows = list(range(rho, w, 2))
        sel = [(r, c) for r in rows for c in (2 * i, 2 * i + 1)]
        for r in rows:
            tooth(r, 2 * i * P, (2 * i + 1) * P + d)
        spine(2 * i, rows[0] * P + d, rows[-1] * P + d + T)
    elif line == "birow":
        if w % 2:
            raise YokeBusError("INVALID-W", "bi-row checks need even w")
        j, gam = divmod(index, 2)
        cols = list(range(gam, w, 2))
        sel = [(r, c) for r in (2 * j, 2 * j + 1) for c in cols]
        top = (2 * j + 1) * P + d  # first row of lane 2j+1
        for c in cols:
            tooth(2 * j, c * P, c * P + 2 * d + 1)
            cells.update(_rect(c * P, c * P + d, top, top + 1))  # height-1 tooth above (2j+1, c)
            spine(c, 2 * j * P + d, top + T + 1)
        cells.update(_rect(cols[0] * P, cols[-1] * P + 2 * d + 1, top + 1, top + T + 1))  # connector
    else:
        raise YokeBusError("INVALID-LINE", f"unknown line {line!r}")
    return [O[rc] for rc in sel], sorted(cells)


_TRANSPOSED_LINE = {"row": "col", "col": "row", "birow": "bicol", "bicol": "birow"}


def array_yoke_bus(w: int, d: int, axis: str, line: str, index: int, *, strip: int | None = None) -> dict[str, Any]:
    """Yoke check of a fixed w x w array: `line` in row, col (index 0..w-1), bicol, birow
    (index 0..w-1, = 2i+rho or 2j+gamma)."""
    if line not in _TRANSPOSED_LINE:
        raise YokeBusError("INVALID-LINE", f"line must be one of {sorted(_TRANSPOSED_LINE)}, got {line!r}")
    if not (0 <= index < w):
        raise YokeBusError("INVALID-INDEX", f"index {index} outside [0, {w})")
    if axis == "Z":
        origins, bus = _array_z_bus(w, d, line, index, strip)
    elif axis == "X":
        # X products abut the vertical boundaries: transpose of the Z construction for the
        # transposed line; the array and the patch orientation are unchanged.
        origins, bus = _array_z_bus(w, d, _TRANSPOSED_LINE[line], index, strip)
        origins = [(j, i) for i, j in origins]
        bus = _transpose(bus)
    else:
        raise YokeBusError("INVALID-AXIS", f"axis must be 'Z' or 'X', got {axis!r}")
    return build_bus_code(d, origins, bus, axis, name=f"array_yoke_w{w}_d{d}_{axis.lower()}_{line}{index}")


# ------------------------------------------------------------------------------------ audit


def audit_yoke_bus(bc: dict[str, Any], *, distance: bool = True, max_combos: int = 20_000_000) -> dict[str, Any]:
    """Exact GF(2) audit: commutation, k, product measured, no proper sub-product measured,
    and the exact merged distances (Brouwer-Zimmermann `min_weight`)."""
    n = bc["n_merged"]
    w = bc["w"]
    hx = bc["hx_merged"]
    hz = bc["hz_merged"]
    for a in hx:
        for b in hz:
            if (a & b).bit_count() & 1:
                raise YokeBusError("MERGED-ANTICOMMUTE", "merged X and Z checks anticommute")
    rx = gf2.rank(hx)
    rz = gf2.rank(hz)
    k_m = n - rx - rz
    if k_m != w - 1:
        raise YokeBusError("MERGED-K", f"k_merged={k_m}, expected {w - 1}")
    same = hz if bc["axis"] == "Z" else hx
    bars = bc["z_bars"] if bc["axis"] == "Z" else bc["x_bars"]
    ec = gf2.Echelon(list(same))
    if bc["target_ops"][0] not in ec:
        raise YokeBusError("PRODUCT-NOT-MEASURED", "product logical is not a merged stabilizer")
    sub_measured: list[list[int]] = []
    for mask in range(1, (1 << w) - 1):
        v = 0
        for p in range(w):
            if (mask >> p) & 1:
                v ^= bars[p]
        if v in ec:
            sub_measured.append([p for p in range(w) if (mask >> p) & 1])
    if sub_measured:
        raise YokeBusError("SUBPRODUCT-MEASURED", f"proper sub-products measured: {sub_measured[:4]}")
    out: dict[str, Any] = {
        "n_base": bc["n_base"],
        "n_merged": n,
        "n_bus": n - bc["n_base"],
        "checks_x": len(hx),
        "checks_z": len(hz),
        "rank_x": rx,
        "rank_z": rz,
        "k_merged": k_m,
        "max_check_weight": max(r.bit_count() for r in list(hx) + list(hz)),
        "subproducts_measured": 0,
    }
    if distance:
        dz = min_weight(gf2.nullspace(list(hx), n), n, exclude=list(hz), max_combos=max_combos)
        dx = min_weight(gf2.nullspace(list(hz), n), n, exclude=list(hx), max_combos=max_combos)
        out["d_z"] = dz["lower"] if dz["exact"] else None
        out["d_x"] = dx["lower"] if dx["exact"] else None
        out["d_z_bounds"] = [dz["lower"], dz["upper"]]
        out["d_x_bounds"] = [dx["lower"], dx["upper"]]
        lo = min(dz["lower"], dx["lower"])
        # exact when the smaller side is exact and the other side's proven lower bound reaches it
        out["distance_exact"] = bool(
            (dz["exact"] and dz["lower"] == lo and dx["lower"] >= lo)
            or (dx["exact"] and dx["lower"] == lo and dz["lower"] >= lo)
        )
        out["d_merged"] = lo
    return out


def array_footprint(w: int, d: int, strip: int | None = None) -> dict[str, Any]:
    """Distinct physical qubits of the w x w array used by any row or column bus (both axes)."""
    data: set[tuple[int, int]] = set()
    anc: set[tuple[int, int]] = set()
    for axis in ("Z", "X"):
        for line in ("row", "col", "birow", "bicol"):
            for idx in range(w):
                bc = array_yoke_bus(w, d, axis, line, idx, strip=strip)
                data.update(bc["cells"])
                anc.update(bc["plaq_x"])
                anc.update(bc["plaq_z"])
    patch = w * w * (2 * d * d - 1)
    return {"data_qubits": len(data), "ancilla_qubits": len(anc), "physical_qubits": len(data) + len(anc),
            "patch_qubits": patch, "routing_qubits": len(data) + len(anc) - patch}


__all__ = [
    "YokeBusError",
    "array_footprint",
    "array_layout",
    "array_yoke_bus",
    "audit_yoke_bus",
    "block_partitions",
    "build_bus_code",
    "linear_yoke_bus",
    "merged_tuple",
    "rot_xy",
    "surgery_layers",
]
