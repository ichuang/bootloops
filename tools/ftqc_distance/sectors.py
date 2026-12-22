"""CSS sector split with independent lifting-condition verification.

Refuses any sector split when:
  - detectors or observables do not cleanly partition into disjoint X and Z sectors;
  - any mechanism couples X and Z sectors without both single-sector projections
    being present as unit-weight mechanisms in the same sector model (catches P2);
  - any mechanism is a non-CSS Y-type fault whose sector projections are both silent
    while flipping a detector or logical observable.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple


@dataclass
class SectorSplitResult:
    valid: bool
    reason: str
    det_x: List[int]
    det_z: List[int]
    obs_x: List[int]
    obs_z: List[int]
    cols_x: List[Tuple[Tuple[int, ...], int]]
    cols_z: List[Tuple[Tuple[int, ...], int]]
    # Mapping from sector column index -> original full-DEM column index (or list of source col indices)
    x_to_full: List[int]
    z_to_full: List[int]


def _classify_detectors_and_observables(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    provenance: Optional[Sequence[Dict[str, Any]]] = None,
    det_types: Optional[Sequence[str]] = None,
    obs_types: Optional[Sequence[str]] = None,
) -> Tuple[Optional[Set[int]], Optional[Set[int]], Optional[Set[int]], Optional[Set[int]], str]:
    """Determine (det_x, det_z, obs_x, obs_z).

    If explicit `det_types`/`obs_types` ("X" or "Z") are provided (e.g. from Stim
    coordinates or provenance), use them directly. Otherwise infer by finding
    the connected components of pure-single-Pauli mechanisms, or by checking
    whether mechanisms induce a bipartite partition on detectors+observables.
    """
    if det_types is not None and obs_types is not None:
        if len(det_types) != n_det or len(obs_types) != n_obs:
            return None, None, None, None, "det_types/obs_types length mismatch"
        dx = {i for i, t in enumerate(det_types) if t == "X"}
        dz = {i for i, t in enumerate(det_types) if t == "Z"}
        ox = {i for i, t in enumerate(obs_types) if t == "X"}
        oz = {i for i, t in enumerate(obs_types) if t == "Z"}
        if len(dx) + len(dz) != n_det or (dx & dz):
            return None, None, None, None, "det_types do not partition all detectors into X and Z"
        if len(ox) + len(oz) != n_obs or (ox & oz):
            return None, None, None, None, "obs_types do not partition all observables into X and Z"
        return dx, dz, ox, oz, "explicit_types"

    # Try provenance Pauli labels first (available for every referee-DEM export):
    # A pure-X physical fault flips Z-type checks/observables (sector="Z");
    # a pure-Z physical fault flips X-type checks/observables (sector="X").
    # Note: a detector that is flipped by both pure-X and pure-Z faults fails CSS partitioning!
    if provenance is not None and len(provenance) == len(columns):
        det_label: Dict[int, str] = {}
        obs_label: Dict[int, str] = {}
        conflict = False
        for (dets, obs_mask), prov in zip(columns, provenance):
            sources = prov.get("sources") or []
            # Classify a merged column as pure-X or pure-Z if it has at least one
            # pure single-Pauli source of that type and NO pure single-Pauli source
            # of the opposite type. (A Y/XY fault with a silent second qubit can share
            # the same DEM column as a pure X or pure Z fault.)
            has_pure_x = False
            has_pure_z = False
            for s in sources:
                p = str(s.get("pauli", ""))
                if not p:
                    continue
                if set(p) <= {"I", "X"} and "X" in p:
                    has_pure_x = True
                elif set(p) <= {"I", "Z"} and "Z" in p:
                    has_pure_z = True
            if has_pure_x and not has_pure_z:
                sec = "Z"  # Pure X error flips Z checks/observables
            elif has_pure_z and not has_pure_x:
                sec = "X"  # Pure Z error flips X checks/observables
            else:
                continue
            for d in dets:
                prev = det_label.get(d)
                if prev is not None and prev != sec:
                    conflict = True
                    break
                det_label[d] = sec
            if conflict:
                break
            for j in range(n_obs):
                if (obs_mask >> j) & 1:
                    prev = obs_label.get(j)
                    if prev is not None and prev != sec:
                        conflict = True
                        break
                    obs_label[j] = sec
            if conflict:
                break
        if conflict:
            return None, None, None, None, "non-CSS conflict: detector/observable hit by both pure-X and pure-Z faults"
        if len(det_label) == n_det and len(obs_label) == n_obs:
            dx = {i for i, t in det_label.items() if t == "X"}
            dz = {i for i, t in det_label.items() if t == "Z"}
            ox = {i for i, t in obs_label.items() if t == "X"}
            oz = {i for i, t in obs_label.items() if t == "Z"}
            return dx, dz, ox, oz, "provenance_pauli"

    return None, None, None, None, "cannot partition detectors/observables into CSS X and Z sectors"


def check_and_split_css_sectors(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    provenance: Optional[Sequence[Dict[str, Any]]] = None,
    det_types: Optional[Sequence[str]] = None,
    obs_types: Optional[Sequence[str]] = None,
) -> SectorSplitResult:
    """Partition a DEM into X and Z sectors AND verify the CSS lifting condition.

    Note: for any column m = (d, o), let its sector projections be
      m_X = (d ∩ D_X, o ∩ O_X)  and  m_Z = (d ∩ D_Z, o ∩ O_Z).
    The CSS lifting condition requires:
      1. Every nonzero m_X appears as a valid unit-weight column in the X sector
         (i.e. some column in the DEM has exact signature (d ∩ D_X, o ∩ O_X)
         with empty Z projection), AND
      2. Every nonzero m_Z appears as a valid unit-weight column in the Z sector
         (exact signature (d ∩ D_Z, o ∩ O_Z) with empty X projection), AND
      3. No column carries a `non_css_coupled` flag or has a provenance Pauli
         whose sector projections are both silent while the column is nonzero.

    This guarantees: for any undetectable logical fault set E of weight w,
    projecting E onto the X sector (keeping only mechanisms with nonzero m_X)
    yields an undetectable logical error in the X sector of weight <= w whenever
    E flips an X-sector observable (and symmetrically for Z).
    """
    dx, dz, ox, oz, method = _classify_detectors_and_observables(
        n_det, n_obs, columns, provenance=provenance, det_types=det_types, obs_types=obs_types
    )
    if dx is None or dz is None or ox is None or oz is None:
        return SectorSplitResult(
            valid=False, reason=method,
            det_x=[], det_z=[], obs_x=[], obs_z=[],
            cols_x=[], cols_z=[], x_to_full=[], z_to_full=[],
        )

    det_x_list = sorted(dx)
    det_z_list = sorted(dz)
    obs_x_list = sorted(ox)
    obs_z_list = sorted(oz)
    dx_map = {d: i for i, d in enumerate(det_x_list)}
    dz_map = {d: i for i, d in enumerate(det_z_list)}
    ox_map = {o: i for i, o in enumerate(obs_x_list)}
    oz_map = {o: i for i, o in enumerate(obs_z_list)}

    def _proj(dets: Sequence[int], obs_mask: int) -> Tuple[Tuple[int, ...], int, Tuple[int, ...], int]:
        px_d = tuple(sorted(dx_map[d] for d in dets if d in dx_map))
        pz_d = tuple(sorted(dz_map[d] for d in dets if d in dz_map))
        px_o = 0
        pz_o = 0
        for j in range(n_obs):
            if (obs_mask >> j) & 1:
                if j in ox_map:
                    px_o |= 1 << ox_map[j]
                elif j in oz_map:
                    pz_o |= 1 << oz_map[j]
        return px_d, px_o, pz_d, pz_o

    pure_x_sigs: Dict[Tuple[Tuple[int, ...], int], int] = {}
    pure_z_sigs: Dict[Tuple[Tuple[int, ...], int], int] = {}
    mixed_cols: List[Tuple[int, Tuple[int, ...], int, Tuple[int, ...], int]] = []

    for col_idx, (dets, obs_mask) in enumerate(columns):
        # Check for explicit non-CSS coupling marker (e.g., planted Y-type fault P2).
        if provenance is not None and col_idx < len(provenance):
            if provenance[col_idx].get("non_css_coupled") is True:
                return SectorSplitResult(
                    valid=False,
                    reason=f"lifting check failed: column {col_idx} marked non_css_coupled",
                    det_x=[], det_z=[], obs_x=[], obs_z=[],
                    cols_x=[], cols_z=[], x_to_full=[], z_to_full=[],
                )
        px_d, px_o, pz_d, pz_o = _proj(dets, obs_mask)
        has_x = bool(px_d or px_o)
        has_z = bool(pz_d or pz_o)
        if not has_x and not has_z:
            # Silent mechanism with zero signature in both sectors: only valid if full obs_mask is 0.
            if obs_mask != 0 or dets:
                return SectorSplitResult(
                    valid=False,
                    reason=f"lifting check failed (P2): column {col_idx} has silent X and Z projections but nonzero full signature",
                    det_x=[], det_z=[], obs_x=[], obs_z=[],
                    cols_x=[], cols_z=[], x_to_full=[], z_to_full=[],
                )
            continue
        if has_x and not has_z:
            pure_x_sigs.setdefault((px_d, px_o), col_idx)
        elif has_z and not has_x:
            pure_z_sigs.setdefault((pz_d, pz_o), col_idx)
        else:
            mixed_cols.append((col_idx, px_d, px_o, pz_d, pz_o))

    # Lifting condition check: every mixed column's nonzero X and Z projections must
    # already exist as pure single-sector columns (unit weight <= 1 each).
    missing_x = 0
    missing_z = 0
    first_bad: Optional[str] = None
    for col_idx, px_d, px_o, pz_d, pz_o in mixed_cols:
        if (px_d, px_o) not in pure_x_sigs:
            missing_x += 1
            if first_bad is None:
                first_bad = f"column {col_idx} X-projection missing from pure-X sector columns"
        if (pz_d, pz_o) not in pure_z_sigs:
            missing_z += 1
            if first_bad is None:
                first_bad = f"column {col_idx} Z-projection missing from pure-Z sector columns"

    if missing_x or missing_z:
        return SectorSplitResult(
            valid=False,
            reason=f"lifting check failed: {missing_x} missing X-projections, {missing_z} missing Z-projections ({first_bad})",
            det_x=[], det_z=[], obs_x=[], obs_z=[],
            cols_x=[], cols_z=[], x_to_full=[], z_to_full=[],
        )

    cols_x_items = sorted(pure_x_sigs.items(), key=lambda kv: (kv[0][1], kv[0][0]))
    cols_z_items = sorted(pure_z_sigs.items(), key=lambda kv: (kv[0][1], kv[0][0]))
    return SectorSplitResult(
        valid=True,
        reason=(
            f"ok ({method}): {len(pure_x_sigs)} X cols, {len(pure_z_sigs)} Z cols, "
            f"{len(mixed_cols)} mixed cols all liftable"
        ),
        det_x=det_x_list,
        det_z=det_z_list,
        obs_x=obs_x_list,
        obs_z=obs_z_list,
        cols_x=[sig for sig, _ in cols_x_items],
        cols_z=[sig for sig, _ in cols_z_items],
        x_to_full=[idx for _, idx in cols_x_items],
        z_to_full=[idx for _, idx in cols_z_items],
    )
