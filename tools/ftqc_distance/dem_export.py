"""Referee-DEM export with merged-mechanism provenance, Stim cross-check, and CSS sector split.

Matches the competition referee's exact column indexing (verify_card.py):
  - n_det > 512:  sorted by (obs_int, dets_part)   [backward_sweep_sparse]
  - n_det <= 512: sorted by det_bits | (obs_bits << n_det) [merge_dem]

All numbers serialized to JSON are integers, hex SHA-256 digests, or exact
Fraction strings (zero IEEE-754 floats).
"""
from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from . import EXPORT_SCHEMA
from .receipts import dump_json_strict, sha256_bytes, sha256_json
from .sectors import SectorSplitResult, check_and_split_css_sectors

PAULIS1 = ("X", "Y", "Z")
PAULIS2 = tuple((a, b) for a in "IXYZ" for b in "IXYZ" if (a, b) != ("I", "I"))


def _add_competition_path(competition_root: Path) -> None:
    s = str(Path(competition_root).resolve())
    if s not in sys.path:
        sys.path.insert(0, s)


def noisy_ops_to_stim_text(
    noisy_ops: Sequence[Tuple[Any, ...]],
    dets: Sequence[Sequence[int]],
    obs: Sequence[Sequence[int]],
    *,
    noisy: bool = True,
) -> str:
    """Emit a Stim circuit text from referee (noisy_ops, dets, obs).

    When `noisy=True`, noise probabilities are written as fixed decimal `0.001`
    (or the float of Fraction p) solely for Stim's topological DEM extraction;
    they never enter certified receipts.
    """
    lines: List[str] = []
    n_meas = 0
    for op in noisy_ops:
        k = op[0]
        if k in ("M", "MX"):
            qs = op[1]
            n_meas += len(qs)
            lines.append(f"{k} " + " ".join(str(q) for q in qs))
        elif k in ("R", "RX", "H", "S", "CX", "CZ"):
            qs = op[1]
            lines.append(f"{k} " + " ".join(str(q) for q in qs))
        elif k == "Sdg":
            qs = op[1]
            lines.append("S_DAG " + " ".join(str(q) for q in qs))
        elif k == "XE":
            if noisy:
                p_val = float(op[1])
                if p_val > 0.0:
                    lines.append(f"X_ERROR({p_val:.12g}) " + " ".join(str(q) for q in op[2]))
        elif k == "ZE":
            if noisy:
                p_val = float(op[1])
                if p_val > 0.0:
                    lines.append(f"Z_ERROR({p_val:.12g}) " + " ".join(str(q) for q in op[2]))
        elif k == "D1":
            if noisy:
                p_val = float(op[1])
                if p_val > 0.0:
                    lines.append(f"DEPOLARIZE1({p_val:.12g}) " + " ".join(str(q) for q in op[2]))
        elif k == "D2":
            if noisy:
                p_val = float(op[1])
                if p_val > 0.0:
                    lines.append(f"DEPOLARIZE2({p_val:.12g}) " + " ".join(str(q) for q in op[2]))
        else:
            raise ValueError(f"Unsupported op for Stim export: {k!r}")

    for d in dets:
        if d:
            lines.append("DETECTOR " + " ".join(f"rec[{m - n_meas}]" for m in d))
        else:
            lines.append("DETECTOR")
    for j, o in enumerate(obs):
        if o:
            lines.append(f"OBSERVABLE_INCLUDE({j}) " + " ".join(f"rec[{m - n_meas}]" for m in o))
    return "\n".join(lines) + "\n"


def _sparse_sweep_with_provenance(
    noisy_ops: Sequence[Tuple[Any, ...]],
    nq: int,
    dets: Sequence[Sequence[int]],
    obs: Sequence[Sequence[int]],
    *,
    max_sources_per_col: int = 8,
) -> Tuple[Set[int], List[Tuple[Tuple[int, ...], int]], List[Dict[str, Any]]]:
    """Run referee-exact sparse backward sweep keeping merged-mechanism provenance.

    For each merged column we record:
      - `multiplicity`: total number of elementary mechanisms merged into this column
      - `sources`: up to `max_sources_per_col` concrete physical fault specs
        `{"loc": op_loc, "qubits": [...], "pauli": "X"|"Z"|"Y"|"IX"|...}`
        so witness replay can inject a distinct physical Pauli at a concrete location.
      - `source_locs`: all distinct physical op locations (actually, per-qubit-gate sites)
        for choosing conflict-free physical realizations on multi-fault witnesses.
    """
    mm: Dict[int, List[int]] = {}
    for j, ms in enumerate(list(dets) + list(obs)):
        for m_idx in ms:
            mm.setdefault(m_idx, []).append(j)

    def _toggle_list(s: Set[int], items: Sequence[int]) -> None:
        for idx in items:
            if idx in s:
                s.remove(idx)
            else:
                s.add(idx)

    Xs: List[Set[int]] = [set() for _ in range(nq)]
    Zs: List[Set[int]] = [set() for _ in range(nq)]
    m = sum(len(op[1]) for op in noisy_ops if op[0] in ("M", "MX"))
    nondet: Set[int] = set()
    n_det = len(dets)

    # raw_acc[(dets_part, obs_int)] -> dict(mult=int, sources=list)
    raw_acc: Dict[Tuple[Tuple[int, ...], int], Dict[str, Any]] = {}

    # Map noiseless op index! Note: replay injects Paulis right after/before gates
    # in noisy_ops coordinates, which are deterministic integers.
    def _record(s: Set[int], loc: int, qubits: Sequence[int], pauli: str) -> None:
        if not s:
            return
        # Track full key before nondet filtering (we filter observables later)
        # Wait: matching referee backward_sweep_sparse exactly:
        # nondet is only fully known AFTER sweeping all ops to the beginning!
        k = tuple(sorted(s))
        ent = raw_acc.get(k)  # type: ignore[arg-type]
        if ent is None:
            raw_acc[k] = {  # type: ignore[index]
                "mult": 1,
                "sources": [{"loc": loc, "qubits": list(qubits), "pauli": pauli}],
            }
        else:
            ent["mult"] += 1
            if len(ent["sources"]) < max_sources_per_col:
                ent["sources"].append({"loc": loc, "qubits": list(qubits), "pauli": pauli})

    for loc in range(len(noisy_ops) - 1, -1, -1):
        op = noisy_ops[loc]
        k = op[0]
        if k == "M":
            for q in reversed(op[1]):
                m -= 1
                nondet.update(Xs[q])
                items = mm.get(m)
                if items:
                    _toggle_list(Zs[q], items)
        elif k == "MX":
            for q in reversed(op[1]):
                m -= 1
                nondet.update(Zs[q])
                items = mm.get(m)
                if items:
                    _toggle_list(Xs[q], items)
        elif k == "R":
            for q in op[1]:
                nondet.update(Xs[q])
                Xs[q].clear()
                Zs[q].clear()
        elif k == "RX":
            for q in op[1]:
                nondet.update(Zs[q])
                Xs[q].clear()
                Zs[q].clear()
        elif k == "H":
            for q in op[1]:
                Xs[q], Zs[q] = Zs[q], Xs[q]
        elif k in ("S", "Sdg"):
            for q in op[1]:
                Zs[q] ^= Xs[q]
        elif k == "CX":
            t = op[1]
            for i in range(0, len(t), 2):
                c, tg = t[i], t[i + 1]
                Xs[tg] ^= Xs[c]
                Zs[c] ^= Zs[tg]
        elif k == "CZ":
            t = op[1]
            for i in range(0, len(t), 2):
                a, b = t[i], t[i + 1]
                Zs[a] ^= Xs[b]
                Zs[b] ^= Xs[a]
        elif k == "XE":
            if op[1] > 0:
                for q in op[2]:
                    _record(Zs[q], loc, (q,), "X")
        elif k == "ZE":
            if op[1] > 0:
                for q in op[2]:
                    _record(Xs[q], loc, (q,), "Z")
        elif k == "D1":
            if op[1] > 0:
                for q in op[2]:
                    xq, zq = Xs[q], Zs[q]
                    _record(zq, loc, (q,), "X")
                    _record(xq ^ zq, loc, (q,), "Y")
                    _record(xq, loc, (q,), "Z")
        elif k == "D2":
            if op[1] > 0:
                t = op[2]
                for i in range(0, len(t), 2):
                    a, b = t[i], t[i + 1]
                    xa, za = Xs[a], Zs[a]
                    xb, zb = Xs[b], Zs[b]
                    ya = xa ^ za
                    yb = xb ^ zb
                    sa_map = (("I", set()), ("X", za), ("Y", ya), ("Z", xa))
                    sb_map = (("I", set()), ("X", zb), ("Y", yb), ("Z", xb))
                    for pa, sa in sa_map:
                        for pb, sb in sb_map:
                            if pa == "I" and pb == "I":
                                continue
                            sig = sa if pb == "I" else (sb if pa == "I" else (sa ^ sb))
                            _record(sig, loc, (a, b), pa + pb)
        else:
            raise ValueError(f"Unsupported op in _sparse_sweep_with_provenance: {k!r}")

    for q in range(nq):
        nondet.update(Xs[q])

    # Project onto deterministic detectors and observables, matching referee exactly.
    merged: Dict[Tuple[Tuple[int, ...], int], Dict[str, Any]] = {}
    for key, ent in raw_acc.items():
        dets_part = tuple(idx for idx in key if idx < n_det)  # type: ignore[operator]
        obs_int = 0
        for idx in key:
            if idx >= n_det and idx not in nondet:  # type: ignore[operator]
                obs_int |= 1 << (idx - n_det)  # type: ignore[operator]
        if not dets_part and obs_int == 0:
            continue
        mk = (dets_part, obs_int)
        prev = merged.get(mk)
        if prev is None:
            merged[mk] = {"mult": ent["mult"], "sources": list(ent["sources"])}
        else:
            prev["mult"] += ent["mult"]
            for s in ent["sources"]:
                if len(prev["sources"]) >= max_sources_per_col:
                    break
                prev["sources"].append(s)

    # Match verify_card.py EXACT sorting convention so dem_indices agree 1-to-1!
    if n_det > 512:
        ordered_keys = sorted(merged.keys(), key=lambda t: (t[1], t[0]))
    else:
        def _bitmask_key(t: Tuple[Tuple[int, ...], int]) -> int:
            d_bits = 0
            for idx in t[0]:
                d_bits |= 1 << idx
            return d_bits | (t[1] << n_det)
        ordered_keys = sorted(merged.keys(), key=_bitmask_key)

    columns = list(ordered_keys)
    provenance = [merged[k] for k in ordered_keys]
    return nondet, columns, provenance


def stim_crosscheck_dem(
    stim_text: str,
    columns: Sequence[Tuple[Tuple[int, ...], int]],
    n_det: int,
    n_obs: int,
) -> Dict[str, Any]:
    """Build Stim DEM without decomposition and require exact symptom-set equality."""
    try:
        import stim
    except ImportError:
        return {"status": "skipped", "reason": "stim not installed"}
    try:
        sc = stim.Circuit(stim_text)
        dem = sc.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)
    except Exception as exc:
        return {"status": "DISAGREES", "reason": f"Stim rejected circuit: {exc}"}

    stim_sigs: Set[Tuple[Tuple[int, ...], int]] = set()
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        det_set: Set[int] = set()
        obs_int = 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dv = t.val
                if dv in det_set:
                    det_set.remove(dv)
                else:
                    det_set.add(dv)
            elif t.is_logical_observable_id():
                obs_int ^= 1 << t.val
        if det_set or obs_int:
            stim_sigs.add((tuple(sorted(det_set)), obs_int))

    ref_sigs = set(columns)
    only_ref = ref_sigs - stim_sigs
    only_stim = stim_sigs - ref_sigs
    if only_ref or only_stim:
        return {
            "status": "DISAGREES",
            "reason": f"{len(only_ref)} only in referee DEM, {len(only_stim)} only in Stim DEM",
            "ref_count": len(ref_sigs),
            "stim_count": len(stim_sigs),
            "only_ref_count": len(only_ref),
            "only_stim_count": len(only_stim),
        }
    return {
        "status": "agrees",
        "stim_version": str(stim.__version__),
        "ref_count": len(ref_sigs),
        "stim_count": len(stim_sigs),
    }


def export_card_context(
    card_dir: Path,
    context_id: str,
    competition_root: Path,
    *,
    p_override: Optional[Fraction] = None,
    stim_crosscheck: bool = True,
    include_columns: bool = True,
    include_stim_text: bool = False,
) -> Dict[str, Any]:
    """Export one competition card context using the referee's exact parser and sweep."""
    _add_competition_path(competition_root)
    from verifier.card_parser import build_noisy_and_noiseless_ops, parse_card_circuit
    from verifier.io_utils import load_json_strict as ref_load, safe_resolve_inside
    from verify_card import load_contract

    card_dir = Path(card_dir)
    card = ref_load(safe_resolve_inside(card_dir, "card.json"), allow_floats=False)
    contract = load_contract(str(card["contract"]))
    p_frac = p_override if p_override is not None else Fraction(str(contract["p"]))

    target_entry = None
    target_ctx = None
    for pe in card["primitives"]:
        for ctx in pe["contexts"]:
            if ctx.get("context_id") == context_id:
                target_entry = pe
                target_ctx = ctx
                break
        if target_ctx is not None:
            break
    if target_ctx is None or target_entry is None:
        raise KeyError(f"Context {context_id!r} not found in {card_dir}")

    is_inj = target_entry["primitive"] == "INJ"
    circ_path = safe_resolve_inside(card_dir, str(target_ctx["circuit_path"]))
    circ_bytes = circ_path.read_bytes()
    circ_sha256 = sha256_bytes(circ_bytes)
    circ_text = circ_bytes.decode("utf-8")

    parsed = parse_card_circuit(circ_text, contract, is_inj=is_inj)
    _, noisy_ops = build_noisy_and_noiseless_ops(parsed, p_frac, is_inj=is_inj)

    nondet, columns, provenance = _sparse_sweep_with_provenance(
        noisy_ops, parsed.nq, parsed.dets, parsed.obs
    )
    n_det = len(parsed.dets)
    n_obs = len(parsed.obs)
    nondet_dets = sorted(idx for idx in nondet if idx < n_det)
    nondet_obs = sorted(idx - n_det for idx in nondet if idx >= n_det)

    stim_text = noisy_ops_to_stim_text(noisy_ops, parsed.dets, parsed.obs, noisy=True)
    stim_check = (
        stim_crosscheck_dem(stim_text, columns, n_det, n_obs)
        if stim_crosscheck
        else {"status": "skipped", "reason": "disabled"}
    )

    sector_res: SectorSplitResult = check_and_split_css_sectors(
        n_det, n_obs, columns, provenance=provenance
    )

    dem_hash_payload = {
        "n_det": n_det,
        "n_obs": n_obs,
        "columns": [[list(d), o] for d, o in columns],
    }
    dem_sha256 = sha256_json(dem_hash_payload)

    max_col_deg = max((len(d) for d, _ in columns), default=0)
    hyperedge_cols = sum(1 for d, _ in columns if len(d) >= 3)

    out: Dict[str, Any] = {
        "schema": EXPORT_SCHEMA,
        "card_id": str(card["card_id"]),
        "card_digest": str(card["card_digest"]),
        "context_id": context_id,
        "primitive": str(target_entry["primitive"]),
        "basis": str(target_ctx.get("basis", "")),
        "contract": str(card["contract"]),
        "p": f"{p_frac.numerator}/{p_frac.denominator}",
        "is_inj": is_inj,
        "circuit_sha256": circ_sha256,
        "dem_sha256": dem_sha256,
        "n_qubits": parsed.nq,
        "n_det": n_det,
        "n_obs": n_obs,
        "n_cols": len(columns),
        "max_col_deg": max_col_deg,
        "hyperedge_cols": hyperedge_cols,
        "nondet_dets": nondet_dets,
        "nondet_obs": nondet_obs,
        "ordering_mode": "sparse_obs_det" if n_det > 512 else "bitmask_int",
        "stim_crosscheck": stim_check,
        "css_sector_split": {
            "valid": sector_res.valid,
            "reason": sector_res.reason,
            "n_det_x": len(sector_res.det_x),
            "n_det_z": len(sector_res.det_z),
            "n_obs_x": len(sector_res.obs_x),
            "n_obs_z": len(sector_res.obs_z),
            "n_cols_x": len(sector_res.cols_x),
            "n_cols_z": len(sector_res.cols_z),
        },
    }
    if include_columns:
        out["columns"] = [[list(d), o] for d, o in columns]
        out["provenance"] = provenance
        if sector_res.valid:
            out["css_sector_split"]["det_x"] = sector_res.det_x
            out["css_sector_split"]["det_z"] = sector_res.det_z
            out["css_sector_split"]["obs_x"] = sector_res.obs_x
            out["css_sector_split"]["obs_z"] = sector_res.obs_z
            out["css_sector_split"]["cols_x"] = [[list(d), o] for d, o in sector_res.cols_x]
            out["css_sector_split"]["cols_z"] = [[list(d), o] for d, o in sector_res.cols_z]
            out["css_sector_split"]["x_to_full"] = sector_res.x_to_full
            out["css_sector_split"]["z_to_full"] = sector_res.z_to_full
    if include_stim_text:
        out["stim_text"] = stim_text
    return out


def export_stim_circuit_dem(
    stim_path: Path,
    *,
    include_columns: bool = True,
) -> Dict[str, Any]:
    """Export a standalone Stim circuit's undecomposed DEM with merged identical mechanisms."""
    import stim

    raw = Path(stim_path).read_bytes()
    circ_sha256 = sha256_bytes(raw)
    circ = stim.Circuit(raw.decode("utf-8"))
    dem = circ.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)
    n_det = int(circ.num_detectors)
    n_obs = int(circ.num_observables)

    merged: Dict[Tuple[Tuple[int, ...], int], int] = {}
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        ds: Set[int] = set()
        oi = 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dv = t.val
                if dv in ds:
                    ds.remove(dv)
                else:
                    ds.add(dv)
            elif t.is_logical_observable_id():
                oi ^= 1 << t.val
        if ds or oi:
            k = (tuple(sorted(ds)), oi)
            merged[k] = merged.get(k, 0) + 1

    columns = sorted(merged.keys(), key=lambda t: (t[1], t[0]))
    dem_sha256 = sha256_json(
        {"n_det": n_det, "n_obs": n_obs, "columns": [[list(d), o] for d, o in columns]}
    )
    out: Dict[str, Any] = {
        "schema": EXPORT_SCHEMA,
        "source_path": str(stim_path),
        "circuit_sha256": circ_sha256,
        "dem_sha256": dem_sha256,
        "n_qubits": int(circ.num_qubits),
        "n_det": n_det,
        "n_obs": n_obs,
        "n_cols": len(columns),
        "max_col_deg": max((len(d) for d, _ in columns), default=0),
        "hyperedge_cols": sum(1 for d, _ in columns if len(d) >= 3),
        "ordering_mode": "sparse_obs_det",
    }
    if include_columns:
        out["columns"] = [[list(d), o] for d, o in columns]
    return out


def write_mtx_files(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    h_path: Path,
    l_path: Path,
) -> None:
    """Write MatrixMarket coordinate binary matrices (H: n_det x n_cols, L: n_obs x n_cols)."""
    n_cols = len(columns)
    h_entries: List[Tuple[int, int]] = []
    l_entries: List[Tuple[int, int]] = []
    for c_idx, (dets, obs_mask) in enumerate(columns, start=1):
        for r in dets:
            h_entries.append((r + 1, c_idx))
        for j in range(n_obs):
            if (obs_mask >> j) & 1:
                l_entries.append((j + 1, c_idx))

    h_path = Path(h_path)
    l_path = Path(l_path)
    h_path.parent.mkdir(parents=True, exist_ok=True)
    l_path.parent.mkdir(parents=True, exist_ok=True)
    with h_path.open("w", encoding="utf-8") as fh:
        fh.write("%%MatrixMarket matrix coordinate pattern general\n")
        fh.write(f"{n_det} {n_cols} {len(h_entries)}\n")
        for r, c in h_entries:
            fh.write(f"{r} {c}\n")
    with l_path.open("w", encoding="utf-8") as fl:
        fl.write("%%MatrixMarket matrix coordinate pattern general\n")
        fl.write(f"{n_obs} {n_cols} {len(l_entries)}\n")
        for r, c in l_entries:
            fl.write(f"{r} {c}\n")


def save_export(export_obj: Dict[str, Any], out_path: Path) -> None:
    dump_json_strict(export_obj, out_path)
