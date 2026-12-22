"""Dual-lineage witness replay and competition challenge-file emission.

Lineage 1 (referee): exact integer XOR over the referee DEM columns, enforcing
  distinct `dem_indices`, zero detector syndrome, nonzero observable flip, and
  (when provenance is supplied) distinct physical fault locations.
Lineage 2 (Stim): injects concrete deterministic Pauli errors into the noiseless
  Stim circuit at each mechanism's physical location and propagates forward using
  Stim's TableauSimulator / PauliFrame, checking silent detectors and flipped
  logical observables.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .receipts import dump_json_strict


def replay_referee_dem(
    columns: Sequence[Tuple[Sequence[int], int]],
    n_det: int,
    n_obs: int,
    dem_indices: Sequence[int],
    *,
    provenance: Optional[Sequence[Dict[str, Any]]] = None,
) -> Tuple[bool, str, Optional[List[Dict[str, Any]]]]:
    """Verify undetectable logical witness in the referee DEM (exact integer XOR)."""
    if not dem_indices:
        return False, "empty witness", None
    idx_list = [int(i) for i in dem_indices]
    if len(set(idx_list)) != len(idx_list):
        return False, "duplicate dem_indices in witness", None

    obs_mask = (1 << n_obs) - 1
    det_par: Set[int] = set()
    obs_par = 0
    for idx in idx_list:
        if not (0 <= idx < len(columns)):
            return False, f"dem_index {idx} out of range 0..{len(columns)-1}", None
        dets, o = columns[idx]
        for d in dets:
            if d in det_par:
                det_par.remove(d)
            else:
                det_par.add(d)
        obs_par ^= int(o) & obs_mask

    if det_par:
        return False, f"nonzero syndrome ({sorted(det_par)[:6]})", None
    if obs_par == 0:
        return False, "observable flip is zero", None

    chosen_sources: Optional[List[Dict[str, Any]]] = None
    if provenance is not None:
        # Greedily assign distinct physical locations (op_loc, tuple(qubits)).
        used_sites: Set[Tuple[int, Tuple[int, ...]]] = set()
        chosen_sources = []
        for idx in idx_list:
            sources = provenance[idx].get("sources") or []
            picked = None
            for s in sources:
                site = (int(s["loc"]), tuple(int(q) for q in s["qubits"]))
                if site not in used_sites:
                    used_sites.add(site)
                    picked = s
                    break
            if picked is None:
                return (
                    False,
                    f"no distinct physical location available for dem_index {idx}",
                    None,
                )
            chosen_sources.append(picked)

    return True, f"valid undetectable witness of weight {len(idx_list)} (obs={obs_par})", chosen_sources


def replay_stim_paulis(
    noisy_ops: Sequence[Tuple[Any, ...]],
    dets: Sequence[Sequence[int]],
    obs: Sequence[Sequence[int]],
    injected_sources: Sequence[Dict[str, Any]],
) -> Tuple[bool, str]:
    """Replay concrete Pauli faults deterministically through Stim's noiseless simulator."""
    try:
        import stim
    except ImportError:
        return False, "stim not installed for replay lineage 2"

    # Build a noiseless Stim circuit inserting PAULI_CHANNEL / deterministic X,Y,Z gates
    # at each injected source's exact `loc` in noisy_ops.
    by_loc: Dict[int, List[Dict[str, Any]]] = {}
    for s in injected_sources:
        by_loc.setdefault(int(s["loc"]), []).append(s)

    lines: List[str] = []
    n_meas = 0
    for loc, op in enumerate(noisy_ops):
        k = op[0]
        if loc in by_loc:
            for s in by_loc[loc]:
                qubits = s["qubits"]
                pauli = str(s["pauli"])
                for q, p in zip(qubits, pauli):
                    if p != "I":
                        lines.append(f"{p} {int(q)}")
        if k in ("M", "MX"):
            qs = op[1]
            n_meas += len(qs)
            lines.append(f"{k} " + " ".join(str(q) for q in qs))
        elif k in ("R", "RX", "H", "S", "CX", "CZ"):
            lines.append(f"{k} " + " ".join(str(q) for q in op[1]))
        elif k == "Sdg":
            lines.append("S_DAG " + " ".join(str(q) for q in op[1]))
        elif k in ("XE", "ZE", "D1", "D2"):
            # Noiseless circuit skips stochastic noise channels; injected Paulis already inserted.
            pass
        else:
            return False, f"unsupported op {k!r}"

    for d in dets:
        lines.append("DETECTOR " + " ".join(f"rec[{m - n_meas}]" for m in d))
    for j, o in enumerate(obs):
        lines.append(f"OBSERVABLE_INCLUDE({j}) " + " ".join(f"rec[{m - n_meas}]" for m in o))

    try:
        sc = stim.Circuit("\n".join(lines) + "\n")
        sampler = sc.compile_detector_sampler()
        det_s, obs_s = sampler.sample(shots=1, separate_observables=True)
    except Exception as exc:
        return False, f"Stim replay failed: {exc}"

    fired = [int(i) for i in range(det_s.shape[1]) if bool(det_s[0, i])]
    flipped = [int(j) for j in range(obs_s.shape[1]) if bool(obs_s[0, j])]
    if fired:
        return False, f"Stim replay fired detectors: {fired[:8]}"
    if not flipped:
        return False, "Stim replay did not flip any logical observable"
    return True, f"Stim replay silent, flipped observables {flipped}"


def replay_dual_witness(
    columns: Sequence[Tuple[Sequence[int], int]],
    n_det: int,
    n_obs: int,
    dem_indices: Sequence[int],
    *,
    provenance: Optional[Sequence[Dict[str, Any]]] = None,
    noisy_ops: Optional[Sequence[Tuple[Any, ...]]] = None,
    dets: Optional[Sequence[Sequence[int]]] = None,
    obs: Optional[Sequence[Sequence[int]]] = None,
    stim_text_noiseless: Optional[str] = None,
) -> Dict[str, Any]:
    """Run both replay lineages and return an integer-only replay receipt."""
    ok_ref, msg_ref, chosen = replay_referee_dem(
        columns, n_det, n_obs, dem_indices, provenance=provenance
    )
    ok_stim = False
    msg_stim = "skipped"
    if ok_ref and chosen is not None and noisy_ops is not None and dets is not None and obs is not None:
        ok_stim, msg_stim = replay_stim_paulis(noisy_ops, dets, obs, chosen)
    elif ok_ref and stim_text_noiseless is not None:
        # Standalone Stim DEM-only replay: xor via Stim? Checked via independent Stim DEM parity.
        try:
            import stim
            sc = stim.Circuit(stim_text_noiseless)
            dem = sc.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)
            det_par: Set[int] = set()
            obs_par = 0
            idx_set = set(int(i) for i in dem_indices)
            # Note: caller supplies column signatures aligned to referee DEM.
            err_sigs = []
            for inst in dem.flattened():
                if inst.type != "error":
                    continue
                ds: Set[int] = set()
                oi = 0
                for t in inst.targets_copy():
                    if t.is_relative_detector_id():
                        ds.symmetric_difference_update((t.val,))
                    elif t.is_logical_observable_id():
                        oi ^= 1 << t.val
                if ds or oi:
                    err_sigs.append((tuple(sorted(ds)), oi))
            err_sigs = sorted(set(err_sigs), key=lambda t: (t[1], t[0]))
            for idx in idx_set:
                d_t, o_t = err_sigs[idx]
                det_par.symmetric_difference_update(d_t)
                obs_par ^= o_t
            ok_stim = (not det_par) and (obs_par != 0)
            msg_stim = "Stim DEM parity ok" if ok_stim else f"Stim DEM mismatch det={len(det_par)} obs={obs_par}"
        except Exception as exc:
            ok_stim = False
            msg_stim = f"Stim replay error: {exc}"

    return {
        "dem_indices": sorted(int(i) for i in dem_indices),
        "weight": len(dem_indices),
        "replay_referee_ok": ok_ref,
        "replay_referee_msg": msg_ref,
        "replay_stim_ok": ok_stim,
        "replay_stim_msg": msg_stim,
    }


def write_challenge_json(dem_indices: Sequence[int], out_path: Path) -> Dict[str, Any]:
    """Emit competition `verify_card.py --challenge-witness` JSON (integer-only)."""
    idxs = sorted(int(i) for i in dem_indices)
    if len(set(idxs)) != len(idxs):
        raise ValueError("Challenge witness must have distinct dem_indices")
    payload = {"dem_indices": idxs, "weight": len(idxs)}
    dump_json_strict(payload, out_path)
    return payload
