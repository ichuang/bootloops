"""Zero-float gadget-to-Season-0-card pipeline and referee-DEM export adapter.

Strictly zero-float and zero ``ast.Div`` (``/``) inside this module.
Converts a gadget specification dict ``(hx, hz, ports, split_frame, cycle_layers, ...)``
into Season 0 competition card ``.stim`` contexts (``ppm_in_z``, ``ppm_in_z_wit``,
``ppm_in_x``, ``ppm_in_x_wit``) with ``r_in`` / ``r_out`` memory padding, wraps
``ftqc_distance`` referee-DEM export (with optional Stim DEM symptom-set cross-check),
and wraps structural checks from ``competition/verify_card.py``.
"""
from __future__ import annotations

import hashlib
import json
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from . import SCHEMA_PIPELINE
from .coverage import assert_no_floats, dump_json_strict


@dataclass(frozen=True)
class GadgetSpec:
    """Minimal gadget specification accepted by the Season 0 card adapter."""

    gadget_id: str
    n_data: int
    hx: Tuple[int, ...]
    hz: Tuple[int, ...]
    n_ancilla: int
    ports: Tuple[int, ...]
    split_frame: Dict[str, Any]
    cycle_layers: Tuple[Tuple[Tuple[str, Tuple[int, ...]], ...], ...]
    basis: str = "Z"
    logical_op_bits: int = 0
    r_in: int = 12
    r_out: int = 12
    r_merged: int = 10
    ref_qubits: Tuple[int, ...] = ()
    x_stab_ancillas: Tuple[int, ...] = ()
    z_stab_ancillas: Tuple[int, ...] = ()
    gauge_ancillas: Tuple[int, ...] = ()
    readout_meas_groups: Tuple[Tuple[int, ...], ...] = ()
    obs_meas_groups: Tuple[Tuple[int, ...], ...] = ()


def _supp_bits(mask: int) -> List[int]:
    out: List[int] = []
    cur = int(mask)
    while cur:
        lsb = cur & -cur
        out.append(lsb.bit_length() - 1)
        cur ^= lsb
    return out


def _dot_gf2(a: int, b: int) -> int:
    return (a & b).bit_count() & 1


def validate_gadget_spec(spec: Dict[str, Any]) -> Dict[str, Any]:
    """Check CSS commutation, port bounds, and disjoint-qubit ticks on a gadget spec dict."""
    n_data = int(spec["n_data"])
    n_anc = int(spec.get("n_ancilla", 0))
    n_total = n_data + n_anc
    hx = [int(r) for r in spec["hx"]]
    hz = [int(r) for r in spec["hz"]]
    ports = [int(p) for p in spec.get("ports", [])]
    cycle_layers = spec.get("cycle_layers", [])

    errors: List[str] = []
    for i, rx in enumerate(hx):
        if rx.bit_length() > n_total:
            errors.append(f"hx[{i}] exceeds n_total={n_total}")
        for j, rz in enumerate(hz):
            if _dot_gf2(rx, rz):
                errors.append(f"CSS anticommutation hx[{i}] vs hz[{j}]")
                if len(errors) >= 8:
                    break
        if len(errors) >= 8:
            break

    for p in ports:
        if p < 0 or p >= n_data:
            errors.append(f"port qubit {p} out of data range 0..{n_data - 1}")

    for t_idx, layer in enumerate(cycle_layers):
        used: Set[int] = set()
        for gate_item in layer:
            op_name = str(gate_item[0]).upper()
            qs = [int(q) for q in gate_item[1]]
            for q in qs:
                if q < 0 or q >= n_total:
                    errors.append(f"tick {t_idx} gate {op_name} qubit {q} out of 0..{n_total - 1}")
                if q in used:
                    errors.append(f"tick {t_idx} qubit {q} used more than once")
                used.add(q)

    return {
        "valid": len(errors) == 0,
        "n_data": n_data,
        "n_ancilla": n_anc,
        "n_total": n_total,
        "n_hx": len(hx),
        "n_hz": len(hz),
        "n_ports": len(ports),
        "n_ticks_per_cycle": len(cycle_layers),
        "errors": errors,
    }


def _render_layer_lines(layer: Sequence[Tuple[str, Sequence[int]]]) -> List[str]:
    lines: List[str] = []
    for op_name, qs in layer:
        if qs:
            lines.append(f"{op_name} " + " ".join(str(int(q)) for q in qs))
    return lines


def _emit_memory_cycle_lines(
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc: Sequence[int],
    z_anc: Sequence[int],
    rounds: int,
    *,
    tag: str = "",
) -> Tuple[List[str], int]:
    """Emit a simple deterministic CSS syndrome-extraction cycle (used when caller supplies only H_X, H_Z)."""
    lines: List[str] = []
    meas_count = 0
    if tag:
        lines.append(f"# {tag}")
    for _r in range(rounds):
        if x_anc:
            lines.append("RX " + " ".join(str(q) for q in x_anc))
        if z_anc:
            lines.append("R " + " ".join(str(q) for q in z_anc))
        lines.append("TICK")
        for a, row in zip(x_anc, hx):
            qs = _supp_bits(row)
            if qs:
                pairs: List[str] = []
                for d in qs:
                    pairs.append(str(a))
                    pairs.append(str(d))
                lines.append("CX " + " ".join(pairs))
                lines.append("TICK")
        for a, row in zip(z_anc, hz):
            qs = _supp_bits(row)
            if qs:
                pairs = []
                for d in qs:
                    pairs.append(str(d))
                    pairs.append(str(a))
                lines.append("CX " + " ".join(pairs))
                lines.append("TICK")
        if x_anc:
            lines.append("MX " + " ".join(str(q) for q in x_anc))
            meas_count += len(x_anc)
        if z_anc:
            lines.append("M " + " ".join(str(q) for q in z_anc))
            meas_count += len(z_anc)
        lines.append("TICK")
    return lines, meas_count


def build_card_context_text(
    spec: Dict[str, Any],
    context_kind: str,
    *,
    r_in: int = 1,
    r_out: int = 1,
    r_merged: int = 1,
    include_zones: bool = True,
) -> Dict[str, Any]:
    """Render one Season 0 card ``.stim`` context string from a gadget specification.

    ``context_kind`` in ``{"ppm_in_z", "ppm_in_z_wit", "ppm_in_x", "ppm_in_x_wit"}``.
    If ``spec`` provides explicit ``context_stim_overrides[context_kind]``, that text is
    wrapped directly with its declared metadata. Otherwise, if ``spec`` supplies
    ``hx``, ``hz``, ``cycle_layers`` (and optional ``encode_lines`` / ``detectors`` /
    ``observables``), a valid Season 0 zone-structured ``.stim`` text is emitted.
    """
    valid_kinds = ("ppm_in_z", "ppm_in_z_wit", "ppm_in_x", "ppm_in_x_wit")
    if context_kind not in valid_kinds:
        raise ValueError(f"Unsupported context_kind {context_kind!r}; expected one of {valid_kinds}")

    val = validate_gadget_spec(spec)
    if not val["valid"]:
        raise ValueError(f"Invalid gadget spec: {val['errors']}")

    overrides = spec.get("context_stim_overrides") or {}
    if context_kind in overrides:
        text = str(overrides[context_kind])
        return {
            "schema": SCHEMA_PIPELINE,
            "context_id": context_kind,
            "basis": "Z" if "_z" in context_kind else "X",
            "is_witness_context": context_kind.endswith("_wit"),
            "r_in_rounds": int(r_in),
            "r_out_rounds": int(r_out),
            "r_merged_rounds": int(r_merged),
            "stim_text": text,
            "stim_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
            "source": "explicit_override",
        }

    n_data = int(spec["n_data"])
    hx = [int(r) for r in spec["hx"]]
    hz = [int(r) for r in spec["hz"]]
    basis = "Z" if "_z" in context_kind else "X"
    is_wit = context_kind.endswith("_wit")
    ref_qs = [int(q) for q in spec.get("ref_qubits", ())]
    cycle_layers = spec.get("cycle_layers") or []

    lines: List[str] = []
    if ref_qs:
        lines.append("#!REF_QUBITS " + " ".join(str(q) for q in ref_qs))

    if include_zones:
        lines.append("ZONE_ENCODE")
    encode_lines = spec.get("encode_lines") or []
    if encode_lines:
        lines.extend(str(ln) for ln in encode_lines)
    else:
        prep_op = "R" if basis == "Z" else "RX"
        lines.append(f"{prep_op} " + " ".join(str(q) for q in range(n_data)))
        lines.append("TICK")

    if include_zones:
        lines.append("ZONE_BODY")

    meas_idx = 0
    if cycle_layers:
        for _r in range(int(r_in)):
            for layer in cycle_layers:
                lines.extend(_render_layer_lines(layer))
                for op_name, qs in layer:
                    if str(op_name).upper() in ("M", "MX", "MR", "MRX"):
                        meas_idx += len(qs)
                lines.append("TICK")
        for _r in range(int(r_merged)):
            for layer in cycle_layers:
                lines.extend(_render_layer_lines(layer))
                for op_name, qs in layer:
                    if str(op_name).upper() in ("M", "MX", "MR", "MRX"):
                        meas_idx += len(qs)
                lines.append("TICK")
        for _r in range(int(r_out)):
            for layer in cycle_layers:
                lines.extend(_render_layer_lines(layer))
                for op_name, qs in layer:
                    if str(op_name).upper() in ("M", "MX", "MR", "MRX"):
                        meas_idx += len(qs)
                lines.append("TICK")
    else:
        x_anc = list(range(n_data, n_data + len(hx)))
        z_anc = list(range(n_data + len(hx), n_data + len(hx) + len(hz)))
        in_lines, mc_in = _emit_memory_cycle_lines(hx, hz, x_anc, z_anc, int(r_in), tag="r_in")
        mg_lines, mc_mg = _emit_memory_cycle_lines(hx, hz, x_anc, z_anc, int(r_merged), tag="r_merged")
        out_lines, mc_out = _emit_memory_cycle_lines(hx, hz, x_anc, z_anc, int(r_out), tag="r_out")
        lines.extend(in_lines)
        lines.extend(mg_lines)
        lines.extend(out_lines)
        meas_idx += mc_in + mc_mg + mc_out

    if include_zones:
        lines.append("ZONE_READOUT")
    readout_op = "M" if basis == "Z" else "MX"
    data_ro_start = meas_idx
    lines.append(f"{readout_op} " + " ".join(str(q) for q in range(n_data)))
    meas_idx += n_data

    # Emit detectors (caller-supplied or final readout stabilizers of the measurement basis).
    det_specs = spec.get("detectors")
    if det_specs is not None:
        for d in det_specs:
            refs = " ".join(f"rec[{int(m) - meas_idx}]" for m in d)
            lines.append(f"DETECTOR {refs}".strip())
    else:
        ro_checks = hz if basis == "Z" else hx
        for row in ro_checks:
            qs = _supp_bits(row)
            if qs:
                refs = " ".join(f"rec[{data_ro_start + q - meas_idx}]" for q in qs if q < n_data)
                if refs:
                    lines.append(f"DETECTOR {refs}")

    # Emit observables (ppm_in_z/x: [outcome, L0..Lk-1]; _wit: [outcome, dummy=0]).
    obs_specs = spec.get("observables")
    if obs_specs is not None:
        for oid, o in enumerate(obs_specs):
            refs = " ".join(f"rec[{int(m) - meas_idx}]" for m in o)
            lines.append(f"OBSERVABLE_INCLUDE({oid}) {refs}".strip())
    else:
        logical_mask = int(spec.get("logical_op_bits", 0))
        lqs = [q for q in _supp_bits(logical_mask) if q < n_data]
        if lqs:
            refs = " ".join(f"rec[{data_ro_start + q - meas_idx}]" for q in lqs)
            lines.append(f"OBSERVABLE_INCLUDE(0) {refs}")
            if is_wit:
                lines.append("OBSERVABLE_INCLUDE(1)")
            else:
                lines.append(f"OBSERVABLE_INCLUDE(1) {refs}")

    text = "\n".join(lines) + "\n"
    return {
        "schema": SCHEMA_PIPELINE,
        "context_id": context_kind,
        "basis": basis,
        "is_witness_context": is_wit,
        "r_in_rounds": int(r_in),
        "r_out_rounds": int(r_out),
        "r_merged_rounds": int(r_merged),
        "n_data": n_data,
        "n_meas_total": meas_idx,
        "stim_text": text,
        "stim_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "source": "synthesized_css_padding",
    }


def export_gadget_contexts(
    spec: Dict[str, Any],
    *,
    r_in: int = 1,
    r_out: int = 1,
    r_merged: int = 1,
    include_zones: bool = True,
) -> Dict[str, Dict[str, Any]]:
    """Build all four Season 0 PPM_IN contexts from a gadget specification."""
    return {
        kind: build_card_context_text(
            spec,
            kind,
            r_in=r_in,
            r_out=r_out,
            r_merged=r_merged,
            include_zones=include_zones,
        )
        for kind in ("ppm_in_z", "ppm_in_z_wit", "ppm_in_x", "ppm_in_x_wit")
    }


def cross_check_dem_symptom_sets(
    ref_columns: Sequence[Tuple[Sequence[int], int]],
    stim_text: str,
    n_det: int,
    n_obs: int,
) -> Dict[str, Any]:
    """Cross-check referee DEM columns against ``stim.DetectorErrorModel`` symptom sets (P2)."""
    from ftqc_distance.dem_export import stim_crosscheck_dem

    norm_cols = [(tuple(int(d) for d in ds), int(o)) for ds, o in ref_columns]
    return stim_crosscheck_dem(stim_text, norm_cols, int(n_det), int(n_obs))


def export_referee_dem_for_card_context(
    card_dir: Path,
    context_id: str,
    competition_root: Path,
    *,
    p_num: int = 1,
    p_den: int = 1000,
    stim_crosscheck: bool = True,
    include_columns: bool = True,
    include_stim_text: bool = False,
) -> Dict[str, Any]:
    """Wrap ``ftqc_distance.dem_export.export_card_context`` with zero-float parameters."""
    from ftqc_distance.dem_export import export_card_context

    return export_card_context(
        Path(card_dir),
        context_id,
        Path(competition_root),
        p_override=Fraction(int(p_num), int(p_den)),
        stim_crosscheck=stim_crosscheck,
        include_columns=include_columns,
        include_stim_text=include_stim_text,
    )


def export_referee_dem_for_stim(
    stim_path: Path,
    *,
    include_columns: bool = True,
) -> Dict[str, Any]:
    """Wrap ``ftqc_distance.dem_export.export_stim_circuit_dem``."""
    from ftqc_distance.dem_export import export_stim_circuit_dem

    return export_stim_circuit_dem(Path(stim_path), include_columns=include_columns)


def verify_card_structure(
    card_dir: Path,
    competition_root: Path,
) -> Dict[str, Any]:
    """Structural check wrapper around ``competition/verify_card.py`` helpers (zero-float)."""
    comp_s = str(Path(competition_root).resolve())
    if comp_s not in sys.path:
        sys.path.insert(0, comp_s)
    from verifier.io_utils import file_sha256, load_json_strict as ref_load, safe_resolve_inside
    import verify_card as vc

    card_dir = Path(card_dir)
    card_path = safe_resolve_inside(card_dir, "card.json")
    card = ref_load(card_path, allow_floats=False)
    contract = vc.load_contract(str(card["contract"]))
    computed_digest = vc.compute_card_digest(card_dir, card)
    declared_digest = str(card.get("card_digest", ""))

    missing_files: List[str] = []
    ctx_count = 0
    for pe in card.get("primitives", []):
        for ctx in pe.get("contexts", []):
            ctx_count += 1
            rel = str(ctx["circuit_path"])
            try:
                p = safe_resolve_inside(card_dir, rel)
                if not p.is_file():
                    missing_files.append(rel)
            except Exception:
                missing_files.append(rel)

    res = {
        "schema": SCHEMA_PIPELINE,
        "card_id": str(card.get("card_id", "")),
        "contract": str(card.get("contract", "")),
        "contract_p": str(contract.get("p", "")),
        "n_primitives": len(card.get("primitives", [])),
        "n_contexts": ctx_count,
        "digest_match": computed_digest == declared_digest,
        "computed_digest": computed_digest,
        "declared_digest": declared_digest,
        "missing_files": missing_files,
        "card_json_sha256": file_sha256(card_path),
    }
    assert_no_floats(res)
    return res
