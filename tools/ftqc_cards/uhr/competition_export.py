"""Strict competition v2 Price Card & Interface Card exporter for UHR codes.

Zero IEEE-754 float/complex literals, zero `float()`/`complex()` calls, and zero
`ast.Div` (`/`) anywhere in this module (satisfies BootLoops P7 AST hygiene and
competition `load_json_strict(..., allow_floats=False)`).

Emits:
  * Component cards (`uhr-ftqc-card-v1`, contract `free`, `MEM`, `IO`, `PPM_IN`,
    optional `PPM_X`, no `INJ` per U2-v2 fallback).
  * Interface cards (`uhr-ftqc-interface-v1`, contract `free`, Claim U1 Regime-2
    bridge with exact `lcm(w_A, w_B)` seams, preserved `block_shifted_layers`,
    exact GF(2) `split_frame_Z`, and `maps/{A,B}.json`).

Decoder metadata strictly uses `decoders/run_telescope.py` and
`decoders/telescope_decoder.cpp` (never `"bposd"` in filename or command).
"""

from __future__ import annotations

from fractions import Fraction

import argparse
from collections.abc import Iterable, Sequence
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import stat
import sys
from typing import Any

from ftqc_codes import codes, gf2

from .circuit_ir import TickCircuit, build_choi_encoder
from .hybrid_bridge import build_tanner_chord_ladder_bridge, make_rotated_surface_css
from .schedules import schedule_css_round, schedule_merged_css_round
from .surgery_compiler import (
    _bits,
    _dot,
    _gf2_nullspace_left,
    _gf2_solve_col_linear,
    _gf2_solve_row_combo,
    compile_uhr_memory_context,
)
from .uhr_cards import UHR_ROSTER, load_uhr_code

CARD_SCHEMA = "uhr-ftqc-card-v1"
INTERFACE_SCHEMA = "uhr-ftqc-interface-v1"
PARTIES = ("A", "B")
FREE_CONTRACT_ID = "free"
SUPPORTED_FREE_CONTRACTS = ("free", "free_i10")
SD_I10_CONTRACT_ID = "free/sd-i10/p=1e-3/latency=10"
CONTRACT_IDLE_RATIOS: dict[str, Fraction] = {
    FREE_CONTRACT_ID: Fraction(1, 1),
    SD_I10_CONTRACT_ID: Fraction(1, 10),
}

DEFAULT_DECODER_COMMAND = ["python3", "decoders/run_telescope.py"]
DEFAULT_DECODER_SOURCE_FILES = [
    "decoders/run_telescope.py",
    "decoders/telescope_decoder.cpp",
]
DEFAULT_ANCHORS = ["0.004", "0.003", "0.002"]

_GATE_ALIASES: dict[str, str] = {
    "R": "R",
    "RZ": "R",
    "RX": "RX",
    "H": "H",
    "S": "S",
    "S_DAG": "Sdg",
    "SDG": "Sdg",
    "Sdg": "Sdg",
    "CX": "CX",
    "CNOT": "CX",
    "CZ": "CZ",
    "M": "M",
    "MZ": "M",
    "MX": "MX",
}
_TWO_Q_GATES = frozenset({"CX", "CZ"})
_MEAS_GATES = frozenset({"M", "MX"})
_FORBIDDEN_NOISE_PREFIXES = (
    "DEPOLARIZE",
    "X_ERROR",
    "Y_ERROR",
    "Z_ERROR",
    "PAULI_CHANNEL",
    "CORRELATED_ERROR",
    "E",
    "ELSE_CORRELATED_ERROR",
)

_PLACEHOLDER_RUN_TELESCOPE = (
    "#!/usr/bin/env python3\n"
    '"""PLACEHOLDER FOR STRUCTURAL TESTING ONLY - DO NOT SHIP."""\n'
    "import json\n"
    "import sys\n"
    "\n"
    "\n"
    "def main() -> None:\n"
    "    raw = sys.stdin.read().strip()\n"
    "    if not raw:\n"
    "        return\n"
    "    req = json.loads(raw)\n"
    "    n_obs = int(req.get('n_obs', 0))\n"
    "    shots = req.get('shots', [])\n"
    "    preds = [[0] * n_obs for _ in shots]\n"
    "    sys.stdout.write(json.dumps({'predictions': preds}) + '\\n')\n"
    "\n"
    "\n"
    "if __name__ == '__main__':\n"
    "    main()\n"
)

_PLACEHOLDER_TELESCOPE_CPP = (
    "// PLACEHOLDER FOR STRUCTURAL TESTING ONLY - DO NOT SHIP.\n"
    "int telescope_placeholder_marker() { return 0; }\n"
)


# ---------------------------------------------------------------------------
# Strict zero-float JSON, safe path resolution, and F13 canonical digest
# ---------------------------------------------------------------------------


def _reject_dup_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key forbidden: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite(tok: str) -> Any:
    raise ValueError(f"Non-finite JSON constant forbidden: {tok!r}")


def _reject_float(tok: str) -> Any:
    raise ValueError(f"IEEE-754 float literal forbidden in strict JSON: {tok!r}")


def _require_int(val: Any, label: str = "value") -> int:
    if isinstance(val, bool) or not isinstance(val, int):
        raise ValueError(f"{label}: expected strict int, got {type(val).__name__} ({val!r})")
    return val


def safe_resolve_inside(root: Path, rel: str) -> Path:
    root_p = root.resolve()
    rel_s = str(rel)
    if not rel_s or rel_s.startswith("/") or "\\" in rel_s or "\x00" in rel_s:
        raise ValueError(f"Unsafe relative path: {rel_s!r}")
    parts = rel_s.split("/")
    if any(p in ("", ".", "..") or p.lower() == ".git" for p in parts):
        raise ValueError(f"Path traversal or hidden git segment forbidden: {rel_s!r}")
    cur = root_p
    for i, part in enumerate(parts):
        cur = cur.joinpath(part)
        st = cur.lstat()
        if stat.S_ISLNK(st.st_mode):
            raise ValueError(f"Symlink forbidden in verified tree: {cur}")
        if i < len(parts) - 1:
            if not stat.S_ISDIR(st.st_mode):
                raise ValueError(f"Expected directory at {cur}")
        else:
            if not stat.S_ISREG(st.st_mode):
                raise ValueError(f"Expected regular file at {cur}")
    resolved = cur.resolve()
    resolved.relative_to(root_p)
    return resolved


def load_json_strict(path: str | Path, *, allow_floats: bool = False) -> Any:
    p = Path(path)
    if p.is_symlink():
        raise ValueError(f"Symlink input forbidden: {p}")
    raw = p.read_text(encoding="utf-8")
    kwargs: dict[str, Any] = {
        "object_pairs_hook": _reject_dup_keys,
        "parse_constant": _reject_nonfinite,
    }
    if not allow_floats:
        kwargs["parse_float"] = _reject_float
    return json.loads(raw, **kwargs)


def dump_json_strict(obj: Any, path: str | Path, *, indent: int = 2) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        json.dumps(obj, indent=indent, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def canonical_json_sha256(obj: Any) -> str:
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def file_sha256(path: str | Path) -> str:
    p = Path(path)
    if p.is_symlink():
        raise ValueError(f"Symlink forbidden: {p}")
    return hashlib.sha256(p.read_bytes()).hexdigest()


def compute_card_digest(card_dir: str | Path, card: dict[str, Any]) -> str:
    """Compute F13 digest identically to competition `verify_card.py:compute_card_digest`."""
    cdir = Path(card_dir)
    files_hashes: dict[str, str] = {}
    dec_cfg = card.get("decoder") or {}
    if card.get("schema_version") == INTERFACE_SCHEMA:
        for p_entry in card["primitives"]:
            for ctx in p_entry["contexts"]:
                rel = str(ctx["circuit_path"])
                files_hashes[rel] = file_sha256(safe_resolve_inside(cdir, rel))
        for rel in dec_cfg.get("source_files", []):
            rel_s = str(rel)
            files_hashes[rel_s] = file_sha256(safe_resolve_inside(cdir, rel_s))
        for side in PARTIES:
            rel = str(card["parties"][side]["block_qubit_map"])
            files_hashes[rel] = file_sha256(safe_resolve_inside(cdir, rel))
        frozen = {
            k: v
            for k, v in card.items()
            if k not in ("card_digest", "primitives", "contributed_by")
        }
        frozen["primitives"] = [
            {k: v for k, v in p.items() if k != "certified_error"}
            for p in card["primitives"]
        ]
        return canonical_json_sha256({"card": frozen, "files_hashes": files_hashes})

    for item in sorted(cdir.rglob("*")):
        if item.is_symlink():
            raise ValueError(f"Symlink forbidden inside card directory: {item}")
        if not item.is_file():
            continue
        rel = item.relative_to(cdir).as_posix()
        if (
            rel in ("card.json", "receipt.json", "card_meta.json")
            or "__pycache__/" in rel
            or rel.endswith(".pyc")
        ):
            continue
        files_hashes[rel] = file_sha256(safe_resolve_inside(cdir, rel))
    for p_entry in card["primitives"]:
        for ctx in p_entry["contexts"]:
            rel = str(ctx["circuit_path"])
            if rel not in files_hashes:
                files_hashes[rel] = file_sha256(safe_resolve_inside(cdir, rel))
    for rel in dec_cfg.get("source_files", []):
        rel_s = str(rel)
        if rel_s not in files_hashes:
            files_hashes[rel_s] = file_sha256(safe_resolve_inside(cdir, rel_s))
    frozen = {
        "schema_version": card["schema_version"],
        "card_id": card["card_id"],
        "contract": card["contract"],
        "d_window": card["d_window"],
        "block": card["block"],
        "decoder": dec_cfg,
        "primitives": [
            {k: v for k, v in p.items() if k != "certified_error"}
            for p in card["primitives"]
        ],
        "files_hashes": files_hashes,
    }
    return canonical_json_sha256(frozen)


# ---------------------------------------------------------------------------
# Code loading & decoder staging
# ---------------------------------------------------------------------------


def load_export_code(
    code_name: str,
    *,
    joint_low_weight_basis: bool = True,
) -> dict[str, Any]:
    """Load any roster code via `load_uhr_code`, plus small test codes `Surf3` and `Steane`."""
    if code_name in UHR_ROSTER:
        return load_uhr_code(code_name, joint_low_weight_basis=joint_low_weight_basis)
    if code_name == "Surf3":
        code = codes.rotated_surface(3)
        surf = make_rotated_surface_css(3)
        return {
            "name": "Surf3",
            "tier": "test_control",
            "is_css": True,
            "code": code,
            "n": int(surf["n"]),
            "k": 1,
            "hx": [int(r) for r in surf["hx"]],
            "hz": [int(r) for r in surf["hz"]],
            "x_bars": [int(surf["x_log"])],
            "z_bars": [int(surf["z_log"])],
            "basis_source": "rotated_surface_straight_axis",
            "meta": {"d_surface": 3},
            "roster": {
                "n": int(surf["n"]),
                "k": 1,
                "d_claim": 3,
                "family": "rotated_surface",
                "is_css": True,
            },
        }
    if code_name == "Steane":
        code = codes.steane()
        n = int(code.n)
        hx = [int(r) for r in code.hx]
        hz = [int(r) for r in code.hz]
        k = n - gf2.rank(hx) - gf2.rank(hz)
        from .surgery_compiler import _derive_canonical_basis

        xb, zb = _derive_canonical_basis(n, hx, hz)
        return {
            "name": "Steane",
            "tier": "test_control",
            "is_css": True,
            "code": code,
            "n": n,
            "k": k,
            "hx": hx,
            "hz": hz,
            "x_bars": xb,
            "z_bars": zb,
            "basis_source": "gf2_canonical_basis",
            "meta": {},
            "roster": {
                "n": n,
                "k": k,
                "d_claim": 3,
                "family": "steane",
                "is_css": True,
            },
        }
    raise ValueError(f"Unsupported code_name={code_name!r}")


def _card_family_label(loaded: dict[str, Any]) -> str:
    fam = str(loaded["roster"].get("family", "css"))
    if fam == "bb":
        return "bivariate_bicycle"
    return fam


def _stage_decoder_files(
    card_dir: Path,
    decoder_src_dir: str | Path | None,
    *,
    allow_placeholder_decoder: bool,
) -> dict[str, Any]:
    dec_dir = card_dir.joinpath("decoders")
    dec_dir.mkdir(parents=True, exist_ok=True)
    src_dir = (
        Path(__file__).resolve().parent.joinpath("accel")
        if decoder_src_dir is None
        else Path(decoder_src_dir)
    )
    py_src = src_dir.joinpath("run_telescope.py")
    cpp_src = src_dir.joinpath("uhr_competition_telescope.cpp")
    if not cpp_src.is_file():
        cpp_src = src_dir.joinpath("telescope_decoder.cpp")
    py_dst = dec_dir.joinpath("run_telescope.py")
    cpp_dst = dec_dir.joinpath("telescope_decoder.cpp")

    if py_src.is_file() and cpp_src.is_file():
        if py_src.is_symlink() or cpp_src.is_symlink():
            raise ValueError("Symlink forbidden for decoder source files")
        shutil.copy2(py_src, py_dst)
        shutil.copy2(cpp_src, cpp_dst)
    elif allow_placeholder_decoder:
        py_dst.write_text(_PLACEHOLDER_RUN_TELESCOPE, encoding="utf-8")
        cpp_dst.write_text(_PLACEHOLDER_TELESCOPE_CPP, encoding="utf-8")
    else:
        raise FileNotFoundError(
            f"Missing decoder sources {py_src} and/or {cpp_src}; provide decoder_src_dir "
            "or pass allow_placeholder_decoder=True for structural tests only."
        )

    decoder_cfg = {
        "command": list(DEFAULT_DECODER_COMMAND),
        "deterministic": True,
        "source_files": list(DEFAULT_DECODER_SOURCE_FILES),
    }
    for tok in decoder_cfg["command"] + decoder_cfg["source_files"]:
        if "bposd" in tok.lower():
            raise ValueError(f"Forbidden decoder token containing 'bposd': {tok!r}")
    return decoder_cfg


def _default_component_card_id(
    code_name: str,
    *,
    interleave: bool,
    contract: str,
    evidence_tier: str,
) -> str:
    mode = "interleaved" if interleave else "seq"
    lower = code_name.lower()
    if lower.startswith("bb") and lower[2:].isdigit():
        base = f"bb_{lower[2:]}"
    elif lower.startswith("gb") and lower[2:].isdigit():
        base = f"gb_{lower[2:]}"
    else:
        base = lower
    return f"{base}_{mode}_{contract}_{evidence_tier}"


# ---------------------------------------------------------------------------
# Stim rendering
# ---------------------------------------------------------------------------


def _normalize_stim_op(op_name: str) -> str | None:
    if op_name.upper() == "I":
        return None
    if op_name not in _GATE_ALIASES:
        raise ValueError(f"Unsupported Stim gate for competition card: {op_name!r}")
    return _GATE_ALIASES[op_name]


def _render_stim_zones(
    ref_qs: Sequence[int],
    enc_ticks: Sequence[Sequence[tuple[str, Sequence[int]]]],
    r_in_ticks: Sequence[Sequence[tuple[str, Sequence[int]]]],
    inst_ticks: Sequence[Sequence[tuple[str, Sequence[int]]]],
    r_out_ticks: Sequence[Sequence[tuple[str, Sequence[int]]]],
    ro_ops: Sequence[tuple[str, Sequence[int]]],
    dets: Sequence[Sequence[int]],
    obs: Sequence[Sequence[int]],
    m_total: int,
) -> str:
    if not inst_ticks:
        raise ValueError("INSTANCE_START..INSTANCE_END must contain at least one tick")
    if not obs:
        raise ValueError("Circuit must declare at least one OBSERVABLE_INCLUDE")
    lines: list[str] = ["#!REF_QUBITS " + " ".join(str(int(q)) for q in ref_qs), "ZONE_ENCODE"]
    meas_seen = 0
    for t_idx, tk in enumerate(enc_ticks):
        if t_idx > 0:
            lines.append("TICK")
        for raw_op, qs in tk:
            op = _normalize_stim_op(str(raw_op))
            if op is None or not qs:
                continue
            q_list = [int(q) for q in qs]
            if op in _MEAS_GATES:
                meas_seen += len(q_list)
            lines.append(f"{op} " + " ".join(str(q) for q in q_list))

    def _emit_body_ticks(ticks: Sequence[Sequence[tuple[str, Sequence[int]]]]) -> None:
        nonlocal meas_seen
        for tk in ticks:
            for raw_op, qs in tk:
                op = _normalize_stim_op(str(raw_op))
                if op is None or not qs:
                    continue
                q_list = [int(q) for q in qs]
                if op in _MEAS_GATES:
                    meas_seen += len(q_list)
                lines.append(f"{op} " + " ".join(str(q) for q in q_list))
            lines.append("TICK")

    lines.append("ZONE_BODY")
    _emit_body_ticks(r_in_ticks)
    lines.append("INSTANCE_START")
    _emit_body_ticks(inst_ticks)
    lines.append("INSTANCE_END")
    _emit_body_ticks(r_out_ticks)
    lines.append("ZONE_READOUT")
    for raw_op, qs in ro_ops:
        op = _normalize_stim_op(str(raw_op))
        if op is None or not qs:
            continue
        q_list = [int(q) for q in qs]
        if op not in _MEAS_GATES:
            raise ValueError(f"ZONE_READOUT allows only M/MX, got {op!r}")
        meas_seen += len(q_list)
        lines.append(f"{op} " + " ".join(str(q) for q in q_list))

    if meas_seen != m_total:
        raise ValueError(f"Measurement count mismatch: emitted={meas_seen} != expected={m_total}")
    for d_idx, d_recs in enumerate(dets):
        if not d_recs:
            raise ValueError(f"Empty detector {d_idx}")
        for r_i in d_recs:
            if r_i < 0 or r_i >= m_total:
                raise ValueError(f"Detector {d_idx} record {r_i} out of [0, {m_total})")
        lines.append("DETECTOR " + " ".join(f"rec[{int(r_i) - m_total}]" for r_i in d_recs))
    for o_idx, o_recs in enumerate(obs):
        if not o_recs:
            raise ValueError(f"Empty observable {o_idx}")
        for r_i in o_recs:
            if r_i < 0 or r_i >= m_total:
                raise ValueError(f"Observable {o_idx} record {r_i} out of [0, {m_total})")
        lines.append(
            f"OBSERVABLE_INCLUDE({o_idx}) "
            + " ".join(f"rec[{int(r_i) - m_total}]" for r_i in o_recs)
        )
    return "\n".join(lines) + "\n"


def render_tick_circuit_stim(
    tc: TickCircuit,
    *,
    r_in_ticks: int,
    instance_ticks: int,
    r_out_ticks: int,
    ref_qubits: Sequence[int] | None = None,
) -> str:
    """Render a BootLoops 3-zone `TickCircuit` into strict competition Stim format."""
    enc_ticks: list[list[tuple[str, Sequence[int]]]] = []
    body_ticks: list[list[tuple[str, Sequence[int]]]] = []
    ro_ops: list[tuple[str, Sequence[int]]] = []
    for zone, ops in tc.ticks:
        if zone == "ENCODE":
            enc_ticks.append([(str(op), list(qs)) for op, qs in ops])
        elif zone == "BODY":
            body_ticks.append([(str(op), list(qs)) for op, qs in ops])
        elif zone == "READOUT":
            for op, qs in ops:
                ro_ops.append((str(op), list(qs)))
        else:
            raise ValueError(f"Unknown TickCircuit zone {zone!r}")

    if r_in_ticks < 0 or instance_ticks <= 0 or r_out_ticks < 0:
        raise ValueError(
            f"Invalid body tick split: r_in={r_in_ticks}, inst={instance_ticks}, r_out={r_out_ticks}"
        )
    if r_in_ticks + instance_ticks + r_out_ticks != len(body_ticks):
        raise ValueError(
            f"Body tick split {r_in_ticks}+{instance_ticks}+{r_out_ticks} != {len(body_ticks)}"
        )

    m_total = sum(
        len(qs)
        for tick in enc_ticks + body_ticks
        for op, qs in tick
        if _normalize_stim_op(op) in _MEAS_GATES
    ) + sum(len(qs) for op, qs in ro_ops if _normalize_stim_op(op) in _MEAS_GATES)

    refs = list(sorted(tc.noiseless_qubits)) if ref_qubits is None else [int(q) for q in ref_qubits]
    return _render_stim_zones(
        refs,
        enc_ticks,
        body_ticks[:r_in_ticks],
        body_ticks[r_in_ticks : r_in_ticks + instance_ticks],
        body_ticks[r_in_ticks + instance_ticks :],
        ro_ops,
        tc.detectors,
        tc.observables,
        m_total,
    )


# ---------------------------------------------------------------------------
# Standalone strict Stim parser & MEM party extractor
# ---------------------------------------------------------------------------


def _parse_int_tok(tok: str) -> int:
    if not re.fullmatch(r"-?[0-9]+", tok):
        raise ValueError(f"Expected integer token, got {tok!r}")
    return int(tok)


def _project_tick(
    tick: Sequence[tuple[str, Sequence[int]]],
    mapping: dict[int, int],
    *,
    ordered: bool = False,
) -> tuple[Any, ...]:
    gates = []
    for op, qargs in tick:
        arity = 2 if op in _TWO_Q_GATES else 1
        for i in range(0, len(qargs), arity):
            args = qargs[i : i + arity]
            mapped = tuple(mapping[q] for q in args if q in mapping)
            if mapped:
                if len(mapped) != arity:
                    raise ValueError(f"Cross-boundary gate {op} {args}")
                gates.append((op, mapped))
    return tuple(gates if ordered else sorted(gates))


def _parse_free_stim_circuit(text: str) -> dict[str, Any]:
    ref_qubits: list[int] = []
    ref_set: set[int] = set()
    current_zone: str | None = None
    seen_zones: list[str] = []
    in_instance = False
    inst_start_tick: int | None = None
    inst_end_tick: int | None = None
    zone_ticks: dict[str, list[list[tuple[str, list[int]]]]] = {
        "encode": [[]],
        "body": [[]],
        "readout": [[]],
    }
    dets: list[list[int]] = []
    obs_map: dict[int, list[int]] = {}
    meas_count = 0
    body_qubits_set: set[int] = set()

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("#"):
            if line.startswith("#!REF_QUBITS"):
                if seen_zones:
                    raise ValueError("#!REF_QUBITS must precede zones")
                for tok in line.split()[1:]:
                    q = _parse_int_tok(tok)
                    if q < 0 or q in ref_set:
                        raise ValueError(f"Invalid or duplicate REF_QUBIT {q}")
                    ref_qubits.append(q)
                    ref_set.add(q)
            continue
        if line.startswith("QUBIT_COORDS"):
            continue
        if line in ("ZONE_ENCODE", "ZONE_BODY", "ZONE_READOUT"):
            zname = line.split("_", 1)[1].lower()
            expected = ("encode", "body", "readout")[len(seen_zones)]
            if zname != expected:
                raise ValueError(f"Expected ZONE_{expected.upper()}, got {line}")
            seen_zones.append(zname)
            current_zone = zname
            continue
        if line == "INSTANCE_START":
            if current_zone != "body" or inst_start_tick is not None:
                raise ValueError("Invalid INSTANCE_START")
            if zone_ticks["body"][-1]:
                zone_ticks["body"].append([])
            inst_start_tick = len(zone_ticks["body"]) - 1
            in_instance = True
            continue
        if line == "INSTANCE_END":
            if current_zone != "body" or not in_instance or inst_end_tick is not None:
                raise ValueError("Invalid INSTANCE_END")
            if zone_ticks["body"][-1]:
                zone_ticks["body"].append([])
            inst_end_tick = len(zone_ticks["body"]) - 1
            in_instance = False
            continue
        if line == "TICK":
            if current_zone is None:
                raise ValueError("TICK outside zone")
            zone_ticks[current_zone].append([])
            continue

        if line.startswith("DETECTOR") or line.startswith("OBSERVABLE_INCLUDE"):
            if current_zone != "readout":
                raise ValueError("DETECTOR/OBSERVABLE_INCLUDE must follow ZONE_READOUT")
            toks = line.split()
            head = toks[0]
            recs: list[int] = []
            for tok in toks[1:]:
                m = re.fullmatch(r"rec\[(-[0-9]+)\]", tok)
                if not m:
                    raise ValueError(f"Invalid record token {tok!r}")
                idx = meas_count + int(m.group(1))
                if idx < 0 or idx >= meas_count:
                    raise ValueError(f"Record index {idx} out of range")
                recs.append(idx)
            if head == "DETECTOR":
                dets.append(recs)
            else:
                om = re.fullmatch(r"OBSERVABLE_INCLUDE\(([0-9]+)\)", head)
                if not om:
                    raise ValueError(f"Invalid observable header {head!r}")
                oid = int(om.group(1))
                obs_map.setdefault(oid, []).extend(recs)
            continue

        if current_zone is None:
            raise ValueError(f"Instruction outside zone: {line!r}")
        toks = line.split()
        raw_op = toks[0]
        if raw_op.upper().startswith(_FORBIDDEN_NOISE_PREFIXES):
            raise ValueError(f"Noise instruction forbidden: {raw_op!r}")
        if raw_op not in _GATE_ALIASES:
            raise ValueError(f"Unsupported gate: {raw_op!r}")
        op = _GATE_ALIASES[raw_op]
        qargs = [_parse_int_tok(t) for t in toks[1:]]
        if op in _TWO_Q_GATES and len(qargs) % 2 != 0:
            raise ValueError(f"2Q gate {op} requires even arg count")
        for q in qargs:
            if q < 0:
                raise ValueError(f"Negative qubit {q}")
            if current_zone == "body":
                if q in ref_set:
                    raise ValueError(f"Reference qubit {q} touched in ZONE_BODY")
                body_qubits_set.add(q)
        if op in _MEAS_GATES:
            meas_count += len(qargs)
        zone_ticks[current_zone][-1].append((op, qargs))

    if seen_zones != ["encode", "body", "readout"]:
        raise ValueError(f"Invalid zone sequence {seen_zones}")
    if inst_start_tick is None or inst_end_tick is None:
        raise ValueError("Missing INSTANCE_START/INSTANCE_END")
    body_ticks = list(zone_ticks["body"])
    while body_ticks and not body_ticks[-1] and len(body_ticks) > inst_end_tick:
        body_ticks.pop()
    if not obs_map:
        raise ValueError("Missing OBSERVABLE_INCLUDE")
    obs = [obs_map[i] for i in range(max(obs_map) + 1)]
    return {
        "ref_qubits": ref_qubits,
        "body_qubits": sorted(body_qubits_set),
        "zones": {
            "encode": zone_ticks["encode"],
            "body": body_ticks,
            "readout": zone_ticks["readout"],
        },
        "dets": dets,
        "obs": obs,
        "n_meas": meas_count,
        "r_in_ticks": inst_start_tick,
        "instance_ticks": inst_end_tick - inst_start_tick,
        "r_out_ticks": len(body_ticks) - inst_end_tick,
    }


def _pauli_bit(qubit: int, basis: str) -> int:
    return 1 << (2 * qubit + (1 if basis == "Z" else 0))


def _reference_pauli(word: str) -> int:
    return sum(_pauli_bit(slot, basis) for slot, basis in enumerate(word) if basis != "I")


def _reduce_pauli(pauli: int, basis: dict[int, int]) -> int:
    while pauli and pauli.bit_length() in basis:
        pauli ^= basis[pauli.bit_length()]
    return pauli


def _extract_mem_readout(
    parsed: dict[str, Any],
    ctx: dict[str, Any],
    n_data: int,
    k: int,
) -> tuple[frozenset[int], list[int], list[tuple[int, int]]]:
    def _meas_iter(ticks: Sequence[Sequence[tuple[str, Sequence[int]]]], start: int = 0) -> Iterable[tuple[int, int, str]]:
        idx = start
        for tk in ticks:
            for op, qs in tk:
                if op in _MEAS_GATES:
                    b = "X" if op == "MX" else "Z"
                    for q in qs:
                        yield idx, q, b
                        idx += 1

    refs = {q: slot for slot, q in enumerate(parsed["ref_qubits"])}
    early_refs = {i for i, q, _ in _meas_iter(parsed["zones"]["encode"]) if q in refs}
    ro_start = sum(
        len(qs)
        for tk in parsed["zones"]["encode"] + parsed["zones"]["body"]
        for op, qs in tk
        if op in _MEAS_GATES
    )
    data: set[int] = set()
    ref_ro: dict[int, int] = {}
    data_ro: dict[int, int] = {}
    seen: set[int] = set()
    for idx, q, b in _meas_iter(parsed["zones"]["readout"], ro_start):
        if q in seen:
            raise ValueError("MEM terminal readout measures a qubit more than once")
        seen.add(q)
        if q in refs:
            ref_ro[idx] = _pauli_bit(refs[q], b)
        else:
            data.add(q)
            data_ro[idx] = _pauli_bit(q, b)
    if len(data) != n_data:
        raise ValueError(f"Expected {n_data} MEM readout data qubits, got {len(data)}")
    ref_recs = set(ref_ro.keys()) | early_refs
    for det in parsed["dets"]:
        if not ref_recs.isdisjoint(det):
            raise ValueError("MEM detector references a reference qubit measurement")

    def _proj(recs: Sequence[int], table: dict[int, int]) -> int:
        acc = 0
        for r in recs:
            acc ^= table.get(r, 0)
        return acc

    labels = [str(x) for x in ctx["expected_ref_paulis"]]
    if len(labels) != len(parsed["obs"]):
        raise ValueError("MEM observable count != expected_ref_paulis length")
    corrs: list[tuple[int, int]] = []
    for label, obs in zip(labels, parsed["obs"]):
        ref_p = _reference_pauli(label)
        if _proj(obs, ref_ro) != ref_p:
            raise ValueError("MEM observable reference Pauli mismatch")
        corrs.append((ref_p, _proj(obs, data_ro)))
    return frozenset(data), [_proj(det, data_ro) for det in parsed["dets"]], corrs


def _extract_terminal_code(
    data_qubits: frozenset[int],
    k: int,
    stabilizer_rows: Sequence[int],
    correlations: Sequence[tuple[int, int]],
) -> dict[int, int]:
    stabs: dict[int, int] = {}
    for row in stabilizer_rows:
        red = _reduce_pauli(row, stabs)
        if red:
            stabs[red.bit_length()] = red
    if len(stabs) != len(data_qubits) - k:
        raise ValueError(f"Expected {len(data_qubits) - k} stabilizers, got {len(stabs)}")
    pivots: dict[int, tuple[int, int]] = {}
    for ref_p, phys in correlations:
        r_cur, p_cur = ref_p, phys
        while r_cur and r_cur.bit_length() in pivots:
            rp, pp = pivots[r_cur.bit_length()]
            r_cur ^= rp
            p_cur ^= pp
        if r_cur:
            pivots[r_cur.bit_length()] = (r_cur, p_cur)
        elif _reduce_pauli(p_cur, stabs):
            raise ValueError("MEM logical representatives disagree modulo stabilizers")
    if len(pivots) != 2 * k:
        raise ValueError(f"Expected {2 * k} logical pivots, got {len(pivots)}")
    logicals: dict[int, int] = {}
    for bit in range(2 * k):
        r_cur, p_cur = 1 << bit, 0
        while r_cur:
            rp, pp = pivots[r_cur.bit_length()]
            r_cur ^= rp
            p_cur ^= pp
        logicals[bit] = p_cur
    return logicals


def extract_party_from_card(
    card_dir: str | Path,
    *,
    contract: str = FREE_CONTRACT_ID,
) -> dict[str, Any]:
    """Extract CSS checks, logicals, ancilla order, encoders, and round ticks from a v2 card."""
    cdir = Path(card_dir)
    card = load_json_strict(safe_resolve_inside(cdir, "card.json"), allow_floats=False)
    if card.get("schema_version") != CARD_SCHEMA or card.get("contract") != contract:
        raise ValueError(f"Expected {CARD_SCHEMA} on contract {contract!r} at {cdir}")
    declared_digest = str(card.get("card_digest", ""))
    computed_digest = compute_card_digest(cdir, card)
    if declared_digest != computed_digest:
        raise ValueError(
            f"Party card digest mismatch at {cdir}: declared={declared_digest} != computed={computed_digest}"
        )

    mem_prims = [p for p in card["primitives"] if p["primitive"] == "MEM"]
    if len(mem_prims) != 1:
        raise ValueError(f"Card {card['card_id']} requires exactly one MEM primitive")
    ctx_by_id = {c["context_id"]: c for c in mem_prims[0]["contexts"]}
    ctx_z = ctx_by_id.get("mem_z") or next(c for c in mem_prims[0]["contexts"] if c["basis"] == "Z")
    ctx_x = ctx_by_id.get("mem_x") or next(c for c in mem_prims[0]["contexts"] if c["basis"] == "X")

    n = _require_int(card["block"]["n_physical"], "block.n_physical")
    k = _require_int(card["block"]["k"], "block.k")
    d_win = _require_int(card["d_window"], "d_window")

    pz = _parse_free_stim_circuit(safe_resolve_inside(cdir, ctx_z["circuit_path"]).read_text(encoding="utf-8"))
    px = _parse_free_stim_circuit(safe_resolve_inside(cdir, ctx_x["circuit_path"]).read_text(encoding="utf-8"))

    dq_z, rows_z, corrs_z = _extract_mem_readout(pz, ctx_z, n, k)
    dq_x, rows_x, corrs_x = _extract_mem_readout(px, ctx_x, n, k)
    if dq_z != dq_x:
        raise ValueError(f"mem_z/mem_x readout data qubit sets differ in {card['card_id']}")
    data_qs = sorted(dq_z)
    data_idx = {q: i for i, q in enumerate(data_qs)}
    logs = _extract_terminal_code(dq_z, k, rows_z + rows_x, corrs_z + corrs_x)

    if pz["instance_ticks"] % d_win != 0:
        raise ValueError(f"MEM instance_ticks={pz['instance_ticks']} not divisible by d_window={d_win}")
    tpr = pz["instance_ticks"] // d_win
    round0 = pz["zones"]["body"][:tpr]
    if px["zones"]["body"][:tpr] != round0:
        raise ValueError(f"mem_z/mem_x round0 mismatch on {card['card_id']}")

    xa_qs: list[int] = []
    za_qs: list[int] = []
    for op, qargs in round0[0]:
        if op == "RX":
            xa_qs.extend(qargs)
        elif op == "R":
            za_qs.extend(qargs)
        else:
            raise ValueError(f"Expected R/RX in round0[0], got {op!r}")
    xa_idx = {q: i for i, q in enumerate(xa_qs)}
    za_idx = {q: j for j, q in enumerate(za_qs)}
    hx = [0] * len(xa_qs)
    hz = [0] * len(za_qs)
    round_layers: list[list[tuple[str, int, int]]] = []
    for tk in round0[1:-1]:
        lay: list[tuple[str, int, int]] = []
        for op, qargs in tk:
            if op != "CX":
                raise ValueError(f"Expected CX in middle round tick, got {op!r}")
            for i in range(0, len(qargs), 2):
                c, t = qargs[i], qargs[i + 1]
                lay.append(("CX", c, t))
                if c in xa_idx:
                    hx[xa_idx[c]] |= 1 << data_idx[t]
                elif t in za_idx:
                    hz[za_idx[t]] |= 1 << data_idx[c]
                else:
                    raise ValueError(f"Unrecognized CX ({c}, {t}) in {card['card_id']}")
        round_layers.append(lay)

    def _mask(pint: int, ptype: str) -> int:
        sh = 0 if ptype == "X" else 1
        return sum(1 << i for i, q in enumerate(data_qs) if (pint >> (2 * q + sh)) & 1)

    x_bars = [_mask(logs[2 * i], "X") for i in range(k)]
    z_bars = [_mask(logs[2 * i + 1], "Z") for i in range(k)]
    for i in range(k):
        if any(_dot(x_bars[i], r) for r in hz) or any(_dot(z_bars[i], r) for r in hx):
            raise ValueError(f"Logical basis fails CSS check commutation on {card['card_id']}")
        for j in range(k):
            if _dot(x_bars[i], z_bars[j]) != (1 if i == j else 0):
                raise ValueError(f"Logical basis fails symplectic pairing on {card['card_id']}")

    used_z = set(pz["ref_qubits"]) | set(pz["body_qubits"])
    used_x = set(px["ref_qubits"]) | set(px["body_qubits"])
    expected_used = set(data_qs) | set(xa_qs) | set(za_qs) | set(pz["ref_qubits"])
    if used_z != expected_used or used_x != expected_used or pz["ref_qubits"] != px["ref_qubits"]:
        raise ValueError(f"Unexpected qubit set in MEM contexts of {card['card_id']}")

    return {
        "dir": cdir,
        "card": card,
        "n": n,
        "k": k,
        "d": d_win,
        "data_qs": data_qs,
        "hx": hx,
        "hz": hz,
        "x_bars": x_bars,
        "z_bars": z_bars,
        "xa_qs": xa_qs,
        "za_qs": za_qs,
        "refs": list(pz["ref_qubits"]),
        "round_layers": round_layers,
        "round0": round0,
        "enc_z": pz["zones"]["encode"],
        "enc_x": px["zones"]["encode"],
        "width": tpr,
    }


# ---------------------------------------------------------------------------
# Shared GF(2) boundary-detector & surgery Stim compiler (PPM_IN / PPM_X)
# ---------------------------------------------------------------------------


def _emit_css_round_ticks_raw(
    round_layers: Sequence[Sequence[tuple[str, int, int]]],
    xa_qs: Sequence[int],
    za_qs: Sequence[int],
    m_start: int,
) -> tuple[list[list[tuple[str, Sequence[int]]]], list[int], list[int], int]:
    tks: list[list[tuple[str, Sequence[int]]]] = [[("RX", list(xa_qs)), ("R", list(za_qs))]]
    for lay in round_layers:
        cxs = [q for _op, c, t in lay for q in (c, t)]
        if cxs:
            tks.append([("CX", cxs)])
    tks.append([("MX", list(xa_qs)), ("M", list(za_qs))])
    xr = list(range(m_start, m_start + len(xa_qs)))
    m_mid = m_start + len(xa_qs)
    zr = list(range(m_mid, m_mid + len(za_qs)))
    return tks, xr, zr, m_mid + len(za_qs)


def _build_merge_boundary_dets(
    *,
    same_h_base: Sequence[int],
    diff_h_base: Sequence[int],
    S_data: Sequence[int],
    S_anc: Sequence[int],
    T_data: Sequence[int],
    T_anc: Sequence[int],
    ker_T_anc: Sequence[int],
    ker_T_data: Sequence[int],
    in_same_last: Sequence[int],
    in_diff_last: Sequence[int],
    merge_same: Sequence[Sequence[int]],
    merge_diff: Sequence[Sequence[int]],
    out_same_first: Sequence[int],
    out_diff_first: Sequence[int],
    split_recs: Sequence[int],
    r_merge: int,
    axis: str,
) -> tuple[list[list[int]], dict[int, int], int]:
    n_kt = len(ker_T_anc)
    dets: list[list[int]] = []

    # MEM_in[-1] -> MERGE[0]
    for i, s_dat in enumerate(S_data):
        v_mask = _gf2_solve_row_combo(same_h_base, s_dat, prefer_idx=i)
        assert v_mask is not None
        dets.append(sorted([merge_same[0][i]] + [in_same_last[q] for q in _bits(v_mask)]))

    seen_w_det = gf2.Echelon([])
    zero_anc_all = [j for j, ta in enumerate(T_anc) if ta == 0]
    zero_anc_map: dict[int, int] = {}
    for j in zero_anc_all:
        if T_data[j] == 0:
            if seen_w_det.add(1 << j):
                dets.append([merge_diff[0][j]])
        elif T_data[j] not in zero_anc_map:
            zero_anc_map[T_data[j]] = j

    for j_b, h_row in enumerate(diff_h_base):
        if j_b < len(T_anc) and T_anc[j_b] == 0 and T_data[j_b] == h_row:
            w_vec = 1 << j_b
            d = [merge_diff[0][j_b], in_diff_last[j_b]]
        elif h_row in zero_anc_map:
            jm = zero_anc_map[h_row]
            w_vec = 1 << jm
            d = [merge_diff[0][jm], in_diff_last[j_b]]
        else:
            c_sol = _gf2_solve_row_combo(ker_T_data, h_row, prefer_idx=j_b if j_b < n_kt else None)
            if c_sol is None:
                continue
            w_vec = 0
            for idx in _bits(c_sol):
                w_vec ^= ker_T_anc[idx]
            d = [merge_diff[0][j] for j in _bits(w_vec)] + [in_diff_last[j_b]]
        if w_vec:
            seen_w_det.add(w_vec)
            dets.append(sorted(d))

    for j in zero_anc_all:
        if (1 << j) not in seen_w_det:
            y_mask = _gf2_solve_row_combo(
                diff_h_base, T_data[j], prefer_idx=j if j < len(diff_h_base) else None
            )
            if y_mask is not None and seen_w_det.add(1 << j):
                dets.append(sorted([merge_diff[0][j]] + [in_diff_last[q] for q in _bits(y_mask)]))

    ker_all = _gf2_nullspace_left(list(ker_T_data) + list(diff_h_base))
    rem_cands: list[tuple[int, int, int]] = []
    for vec in ker_all:
        c_mask = vec & ((1 << n_kt) - 1)
        y_mask = vec >> n_kt
        w_vec = 0
        for idx in _bits(c_mask):
            w_vec ^= ker_T_anc[idx]
        if w_vec:
            rem_cands.append((w_vec.bit_count() + y_mask.bit_count(), w_vec, y_mask))
    rem_cands.sort()
    for _wt, w_vec, y_mask in rem_cands:
        if seen_w_det.add(w_vec):
            dets.append(
                sorted([merge_diff[0][j] for j in _bits(w_vec)] + [in_diff_last[q] for q in _bits(y_mask)])
            )

    # MERGE interior
    for t in range(1, r_merge):
        for i in range(len(merge_same[t])):
            dets.append([merge_same[t - 1][i], merge_same[t][i]])
        for j in range(len(merge_diff[t])):
            dets.append([merge_diff[t - 1][j], merge_diff[t][j]])

    # MERGE[-1] -> SPLIT -> MEM_out[0]
    seen_split_u = gf2.Echelon([])
    ec_anc_emitted = gf2.Echelon([])
    base_same_cnt = len(same_h_base)
    for i, s_dat in enumerate(S_data):
        if s_dat == 0:
            s_anc_i = S_anc[i]
            d = [merge_same[-1][i]] + [split_recs[a] for a in _bits(s_anc_i)]
            if d and seen_split_u.add(1 << i):
                ec_anc_emitted.add(s_anc_i)
                dets.append(sorted(d))

    ker_s_data = _gf2_nullspace_left(S_data)
    split_extra: list[tuple[int, int, int]] = []
    for u in ker_s_data:
        s_anc_comb = 0
        is_pure_base = True
        for i in _bits(u):
            s_anc_comb ^= S_anc[i]
            if i >= base_same_cnt or S_anc[i] != 0 or S_data[i] != same_h_base[i]:
                is_pure_base = False
        if is_pure_base or all(
            i < base_same_cnt and S_data[i] == same_h_base[i] for i in _bits(u)
        ):
            continue
        if (s_anc_comb == 0 or s_anc_comb in ec_anc_emitted) and u.bit_count() > 12:
            continue
        split_extra.append((u.bit_count() + s_anc_comb.bit_count(), u, s_anc_comb))
    split_extra.sort()
    for _wt, u, s_anc_comb in split_extra:
        if seen_split_u.add(u):
            d = [merge_same[-1][i] for i in _bits(u)] + [
                split_recs[a] for a in _bits(s_anc_comb)
            ]
            if d:
                dets.append(sorted(d))

    for r_i, h_row in enumerate(same_h_base):
        u_r = _gf2_solve_row_combo(S_data, h_row, prefer_idx=r_i)
        assert u_r is not None
        s_anc_comb = 0
        for i in _bits(u_r):
            s_anc_comb ^= S_anc[i]
        dets.append(
            sorted(
                [out_same_first[r_i]]
                + [merge_same[-1][i] for i in _bits(u_r)]
                + [split_recs[a] for a in _bits(s_anc_comb)]
            )
        )

    for r_j, h_row in enumerate(diff_h_base):
        if r_j < len(T_anc) and T_anc[r_j] == 0 and T_data[r_j] == h_row:
            w_r = 1 << r_j
        elif h_row in zero_anc_map:
            w_r = 1 << zero_anc_map[h_row]
        else:
            c_sol = _gf2_solve_row_combo(ker_T_data, h_row, prefer_idx=r_j if r_j < n_kt else None)
            assert c_sol is not None
            w_r = 0
            for idx in _bits(c_sol):
                w_r ^= ker_T_anc[idx]
        dets.append(sorted([out_diff_first[r_j]] + [merge_diff[-1][j] for j in _bits(w_r)]))

    return dets, zero_anc_map, 0 if axis == "Z" else 1


def _solve_outcome_recs(
    *,
    t_op: int,
    diff_h_base: Sequence[int],
    ker_T_anc: Sequence[int],
    ker_T_data: Sequence[int],
    merge_diff_first: Sequence[int],
    in_diff_last: Sequence[int],
) -> tuple[list[int], int, int]:
    n_kt = len(ker_T_anc)
    kt_order = sorted(
        range(n_kt),
        key=lambda i: (ker_T_anc[i].bit_count(), 0 if ker_T_data[i] else 1, i),
    )
    ker_T_data_ord = [ker_T_data[i] for i in kt_order]
    ker_T_anc_ord = [ker_T_anc[i] for i in kt_order]
    c0 = _gf2_solve_row_combo(ker_T_data_ord, t_op)
    if c0 is not None:
        w_a = 0
        for idx in _bits(c0):
            w_a ^= ker_T_anc_ord[idx]
        y_a = 0
    else:
        sol = _gf2_solve_row_combo(ker_T_data_ord + list(diff_h_base), t_op)
        assert sol is not None, "Faithfulness H2 failed when solving PPM outcome"
        c_m = sol & ((1 << n_kt) - 1)
        y_a = sol >> n_kt
        w_a = 0
        for idx in _bits(c_m):
            w_a ^= ker_T_anc_ord[idx]
    if w_a == 0:
        raise AssertionError("F08 requires mid-body merge_diff[0] outcome measurement")
    r_outcome = [merge_diff_first[j] for j in _bits(w_a)] + [in_diff_last[q] for q in _bits(y_a)]
    return r_outcome, w_a, y_a


def _render_padded_surgery_pair(
    plan: dict[str, Any],
    *,
    target_fp: int,
    target_dur: int,
) -> tuple[str, str, dict[str, Any]]:
    pad_fp = target_fp - plan["footprint_qubits"]
    pad_dur = target_dur - plan["duration_ticks"]
    if pad_fp < 0 or pad_dur < 0:
        raise AssertionError("Negative surgery padding target")
    inst_ticks = [list(tk) for tk in plan["inst_ticks"]]
    if pad_fp > 0:
        pad_start = plan["max_phys_q"] + 1
        pad_qs = [pad_start + i for i in range(pad_fp)]
        inst_ticks[0].append(("R", pad_qs))
        inst_ticks[-1].append(("M", pad_qs))
        m_shift_after = plan["m_after_inst"]
        def _sh(recs: Sequence[int]) -> list[int]:
            return [r + pad_fp if r >= m_shift_after else r for r in recs]
        prim_dets = [_sh(d) for d in plan["prim_dets"]]
        wit_dets = [_sh(d) for d in plan["wit_dets"]]
        obs_prim = [_sh(o) for o in plan["obs_prim"]]
        obs_wit = [_sh(o) for o in plan["obs_wit"]]
        m_total = plan["m_total"] + pad_fp
    else:
        prim_dets = plan["prim_dets"]
        wit_dets = plan["wit_dets"]
        obs_prim = plan["obs_prim"]
        obs_wit = plan["obs_wit"]
        m_total = plan["m_total"]
    for _ in range(pad_dur):
        inst_ticks.append([])

    prim_stim = _render_stim_zones(
        plan["ref_qs"], plan["enc_ticks"], plan["r_in_ticks"], inst_ticks,
        plan["r_out_ticks"], plan["ro_prim"], prim_dets, obs_prim, m_total,
    )
    wit_stim = _render_stim_zones(
        plan["ref_qs"], plan["enc_ticks"], plan["r_in_ticks"], inst_ticks,
        plan["r_out_ticks"], plan["wit_ro"], wit_dets, obs_wit, m_total,
    )
    meta = dict(plan["meta"])
    meta["footprint_qubits"] = target_fp
    meta["duration_ticks"] = target_dur
    meta["routing_tile_qubits"] = target_fp - plan["base_fp"]
    meta["padded_qubits"] = pad_fp
    meta["padded_ticks"] = pad_dur
    return prim_stim, wit_stim, meta


def _plan_component_surgery(
    *,
    n_block: int,
    hx_block: Sequence[int],
    hz_block: Sequence[int],
    x_bars_block: Sequence[int],
    z_bars_block: Sequence[int],
    unit_layers_block: Sequence[Sequence[tuple[str, int, int]]],
    two_block: bool,
    surgery_axis: str,
    slot_idx: int,
    m_layers: int,
    r_in: int,
    r_merge: int,
    r_out: int,
    c_links: int,
    interleave: bool,
    mem_ref_layout: bool,
) -> dict[str, Any]:
    """Compile `(primary_stim, witness_stim, meta)` for component `PPM_IN` or `PPM_X`."""
    if surgery_axis not in ("Z", "X"):
        raise ValueError(f"Invalid surgery_axis={surgery_axis!r}")
    hx_u = [int(r) for r in hx_block]
    hz_u = [int(r) for r in hz_block]
    xb_u = [int(v) for v in x_bars_block]
    zb_u = [int(v) for v in z_bars_block]
    k_u = len(xb_u)
    if not (0 <= slot_idx < k_u):
        raise ValueError(f"slot_idx={slot_idx} out of [0, {k_u})")

    op_u = int(zb_u[slot_idx] if surgery_axis == "Z" else xb_u[slot_idx])
    if two_block:
        bridge = build_tanner_chord_ladder_bridge(
            n_a=n_block,
            hx_a=hx_u,
            hz_a=hz_u,
            op_a=op_u,
            n_b=n_block,
            hx_b=hx_u,
            hz_b=hz_u,
            op_b=op_u,
            axis=surgery_axis,
            m_layers=m_layers,
            c_links=c_links,
        )
        n_base = 2 * n_block
        hx_base = list(hx_u) + [r << n_block for r in hx_u]
        hz_base = list(hz_u) + [r << n_block for r in hz_u]
        x_bars_full = list(xb_u) + [v << n_block for v in xb_u]
        z_bars_full = list(zb_u) + [v << n_block for v in zb_u]
        k_base = 2 * k_u
        measured_slots = [slot_idx, k_u + slot_idx]
        witness_slot = slot_idx
    else:
        bridge = build_tanner_chord_ladder_bridge(
            n_a=n_block,
            hx_a=hx_u,
            hz_a=hz_u,
            op_a=op_u,
            n_b=0,
            hx_b=[],
            hz_b=[],
            op_b=0,
            axis=surgery_axis,
            m_layers=m_layers,
            c_links=c_links,
        )
        n_base = n_block
        hx_base = list(hx_u)
        hz_base = list(hz_u)
        x_bars_full = list(xb_u)
        z_bars_full = list(zb_u)
        k_base = k_u
        measured_slots = [slot_idx]
        witness_slot = slot_idx

    n_merged = int(bridge["n_merged"])
    hx_m = [int(r) for r in bridge["hx_merged"]]
    hz_m = [int(r) for r in bridge["hz_merged"]]
    v_target = int(bridge["v_target"])
    n_anc_surg = n_merged - n_base
    if len(hx_m) < len(hx_base) or len(hz_m) < len(hz_base):
        raise ValueError("Merged check count smaller than base check count")

    # Verify constituent check rows remain in prefix positions before mapping ancillas.
    data_mask = (1 << n_base) - 1
    for i, row in enumerate(hx_base):
        if (hx_m[i] & data_mask) != row:
            raise AssertionError(f"Merged HX prefix mismatch at row {i}")
    for j, row in enumerate(hz_base):
        if (hz_m[j] & data_mask) != row:
            raise AssertionError(f"Merged HZ prefix mismatch at row {j}")

    # Faithfulness H1/H2/H3 check
    for rx in hx_m:
        for rz in hz_m:
            if _dot(rx, rz):
                raise AssertionError("Merged HX and HZ anticommute")
    if surgery_axis == "Z":
        same_h_base, diff_h_base = hx_base, hz_base
        same_rows, diff_rows = hx_m, hz_m
        prep_op, split_op = "RX", "MX"
        wit_basis = "X"
    else:
        same_h_base, diff_h_base = hz_base, hx_base
        same_rows, diff_rows = hz_m, hx_m
        prep_op, split_op = "R", "M"
        wit_basis = "Z"

    S_data = [r & data_mask for r in same_rows]
    S_anc = [r >> n_base for r in same_rows]
    T_data = [r & data_mask for r in diff_rows]
    T_anc = [r >> n_base for r in diff_rows]
    ec_same_b = gf2.Echelon(same_h_base)
    if gf2.rank(S_data) != ec_same_b.rank or any(r not in ec_same_b for r in S_data):
        raise AssertionError("HYP1 faithfulness failed")
    ker_T_anc = _gf2_nullspace_left(T_anc)
    ker_T_data = []
    for w in ker_T_anc:
        acc = 0
        for j in _bits(w):
            acc ^= T_data[j]
        ker_T_data.append(acc)
    ec_exp = gf2.Echelon(list(diff_h_base) + [v_target])
    if gf2.rank(ker_T_data) != ec_exp.rank or any(v not in ec_exp for v in ker_T_data):
        raise AssertionError("HYP2 faithfulness failed")
    if n_merged - gf2.rank(hx_m) - gf2.rank(hz_m) != k_base - 1:
        raise AssertionError("HYP3 spurious logicals detected")

    # Contiguous scheduling index space for schedule_merged_css_round (preserves hooks!)
    xa0_sched = n_merged
    za0_sched = n_merged + len(hx_m)

    def _map_unit_to_sched(data_off: int, xa_off: int, za_off: int) -> list[list[tuple[str, int, int]]]:
        out: list[list[tuple[str, int, int]]] = []
        for lay in unit_layers_block:
            l_out: list[tuple[str, int, int]] = []
            for _op, c, t in lay:
                if c < n_block:
                    l_out.append(("CX", data_off + c, za_off + (t - n_block - len(hx_u))))
                else:
                    l_out.append(("CX", xa_off + (c - n_block), data_off + t))
            out.append(l_out)
        return out

    if two_block:
        blk_sched = [
            _map_unit_to_sched(0, xa0_sched, za0_sched),
            _map_unit_to_sched(n_block, xa0_sched + len(hx_u), za0_sched + len(hz_u)),
        ]
    else:
        blk_sched = [_map_unit_to_sched(0, xa0_sched, za0_sched)]

    merge_sched = schedule_merged_css_round(
        n_merged,
        hx_m,
        hz_m,
        block_shifted_layers=blk_sched,
        x_anc0=xa0_sched,
        z_anc0=za0_sched,
        interleave=interleave,
        bad_hook=False,
    )
    merge_layers_sched = merge_sched["round_layers"]

    # Physical qubit layout:
    # - mem_ref_layout=True (PPM_IN): exact MEM IDs [data, mem_xa, mem_za, ref], surgery ancillas after ref!
    # - mem_ref_layout=False (PPM_X): contiguous [data, surg_anc, xa_m, za_m, ref].
    if mem_ref_layout:
        mem_xa_qs = [n_base + i for i in range(len(hx_base))]
        mem_za_qs = [n_base + len(hx_base) + j for j in range(len(hz_base))]
        ref0 = n_base + len(hx_base) + len(hz_base)
        ref_qs = [ref0 + l for l in range(k_base)]
        extra0 = ref0 + k_base
        surg_anc_qs = [extra0 + a for a in range(n_anc_surg)]
        ext_x0 = extra0 + n_anc_surg
        xa_m_qs = list(mem_xa_qs) + [ext_x0 + i for i in range(len(hx_m) - len(hx_base))]
        ext_z0 = ext_x0 + (len(hx_m) - len(hx_base))
        za_m_qs = list(mem_za_qs) + [ext_z0 + j for j in range(len(hz_m) - len(hz_base))]
        sched_to_phys: dict[int, int] = {q: q for q in range(n_base)}
        for a in range(n_anc_surg):
            sched_to_phys[n_base + a] = surg_anc_qs[a]
        for i in range(len(hx_m)):
            sched_to_phys[xa0_sched + i] = xa_m_qs[i]
        for j in range(len(hz_m)):
            sched_to_phys[za0_sched + j] = za_m_qs[j]
    else:
        surg_anc_qs = list(range(n_base, n_merged))
        xa_m_qs = [xa0_sched + i for i in range(len(hx_m))]
        za_m_qs = [za0_sched + j for j in range(len(hz_m))]
        mem_xa_qs = xa_m_qs[: len(hx_base)]
        mem_za_qs = za_m_qs[: len(hz_base)]
        ref0 = n_merged + len(hx_m) + len(hz_m)
        ref_qs = [ref0 + l for l in range(k_base)]
        sched_to_phys = {q: q for q in range(ref0)}

    mem_layers_phys: list[list[tuple[str, int, int]]] = []
    max_ml = max(len(bl) for bl in blk_sched)
    for idx in range(max_ml):
        combined_lay: list[tuple[str, int, int]] = []
        for bl in blk_sched:
            if idx < len(bl):
                for _op, c, t in bl[idx]:
                    combined_lay.append(("CX", sched_to_phys[c], sched_to_phys[t]))
        mem_layers_phys.append(combined_lay)

    merge_layers_phys = [
        [("CX", sched_to_phys[c], sched_to_phys[t]) for _op, c, t in lay]
        for lay in merge_layers_sched
    ]

    # Exact MEM-compatible Choi ZONE_ENCODE on (data, ref_qs)
    enc_raw = build_choi_encoder(n_base, hx_base, x_bars_full, ref0)
    enc_ticks: list[list[tuple[str, Sequence[int]]]] = [
        [(str(op), list(qs)) for op, qs in ops] for _zone, ops in enc_raw
    ]

    m = 0
    r_in_ticks: list[list[tuple[str, Sequence[int]]]] = []
    x_in: list[list[int]] = []
    z_in: list[list[int]] = []
    for _t in range(r_in):
        tks, xr, zr, m = _emit_css_round_ticks_raw(mem_layers_phys, mem_xa_qs, mem_za_qs, m)
        r_in_ticks.extend(tks)
        x_in.append(xr)
        z_in.append(zr)

    inst_ticks: list[list[tuple[str, Sequence[int]]]] = []
    if surg_anc_qs:
        inst_ticks.append([(prep_op, list(surg_anc_qs))])
    x_merge: list[list[int]] = []
    z_merge: list[list[int]] = []
    for _t in range(r_merge):
        tks, xr, zr, m = _emit_css_round_ticks_raw(merge_layers_phys, xa_m_qs, za_m_qs, m)
        inst_ticks.extend(tks)
        x_merge.append(xr)
        z_merge.append(zr)
    split_recs: list[int] = []
    if surg_anc_qs:
        inst_ticks.append([(split_op, list(surg_anc_qs))])
        split_recs = list(range(m, m + len(surg_anc_qs)))
        m += len(surg_anc_qs)

    m_after_inst = m
    r_out_ticks: list[list[tuple[str, Sequence[int]]]] = []
    x_out: list[list[int]] = []
    z_out: list[list[int]] = []
    for _t in range(r_out):
        tks, xr, zr, m = _emit_css_round_ticks_raw(mem_layers_phys, mem_xa_qs, mem_za_qs, m)
        r_out_ticks.extend(tks)
        x_out.append(xr)
        z_out.append(zr)

    data_qs = list(range(n_base))
    data_rec = list(range(m, m + n_base))
    ref_rec = list(range(m + n_base, m + n_base + k_base))
    m_total = m + n_base + k_base

    # Shared body detectors (MEM_in + MERGE boundaries + MERGE interior + MEM_out)
    body_dets: list[list[int]] = []
    for t in range(r_in):
        if t == 0:
            body_dets.extend([x_in[0][i]] for i in range(len(hx_base)))
            body_dets.extend([z_in[0][j]] for j in range(len(hz_base)))
        else:
            body_dets.extend([x_in[t - 1][i], x_in[t][i]] for i in range(len(hx_base)))
            body_dets.extend([z_in[t - 1][j], z_in[t][j]] for j in range(len(hz_base)))

    in_same = x_in if surgery_axis == "Z" else z_in
    in_diff = z_in if surgery_axis == "Z" else x_in
    merge_same = x_merge if surgery_axis == "Z" else z_merge
    merge_diff = z_merge if surgery_axis == "Z" else x_merge
    out_same = x_out if surgery_axis == "Z" else z_out
    out_diff = z_out if surgery_axis == "Z" else x_out

    mid_dets, _zm, _ax = _build_merge_boundary_dets(
        same_h_base=same_h_base,
        diff_h_base=diff_h_base,
        S_data=S_data,
        S_anc=S_anc,
        T_data=T_data,
        T_anc=T_anc,
        ker_T_anc=ker_T_anc,
        ker_T_data=ker_T_data,
        in_same_last=in_same[-1],
        in_diff_last=in_diff[-1],
        merge_same=merge_same,
        merge_diff=merge_diff,
        out_same_first=out_same[0],
        out_diff_first=out_diff[0],
        split_recs=split_recs,
        r_merge=r_merge,
        axis=surgery_axis,
    )
    body_dets.extend(mid_dets)
    for t in range(1, r_out):
        body_dets.extend([x_out[t - 1][i], x_out[t][i]] for i in range(len(hx_base)))
        body_dets.extend([z_out[t - 1][j], z_out[t][j]] for j in range(len(hz_base)))

    # Primary readout & observables (same basis as surgery_axis -> diff sector, p_l = 0)
    prim_dets = list(body_dets)
    if surgery_axis == "Z":
        ro_prim = [("M", data_qs + ref_qs)]
        for j, row in enumerate(hz_base):
            prim_dets.append(sorted([z_out[-1][j]] + [data_rec[q] for q in _bits(row)]))
        diff_bars = z_bars_full
        same_bars = x_bars_full
        wit_ro = [("MX", data_qs), ("M", ref_qs)]
        wit_dets = list(body_dets)
        for i, row in enumerate(hx_base):
            wit_dets.append(sorted([x_out[-1][i]] + [data_rec[q] for q in _bits(row)]))
        prim_ro_rank = gf2.rank(hz_base)
        wit_ro_rank = gf2.rank(hx_base)
    else:
        ro_prim = [("MX", data_qs + ref_qs)]
        for i, row in enumerate(hx_base):
            prim_dets.append(sorted([x_out[-1][i]] + [data_rec[q] for q in _bits(row)]))
        diff_bars = x_bars_full
        same_bars = z_bars_full
        wit_ro = [("M", data_qs), ("MX", ref_qs)]
        wit_dets = list(body_dets)
        for j, row in enumerate(hz_base):
            wit_dets.append(sorted([z_out[-1][j]] + [data_rec[q] for q in _bits(row)]))
        prim_ro_rank = gf2.rank(hx_base)
        wit_ro_rank = gf2.rank(hz_base)

    r_outcome, _wa, _ya = _solve_outcome_recs(
        t_op=v_target,
        diff_h_base=diff_h_base,
        ker_T_anc=ker_T_anc,
        ker_T_data=ker_T_data,
        merge_diff_first=merge_diff[0],
        in_diff_last=in_diff[-1],
    )
    outcome_ref_pauli = "".join(
        surgery_axis if idx in measured_slots else "I" for idx in range(k_base)
    )
    obs_outcome = sorted(r_outcome + [ref_rec[s] for s in measured_slots])

    obs_prim: list[list[int]] = [obs_outcome]
    ref_paulis_prim: list[str] = [outcome_ref_pauli]
    for l in range(k_base):
        obs_prim.append(sorted([data_rec[q] for q in _bits(diff_bars[l])] + [ref_rec[l]]))
        ref_paulis_prim.append("".join(surgery_axis if idx == l else "I" for idx in range(k_base)))

    # Witness: obs[0] = mid-body outcome, obs[1] = anticommuting logical on data readout only (F08/E02)
    obs_wit: list[list[int]] = [
        obs_outcome,
        sorted(data_rec[q] for q in _bits(same_bars[witness_slot])),
    ]
    ref_paulis_wit: list[str] = [outcome_ref_pauli, "I" * k_base]

    footprint = n_merged + len(hx_m) + len(hz_m)
    base_fp = n_base + len(hx_base) + len(hz_base)
    max_phys_q = max(
        max(ref_qs),
        max(xa_m_qs) if xa_m_qs else 0,
        max(za_m_qs) if za_m_qs else 0,
        max(surg_anc_qs) if surg_anc_qs else 0,
        n_base - 1,
    )
    meta = {
        "footprint_qubits": footprint,
        "duration_ticks": len(inst_ticks),
        "k_logical": k_base,
        "n_data_out": n_base,
        "n_merged": n_merged,
        "n_anc_surg": n_anc_surg,
        "prim_ref_paulis": ref_paulis_prim,
        "wit_ref_paulis": ref_paulis_wit,
        "prim_n_obs": len(obs_prim),
        "wit_n_obs": len(obs_wit),
        "prim_ro_rank": prim_ro_rank,
        "wit_ro_rank": wit_ro_rank,
        "wit_basis": wit_basis,
        "routing_tile_qubits": footprint - base_fp,
        "merge_round_ticks": len(merge_layers_phys) + 2,
    }
    return {
        "ref_qs": ref_qs,
        "enc_ticks": enc_ticks,
        "r_in_ticks": r_in_ticks,
        "inst_ticks": inst_ticks,
        "r_out_ticks": r_out_ticks,
        "ro_prim": ro_prim,
        "wit_ro": wit_ro,
        "prim_dets": prim_dets,
        "wit_dets": wit_dets,
        "obs_prim": obs_prim,
        "obs_wit": obs_wit,
        "m_total": m_total,
        "m_after_inst": m_after_inst,
        "footprint_qubits": footprint,
        "duration_ticks": len(inst_ticks),
        "base_fp": base_fp,
        "max_phys_q": max_phys_q,
        "meta": meta,
    }


# ---------------------------------------------------------------------------
# Component Card Exporter
# ---------------------------------------------------------------------------


def _attach_tier_fields(
    prim_entry: dict[str, Any],
    ctx_entries: list[dict[str, Any]],
    *,
    evidence_tier: str,
    target_shots: int,
    anchors: Sequence[str] | None,
    anchor_shots: int | Sequence[int],
) -> None:
    if evidence_tier == "measured":
        prim_entry["evidence_tier"] = "measured"
        for c in ctx_entries:
            c["target_shots"] = int(target_shots)
    elif evidence_tier == "anchored":
        anc_list = list(DEFAULT_ANCHORS if anchors is None else [str(a) for a in anchors])
        prim_entry["evidence_tier"] = "anchored"
        prim_entry["anchors"] = anc_list
        if isinstance(anchor_shots, Sequence) and not isinstance(anchor_shots, (str, bytes)):
            a_shots: Any = [int(x) for x in anchor_shots]
        else:
            a_shots = int(anchor_shots)
        for c in ctx_entries:
            c["anchor_shots"] = a_shots
            c["target_shots"] = int(target_shots)
    else:
        raise ValueError(f"Unsupported evidence_tier={evidence_tier!r}")


def export_uhr_component_card(
    code_name: str,
    out_dir: str | Path,
    *,
    card_id: str | None = None,
    contract: str = FREE_CONTRACT_ID,
    evidence_tier: str = "measured",
    d_window: int | None = None,
    r_merge: int | None = None,
    ppm_in_m_layers: int | None = None,
    ppm_x_m_layers: int | None = None,
    slot_idx: int = 0,
    c_links: int = 1,
    include_ppm_in: bool = True,
    include_ppm_x: bool = False,
    interleave: bool = True,
    target_shots: int = 10000,
    anchors: Sequence[str] | None = None,
    anchor_shots: int | Sequence[int] = 20000,
    decoder_src_dir: str | Path | None = None,
    allow_placeholder_decoder: bool = False,
    joint_low_weight_basis: bool = True,
    round_layers_override: Sequence[Sequence[tuple[str, int, int]]] | None = None,
    schedule_name: str | None = None,
) -> dict[str, Any]:
    """Export a strict competition v2 component card (`MEM`, `IO`, `PPM_IN`, optional `PPM_X`, no `INJ`)."""
    if contract not in CONTRACT_IDLE_RATIOS:
        raise ValueError(f"Unsupported contract={contract!r}; expected one of {sorted(CONTRACT_IDLE_RATIOS)}")
    if evidence_tier not in ("measured", "anchored"):
        raise ValueError(f"Unsupported evidence_tier={evidence_tier!r}")

    loaded = load_export_code(code_name, joint_low_weight_basis=joint_low_weight_basis)
    if not loaded["is_css"]:
        raise ValueError(f"Only CSS codes supported, got non-CSS code {code_name!r}")

    code = loaded["code"]
    n = int(loaded["n"])
    k = int(loaded["k"])
    hx = [int(r) for r in loaded["hx"]]
    hz = [int(r) for r in loaded["hz"]]
    xb = [int(v) for v in loaded["x_bars"]]
    zb = [int(v) for v in loaded["z_bars"]]
    d_win = int(loaded["roster"]["d_claim"]) if d_window is None else _require_int(d_window, "d_window")
    if d_win < 3:
        raise ValueError(f"d_window must be >= 3, got {d_win}")
    eff_r_merge = d_win if r_merge is None else _require_int(r_merge, "r_merge")
    eff_ppm_in_m = d_win if ppm_in_m_layers is None else _require_int(ppm_in_m_layers, "ppm_in_m_layers")
    eff_ppm_x_m = d_win if ppm_x_m_layers is None else _require_int(ppm_x_m_layers, "ppm_x_m_layers")
    if eff_r_merge < d_win:
        raise ValueError(f"r_merge={eff_r_merge} must be >= d_window={d_win}")
    if include_ppm_in and eff_ppm_in_m < 2:
        raise ValueError(f"ppm_in_m_layers={eff_ppm_in_m} must be >= 2")
    if include_ppm_x and eff_ppm_x_m < 2:
        raise ValueError(f"ppm_x_m_layers={eff_ppm_x_m} must be >= 2")

    cdir = Path(out_dir)
    if cdir.exists():
        shutil.rmtree(cdir)
    circ_dir = cdir.joinpath("circuits")
    circ_dir.mkdir(parents=True, exist_ok=True)
    decoder_cfg = _stage_decoder_files(
        cdir, decoder_src_dir, allow_placeholder_decoder=allow_placeholder_decoder
    )

    if schedule_name is not None and round_layers_override is not None:
        raise ValueError("Specify at most one of schedule_name or round_layers_override")
    if schedule_name is not None:
        from .schedules import get_named_uhr_schedule
        from ftqc_decoders.interleaved_schedules import build_interleaved_pp_round_layers
        _ns = get_named_uhr_schedule(code_name, schedule_name)
        if d_window is None:
            d_win = int(_ns["d_window"])
            if r_merge is None:
                eff_r_merge = d_win
            if ppm_in_m_layers is None:
                eff_ppm_in_m = d_win
            if ppm_x_m_layers is None:
                eff_ppm_x_m = d_win
        _built = build_interleaved_pp_round_layers(code, _ns["tick_plan"], verify=True)
        sched = {
            "round_layers": _built["round_layers"],
            "source": f"{schedule_name}:{_ns['source']}",
            "ticks_per_round": len(_built["round_layers"]) + 2,
        }
    elif loaded["roster"].get("family") == "bb":
        sched = schedule_css_round(code, interleave=interleave)
    elif loaded["roster"].get("family") == "rotated_surface" and interleave:
        from .schedules import surface_round_layers
        _sl = surface_round_layers(int(loaded["roster"]["d_claim"]))
        sched = {"round_layers": _sl, "source": "surface_4tick", "ticks_per_round": len(_sl) + 2}
    else:
        sched = schedule_css_round(n, hx, hz, interleave=interleave)
    unit_layers = [list(lay) for lay in round_layers_override] if round_layers_override is not None else sched["round_layers"]
    t_u = len(unit_layers) + 2
    fp_block = n + len(hx) + len(hz)
    rank_hz = gf2.rank(hz)
    rank_hx = gf2.rank(hx)
    if rank_hx + rank_hz != n - k:
        raise AssertionError("CSS rank consistency check failed")

    primitives: list[dict[str, Any]] = []

    # 1. MEM (r_in = r_inst = r_out = d_window, Choi ZONE_ENCODE)
    mem_ctxs: list[dict[str, Any]] = []
    for basis, ro_rank in (("Z", rank_hz), ("X", rank_hx)):
        tc = compile_uhr_memory_context(
            n,
            hx=hx,
            hz=hz,
            x_bars=xb,
            z_bars=zb,
            r_in=d_win,
            r_inst=d_win,
            r_out=d_win,
            basis=basis,
            interleave=interleave,
            round_layers_override=unit_layers,
            include_refs=True,
        )
        cid = f"mem_{basis.lower()}"
        rel = f"circuits/{cid}.stim"
        stim_txt = render_tick_circuit_stim(
            tc,
            r_in_ticks=d_win * t_u,
            instance_ticks=d_win * t_u,
            r_out_ticks=d_win * t_u,
        )
        cdir.joinpath(rel).write_text(stim_txt, encoding="utf-8")
        mem_ctxs.append(
            {
                "basis": basis,
                "circuit_path": rel,
                "context_id": cid,
                "expected_readout_stab_rank": ro_rank,
                "expected_ref_paulis": [
                    "".join(basis if j == l else "I" for j in range(k)) for l in range(k)
                ],
                "k_logical": k,
                "n_data_out": n,
                "noiseless_obs_pred": [0] * k,
                "r_in_rounds": d_win,
                "r_out_rounds": d_win,
            }
        )
    mem_prim: dict[str, Any] = {
        "primitive": "MEM",
        "n_inst": 1,
        "footprint_qubits": fp_block,
        "duration_ticks": d_win * t_u,
        "contexts": mem_ctxs,
    }
    _attach_tier_fields(
        mem_prim,
        mem_ctxs,
        evidence_tier=evidence_tier,
        target_shots=target_shots,
        anchors=anchors,
        anchor_shots=anchor_shots,
    )
    primitives.append(mem_prim)

    # 2. IO (identical Choi ZONE_ENCODE per F11/E03, r_in = r_out = d_window, F09 ticks == d_win * t_u, 1-round instance)
    io_ctxs: list[dict[str, Any]] = []
    for basis, ro_rank in (("Z", rank_hz), ("X", rank_hx)):
        tc = compile_uhr_memory_context(
            n,
            hx=hx,
            hz=hz,
            x_bars=xb,
            z_bars=zb,
            r_in=d_win,
            r_inst=1,
            r_out=d_win,
            basis=basis,
            interleave=interleave,
            round_layers_override=unit_layers,
            include_refs=True,
        )
        cid = f"io_{basis.lower()}"
        rel = f"circuits/{cid}.stim"
        stim_txt = render_tick_circuit_stim(
            tc,
            r_in_ticks=d_win * t_u,
            instance_ticks=t_u,
            r_out_ticks=d_win * t_u,
        )
        cdir.joinpath(rel).write_text(stim_txt, encoding="utf-8")
        io_ctxs.append(
            {
                "basis": basis,
                "circuit_path": rel,
                "context_id": cid,
                "expected_readout_stab_rank": ro_rank,
                "expected_ref_paulis": [
                    "".join(basis if j == l else "I" for j in range(k)) for l in range(k)
                ],
                "k_logical": k,
                "n_data_out": n,
                "noiseless_obs_pred": [0] * k,
                "r_in_rounds": d_win,
                "r_out_rounds": d_win,
            }
        )
    io_prim: dict[str, Any] = {
        "primitive": "IO",
        "n_inst": 1,
        "footprint_qubits": fp_block,
        "duration_ticks": t_u,
        "contexts": io_ctxs,
    }
    _attach_tier_fields(
        io_prim,
        io_ctxs,
        evidence_tier=evidence_tier,
        target_shots=target_shots,
        anchors=anchors,
        anchor_shots=anchor_shots,
    )
    primitives.append(io_prim)

    # 3. PPM_IN (optional, default True): matches MEM ZONE_ENCODE byte-for-byte, E02/E03/F04/F08
    ppm_in_meta: dict[str, Any] | None = None
    if include_ppm_in:
        plan_in_z = _plan_component_surgery(
            n_block=n, hx_block=hx, hz_block=hz, x_bars_block=xb, z_bars_block=zb,
            unit_layers_block=unit_layers, two_block=False, surgery_axis="Z",
            slot_idx=slot_idx, m_layers=eff_ppm_in_m, r_in=d_win, r_merge=eff_r_merge,
            r_out=d_win, c_links=c_links, interleave=interleave, mem_ref_layout=True,
        )
        plan_in_x = _plan_component_surgery(
            n_block=n, hx_block=hx, hz_block=hz, x_bars_block=xb, z_bars_block=zb,
            unit_layers_block=unit_layers, two_block=False, surgery_axis="X",
            slot_idx=slot_idx, m_layers=eff_ppm_in_m, r_in=d_win, r_merge=eff_r_merge,
            r_out=d_win, c_links=c_links, interleave=interleave, mem_ref_layout=True,
        )
        in_fp = max(plan_in_z["footprint_qubits"], plan_in_x["footprint_qubits"])
        in_dur = max(plan_in_z["duration_ticks"], plan_in_x["duration_ticks"])
        in_z_p, in_z_w, meta_z = _render_padded_surgery_pair(plan_in_z, target_fp=in_fp, target_dur=in_dur)
        in_x_p, in_x_w, meta_x = _render_padded_surgery_pair(plan_in_x, target_fp=in_fp, target_dur=in_dur)
        ppm_in_ctxs: list[dict[str, Any]] = []
        for basis, stim_p, stim_w, meta_b in (
            ("Z", in_z_p, in_z_w, meta_z),
            ("X", in_x_p, in_x_w, meta_x),
        ):
            bl = basis.lower()
            rel_p = f"circuits/ppm_in_{bl}.stim"
            rel_w = f"circuits/ppm_in_{bl}_wit.stim"
            cdir.joinpath(rel_p).write_text(stim_p, encoding="utf-8")
            cdir.joinpath(rel_w).write_text(stim_w, encoding="utf-8")
            ppm_in_ctxs.append(
                {
                    "basis": basis,
                    "circuit_path": rel_p,
                    "context_id": f"ppm_in_{bl}",
                    "expected_readout_stab_rank": meta_b["prim_ro_rank"],
                    "expected_ref_paulis": meta_b["prim_ref_paulis"],
                    "k_logical": meta_b["k_logical"],
                    "n_data_out": meta_b["n_data_out"],
                    "noiseless_obs_pred": [0] * meta_b["prim_n_obs"],
                    "r_in_rounds": d_win,
                    "r_out_rounds": d_win,
                }
            )
            ppm_in_ctxs.append(
                {
                    "basis": basis,
                    "circuit_path": rel_w,
                    "context_id": f"ppm_in_{bl}_wit",
                    "expected_readout_stab_rank": meta_b["wit_ro_rank"],
                    "expected_ref_paulis": meta_b["wit_ref_paulis"],
                    "k_logical": meta_b["k_logical"],
                    "n_data_out": meta_b["n_data_out"],
                    "noiseless_obs_pred": [0] * meta_b["wit_n_obs"],
                    "r_in_rounds": d_win,
                    "r_out_rounds": d_win,
                }
            )
        ppm_in_prim: dict[str, Any] = {
            "primitive": "PPM_IN",
            "n_inst": 1,
            "concurrency_per_block": 1,
            "footprint_qubits": meta_z["footprint_qubits"],
            "duration_ticks": meta_z["duration_ticks"],
            "contexts": ppm_in_ctxs,
        }
        _attach_tier_fields(
            ppm_in_prim,
            ppm_in_ctxs,
            evidence_tier=evidence_tier,
            target_shots=target_shots,
            anchors=anchors,
            anchor_shots=anchor_shots,
        )
        primitives.append(ppm_in_prim)
        ppm_in_meta = meta_z

    # 4. PPM_X (optional, default False): 2-block native surgery, m_layers >= d_window, r_merge >= d_window
    ppm_x_meta: dict[str, Any] | None = None
    if include_ppm_x:
        plan_x_z = _plan_component_surgery(
            n_block=n, hx_block=hx, hz_block=hz, x_bars_block=xb, z_bars_block=zb,
            unit_layers_block=unit_layers, two_block=True, surgery_axis="Z",
            slot_idx=slot_idx, m_layers=eff_ppm_x_m, r_in=d_win, r_merge=eff_r_merge,
            r_out=d_win, c_links=c_links, interleave=interleave, mem_ref_layout=False,
        )
        plan_x_x = _plan_component_surgery(
            n_block=n, hx_block=hx, hz_block=hz, x_bars_block=xb, z_bars_block=zb,
            unit_layers_block=unit_layers, two_block=True, surgery_axis="X",
            slot_idx=slot_idx, m_layers=eff_ppm_x_m, r_in=d_win, r_merge=eff_r_merge,
            r_out=d_win, c_links=c_links, interleave=interleave, mem_ref_layout=False,
        )
        xx_fp = max(plan_x_z["footprint_qubits"], plan_x_x["footprint_qubits"])
        xx_dur = max(plan_x_z["duration_ticks"], plan_x_x["duration_ticks"])
        x_z_p, x_z_w, meta_xz = _render_padded_surgery_pair(plan_x_z, target_fp=xx_fp, target_dur=xx_dur)
        x_x_p, x_x_w, meta_xx = _render_padded_surgery_pair(plan_x_x, target_fp=xx_fp, target_dur=xx_dur)
        ppm_x_ctxs: list[dict[str, Any]] = []
        for basis, stim_p, stim_w, meta_b in (
            ("Z", x_z_p, x_z_w, meta_xz),
            ("X", x_x_p, x_x_w, meta_xx),
        ):
            bl = basis.lower()
            rel_p = f"circuits/ppm_x_{bl}.stim"
            rel_w = f"circuits/ppm_x_{bl}_wit.stim"
            cdir.joinpath(rel_p).write_text(stim_p, encoding="utf-8")
            cdir.joinpath(rel_w).write_text(stim_w, encoding="utf-8")
            ppm_x_ctxs.append(
                {
                    "basis": basis,
                    "circuit_path": rel_p,
                    "context_id": f"ppm_x_{bl}",
                    "expected_readout_stab_rank": meta_b["prim_ro_rank"],
                    "expected_ref_paulis": meta_b["prim_ref_paulis"],
                    "k_logical": meta_b["k_logical"],
                    "n_data_out": meta_b["n_data_out"],
                    "noiseless_obs_pred": [0] * meta_b["prim_n_obs"],
                    "r_in_rounds": d_win,
                    "r_out_rounds": d_win,
                }
            )
            ppm_x_ctxs.append(
                {
                    "basis": basis,
                    "circuit_path": rel_w,
                    "context_id": f"ppm_x_{bl}_wit",
                    "expected_readout_stab_rank": meta_b["wit_ro_rank"],
                    "expected_ref_paulis": meta_b["wit_ref_paulis"],
                    "k_logical": meta_b["k_logical"],
                    "n_data_out": meta_b["n_data_out"],
                    "noiseless_obs_pred": [0] * meta_b["wit_n_obs"],
                    "r_in_rounds": d_win,
                    "r_out_rounds": d_win,
                }
            )
        ppm_x_prim: dict[str, Any] = {
            "primitive": "PPM_X",
            "n_inst": 1,
            "footprint_qubits": meta_xz["footprint_qubits"],
            "duration_ticks": meta_xz["duration_ticks"],
            "routing_tile_qubits": meta_xz["routing_tile_qubits"],
            "contexts": ppm_x_ctxs,
        }
        _attach_tier_fields(
            ppm_x_prim,
            ppm_x_ctxs,
            evidence_tier=evidence_tier,
            target_shots=target_shots,
            anchors=anchors,
            anchor_shots=anchor_shots,
        )
        primitives.append(ppm_x_prim)
        ppm_x_meta = meta_xz

    cid_out = (
        _default_component_card_id(code_name, interleave=interleave, contract=contract, evidence_tier=evidence_tier)
        if card_id is None
        else str(card_id)
    )
    card: dict[str, Any] = {
        "schema_version": CARD_SCHEMA,
        "card_id": cid_out,
        "contract": contract,
        "family": _card_family_label(loaded),
        "d_window": d_win,
        "block": {
            "k": k,
            "n_physical": n,
            "module_footprint_qubits": 0,
            "module_permanently_attached": False,
        },
        "decoder": decoder_cfg,
        "primitives": primitives,
    }
    card["card_digest"] = compute_card_digest(cdir, card)
    dump_json_strict(card, cdir.joinpath("card.json"))

    return {
        "card_id": cid_out,
        "card_dir": str(cdir),
        "card_digest": card["card_digest"],
        "code_name": code_name,
        "n": n,
        "k": k,
        "d_window": d_win,
        "t_u": t_u,
        "schedule_source": sched.get("source"),
        "primitives": [p["primitive"] for p in primitives],
        "footprint_by_primitive": {p["primitive"]: p["footprint_qubits"] for p in primitives},
        "duration_by_primitive": {p["primitive"]: p["duration_ticks"] for p in primitives},
        "ppm_in_meta": ppm_in_meta,
        "ppm_x_meta": ppm_x_meta,
    }


# ---------------------------------------------------------------------------
# Interface Card Exporter (Claim U1 Regime-2 Pivot)
# ---------------------------------------------------------------------------


def export_uhr_surface_interface_card(
    party_a_dir: str | Path,
    party_b_dir: str | Path,
    out_dir: str | Path,
    *,
    card_id: str | None = None,
    contract: str = FREE_CONTRACT_ID,
    evidence_tier: str = "measured",
    slot_a: int = 0,
    slot_b: int = 0,
    m_layers: int | None = None,
    r_merge: int | None = None,
    c_links: int = 1,
    target_shots: int = 10000,
    anchors: Sequence[str] | None = None,
    anchor_shots: int | Sequence[int] = 20000,
    decoder_src_dir: str | Path | None = None,
    allow_placeholder_decoder: bool = False,
) -> dict[str, Any]:
    """Export a strict competition v2 interface card (`zz_z`, `zz_x`, `zz_x_wit`)."""
    if contract not in SUPPORTED_FREE_CONTRACTS:
        raise ValueError(f"Only contract={FREE_CONTRACT_ID!r} is supported by competition_export")
    if evidence_tier not in ("measured", "anchored"):
        raise ValueError(f"Unsupported evidence_tier={evidence_tier!r}")

    party_a = extract_party_from_card(party_a_dir, contract=contract)
    party_b = extract_party_from_card(party_b_dir, contract=contract)

    n_a, k_a, d_a = party_a["n"], party_a["k"], party_a["d"]
    n_b, k_b, d_b = party_b["n"], party_b["k"], party_b["d"]
    if not (0 <= slot_a < k_a) or not (0 <= slot_b < k_b):
        raise ValueError(f"Slots out of range: slot_a={slot_a} (k_a={k_a}), slot_b={slot_b} (k_b={k_b})")

    eff_m = min(d_a, d_b) if m_layers is None else _require_int(m_layers, "m_layers")
    eff_r = min(d_a, d_b) if r_merge is None else _require_int(r_merge, "r_merge")
    if eff_m < 2 or eff_r < 2:
        raise ValueError(f"m_layers={eff_m} and r_merge={eff_r} must both be >= 2")

    idir = Path(out_dir)
    if idir.exists():
        shutil.rmtree(idir)
    idir.joinpath("circuits").mkdir(parents=True, exist_ok=True)
    idir.joinpath("maps").mkdir(parents=True, exist_ok=True)
    decoder_cfg = _stage_decoder_files(
        idir, decoder_src_dir, allow_placeholder_decoder=allow_placeholder_decoder
    )

    hx_a, hz_a = party_a["hx"], party_a["hz"]
    hx_b, hz_b = party_b["hx"], party_b["hz"]
    xb_a, zb_a = party_a["x_bars"], party_a["z_bars"]
    xb_b, zb_b = party_b["x_bars"], party_b["z_bars"]

    bridge = build_tanner_chord_ladder_bridge(
        n_a=n_a,
        hx_a=hx_a,
        hz_a=hz_a,
        op_a=int(zb_a[slot_a]),
        n_b=n_b,
        hx_b=hx_b,
        hz_b=hz_b,
        op_b=int(zb_b[slot_b]),
        axis="Z",
        m_layers=eff_m,
        c_links=c_links,
    )

    n_base = int(bridge["n_base"])
    n_merged = int(bridge["n_merged"])
    hx_base = [int(r) for r in bridge["hx_base"]]
    hz_base = [int(r) for r in bridge["hz_base"]]
    hx_m = [int(r) for r in bridge["hx_merged"]]
    hz_m = [int(r) for r in bridge["hz_merged"]]
    n_anc_surg = n_merged - n_base
    xa0_m = n_merged
    za0_m = n_merged + len(hx_m)
    ref0 = n_merged + len(hx_m) + len(hz_m)
    k_tot = k_a + k_b
    ref_qs = [ref0 + i for i in range(k_tot)]

    xa_a_off = xa0_m
    xa_b_off = xa0_m + len(hx_a)
    za_a_off = za0_m
    za_b_off = za0_m + len(hz_a)

    map_a: dict[int, int] = {q: i for i, q in enumerate(party_a["data_qs"])}
    for i, q in enumerate(party_a["xa_qs"]):
        map_a[q] = xa_a_off + i
    for j, q in enumerate(party_a["za_qs"]):
        map_a[q] = za_a_off + j
    for r_i, q in enumerate(party_a["refs"]):
        map_a[q] = ref0 + r_i

    map_b: dict[int, int] = {q: n_a + i for i, q in enumerate(party_b["data_qs"])}
    for i, q in enumerate(party_b["xa_qs"]):
        map_b[q] = xa_b_off + i
    for j, q in enumerate(party_b["za_qs"]):
        map_b[q] = za_b_off + j
    for r_i, q in enumerate(party_b["refs"]):
        map_b[q] = ref0 + k_a + r_i

    dump_json_strict({str(k_i): v for k_i, v in sorted(map_a.items())}, idir.joinpath("maps", "A.json"))
    dump_json_strict({str(k_i): v for k_i, v in sorted(map_b.items())}, idir.joinpath("maps", "B.json"))

    layers_a = [[("CX", map_a[c], map_a[t]) for _op, c, t in lay] for lay in party_a["round_layers"]]
    layers_b = [[("CX", map_b[c], map_b[t]) for _op, c, t in lay] for lay in party_b["round_layers"]]

    w_a = int(party_a["width"])
    w_b = int(party_b["width"])
    lcm_w = math.lcm(w_a, w_b)
    min_ticks = max(d_a * w_a, d_b * w_b)
    k_seam = (min_ticks + lcm_w - 1) // lcm_w
    seam_ticks = k_seam * lcm_w
    r_in_a = seam_ticks // w_a
    r_in_b = seam_ticks // w_b
    r_out_a = r_in_a
    r_out_b = r_in_b
    if r_in_a < d_a or r_in_b < d_b:
        raise AssertionError("Seam rounds below component d_window")

    merge_sched = schedule_merged_css_round(
        n_merged,
        hx_m,
        hz_m,
        block_shifted_layers=[layers_a, layers_b],
        x_anc0=xa0_m,
        z_anc0=za0_m,
        interleave=True,
        bad_hook=False,
    )
    merge_layers = merge_sched["round_layers"]

    def _combine_encs(enc_a: Sequence[Any], enc_b: Sequence[Any]) -> list[list[tuple[str, Sequence[int]]]]:
        max_len = max(len(enc_a), len(enc_b))
        out: list[list[tuple[str, Sequence[int]]]] = []
        for idx in range(max_len):
            tk: list[tuple[str, Sequence[int]]] = []
            if idx < len(enc_a):
                for op, qargs in _project_tick(enc_a[idx], map_a, ordered=True):
                    tk.append((op, list(qargs)))
            if idx < len(enc_b):
                for op, qargs in _project_tick(enc_b[idx], map_b, ordered=True):
                    tk.append((op, list(qargs)))
            if tk:
                out.append(tk)
        return out

    enc_z_ticks = _combine_encs(party_a["enc_z"], party_b["enc_z"])
    enc_x_ticks = _combine_encs(party_a["enc_x"], party_b["enc_x"])

    rticks_a = [[(op, [map_a[q] for q in qargs]) for op, qargs in tk] for tk in party_a["round0"]]
    rticks_b = [[(op, [map_b[q] for q in qargs]) for op, qargs in tk] for tk in party_b["round0"]]
    xa_a_idx = {xa_a_off + i: i for i in range(len(hx_a))}
    za_a_idx = {za_a_off + j: j for j in range(len(hz_a))}
    xa_b_idx = {xa_b_off + i: i for i in range(len(hx_b))}
    za_b_idx = {za_b_off + j: j for j in range(len(hz_b))}

    def _build_lcm_seam(m_start: int):
        tks: list[list[tuple[str, Sequence[int]]]] = []
        x_a_hist: list[list[int]] = []
        z_a_hist: list[list[int]] = []
        x_b_hist: list[list[int]] = []
        z_b_hist: list[list[int]] = []
        cur_xa = [-1] * len(hx_a)
        cur_za = [-1] * len(hz_a)
        cur_xb = [-1] * len(hx_b)
        cur_zb = [-1] * len(hz_b)
        m = m_start
        for tk_i in range(seam_ticks):
            ops: list[tuple[str, Sequence[int]]] = []
            ops.extend(rticks_a[tk_i % w_a])
            ops.extend(rticks_b[tk_i % w_b])
            tks.append(ops)
            for op, qs in ops:
                if op == "MX":
                    for q in qs:
                        if q in xa_a_idx:
                            cur_xa[xa_a_idx[q]] = m
                        elif q in xa_b_idx:
                            cur_xb[xa_b_idx[q]] = m
                        m += 1
                elif op == "M":
                    for q in qs:
                        if q in za_a_idx:
                            cur_za[za_a_idx[q]] = m
                        elif q in za_b_idx:
                            cur_zb[za_b_idx[q]] = m
                        m += 1
            if (tk_i + 1) % w_a == 0:
                assert -1 not in cur_xa and -1 not in cur_za
                x_a_hist.append(cur_xa)
                z_a_hist.append(cur_za)
                cur_xa = [-1] * len(hx_a)
                cur_za = [-1] * len(hz_a)
            if (tk_i + 1) % w_b == 0:
                assert -1 not in cur_xb and -1 not in cur_zb
                x_b_hist.append(cur_xb)
                z_b_hist.append(cur_zb)
                cur_xb = [-1] * len(hx_b)
                cur_zb = [-1] * len(hz_b)
        return tks, x_a_hist, z_a_hist, x_b_hist, z_b_hist, m

    m = 0
    r_in_ticks, x_in_a, z_in_a, x_in_b, z_in_b, m = _build_lcm_seam(m)

    surg_anc_qs = list(range(n_base, n_merged))
    xa_m_qs = [xa0_m + i for i in range(len(hx_m))]
    za_m_qs = [za0_m + j for j in range(len(hz_m))]
    inst_ticks: list[list[tuple[str, Sequence[int]]]] = []
    if surg_anc_qs:
        inst_ticks.append([("RX", surg_anc_qs)])
    x_merge: list[list[int]] = []
    z_merge: list[list[int]] = []
    for _mr in range(eff_r):
        tks, xr, zr, m = _emit_css_round_ticks_raw(merge_layers, xa_m_qs, za_m_qs, m)
        inst_ticks.extend(tks)
        x_merge.append(xr)
        z_merge.append(zr)
    split_recs: list[int] = []
    if surg_anc_qs:
        inst_ticks.append([("MX", surg_anc_qs)])
        split_recs = list(range(m, m + len(surg_anc_qs)))
        m += len(surg_anc_qs)

    r_out_ticks, x_out_a, z_out_a, x_out_b, z_out_b, m = _build_lcm_seam(m)

    data_qs = list(range(n_base))
    data_rec = list(range(m, m + n_base))
    ref_rec = list(range(m + n_base, m + n_base + k_tot))
    m_total = m + n_base + k_tot
    ro_z_ops = [("M", data_qs + ref_qs)]
    ro_x_ops = [("MX", data_qs + ref_qs)]

    data_mask = (1 << n_base) - 1
    S_data = [r & data_mask for r in hx_m]
    S_anc = [r >> n_base for r in hx_m]
    T_data = [r & data_mask for r in hz_m]
    T_anc = [r >> n_base for r in hz_m]
    ker_T_anc = _gf2_nullspace_left(T_anc)
    ker_T_data = []
    for w in ker_T_anc:
        acc = 0
        for j in _bits(w):
            acc ^= T_data[j]
        ker_T_data.append(acc)

    mid_dets, _zm, _ax = _build_merge_boundary_dets(
        same_h_base=hx_base,
        diff_h_base=hz_base,
        S_data=S_data,
        S_anc=S_anc,
        T_data=T_data,
        T_anc=T_anc,
        ker_T_anc=ker_T_anc,
        ker_T_data=ker_T_data,
        in_same_last=x_in_a[-1] + x_in_b[-1],
        in_diff_last=z_in_a[-1] + z_in_b[-1],
        merge_same=x_merge,
        merge_diff=z_merge,
        out_same_first=x_out_a[0] + x_out_b[0],
        out_diff_first=z_out_a[0] + z_out_b[0],
        split_recs=split_recs,
        r_merge=eff_r,
        axis="Z",
    )

    def _mem_dets(basis: str) -> list[list[int]]:
        dets: list[list[int]] = []
        for t in range(r_in_a):
            if t == 0:
                if basis == "Z":
                    dets.extend([z_in_a[0][j]] for j in range(len(hz_a)))
                else:
                    dets.extend([x_in_a[0][i]] for i in range(len(hx_a)))
            else:
                dets.extend([x_in_a[t - 1][i], x_in_a[t][i]] for i in range(len(hx_a)))
                dets.extend([z_in_a[t - 1][j], z_in_a[t][j]] for j in range(len(hz_a)))
        for t in range(r_in_b):
            if t == 0:
                if basis == "Z":
                    dets.extend([z_in_b[0][j]] for j in range(len(hz_b)))
                else:
                    dets.extend([x_in_b[0][i]] for i in range(len(hx_b)))
            else:
                dets.extend([x_in_b[t - 1][i], x_in_b[t][i]] for i in range(len(hx_b)))
                dets.extend([z_in_b[t - 1][j], z_in_b[t][j]] for j in range(len(hz_b)))
        dets.extend(mid_dets)
        for t in range(1, r_out_a):
            dets.extend([x_out_a[t - 1][i], x_out_a[t][i]] for i in range(len(hx_a)))
            dets.extend([z_out_a[t - 1][j], z_out_a[t][j]] for j in range(len(hz_a)))
        for t in range(1, r_out_b):
            dets.extend([x_out_b[t - 1][i], x_out_b[t][i]] for i in range(len(hx_b)))
            dets.extend([z_out_b[t - 1][j], z_out_b[t][j]] for j in range(len(hz_b)))
        if basis == "Z":
            for j, row in enumerate(hz_a):
                dets.append(sorted([z_out_a[-1][j]] + [data_rec[q] for q in _bits(row)]))
            for j, row in enumerate(hz_b):
                dets.append(sorted([z_out_b[-1][j]] + [data_rec[n_a + q] for q in _bits(row)]))
        else:
            for i, row in enumerate(hx_a):
                dets.append(sorted([x_out_a[-1][i]] + [data_rec[q] for q in _bits(row)]))
            for i, row in enumerate(hx_b):
                dets.append(sorted([x_out_b[-1][i]] + [data_rec[n_a + q] for q in _bits(row)]))
        return dets

    xb_full = [int(v) for v in xb_a] + [int(v) << n_a for v in xb_b]
    zb_full = [int(v) for v in zb_a] + [int(v) << n_a for v in zb_b]
    z_target = zb_full[slot_a] ^ zb_full[k_a + slot_b]

    r_outcome, _wa, _ya = _solve_outcome_recs(
        t_op=z_target,
        diff_h_base=hz_base,
        ker_T_anc=ker_T_anc,
        ker_T_data=ker_T_data,
        merge_diff_first=z_merge[0],
        in_diff_last=z_in_a[-1] + z_in_b[-1],
    )
    obs_zz_z: list[list[int]] = [sorted(r_outcome + [ref_rec[slot_a], ref_rec[k_a + slot_b]])]
    ref_paulis_zz_z: list[str] = [
        "".join("Z" if idx in (slot_a, k_a + slot_b) else "I" for idx in range(k_tot))
    ]
    for l in range(k_tot):
        obs_zz_z.append(sorted([data_rec[q] for q in _bits(zb_full[l])] + [ref_rec[l]]))
        ref_paulis_zz_z.append("".join("Z" if idx == l else "I" for idx in range(k_tot)))

    def _solve_split_frame(p_op: int) -> int:
        s_l = 0
        for j, td in enumerate(T_data):
            if _dot(p_op, td):
                s_l |= 1 << j
        p_l = _gf2_solve_col_linear(T_anc, n_anc_surg, s_l)
        if p_l is None:
            raise AssertionError("Fredholm split_frame_Z solvability failed")
        return p_l

    obs_zz_x: list[list[int]] = []
    ref_paulis_zz_x: list[str] = []
    split_frames: dict[str, int] = {}

    x_pair = xb_full[slot_a] ^ xb_full[k_a + slot_b]
    pf_pair = _solve_split_frame(x_pair)
    split_frames["pair"] = pf_pair
    obs_zz_x.append(
        sorted(
            [data_rec[q] for q in _bits(x_pair)]
            + [ref_rec[slot_a], ref_rec[k_a + slot_b]]
            + [split_recs[a] for a in _bits(pf_pair)]
        )
    )
    ref_paulis_zz_x.append(
        "".join("X" if idx in (slot_a, k_a + slot_b) else "I" for idx in range(k_tot))
    )

    for j in range(k_tot):
        if j in (slot_a, k_a + slot_b):
            continue
        p_spec = xb_full[j]
        pf_j = _solve_split_frame(p_spec)
        split_frames[f"spec_{j}"] = pf_j
        obs_zz_x.append(
            sorted(
                [data_rec[q] for q in _bits(p_spec)]
                + [ref_rec[j]]
                + [split_recs[a] for a in _bits(pf_j)]
            )
        )
        ref_paulis_zz_x.append("".join("X" if idx == j else "I" for idx in range(k_tot)))

    obs_zz_x_wit = [sorted([data_rec[q] for q in _bits(xb_full[slot_a])] + [ref_rec[slot_a]])]
    ref_paulis_wit = ["".join("X" if idx == slot_a else "I" for idx in range(k_tot))]

    dets_z = _mem_dets("Z")
    dets_x = _mem_dets("X")
    zz_z_txt = _render_stim_zones(
        ref_qs, enc_z_ticks, r_in_ticks, inst_ticks, r_out_ticks, ro_z_ops, dets_z, obs_zz_z, m_total
    )
    zz_x_txt = _render_stim_zones(
        ref_qs, enc_x_ticks, r_in_ticks, inst_ticks, r_out_ticks, ro_x_ops, dets_x, obs_zz_x, m_total
    )
    zz_wit_txt = _render_stim_zones(
        ref_qs, enc_x_ticks, r_in_ticks, inst_ticks, r_out_ticks, ro_x_ops, dets_x, obs_zz_x_wit, m_total
    )
    idir.joinpath("circuits", "zz_z.stim").write_text(zz_z_txt, encoding="utf-8")
    idir.joinpath("circuits", "zz_x.stim").write_text(zz_x_txt, encoding="utf-8")
    idir.joinpath("circuits", "zz_x_wit.stim").write_text(zz_wit_txt, encoding="utf-8")

    fp = ref0
    dur = len(inst_ticks)
    routing_tile = fp - (n_a + len(hx_a) + len(hz_a) + n_b + len(hx_b) + len(hz_b))
    op_cls = {
        "A": [{"slots": [slot_a], "bases": ["Z"]}],
        "B": [{"slots": [slot_b], "bases": ["Z"]}],
    }
    ctx_op = {"A": {"slot": slot_a, "basis": "Z"}, "B": {"slot": slot_b, "basis": "Z"}}

    def _mk_ctx(cid: str, chk: str, path: str, rp: list[str], npred: int) -> dict[str, Any]:
        return {
            "context_id": cid,
            "basis": "Z",
            "check": chk,
            "circuit_path": path,
            "operator_classes": ctx_op,
            "k_logical": k_tot,
            "n_data_out": n_base,
            "expected_ref_paulis": rp,
            "noiseless_obs_pred": [0] * npred,
            "r_in_rounds": {"A": r_in_a, "B": r_in_b},
            "r_out_rounds": {"A": r_out_a, "B": r_out_b},
        }

    ctx_entries = [
        _mk_ctx("zz_z", "outcome", "circuits/zz_z.stim", ref_paulis_zz_z, len(obs_zz_z)),
        _mk_ctx("zz_x", "survival", "circuits/zz_x.stim", ref_paulis_zz_x, len(obs_zz_x)),
        _mk_ctx("zz_x_wit", "witness", "circuits/zz_x_wit.stim", ref_paulis_wit, 1),
    ]
    prim_entry: dict[str, Any] = {
        "primitive": "PPM_X",
        "n_inst": 1,
        "support": {"A": 1, "B": 1},
        "footprint_qubits": fp,
        "duration_ticks": dur,
        "routing_tile_qubits": routing_tile,
        "operator_classes": op_cls,
        "contexts": ctx_entries,
    }
    _attach_tier_fields(
        prim_entry,
        ctx_entries,
        evidence_tier=evidence_tier,
        target_shots=target_shots,
        anchors=anchors,
        anchor_shots=anchor_shots,
    )

    cid_out = (
        f"iface_{party_a['card']['card_id']}_{party_b['card']['card_id']}_{contract}_{evidence_tier}"
        if card_id is None
        else str(card_id)
    )
    card: dict[str, Any] = {
        "schema_version": INTERFACE_SCHEMA,
        "card_id": cid_out,
        "contract": contract,
        "parties": {
            "A": {"card_digest": party_a["card"]["card_digest"], "block_qubit_map": "maps/A.json"},
            "B": {"card_digest": party_b["card"]["card_digest"], "block_qubit_map": "maps/B.json"},
        },
        "decoder": decoder_cfg,
        "primitives": [prim_entry],
    }
    card["card_digest"] = compute_card_digest(idir, card)
    dump_json_strict(card, idir.joinpath("card.json"))

    return {
        "card_id": cid_out,
        "card_dir": str(idir),
        "card_digest": card["card_digest"],
        "m_layers": eff_m,
        "r_merge": eff_r,
        "n_merged": n_merged,
        "n_anc_surg": n_anc_surg,
        "footprint_qubits": fp,
        "duration_ticks": dur,
        "routing_tile_qubits": routing_tile,
        "lcm_w": lcm_w,
        "seam_ticks": seam_ticks,
        "r_in": (r_in_a, r_in_b),
        "split_frame_weights": {k_s: v.bit_count() for k_s, v in split_frames.items()},
        "dets_count": len(dets_z),
    }




def _reduce_coset_weight_multistart(op: int, stabs: Sequence[int], n_trials: int = 8) -> int:
    """Deterministic greedy + rotated-order stabilizer coset weight minimization."""
    def _greedy(cur: int, rows: Sequence[int]) -> int:
        improved = True
        while improved:
            improved = False
            best_op = cur
            best_w = cur.bit_count()
            for r in rows:
                cand = cur ^ r
                cw = cand.bit_count()
                if cw < best_w:
                    best_w = cw
                    best_op = cand
            if best_w < cur.bit_count():
                cur = best_op
                improved = True
        return cur

    best = _greedy(int(op), stabs)
    best_w = best.bit_count()
    n_s = len(stabs)
    if n_s == 0:
        return best
    # Deterministic pairwise kicks across distinct starting shifts
    for t_idx in range(n_trials):
        cur = best
        seed_idx = (t_idx * 37) % n_s
        for off in range(min(3, n_s)):
            cand_k = _greedy(cur ^ int(stabs[(seed_idx + off) % n_s]), stabs)
            if cand_k.bit_count() < best_w:
                best = cand_k
                best_w = cand_k.bit_count()
                cur = cand_k
    return best


def export_uhr_surface_multislot_interface_card(
    party_a_dir: str | Path,
    party_b_dir: str | Path,
    out_dir: str | Path,
    *,
    slots_a: Sequence[int] | None = None,
    slot_b: int = 0,
    axis: str = "Z",
    card_id: str | None = None,
    contract: str = FREE_CONTRACT_ID,
    evidence_tier: str = "measured",
    m_layers: int | None = None,
    r_merge: int | None = None,
    c_links: int = 1,
    target_shots: int = 10000,
    anchors: Sequence[str] | None = None,
    anchor_shots: int | Sequence[int] = 20000,
    decoder_src_dir: str | Path | None = None,
    allow_placeholder_decoder: bool = False,
) -> dict[str, Any]:
    """Export a strict v2 multi-slot ZZ interface card sharing ONE maps/{A,B}.json across all slots.

    All contexts share identical fixed indices for party A+B data/ancillas/refs, identical
    `footprint_qubits` (via disconnected RX/MX ancilla padding inside INSTANCE_START..END),
    and identical `duration_ticks` (via trailing idle ticks inside INSTANCE_START..END),
    satisfying verify_card.py L403-405 exact-equality checks across all slots.
    """
    if contract not in SUPPORTED_FREE_CONTRACTS:
        raise ValueError(f"Only contract={FREE_CONTRACT_ID!r} is supported by competition_export")
    if evidence_tier not in ("measured", "anchored"):
        raise ValueError(f"Unsupported evidence_tier={evidence_tier!r}")
    if axis not in ("Z", "X"):
        raise ValueError(f"Unsupported axis={axis!r}; expected 'Z' or 'X'")

    party_a = extract_party_from_card(party_a_dir, contract=contract)
    party_b = extract_party_from_card(party_b_dir, contract=contract)
    n_a, k_a, d_a = party_a["n"], party_a["k"], party_a["d"]
    n_b, k_b, d_b = party_b["n"], party_b["k"], party_b["d"]
    slot_list = list(range(k_a)) if slots_a is None else [int(s) for s in slots_a]
    if not slot_list or len(set(slot_list)) != len(slot_list):
        raise ValueError("slots_a must be a nonempty list of distinct slot indices")
    if any(not (0 <= s < k_a) for s in slot_list) or not (0 <= slot_b < k_b):
        raise ValueError(f"Slots out of range: slots_a={slot_list} (k_a={k_a}), slot_b={slot_b} (k_b={k_b})")

    eff_m = min(d_a, d_b) if m_layers is None else _require_int(m_layers, "m_layers")
    eff_r = min(d_a, d_b) if r_merge is None else _require_int(r_merge, "r_merge")
    if eff_m < 2 or eff_r < 2:
        raise ValueError(f"m_layers={eff_m} and r_merge={eff_r} must both be >= 2")

    hx_a, hz_a = party_a["hx"], party_a["hz"]
    hx_b, hz_b = party_b["hx"], party_b["hz"]
    xb_a, zb_a = party_a["x_bars"], party_a["z_bars"]
    xb_b, zb_b = party_b["x_bars"], party_b["z_bars"]
    n_base = n_a + n_b
    k_tot = k_a + k_b

    # Pass 1: build bridges for every requested slot with deterministic coset weight reduction
    slot_plans: list[dict[str, Any]] = []
    max_anc_surg = 0
    max_hx_extra = 0
    max_hz_extra = 0
    for sa in slot_list:
        if axis == "Z":
            op_a_red = _reduce_coset_weight_multistart(int(zb_a[sa]), hz_a)
            op_b_sel = int(zb_b[slot_b])
        else:
            op_a_red = _reduce_coset_weight_multistart(int(xb_a[sa]), hx_a)
            op_b_sel = int(xb_b[slot_b])
        bridge = build_tanner_chord_ladder_bridge(
            n_a=n_a,
            hx_a=hx_a,
            hz_a=hz_a,
            op_a=op_a_red,
            n_b=n_b,
            hx_b=hx_b,
            hz_b=hz_b,
            op_b=op_b_sel,
            axis=axis,
            m_layers=eff_m,
            c_links=c_links,
        )
        n_m = int(bridge["n_merged"])
        hx_m = [int(r) for r in bridge["hx_merged"]]
        hz_m = [int(r) for r in bridge["hz_merged"]]
        n_anc_s = n_m - n_base
        hx_ex = len(hx_m) - len(hx_a) - len(hx_b)
        hz_ex = len(hz_m) - len(hz_a) - len(hz_b)
        if hx_ex < 0 or hz_ex < 0:
            raise AssertionError("Bridge check count smaller than base codes")
        max_anc_surg = max(max_anc_surg, n_anc_s)
        max_hx_extra = max(max_hx_extra, hx_ex)
        max_hz_extra = max(max_hz_extra, hz_ex)
        slot_plans.append({
            "slot_a": sa,
            "bridge": bridge,
            "n_merged": n_m,
            "n_anc_surg": n_anc_s,
            "hx_m": hx_m,
            "hz_m": hz_m,
            "hx_base": [int(r) for r in bridge["hx_base"]],
            "hz_base": [int(r) for r in bridge["hz_base"]],
            "hx_ex": hx_ex,
            "hz_ex": hz_ex,
        })

    # Fixed shared qubit layout (party A+B qubits first, slot-specific surgery qubits after, refs last!)
    xa_a_off = n_base
    xa_b_off = xa_a_off + len(hx_a)
    za_a_off = xa_b_off + len(hx_b)
    za_b_off = za_a_off + len(hz_a)
    surg0 = za_b_off + len(hz_b)
    exa0 = surg0 + max_anc_surg
    eza0 = exa0 + max_hx_extra
    ref0 = eza0 + max_hz_extra
    ref_qs = [ref0 + i for i in range(k_tot)]
    fp = ref0

    map_a: dict[int, int] = {q: i for i, q in enumerate(party_a["data_qs"])}
    for i, q in enumerate(party_a["xa_qs"]):
        map_a[q] = xa_a_off + i
    for j, q in enumerate(party_a["za_qs"]):
        map_a[q] = za_a_off + j
    for r_i, q in enumerate(party_a["refs"]):
        map_a[q] = ref0 + r_i

    map_b: dict[int, int] = {q: n_a + i for i, q in enumerate(party_b["data_qs"])}
    for i, q in enumerate(party_b["xa_qs"]):
        map_b[q] = xa_b_off + i
    for j, q in enumerate(party_b["za_qs"]):
        map_b[q] = za_b_off + j
    for r_i, q in enumerate(party_b["refs"]):
        map_b[q] = ref0 + k_a + r_i

    layers_a = [[("CX", map_a[c], map_a[t]) for _op, c, t in lay] for lay in party_a["round_layers"]]
    layers_b = [[("CX", map_b[c], map_b[t]) for _op, c, t in lay] for lay in party_b["round_layers"]]

    # Helper to remap bridge qubit indices (n_base..n_m-1 -> surg0..surg0+n_anc_s-1)
    def _remap_row(row: int) -> int:
        low_mask = (1 << n_base) - 1
        out_r = row & low_mask
        hi = row >> n_base
        if hi:
            out_r |= hi << surg0
        return out_r

    def _remap_cx(c_i: int, t_i: int, xm_map: dict[int, int], zm_map: dict[int, int]) -> tuple[str, int, int]:
        def _mq(q_i: int) -> int:
            if q_i < n_base:
                return q_i
            if q_i < n_base + (xm_map["_n_anc"]):
                return surg0 + (q_i - n_base)
            if q_i in xm_map:
                return xm_map[q_i]
            return zm_map[q_i]
        return ("CX", _mq(c_i), _mq(t_i))

    # Pass 2: schedule merged CSS rounds for all slots to compute exact max duration_ticks!
    max_dur = 0
    for sp in slot_plans:
        n_anc_s = sp["n_anc_surg"]
        hx_m = sp["hx_m"]
        hz_m = sp["hz_m"]
        n_local_xa = len(hx_m)
        n_local_za = len(hz_m)
        # Map bridge's temporary ancilla indices onto our fixed layout
        # (xa: first len(hx_a) -> xa_a_off, next len(hx_b) -> xa_b_off, rest -> exa0..)
        local_xa0 = sp["n_merged"]
        local_za0 = local_xa0 + n_local_xa
        xa_m_qs = (
            [xa_a_off + i for i in range(len(hx_a))]
            + [xa_b_off + i for i in range(len(hx_b))]
            + [exa0 + i for i in range(sp["hx_ex"])]
        )
        za_m_qs = (
            [za_a_off + j for j in range(len(hz_a))]
            + [za_b_off + j for j in range(len(hz_b))]
            + [eza0 + j for j in range(sp["hz_ex"])]
        )
        xm_map: dict[int, int] = {"_n_anc": n_anc_s}
        for i, q_phys in enumerate(xa_m_qs):
            xm_map[local_xa0 + i] = q_phys
        zm_map: dict[int, int] = {}
        for j, q_phys in enumerate(za_m_qs):
            zm_map[local_za0 + j] = q_phys

        # Remap party layers into local indices before scheduling merged round.
        inv_xa = {q_phys: local_xa0 + i for i, q_phys in enumerate(xa_m_qs)}
        inv_za = {q_phys: local_za0 + j for j, q_phys in enumerate(za_m_qs)}
        inv_all = {**inv_xa, **inv_za}
        la_loc = [[("CX", inv_all.get(c, c), inv_all.get(t, t)) for _op, c, t in lay] for lay in layers_a]
        lb_loc = [[("CX", inv_all.get(c, c), inv_all.get(t, t)) for _op, c, t in lay] for lay in layers_b]
        merge_sched = schedule_merged_css_round(
            sp["n_merged"],
            hx_m,
            hz_m,
            block_shifted_layers=[la_loc, lb_loc],
            x_anc0=local_xa0,
            z_anc0=local_za0,
            interleave=True,
            bad_hook=False,
        )
        remapped_layers = [
            [_remap_cx(c_i, t_i, xm_map, zm_map) for _op, c_i, t_i in lay]
            for lay in merge_sched["round_layers"]
        ]
        # Instance ticks: [RX surg+pad] + eff_r * (round_width + 2) + [MX surg+pad]
        width_m = len(remapped_layers) + 2
        dur_s = 2 + eff_r * width_m
        max_dur = max(max_dur, dur_s)
        sp["xa_m_qs"] = xa_m_qs
        sp["za_m_qs"] = za_m_qs
        sp["merge_layers"] = remapped_layers
        sp["width_m"] = width_m

    idir = Path(out_dir)
    if idir.exists():
        shutil.rmtree(idir)
    idir.joinpath("circuits").mkdir(parents=True, exist_ok=True)
    idir.joinpath("maps").mkdir(parents=True, exist_ok=True)
    decoder_cfg = _stage_decoder_files(
        idir, decoder_src_dir, allow_placeholder_decoder=allow_placeholder_decoder
    )
    dump_json_strict({str(k_i): v for k_i, v in sorted(map_a.items())}, idir.joinpath("maps", "A.json"))
    dump_json_strict({str(k_i): v for k_i, v in sorted(map_b.items())}, idir.joinpath("maps", "B.json"))

    w_a = int(party_a["width"])
    w_b = int(party_b["width"])
    lcm_w = math.lcm(w_a, w_b)
    min_ticks = max(d_a * w_a, d_b * w_b)
    k_seam = (min_ticks + lcm_w - 1) // lcm_w
    seam_ticks = k_seam * lcm_w
    r_in_a = seam_ticks // w_a
    r_in_b = seam_ticks // w_b
    r_out_a = r_in_a
    r_out_b = r_in_b

    def _combine_encs(enc_a: Sequence[Any], enc_b: Sequence[Any]) -> list[list[tuple[str, Sequence[int]]]]:
        max_len = max(len(enc_a), len(enc_b))
        out: list[list[tuple[str, Sequence[int]]]] = []
        for idx in range(max_len):
            tk: list[tuple[str, Sequence[int]]] = []
            if idx < len(enc_a):
                for op, qargs in _project_tick(enc_a[idx], map_a, ordered=True):
                    tk.append((op, list(qargs)))
            if idx < len(enc_b):
                for op, qargs in _project_tick(enc_b[idx], map_b, ordered=True):
                    tk.append((op, list(qargs)))
            if tk:
                out.append(tk)
        return out

    enc_z_ticks = _combine_encs(party_a["enc_z"], party_b["enc_z"])
    enc_x_ticks = _combine_encs(party_a["enc_x"], party_b["enc_x"])
    rticks_a = [[(op, [map_a[q] for q in qargs]) for op, qargs in tk] for tk in party_a["round0"]]
    rticks_b = [[(op, [map_b[q] for q in qargs]) for op, qargs in tk] for tk in party_b["round0"]]
    xa_a_idx = {xa_a_off + i: i for i in range(len(hx_a))}
    za_a_idx = {za_a_off + j: j for j in range(len(hz_a))}
    xa_b_idx = {xa_b_off + i: i for i in range(len(hx_b))}
    za_b_idx = {za_b_off + j: j for j in range(len(hz_b))}

    def _build_lcm_seam(m_start: int):
        tks: list[list[tuple[str, Sequence[int]]]] = []
        x_a_hist: list[list[int]] = []
        z_a_hist: list[list[int]] = []
        x_b_hist: list[list[int]] = []
        z_b_hist: list[list[int]] = []
        cur_xa = [-1] * len(hx_a)
        cur_za = [-1] * len(hz_a)
        cur_xb = [-1] * len(hx_b)
        cur_zb = [-1] * len(hz_b)
        m = m_start
        for tk_i in range(seam_ticks):
            ops: list[tuple[str, Sequence[int]]] = []
            ops.extend(rticks_a[tk_i % w_a])
            ops.extend(rticks_b[tk_i % w_b])
            tks.append(ops)
            for op, qs in ops:
                if op == "MX":
                    for q in qs:
                        if q in xa_a_idx:
                            cur_xa[xa_a_idx[q]] = m
                        elif q in xa_b_idx:
                            cur_xb[xa_b_idx[q]] = m
                        m += 1
                elif op == "M":
                    for q in qs:
                        if q in za_a_idx:
                            cur_za[za_a_idx[q]] = m
                        elif q in za_b_idx:
                            cur_zb[za_b_idx[q]] = m
                        m += 1
            if (tk_i + 1) % w_a == 0:
                x_a_hist.append(cur_xa)
                z_a_hist.append(cur_za)
                cur_xa = [-1] * len(hx_a)
                cur_za = [-1] * len(hz_a)
            if (tk_i + 1) % w_b == 0:
                x_b_hist.append(cur_xb)
                z_b_hist.append(cur_zb)
                cur_xb = [-1] * len(hx_b)
                cur_zb = [-1] * len(hz_b)
        return tks, x_a_hist, z_a_hist, x_b_hist, z_b_hist, m

    xb_full = [int(v) for v in xb_a] + [int(v) << n_a for v in xb_b]
    zb_full = [int(v) for v in zb_a] + [int(v) << n_a for v in zb_b]
    data_qs = list(range(n_base))
    ro_z_ops = [("M", data_qs + ref_qs)]
    ro_x_ops = [("MX", data_qs + ref_qs)]
    data_mask = (1 << n_base) - 1

    ctx_entries: list[dict[str, Any]] = []
    for sp in slot_plans:
        sa = sp["slot_a"]
        n_anc_s = sp["n_anc_surg"]
        hx_m = sp["hx_m"]
        hz_m = sp["hz_m"]
        hx_base = sp["hx_base"]
        hz_base = sp["hz_base"]
        xa_m_qs = sp["xa_m_qs"]
        za_m_qs = sp["za_m_qs"]
        merge_layers = sp["merge_layers"]

        surg_anc_qs = [surg0 + i for i in range(n_anc_s)]
        pad_qs = (
            [surg0 + i for i in range(n_anc_s, max_anc_surg)]
            + [exa0 + i for i in range(sp["hx_ex"], max_hx_extra)]
            + [eza0 + i for i in range(sp["hz_ex"], max_hz_extra)]
        )

        m = 0
        r_in_ticks, x_in_a, z_in_a, x_in_b, z_in_b, m = _build_lcm_seam(m)

        inst_ticks: list[list[tuple[str, Sequence[int]]]] = []
        init_op, split_op = ("RX", "MX") if axis == "Z" else ("R", "M")
        init_anc = surg_anc_qs + pad_qs
        inst_ticks.append([(init_op, init_anc)] if init_anc else [])
        x_merge: list[list[int]] = []
        z_merge: list[list[int]] = []
        for _mr in range(eff_r):
            tks, xr, zr, m = _emit_css_round_ticks_raw(merge_layers, xa_m_qs, za_m_qs, m)
            inst_ticks.extend(tks)
            x_merge.append(xr)
            z_merge.append(zr)
        split_recs: list[int] = []
        end_anc = surg_anc_qs + pad_qs
        if end_anc:
            inst_ticks.append([(split_op, end_anc)])
            split_recs = list(range(m, m + len(surg_anc_qs)))
            m += len(end_anc)
        else:
            inst_ticks.append([])
        while len(inst_ticks) < max_dur:
            inst_ticks.append([])

        r_out_ticks, x_out_a, z_out_a, x_out_b, z_out_b, m = _build_lcm_seam(m)
        data_rec = list(range(m, m + n_base))
        ref_rec = list(range(m + n_base, m + n_base + k_tot))
        m_total = m + n_base + k_tot

        if axis == "Z":
            same_h_m, diff_h_m = hx_m, hz_m
            same_h_base, diff_h_base = hx_base, hz_base
            in_same_last, in_diff_last = x_in_a[-1] + x_in_b[-1], z_in_a[-1] + z_in_b[-1]
            merge_same, merge_diff = x_merge, z_merge
            out_same_first, out_diff_first = x_out_a[0] + x_out_b[0], z_out_a[0] + z_out_b[0]
        else:
            same_h_m, diff_h_m = hz_m, hx_m
            same_h_base, diff_h_base = hz_base, hx_base
            in_same_last, in_diff_last = z_in_a[-1] + z_in_b[-1], x_in_a[-1] + x_in_b[-1]
            merge_same, merge_diff = z_merge, x_merge
            out_same_first, out_diff_first = z_out_a[0] + z_out_b[0], x_out_a[0] + x_out_b[0]

        S_data = [r & data_mask for r in same_h_m]
        S_anc = [r >> n_base for r in same_h_m]
        T_data = [r & data_mask for r in diff_h_m]
        T_anc = [r >> n_base for r in diff_h_m]
        ker_T_anc = _gf2_nullspace_left(T_anc)
        ker_T_data = []
        for w in ker_T_anc:
            acc = 0
            for j in _bits(w):
                acc ^= T_data[j]
            ker_T_data.append(acc)

        mid_dets, _zm, _ax = _build_merge_boundary_dets(
            same_h_base=same_h_base,
            diff_h_base=diff_h_base,
            S_data=S_data,
            S_anc=S_anc,
            T_data=T_data,
            T_anc=T_anc,
            ker_T_anc=ker_T_anc,
            ker_T_data=ker_T_data,
            in_same_last=in_same_last,
            in_diff_last=in_diff_last,
            merge_same=merge_same,
            merge_diff=merge_diff,
            out_same_first=out_same_first,
            out_diff_first=out_diff_first,
            split_recs=split_recs,
            r_merge=eff_r,
            axis=axis,
        )

        def _mem_dets(basis: str) -> list[list[int]]:
            dets: list[list[int]] = []
            for t in range(r_in_a):
                if t == 0:
                    dets.extend(([z_in_a[0][j]] for j in range(len(hz_a))) if basis == "Z" else ([x_in_a[0][i]] for i in range(len(hx_a))))
                else:
                    dets.extend([x_in_a[t - 1][i], x_in_a[t][i]] for i in range(len(hx_a)))
                    dets.extend([z_in_a[t - 1][j], z_in_a[t][j]] for j in range(len(hz_a)))
            for t in range(r_in_b):
                if t == 0:
                    dets.extend(([z_in_b[0][j]] for j in range(len(hz_b))) if basis == "Z" else ([x_in_b[0][i]] for i in range(len(hx_b))))
                else:
                    dets.extend([x_in_b[t - 1][i], x_in_b[t][i]] for i in range(len(hx_b)))
                    dets.extend([z_in_b[t - 1][j], z_in_b[t][j]] for j in range(len(hz_b)))
            dets.extend(mid_dets)
            for t in range(1, r_out_a):
                dets.extend([x_out_a[t - 1][i], x_out_a[t][i]] for i in range(len(hx_a)))
                dets.extend([z_out_a[t - 1][j], z_out_a[t][j]] for j in range(len(hz_a)))
            for t in range(1, r_out_b):
                dets.extend([x_out_b[t - 1][i], x_out_b[t][i]] for i in range(len(hx_b)))
                dets.extend([z_out_b[t - 1][j], z_out_b[t][j]] for j in range(len(hz_b)))
            if basis == "Z":
                for j, row in enumerate(hz_a):
                    dets.append(sorted([z_out_a[-1][j]] + [data_rec[q] for q in _bits(row)]))
                for j, row in enumerate(hz_b):
                    dets.append(sorted([z_out_b[-1][j]] + [data_rec[n_a + q] for q in _bits(row)]))
            else:
                for i, row in enumerate(hx_a):
                    dets.append(sorted([x_out_a[-1][i]] + [data_rec[q] for q in _bits(row)]))
                for i, row in enumerate(hx_b):
                    dets.append(sorted([x_out_b[-1][i]] + [data_rec[n_a + q] for q in _bits(row)]))
            return dets

        out_bars, surv_bars = (zb_full, xb_full) if axis == "Z" else (xb_full, zb_full)
        out_ch, surv_ch = ("Z", "X") if axis == "Z" else ("X", "Z")
        tag_pair = "zz" if axis == "Z" else "xx"
        enc_out, ro_out, dets_out = (enc_z_ticks, ro_z_ops, _mem_dets("Z")) if axis == "Z" else (enc_x_ticks, ro_x_ops, _mem_dets("X"))
        enc_surv, ro_surv, dets_surv = (enc_x_ticks, ro_x_ops, _mem_dets("X")) if axis == "Z" else (enc_z_ticks, ro_z_ops, _mem_dets("Z"))

        out_target = out_bars[sa] ^ out_bars[k_a + slot_b]
        r_outcome, _wa, _ya = _solve_outcome_recs(
            t_op=out_target,
            diff_h_base=diff_h_base,
            ker_T_anc=ker_T_anc,
            ker_T_data=ker_T_data,
            merge_diff_first=merge_diff[0],
            in_diff_last=in_diff_last,
        )
        obs_out: list[list[int]] = [sorted(r_outcome + [ref_rec[sa], ref_rec[k_a + slot_b]])]
        ref_paulis_out: list[str] = ["".join(out_ch if idx in (sa, k_a + slot_b) else "I" for idx in range(k_tot))]
        for l in range(k_tot):
            obs_out.append(sorted([data_rec[q] for q in _bits(out_bars[l])] + [ref_rec[l]]))
            ref_paulis_out.append("".join(out_ch if idx == l else "I" for idx in range(k_tot)))

        def _solve_split_frame(p_op: int) -> int:
            s_l = 0
            for j, td in enumerate(T_data):
                if _dot(p_op, td):
                    s_l |= 1 << j
            p_l = _gf2_solve_col_linear(T_anc, n_anc_s, s_l)
            if p_l is None:
                raise AssertionError(f"Fredholm split_frame_{axis} solvability failed on slot {sa}")
            return p_l

        obs_surv: list[list[int]] = []
        ref_paulis_surv: list[str] = []
        s_pair = surv_bars[sa] ^ surv_bars[k_a + slot_b]
        pf_pair = _solve_split_frame(s_pair)
        obs_surv.append(
            sorted(
                [data_rec[q] for q in _bits(s_pair)]
                + [ref_rec[sa], ref_rec[k_a + slot_b]]
                + [split_recs[a] for a in _bits(pf_pair)]
            )
        )
        ref_paulis_surv.append("".join(surv_ch if idx in (sa, k_a + slot_b) else "I" for idx in range(k_tot)))
        for j in range(k_tot):
            if j in (sa, k_a + slot_b):
                continue
            p_spec = surv_bars[j]
            pf_j = _solve_split_frame(p_spec)
            obs_surv.append(
                sorted(
                    [data_rec[q] for q in _bits(p_spec)]
                    + [ref_rec[j]]
                    + [split_recs[a] for a in _bits(pf_j)]
                )
            )
            ref_paulis_surv.append("".join(surv_ch if idx == j else "I" for idx in range(k_tot)))

        obs_wit = [sorted([data_rec[q] for q in _bits(surv_bars[sa])] + [ref_rec[sa]])]
        ref_paulis_wit = ["".join(surv_ch if idx == sa else "I" for idx in range(k_tot))]

        p_out = f"circuits/s{sa}_{tag_pair}_{out_ch.lower()}.stim"
        p_surv = f"circuits/s{sa}_{tag_pair}_{surv_ch.lower()}.stim"
        p_w = f"circuits/s{sa}_{tag_pair}_{surv_ch.lower()}_wit.stim"
        idir.joinpath(p_out).write_text(
            _render_stim_zones(ref_qs, enc_out, r_in_ticks, inst_ticks, r_out_ticks, ro_out, dets_out, obs_out, m_total),
            encoding="utf-8",
        )
        idir.joinpath(p_surv).write_text(
            _render_stim_zones(ref_qs, enc_surv, r_in_ticks, inst_ticks, r_out_ticks, ro_surv, dets_surv, obs_surv, m_total),
            encoding="utf-8",
        )
        idir.joinpath(p_w).write_text(
            _render_stim_zones(ref_qs, enc_surv, r_in_ticks, inst_ticks, r_out_ticks, ro_surv, dets_surv, obs_wit, m_total),
            encoding="utf-8",
        )
        ctx_op = {"A": {"slot": sa, "basis": axis}, "B": {"slot": slot_b, "basis": axis}}
        for cid, chk, cpath, rp, npred in (
            (f"s{sa}_{tag_pair}_{out_ch.lower()}", "outcome", p_out, ref_paulis_out, len(obs_out)),
            (f"s{sa}_{tag_pair}_{surv_ch.lower()}", "survival", p_surv, ref_paulis_surv, len(obs_surv)),
            (f"s{sa}_{tag_pair}_{surv_ch.lower()}_wit", "witness", p_w, ref_paulis_wit, 1),
        ):
            ctx_entries.append({
                "context_id": cid,
                "basis": axis,
                "check": chk,
                "circuit_path": cpath,
                "operator_classes": ctx_op,
                "k_logical": k_tot,
                "n_data_out": n_base,
                "expected_ref_paulis": rp,
                "noiseless_obs_pred": [0] * npred,
                "r_in_rounds": {"A": r_in_a, "B": r_in_b},
                "r_out_rounds": {"A": r_out_a, "B": r_out_b},
            })

    routing_tile = fp - (n_a + len(hx_a) + len(hz_a) + n_b + len(hx_b) + len(hz_b))
    op_cls = {
        "A": [{"slots": list(slot_list), "bases": [axis]}],
        "B": [{"slots": [slot_b], "bases": [axis]}],
    }
    prim_entry: dict[str, Any] = {
        "primitive": "PPM_X",
        "n_inst": 1,
        "support": {"A": 1, "B": 1},
        "footprint_qubits": fp,
        "duration_ticks": max_dur,
        "routing_tile_qubits": routing_tile,
        "operator_classes": op_cls,
        "contexts": ctx_entries,
    }
    _attach_tier_fields(
        prim_entry,
        ctx_entries,
        evidence_tier=evidence_tier,
        target_shots=target_shots,
        anchors=anchors,
        anchor_shots=anchor_shots,
    )
    cid_out = (
        f"iface_m{len(slot_list)}_{party_a['card']['card_id']}_{party_b['card']['card_id']}_{contract}_{evidence_tier}"
        if card_id is None
        else str(card_id)
    )
    card: dict[str, Any] = {
        "schema_version": INTERFACE_SCHEMA,
        "card_id": cid_out,
        "contract": contract,
        "parties": {
            "A": {"card_digest": party_a["card"]["card_digest"], "block_qubit_map": "maps/A.json"},
            "B": {"card_digest": party_b["card"]["card_digest"], "block_qubit_map": "maps/B.json"},
        },
        "decoder": decoder_cfg,
        "primitives": [prim_entry],
    }
    card["card_digest"] = compute_card_digest(idir, card)
    dump_json_strict(card, idir.joinpath("card.json"))
    return {
        "card_id": cid_out,
        "card_dir": str(idir),
        "card_digest": card["card_digest"],
        "slots_a": slot_list,
        "axis": axis,
        "m_layers": eff_m,
        "r_merge": eff_r,
        "footprint_qubits": fp,
        "duration_ticks": max_dur,
        "routing_tile_qubits": routing_tile,
        "n_contexts": len(ctx_entries),
        "seam_ticks": seam_ticks,
        "r_in": (r_in_a, r_in_b),
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------



# ---------------------------------------------------------------------------
# T2: Contract-parameterized Stim noise injection & sparse-v1 DEM export
# ---------------------------------------------------------------------------

_DEFAULT_ONE_Q_GATES = frozenset({
    "H", "S", "S_DAG", "X", "Y", "Z", "H_XY", "H_YZ", "H_XZ",
    "SQRT_X", "SQRT_X_DAG", "SQRT_Y", "SQRT_Y_DAG",
})
_DEFAULT_TWO_Q_GATES = frozenset({
    "CX", "CNOT", "CY", "CZ", "SWAP", "ISWAP", "CXSWAP",
})


def _fraction_to_plain_decimal_str(val: Fraction, prec: int = 80) -> str:
    """Convert exact Fraction to plain decimal string without `ast.Div` (`/`)."""
    from decimal import Decimal, localcontext
    if not isinstance(val, Fraction):
        raise TypeError(f"Expected Fraction, got {type(val).__name__}")
    with localcontext() as ctx:
        ctx.prec = prec
        dec = Decimal(val.numerator).__truediv__(Decimal(val.denominator))
    s = format(dec, "f")
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s if s else "0"


def apply_contract_noise_to_stim(
    raw_stim_text: str,
    *,
    p_gate: Fraction = Fraction(1, 1000),
    idle_ratio: Fraction = Fraction(1, 1),
    one_q_gates: frozenset[str] = _DEFAULT_ONE_Q_GATES,
    two_q_gates: frozenset[str] = _DEFAULT_TWO_Q_GATES,
) -> tuple[str, dict[str, int]]:
    """Expand a noiseless 3-zone competition Stim circuit with configurable idle noise.

    Matches the frozen `free` contract layout exactly when `idle_ratio == Fraction(1, 1)`,
    and supports `free/sd-i10` (`Fraction(1, 10)`) and zero-idle diagnostics (`Fraction(0, 1)`).
    All gate/SPAM errors remain at `p_gate`; idle `DEPOLARIZE1` inside `ZONE_BODY` uses
    `p_idle = p_gate * idle_ratio` (omitted when `p_idle == 0`).
    """
    if not isinstance(p_gate, Fraction) or not (Fraction(0) <= p_gate <= Fraction(1)):
        raise ValueError(f"p_gate must be Fraction in [0,1], got {p_gate!r}")
    if not isinstance(idle_ratio, Fraction) or not (Fraction(0) <= idle_ratio <= Fraction(1)):
        raise ValueError(f"idle_ratio must be Fraction in [0,1], got {idle_ratio!r}")
    p_idle = p_gate * idle_ratio
    pg_s = _fraction_to_plain_decimal_str(p_gate)
    pi_s = _fraction_to_plain_decimal_str(p_idle)

    enc_ticks: list[list[tuple[str, list[int]]]] = []
    body_ticks: list[list[tuple[str, list[int]]]] = []
    ro_ops: list[tuple[str, list[int]]] = []
    dets_rec: list[list[int]] = []
    obs_rec: list[tuple[int, list[int]]] = []
    zone = ""
    cur: list[tuple[str, list[int]]] = []
    body_qs_set: set[int] = set()
    n_meas = 0

    for raw_ln in raw_stim_text.splitlines():
        ln = raw_ln.strip()
        if not ln or ln.startswith("#"):
            continue
        if ln == "ZONE_ENCODE":
            zone = "encode"
            cur = []
            continue
        if ln == "ZONE_BODY":
            if zone == "encode" and cur:
                enc_ticks.append(cur)
            zone = "body"
            cur = []
            continue
        if ln in ("INSTANCE_START", "INSTANCE_END"):
            continue
        if ln == "ZONE_READOUT":
            if zone == "body" and cur:
                body_ticks.append(cur)
            zone = "readout"
            cur = []
            continue
        if ln == "TICK":
            if zone == "encode":
                enc_ticks.append(cur)
            elif zone == "body":
                body_ticks.append(cur)
            cur = []
            continue
        if ln.startswith("DETECTOR"):
            toks = ln.split()
            recs = [int(t[4:-1]) for t in toks if t.startswith("rec[") and t.endswith("]")]
            dets_rec.append(recs)
            continue
        if ln.startswith("OBSERVABLE_INCLUDE("):
            oid = int(ln.split("(", 1)[1].split(")", 1)[0])
            toks = ln.split()
            recs = [int(t[4:-1]) for t in toks if t.startswith("rec[") and t.endswith("]")]
            obs_rec.append((oid, recs))
            continue
        toks = ln.split()
        op = toks[0]
        if op in ("DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Y_ERROR", "Z_ERROR") or "(" in op:
            raise ValueError(f"Entrant noise op forbidden in raw Stim input: {ln!r}")
        qargs = [int(x) for x in toks[1:]]
        if op in ("M", "MX", "MZ"):
            n_meas += len(qargs)
        if zone == "encode":
            cur.append((op, qargs))
        elif zone == "body":
            cur.append((op, qargs))
            body_qs_set.update(qargs)
        elif zone == "readout":
            ro_ops.append((op, qargs))
        else:
            raise ValueError(f"Instruction outside 3-zone headers: {ln!r}")

    body_qs = sorted(body_qs_set)
    lines: list[str] = []
    n_idle_locs = 0
    n_2q_gates = 0
    n_1q_gates = 0
    n_spam_ops = 0
    n_body_ticks = 0

    for tick_ops in enc_ticks:
        for op, qargs in tick_ops:
            lines.append(f"{op} " + " ".join(str(q) for q in qargs))
    for tick_ops in body_ticks:
        n_body_ticks += 1
        touched: set[int] = set()
        for op, qargs in tick_ops:
            touched.update(qargs)
            ql = " ".join(str(q) for q in qargs)
            if op == "R":
                n_spam_ops += len(qargs)
                lines.append(f"R {ql}")
                if p_gate > 0:
                    lines.append(f"X_ERROR({pg_s}) {ql}")
            elif op == "RX":
                n_spam_ops += len(qargs)
                lines.append(f"RX {ql}")
                if p_gate > 0:
                    lines.append(f"Z_ERROR({pg_s}) {ql}")
            elif op in one_q_gates:
                n_1q_gates += len(qargs)
                lines.append(f"{op} {ql}")
                if p_gate > 0:
                    lines.append(f"DEPOLARIZE1({pg_s}) {ql}")
            elif op in two_q_gates:
                n_2q_gates += len(qargs) // 2
                lines.append(f"{op} {ql}")
                if p_gate > 0:
                    lines.append(f"DEPOLARIZE2({pg_s}) {ql}")
            elif op == "M":
                n_spam_ops += len(qargs)
                if p_gate > 0:
                    lines.append(f"X_ERROR({pg_s}) {ql}")
                lines.append(f"M {ql}")
            elif op == "MX":
                n_spam_ops += len(qargs)
                if p_gate > 0:
                    lines.append(f"Z_ERROR({pg_s}) {ql}")
                lines.append(f"MX {ql}")
            else:
                lines.append(f"{op} {ql}")
        idle = [q for q in body_qs if q not in touched]
        if idle:
            n_idle_locs += len(idle)
            if p_idle > 0:
                lines.append(f"DEPOLARIZE1({pi_s}) " + " ".join(str(q) for q in idle))
        lines.append("TICK")
    for op, qargs in ro_ops:
        lines.append(f"{op} " + " ".join(str(q) for q in qargs))
    for recs in dets_rec:
        tgts = [f"rec[{idx if idx < 0 else idx - n_meas}]" for idx in recs]
        if tgts:
            lines.append("DETECTOR " + " ".join(tgts))
    for oid, recs in obs_rec:
        tgts = [f"rec[{idx if idx < 0 else idx - n_meas}]" for idx in recs]
        if tgts:
            lines.append(f"OBSERVABLE_INCLUDE({oid}) " + " ".join(tgts))
    text = "\n".join(lines) + "\n"
    stats = {
        "n_body_ticks": n_body_ticks,
        "n_body_qubits": len(body_qs),
        "n_idle_locs": n_idle_locs,
        "n_2q_gates": n_2q_gates,
        "n_1q_gates": n_1q_gates,
        "n_spam_ops": n_spam_ops,
        "p_gate": pg_s,
        "idle_ratio": f"{idle_ratio.numerator}/{idle_ratio.denominator}",
        "p_idle": pi_s,
    }
    return text, stats


def write_sparse_v1_dem_json(circ: Any, out_path: str | Path) -> dict[str, Any]:
    """Export Stim circuit detector error model into merged `sparse-v1` JSON (zero IEEE floats)."""
    from decimal import Decimal
    dem = circ.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)
    merged: dict[tuple[tuple[int, ...], int], Decimal] = {}
    max_deg = 0
    one = Decimal(1)
    half = Decimal("0.5")
    cap = Decimal("0.499999999999999999")
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = Decimal(str(inst.args_copy()[0]))
        if p <= 0:
            continue
        seen: set[int] = set()
        om = 0
        for tgt in inst.targets_copy():
            if tgt.is_relative_detector_id():
                d = int(tgt.val)
                if d in seen:
                    seen.remove(d)
                else:
                    seen.add(d)
            elif tgt.is_logical_observable_id():
                om ^= 1 << int(tgt.val)
        dt = tuple(sorted(seen))
        if not dt and om == 0:
            continue
        if len(dt) > max_deg:
            max_deg = len(dt)
        k = (dt, om)
        if k in merged:
            q = merged[k]
            merged[k] = q * (one - p) + p * (one - q)
        else:
            merged[k] = p
    mechs: list[list[Any]] = []
    for (dt, om), p in sorted(merged.items()):
        if p <= 0:
            continue
        if p >= half:
            p = cap
        mechs.append([format(p, "f"), list(dt), int(om)])
    op = Path(out_path)
    op.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "format": "sparse-v1",
        "syndrome_format": "sparse-lines",
        "num_detectors": int(circ.num_detectors),
        "num_observables": int(circ.num_observables),
        "n_mechs": len(mechs),
        "max_det_deg": int(max_deg),
        "mechanisms": mechs,
    }
    op.write_text(json.dumps(payload, separators=(",", ":")) + "\n", encoding="utf-8")
    return {
        "path": str(op),
        "sha256": file_sha256(op),
        "n_det": int(circ.num_detectors),
        "n_obs": int(circ.num_observables),
        "n_mechs": len(mechs),
        "max_det_deg": int(max_deg),
        "bytes": int(op.stat().st_size),
    }


# ---------------------------------------------------------------------------
# T7: Control P17 export checks (local final detectors + non-redundant obs)
# ---------------------------------------------------------------------------

_P17_NOISE_OPS = ("DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Y_ERROR", "Z_ERROR")


def _int_median(vals: Sequence[int]) -> int:
    s = sorted(int(v) for v in vals)
    if not s:
        return 0
    m = len(s) // 2
    if len(s) % 2 == 1:
        return s[m]
    return (s[m - 1] + s[m]) // 2


def faults_per_detector(circuit: Any) -> list[int]:
    """Return count of distinct DEM error mechanisms touching each detector."""
    from collections import Counter
    cnt: Counter[int] = Counter()
    for inst in circuit.detector_error_model(decompose_errors=False, allow_gauge_detectors=False).flattened():
        if inst.type == "error":
            cnt.update(t.val for t in inst.targets_copy() if t.is_relative_detector_id())
    return [int(cnt[k]) for k in range(int(circuit.num_detectors))]


def check_final_detectors_local(
    circuit: Any,
    n_final: int,
    *,
    max_final_median: int = 80,
) -> dict[str, Any]:
    """Reject circuits whose final `n_final` detectors touch too many DEM mechanisms."""
    fpd = faults_per_detector(circuit)
    if n_final <= 0 or n_final > len(fpd):
        return {"pass": False, "reason": f"bad n_final={n_final} for {len(fpd)} dets"}
    med_all = _int_median(fpd)
    med_fin = _int_median(fpd[-n_final:])
    max_fin = max(fpd[-n_final:])
    ok = med_fin <= max_final_median
    return {
        "n_detectors": int(circuit.num_detectors),
        "n_final": int(n_final),
        "median_all_faults_per_det": med_all,
        "median_final_faults_per_det": med_fin,
        "max_final_faults_per_det": max_fin,
        "threshold_max_final_median": int(max_final_median),
        "pass": bool(ok),
    }


def check_observable_independence(
    stim_text: str,
    basis: str,
    flips_supp: Sequence[Sequence[int]],
    expected_obs: int,
    *,
    cut_line_idx: int | None = None,
) -> dict[str, Any]:
    """Verify via noiseless GF(2) rank that declared observables are independent and match `expected_obs`."""
    import stim
    lines = [
        x for x in stim_text.splitlines()
        if x.strip() and x.split("(")[0].split(" ")[0] not in _P17_NOISE_OPS
    ]
    if cut_line_idx is None:
        gate = next(k for k, x in enumerate(lines) if x.startswith(("CX", "CZ")))
        cut = next(k for k, x in enumerate(lines) if k > gate and x.split(" ")[0] in ("R", "RX", "RZ"))
    else:
        cut = int(cut_line_idx)
    err = "Z_ERROR(1) " if basis.upper() == "X" else "X_ERROR(1) "
    responses = []
    for supp in flips_supp:
        if not supp:
            continue
        c = stim.Circuit("\n".join(lines[:cut] + [err + " ".join(str(q) for q in supp)] + lines[cut:]))
        dets, obs = c.compile_detector_sampler(seed=0).sample(2, separate_observables=True)
        if dets.any():
            return {"pass": False, "reason": "logical flip fired detector(s)"}
        if not (obs == obs[0]).all():
            return {"pass": False, "reason": "nondeterministic observable under noiseless flip"}
        responses.append(obs[0])
    n_obs = int(len(responses[0])) if responses else 0
    pivots: dict[int, tuple[int, int]] = {}
    redundant: list[list[int]] = []
    for i in range(n_obs):
        v = sum(int(r[i]) << j for j, r in enumerate(responses))
        combo = 1 << i
        while v:
            b = v.bit_length() - 1
            if b not in pivots:
                pivots[b] = (v, combo)
                break
            v ^= pivots[b][0]
            combo ^= pivots[b][1]
        else:
            redundant.append([k for k in range(n_obs) if (combo >> k) & 1])
    indep = len(pivots)
    ok = (n_obs == int(expected_obs) and indep == int(expected_obs) and len(redundant) == 0)
    return {
        "n_observables": n_obs,
        "n_independent": indep,
        "expected_obs": int(expected_obs),
        "n_redundant_combos": len(redundant),
        "sample_redundant": redundant[:3],
        "pass": bool(ok),
    }


def _corrupt_nonlocal_final_detectors(stim_text: str, n_final: int) -> str:
    lines = stim_text.splitlines()
    det_idxs = [k for k, ln in enumerate(lines) if ln.startswith("DETECTOR")][-n_final:]
    for k in det_idxs:
        toks = lines[k].split()
        recs = [t for t in toks if t.startswith("rec[")]
        if len(recs) >= 2:
            head = [t for t in toks if not t.startswith("rec[")]
            lines[k] = " ".join(head + recs[:-1])
    return "\n".join(lines) + "\n"


def _corrupt_redundant_observable(stim_text: str) -> str:
    lines = stim_text.splitlines()
    obs_lines = [ln for ln in lines if ln.startswith("OBSERVABLE_INCLUDE")]
    if len(obs_lines) < 2:
        raise ValueError("Need >= 2 observables for P17b corruption")
    new_oid = len(obs_lines)
    r0 = [t for t in obs_lines[0].split() if t.startswith("rec[")]
    r1 = [t for t in obs_lines[1].split() if t.startswith("rec[")]
    s = set(r0) ^ set(r1)
    lines.append(f"OBSERVABLE_INCLUDE({new_oid}) " + " ".join(sorted(s)))
    return "\n".join(lines) + "\n"


def audit_circuit_export_p17(
    stim_text: str,
    *,
    basis: str,
    n_final: int,
    flips_supp: Sequence[Sequence[int]],
    expected_obs: int,
    max_final_median: int = 80,
    cut_line_idx: int | None = None,
    run_neg_controls: bool = True,
) -> dict[str, Any]:
    """Run T7 / Control P17 checks on a Stim circuit (plus P17a/P17b negative controls)."""
    import stim
    circ = stim.Circuit(stim_text)
    c1 = check_final_detectors_local(circ, n_final, max_final_median=max_final_median)
    c2 = check_observable_independence(stim_text, basis, flips_supp, expected_obs, cut_line_idx=cut_line_idx)
    res: dict[str, Any] = {
        "check_final_detectors": c1,
        "check_observable_independence": c2,
        "clean_pass": bool(c1["pass"] and c2["pass"]),
    }
    if run_neg_controls:
        bad_a_txt = _corrupt_nonlocal_final_detectors(stim_text, n_final)
        p17a_caught = False
        p17a_reason = ""
        try:
            bad_a_circ = stim.Circuit(bad_a_txt)
            ca = check_final_detectors_local(bad_a_circ, n_final, max_final_median=max_final_median)
            if not ca["pass"]:
                p17a_caught = True
                p17a_reason = f"median_final_jumped_to_{ca['median_final_faults_per_det']}"
        except Exception as exc:
            p17a_caught = True
            p17a_reason = f"nondeterministic_raised:{type(exc).__name__}"
        bad_b_txt = _corrupt_redundant_observable(stim_text)
        cb = check_observable_independence(bad_b_txt, basis, flips_supp, expected_obs, cut_line_idx=cut_line_idx)
        p17b_caught = (not cb["pass"]) and (int(cb.get("n_redundant_combos", 0)) >= 1)
        res["neg_p17a_omitted_last_round"] = {"caught": bool(p17a_caught), "reason": p17a_reason}
        res["neg_p17b_redundant_obs"] = {"caught": bool(p17b_caught), "n_redundant": int(cb.get("n_redundant_combos", 0))}
        res["pass"] = bool(res["clean_pass"] and p17a_caught and p17b_caught)
    else:
        res["pass"] = bool(res["clean_pass"])
    return res


def assert_circuit_export_p17(stim_text: str, **kwargs: Any) -> dict[str, Any]:
    """Loudly raise `ValueError` if any T7 / Control P17 check fails."""
    res = audit_circuit_export_p17(stim_text, **kwargs)
    if not res["pass"]:
        raise ValueError(f"T7 / Control P17 export check failed: {json.dumps(res, sort_keys=True)}")
    return res

def _build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="python3 -m ftqc_cards.uhr.competition_export",
        description="Export strict competition v2 component and interface price cards.",
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    pc = sub.add_parser("component", help="Export a component card (MEM, IO, PPM_IN, optional PPM_X).")
    pc.add_argument("--code", required=True, help="Roster code name (or Surf3 / Steane for testing).")
    pc.add_argument("--out", required=True, help="Output card directory.")
    pc.add_argument("--card-id", default=None)
    pc.add_argument("--contract", default=FREE_CONTRACT_ID)
    pc.add_argument("--evidence-tier", default="measured", choices=("measured", "anchored"))
    pc.add_argument("--d-window", type=int, default=None)
    pc.add_argument("--r-merge", type=int, default=None)
    pc.add_argument("--ppm-in-m-layers", type=int, default=None)
    pc.add_argument("--ppm-x-m-layers", type=int, default=None)
    pc.add_argument("--slot-idx", type=int, default=0)
    pc.add_argument("--c-links", type=int, default=1)
    pc.add_argument("--no-ppm-in", action="store_true")
    pc.add_argument("--include-ppm-x", action="store_true")
    pc.add_argument("--sequential", action="store_true")
    pc.add_argument("--target-shots", type=int, default=10000)
    pc.add_argument("--anchor", action="append", dest="anchors", default=None)
    pc.add_argument("--anchor-shots", type=int, default=20000)
    pc.add_argument("--decoder-src-dir", default=None)
    pc.add_argument("--allow-placeholder-decoder", action="store_true")

    pi = sub.add_parser("interface", help="Export a Claim U1 Regime-2 interface card.")
    pi.add_argument("--party-a", required=True, help="Party A component card directory.")
    pi.add_argument("--party-b", required=True, help="Party B component card directory.")
    pi.add_argument("--out", required=True, help="Output interface card directory.")
    pi.add_argument("--card-id", default=None)
    pi.add_argument("--contract", default=FREE_CONTRACT_ID)
    pi.add_argument("--evidence-tier", default="measured", choices=("measured", "anchored"))
    pi.add_argument("--slot-a", type=int, default=0)
    pi.add_argument("--slot-b", type=int, default=0)
    pi.add_argument("--m-layers", type=int, default=None)
    pi.add_argument("--r-merge", type=int, default=None)
    pi.add_argument("--c-links", type=int, default=1)
    pi.add_argument("--target-shots", type=int, default=10000)
    pi.add_argument("--anchor", action="append", dest="anchors", default=None)
    pi.add_argument("--anchor-shots", type=int, default=20000)
    pi.add_argument("--decoder-src-dir", default=None)
    pi.add_argument("--allow-placeholder-decoder", action="store_true")
    return ap


def main(argv: Sequence[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    if args.cmd == "component":
        info = export_uhr_component_card(
            args.code,
            args.out,
            card_id=args.card_id,
            contract=args.contract,
            evidence_tier=args.evidence_tier,
            d_window=args.d_window,
            r_merge=args.r_merge,
            ppm_in_m_layers=args.ppm_in_m_layers,
            ppm_x_m_layers=args.ppm_x_m_layers,
            slot_idx=args.slot_idx,
            c_links=args.c_links,
            include_ppm_in=not args.no_ppm_in,
            include_ppm_x=args.include_ppm_x,
            interleave=not args.sequential,
            target_shots=args.target_shots,
            anchors=args.anchors,
            anchor_shots=args.anchor_shots,
            decoder_src_dir=args.decoder_src_dir,
            allow_placeholder_decoder=args.allow_placeholder_decoder,
        )
    else:
        info = export_uhr_surface_interface_card(
            args.party_a,
            args.party_b,
            args.out,
            card_id=args.card_id,
            contract=args.contract,
            evidence_tier=args.evidence_tier,
            slot_a=args.slot_a,
            slot_b=args.slot_b,
            m_layers=args.m_layers,
            r_merge=args.r_merge,
            c_links=args.c_links,
            target_shots=args.target_shots,
            anchors=args.anchors,
            anchor_shots=args.anchor_shots,
            decoder_src_dir=args.decoder_src_dir,
            allow_placeholder_decoder=args.allow_placeholder_decoder,
        )
    sys.stdout.write(json.dumps(info, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
