"""Schema, lowering templates, and metadata validators for `aft-correlated-cert-2`.

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

from typing import Any

SCHEMA_PLACED = "ftqc_aft-placed-2"
ENGINE_PLACED = "aft-correlated-cert-2"
MAX_COND_BITS_PER_WINDOW = 4

NON_CLIFFORD_KINDS = frozenset({"ccx", "ccz", "and", "cswap", "t", "tdg"})
CLIFFORD_1Q_KINDS = frozenset({"h", "s", "sdg", "x", "y", "z", "id"})
CLIFFORD_2Q_KINDS = frozenset({"cx", "cz", "swap"})

# Declarative lowering templates for every non-Clifford gate.
# Sub-op entries: (kind, wire_refs, cond_ref_or_None, meas_bit_ref_or_None)
# Wire refs: "q0", "q1", "q2" refer to the gate's logical qubits; "s0".."s3" refer to magic/workspace patches.
LOWERING_TEMPLATES: dict[str, dict[str, Any]] = {
    "ccz_teleport": {
        "resource": "ccz",
        "magic_units": 1,
        "magic_patches": 3,
        "workspace_blocks": 0,
        "supported_ops": ("ccx", "ccz", "and"),
        "ops_by_kind": {
            "ccx": [
                ("h", ("q2",), None, None),
                ("cx", ("q0", "s0"), None, None),
                ("cx", ("q1", "s1"), None, None),
                ("cx", ("q2", "s2"), None, None),
                ("h", ("q2",), None, None),
                ("measure", ("s0",), None, "m0"),
                ("measure", ("s1",), None, "m1"),
                ("measure", ("s2",), None, "m2"),
                ("cx", ("q1", "q2"), "m0", None),
                ("cx", ("q0", "q2"), "m1", None),
                ("cz", ("q0", "q1"), "m2", None),
            ],
            "and": [
                ("h", ("q2",), None, None),
                ("cx", ("q0", "s0"), None, None),
                ("cx", ("q1", "s1"), None, None),
                ("cx", ("q2", "s2"), None, None),
                ("h", ("q2",), None, None),
                ("measure", ("s0",), None, "m0"),
                ("measure", ("s1",), None, "m1"),
                ("measure", ("s2",), None, "m2"),
                ("cx", ("q1", "q2"), "m0", None),
                ("cx", ("q0", "q2"), "m1", None),
                ("cz", ("q0", "q1"), "m2", None),
            ],
            "ccz": [
                ("cx", ("q0", "s0"), None, None),
                ("cx", ("q1", "s1"), None, None),
                ("cx", ("q2", "s2"), None, None),
                ("measure", ("s0",), None, "m0"),
                ("measure", ("s1",), None, "m1"),
                ("measure", ("s2",), None, "m2"),
                ("cz", ("q1", "q2"), "m0", None),
                ("cz", ("q0", "q2"), "m1", None),
                ("cz", ("q0", "q1"), "m2", None),
            ],
        },
    },
    "jones_4t": {
        "resource": "t",
        "magic_units": 4,
        "magic_patches": 4,
        "workspace_blocks": 4,
        "supported_ops": ("ccx", "ccz", "and"),
        "ops_by_kind": {
            "ccx": [
                ("h", ("q2",), None, None),
                ("cx", ("q0", "s0"), None, None),
                ("measure", ("s0",), None, "m0"),
                ("cx", ("q0", "s1"), "m0", None),
                ("cx", ("q1", "s1"), None, None),
                ("measure", ("s1",), None, "m1"),
                ("cz", ("q0", "q1"), "m1", None),
                ("cx", ("q0", "s2"), None, None),
                ("cx", ("q1", "s2"), None, None),
                ("measure", ("s2",), None, "m2"),
                ("cz", ("q0", "q1"), "m2", None),
                ("cx", ("q2", "s3"), None, None),
                ("measure", ("s3",), None, "m3"),
                ("cz", ("q0", "q1"), "m3", None),
                ("h", ("q2",), None, None),
            ],
            "and": [
                ("h", ("q2",), None, None),
                ("cx", ("q0", "s0"), None, None),
                ("measure", ("s0",), None, "m0"),
                ("cx", ("q0", "s1"), "m0", None),
                ("cx", ("q1", "s1"), None, None),
                ("measure", ("s1",), None, "m1"),
                ("cz", ("q0", "q1"), "m1", None),
                ("cx", ("q0", "s2"), None, None),
                ("cx", ("q1", "s2"), None, None),
                ("measure", ("s2",), None, "m2"),
                ("cz", ("q0", "q1"), "m2", None),
                ("cx", ("q2", "s3"), None, None),
                ("measure", ("s3",), None, "m3"),
                ("cz", ("q0", "q1"), "m3", None),
                ("h", ("q2",), None, None),
            ],
            "ccz": [
                ("cx", ("q0", "s0"), None, None),
                ("measure", ("s0",), None, "m0"),
                ("cx", ("q0", "s1"), "m0", None),
                ("cx", ("q1", "s1"), None, None),
                ("measure", ("s1",), None, "m1"),
                ("cz", ("q0", "q1"), "m1", None),
                ("cx", ("q0", "s2"), None, None),
                ("cx", ("q1", "s2"), None, None),
                ("measure", ("s2",), None, "m2"),
                ("cz", ("q0", "q1"), "m2", None),
                ("cx", ("q2", "s3"), None, None),
                ("measure", ("s3",), None, "m3"),
                ("cz", ("q0", "q1"), "m3", None),
            ],
        },
    },
    "t_teleport": {
        "resource": "t",
        "magic_units": 1,
        "magic_patches": 1,
        "workspace_blocks": 0,
        "supported_ops": ("t", "tdg"),
        "ops_by_kind": {
            "t": [
                ("cx", ("q0", "s0"), None, None),
                ("measure", ("s0",), None, "m0"),
                ("s", ("q0",), "m0", None),
            ],
            "tdg": [
                ("cx", ("q0", "s0"), None, None),
                ("measure", ("s0",), None, "m0"),
                ("sdg", ("q0",), "m0", None),
            ],
        },
    },
    "cswap_gadget": {
        "resource": "ccz",
        "magic_units": 1,
        "magic_patches": 3,
        "workspace_blocks": 0,
        "supported_ops": ("cswap",),
        "ops_by_kind": {
            "cswap": [
                ("cx", ("q2", "q1"), None, None),
                ("h", ("q2",), None, None),
                ("cx", ("q0", "s0"), None, None),
                ("cx", ("q1", "s1"), None, None),
                ("cx", ("q2", "s2"), None, None),
                ("h", ("q2",), None, None),
                ("measure", ("s0",), None, "m0"),
                ("measure", ("s1",), None, "m1"),
                ("measure", ("s2",), None, "m2"),
                ("cx", ("q1", "q2"), "m0", None),
                ("cx", ("q0", "q2"), "m1", None),
                ("cz", ("q0", "q1"), "m2", None),
                ("cx", ("q2", "q1"), None, None),
            ],
        },
    },
}


def validate_division_metadata(
    *,
    connectivity: str | None,
    division_name: str | None = None,
    division_id: str | None = None,
    hardware: str | None = None,
) -> None:
    """Enforce C130 DIVISION-LABEL-MISMATCH across connectivity and division labels."""
    conn = str(connectivity or "")
    dn = str(division_name or "")
    did = str(division_id or "")
    combined = f"{dn} {did}".lower()
    if conn == "All-to-All" and ("2d-grid" in combined or "2d_grid" in combined or "grid" in combined and "all-to-all" not in combined):
        raise ValueError(
            f"DIVISION-LABEL-MISMATCH: All-to-All entry carries 2D-Grid division label ({division_name!r} / {division_id!r})"
        )
    if conn == "2D-Grid" and ("all-to-all" in combined or "all2all" in combined or "aft_" in combined):
        raise ValueError(
            f"DIVISION-LABEL-MISMATCH: 2D-Grid entry carries All-to-All/AFT division label ({division_name!r} / {division_id!r})"
        )
    if hardware and conn == "2D-Grid" and "all-to-all" in hardware.lower():
        raise ValueError(f"DIVISION-LABEL-MISMATCH: hardware={hardware!r} conflicts with connectivity={conn!r}")


def expand_lowering_template(
    op_idx: int,
    kind: str,
    qubits: tuple[int, ...],
    template_name: str,
    first_patch_wire: int,
) -> tuple[list[dict[str, Any]], int]:
    """Expand one QASM3 non-Clifford op into explicit lowered sub-ops."""
    tmpl = LOWERING_TEMPLATES.get(template_name)
    if tmpl is None:
        raise ValueError(f"MAGIC-CONSUMPTION-UNLOWERED: unknown lowering template {template_name!r}")
    if kind not in tmpl["supported_ops"]:
        raise ValueError(
            f"MAGIC-CONSUMPTION-UNLOWERED: template {template_name!r} does not support op {kind!r}"
        )
    sub_spec = tmpl["ops_by_kind"][kind]
    n_patches = int(tmpl["magic_patches"])
    w_map: dict[str, int] = {f"q{i}": int(q) for i, q in enumerate(qubits)}
    for p_i in range(n_patches):
        w_map[f"s{p_i}"] = first_patch_wire + p_i

    out: list[dict[str, Any]] = []
    for s_idx, (skind, wrefs, cref, mref) in enumerate(sub_spec):
        swires = tuple(w_map[r] for r in wrefs)
        cond_key = f"nc_{op_idx}:{cref}" if cref is not None else None
        meas_bit = f"nc_{op_idx}:{mref}" if mref is not None else None
        out.append({
            "lowered_id": f"nc_{op_idx}/{s_idx}",
            "parent_qasm_idx": op_idx,
            "parent_nc_kind": kind,
            "kind": skind,
            "qubits": swires,
            "cond_bit": cond_key,
            "cond_neg": False,
            "meas_bit": meas_bit,
            "is_nc_part": True,
            "is_magic_state_wire": tuple(r.startswith("s") for r in wrefs),
        })
    return out, n_patches
