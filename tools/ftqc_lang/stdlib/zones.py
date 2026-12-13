"""Reusable FTQL zone constructors (`A4`, Layer 1 stdlib)."""

from __future__ import annotations

from typing import Any

from ..types import zone
from ..units import qubits


def surface_zone(
    zone_id: str,
    *,
    distance: int,
    n_blocks: int = 1,
    connectivity: str = "2D-Grid",
    buffer_rounds: int | None = None,
    rounds_per_window: int | None = None,
    surgery_count: int | str = 0,
    windows: list[dict[str, Any]] | None = None,
    peierls_options: dict[str, Any] | None = None,
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified `surface_peierls` memory/surgery zone with auto window counts."""
    d_val = int(distance)
    r_val = int(rounds_per_window if rounds_per_window is not None else d_val)
    wins = list(windows) if windows is not None else [
        {"name": f"{zone_id}_mem", "kind": "surface_memory", "distance": d_val, "rounds": r_val, "count": "auto"}
    ]
    if windows is None and surgery_count:
        wins.append(
            {"name": f"{zone_id}_surg", "kind": "patch_pair", "distance": d_val, "rounds": r_val, "count": surgery_count}
        )
    return zone(
        zone_id,
        "surface_peierls",
        n_blocks=n_blocks,
        k_block=1,
        physical_qubits_per_block=qubits(2 * d_val * d_val),
        connectivity=connectivity,
        distance=d_val,
        buffer_rounds=d_val if buffer_rounds is None else buffer_rounds,
        windows=wins,
        peierls_options=peierls_options,
        noise_rates=noise_rates,
    )


def pp104_memory_zone(
    zone_id: str = "mem_pp104",
    *,
    n_blocks: int = 1,
    k_block: int = 30,
    distance: int | None = None,
    physical_qubits_per_block: Any = None,
    addressability: str = "hot_alu_fetch",
    detector_range: int = 2,
    reg_x: str = "uhr_pp104_mem_glpuf_r2_x_w4_p200k",
    reg_z: str = "uhr_pp104_mem_glpuf_r2_z_w4_p200k",
    reg_sha_x: str | None = None,
    reg_sha_z: str | None = None,
    terms: list[dict[str, Any]] | None = None,
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified `pp104` cluster_cert memory zone with auto window counts."""
    if terms is None:
        tx: dict[str, Any] = {"name": f"{zone_id}_x", "registry_id": reg_x, "sector": "X", "role": "memory", "count": "auto"}
        tz: dict[str, Any] = {"name": f"{zone_id}_z", "registry_id": reg_z, "sector": "Z", "role": "memory", "count": "auto"}
        if reg_sha_x is not None:
            tx["registry_sha256"] = reg_sha_x
        if reg_sha_z is not None:
            tz["registry_sha256"] = reg_sha_z
        tlist = [tx, tz]
    else:
        tlist = list(terms)
    kw_d = {"distance": int(distance)} if distance is not None else {}
    return zone(
        zone_id,
        "cluster_cert",
        n_blocks=n_blocks,
        k_block=k_block,
        physical_qubits_per_block=physical_qubits_per_block,
        connectivity="All-to-All",
        addressability=addressability,
        decoder={"algorithm": "equivariant_localized", "detector_range": int(detector_range)},
        terms=tlist,
        noise_rates=noise_rates,
        **kw_d,
    )


def aft_alu_zone(
    zone_id: str = "aft_alu",
    *,
    n_blocks: int = 2,
    distance: int = 11,
    p_tag: str = "p2e5",
    r_tag: str = "r1",
    physical_qubits_per_block: Any = None,
    windows: list[dict[str, Any]] | None = None,
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified `aft_lop_cw` surface-LOP ALU zone with auto window counts."""
    if windows is None:
        d_s = int(distance)
        wlist = [
            {"name": "lop_mem_x", "kind": "surface_lop", "registry_id": f"aft_lop_mem_x_d{d_s}_{r_tag}_{p_tag}", "sector": "X", "role": "memory", "count": "auto"},
            {"name": "lop_mem_z", "kind": "surface_lop", "registry_id": f"aft_lop_mem_z_d{d_s}_{r_tag}_{p_tag}", "sector": "Z", "role": "memory", "count": "auto"},
            {"name": "lop_cx_x", "kind": "surface_lop", "registry_id": f"aft_lop_cx_x_d{d_s}_{r_tag}_{p_tag}", "sector": "X", "role": "cnot", "count": "auto"},
            {"name": "lop_cx_z", "kind": "surface_lop", "registry_id": f"aft_lop_cx_z_d{d_s}_{r_tag}_{p_tag}", "sector": "Z", "role": "cnot", "count": "auto"},
        ]
    else:
        wlist = list(windows)
    return zone(
        zone_id,
        "aft_lop_cw",
        n_blocks=n_blocks,
        k_block=1,
        physical_qubits_per_block=physical_qubits_per_block,
        connectivity="All-to-All",
        windows=wlist,
        noise_rates=noise_rates,
    )


def bb_memory_zone(
    zone_id: str = "mem_bb144",
    *,
    n_blocks: int = 1,
    k_block: int = 12,
    distance: int | None = None,
    physical_qubits_per_block: Any = None,
    addressability: str = "hot_alu_fetch",
    detector_range: int = 2,
    reg_x: str = "bb144_bbp_r2_x_w4",
    reg_z: str = "bb144_bbp_r2_z_w4",
    terms: list[dict[str, Any]] | None = None,
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified BB144 `cluster_cert` memory zone with auto window counts."""
    tlist = list(terms) if terms is not None else [
        {"name": f"{zone_id}_x", "registry_id": reg_x, "sector": "X", "role": "memory", "count": "auto"},
        {"name": f"{zone_id}_z", "registry_id": reg_z, "sector": "Z", "role": "memory", "count": "auto"},
    ]
    kw_d = {"distance": int(distance)} if distance is not None else {}
    return zone(
        zone_id,
        "cluster_cert",
        n_blocks=n_blocks,
        k_block=k_block,
        physical_qubits_per_block=physical_qubits_per_block,
        connectivity="All-to-All",
        addressability=addressability,
        decoder={"algorithm": "equivariant_localized", "detector_range": int(detector_range)},
        terms=tlist,
        noise_rates=noise_rates,
        **kw_d,
    )
