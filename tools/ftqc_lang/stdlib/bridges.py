"""Reusable FTQL bridge constructors (`A4`, Layer 1 stdlib)."""

from __future__ import annotations

from typing import Any

from ..types import bridge
from ..units import exact_pos_int, ticks


def knill_barrier_bridge(
    *,
    bridge_id: str = "knill_barrier_bus",
    source: str,
    target: str,
    distance: int | str | None = None,
    b_rounds: int | str | None = "auto",
    bridge_qubits: Any = "auto",
    count: int | str | None = "auto",
    latency: Any = None,
    connectivity: str = "All-to-All",
    sector: str = "XZ",
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a costed `placement_b_knill` barrier bridge with A2 cut/width/footprint auto-derivation."""
    return bridge(
        bridge_id,
        "placement_b_knill",
        source=source,
        target=target,
        bridge_qubits=bridge_qubits,
        latency=latency,
        connectivity=connectivity,
        count=count,
        distance=distance,
        b_rounds=b_rounds,
        sector=sector,
        noise_rates=noise_rates,
    )


def teleport_bridge(
    *,
    bridge_id: str = "teleport_fetch_bridge",
    source: str,
    target: str,
    bridge_qubits: Any = None,
    registry_id: str,
    registry_sha256: str | None = None,
    count: int | str | None = 1,
    latency: Any = None,
    connectivity: str = "All-to-All",
    registry_kind: str = "cluster_cert",
    decoder: dict[str, Any] | None = None,
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a costed `teleport_ancilla` bridge pinned to a certified registry entry."""
    params = {
        "registry_kind": str(registry_kind),
        "decoder": decoder or {"algorithm": "equivariant_localized", "detector_range": 2},
    }
    return bridge(
        bridge_id,
        "teleport_ancilla",
        source=source,
        target=target,
        bridge_qubits=bridge_qubits,
        latency=latency,
        connectivity=connectivity,
        count=count,
        registry_id=registry_id,
        registry_sha256=registry_sha256,
        noise_rates=noise_rates,
        params=params,
    )


def lattice_surgery_bridge(
    *,
    bridge_id: str = "ls_bus",
    source: str,
    target: str,
    distance: int,
    b_rounds: int | None = None,
    bridge_qubits: Any = None,
    count: int = 1,
    latency: Any = None,
    connectivity: str = "2D-Grid",
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a costed `lattice_surgery_bus` bridge between zones."""
    d_val = int(distance)
    return bridge(
        bridge_id,
        "lattice_surgery_bus",
        source=source,
        target=target,
        bridge_qubits=(2 * d_val * d_val) if bridge_qubits is None else bridge_qubits,
        latency=ticks(6 * (exact_pos_int(b_rounds, "lattice_surgery_bridge.b_rounds") if b_rounds is not None else d_val)) if latency is None else latency,
        connectivity=connectivity,
        count=count,
        distance=d_val,
        b_rounds=b_val if (b_val := b_rounds) is not None else d_val,
        noise_rates=noise_rates,
    )
