"""Reusable FTQL schedule & endpoint-closed netlist constructors (`A4`, Layer 1 stdlib)."""

from __future__ import annotations

from typing import Any

from ..types import schedule_pooled, schedule_waves, windows_from_netlist_spec
from ..units import ticks


def single_wave_schedule(
    *,
    name: str = "main_wave",
    resource: str = "ccz",
    deliveries: int = 1,
    retry_mode: str = "parallel",
    retry_cap: int | str | None = "auto",
    data_qubits: Any = "auto",
    bridge_qubits: Any = "auto",
    pipeline_buffer_qubits: Any = 0,
    active_ticks: Any = "auto",
    factory_lead_ticks: Any = "auto",
    clock_unit: str = "physical_ticks",
    reaction_latency: Any = None,
    warmup_ticks: Any = None,
    tail_ticks: Any = None,
    consumes: dict[str, int] | None = None,
    factories: list[dict[str, Any]] | None = None,
    grid: dict[str, Any] | None = None,
    grid_floorplan: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a single-wave schedule inheriting factory & zone parameters via A2."""
    cons_eff = consumes if consumes is not None else {resource: int(deliveries)}
    facs_eff = factories if factories is not None else [
        {
            "resource": resource,
            "deliveries": int(deliveries),
            "retry_mode": retry_mode,
            "retry_cap": retry_cap,
        }
    ]
    return schedule_waves(
        data_qubits=data_qubits,
        bridge_qubits=bridge_qubits,
        pipeline_buffer_qubits=pipeline_buffer_qubits,
        clock_unit=clock_unit,
        reaction_latency=reaction_latency,
        warmup_ticks=warmup_ticks,
        tail_ticks=tail_ticks,
        grid=grid,
        grid_floorplan=grid_floorplan,
        waves=[
            {
                "name": name,
                "active_ticks": active_ticks,
                "factory_lead_ticks": factory_lead_ticks,
                "consumes": cons_eff,
                "batch_mode": "batch",
                "factories": facs_eff,
            }
        ],
    )


def pooled_schedule(
    *,
    resource: str = "ccz",
    pool_size: int = 1,
    deliveries: int = 1,
    corridor_distance: int = 11,
    corr_width: int = 1,
    corr_length: int = 1,
    data_qubits: Any = "auto",
    bridge_qubits: Any = "auto",
    pipeline_buffer_qubits: Any = 0,
    active_ticks: Any = "auto",
    warmup_ticks: Any = None,
    clock_unit: str = "physical_ticks",
    retry_cap: int | str | None = "auto",
    consumes: dict[str, int] | None = None,
    grid: dict[str, Any] | None = None,
    grid_floorplan: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a corridor-multiplexed pooled schedule with A2 factory inheritance."""
    return schedule_pooled(
        data_qubits=data_qubits,
        bridge_qubits=bridge_qubits,
        pipeline_buffer_qubits=pipeline_buffer_qubits,
        active_ticks=active_ticks,
        warmup_ticks=warmup_ticks,
        clock_unit=clock_unit,
        consumes=consumes if consumes is not None else {resource: int(deliveries)},
        factory_pool={
            "resource": resource,
            "pool_size": int(pool_size),
            "deliveries": int(deliveries),
            "corridor_distance": int(corridor_distance),
            "corr_width": int(corr_width),
            "corr_length": int(corr_length),
            "retry_cap": retry_cap,
        },
        grid=grid,
        grid_floorplan=grid_floorplan,
    )


def endpoint_closed_netlist(
    *,
    magic_templates: dict[str, Any] | None = None,
    max_support: int = 2,
    window_ticks_map: dict[str, int] | None = None,
    barrier_rounds: int = 11,
    barrier_ancilla_qubits: Any = "auto",
    barrier_distance: int | str | None = "auto",
    reaction_latency_ticks: Any = None,
    reserved_barrier_qubits: Any = "auto",
    default_cert_kind: str | None = None,
) -> dict[str, Any]:
    """Declare S3-sound endpoint-closed lockstep barrier netlist synthesis."""
    return windows_from_netlist_spec(
        magic_templates={"default": "ccx_via_ccz"} if magic_templates is None else magic_templates,
        max_support=max_support,
        window_ticks_map=window_ticks_map,
        barrier_rounds=barrier_rounds,
        barrier_ancilla_qubits=barrier_ancilla_qubits,
        barrier_distance=barrier_distance,
        barrier_ancilla_per_block=True,
        reaction_latency_ticks=ticks(0) if reaction_latency_ticks is None else reaction_latency_ticks,
        reserved_barrier_qubits=reserved_barrier_qubits,
        default_cert_kind=default_cert_kind,
        endpoint_closed=True,
    )
