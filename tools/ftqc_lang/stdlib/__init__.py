"""FTQL Layer 1 stdlib helpers and sandbox-pinned `.ftq` module directory."""

from __future__ import annotations

from pathlib import Path

from .bridges import knill_barrier_bridge, lattice_surgery_bridge, teleport_bridge
from .factories import aft_ccz_factory, sgj_ccz_factory, surface_ccz_factory, surface_t_factory
from .schedules import endpoint_closed_netlist, pooled_schedule, single_wave_schedule
from .zones import aft_alu_zone, bb_memory_zone, pp104_memory_zone, surface_zone

STDLIB_FTQ_DIR = Path(__file__).resolve().parent.joinpath("ftq")

STDLIB_API = {
    "sgj_ccz_factory": sgj_ccz_factory,
    "aft_ccz_factory": aft_ccz_factory,
    "surface_t_factory": surface_t_factory,
    "surface_ccz_factory": surface_ccz_factory,
    "surface_zone": surface_zone,
    "pp104_memory_zone": pp104_memory_zone,
    "aft_alu_zone": aft_alu_zone,
    "bb_memory_zone": bb_memory_zone,
    "knill_barrier_bridge": knill_barrier_bridge,
    "teleport_bridge": teleport_bridge,
    "lattice_surgery_bridge": lattice_surgery_bridge,
    "single_wave_schedule": single_wave_schedule,
    "pooled_schedule": pooled_schedule,
    "endpoint_closed_netlist": endpoint_closed_netlist,
}

__all__ = ["STDLIB_API", "STDLIB_FTQ_DIR", *STDLIB_API.keys()]
