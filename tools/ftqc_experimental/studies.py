"""Compose study kinds that belong to an experiment; `ftqc_compose` asks for them through `ftqc.hooks`."""

from __future__ import annotations

from importlib import import_module
from typing import Any

KINDS = {
    "polynomial-adder": ("ftqc_experimental.compose.polynomial_adder", "polynomial_adder_result"),
    "crt-adder": ("ftqc_experimental.compose.crt_adder", "crt_adder_result"),
    "packed-writeback": ("ftqc_experimental.compose.packed_writeback", "packed_writeback_result"),
    "packed-fetch": ("ftqc_experimental.compose.packed_fetch", "packed_fetch_result"),
    "rail-window-shift": ("ftqc_experimental.compose.rail_window_shift", "shift_result"),
    "carry-comparison": ("ftqc_experimental.compose.carry_comparison", "comparison_result"),
    "carry-handoff": ("ftqc_experimental.compose.carry_handoff", "handoff_result"),
    "carry-relay": ("ftqc_experimental.compose.carry_relay", "relay_result"),
    "graded-teleport": ("ftqc_experimental.gadgets.graded_teleport", "teleport_result"),
    "carry-workload": ("ftqc_experimental.uncompute.carry_workload", "workload_result"),
}


def run(spec: dict[str, Any]) -> dict[str, Any]:
    module, function = KINDS[spec["kind"]]
    return getattr(import_module(module), function)(spec)
