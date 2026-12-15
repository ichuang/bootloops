"""ftqc_lppm_peak: zero-float peak-qubit * duration (V_box) optimizer for L-PPM FTQC schedules.

100% Python standard library, MIT-licensed, zero IEEE-754 float literals, zero ast.Div (`/`).
All exact accounting uses int, Fraction, and 80-digit Decimal arithmetic.
"""
from __future__ import annotations

import sys
from pathlib import Path

_TOOLS_ROOT = str(Path(__file__).resolve().parent.parent)
if _TOOLS_ROOT not in sys.path:
    sys.path.insert(0, _TOOLS_ROOT)

from .box_audit import (
    audit_box_decomposition,
    audit_factory_peak_metrics,
    diagnose_submission_spikes,
    find_comp_root,
    verify_submission_with_comp,
)
from .buffer_peak_opt import (
    joint_optimize_buffer_and_jit,
    joint_optimize_vtotal,
    retime_dag_buffers,
    rewire_dag_chronological,
)
from .compute_peak_opt import (
    jit_delay_allocs,
    refactor_xppm_accumulators,
    shave_peak_magic_bursts,
    stagger_independent_waves,
    stream_pack_compute,
)
from .dag_consolidate import consolidate_identical_factories
from .factory_peak_opt import (
    optimize_factory_commuting_pool,
    optimize_factory_commuting_ppm,
    optimize_factory_for_dag,
    optimize_factory_peak,
    optimize_factory_vrun,
    pinned_factory_ids,
    stream_pack_factory,
    trim_leading_empty_cycles,
)

__all__ = [
    "audit_box_decomposition",
    "audit_factory_peak_metrics",
    "consolidate_identical_factories",
    "diagnose_submission_spikes",
    "find_comp_root",
    "jit_delay_allocs",
    "joint_optimize_buffer_and_jit",
    "joint_optimize_vtotal",
    "optimize_factory_for_dag",
    "optimize_factory_commuting_pool",
    "optimize_factory_commuting_ppm",
    "optimize_factory_peak",
    "optimize_factory_vrun",
    "pinned_factory_ids",
    "refactor_xppm_accumulators",
    "retime_dag_buffers",
    "rewire_dag_chronological",
    "shave_peak_magic_bursts",
    "stagger_independent_waves",
    "stream_pack_compute",
    "stream_pack_factory",
    "trim_leading_empty_cycles",
    "verify_submission_with_comp",
]
