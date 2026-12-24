"""Algorithmic Fault-Tolerance (AFT) with Correlated Decoding for BootLoops.

Zero IEEE-754 float literals, zero float()/complex() conversions, zero ast.Div operators.
All bounds and certificates use exact integers and `fractions.Fraction` arithmetic.
"""

from __future__ import annotations

SCHEMA_CIRCUIT = "ftqc_aft-circuit-1"
SCHEMA_FACTORY = "ftqc_aft-factory-1"
SCHEMA_COMPOSE = "ftqc_aft-compose-1"

from .circuits import (
    build_aft_qldpc_gadget_circuit,
    build_aft_surface_circuit,
    build_placement_b_knill_circuit,
    surface_plaquette_setup,
)
from .lop_projector import (
    analyze_active_epoch_pullback,
    certify_lop_circuit,
    extract_lop_matching_graph,
)
from .correlated_cert import certify_rule_pb_cluster, certify_windowed_global_cw
from ftqc_decoders.stored_witness import verify_stored_aft_witness
from .aft_factories import (
    bayes_batch_contract,
    certify_aft_factory,
)
from .aft_compose import (
    certify_aft_compose,
    eval_aft_ft_bound,
    eval_aft_placed_ft_bound,
)
from .placed_schema import ENGINE_PLACED, SCHEMA_PLACED
from .placed_compiler import compile_placed_aft_spec
from .placed_verify import verify_placed_spec
from .baseline_all2all import compile_all2all_dround_baseline

__all__ = [
    "SCHEMA_CIRCUIT",
    "SCHEMA_FACTORY",
    "SCHEMA_COMPOSE",
    "surface_plaquette_setup",
    "build_aft_surface_circuit",
    "build_placement_b_knill_circuit",
    "build_aft_qldpc_gadget_circuit",
    "analyze_active_epoch_pullback",
    "extract_lop_matching_graph",
    "certify_lop_circuit",
    "certify_windowed_global_cw",
    "certify_rule_pb_cluster",
    "verify_stored_aft_witness",
    "bayes_batch_contract",
    "certify_aft_factory",
    "eval_aft_ft_bound",
    "certify_aft_compose",
]
