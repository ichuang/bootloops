"""Symplectic non-CSS stabilizer machinery and analytical percolation FTQC certifiers.

Python 3.10+ standard library only (zero IEEE-754 floats; zero external packages).
Loosely coupled sibling package to `ftqc_codes` and `ftqc_decoders`.
"""

from __future__ import annotations

SCHEMA_STABILIZER = "ftqc_non_css-stabilizer-1"
SCHEMA_DISTANCE = "ftqc_non_css-distance-1"
SCHEMA_TRAPPING = "ftqc_non_css-trapping-1"
SCHEMA_PERCOLATION = "ftqc_non_css-percolation-1"
SCHEMA_PERCOLATION_V2 = "ftqc_non_css-percolation-2"
SCHEMA_ANCILLA_FACTORY = "ftqc_non_css-ancilla-factory-1"

from .symplectic import (
    SymplecticCode,
    pauli_weight,
    symplectic_inner,
    plain_fold,
    reversing_fold,
    twisted_balanced_product,
    cyclic_fold_automorphism,
    verify_local_clifford_automorphism,
)
from .bundle_dem import FaultBundleModel, SyncCircuit, apply_ng_preskill_retry_budget
from .contraction import (
    SCHEMA_STAGE1_D2,
    StageIConfig,
    build_trapping_table,
    certify_stage1_local_mwd_completeness,
    local_mwd_stage1_solve,
    stage1_contract,
    verify_stage1_d2_completeness,
)
from .percolation_kp import (
    interior_valid_uf_mwd,
    solve_orbit_bipartite_kp,
    verify_bipartite_perc_witness,
    round_up_denom,
    round_down_denom,
    format_outward_decimal,
)
from .distance_lrat import (
    VALID_DISTANCE_PROOF_METHODS,
    build_and_verify_distance_binding,
    decompress_proof_b64,
    pack_distance_receipt,
    serialize_receipt_bytes,
    verify_distance_receipt_payload,
)
from .certify import certify_code_percolation, derive_equitable_orbits
from .ancilla_factory import (
    compile_knill_ancilla_factory,
    compile_steane_ancilla_factory,
    normalize_noise_rates,
    verify_ancilla_factory_receipt,
    check_e3c_precondition,
    color_disjoint_checks,
    default_cutset_for_weight,
    verify_cat_cutset_spread,
)
from .roster import get_code, list_codes, get_cyclic_symmetry

__all__ = [
    "SCHEMA_STABILIZER",
    "SCHEMA_DISTANCE",
    "SCHEMA_TRAPPING",
    "SCHEMA_PERCOLATION",
    "SCHEMA_PERCOLATION_V2",
    "SCHEMA_ANCILLA_FACTORY",
    "SymplecticCode",
    "pauli_weight",
    "symplectic_inner",
    "plain_fold",
    "reversing_fold",
    "twisted_balanced_product",
    "cyclic_fold_automorphism",
    "verify_local_clifford_automorphism",
    "FaultBundleModel",
    "SyncCircuit",
    "apply_ng_preskill_retry_budget",
    "StageIConfig",
    "build_trapping_table",
    "stage1_contract",
    "SCHEMA_STAGE1_D2",
    "local_mwd_stage1_solve",
    "certify_stage1_local_mwd_completeness",
    "verify_stage1_d2_completeness",
    "check_e3c_precondition",
    "color_disjoint_checks",
    "default_cutset_for_weight",
    "verify_cat_cutset_spread",
    "interior_valid_uf_mwd",
    "solve_orbit_bipartite_kp",
    "verify_bipartite_perc_witness",
    "round_up_denom",
    "round_down_denom",
    "format_outward_decimal",
    "VALID_DISTANCE_PROOF_METHODS",
    "build_and_verify_distance_binding",
    "decompress_proof_b64",
    "pack_distance_receipt",
    "serialize_receipt_bytes",
    "verify_distance_receipt_payload",
    "certify_code_percolation",
    "derive_equitable_orbits",
    "get_code",
    "list_codes",
    "get_cyclic_symmetry",
    "compile_knill_ancilla_factory",
    "compile_steane_ancilla_factory",
    "normalize_noise_rates",
    "verify_ancilla_factory_receipt",
]
