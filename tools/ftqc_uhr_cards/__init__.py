"""Certified Ultra-High-Rate (UHR) competition price-card builder and verifier.

Zero-float pure Python standard-library companion package (`ftqc_uhr_cards`) closing
the seven BootLoops gaps needed to construct, cross-verify, witness-audit, and
price UHR quantum error-correcting code cards (`MEM`, `IO`, `PPM_IN`, `PPM_X`,
`PPM_X_HYBRID`, `AUT`, `INJ`) under uniform circuit-level Pauli contracts.
"""

from __future__ import annotations

from .circuit_ir import (
    ContractSpec,
    SignedTableau,
    TickCircuit,
    backward_sweep,
    build_choi_encoder,
    build_choi_readout,
    forward_dem_crosscheck,
    merge_dem,
    symplectic_choi_rank,
    verify_choi_interface,
)
from .schedules import (
    INTERLEAVED_UHR_SCHEDULES,
    audit_circuit_hooks,
    schedule_css_round,
    surface_round_layers,
)
from .surgery_compiler import (
    compile_three_stage_surgery,
    compile_uhr_memory_context,
    compile_uhr_io_context,
)
from .hybrid_bridge import (
    build_tanner_chord_ladder_bridge,
    compile_hybrid_surface_uhr_ppm,
    make_rotated_surface_css,
)
from .aut_and_inj import (
    compile_aut_shift_context,
    compile_aut_tcx_context,
    compile_hybrid_inj_context,
    compile_native_inj_context,
)
from .witness_audit import (
    find_fault_witness,
    verify_fault_witness,
)
from .referee_bridge import (
    clopper_pearson_lower,
    clopper_pearson_upper,
    export_sparse_dem,
    rule_7_6_anchor_extrapolate,
    run_untrusted_decoder,
    sample_and_score_dem,
    verify_decoder_statelessness,
)
from .uhr_cards import (
    UHR_ROSTER,
    build_full_uhr_card,
    build_primitive_circuits,
    export_card_bundle,
    load_uhr_code,
)

__all__ = [
    "ContractSpec",
    "SignedTableau",
    "TickCircuit",
    "UHR_ROSTER",
    "INTERLEAVED_UHR_SCHEDULES",
    "audit_circuit_hooks",
    "backward_sweep",
    "build_choi_encoder",
    "build_choi_readout",
    "build_full_uhr_card",
    "build_primitive_circuits",
    "build_tanner_chord_ladder_bridge",
    "clopper_pearson_lower",
    "clopper_pearson_upper",
    "compile_aut_shift_context",
    "compile_aut_tcx_context",
    "compile_hybrid_inj_context",
    "compile_hybrid_surface_uhr_ppm",
    "compile_native_inj_context",
    "compile_three_stage_surgery",
    "compile_uhr_io_context",
    "compile_uhr_memory_context",
    "export_card_bundle",
    "export_sparse_dem",
    "find_fault_witness",
    "forward_dem_crosscheck",
    "load_uhr_code",
    "make_rotated_surface_css",
    "merge_dem",
    "rule_7_6_anchor_extrapolate",
    "run_untrusted_decoder",
    "sample_and_score_dem",
    "schedule_css_round",
    "surface_round_layers",
    "symplectic_choi_rank",
    "verify_choi_interface",
    "verify_decoder_statelessness",
    "verify_fault_witness",
]
