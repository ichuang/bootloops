"""BootLoops toolkit package for FTQC priced primitive cards and L-PPM lifting."""
from __future__ import annotations

from .decoder_launcher import write_cpp_decoder_bundle
from .gross_card_builder import build_gross_circuit, export_gross_card
from .lppm_lifter import count_factory_primitives, lift_schedule
from .miniature_builders import BUILDERS, MINIATURE_IDS, build_miniature_compute_and_dag
from .factory_hosting import (
    canonical_protocol_digest,
    classify_verdict,
    compile_and_price_hosted_factory,
    extract_factory_hypergraph,
    pack_exact_milp,
    pack_heuristic,
    solve_breakeven_ppm_error,
    validate_packing,
)
from .timeline_relifter import (
    FastTimelineModel,
    generate_cap_candidates,
    materialize_relifted,
    optimize_factory_caps,
)
from .surface_card_builder import (
    build_surface_inj,
    build_surface_mem_or_io,
    build_surface_ppm_in,
    build_surface_ppm_in_dual,
    build_surface_ppm_x,
    export_surface_card,
    make_patch,
    patch_cnot_layers,
    rot_xy,
)

__all__ = [
    "BUILDERS",
    "FastTimelineModel",
    "MINIATURE_IDS",
    "build_gross_circuit",
    "build_miniature_compute_and_dag",
    "build_surface_inj",
    "build_surface_mem_or_io",
    "build_surface_ppm_in",
    "build_surface_ppm_in_dual",
    "build_surface_ppm_x",
    "canonical_protocol_digest",
    "classify_verdict",
    "compile_and_price_hosted_factory",
    "extract_factory_hypergraph",
    "count_factory_primitives",
    "export_gross_card",
    "export_surface_card",
    "generate_cap_candidates",
    "lift_schedule",
    "make_patch",
    "materialize_relifted",
    "optimize_factory_caps",
    "pack_exact_milp",
    "pack_heuristic",
    "solve_breakeven_ppm_error",
    "validate_packing",
    "patch_cnot_layers",
    "rot_xy",
    "write_cpp_decoder_bundle",
]
