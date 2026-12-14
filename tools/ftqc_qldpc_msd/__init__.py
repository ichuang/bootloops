"""Zero-float qLDPC & algebraic magic-state factory search and sparse L-PPM compiler."""

from .ag_ccz_proj import (
    CCZProjectionSpec,
    build_ccz_to_tof_stage,
    compile_ccz_projection_bundle,
    evaluate_symbol_macwilliams_80d,
    generate_klein_and_ag_ccz_projections,
    klein_quartic_f8_points,
    search_binary_ccz_projections,
    search_f8_ccz_projections,
)
from .cultivation_audit import (
    audit_code_schur_capacity,
    audit_non_css_clifford_checks,
)
from .sparse_lppm_compiler import (
    compile_sparse_css_lppm,
    evaluate_css_error_80d,
    make_target_meta,
    solve_cz_free_powers,
)
from .sparse_triorth import (
    generate_algebraic_triorthogonal_candidates,
    harvester_from_master_catalog,
    search_quasi_cyclic_triorthogonal,
    search_doubled_triorthogonal,
)
from .tricycle_search import (
    audit_menon_tricycle_lppm,
    search_3d_abelian_cup_product_codes,
)

__all__ = [
    "CCZProjectionSpec",
    "audit_code_schur_capacity",
    "audit_menon_tricycle_lppm",
    "audit_non_css_clifford_checks",
    "build_ccz_to_tof_stage",
    "compile_ccz_projection_bundle",
    "compile_sparse_css_lppm",
    "evaluate_css_error_80d",
    "evaluate_symbol_macwilliams_80d",
    "generate_algebraic_triorthogonal_candidates",
    "generate_klein_and_ag_ccz_projections",
    "harvester_from_master_catalog",
    "klein_quartic_f8_points",
    "make_target_meta",
    "search_3d_abelian_cup_product_codes",
    "search_binary_ccz_projections",
    "search_doubled_triorthogonal",
    "search_f8_ccz_projections",
    "search_quasi_cyclic_triorthogonal",
    "solve_cz_free_powers",
]
