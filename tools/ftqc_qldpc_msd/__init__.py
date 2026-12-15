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
from .cyclic_sym_search import (
    affine_rm2_subspace_punctured,
    build_multiblock_t_code,
    cyclic_ideal_basis,
    cyclic_shift_perm,
    cyclotomic_cosets,
    evaluate_two_stage_track1_cost,
    punctured_rm_rows_cyclic,
    search_affine_punctured_rm,
    search_symmetric_cyclic_codes,
    search_track1_affine_rm_d4,
)
from .ebch_triorth_builder import (
    GF2Field,
    build_ebch256_ffm4,
    build_ebch_symmetry_cert,
    verify_ebch_triorthogonal,
)
from .pure_z_projection_compiler import (
    compile_pure_z_projection_lppm,
)
from .rm2_exterior_packer import (
    RMExteriorEngine,
    TARGETS,
    TargetSpec,
    make_ideal_state_json,
    multi_copy_spec,
    pack_target_m8_nonuniform,
    pack_target_m9,
)
from .sparse_lppm_compiler import (
    compile_sparse_css_lppm,
    evaluate_css_error_80d,
    make_target_meta,
    solve_cz_free_powers,
    solve_stabilizer_cz_free_powers,
)
from .sparse_triorth import (
    generate_algebraic_triorthogonal_candidates,
    harvester_from_master_catalog,
    search_quasi_cyclic_triorthogonal,
    search_doubled_triorthogonal,
)
from .sym_cert_builder import (
    build_cyclic_symmetry_cert,
    build_rm2_symmetry_cert,
    evaluate_symmetric_error_80d,
    find_regular_summand,
    rm2_counts_exact,
    verify_generators,
    verify_slot_transitivity,
)
from .tricycle_search import (
    audit_menon_tricycle_lppm,
    search_3d_abelian_cup_product_codes,
)

__all__ = [
    "CCZProjectionSpec",
    "GF2Field",
    "RMExteriorEngine",
    "affine_rm2_subspace_punctured",
    "TARGETS",
    "TargetSpec",
    "audit_code_schur_capacity",
    "audit_menon_tricycle_lppm",
    "audit_non_css_clifford_checks",
    "build_ccz_to_tof_stage",
    "build_cyclic_symmetry_cert",
    "build_ebch256_ffm4",
    "build_ebch_symmetry_cert",
    "build_multiblock_t_code",
    "build_rm2_symmetry_cert",
    "compile_ccz_projection_bundle",
    "compile_pure_z_projection_lppm",
    "compile_sparse_css_lppm",
    "cyclic_ideal_basis",
    "cyclic_shift_perm",
    "cyclotomic_cosets",
    "evaluate_css_error_80d",
    "evaluate_symbol_macwilliams_80d",
    "evaluate_symmetric_error_80d",
    "evaluate_two_stage_track1_cost",
    "find_regular_summand",
    "generate_algebraic_triorthogonal_candidates",
    "generate_klein_and_ag_ccz_projections",
    "harvester_from_master_catalog",
    "klein_quartic_f8_points",
    "make_ideal_state_json",
    "make_target_meta",
    "multi_copy_spec",
    "pack_target_m8_nonuniform",
    "pack_target_m9",
    "punctured_rm_rows_cyclic",
    "rm2_counts_exact",
    "search_3d_abelian_cup_product_codes",
    "search_binary_ccz_projections",
    "search_doubled_triorthogonal",
    "search_f8_ccz_projections",
    "search_quasi_cyclic_triorthogonal",
    "search_affine_punctured_rm",
    "search_symmetric_cyclic_codes",
    "search_track1_affine_rm_d4",
    "solve_cz_free_powers",
    "solve_stabilizer_cz_free_powers",
    "verify_ebch_triorthogonal",
    "verify_generators",
    "verify_slot_transitivity",
]
