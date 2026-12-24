"""ftqc_lppm.factories: exact L-PPM factory compiler, open-box search, and verifier bridges.

100% Python standard library, MIT-licensed, zero IEEE-754 float/complex literals or calls,
zero ast.Div (`/`) operators. Certified arithmetic uses integers, `Fraction`, and 80-digit
`Decimal` (with pure-integer decimal string formatting).
"""
from __future__ import annotations

from .catalytic_lppm import (
    audit_c2t_catalytic_lppm,
    audit_catalytic_10_2_2_lppm,
    evaluate_individual_t_marginals,
)
from .champion_wiring import (
    HOLDOUT_BENCHMARKS,
    TRAINING_BENCHMARKS,
    evaluate_on_competition_verifier,
    inspect_champion_dag,
    score_champion_replacement,
    swap_factory_in_champion_dag,
)
from .compiler import (
    compile_css_factory,
    compile_symbol_ccz_factory,
    compress_lppm_schedule,
    statevector_verify_lppm,
)
from .exact_math import (
    QOmega8,
    ast_zero_float_div_audit,
    dump_json_strict,
    exact_eval_from_enumerator,
    exact_poly_mul,
    frac_div,
    frac_to_dec_str,
    parse_exact_fraction,
    reject_float_json_load,
)
from .qldpc_audit import (
    audit_clifford_check_factory,
    audit_hybrid_w1_ec,
    build_abelian_tricycle,
    compare_tricycle_vs_klein,
    wrap_ftqc_magic_tricycle,
)
from .symbol_search import (
    build_f4_cs_factory_receipts,
    build_pg28_denniston_candidates,
    evaluate_ccz_code_exact,
    search_klein_compression_and_feeders,
    search_open_box_r12_even,
    search_f8_d4_multi_tof,
    search_open_box_r9,
    search_track1_d4_t,
)

__all__ = [
    "HOLDOUT_BENCHMARKS",
    "TRAINING_BENCHMARKS",
    "QOmega8",
    "ast_zero_float_div_audit",
    "audit_c2t_catalytic_lppm",
    "audit_catalytic_10_2_2_lppm",
    "audit_clifford_check_factory",
    "audit_hybrid_w1_ec",
    "build_abelian_tricycle",
    "build_f4_cs_factory_receipts",
    "build_pg28_denniston_candidates",
    "compare_tricycle_vs_klein",
    "compile_css_factory",
    "compile_symbol_ccz_factory",
    "compress_lppm_schedule",
    "dump_json_strict",
    "evaluate_ccz_code_exact",
    "evaluate_individual_t_marginals",
    "evaluate_on_competition_verifier",
    "exact_eval_from_enumerator",
    "exact_poly_mul",
    "frac_div",
    "frac_to_dec_str",
    "inspect_champion_dag",
    "parse_exact_fraction",
    "reject_float_json_load",
    "score_champion_replacement",
    "search_klein_compression_and_feeders",
    "search_open_box_r12_even",
    "search_f8_d4_multi_tof",
    "search_open_box_r9",
    "search_track1_d4_t",
    "statevector_verify_lppm",
    "swap_factory_in_champion_dag",
    "wrap_ftqc_magic_tricycle",
]
