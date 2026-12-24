"""`ftqc_decoders`: Certified zero-float QEC syndrome decoders, effective-distance /
trapping-set verifiers, Stim `.dem` & `sinter` interchange, Quantum Tanner local
single-shot decoding, and audited external decoder backends.
"""

from __future__ import annotations

from ftqc import _forward as _forward  # old names of modules that moved

_forward.install()

from .adapters.external_decoders import (
    build_check_matrix_for_external,
    decode_external,
    probe_external_backends,
)
from .adapters.sinter_bridge import BootLoopsSinterDecoder, CompiledBootLoopsDecoder
from .bp_osd import DecodeResult, decode_bp_osd
from .bridges import GadgetDecoderRuleTable, decode_open_record_probe, estimate_reaction_decoder_latency
from .certify import SCHEMA, build_receipt, evaluate_study, load_problem_from_spec, verify_receipt
from .decimal_bounds import RefusalError, fraction_to_outward_strs, parse_exact_probability
from .dem import (
    DecodingProblem,
    bb72_problem,
    bb144_gross_problem,
    bit_positions,
    repetition_problem,
    toric_x_problem,
)
from .effective_distance import (
    certify_operational_radius,
    run_decoder,
    search_trapping_sets,
    verify_failure_witness,
)
from .enclosures import (
    enclose_exact_shells,
    enclose_peierls_cluster,
    enclose_stratified_shells,
)
from .cluster_cert import (
    aggregate_cluster_orbit_shards,
    aggregate_cluster_shards,
    build_bb_parallel_memory_circuit,
    build_css_colored_memory_circuit,
    build_qldpc_memory_circuit,
    certify_cluster_peierls,
    compute_kp_threshold_and_tail,
    eval_cluster_orbit_shard,
    eval_cluster_shard,
    evaluate_cluster_polynomial,
    problem_from_circuit_for_cluster,
    require_local_decoder,
    solve_kp_tree_witness,
    verify_kp_tree_witness,
    verify_problem_orbits,
)
from .hypergraph_peierls import certify_hypergraph_mwd_peierls, verify_hypergraph_mwd_witness
from .linked_cluster import decode_localized, enclose_linked_cluster
from .local_cluster_decoders import (
    decode_cluster_grow,
    decode_equivariant_localized,
    decode_local_bp_lsd,
    decode_local_mwd,
    generate_check_automorphism_group,
)
from .matching_peierls import (
    MatchingGraph,
    certify_matching_peierls,
    extract_matching_graph_from_circuit,
    extract_matching_graph_from_problem,
    verify_collatz_wielandt_witness,
)
from .mwpm import MWPMResult, decode_mwpm
from .orbit_pilot import (
    complete_graph_orbit_coord_masses,
    serfling_upper_margin,
    stratified_srswor_summary,
    validate_pilot_manifest_and_shards,
)
from .web_series import exact_eigenvalue, per_round_series
from .hgp_benchmarks import (
    HGP_TABLE2_SPECS,
    build_cyclic_hgp_code,
    hgp_code_capacity_problem,
    hgp_phenomenological_problem,
)
from .open_ilp import decode_open_ilp, probe_ilp_backends
from .relay_bp import BLUE_2026_TABLE7_PARAMS, decode_relay_bp
from .two_stage import decode_two_stage, export_problem_txt, find_relay_bp_exact_bin
from .sat_mwd import (
    SyndromeFormula,
    build_weight0_lrat_proof,
    decode_sat_mwd,
    verify_lrat_optimality,
)
from .ssf_metacheck import decode_small_set_flip, decode_with_metachecks
from .tanner_local import (
    coset_reduced_weight,
    decode_tanner_local,
    extract_tanner_neighborhoods,
    simulate_tanner_single_shot_rounds,
)
from .union_find import decode_union_find

VERSION = "0.1.0"

__all__ = [
    "SCHEMA",
    "VERSION",
    "BootLoopsSinterDecoder",
    "CompiledBootLoopsDecoder",
    "DecodeResult",
    "DecodingProblem",
    "GadgetDecoderRuleTable",
    "MWPMResult",
    "MatchingGraph",
    "RefusalError",
    "SyndromeFormula",
    "bb72_problem",
    "bb144_gross_problem",
    "bit_positions",
    "complete_graph_orbit_coord_masses",
    "serfling_upper_margin",
    "stratified_srswor_summary",
    "validate_pilot_manifest_and_shards",
    "build_check_matrix_for_external",
    "build_receipt",
    "build_weight0_lrat_proof",
    "aggregate_cluster_orbit_shards",
    "aggregate_cluster_shards",
    "build_bb_parallel_memory_circuit",
    "build_css_colored_memory_circuit",
    "build_qldpc_memory_circuit",
    "certify_cluster_peierls",
    "certify_hypergraph_mwd_peierls",
    "certify_matching_peierls",
    "compute_kp_threshold_and_tail",
    "decode_cluster_grow",
    "decode_equivariant_localized",
    "decode_local_bp_lsd",
    "decode_local_mwd",
    "eval_cluster_orbit_shard",
    "eval_cluster_shard",
    "evaluate_cluster_polynomial",
    "generate_check_automorphism_group",
    "problem_from_circuit_for_cluster",
    "require_local_decoder",
    "solve_kp_tree_witness",
    "verify_hypergraph_mwd_witness",
    "verify_kp_tree_witness",
    "verify_problem_orbits",
    "certify_operational_radius",
    "coset_reduced_weight",
    "decode_bp_osd",
    "decode_external",
    "decode_mwpm",
    "decode_open_record_probe",
    "BLUE_2026_TABLE7_PARAMS",
    "HGP_TABLE2_SPECS",
    "build_cyclic_hgp_code",
    "decode_open_ilp",
    "decode_relay_bp",
    "decode_two_stage",
    "export_problem_txt",
    "find_relay_bp_exact_bin",
    "hgp_code_capacity_problem",
    "hgp_phenomenological_problem",
    "probe_ilp_backends",
    "decode_sat_mwd",
    "decode_small_set_flip",
    "decode_tanner_local",
    "decode_union_find",
    "decode_with_metachecks",
    "decode_localized",
    "enclose_exact_shells",
    "enclose_linked_cluster",
    "exact_eigenvalue",
    "per_round_series",
    "enclose_peierls_cluster",
    "enclose_stratified_shells",
    "estimate_reaction_decoder_latency",
    "evaluate_study",
    "extract_matching_graph_from_circuit",
    "extract_matching_graph_from_problem",
    "extract_tanner_neighborhoods",
    "fraction_to_outward_strs",
    "load_problem_from_spec",
    "parse_exact_probability",
    "probe_external_backends",
    "repetition_problem",
    "run_decoder",
    "search_trapping_sets",
    "simulate_tanner_single_shot_rounds",
    "toric_x_problem",
    "verify_failure_witness",
    "verify_collatz_wielandt_witness",
    "verify_lrat_optimality",
    "verify_receipt",
    "with_procedural_decoders",
]


def __getattr__(name: str):
    from ftqc.hooks import service

    return service("moved_name")(__name__, name)
