"""Certified level-uniform borrowed-identity, malleable, catalytic, and surface-compiled factories."""

from .borrowed_id import (
    SGJ_CATALOG_NAMES,
    BorrowedIdRefusalError,
    BorrowedIdentityFactory,
    DistanceCert,
    build_malleable_parent_cuts,
    build_symmetric_factory,
    build_twogroup_factory,
    compute_active_qubits,
    get_sgj_catalog_factory,
    rotation_input_cost,
)
from .catalytic import (
    certify_catalytic_8_4_2_compressed,
    certify_catalytic_10_2_2,
    certify_catalytic_11_1_2,
)
from .certify import SCHEMA, build_receipt, reject_floats, verify_receipt
from .cyclotomic import (
    ZOmegaPow2,
    frac_div,
    parse_exact_fraction,
    round_down_str,
    round_up_str,
    zomega_inner_product,
)
from .phase_poly import LevelLPhasePoly
from .sat_d3 import MultiOutputSATInstance, encode_multi_output_d3_cnf, solve_multi_output_d3_with_lrat
from ftqc_magic.sgj_schemes import SGJ_ALL_SURFACE_SCHEMES
from .surface_compile import (
    certify_malleable_parent_surface,
    certify_surface_sgj_factory,
    certify_surface_sgj_two_stage_factory,
)

__all__ = [
    "BorrowedIdRefusalError",
    "BorrowedIdentityFactory",
    "DistanceCert",
    "LevelLPhasePoly",
    "MultiOutputSATInstance",
    "SCHEMA",
    "SGJ_ALL_SURFACE_SCHEMES",
    "SGJ_CATALOG_NAMES",
    "ZOmegaPow2",
    "build_malleable_parent_cuts",
    "build_receipt",
    "build_symmetric_factory",
    "build_twogroup_factory",
    "certify_catalytic_8_4_2_compressed",
    "certify_catalytic_10_2_2",
    "certify_catalytic_11_1_2",
    "certify_malleable_parent_surface",
    "certify_surface_sgj_factory",
    "certify_surface_sgj_two_stage_factory",
    "compute_active_qubits",
    "encode_multi_output_d3_cnf",
    "frac_div",
    "get_sgj_catalog_factory",
    "parse_exact_fraction",
    "reject_floats",
    "round_down_str",
    "round_up_str",
    "rotation_input_cost",
    "solve_multi_output_d3_with_lrat",
    "verify_receipt",
    "zomega_inner_product",
]
