"""ftqc_lp_extractor — Canonical lifted-product extractor, seed gadgets, and .stim compiler (ZZJX arXiv:2607.28605v2)."""

from .ring import poly_from_exps, poly_exps, poly_mul, poly_conj, binarize_matrix, chain_mul
from .canonical_lp import LP_SPECS, CanonicalLPCode, build_canonical_lp
from .column_extractor import ColumnExtractor, build_column_extractor
from .soundness import compute_spectral_mu2, lemma_d7_mstar, certify_small_set_soundness
from .full_extractor import FullExtractor, MergedGadget, build_merged_gadget
from .seed_gadget import (
    SeedGadget,
    build_seed_gadget,
    transform_seed_gadget,
    bridge_seed_gadgets,
    parallel_disjoint_seed_gadgets,
)
from .circuit_compiler import (
    CompiledSurgeryCircuit,
    build_full_logical_basis,
    compile_merged_surgery_stim,
    build_phenom_surgery_circuit,
)

__all__ = [
    "poly_from_exps",
    "poly_exps",
    "poly_mul",
    "poly_conj",
    "binarize_matrix",
    "chain_mul",
    "LP_SPECS",
    "CanonicalLPCode",
    "build_canonical_lp",
    "ColumnExtractor",
    "build_column_extractor",
    "compute_spectral_mu2",
    "lemma_d7_mstar",
    "certify_small_set_soundness",
    "FullExtractor",
    "MergedGadget",
    "build_merged_gadget",
    "SeedGadget",
    "build_seed_gadget",
    "transform_seed_gadget",
    "bridge_seed_gadgets",
    "parallel_disjoint_seed_gadgets",
    "CompiledSurgeryCircuit",
    "build_full_logical_basis",
    "compile_merged_surgery_stim",
    "build_phenom_surgery_circuit",
]
