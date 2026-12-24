"""Ultra-high-rate (UHR) certified non-Clifford gadgets and qLDPC factory toolkit (`ftqc_uhr_gadgets`).

Implements three exact zero-float, zero-`ast.Div` certified non-Clifford gadget tracks
for ultra-high-rate qLDPC blocks (`PP104`, `na2bga_60`, CPM-PP, 2BGA, APM, and small girth-8 /
transversal-CCZ CSS codes):
  G1: Generalized 2-block diagonal automorphism lifting (`two_block_automorphisms`),
      interleaved Z_P-equivariant CPM-PP schedules (`interleaved_schedules`), and
      Maskara convolved Stage-0 seeds (`convolved_seed`).
  G2: Generalized GF(2^6)-parallel outer Quantum Reed-Solomon + sound Bayes [8,1,2]_8
      two-tier RS-CCZ magic factory certification (`two_tier_uhr_factory`).
  G3: Exact bipartite Moore/Higman girth-8 bounds and depth-1 asymmetric transversal-CCZ
      CSS factories (`girth_and_ccz_codes`).
"""

from __future__ import annotations

from ftqc import _forward as _forward  # old names of modules that moved

_forward.install()

from .girth_and_ccz_codes import (
    bipartite_moore_girth8_lower_bound,
    certify_uhr_native_ccz_factory,
    measure_bipartite_girth,
    search_asymmetric_depth1_ccz_css,
    verify_moore_girth8_bound,
)
from ftqc_codes.uhr_css import load_gprw_64_6_4_css, load_uhr_css_code, verify_active_ccz_partition
from ftqc_decoders.interleaved_schedules import (
    INTERLEAVED_PP_SCHEDULES,
    build_interleaved_pp_round_layers,
    search_interleaved_pp_schedules,
)
from .two_block_automorphisms import two_block_automorphism_perms
from .two_tier_uhr_factory import (
    build_parallel_grs_uhr_code,
    certify_uhr_two_tier_rs_ccz_factory,
    uhr_rs_stoch_step_exact,
)

__all__ = [
    "INTERLEAVED_PP_SCHEDULES",
    "bipartite_moore_girth8_lower_bound",
    "build_interleaved_pp_round_layers",
    "build_parallel_grs_uhr_code",
    "certify_uhr_native_ccz_factory",
    "certify_uhr_two_tier_rs_ccz_factory",
    "load_gprw_64_6_4_css",
    "load_uhr_css_code",
    "measure_bipartite_girth",
    "search_asymmetric_depth1_ccz_css",
    "search_interleaved_pp_schedules",
    "two_block_automorphism_perms",
    "uhr_rs_stoch_step_exact",
    "verify_active_ccz_partition",
    "verify_moore_girth8_bound",
    "verify_uhr_convolved_injection",
]


def __getattr__(name: str):
    from ftqc.hooks import service

    return service("moved_name")(__name__, name)
