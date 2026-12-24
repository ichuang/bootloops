"""ftqc_codes: certified code facts, interchange, constructions, bases, and high-rate families."""

from ftqc import _forward as _forward  # old names of modules that moved

_forward.install()
from .codes import CSSCode, load, SpecError  # noqa: F401
from .certify import build, verify, summary, Refusal, VERSION, add_witness  # noqa: F401
from .constructions import (  # noqa: F401
    hgp,
    lifted_product,
    group_lifted_product,
    radial90,
    estimate_expansion,
    build_construction_receipt,
    verify_construction_receipt,
)
from .interchange import load_import_manifest, apply_coordinate_map  # noqa: F401
from .basis import (  # noqa: F401
    derive_paired_basis,
    build_basis_receipt,
    verify_basis_receipt,
    dress_basis,
    verify_basis_transform,
    embed_logical_pauli,
    embed_named_pauli,
    verify_logical_target,
    export_surgery_basis,
)
from .symmetry import (  # noqa: F401
    spectral_abelian_basis,
    cyclic_cell_shift_perm,
    verify_code_automorphism,
    induced_logical_action,
    verify_seed_orbit_coverage,
    verify_chain_map,
    build_cyclic_extension_chain_map,
)
from .families_highrate import (  # noqa: F401
    two_block_ga,
    reconcile_bb_as_2bga,
    balanced_product,
    quantum_tanner_lrcc,
    lifted_quantum_tanner,
    quantum_expanders_d8_36_8_3,
    quantum_expanders_s3_288_8,
    cpm_pair_partition,
    pp184_50,
    pp256_68,
    load_cpm_text,
    load_cpm_file,
    pp104_30,
    pps110a_8,
    pp160_68,
    pp180_42,
    pp232_62,
    pp248_66,
    pp276_98,
    pp576_148,
    verify_apm_crt_linearization,
    apm_kasai_code,
    apm1152_580,
    apm2304_1156_i1,
    apm2304_1156_i2,
    apm4608_2308_i1,
    apm4608_2308_i2,
)
from .packet_basis import (  # noqa: F401
    factor_cyclic_ring,
    cpm_packet_profile,
    cpm_packet_canonical_basis,
    cpm_systematic_standard_form,
)
from .orbit_minweight import orbit_min_weight  # noqa: F401
