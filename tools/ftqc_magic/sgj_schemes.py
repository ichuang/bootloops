"""Names and parameters of the borrowed-identity surface factory schemes."""

from __future__ import annotations



# scheme -> (factory_key, target_kind, outputs_per_delivery, output_patches_per_delivery)
_SGJ_SINGLE_SCHEMES: dict[str, tuple[str, str, int, int]] = {
    "surface-sgj10-2t": ("catalytic_10_2_2", "2t", 2, 2),
    "surface-sgj11-t": ("catalytic_11_1_2", "t", 1, 1),
    "surface-sgj12-cs": ("sgj_12_2_2_cs", "cs", 1, 2),
    "surface-sgj12-cs2-ccz": ("sgj_12_3_2_cs2_ccz", "ccz", 1, 3),
    "surface-sgj20-4t": ("sgj_20_4_2_t4", "4t", 4, 4),
    "surface-sgj26-6t": ("sgj_26_6_2_t6", "6t", 6, 6),
    "surface-sgj84-ccz": ("sgj_8_4_2_ccz_padded", "ccz", 1, 3),
    "surface-sgj14-2ccz": ("sgj_14_6_2_2ccz", "2ccz", 2, 6),
    "surface-sgj18-2cs": ("sgj_18_4_2_2cs", "2cs", 2, 4),
    "surface-sgj18-cs-ccz": ("sgj_18_5_2_cs_ccz", "cs_ccz", 2, 5),
}


# scheme -> (s1_scheme, s2_catalog_key, k1_outputs_per_s1, s2_outputs_per_block, s2_target_kind)
_SGJ_TWO_STAGE_SCHEMES: dict[str, tuple[str, str, int, int, str]] = {
    "surface-sgj11-to-cube8-ccz": ("surface-sgj11-t", "cube_8_3_2_ccz", 1, 1, "ccz"),
    "surface-sgj10-to-cube8-ccz": ("surface-sgj10-2t", "cube_8_3_2_ccz", 2, 1, "ccz"),
    "surface-sgj20-to-cube8-ccz": ("surface-sgj20-4t", "cube_8_3_2_ccz", 4, 1, "ccz"),
    "surface-sgj11-to-sgj14-2ccz": ("surface-sgj11-t", "sgj_14_6_2_2ccz", 1, 2, "2ccz"),
    "surface-sgj10-to-sgj14-2ccz": ("surface-sgj10-2t", "sgj_14_6_2_2ccz", 2, 2, "2ccz"),
    "surface-rm15-to-sgj14-2ccz": ("surface-recycled-rm15-t", "sgj_14_6_2_2ccz", 1, 2, "2ccz"),
    "surface-bh14-to-sgj14-2ccz": ("surface-bh14-t", "sgj_14_6_2_2ccz", 2, 2, "2ccz"),
    "surface-sgj11-to-bgm36-ccz": ("surface-sgj11-t", "bgm_36_3_3_cs2_ccz", 1, 1, "ccz"),
    "surface-sgj10-to-bgm36-ccz": ("surface-sgj10-2t", "bgm_36_3_3_cs2_ccz", 2, 1, "ccz"),
}


SGJ_ALL_SURFACE_SCHEMES = frozenset(_SGJ_SINGLE_SCHEMES.keys()) | frozenset(_SGJ_TWO_STAGE_SCHEMES.keys())
