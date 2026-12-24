"""UHR roster, full canonical basis completion, full price-card assembly, and bundle export.

Zero IEEE-754 float literals, zero `float()`, zero `ast.Div` (`/`).
Unifies `MEM`, `IO`, `PPM_IN`, `PPM_X`, `PPM_X_HYBRID`, `AUT_SHIFT`, `AUT_TCX`,
`INJ_HYBRID`, and `INJ_NATIVE` into verified 3-zone competition card bundles.
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
from typing import Any, Sequence

from ftqc_codes import codes, constructions, families_highrate as fh, gf2, lp_mitten, packet_basis
from ftqc_extractors import mitten_ports
from ftqc_gadgets import conv_surgery
from ftqc_extractors import lifted_surgery
from ftqc_non_css import roster as non_css_roster

from .aut_and_inj import (
    compile_aut_shift_context,
    compile_aut_tcx_context,
    compile_hybrid_inj_context,
    compile_native_inj_context,
)
from .circuit_ir import (
    CircuitSpecError,
    ContractSpec,
    SignedTableau,
    TickCircuit,
    backward_sweep,
    compile_contract_circuit,
    compute_max_mech_span,
    merge_dem,
    parse_exact_fraction,
    verify_noiseless_tableau,
)
from .compact_surgery import (
    build_joint_low_weight_symplectic_basis,
    reduce_coset_weight,
    verify_bridge_static_bounds,
)
from .hybrid_bridge import (
    build_tanner_chord_ladder_bridge,
    compile_hybrid_surface_uhr_ppm,
    make_rotated_surface_css,
)
from .referee_bridge import (
    bonferroni_alpha,
    export_sparse_dem,
    rule_7_6_anchor_extrapolate,
    sample_and_score_dem,
    verify_decoder_statelessness,
)
from .schedules import audit_circuit_hooks, schedule_css_round, surface_layout, surface_round_layers
from .surgery_compiler import (
    _derive_canonical_basis,
    _dot,
    _gf2_nullspace_left,
    compile_three_stage_surgery,
    compile_uhr_io_context,
    compile_uhr_memory_context,
)
from .witness_audit import find_fault_witness


UHR_ROSTER: dict[str, dict[str, Any]] = {
    "HGP450": {"n": 450, "k": 32, "d_claim": 8, "family": "hgp", "tier": "primary_full", "pricing_track": "measured", "is_css": True, "holdout": False, "default_rounds": 4, "d_surface_hybrid": 19},
    "HGP882": {"n": 882, "k": 50, "d_claim": 10, "family": "hgp", "tier": "primary_full", "pricing_track": "measured", "is_css": True, "holdout": False, "default_rounds": 4, "d_surface_hybrid": 19},
    "PP104": {
        "n": 104,
        "k": 30,
        "d_claim": 8,
        "family": "cpm_pp",
        "P": 13,
        "tier": "primary_full",
        "pricing_track": "measured",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 3,
    },
    "PP248": {
        "n": 248,
        "k": 66,
        "d_claim": 12,
        "family": "cpm_pp",
        "P": 31,
        "girth": 8,
        "tier": "primary_full",
        "pricing_track": "measured_and_anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 3,
    },
    "PP576": {
        "n": 576,
        "k": 148,
        "d_claim": 18,
        "family": "cpm_pp",
        "P": 72,
        "tier": "primary_full",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 5,
    },
    "PP184": {
        "n": 184,
        "k": 50,
        "d_claim": 10,
        "family": "cpm_pp",
        "P": 23,
        "tier": "primary_holdout",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": True,
        "default_rounds": 4,
        "d_surface_hybrid": 3,
    },
    "mitten150": {
        "n": 150,
        "k": 30,
        "d_claim": 10,
        "family": "non_abelian_lp",
        "G": 30,
        "mitten_interface": "I_B",
        "tier": "primary_full",
        "pricing_track": "measured_and_anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 3,
    },
    "APM1152": {
        "n": 1152,
        "k": 580,
        "d_claim": 12,
        "family": "apm",
        "tier": "tier_e_diagnostic",
        "pricing_track": "storage_diagnostic_only",
        "is_css": True,
        "holdout": False,
        "default_rounds": 3,
    },
    "Halved_PP52": {
        "n": 52,
        "k": 15,
        "d_claim": 7,
        "family": "halved_pp_non_css",
        "tier": "tier_e_diagnostic",
        "pricing_track": "storage_diagnostic_only",
        "is_css": False,
        "holdout": False,
        "default_rounds": 3,
    },
    "BB144": {
        "n": 144,
        "k": 12,
        "d_claim": 12,
        "family": "bb",
        "tier": "calibration_control",
        "pricing_track": "control_p0",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 3,
    },
    "BB288": {
        "n": 288,
        "k": 12,
        "d_claim": 18,
        "family": "bb",
        "tier": "primary_full",
        "pricing_track": "measured",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 3,
    },
    "BB360": {
        "n": 360,
        "k": 12,
        "d_claim": 24,
        "family": "bb",
        "tier": "primary_full",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 5,
    },
    "GB510": {
        "n": 510,
        "k": 16,
        "d_claim": 24,
        "family": "bb",
        "tier": "primary_full",
        "pricing_track": "measured",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 5,
    },
    "BB756": {
        "n": 756,
        "k": 16,
        "d_claim": 34,
        "family": "bb",
        "tier": "gate_gp3_backup",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 5,
    },
    "BB720": {
        "n": 720,
        "k": 12,
        "d_claim": 36,
        "family": "bb",
        "tier": "gate_gp3_backup",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 5,
    },
    "PP232": {
        "n": 232,
        "k": 62,
        "d_claim": 12,
        "family": "cpm_pp",
        "P": 29,
        "girth": 6,
        "tier": "cold_holdout",
        "pricing_track": "measured",
        "is_css": True,
        "holdout": True,
        "default_rounds": 4,
        "d_surface_hybrid": 3,
    },
    "mitten540": {
        "n": 540,
        "k": 108,
        "d_claim": 18,
        "family": "group_lifted_product",
        "G": 108,
        "tier": "primary_full",
        "pricing_track": "measured_and_anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 5,
    },
    "mitten975": {
        "n": 975,
        "k": 195,
        "d_claim": 24,
        "family": "group_lifted_product",
        "G": 195,
        "tier": "gate_gp3_backup",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 4,
        "d_surface_hybrid": 5,
    },
    "SURF19": {
        "n": 361,
        "k": 1,
        "d_claim": 19,
        "family": "rotated_surface",
        "tier": "baseline_control",
        "pricing_track": "measured",
        "is_css": True,
        "holdout": False,
        "default_rounds": 19,
        "d_surface_hybrid": 19,
    },
    "SURF29": {
        "n": 841,
        "k": 1,
        "d_claim": 29,
        "family": "rotated_surface",
        "tier": "baseline_control",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 29,
        "d_surface_hybrid": 29,
    },
    "SURF35": {
        "n": 1225,
        "k": 1,
        "d_claim": 35,
        "family": "rotated_surface",
        "tier": "baseline_control",
        "pricing_track": "anchored",
        "is_css": True,
        "holdout": False,
        "default_rounds": 35,
        "d_surface_hybrid": 35,
    },
}

UHR_BENCHMARK_CODES: dict[str, dict[str, Any]] = UHR_ROSTER


def _complete_paired_basis(
    n: int,
    hx: Sequence[int],
    hz: Sequence[int],
    partial_x: Sequence[int],
    partial_z: Sequence[int],
) -> tuple[list[int], list[int]]:
    """Extend an orthonormal symplectic subset `(partial_x, partial_z)` to full rank `k`."""
    k_target = n - gf2.rank(list(hx)) - gf2.rank(list(hz))
    xs = [int(v) for v in partial_x]
    zs = [int(v) for v in partial_z]
    if len(xs) == k_target:
        return xs, zs

    # Full candidate generators in ker(hz) (X) and ker(hx) (Z), mod stabilizers
    cand_x = gf2.nullspace(list(hz), n)
    cand_z = gf2.nullspace(list(hx), n)
    ec_x = gf2.Echelon(list(hx) + xs)
    ec_z = gf2.Echelon(list(hz) + zs)

    rem_x = [c for c in cand_x if ec_x.add(c)]
    rem_z = [c for c in cand_z if ec_z.add(c)]
    if len(rem_x) != k_target - len(xs) or len(rem_z) != len(rem_x):
        # Fallback to clean canonical derivation when partial set wasn't cleanly orthogonal
        return _derive_canonical_basis(n, hx, hz)

    # Symplectically diagonalize remaining pairs relative to (xs, zs) and each other
    for i in range(len(rem_x)):
        xi = rem_x[i]
        for j in range(len(xs)):
            if _dot(xi, zs[j]):
                xi ^= xs[j]
        rem_x[i] = xi
    for i in range(len(rem_z)):
        zi = rem_z[i]
        for j in range(len(zs)):
            if _dot(xs[j], zi):
                zi ^= zs[j]
        rem_z[i] = zi

    for i in range(len(rem_x)):
        xi = rem_x[i]
        # Find partner in rem_z[i:] anticommuting with xi
        piv = next((j for j in range(i, len(rem_z)) if _dot(xi, rem_z[j])), None)
        if piv is None:
            return _derive_canonical_basis(n, hx, hz)
        if piv != i:
            rem_z[i], rem_z[piv] = rem_z[piv], rem_z[i]
        zi = rem_z[i]
        for j in range(i + 1, len(rem_z)):
            if _dot(xi, rem_z[j]):
                rem_z[j] ^= zi
        for j in range(i + 1, len(rem_x)):
            if _dot(rem_x[j], zi):
                rem_x[j] ^= xi
        xs.append(xi)
        zs.append(zi)

    # Final verification of canonical symplectic commutators
    for i in range(k_target):
        for j in range(k_target):
            if _dot(xs[i], zs[j]) != (1 if i == j else 0):
                raise CircuitSpecError("BASIS-COMPLETION-FAILED", f"Failed orthogonality at ({i},{j})")
    return xs, zs


def _hgp_cyclic_seed(n: int, offsets: tuple[int, ...], name: str):
    if n < 1 or not offsets or len(set(offsets)) != len(offsets) or any(i < 0 or i >= n for i in offsets) or 0 not in offsets:
        raise ValueError("invalid cyclic check polynomial")
    # Full circulant of the reciprocal check polynomial.
    degree = max(offsets)
    reciprocal = tuple(degree - i for i in offsets)
    rows = [sum(1 << ((i + j) % n) for j in reciprocal) for i in range(n)]
    return constructions.hgp(rows, n, rows, n, name=name)


def load_uhr_code(
    code_name: str,
    *,
    joint_low_weight_basis: bool = True,
) -> dict[str, Any]:
    """Load any roster UHR/baseline code together with its exact canonical paired logical basis."""
    if code_name not in UHR_ROSTER:
        raise CircuitSpecError("UNKNOWN-UHR-CODE", f"Code {code_name!r} not in UHR_ROSTER")
    spec = UHR_ROSTER[code_name]

    if code_name == "Halved_PP52":
        sc, meta = non_css_roster.get_code("halved_pp52")
        return {
            "name": code_name,
            "tier": spec["tier"],
            "is_css": False,
            "code": sc,
            "n": int(sc.n),
            "k": int(spec["k"]),
            "hx": [],
            "hz": [],
            "x_bars": [],
            "z_bars": [],
            "basis_source": "non_css_symplectic",
            "meta": meta or {},
            "roster": spec,
        }

    loaders = {
        "HGP450": lambda: _hgp_cyclic_seed(15, (0, 3, 4), "HGP450"),
        "HGP882": lambda: _hgp_cyclic_seed(21, (0, 1, 5), "HGP882"),
        "PP104": fh.pp104_30,
        "PP184": fh.pp184_50,
        "PP232": fh.pp232_62,
        "PP248": fh.pp248_66,
        "PP576": fh.pp576_148,
        "APM1152": lambda: fh.apm1152_580(verify_affine_crt=True),
        "mitten150": lambda: codes.load("mitten150"),
        "mitten540": lambda: codes.load("mitten540"),
        "mitten975": lambda: codes.load("mitten975"),
        "BB144": lambda: codes.load("BB144"),
        "BB288": lambda: codes.bb(12, 12, ["x3", "y2", "y7"], ["y3", "x1", "x2"]),
        "BB360": lambda: codes.bb(30, 6, ["x9", "y1", "y2"], ["y3", "x25", "x26"]),
        "GB510": lambda: lp_mitten.pinnacle_gb("gb510"),
        "BB720": lambda: codes.bb(30, 12, ["x9", "y1", "y2"], ["y3", "x25", "x26"]),
        "BB756": lambda: codes.bb(21, 18, ["x3", "y10", "y17"], ["y5", "x3", "x19"]),
        "SURF19": lambda: codes.rotated_surface(19),
        "SURF29": lambda: codes.rotated_surface(29),
        "SURF35": lambda: codes.rotated_surface(35),
    }
    code = loaders[code_name]()
    n = int(code.n)
    hx = [int(r) for r in code.hx]
    hz = [int(r) for r in code.hz]
    k = int(spec["k"]) if spec["family"] == "rotated_surface" else (n - gf2.rank(hx) - gf2.rank(hz))

    if spec["family"] == "rotated_surface":
        surf = make_rotated_surface_css(int(spec["d_claim"]))
        hx = list(surf["hx"])
        hz = list(surf["hz"])
        x_bars = [int(surf["x_log"])]
        z_bars = [int(surf["z_log"])]
        basis_source = "rotated_surface_straight_axis"
        extra_meta: dict[str, Any] = {"d_surface": int(spec["d_claim"])}
    elif spec["family"] == "cpm_pp":
        sf = packet_basis.cpm_systematic_standard_form(code)
        p_lift = int(sf["P"])
        l_blocks = int(sf["L"])
        act_x: list[int] = []
        act_z: list[int] = []
        for idx in range(len(sf["info_blocks"])):
            sx_m = int(sf["seed_x_masks"][idx])
            sz_m = int(sf["seed_z_masks"][idx])
            for s in range(p_lift):
                act_x.append(packet_basis._shift_mask_block(sx_m, s, l_blocks, p_lift))
                act_z.append(packet_basis._shift_mask_block(sz_m, s, l_blocks, p_lift))
        x_bars, z_bars = _complete_paired_basis(n, hx, hz, act_x, act_z)
        basis_source = "cpm_systematic_standard_form_plus_residual_completion"
        extra_meta = {"standard_form": sf, "active_logicals": len(act_x), "residual_logicals": k - len(act_x)}
    elif code_name in ("mitten150", "mitten540", "mitten975"):
        mb = mitten_ports.canonical_group_logical_basis(code)
        x_bars = [int(v) for v in mb["x_bars"]]
        z_bars = [int(v) for v in mb["z_bars"]]
        basis_source = "mitten_ports.canonical_group_logical_basis"
        extra_meta = {"mitten_basis_group_size": mb["group_size"], "identity": mb["identity"]}
    else:
        x_bars, z_bars = _derive_canonical_basis(n, hx, hz)
        basis_source = "gf2_canonical_basis"
        extra_meta = {}

    if joint_low_weight_basis and spec["tier"] != "tier_e_diagnostic" and spec["family"] != "rotated_surface":
        x_bars, z_bars = build_joint_low_weight_symplectic_basis(n, hx, hz, x_bars, z_bars)
        basis_source = f"{basis_source}+joint_low_weight_slot0"
        extra_meta["slot0_x_weight"] = x_bars[0].bit_count()
        extra_meta["slot0_z_weight"] = z_bars[0].bit_count()

    return {
        "name": code_name,
        "tier": spec["tier"],
        "is_css": True,
        "code": code,
        "n": n,
        "k": k,
        "hx": hx,
        "hz": hz,
        "x_bars": x_bars,
        "z_bars": z_bars,
        "basis_source": basis_source,
        "meta": extra_meta,
        "roster": spec,
    }


def _find_unit_convolution_pair(P: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Return invertible convolution polynomials `(f_exps, g_exps)` modulo `x^P - 1`."""
    mod_p = (1 << P) | 1
    f_exps = (0,)
    # Check 2-term (1 + x) first (works for all odd P), then valid 3-term units for even P
    cands = [(0, 1)] + [(0, a, b) for a in range(1, min(P, 8)) for b in range(a + 1, min(P, 12))]
    for ex in cands:
        g_mask = 0
        for e in ex:
            g_mask ^= 1 << (e % P)
        if packet_basis.poly_gcd(g_mask, mod_p) == 1:
            return f_exps, ex
    raise CircuitSpecError("NO-CONVOLUTION-UNIT", f"No low-weight unit g(x) mod x^{P}-1 found")


def _build_ppm_in_circuit(
    loaded: dict[str, Any],
    *,
    r_in: int = 3,
    r_merge: int = 3,
    r_out: int = 3,
    interleave: bool = True,
    preserve_merge_hooks: bool = True,
    unit_layers: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> TickCircuit:
    """Compile native `PPM_IN` 3-stage surgery for loaded UHR code."""
    name = loaded["name"]
    code = loaded["code"]
    n = loaded["n"]
    hx = loaded["hx"]
    hz = loaded["hz"]
    xb = loaded["x_bars"]
    zb = loaded["z_bars"]

    if loaded["roster"]["family"] == "cpm_pp":
        P = int(loaded["roster"]["P"])
        starter = conv_surgery.build_direct_starter(code, single_program=(0,))
        f_ex, g_ex = _find_unit_convolution_pair(P)
        conv = conv_surgery.spatial_convolve_starter(
            starter, m=2, f_exps_list=[f_ex], g_exps_list=[g_ex]
        )
        merged = conv["merged_code"]
        target_ops = [int(v) for v in conv["measured_x_basis"]]
        return compile_three_stage_surgery(
            n_base=n,
            hx_base=hx,
            hz_base=hz,
            x_bars=xb,
            z_bars=zb,
            n_merged=merged.n,
            hx_merged=merged.hx,
            hz_merged=merged.hz,
            target_ops=target_ops,
            surgery_axis="X",
            r_in=r_in,
            r_merge=r_merge,
            r_out=r_out,
            readout_basis="X",
            interleave_mem=interleave,
            interleave_merge=interleave,
            code_obj=code,
            primitive_name="PPM_IN_X",
        )

    if name == "mitten150":
        mc = lifted_surgery.build_mitten_interface_complex(
            code, interface=loaded["roster"].get("mitten_interface", "I_B")
        )
        # Recover exact measured Z target from ker(T_anc^T) @ T_data mod H_Z (always matches mc!)
        from .surgery_compiler import _bits as _sc_bits
        d_mask = (1 << n) - 1
        T_data = [int(r) & d_mask for r in mc["hz"]]
        T_anc = [int(r) >> n for r in mc["hz"]]
        ker_t = _gf2_nullspace_left(T_anc)
        ec_hz = gf2.Echelon(hz)
        z_targets: list[int] = []
        for w in ker_t:
            v = 0
            for j in _sc_bits(w):
                v ^= T_data[j]
            if ec_hz.add(v):
                z_targets.append(lifted_surgery._reduce_logical_coset(v, hz))
        assert len(z_targets) == 1, f"Expected 1 measured Mitten target, got {len(z_targets)}"
        return compile_three_stage_surgery(
            n_base=n,
            hx_base=hx,
            hz_base=hz,
            x_bars=xb,
            z_bars=zb,
            n_merged=int(mc["n"]),
            hx_merged=mc["hx"],
            hz_merged=mc["hz"],
            target_ops=z_targets,
            surgery_axis="Z",
            r_in=r_in,
            r_merge=r_merge,
            r_out=r_out,
            readout_basis="Z",
            interleave_mem=interleave,
            interleave_merge=interleave,
            code_obj=code,
            primitive_name="PPM_IN_Z",
        )

    if loaded["roster"]["family"] == "bb":
        d_claim = int(loaded["roster"]["d_claim"])
        bridge = build_tanner_chord_ladder_bridge(
            n_a=n,
            hx_a=hx,
            hz_a=hz,
            op_a=int(zb[0]),
            n_b=0,
            hx_b=[],
            hz_b=[],
            op_b=0,
            axis="Z",
            m_layers=3 if d_claim <= 18 else 4,
            c_links=1,
        )
        block_override: list[list[list[tuple[str, int, int]]]] | None = None
        if unit_layers is not None:
            xa0_m = int(bridge["n_merged"])
            za0_m = xa0_m + len(bridge["hx_merged"])
            b0 = _shift_unit_round_layers(unit_layers, n, len(hx), 0, xa0_m, za0_m)
            block_override = [b0]
        return compile_three_stage_surgery(
            n_base=n,
            hx_base=hx,
            hz_base=hz,
            x_bars=xb,
            z_bars=zb,
            n_merged=int(bridge["n_merged"]),
            hx_merged=bridge["hx_merged"],
            hz_merged=bridge["hz_merged"],
            target_ops=[int(bridge["v_target"])],
            surgery_axis="Z",
            r_in=r_in,
            r_merge=r_merge,
            r_out=r_out,
            readout_basis="Z",
            interleave_mem=interleave,
            interleave_merge=interleave,
            preserve_merge_hooks=preserve_merge_hooks,
            block_partitions=[(n, 0, hx, hz)],
            block_codes=[code] if block_override is None else None,
            block_round_layers_override=block_override,
            primitive_name="PPM_IN_Z",
        )

    # Generic fallback (non-BB / custom control): low-overlap Z target cone
    cone = lifted_surgery._low_overlap_tree_cone(code, int(zb[0]))
    return compile_three_stage_surgery(
        n_base=n,
        hx_base=hx,
        hz_base=hz,
        x_bars=xb,
        z_bars=zb,
        n_merged=int(cone["n"]),
        hx_merged=cone["hx"],
        hz_merged=cone["hz"],
        target_ops=[int(zb[0])],
        surgery_axis="Z",
        r_in=r_in,
        r_merge=r_merge,
        r_out=r_out,
        readout_basis="Z",
        interleave_mem=interleave,
        interleave_merge=interleave,
        code_obj=code,
        primitive_name="PPM_IN_Z",
    )


def _shift_unit_round_layers(
    unit_layers: Sequence[Sequence[tuple[str, int, int]]],
    n_blk: int,
    n_hx_blk: int,
    data_off: int,
    x_anc_off: int,
    z_anc_off: int,
) -> list[list[tuple[str, int, int]]]:
    shifted: list[list[tuple[str, int, int]]] = []
    for lay in unit_layers:
        out_l: list[tuple[str, int, int]] = []
        for _op, c, t in lay:
            if c < n_blk:
                out_l.append(("CX", data_off + c, z_anc_off + (t - n_blk - n_hx_blk)))
            else:
                out_l.append(("CX", x_anc_off + (c - n_blk), data_off + t))
        shifted.append(out_l)
    return shifted


def _build_ppm_x_two_block(
    loaded: dict[str, Any],
    *,
    slot_idx: int = 0,
    axis: str = "Z",
    m_layers: int = 2,
    c_links: int = 1,
    r_in: int = 3,
    r_merge: int = 3,
    r_out: int = 3,
    interleave: bool = True,
    preserve_merge_hooks: bool = True,
    unit_layers: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> TickCircuit:
    """Compile two-block UHR <-> UHR `PPM_X` circuit via Tanner-chord ladder bridge."""
    code = loaded["code"]
    n = loaded["n"]
    hx = loaded["hx"]
    hz = loaded["hz"]
    xb = loaded["x_bars"]
    zb = loaded["z_bars"]

    op_a = int(zb[slot_idx] if axis == "Z" else xb[slot_idx])
    op_b = op_a
    bridge = build_tanner_chord_ladder_bridge(
        n_a=n,
        hx_a=hx,
        hz_a=hz,
        op_a=op_a,
        n_b=n,
        hx_b=hx,
        hz_b=hz,
        op_b=op_b,
        axis=axis,
        m_layers=m_layers,
        c_links=c_links,
    )
    x_bars_full = list(xb) + [v << n for v in xb]
    z_bars_full = list(zb) + [v << n for v in zb]

    block_override: list[list[list[tuple[str, int, int]]]] | None = None
    if unit_layers is not None:
        xa0_m = int(bridge["n_merged"])
        za0_m = int(bridge["n_merged"]) + len(bridge["hx_merged"])
        b0 = _shift_unit_round_layers(unit_layers, n, len(hx), 0, xa0_m, za0_m)
        b1 = _shift_unit_round_layers(unit_layers, n, len(hx), n, xa0_m + len(hx), za0_m + len(hz))
        block_override = [b0, b1]

    return compile_three_stage_surgery(
        n_base=bridge["n_base"],
        hx_base=bridge["hx_base"],
        hz_base=bridge["hz_base"],
        x_bars=x_bars_full,
        z_bars=z_bars_full,
        n_merged=bridge["n_merged"],
        hx_merged=bridge["hx_merged"],
        hz_merged=bridge["hz_merged"],
        target_ops=[bridge["v_target"]],
        surgery_axis=axis,
        r_in=r_in,
        r_merge=r_merge,
        r_out=r_out,
        readout_basis=axis,
        interleave_mem=interleave,
        interleave_merge=interleave,
        preserve_merge_hooks=preserve_merge_hooks,
        block_partitions=[(n, 0, hx, hz), (n, n, hx, hz)],
        block_codes=[code, code] if block_override is None else None,
        block_round_layers_override=block_override,
        primitive_name=f"PPM_X_{axis}",
    )


def build_primitive_circuits(
    code_name: str,
    *,
    rounds: int | None = None,
    r_in: int = 3,
    r_merge: int = 3,
    r_out: int = 3,
    d_surface_hybrid: int | None = None,
    m_bridge_layers: int | None = None,
    include_dual_axis: bool = True,
    include_hybrid_inj: bool = True,
    include_native_inj: bool = True,
    preserve_merge_hooks: bool = True,
    ps_radius: int | None = 6,
) -> tuple[dict[str, Any], dict[str, TickCircuit]]:
    """Build all applicable primitives (`MEM`, `IO`, `PPM_IN`, `PPM_X`, `PPM_X_HYBRID`, `AUT`, `INJ`)."""
    loaded = load_uhr_code(code_name)
    spec = loaded["roster"]
    r_mem = int(spec["default_rounds"]) if rounds is None else int(rounds)
    if not loaded["is_css"]:
        return loaded, {}

    code = loaded["code"]
    n = loaded["n"]
    hx = loaded["hx"]
    hz = loaded["hz"]
    xb = loaded["x_bars"]
    zb = loaded["z_bars"]

    if spec["family"] == "rotated_surface":
        d_s = int(spec["d_claim"])
        unit_layers = surface_round_layers(d_s)
        circuits: dict[str, TickCircuit] = {}
        circuits["MEM_Z"] = compile_uhr_memory_context(
            n, hx=hx, hz=hz, x_bars=xb, z_bars=zb, r_in=r_in, r_inst=r_mem, r_out=r_out,
            basis="Z", round_layers_override=unit_layers,
        )
        circuits["MEM_X"] = compile_uhr_memory_context(
            n, hx=hx, hz=hz, x_bars=xb, z_bars=zb, r_in=r_in, r_inst=r_mem, r_out=r_out,
            basis="X", round_layers_override=unit_layers,
        )
        circuits["IO_Z"] = compile_uhr_io_context(
            n, hx=hx, hz=hz, x_bars=xb, z_bars=zb, rounds_cycle=r_mem, basis="Z",
            round_layers_override=unit_layers,
        )
        circuits["IO_X"] = compile_uhr_io_context(
            n, hx=hx, hz=hz, x_bars=xb, z_bars=zb, rounds_cycle=r_mem, basis="X",
            round_layers_override=unit_layers,
        )
        circuits["PPM_IN"] = _build_ppm_in_circuit(
            loaded, r_in=r_in, r_merge=r_merge, r_out=r_out, interleave=True
        )
        circuits["INJ_PATCH_X"] = compile_hybrid_inj_context(
            n, hx=hx, hz=hz, x_bars=xb, z_bars=zb, d_surface=d_s, slot_idx=0, basis="X",
            r_ps=max(2, min(r_in, 3)), r_out=r_out, hybrid_teleport=False,
            preserve_merge_hooks=preserve_merge_hooks, ps_radius=ps_radius,
        )
        return loaded, circuits

    # Cache single-block unit schedule once to avoid repeating Z_P search across primitives
    xa0_u = n
    za0_u = n + len(hx)
    unit_sched = schedule_css_round(code, x_anc0=xa0_u, z_anc0=za0_u, interleave=True)
    unit_layers = unit_sched["round_layers"]

    circuits = {}
    circuits["MEM_Z"] = compile_uhr_memory_context(
        code,
        x_bars=xb,
        z_bars=zb,
        r_in=r_in,
        r_inst=r_mem,
        r_out=r_out,
        basis="Z",
        round_layers_override=unit_layers,
    )
    circuits["MEM_X"] = compile_uhr_memory_context(
        code,
        x_bars=xb,
        z_bars=zb,
        r_in=r_in,
        r_inst=r_mem,
        r_out=r_out,
        basis="X",
        round_layers_override=unit_layers,
    )
    circuits["IO_Z"] = compile_uhr_io_context(
        code,
        x_bars=xb,
        z_bars=zb,
        rounds_cycle=r_mem,
        basis="Z",
        round_layers_override=unit_layers,
    )
    circuits["IO_X"] = compile_uhr_io_context(
        code,
        x_bars=xb,
        z_bars=zb,
        rounds_cycle=r_mem,
        basis="X",
        round_layers_override=unit_layers,
    )

    if spec["tier"] == "tier_e_diagnostic":
        return loaded, circuits

    # Full competition suite (Primary Full, Holdout, Gate Backup, or Calibration Control)
    d_surf = int(spec.get("d_surface_hybrid", 3)) if d_surface_hybrid is None else int(d_surface_hybrid)
    m_bridge = d_surf if m_bridge_layers is None else int(m_bridge_layers)
    m_two_block = m_bridge if m_bridge_layers is not None else (2 if n <= 200 else max(2, min(4, d_surf)))

    circuits["PPM_IN"] = _build_ppm_in_circuit(
        loaded,
        r_in=r_in,
        r_merge=r_merge,
        r_out=r_out,
        interleave=True,
        preserve_merge_hooks=preserve_merge_hooks,
        unit_layers=unit_layers,
    )
    circuits["PPM_X_Z"] = _build_ppm_x_two_block(
        loaded,
        slot_idx=0,
        axis="Z",
        m_layers=m_two_block,
        r_in=r_in,
        r_merge=r_merge,
        r_out=r_out,
        preserve_merge_hooks=preserve_merge_hooks,
        unit_layers=unit_layers,
    )
    if include_dual_axis:
        circuits["PPM_X_X"] = _build_ppm_x_two_block(
            loaded,
            slot_idx=0,
            axis="X",
            m_layers=m_two_block,
            r_in=r_in,
            r_merge=r_merge,
            r_out=r_out,
            preserve_merge_hooks=preserve_merge_hooks,
            unit_layers=unit_layers,
        )
    circuits["PPM_X_HYBRID_Z"] = compile_hybrid_surface_uhr_ppm(
        d_surface=d_surf,
        uhr_n=n,
        uhr_hx=hx,
        uhr_hz=hz,
        uhr_x_bars=xb,
        uhr_z_bars=zb,
        slot_idx=0,
        axis="Z",
        m_layers=m_bridge,
        r_in=r_in,
        r_merge=r_merge,
        r_out=r_out,
        readout_basis="Z",
        preserve_merge_hooks=preserve_merge_hooks,
        uhr_round_layers_unit=unit_layers,
    )
    if include_dual_axis:
        circuits["PPM_X_HYBRID_X"] = compile_hybrid_surface_uhr_ppm(
            d_surface=d_surf,
            uhr_n=n,
            uhr_hx=hx,
            uhr_hz=hz,
            uhr_x_bars=xb,
            uhr_z_bars=zb,
            slot_idx=0,
            axis="X",
            m_layers=m_bridge,
            r_in=r_in,
            r_merge=r_merge,
            r_out=r_out,
            readout_basis="X",
            preserve_merge_hooks=preserve_merge_hooks,
            uhr_round_layers_unit=unit_layers,
        )
    if spec["family"] in ("cpm_pp", "non_abelian_lp", "group_lifted_product"):
        circuits["AUT_SHIFT"] = compile_aut_shift_context(
            code,
            x_bars=xb,
            z_bars=zb,
            shift=1,
            r_in=r_in,
            r_out=r_out,
            basis="Z",
            round_layers_override=unit_layers,
        )
    circuits["AUT_TCX"] = compile_aut_tcx_context(
        code,
        x_bars=xb,
        z_bars=zb,
        r_in=r_in,
        r_out=r_out,
        basis="Z",
        round_layers_unit_override=unit_layers,
    )
    if include_hybrid_inj:
        circuits["INJ_HYBRID_X"] = compile_hybrid_inj_context(
            code,
            x_bars=xb,
            z_bars=zb,
            d_surface=d_surf,
            slot_idx=0,
            basis="X",
            r_ps=max(2, min(r_in, 3)),
            r_merge=r_merge,
            r_out=r_out,
            m_layers=m_bridge,
            hybrid_teleport=True,
            preserve_merge_hooks=preserve_merge_hooks,
            ps_radius=ps_radius,
            uhr_round_layers_unit=unit_layers,
        )
        if include_dual_axis:
            circuits["INJ_HYBRID_Z"] = compile_hybrid_inj_context(
                code,
                x_bars=xb,
                z_bars=zb,
                d_surface=d_surf,
                slot_idx=0,
                basis="Z",
                r_ps=max(2, min(r_in, 3)),
                r_merge=r_merge,
                r_out=r_out,
                m_layers=m_bridge,
                hybrid_teleport=True,
                preserve_merge_hooks=preserve_merge_hooks,
                ps_radius=ps_radius,
                uhr_round_layers_unit=unit_layers,
            )
    if include_native_inj:
        circuits["INJ_NATIVE_X"] = compile_native_inj_context(
            code,
            x_bars=xb,
            z_bars=zb,
            basis="X",
            r_ps=max(2, min(r_in, 3)),
            r_out=r_out,
            round_layers_override=unit_layers,
        )
        if include_dual_axis:
            circuits["INJ_NATIVE_Z"] = compile_native_inj_context(
                code,
                x_bars=xb,
                z_bars=zb,
                basis="Z",
                r_ps=max(2, min(r_in, 3)),
                r_out=r_out,
                round_layers_override=unit_layers,
            )
    return loaded, circuits


def build_full_uhr_card(
    code_name: str,
    *,
    contract: ContractSpec | None = None,
    rounds: int | None = None,
    r_in: int = 3,
    r_merge: int = 3,
    r_out: int = 3,
    d_surface_hybrid: int | None = None,
    m_bridge_layers: int | None = None,
    include_dual_axis: bool = True,
    preserve_merge_hooks: bool = True,
    ps_radius: int | None = 6,
    verify_tableau: bool = True,
    tableau_max_nq: int | None = 900,
    run_witness_audit: bool = False,
    witness_restarts: int = 16,
    export_dem_dir: str | Path | None = None,
    decoder_cmd: Sequence[str] | None = None,
    oracle_cmd: Sequence[str] | None = None,
    sample_shots: int = 0,
    seed: int = 0,
) -> dict[str, Any]:
    """Assemble and verify a complete zero-float competition price card for `code_name`."""
    c_spec = contract if contract is not None else ContractSpec()
    loaded, circuits = build_primitive_circuits(
        code_name,
        rounds=rounds,
        r_in=r_in,
        r_merge=r_merge,
        r_out=r_out,
        d_surface_hybrid=d_surface_hybrid,
        m_bridge_layers=m_bridge_layers,
        include_dual_axis=include_dual_axis,
        preserve_merge_hooks=preserve_merge_hooks,
        ps_radius=ps_radius,
    )

    spec = loaded["roster"]
    card: dict[str, Any] = {
        "schema": "ftqc_uhr_card-1",
        "code": {
            "name": code_name,
            "n": loaded["n"],
            "k": loaded["k"],
            "d_claim": spec["d_claim"],
            "tier": spec["tier"],
            "pricing_track": spec["pricing_track"],
            "holdout": bool(spec["holdout"]),
            "is_css": bool(loaded["is_css"]),
            "basis_source": loaded["basis_source"],
            "rate_num": loaded["k"],
            "rate_den": loaded["n"],
        },
        "contract": {
            "connectivity": c_spec.connectivity,
            "p": str(c_spec.p),
            "reaction_latency_ticks": c_spec.reaction_latency_ticks,
        },
        "primitives": {},
    }

    if not loaded["is_css"]:
        # Tier-E non-CSS diagnostic summary
        sc = loaded["code"]
        card["non_css_diagnostic"] = {
            "n": int(sc.n),
            "k": int(loaded["k"]),
            "num_stabilizers": len(sc.stabs),
            "footprint_qubits": int(sc.n) + len(sc.stabs),
            "note": "Tier-E non-CSS diagnostic (MEM+IO footprint only; excluded from primary blocking league)",
        }
        return card

    dem_root = Path(export_dem_dir) if export_dem_dir is not None else None
    for pname, tc in circuits.items():
        flat, metrics = compile_contract_circuit(tc, c_spec)
        nondet, mechs = backward_sweep(flat, tc.nq, tc.detectors, tc.observables)
        if nondet != 0:
            raise CircuitSpecError("BACKWARD-NONDET", f"{code_name}/{pname}: nondet={nondet}")
        merged = merge_dem(mechs)
        span = compute_max_mech_span(merged, tc.det_rounds, len(tc.detectors))

        tab_status = "skipped_large_nq"
        if verify_tableau and (tableau_max_nq is None or tc.nq <= tableau_max_nq):
            # Verify noiseless compiled circuit (`p=0` removes random Pauli errors cleanly)
            noiseless_flat, _m0 = compile_contract_circuit(tc, ContractSpec(c_spec.connectivity, Fraction(0)))
            ok_tab, msg_tab = verify_noiseless_tableau(
                noiseless_flat, tc.nq, tc.detectors, tc.observables, seeds=(seed,)
            )
            if not ok_tab:
                raise CircuitSpecError("TABLEAU-VERIFICATION-FAILED", f"{code_name}/{pname}: {msg_tab}")
            tab_status = "passed"

        entry: dict[str, Any] = {
            "metrics": metrics,
            "merged_mechanisms": len(merged),
            "max_det_round_span": span,
            "backward_sweep_nondet": nondet,
            "tableau_verification": tab_status,
            "postselect_detector_count": len(tc.postselect_detectors),
            "tc_meta": {
                k_m: v_m
                for k_m, v_m in tc.meta.items()
                if k_m not in ("x_bars", "z_bars", "x_bars_uhr", "z_bars_uhr", "perm")
            },
        }

        if run_witness_audit:
            wit = find_fault_witness(
                merged,
                n_det=len(tc.detectors),
                n_obs=len(tc.observables),
                random_restarts=witness_restarts,
                seed=seed,
            )
            entry["fault_witness"] = wit

        dem_file_path: Path | None = None
        if dem_root is not None:
            dem_file_path = dem_root.joinpath(code_name, f"{pname}.dem")
            entry["dem_export"] = export_sparse_dem(
                merged,
                dem_file_path,
                n_det=len(tc.detectors),
                n_obs=len(tc.observables),
                det_rounds=tc.det_rounds,
            )

        if sample_shots > 0 and (dem_file_path is not None or decoder_cmd is None):
            extra_dec = ("--windowed",) if span <= 1 else ()
            score = sample_and_score_dem(
                merged,
                n_det=len(tc.detectors),
                n_obs=len(tc.observables),
                n_shots=sample_shots,
                seed=seed,
                decoder_cmd=decoder_cmd,
                dem_path=dem_file_path,
                postselect_detectors=tc.postselect_detectors,
                extra_args=extra_dec,
                oracle_cmd=oracle_cmd,
            )
            entry["sample_score"] = score

        card["primitives"][pname] = entry

    return card


def export_card_bundle(card: dict[str, Any], out_path: str | Path) -> Path:
    """Serialize zero-float price card JSON deterministically cleanly."""
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(card, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return p
