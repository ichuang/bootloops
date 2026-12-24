"""End-to-end zero-float analytical certification driver for CSS & non-CSS codes."""

from __future__ import annotations

import hashlib
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

from ftqc.provenance import digest, parse_strict_json, reject_floats

from .bundle_dem import FaultBundleModel
from .contraction import (
    StageIConfig,
    build_trapping_table,
    certify_stage1_local_mwd_completeness,
    prove_trapping_completeness_lrat,
)
from .distance_lrat import build_and_verify_distance_binding, serialize_receipt_bytes
from .percolation_kp import (
    SCHEMA_PERCOLATION,
    SCHEMA_PERCOLATION_V2,
    solve_orbit_bipartite_kp,
    verify_bipartite_perc_witness,
)
from .roster import get_code, get_cyclic_symmetry
from .symplectic import SymplecticCode


def derive_equitable_orbits(
    n: int,
    det_count: int,
    loc_perms: Sequence[Sequence[int]],
    det_perms: Sequence[Sequence[int]],
) -> tuple[list[list[int]], list[list[int]]]:
    """Compute exact orbit partition under group generators for O(1) KP compression."""
    def _orbits(size: int, perms: Sequence[Sequence[int]]) -> list[list[int]]:
        vis = [False] * size
        orbs: list[list[int]] = []
        for s in range(size):
            if vis[s]:
                continue
            orb = []
            q = [s]
            vis[s] = True
            while q:
                u = q.pop()
                orb.append(u)
                for p in perms:
                    v = p[u]
                    if not vis[v]:
                        vis[v] = True
                        q.append(v)
            orbs.append(sorted(orb))
        return orbs

    return _orbits(n, loc_perms), _orbits(det_count, det_perms)


def _load_distance_receipt_item(item: dict[str, Any] | str | Path) -> tuple[str, dict[str, Any]]:
    if isinstance(item, (str, Path)):
        raw = Path(item).read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        obj = parse_strict_json(raw.decode("utf-8"), allow_duplicate_keys=False)
        if not isinstance(obj, dict):
            raise ValueError("CODE-RECEIPT-UNVERIFIED: distance receipt must be a JSON object")
        return sha, obj
    if isinstance(item, dict):
        raw = serialize_receipt_bytes(item)
        sha = hashlib.sha256(raw).hexdigest()
        return sha, item
    raise ValueError(f"CODE-RECEIPT-UNVERIFIED: invalid distance_receipts entry type {type(item).__name__}")


def certify_code_percolation(
    code_or_name: SymplecticCode | str,
    *,
    d_lb: int,
    t_core: int,
    prior_p: Fraction | int | str,
    noise_model: str = "local-stochastic",
    form: str = "gint_quotient",
    r_trap: int = 0,
    r_ball: int = 0,
    sub_order: int = 2,
    solver_denom: int = 10**12,
    loc_orbits: Sequence[Sequence[int]] | None = None,
    det_orbits: Sequence[Sequence[int]] | None = None,
    verify_lrat_trap: bool = False,
    stage1_completeness_mode: str = "none",
    model_scope: str = "static",
    noise_rates: dict[str, Any] | None = None,
    ancilla_factory_params: dict[str, Any] | None = None,
    distance_receipts: Sequence[dict[str, Any] | str | Path] = (),
    trust_d_lb: bool = False,
) -> dict[str, Any]:
    """Run full Stage-I + Stage-II percolation certification & witness verification."""
    if type(d_lb) is not int or d_lb < 1:
        raise ValueError("DISTANCE-UNVERIFIED: d_lb must be a positive exact int")
    if type(t_core) is not int or t_core < 0:
        raise ValueError("DISTANCE-UNVERIFIED: t_core must be a non-negative exact int")
    if distance_receipts and trust_d_lb:
        raise ValueError("INVALID-ARGS: pass either distance_receipts or trust_d_lb=True, not both")

    aux = None
    roster_name: str | None = None
    if isinstance(code_or_name, str):
        code, aux = get_code(code_or_name)
        roster_name = code_or_name
    else:
        code = code_or_name
        try:
            rc, _ = get_code(code.name)
            if rc.canonical_sha256() == code.canonical_sha256():
                roster_name = code.name
        except KeyError:
            roster_name = None

    binding: dict[str, Any] | None = None
    if distance_receipts:
        loaded_items = [_load_distance_receipt_item(it) for it in distance_receipts]
        binding = build_and_verify_distance_binding(code, d_lb, loaded_items)
    elif not trust_d_lb:
        raise ValueError(
            "DISTANCE-UNBOUND: certify_code_percolation requires distance_receipts "
            "(or trust_d_lb=True for a conditional ftqc_non_css-percolation-1 receipt)"
        )

    s1_mode = str(stage1_completeness_mode).strip()
    if s1_mode not in ("none", "lrat", "local_mwd_cert"):
        raise ValueError(f"INVALID-ARGS: unsupported stage1_completeness_mode {stage1_completeness_mode!r}")
    if verify_lrat_trap and s1_mode == "none":
        s1_mode = "lrat"
    if s1_mode == "local_mwd_cert" and binding is None:
        raise ValueError(
            "UNVERIFIED-STAGE1-COMPLETENESS: Theorem D2 local_mwd_cert requires verified distance_receipts (trust_d_lb forbidden)"
        )
    req_complete = s1_mode in ("lrat", "local_mwd_cert")
    eff_r_ball = (max(1, t_core) if int(r_ball) == 0 else int(r_ball)) if req_complete else int(r_ball)

    p_q_in = Fraction(prior_p)
    scope_norm = str(model_scope).strip()
    if scope_norm == "static" and noise_rates is None:
        model = FaultBundleModel.from_symplectic_code(
            code, prior_p=prior_p, include_observables=(s1_mode == "lrat" or code.n <= 256)
        )
        d_eff = d_lb
        p_str_q = f"{p_q_in.numerator}/{p_q_in.denominator}"
        scope_meta = {
            "scope": "static",
            "d_lb_input": d_lb,
            "physical_qubits_per_block": code.n,
            "circuit_ticks": 1,
            "exhaustion_penalty": "0/1",
            "noise_rates": {k: p_str_q for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")},
        }
    else:
        from ftqc_non_css.reconstruct import reconstruct_non_css_model

        if roster_name is None:
            raise ValueError("INVALID-ARGS: non-static model_scope or custom noise_rates requires roster code")
        _rc, model, d_eff, _sm = reconstruct_non_css_model(
            roster_name,
            scope_norm,
            f"{p_q_in.numerator}/{p_q_in.denominator}",
            d_lb,
            noise_rates=noise_rates,
            ancilla_factory_params=ancilla_factory_params,
            include_observables=(s1_mode == "lrat"),
        )
        scope_meta = dict(_sm)
        scope_meta["scope"] = scope_norm
        scope_meta["d_lb_input"] = d_lb
        if ancilla_factory_params is not None:
            scope_meta["ancilla_factory_params"] = dict(ancilla_factory_params)

    cfg = StageIConfig(
        d_lb=d_eff, t_core=t_core, r_trap=int(r_trap), r_ball=eff_r_ball, require_complete_ball=req_complete
    )

    lo_orbs = loc_orbits
    dt_orbs = det_orbits
    stage1_receipt: dict[str, Any] | None = None
    if s1_mode == "lrat":
        roots = [grp[0] for grp in lo_orbs] if lo_orbs else None
        tab = build_trapping_table(model, cfg, root_locs=roots)
        rl0 = roots[0] if (roots and model.n_locs > 64) else None
        stage1_receipt, _, _ = prove_trapping_completeness_lrat(model, cfg, tab, root_loc=rl0)
    elif s1_mode == "local_mwd_cert":
        stage1_receipt = certify_stage1_local_mwd_completeness(model, cfg, zero_spill_commit=True)

    receipt = solve_orbit_bipartite_kp(
        model,
        cfg,
        stage1_receipt=stage1_receipt,
        noise_model=noise_model,
        form=form,
        loc_orbits=lo_orbs,
        det_orbits=dt_orbs,
        sub_order=sub_order,
        solver_denom=solver_denom,
    )
    if binding is not None:
        receipt["schema"] = SCHEMA_PERCOLATION_V2
        receipt["claim"]["distance_binding"] = binding
    ver = verify_bipartite_perc_witness(model, cfg, receipt, stage1_receipt=stage1_receipt)
    receipt["claim"]["code_sha256"] = code.canonical_sha256()
    receipt["claim"]["verified_replay"] = ver["verified"]
    if roster_name is not None:
        p_q = Fraction(prior_p)
        receipt["diagnostics"] = {
            "code": roster_name,
            "n": code.n,
            "k": code.k,
            "prior_p": f"{p_q.numerator}/{p_q.denominator}",
            "noise_rates": scope_meta.get("noise_rates"),
            "r_trap": int(cfg.r_trap),
            "r_ball": int(cfg.r_ball),
            "stage1_lrat_verified": stage1_receipt is not None,
            "stage1_completeness_mode": s1_mode,
            "d_lb_verified": binding is not None,
            "scope_meta": scope_meta,
        }
    else:
        receipt["diagnostics"] = {
            "r_trap": int(cfg.r_trap),
            "r_ball": int(cfg.r_ball),
            "stage1_lrat_verified": stage1_receipt is not None,
            "stage1_completeness_mode": s1_mode,
            "d_lb_verified": binding is not None,
            "scope_meta": scope_meta,
        }
    reject_floats(receipt, "certify_code_percolation")
    return receipt
