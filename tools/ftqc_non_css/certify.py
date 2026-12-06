"""End-to-end zero-float analytical certification driver for CSS & non-CSS codes."""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Sequence

from ftqc.provenance import digest, reject_floats

from .bundle_dem import FaultBundleModel
from .contraction import (
    StageIConfig,
    build_trapping_table,
    prove_trapping_completeness_lrat,
)
from .percolation_kp import (
    SCHEMA_PERCOLATION,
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
) -> dict[str, Any]:
    """Run full Stage-I + Stage-II percolation certification & witness verification."""
    aux = None
    if isinstance(code_or_name, str):
        code, aux = get_code(code_or_name)
    else:
        code = code_or_name

    model = FaultBundleModel.from_symplectic_code(code, prior_p=prior_p, include_observables=(verify_lrat_trap or code.n <= 256))
    cfg = StageIConfig(d_lb=int(d_lb), t_core=int(t_core), r_trap=int(r_trap), r_ball=int(r_ball))

    lo_orbs = loc_orbits
    dt_orbs = det_orbits
    stage1_receipt: dict[str, Any] | None = None
    if verify_lrat_trap:
        roots = [grp[0] for grp in lo_orbs] if lo_orbs else None
        tab = build_trapping_table(model, cfg, root_locs=roots)
        rl0 = roots[0] if (roots and model.n_locs > 64) else None
        stage1_receipt, _, _ = prove_trapping_completeness_lrat(model, cfg, tab, root_loc=rl0)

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
    ver = verify_bipartite_perc_witness(model, cfg, receipt, stage1_receipt=stage1_receipt)
    receipt["claim"]["code_sha256"] = code.canonical_sha256()
    receipt["claim"]["verified_replay"] = ver["verified"]
    if isinstance(code_or_name, str):
        # Enough to rebuild the static model, so `python3 -m ftqc verify` can replay the witness.
        p_q = Fraction(prior_p)
        receipt["diagnostics"] = {
            "code": code_or_name,
            "n": code.n,
            "k": code.k,
            "prior_p": f"{p_q.numerator}/{p_q.denominator}",
            "r_trap": int(r_trap),
            "r_ball": int(r_ball),
            "stage1_lrat_verified": stage1_receipt is not None,
            # d_lb is taken from the caller; nothing here checks it against a distance proof.
            "d_lb_verified": False,
            "scope_meta": {
                "scope": "static",
                "d_lb_input": int(d_lb),
                "physical_qubits_per_block": code.n,
                "circuit_ticks": 1,
                "exhaustion_penalty": "0/1",
            },
        }
    reject_floats(receipt, "certify_code_percolation")
    return receipt
