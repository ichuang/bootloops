"""Cyclic HGP code-capacity and phenomenological memory benchmarks from Blue et al. (arXiv:2606.03507v2).

Provides deterministic, zero-float constructors for the three cyclic HGP codes of Table 1/Table 2:
  * `hgp450`:  `[[450, 32, 8]]`,  seed `1 + x^3 + x^4`, `n = 15`
  * `hgp882`:  `[[882, 50, 10]]`, seed `1 + x + x^5`,   `n = 21`
  * `hgp1922`: `[[1922, 50, 16]]`, seed `1 + x^2 + x^5`, `n = 31`

Zero `float` or `complex` literals or builtin names appear anywhere in this module.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import sys
from typing import Any

from .decimal_bounds import RefusalError, parse_exact_probability
from .dem import DecodingProblem

HGP_TABLE2_SPECS: dict[str, dict[str, Any]] = {
    "hgp450": {
        "label": "[[450,32,8]]",
        "seed_n": 15,
        "exponents": (0, 3, 4),
        "n": 450,
        "k": 32,
        "d": 8,
        "table6_ntot": 1605,
        "eq88_extractor": 693,
    },
    "hgp882": {
        "label": "[[882,50,10]]",
        "seed_n": 21,
        "exponents": (0, 1, 5),
        "n": 882,
        "k": 50,
        "d": 10,
        "table6_ntot": 3011,
        "eq88_extractor": 1227,
    },
    "hgp1922": {
        "label": "[[1922,50,16]]",
        "seed_n": 31,
        "exponents": (0, 2, 5),
        "n": 1922,
        "k": 50,
        "d": 16,
        "table6_ntot": 5651,
        "eq88_extractor": 1787,
    },
}


def _ensure_tools_on_path() -> None:
    tools_dir = str(Path(__file__).resolve().parents[1])
    if tools_dir not in sys.path:
        sys.path.insert(0, tools_dir)


def build_cyclic_hgp_code(name: str) -> Any:
    """Construct the named Blue et al. (2026) Table 2 cyclic HGP `CSSCode`."""
    if name not in HGP_TABLE2_SPECS:
        raise RefusalError("UNKNOWN-HGP-CODE", f"Expected one of {sorted(HGP_TABLE2_SPECS)}, got {name!r}")
    _ensure_tools_on_path()
    from ftqc_codes import constructions, gf2

    spec = HGP_TABLE2_SPECS[name]
    n_s = int(spec["seed_n"])
    exps = spec["exponents"]
    seed_rows = [sum(1 << ((shift + e) % n_s) for e in exps) for shift in range(n_s)]
    code = constructions.hgp(seed_rows, n_s, seed_rows, n_s, name=name)
    rx = gf2.Echelon(code.hx).rank
    rz = gf2.Echelon(code.hz).rank
    k = code.n - rx - rz
    if code.n != spec["n"] or k != spec["k"] or not code.commutes():
        raise RefusalError(
            "HGP-PARAMETER-MISMATCH",
            f"{name}: built n={code.n}, k={k}, commutes={code.commutes()}; expected n={spec['n']}, k={spec['k']}",
        )
    return code


def hgp_code_capacity_problem(
    name: str,
    *,
    sector: str = "X",
    prior: str | Fraction = "1/100",
    scale: int = 1024,
) -> DecodingProblem:
    """Build a single-sector code-capacity `DecodingProblem` for a Table 2 cyclic HGP code."""
    code = build_cyclic_hgp_code(name)
    p = parse_exact_probability(prior, allow_zero=False, allow_one=False, max_half=True)
    return DecodingProblem.from_css_code(code, sector=sector, prior=p, scale=scale)


def hgp_phenomenological_problem(
    name: str,
    *,
    rounds: int = 15,
    sector: str = "X",
    p_data: str | Fraction = "1/100",
    p_meas: str | Fraction = "1/100",
    scale: int = 1024,
) -> DecodingProblem:
    """Build an `R`-round phenomenological memory `DecodingProblem` (R noisy + 1 ideal final round).

    Model:
      * Checks: `(rounds + 1) * m` spacetime detectors:
          - Round `0`: `D(0, c) = s(0, c)` (initial syndrome)
          - Round `t = 1..rounds-1`: `D(t, c) = s(t, c) ^ s(t-1, c)`
          - Round `t = rounds` (ideal final readout): `D(rounds, c) = s_final(c) ^ s(rounds-1, c)`
      * Mechanisms:
          - Data errors in rounds `t = 0..rounds-1`: qubit `q` flips `D(t, c)` for checks `c` touching `q`,
            and flips logical observables `L` touching `q` (prior `p_data`).
          - Measurement errors in rounds `t = 0..rounds-1`: check `c` flips `D(t, c)` and `D(t+1, c)`
            (prior `p_meas`).
    """
    if type(rounds) is not int or rounds < 1:
        raise RefusalError("INVALID-ROUNDS", f"rounds must be an int >= 1, got {rounds!r}")
    pd = parse_exact_probability(p_data, allow_zero=False, allow_one=False, max_half=True)
    pm = parse_exact_probability(p_meas, allow_zero=False, allow_one=False, max_half=True)

    base = hgp_code_capacity_problem(name, sector=sector, prior=pd, scale=scale)
    m = base.num_checks
    n = base.num_mechanisms
    k_obs = base.num_observables
    num_det = (rounds + 1) * m

    check_rows = [0] * num_det
    obs_rows = [0] * k_obs
    priors: list[Fraction] = []

    mech_idx = 0
    # 1. Data-qubit error mechanisms across rounds 0..rounds-1
    for t in range(rounds):
        det_base = t * m
        for q in range(n):
            bit = 1 << mech_idx
            det_col = base.mech_detectors[q]
            cur = det_col
            while cur:
                lsb = cur & -cur
                c = lsb.bit_length() - 1
                check_rows[det_base + c] |= bit
                cur ^= lsb
            obs_col = base.mech_observables[q]
            cur_o = obs_col
            while cur_o:
                lsb = cur_o & -cur_o
                o = lsb.bit_length() - 1
                obs_rows[o] |= bit
                cur_o ^= lsb
            priors.append(pd)
            mech_idx += 1

    # 2. Syndrome-measurement error mechanisms across rounds 0..rounds-1
    for t in range(rounds):
        det_base = t * m
        det_next = (t + 1) * m
        for c in range(m):
            bit = 1 << mech_idx
            check_rows[det_base + c] |= bit
            check_rows[det_next + c] |= bit
            priors.append(pm)
            mech_idx += 1

    return DecodingProblem.from_matrices(
        check_rows,
        obs_rows,
        mech_idx,
        name=f"{name}_phenom_r{rounds}:{sector}",
        priors=priors,
        scale=scale,
        source_meta={
            "kind": "hgp_phenomenological",
            "code_name": name,
            "sector": sector,
            "rounds": rounds,
            "base_n": n,
            "base_m": m,
            "base_k": k_obs,
            "p_data": f"{pd.numerator}/{pd.denominator}",
            "p_meas": f"{pm.numerator}/{pm.denominator}",
        },
    )
