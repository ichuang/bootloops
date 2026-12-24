"""Zero-float Program-League pricing engine, exact [[15,1,3]] distillation bounds,
and UHR / Hybrid 2-stage factory composability (Claim C5).

Zero IEEE-754 float literals, zero `float()`, zero `ast.Div` (`/`).
All exact rational arithmetic uses `Fraction` integer cross-multiplication and 80-digit
`Decimal` arithmetic with explicit `ROUND_FLOOR` / `ROUND_CEILING` interval directionality.
"""
from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from typing import Any, Mapping, Sequence

from .circuit_ir import CircuitSpecError, parse_exact_fraction
from .referee_bridge import _DEC_PREC, _ddiv, bonferroni_alpha, fraction_to_decimal


ALLOWED_TWIRL_GATES: frozenset[str] = frozenset({"S_X"})  # {I, exp(-i*pi/4) S * X}


def _fdiv(num: Fraction | int, den: Fraction | int) -> Fraction:
    """Exact Fraction division via integer cross-multiplication (no ast.Div `/`)."""
    a = Fraction(num)
    b = Fraction(den)
    if b == 0:
        raise ZeroDivisionError("Zero denominator in exact _fdiv")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def _ceil_div(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError(f"den must be > 0, got {den}")
    return (num + den - 1) // den


def exact_15to1_accept_prob(q: Fraction | int | str) -> Fraction:
    """Exact MacWilliams acceptance polynomial `A_15(q) = (1 + 15 * (1 - 2q)^8) / 16`."""
    qf = parse_exact_fraction(q)
    if qf < 0 or qf > Fraction(1, 2):
        raise CircuitSpecError(
            "INVALID-DISTILL-DOMAIN",
            f"[[15,1,3]] input error probability q must satisfy 0 <= q <= 1/2, got {qf}",
        )
    u = Fraction(1) - 2 * qf
    return _fdiv(Fraction(1) + 15 * (u ** 8), 16)


def exact_15to1_error_prob(q: Fraction | int | str) -> Fraction:
    """Exact MacWilliams un-normalized logical-error polynomial `E_15(q)`."""
    qf = parse_exact_fraction(q)
    if qf < 0 or qf > Fraction(1, 2):
        raise CircuitSpecError(
            "INVALID-DISTILL-DOMAIN",
            f"[[15,1,3]] input error probability q must satisfy 0 <= q <= 1/2, got {qf}",
        )
    u = Fraction(1) - 2 * qf
    return _fdiv(Fraction(1) - 15 * (u ** 7) + 15 * (u ** 8) - (u ** 15), 32)


def stage_15to1_bound(
    *,
    q_hi: Fraction | int | str,
    sigma_clif: Fraction | int | str = 0,
    twirl_gate: str = "S_X",
) -> dict[str, Any]:
    """Exact conservative interval output for one `[[15,1,3]]` distillation stage.

    Enforces:
    - `twirl_gate in ALLOWED_TWIRL_GATES` (`"S_X"` for `{I, exp(-i*pi/4) S * X}`, catching wrong `sqrt(X)`),
    - `0 <= q_hi <= 1/2` (domain of monotone validity for MacWilliams enumerators),
    - Zero-acceptance guard: if `A_15(q_hi) - sigma_clif <= 0`, returns `p_acc_lo = Fraction(0)`
      and `eps_out_hi = Fraction(1)` loudly without zero division.
    """
    if str(twirl_gate) not in ALLOWED_TWIRL_GATES:
        raise CircuitSpecError(
            "INVALID-MAGIC-TWIRL",
            f"Expected exact {{I, exp(-i*pi/4) S*X}} twirl 'S_X', got {twirl_gate!r}",
        )
    qf = parse_exact_fraction(q_hi)
    sf = parse_exact_fraction(sigma_clif)
    if sf < 0 or sf > 1:
        raise CircuitSpecError("INVALID-SIGMA-CLIF", f"sigma_clif out of [0,1]: {sf}")

    a_val = exact_15to1_accept_prob(qf)
    e_val = exact_15to1_error_prob(qf)
    p_acc_lo = max(Fraction(0), a_val - sf)
    if p_acc_lo <= 0:
        return {
            "p_acc_lo": Fraction(0),
            "eps_out_hi": Fraction(1),
            "a15": a_val,
            "e15": e_val,
            "sigma_clif": sf,
            "infeasible_zero_acceptance": True,
        }
    eps_out_hi = min(Fraction(1), _fdiv(e_val + sf, p_acc_lo))
    return {
        "p_acc_lo": p_acc_lo,
        "eps_out_hi": eps_out_hi,
        "a15": a_val,
        "e15": e_val,
        "sigma_clif": sf,
        "infeasible_zero_acceptance": False,
    }


def price_two_stage_15to1_factory(
    *,
    p_inj_acc_lo: Fraction | int | str,
    eps_inj_hi: Fraction | int | str,
    twirl_gate: str = "S_X",
    stage1_independent_shots: bool = True,
    sigma_clif_1: Fraction | int | str,
    sigma_clif_2: Fraction | int | str,
    q_inj_qubits: int,
    t_inj_ticks: int,
    q_stage1_qubits: int,
    t_stage1_ticks: int,
    q_stage2_qubits: int,
    t_stage2_ticks: int,
    eps_target_magic: Fraction | int | str,
    hosting_mode: str = "hybrid_15to1_x2",
    k_eff_stage2: int = 1,
    alpha_family: Fraction | str = Fraction(5, 100),
    bonferroni_m: int = 4,
) -> dict[str, Any]:
    """Price a verified 2-stage `15:1 -> 15:1` magic-state factory cleanly without floats.

    `hosting_mode` distinguishes `"hybrid_15to1_x2"`, `"uhr_lppm_15to1_x2"`, and `"surface_15to1_x2"`.
    Note `stage1_independent_shots=True` is mandatory (Claim C5 counterexample guard against
    reusing/correlating Stage-0 outputs across the 15 Stage-1 inputs).
    """
    if not stage1_independent_shots:
        raise CircuitSpecError(
            "CORRELATED-STAGE1-FORBIDDEN",
            "Stage-1 15:1 distillation requires 15 mutually independent Stage-0 injection shots",
        )
    if k_eff_stage2 < 1:
        raise CircuitSpecError("INVALID-KEFF", f"k_eff_stage2 must be >= 1, got {k_eff_stage2}")

    p0_lo = parse_exact_fraction(p_inj_acc_lo)
    e0_hi = parse_exact_fraction(eps_inj_hi)
    s1_clif = parse_exact_fraction(sigma_clif_1)
    s2_clif = parse_exact_fraction(sigma_clif_2)
    e_tgt = parse_exact_fraction(eps_target_magic)
    alpha_per = bonferroni_alpha(alpha_family, m_factors=bonferroni_m)

    st1 = stage_15to1_bound(q_hi=e0_hi, sigma_clif=s1_clif, twirl_gate=twirl_gate)
    if st1["infeasible_zero_acceptance"] or p0_lo <= 0:
        return {
            "hosting_mode": hosting_mode,
            "feasible": False,
            "reason": "stage1_or_inj_zero_acceptance",
            "p_inj_acc_lo": str(p0_lo),
            "p_acc_1_lo": str(st1["p_acc_lo"]),
            "p_acc_2_lo": "0",
            "eps_magic_hi": "1",
            "eps_target_magic": str(e_tgt),
            "inj_shots_per_T": None,
            "stage2_residual_ok": False,
            "alpha_per_bound": str(alpha_per),
        }

    st2 = stage_15to1_bound(q_hi=st1["eps_out_hi"], sigma_clif=s2_clif, twirl_gate=twirl_gate)
    p1_lo: Fraction = st1["p_acc_lo"]
    p2_lo: Fraction = st2["p_acc_lo"]
    eps_out: Fraction = st2["eps_out_hi"]

    if st2["infeasible_zero_acceptance"]:
        return {
            "hosting_mode": hosting_mode,
            "feasible": False,
            "reason": "stage2_zero_acceptance",
            "p_inj_acc_lo": str(p0_lo),
            "p_acc_1_lo": str(p1_lo),
            "p_acc_2_lo": "0",
            "eps_magic_hi": "1",
            "eps_target_magic": str(e_tgt),
            "inj_shots_per_T": None,
            "stage2_residual_ok": False,
            "alpha_per_bound": str(alpha_per),
        }

    # Strict Stage-2 Clifford residual check: Sigma_clif,2 < p_acc,2^lo * eps_target
    rhs_limit = p2_lo * e_tgt
    stage2_res_ok = s2_clif < rhs_limit
    feasible = bool(stage2_res_ok and (eps_out <= e_tgt))

    # Exact retry factor: 225 / (p_inj * p_1 * p_2)
    denom_acc = p0_lo * p1_lo * p2_lo
    inj_shots_per_t = _fdiv(225, denom_acc)
    st1_runs_per_t = _fdiv(15, p1_lo * p2_lo)
    st2_runs_per_t = _fdiv(1, p2_lo)

    # Exact amortized spacetime volume V_T per output |T> state (ROUND_CEILING for upper cost!)
    v_inj_per_t = inj_shots_per_t * Fraction(int(q_inj_qubits) * int(t_inj_ticks))
    v_s1_per_t = st1_runs_per_t * Fraction(int(q_stage1_qubits) * int(t_stage1_ticks))
    # Stage-2 UHR-hosted L-PPM amortizes shared block qubits across `k_eff_stage2` active output slots
    v_s2_per_t = st2_runs_per_t * _fdiv(Fraction(int(q_stage2_qubits) * int(t_stage2_ticks)), int(k_eff_stage2))
    v_tot_per_t = v_inj_per_t + v_s1_per_t + v_s2_per_t

    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_CEILING
        v_tot_dec = fraction_to_decimal(v_tot_per_t, prec=_DEC_PREC)
        v_tot_ceil = int(v_tot_dec.to_integral_value(rounding=ROUND_CEILING))
        inj_shots_dec = fraction_to_decimal(inj_shots_per_t, prec=_DEC_PREC)
        eps_out_dec = fraction_to_decimal(eps_out, prec=_DEC_PREC)

    return {
        "hosting_mode": hosting_mode,
        "twirl_gate": twirl_gate,
        "stage1_independent_shots": bool(stage1_independent_shots),
        "feasible": feasible,
        "reason": "ok" if feasible else ("stage2_clif_exceeds_target" if not stage2_res_ok else "eps_out_exceeds_target"),
        "stage2_residual_ok": stage2_res_ok,
        "p_inj_acc_lo": str(fraction_to_decimal(p0_lo, 40)),
        "eps_inj_hi": str(fraction_to_decimal(e0_hi, 40)),
        "p_acc_1_lo": str(fraction_to_decimal(p1_lo, 40)),
        "eps_stage1_hi": str(fraction_to_decimal(st1["eps_out_hi"], 40)),
        "p_acc_2_lo": str(fraction_to_decimal(p2_lo, 40)),
        "eps_magic_hi": f"{eps_out_dec:.24e}",
        "eps_target_magic": f"{fraction_to_decimal(e_tgt, 40):.24e}",
        "sigma_clif_1": str(fraction_to_decimal(s1_clif, 40)),
        "sigma_clif_2": str(fraction_to_decimal(s2_clif, 40)),
        "inj_shots_per_T": str(inj_shots_dec.quantize(Decimal("0.0001"), rounding=ROUND_CEILING)),
        "v_tot_per_T_ceil": v_tot_ceil,
        "k_eff_stage2": int(k_eff_stage2),
        "alpha_per_bound": str(alpha_per),
    }


MEASURED_LEAGUE_MINIATURES: list[dict[str, Any]] = [
    {"id": "M01_qrom_16x4", "label": "QROM(16,4)", "w_comp": 16, "t_comp": 24, "n_ppm": 96, "n_t": 40, "budget": "1e-3"},
    {"id": "M02_antisym_4x4", "label": "Sort(4x4)", "w_comp": 24, "t_comp": 32, "n_ppm": 160, "n_t": 64, "budget": "1e-3"},
    {"id": "M03_keccak_f25", "label": "Keccak-f[25]", "w_comp": 50, "t_comp": 5, "n_ppm": 250, "n_t": 80, "budget": "1e-3"},
    {"id": "M04_aes_1sbox", "label": "AES-1Sbox", "w_comp": 40, "t_comp": 14, "n_ppm": 112, "n_t": 34, "budget": "1e-3"},
    {"id": "M05_modadd_8b", "label": "ModAdd-8b", "w_comp": 32, "t_comp": 40, "n_ppm": 160, "n_t": 64, "budget": "1e-3"},
    {"id": "M06_gf24_inv", "label": "GF(2^4)-Inv", "w_comp": 24, "t_comp": 28, "n_ppm": 140, "n_t": 48, "budget": "1e-3"},
    {"id": "M07_intmul_4b", "label": "IntMul-4b", "w_comp": 28, "t_comp": 30, "n_ppm": 150, "n_t": 56, "budget": "1e-3"},
    {"id": "M08_gf2_matmul_3x3", "label": "GF2Mat-3x3", "w_comp": 36, "t_comp": 6, "n_ppm": 144, "n_t": 48, "budget": "1e-3"},
]

PROGRAM_LEAGUE_CANONICAL: list[dict[str, Any]] = [
    {"id": "P01_aes_128_grover", "label": "AES-128", "w_comp": 984, "t_comp": 2400, "n_ppm": 360000, "n_t": 120000, "budget": "1e-6"},
    {"id": "P02_sha256_preimg", "label": "SHA-256", "w_comp": 768, "t_comp": 3200, "n_ppm": 480000, "n_t": 160000, "budget": "1e-6"},
    {"id": "P03_rsa_2048", "label": "RSA-2048", "w_comp": 4096, "t_comp": 12000, "n_ppm": 3200000, "n_t": 900000, "budget": "1e-6"},
    {"id": "P04_ecdh_p256", "label": "ECC-P256", "w_comp": 2330, "t_comp": 6400, "n_ppm": 1400000, "n_t": 420000, "budget": "1e-6"},
    {"id": "P05_fermi_hubbard_8x8", "label": "FermiHubbard-8x8", "w_comp": 256, "t_comp": 4800, "n_ppm": 720000, "n_t": 220000, "budget": "1e-6"},
    {"id": "P06_qrom_16k", "label": "QROM-16k", "w_comp": 144, "t_comp": 3000, "n_ppm": 450000, "n_t": 140000, "budget": "1e-6"},
]


def _pick_prim_error_dec(prim_rec: Mapping[str, Any] | None, board: str) -> Decimal:
    """Return conservative Decimal upper error bound (`1` if missing/invalid)."""
    if not prim_rec:
        return Decimal("1")
    meas = prim_rec.get("measured")
    anch = prim_rec.get("anchored")
    m_ub = Decimal(str(meas["ub_str"])) if (meas and meas.get("ub_str")) else Decimal("1")
    m_lb = Decimal(str(meas["lb_str"])) if (meas and meas.get("lb_str")) else Decimal("0")
    if board == "measured":
        return m_ub
    if anch and anch.get("valid") == "true" and anch.get("upper_target"):
        a_ub = Decimal(str(anch["upper_target"]))
        if a_ub >= m_lb:
            return min(m_ub, a_ub)
    if anch and anch.get("valid") is True and anch.get("upper_anchored_str"):
        a_ub = Decimal(str(anch["upper_anchored_str"]))
        if a_ub >= m_lb:
            return min(m_ub, a_ub)
    return m_ub


def _round_core_ticks(code_meta: Mapping[str, Any], prim_rec: Mapping[str, Any]) -> int:
    dur = int(prim_rec["metrics"]["duration_ticks"]) if "metrics" in prim_rec else int(prim_rec["duration_ticks"])
    d_c = max(1, int(code_meta.get("d_claim", 1)))
    # 3-stage surgery contexts span (r_in + r_core + r_out) = 3 * d rounds; core step = ceil(dur / 3)
    return max(1, _ceil_div(dur, 3)) if dur >= 3 * d_c else max(1, dur)


def _prim_footprint(prim_rec: Mapping[str, Any]) -> int:
    if "metrics" in prim_rec:
        return int(prim_rec["metrics"]["footprint_qubits"])
    return int(prim_rec["footprint_qubits"])


def _prim_duration(prim_rec: Mapping[str, Any]) -> int:
    if "metrics" in prim_rec:
        return int(prim_rec["metrics"]["duration_ticks"])
    return int(prim_rec["duration_ticks"])


def evaluate_card_program_cost(
    *,
    card: Mapping[str, Any],
    surface_card: Mapping[str, Any] | None,
    w_comp: int,
    t_comp: int,
    n_ppm: int,
    n_t: int,
    board: str,
    budget: Fraction | Decimal | str,
    concurrency_c: int = 1,
    magic_mode: str = "hybrid_2stage",
    twirl_gate: str = "S_X",
) -> dict[str, Any]:
    """Evaluate zero-float Program-League spacetime volume `V_phys = Q_peak * D_ticks` and feasibility."""
    if board not in ("measured", "anchored"):
        raise CircuitSpecError("INVALID-BOARD", f"Expected 'measured' or 'anchored', got {board!r}")
    cmeta = card["code"]
    prims = card["primitives"]
    cname = str(cmeta["name"])
    k = max(1, int(cmeta["k"]))
    is_surface = cname.startswith("SURF")
    b_budget = fraction_to_decimal(budget, prec=_DEC_PREC)

    mem_rec = prims.get("MEM_Z") or prims.get("MEM_X")
    ppm_in_rec = prims.get("PPM_IN") or prims.get("PPM_X_Z") or mem_rec
    ppm_x_rec = prims.get("PPM_X_Z") or ppm_in_rec
    ppm_hyb_rec = prims.get("PPM_X_HYBRID_Z") or ppm_x_rec
    if mem_rec is None or ppm_in_rec is None:
        return {"card": cname, "feasible": False, "reason": "missing_mem_or_ppm", "v_phys": "unbounded"}

    q_block = _prim_footprint(mem_rec)
    b_blocks = max(1, _ceil_div(w_comp, k))
    t_mem_step = _round_core_ticks(cmeta, mem_rec)
    t_ppm_step = _round_core_ticks(cmeta, ppm_in_rec)
    n_mod_1 = max(0, _prim_footprint(ppm_in_rec) - q_block)

    if is_surface:
        q_mem_tot = b_blocks * q_block
        q_mod_tot = b_blocks * q_block
        d_ticks = max(1, t_comp) * t_ppm_step
    else:
        q_mem_tot = b_blocks * q_block
        c_eff = max(1, int(concurrency_c))
        q_mod_tot = b_blocks * c_eff * n_mod_1
        p_per_layer = max(1, _ceil_div(n_ppm, max(1, t_comp)))
        ser_steps = max(1, _ceil_div(p_per_layer, max(1, b_blocks * c_eff)))
        d_ticks = max(1, t_comp) * ser_steps * t_ppm_step

    eps_mem = _pick_prim_error_dec(mem_rec, board)
    eps_ppm_in = _pick_prim_error_dec(ppm_in_rec, board)
    eps_ppm_x = _pick_prim_error_dec(ppm_x_rec, board)
    eps_ppm_hyb = _pick_prim_error_dec(ppm_hyb_rec, board)

    # Injection record selection (surface corner vs native UHR)
    if is_surface:
        inj_rec = prims.get("INJ_PATCH_X") or prims.get("INJ_HYB_PATCH") or prims.get("INJ_HYBRID_X")
        s_mem_rec = mem_rec
        s_ppm_rec = ppm_in_rec
        q_fac_1 = 11 * q_block
        t_fac_1 = 6 * t_ppm_step
        q_fac_2 = 11 * q_block
        t_fac_2 = 6 * t_ppm_step
        sigma_1 = Decimal(32) * eps_ppm_in
        sigma_2 = Decimal(32) * eps_ppm_in
        k_fac2 = 1
    elif magic_mode.startswith("hybrid") and surface_card is not None:
        s_prims = surface_card["primitives"]
        s_mem_rec = s_prims.get("MEM_Z") or s_prims.get("MEM_X") or mem_rec
        s_ppm_rec = s_prims.get("PPM_IN") or s_prims.get("PPM_X_Z") or s_mem_rec
        inj_rec = s_prims.get("INJ_PATCH_X") or s_prims.get("INJ_HYB_PATCH") or prims.get("INJ_HYBRID_X")
        q_surf_blk = _prim_footprint(s_mem_rec)
        t_surf_ppm = _round_core_ticks(surface_card["code"], s_ppm_rec)
        eps_surf_ppm = _pick_prim_error_dec(s_ppm_rec, board)
        q_fac_1 = 11 * q_surf_blk
        t_fac_1 = 6 * t_surf_ppm
        q_fac_2 = q_block + max(1, int(concurrency_c)) * n_mod_1
        t_fac_2 = 6 * t_ppm_step
        sigma_1 = Decimal(32) * eps_surf_ppm + eps_ppm_hyb
        sigma_2 = Decimal(32) * eps_ppm_x + eps_ppm_hyb
        k_fac2 = k
    else:
        inj_rec = prims.get("INJ_NATIVE_X") or prims.get("INJ_HYBRID_X")
        s_mem_rec = mem_rec
        s_ppm_rec = ppm_in_rec
        q_fac_1 = q_block + n_mod_1
        t_fac_1 = 6 * t_ppm_step
        q_fac_2 = q_block + max(1, int(concurrency_c)) * n_mod_1
        t_fac_2 = 6 * t_ppm_step
        sigma_1 = Decimal(32) * eps_ppm_x
        sigma_2 = Decimal(32) * eps_ppm_x
        k_fac2 = k

    q_inj_unit = _prim_footprint(inj_rec) if inj_rec else _prim_footprint(s_mem_rec)
    t_inj_ticks = _prim_duration(inj_rec) if inj_rec else t_ppm_step
    inj_meas = (inj_rec or {}).get("measured") or (inj_rec or {}).get("sample_score") or {}
    p_acc_inj_str = inj_meas.get("p_acc_lower_str") or inj_meas.get("p_acc_lo") or "0"
    p_acc_inj = parse_exact_fraction(str(p_acc_inj_str))
    eps_inj_raw = parse_exact_fraction(str(_pick_prim_error_dec(inj_rec, board)))

    # Compute exact core Clifford error contribution first
    n_mem_inst = Decimal(b_blocks) * Decimal(max(1, d_ticks // max(1, t_mem_step)))
    n_ppmx = Decimal(max(1, n_ppm // 5))
    n_ppmin = Decimal(n_ppm - int(n_ppmx))
    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_CEILING
        eps_core = n_mem_inst * eps_mem + n_ppmin * eps_ppm_in + n_ppmx * eps_ppm_x
        rem_magic_budget = max(Decimal("0"), b_budget - eps_core)
        eps_t_target_dec = _ddiv(ctx, rem_magic_budget, Decimal(max(1, n_t)))

    if p_acc_inj <= 0 or rem_magic_budget <= 0:
        return {
            "card": cname,
            "k": k,
            "concurrency_c": concurrency_c,
            "magic_mode": magic_mode,
            "feasible": False,
            "reason": "zero_inj_acceptance" if p_acc_inj <= 0 else "core_exceeds_budget",
            "v_phys": "unbounded",
            "composed_error_str": "unbounded",
        }

    # Check direct INJ vs 1-stage 15:1 vs 2-stage 15:1 -> 15:1 exact MacWilliams bounds
    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_CEILING
        inj_tot_direct = fraction_to_decimal(eps_inj_raw, _DEC_PREC) + (
            eps_ppm_hyb if (not is_surface and magic_mode.startswith("hybrid")) else Decimal("0")
        )
        direct_ok = Decimal(n_t) * inj_tot_direct + eps_core <= b_budget

    eps_inj_frac = eps_inj_raw
    if eps_inj_frac > Fraction(1, 2):
        return {
            "card": cname,
            "k": k,
            "concurrency_c": concurrency_c,
            "magic_mode": magic_mode,
            "feasible": False,
            "reason": "raw_inj_error_above_half",
            "v_phys": "unbounded",
            "composed_error_str": "1",
        }

    if direct_ok:
        used_stages = 0
        eps_magic_per_t = inj_tot_direct
        raw_shots_per_t = _fdiv(1, p_acc_inj)
        v_fac_per_t = Fraction(0)
        fac_details: dict[str, Any] = {"stages": 0}
    else:
        s1_frac = parse_exact_fraction(str(sigma_1))
        st1 = stage_15to1_bound(q_hi=eps_inj_frac, sigma_clif=s1_frac, twirl_gate=twirl_gate)
        with localcontext() as ctx:
            ctx.prec = _DEC_PREC
            ctx.rounding = ROUND_CEILING
            e1_dec = fraction_to_decimal(st1["eps_out_hi"], _DEC_PREC)
            one_stage_ok = (not st1["infeasible_zero_acceptance"]) and (Decimal(n_t) * e1_dec + eps_core <= b_budget)
        if one_stage_ok:
            used_stages = 1
            eps_magic_per_t = e1_dec
            raw_shots_per_t = _fdiv(15, p_acc_inj * st1["p_acc_lo"])
            v_fac_per_t = _fdiv(Fraction(q_fac_1 * t_fac_1), st1["p_acc_lo"])
            fac_details = {"stages": 1, "p_acc_1_lo": str(fraction_to_decimal(st1["p_acc_lo"], 24))}
        else:
            t_s2_arg = Fraction(eps_t_target_dec) if eps_t_target_dec > 0 else Fraction(1, 10**18)
            fac2 = price_two_stage_15to1_factory(
                p_inj_acc_lo=p_acc_inj,
                eps_inj_hi=eps_inj_frac,
                twirl_gate=twirl_gate,
                stage1_independent_shots=True,
                sigma_clif_1=s1_frac,
                sigma_clif_2=parse_exact_fraction(str(sigma_2)),
                q_inj_qubits=q_inj_unit,
                t_inj_ticks=t_inj_ticks,
                q_stage1_qubits=q_fac_1,
                t_stage1_ticks=t_fac_1,
                q_stage2_qubits=q_fac_2,
                t_stage2_ticks=t_fac_2,
                eps_target_magic=t_s2_arg,
                hosting_mode=f"{'uhr_lppm' if not is_surface else 'surface'}_2stage",
                k_eff_stage2=k_fac2,
            )
            used_stages = 2
            eps_magic_per_t = Decimal(fac2["eps_magic_hi"])
            if not fac2["feasible"]:
                return {
                    "card": cname,
                    "k": k,
                    "concurrency_c": concurrency_c,
                    "magic_mode": magic_mode,
                    "used_stages": 2,
                    "feasible": False,
                    "reason": fac2["reason"],
                    "v_phys": "unbounded",
                    "composed_error_str": f"{(eps_core + Decimal(n_t) * eps_magic_per_t):.6e}",
                    "factory": fac2,
                }
            raw_shots_per_t = _fdiv(225, p_acc_inj * parse_exact_fraction(fac2["p_acc_1_lo"]) * parse_exact_fraction(fac2["p_acc_2_lo"]))
            v_fac_per_t = Fraction(int(fac2["v_tot_per_T_ceil"])) - raw_shots_per_t * Fraction(q_inj_unit * t_inj_ticks)
            if v_fac_per_t < 0:
                v_fac_per_t = Fraction(0)
            fac_details = fac2

    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_CEILING
        tot_raw_injs = Decimal(n_t) * fraction_to_decimal(raw_shots_per_t, _DEC_PREC)
        n_inj_units = max(
            1,
            int(
                _ddiv(ctx, tot_raw_injs * Decimal(t_inj_ticks), Decimal(max(1, d_ticks))).to_integral_value(
                    rounding=ROUND_CEILING
                )
            ),
        )
        q_inj_tot = n_inj_units * q_inj_unit
        v_fac_tot = Decimal(n_t) * fraction_to_decimal(v_fac_per_t, _DEC_PREC)
        q_fac_tot = int(
            _ddiv(ctx, v_fac_tot, Decimal(max(1, d_ticks))).to_integral_value(rounding=ROUND_CEILING)
        )
        q_peak = q_mem_tot + q_mod_tot + q_inj_tot + q_fac_tot
        v_phys = Decimal(q_peak) * Decimal(d_ticks)
        eps_tot = eps_core + Decimal(n_t) * eps_magic_per_t
        feasible = bool(eps_tot <= b_budget)

    return {
        "card": cname,
        "k": k,
        "concurrency_c": concurrency_c,
        "magic_mode": magic_mode,
        "used_stages": used_stages,
        "feasible": feasible,
        "reason": "ok" if feasible else "budget_exceeded",
        "budget_str": str(budget),
        "composed_error_str": f"{eps_tot:.6e}",
        "q_peak": int(q_peak),
        "d_ticks": int(d_ticks),
        "v_phys": str(v_phys.to_integral_value(rounding=ROUND_CEILING)),
        "split_qubits": {
            "memory": int(q_mem_tot),
            "measurement": int(q_mod_tot),
            "injection": int(q_inj_tot),
            "factories": int(q_fac_tot),
        },
        "factory": fac_details,
    }


def compare_uhr_vs_surface(
    *,
    uhr_card: Mapping[str, Any],
    surface_card: Mapping[str, Any],
    board: str,
    benchmarks: Sequence[Mapping[str, Any]] | None = None,
    concurrency_c: int = 1,
    magic_mode: str = "hybrid_2stage",
) -> dict[str, Any]:
    """Compute exact zero-float `R_{b,free,beta} = V_UHR / V_SURF` across a benchmark suite."""
    bms = list(benchmarks) if benchmarks is not None else (
        MEASURED_LEAGUE_MINIATURES if board == "measured" else PROGRAM_LEAGUE_CANONICAL
    )
    rows: list[dict[str, Any]] = []
    ratios: list[Decimal] = []
    n_feasible_both = 0
    for bm in bms:
        ev_s = evaluate_card_program_cost(
            card=surface_card,
            surface_card=None,
            w_comp=int(bm["w_comp"]),
            t_comp=int(bm["t_comp"]),
            n_ppm=int(bm["n_ppm"]),
            n_t=int(bm["n_t"]),
            board=board,
            budget=bm["budget"],
            magic_mode=magic_mode,
        )
        ev_u = evaluate_card_program_cost(
            card=uhr_card,
            surface_card=surface_card,
            w_comp=int(bm["w_comp"]),
            t_comp=int(bm["t_comp"]),
            n_ppm=int(bm["n_ppm"]),
            n_t=int(bm["n_t"]),
            board=board,
            budget=bm["budget"],
            concurrency_c=concurrency_c,
            magic_mode=magic_mode,
        )
        r_str = "infeasible"
        if ev_s.get("feasible") and ev_u.get("feasible"):
            n_feasible_both += 1
            with localcontext() as ctx:
                ctx.prec = _DEC_PREC
                ctx.rounding = ROUND_CEILING
                r_dec = _ddiv(ctx, Decimal(ev_u["v_phys"]), Decimal(ev_s["v_phys"]))
                r_q = r_dec.quantize(Decimal("0.0001"), rounding=ROUND_CEILING)
                ratios.append(r_q)
                r_str = str(r_q)
        rows.append(
            {
                "benchmark": bm["id"],
                "rate_ratio_R": r_str,
                "uhr": ev_u,
                "surface": ev_s,
            }
        )

    best_r = str(min(ratios)) if ratios else "infeasible"
    worst_r = str(max(ratios)) if ratios else "infeasible"
    return {
        "uhr_code": uhr_card["code"]["name"],
        "surface_code": surface_card["code"]["name"],
        "board": board,
        "concurrency_c": concurrency_c,
        "n_benchmarks": len(bms),
        "n_feasible_both": n_feasible_both,
        "best_R_b_free": best_r,
        "worst_R_b_free": worst_r,
        "rows": rows,
    }
