"""Generalized Two-Tier RS-CCZ magic factory & GF(2^6)-parallel outer GRS (`Theorem T2`).

Removes the `s_data == 12` (BB72) hardcoding from legacy `rs_over_bb_gates.py`,
supports arbitrary inner UHR codes whose logical count satisfies `6 | k_in` via `k_in // 6`
parallel GF(2^6) outer Quantum Reed-Solomon `[n_outer, k_outer, d_outer]` lanes, implements
the exact Theorem T2 sound Bayes postselection recursion (`uhr_rs_stoch_step_exact`), and
enforces honest pricing for both `direct_outer_rs` and `unpack_to_inner_uhr` delivery modes.
Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, isqrt
from typing import Any


def _frac_div(num: Fraction | int, den: Fraction | int) -> Fraction:
    a = Fraction(num)
    b = Fraction(den)
    if b == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def _ceil_frac(x: Fraction, max_den_bits: int = 256) -> Fraction:
    f = Fraction(x)
    if f.denominator.bit_length() <= max_den_bits:
        return f
    scale = 1 << max_den_bits
    num = (f.numerator * scale + f.denominator - 1) // f.denominator
    return Fraction(num, scale)


def _floor_frac(x: Fraction, max_den_bits: int = 256) -> Fraction:
    f = Fraction(x)
    if f.denominator.bit_length() <= max_den_bits:
        return f
    scale = 1 << max_den_bits
    num = (f.numerator * scale) // f.denominator
    return Fraction(num, scale)


def _ceil_sqrt_frac(x: Fraction, scale_bits: int = 80) -> Fraction:
    f = Fraction(x)
    if f <= 0:
        return Fraction(0, 1)
    shift = 2 * scale_bits
    scaled = (f.numerator * (1 << shift) + f.denominator - 1) // f.denominator
    root = isqrt(scaled)
    if root * root < scaled:
        root += 1
    return Fraction(root, 1 << scale_bits)


def _reject_floats(obj: Any, where: str) -> None:
    if type(obj).__name__ in ("float", "complex"):
        raise ValueError(f"{where}: IEEE-754 float {obj!r} forbidden in zero-float certifier")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reject_floats(v, f"{where}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, v in enumerate(obj):
            _reject_floats(v, f"{where}[{idx}]")


def _pos_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{where}: expected int >= 1, got {val!r}")
    return val


def _nonneg_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{where}: expected int >= 0, got {val!r}")
    return val


def _nonneg_rat(val: Any, where: str) -> Fraction:
    _reject_floats(val, where)
    if isinstance(val, Fraction):
        r = val
    elif type(val) is int:
        r = Fraction(val, 1)
    elif isinstance(val, str):
        r = Fraction(val.strip())
    else:
        raise ValueError(f"{where}: expected int, Fraction, or rational string, got {val!r}")
    if r < 0:
        raise ValueError(f"{where}: expected >= 0, got {r}")
    return r


def build_parallel_grs_uhr_code(
    k_in: int,
    *,
    n_outer: int = 5,
    d_outer: int = 3,
    s_sym: int = 6,
    basis_mode: str = "self_dual",
) -> dict[str, Any]:
    """Construct `k_in // s_sym` parallel GF(2^s_sym) outer Quantum Reed-Solomon CSS lanes.

    For `PP104` (`k_in = 30`), setting `s_sym = 6, n_outer = 5, d_outer = 3` builds
    5 parallel `[5, 1, 3]` GRS lanes over `GF(2^6)^5 = GF(2)^30` giving total outer
    parameters `[[150, 30, >= 3]]` aligned one-to-one with `30`-qubit inner UHR blocks.
    """
    _pos_int(k_in, "k_in")
    _pos_int(s_sym, "s_sym")
    _pos_int(n_outer, "n_outer")
    _pos_int(d_outer, "d_outer")

    if k_in % s_sym != 0:
        raise ValueError(f"INVALID-UHR-RS-DIMENSION: k_in={k_in} must be divisible by s_sym={s_sym}")
    if d_outer < 3 or 2 * (d_outer - 1) >= n_outer or n_outer > (1 << s_sym):
        raise ValueError(
            f"Invalid outer GRS parameters (s_sym={s_sym}, n_outer={n_outer}, d_outer={d_outer})"
        )

    from ftqc_codes import codes as fc_codes, gf2 as fc_gf2, quantum_rs as qrs

    base = qrs.canonical_rs_code(s_sym, n_outer, d_outer, basis_mode=basis_mode)
    n_lane = int(base["code"].n)
    hx_base = [int(r) for r in base["hx"]]
    hz_base = [int(r) for r in base["hz"]]

    n_lanes = k_in // s_sym
    hx_all: list[int] = []
    hz_all: list[int] = []
    for lane_idx in range(n_lanes):
        off = lane_idx * n_lane
        for r in hx_base:
            hx_all.append(r << off)
        for r in hz_base:
            hz_all.append(r << off)

    n_total = n_lanes * n_lane
    css = fc_codes.CSSCode(
        name=f"ParallelGRS_s{s_sym}_L{n_lanes}_n{n_outer}_d{d_outer}",
        n=n_total,
        hx=tuple(hx_all),
        hz=tuple(hz_all),
        meta={
            "family": "parallel_grs_uhr",
            "s_sym": s_sym,
            "k_in": k_in,
            "n_lanes": n_lanes,
            "n_outer": n_outer,
            "d_outer": d_outer,
            "basis_mode": str(basis_mode),
        },
    )
    if not css.commutes():
        raise RuntimeError("Internal error: Parallel GRS CSS commutativity check failed")

    rk_x = fc_gf2.rank(hx_all)
    rk_z = fc_gf2.rank(hz_all)
    k_outer = n_outer - 2 * (d_outer - 1)
    k_total = n_total - rk_x - rk_z
    if k_total != k_in * k_outer:
        raise RuntimeError(f"Expected k_total={k_in * k_outer}, got {k_total}")

    return {
        "code": css,
        "css_code": css,
        "s": k_in,
        "s_sym": s_sym,
        "q": 1 << s_sym,
        "k_in": k_in,
        "n_lanes": n_lanes,
        "n_qudits": n_outer,
        "k_qudits": k_outer,
        "d_qudit": d_outer,
        "n_outer": n_outer,
        "k_outer": k_outer,
        "d_outer": d_outer,
        "ranks": (rk_x, rk_z),
        "k_binary": k_total,
        "n_qubits": n_total,
        "k_logical": k_total,
        "hx": hx_all,
        "hz": hz_all,
        "alphas": list(base["alphas"]),
        "vs": list(base["vs"]),
        "us": list(base["us"]),
    }


def uhr_rs_stoch_step_exact(
    p_s: Fraction,
    cliff_stage: Fraction,
    k_out: int,
) -> tuple[Fraction, Fraction]:
    """Sound Theorem T2 Bayes step for parallel [8, 1, 2]_8 distillation over `k_out` symbols.

    Follows SPEC.md Rev 2 T2:
        q_acc_all   := (1 - min(1, k_out * p_s))^8
        p_acc_joint := max(0, q_acc_all - cliff_stage)
        q_fail      := sum_{w=2}^8 C(8, w) * p_s^w * (1 - p_s)^{8 - w}
        next_sym_err <= (q_fail + cliff_stage) / p_acc_joint
    dividing BOTH error channels by joint acceptance `p_acc_joint`.
    """
    _pos_int(k_out, "k_out")
    ps = _ceil_frac(min(Fraction(1, 1), max(Fraction(0, 1), Fraction(p_s))))
    eta = _ceil_frac(min(Fraction(1, 1), max(Fraction(0, 1), Fraction(cliff_stage))))
    ps_union = min(Fraction(1, 1), Fraction(k_out, 1) * ps)
    q_acc_all = (Fraction(1, 1) - ps_union) ** 8
    p_acc_joint = _floor_frac(max(Fraction(0, 1), q_acc_all - eta))
    if p_acc_joint <= 0 or q_acc_all <= 0:
        return Fraction(0, 1), Fraction(1, 1)

    q_fail = sum(
        (Fraction(comb(8, w)) * (ps ** w) * ((Fraction(1, 1) - ps) ** (8 - w)) for w in range(2, 9)),
        Fraction(0, 1),
    )
    num = q_fail + eta
    next_sym_err = _ceil_frac(min(Fraction(1, 1), _frac_div(num, p_acc_joint)))
    return p_acc_joint, next_sym_err


def _uhr_rs_coh_step_exact(
    err_in: Fraction,
    cliff_stage: Fraction,
) -> tuple[Fraction, Fraction]:
    """Sound coherent step using exact integer `isqrt` bound and Bayes denominator division."""
    ei = _ceil_frac(Fraction(err_in))
    eta = _ceil_frac(Fraction(cliff_stage))
    if ei == 0:
        p_acc = _floor_frac(max(Fraction(0, 1), Fraction(1, 1) - eta))
        if p_acc <= 0:
            return Fraction(0, 1), Fraction(1, 1)
        return p_acc, _ceil_frac(min(Fraction(1, 1), _frac_div(eta, p_acc)))

    u_s = _ceil_sqrt_frac(ei)
    tail = sum((Fraction(comb(8, w)) * (u_s ** w) for w in range(2, 9)), Fraction(0, 1))
    amp_ok = (Fraction(1, 1) - ei) ** 4 - tail
    p_acc_ideal = Fraction(0, 1) if amp_ok <= 0 else (amp_ok * amp_ok)
    p_acc_joint = _floor_frac(max(Fraction(0, 1), p_acc_ideal - eta))
    if p_acc_joint <= 0 or p_acc_ideal <= 0:
        return Fraction(0, 1), Fraction(1, 1)

    err_num = (tail * tail) + eta
    err_coh = _ceil_frac(min(Fraction(1, 1), _frac_div(err_num, p_acc_joint)))
    return p_acc_joint, err_coh


def certify_uhr_two_tier_rs_ccz_factory(
    factory_spec: dict[str, Any],
    p_inner_ccz: Fraction | int | str,
    p_tcx_blk: Fraction | int | str,
    *,
    outer_code: dict[str, int],
    k_in: int = 30,
    p_mem_blk: Fraction | int | str = Fraction(0, 1),
    phys_q_per_blk: int | None = None,
    t_tcx: int | None = None,
    t_mem: int | None = None,
    inner_outputs_per_batch: int | None = None,
    strict: bool = True,
) -> dict[str, Any]:
    """Certify Track G2 two-tier RS-CCZ magic factory specialized to an inner UHR block of dimension `k_in`.

    Supports `delivery_mode` in:
      - `"direct_outer_rs"`: outer GRS states directly consumed by transversal outer GRS ALU.
      - `"unpack_to_inner_uhr"`: explicitly pays `3 * k_outer * (p_tcx_blk + p_mem_blk) + eps_unenc`
        unpack/injection cost to transfer outer RS magic into unconcatenated inner UHR blocks.
    """
    from ftqc_codes import quantum_rs as qrs
    from ftqc_compose.tails import SIG, down, up

    _reject_floats(factory_spec, "factory_spec")
    _reject_floats(outer_code, "outer_code")
    _pos_int(k_in, "k_in")

    n_outer = _pos_int(outer_code["n_outer"], "outer_code.n_outer")
    d_outer = _pos_int(outer_code["d_outer"], "outer_code.d_outer")
    k_outer = _pos_int(n_outer - 2 * (d_outer - 1), "outer_code.k_outer")

    scheme = str(factory_spec.get("scheme", "uhr-two-tier-rs-ccz"))
    if scheme not in ("uhr-two-tier-rs-ccz", "two-tier-rs-ccz"):
        raise ValueError(f"C79-INVALID-PATH2-MAGIC: unexpected scheme {scheme!r}")
    if bool(factory_spec.get("same_shot_multi_ccz", False)) or not bool(factory_spec.get("cross_factory_interleaved", True)):
        raise ValueError(
            "C79-SAME-SHOT-CCZ-CORRELATION: 64T->2CCZ inside single [8,1,2]_8 block forbidden; require cross-factory interleaving"
        )

    delivery_mode = str(factory_spec.get("delivery_mode", "direct_outer_rs"))
    if delivery_mode not in ("direct_outer_rs", "unpack_to_inner_uhr"):
        raise ValueError(
            f"UNKNOWN-DELIVERY-MODE: expected 'direct_outer_rs' or 'unpack_to_inner_uhr', got {delivery_mode!r}"
        )

    k_reg = _pos_int(factory_spec.get("K_reg", 0), "uhr_two_tier_rs_ccz.K_reg")
    req_k_reg = k_in * k_outer
    if k_reg < req_k_reg:
        raise ValueError(f"C79-UNDERPROVISIONED-RS-CCZ: K_reg={k_reg} < k_in*k_outer={req_k_reg}")

    l_out = _nonneg_int(factory_spec.get("outer_stages", 1), "outer_stages")
    if l_out > 5:
        raise ValueError(f"outer_stages={l_out} exceeds supported [0, 1, 2, 3, 4, 5]")

    w_inj = _pos_int(factory_spec.get("tier1_injection_weight", d_outer), "tier1_injection_weight")
    if strict and w_inj < d_outer:
        raise ValueError(f"C79-UNDERCOSTED-TIER1-INJECTION: tier1_injection_weight={w_inj} < d_outer={d_outer}")

    p_in = _ceil_frac(min(Fraction(1, 1), _nonneg_rat(p_inner_ccz, "p_inner_ccz")))
    p_tcx = _ceil_frac(_nonneg_rat(p_tcx_blk, "p_tcx_blk"))
    p_mem = _ceil_frac(_nonneg_rat(p_mem_blk, "p_mem_blk"))
    is_zero = p_in == 0 and p_tcx == 0 and p_mem == 0

    in_out_batch = _pos_int(
        inner_outputs_per_batch if inner_outputs_per_batch is not None else factory_spec.get("inner_outputs_per_batch", k_in),
        "inner_outputs_per_batch",
    )
    batches_per_sym = (k_in + in_out_batch - 1) // in_out_batch
    p_in_sym = Fraction(0, 1) if is_zero else min(Fraction(1, 1), Fraction(batches_per_sym, 1) * p_in)

    eps_rs_ec = (
        Fraction(0, 1)
        if is_zero
        else qrs.rs_tier1_space_failure(n_outer, d_outer, p_tcx, noise_model="LS")
    )
    eps_cliff_unit = (
        Fraction(0, 1)
        if is_zero
        else min(
            Fraction(1, 1),
            max(
                _nonneg_rat(factory_spec.get("outer_clifford_error_upper", "0"), "outer_clifford_error_upper"),
                eps_rs_ec,
            ),
        )
    )
    anc_bank_err = Fraction(0, 1) if is_zero else _nonneg_rat(
        factory_spec.get("ancilla_bank_error_upper", "0"),
        "ancilla_bank_error_upper",
    )
    bank_retry_cap = _pos_int(factory_spec.get("bank_retry_cap", 6), "bank_retry_cap")
    bank_p_acc = _nonneg_rat(
        factory_spec.get("bank_accept_prob_lower", "999/1000"),
        "bank_accept_prob_lower",
    )
    if bank_p_acc <= 0 or bank_p_acc > 1:
        raise ValueError("C70-UNCOSTED-CAT-RETRY: bank_accept_prob_lower must lie in (0, 1]")

    p_raw_sym = (
        Fraction(0, 1)
        if is_zero
        else min(
            Fraction(1, 1),
            p_in_sym + Fraction(3 * w_inj, 1) * p_tcx + Fraction(3, 1) * p_mem + Fraction(3, 1) * eps_rs_ec,
        )
    )
    clifford_twirl = bool(factory_spec.get("clifford_twirl", True))
    eps_cliff_stage = min(Fraction(1, 1), Fraction(7, 1) * eps_cliff_unit) if clifford_twirl else eps_cliff_unit

    if l_out == 0:
        p_acc_final = Fraction(1, 1)
        n_banks = 0
        out_err = min(Fraction(1, 1), Fraction(k_outer, 1) * p_raw_sym + eps_cliff_unit)
    else:
        accs: list[Fraction] = []
        if clifford_twirl:
            cur_sym_err = p_raw_sym
            for s_idx in range(1, l_out + 1):
                p_acc_s, cur_sym_err = uhr_rs_stoch_step_exact(cur_sym_err, eps_cliff_stage, k_outer)
                if strict and p_acc_s <= 0:
                    raise ValueError(f"C79-RS8-PACC-ZERO: stage-{s_idx} outer [8,1,2]_8 acceptance <= 0")
                accs.append(p_acc_s)
        else:
            cur_err = min(Fraction(1, 1), Fraction(k_outer, 1) * p_raw_sym)
            for s_idx in range(1, l_out + 1):
                p_acc_s, cur_err = _uhr_rs_coh_step_exact(cur_err, eps_cliff_stage)
                if strict and p_acc_s <= 0:
                    raise ValueError(f"C79-RS8-PACC-ZERO: stage-{s_idx} outer [8,1,2]_8 acceptance <= 0")
                accs.append(p_acc_s)
        p_acc_final = min(accs)
        if strict and (not is_zero) and bank_p_acc > p_acc_final:
            raise ValueError(
                f"C79-OVERSTATED-BANK-PACC: bank_accept_prob_lower={bank_p_acc} > exact p_acc_joint={p_acc_final}"
            )
        n_banks = (8 ** l_out - 1) // 7
        n_lower_cliffs = n_banks - 1
        bank_exhaust_unit = Fraction(0, 1) if is_zero else min(
            Fraction(1, 1),
            (Fraction(1, 1) - bank_p_acc) ** bank_retry_cap,
        )
        eps_bank_unit = min(Fraction(1, 1), anc_bank_err + bank_exhaust_unit)
        lead_err = min(Fraction(1, 1), Fraction(k_outer, 1) * cur_sym_err) if clifford_twirl else cur_err
        out_err = min(
            Fraction(1, 1),
            lead_err + Fraction(n_lower_cliffs, 1) * eps_cliff_stage + Fraction(n_banks, 1) * eps_bank_unit,
        )

    unpack_err = Fraction(0, 1)
    if delivery_mode == "unpack_to_inner_uhr" and not is_zero:
        if "eps_unenc" not in factory_spec:
            raise ValueError(
                "UNCOSTED-UHR-UNPACK: 'unpack_to_inner_uhr' requires explicit non-negative 'eps_unenc'"
            )
        eps_unenc = _nonneg_rat(factory_spec["eps_unenc"], "factory_spec.eps_unenc")
        if strict and eps_unenc < (p_tcx + p_mem):
            raise ValueError(
                f"UNCOSTED-UHR-UNPACK: eps_unenc={eps_unenc} < single-block op floor (p_tcx + p_mem)={p_tcx + p_mem}"
            )
        unpack_err = min(Fraction(1, 1), Fraction(3 * k_outer, 1) * (p_tcx + p_mem) + eps_unenc)
        out_err = min(Fraction(1, 1), out_err + unpack_err)

    # Physical block footprint & window timing must match live UHR parameters (no hardcoded 144/21)
    q_per_blk = _pos_int(
        phys_q_per_blk if phys_q_per_blk is not None else factory_spec.get("phys_q_per_blk", 182),
        "phys_q_per_blk",
    )
    p_in_conc = _pos_int(
        factory_spec.get("inner_parallel_factories", 1 if l_out == 0 else min(8, 8 ** l_out)),
        "uhr_two_tier_rs_ccz.inner_parallel_factories",
    )
    min_outer_triples = 1 if l_out == 0 else (7 * l_out + 1) + bank_retry_cap
    inner_unit_q = _nonneg_int(factory_spec.get("inner_factory_unit_qubits", 0), "inner_factory_unit_qubits")
    min_fac_q = 3 * min_outer_triples * n_outer * q_per_blk + p_in_conc * inner_unit_q
    decl_fac_q = _pos_int(factory_spec.get("unit_qubits", min_fac_q), "uhr_two_tier_rs_ccz.unit_qubits")
    if decl_fac_q < min_fac_q:
        raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: unit_qubits={decl_fac_q} < {min_fac_q}")

    inner_unit_t = _nonneg_int(factory_spec.get("inner_factory_unit_ticks", 0), "inner_factory_unit_ticks")
    t_tcx_use = _pos_int(
        t_tcx if t_tcx is not None else factory_spec.get("t_tcx", 21),
        "t_tcx",
    )
    t_mem_use = _pos_int(
        t_mem if t_mem is not None else factory_spec.get("t_mem", t_tcx_use),
        "t_mem",
    )
    raw_triples = (8 ** l_out) * k_outer
    raw_inner_batches = raw_triples * batches_per_sym
    raw_inner_cycles = (raw_inner_batches + p_in_conc - 1) // p_in_conc
    min_fac_t = max(
        t_mem_use,
        raw_inner_cycles * inner_unit_t
        + ((raw_inner_batches * w_inj * t_tcx_use + p_in_conc - 1) // p_in_conc)
        + n_banks * 2 * t_tcx_use,
    )
    decl_fac_t = _pos_int(factory_spec.get("unit_ticks", min_fac_t), "uhr_two_tier_rs_ccz.unit_ticks")
    if decl_fac_t < min_fac_t:
        raise ValueError(f"FACTORY-LATENCY-MISMATCH: unit_ticks={decl_fac_t} < {min_fac_t}")

    return {
        "schema": "ftqc_uhr_two_tier_factory-1",
        "scheme": scheme,
        "delivery_mode": delivery_mode,
        "k_in": k_in,
        "n_outer": n_outer,
        "k_outer": k_outer,
        "d_outer": d_outer,
        "outer_stages": l_out,
        "K_reg": k_reg,
        "phys_q_per_blk": q_per_blk,
        "t_tcx": t_tcx_use,
        "t_mem": t_mem_use,
        "p_raw_sym_exact": p_raw_sym,
        "p_acc_joint_exact": p_acc_final,
        "unpack_error_exact": unpack_err,
        "output_error_exact": out_err,
        "output_error_upper": "0" if out_err == 0 else str(up(out_err, SIG)),
        "accept_prob_lower": "0" if p_acc_final <= 0 else ("1" if p_acc_final == 1 else str(down(p_acc_final, SIG))),
        "accept_prob_lower_exact": p_acc_final,
        "unit_qubits": decl_fac_q,
        "unit_ticks": decl_fac_t,
        "outputs_per_batch": k_in * k_outer,
        "batches_per_sym": batches_per_sym,
    }
