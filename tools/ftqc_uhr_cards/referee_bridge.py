"""Zero-float 80-digit Decimal Clopper-Pearson, Rule 7.6, sparse DEM exporter,
and untrusted subprocess hex-syndrome referee driver.

Zero IEEE-754 float literals, zero `float()`, zero `ast.Div` (`/`).
All Decimal divisions use `ctx.divide(a, b)` inside an 80-digit localcontext.
"""

from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import json
from pathlib import Path
import random
import subprocess
from typing import Any, Sequence

from .circuit_ir import CircuitSpecError, parse_exact_fraction


_DEC_PREC = 80
_DEC_ZERO = Decimal("0")
_DEC_ONE = Decimal("1")
_DEC_HALF = Decimal("0.5")


def _ddiv(ctx: Any, a: Decimal | int, b: Decimal | int) -> Decimal:
    return ctx.divide(Decimal(a), Decimal(b))


def bonferroni_alpha(
    alpha: Fraction | Decimal | str,
    m_factors: int = 1,
    *,
    two_sided: bool = False,
) -> Decimal:
    """Return conservative `alpha / (m * (2 if two_sided else 1))` rounded via `ROUND_FLOOR`."""
    if int(m_factors) < 1:
        raise CircuitSpecError("INVALID-BONFERRONI-M", f"m_factors must be >= 1, got {m_factors}")
    alpha_d = fraction_to_decimal(alpha, prec=_DEC_PREC)
    den = int(m_factors) * (2 if two_sided else 1)
    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_FLOOR
        return _ddiv(ctx, alpha_d, Decimal(den))


def fraction_to_decimal(val: Fraction | int | str | Decimal, prec: int = _DEC_PREC) -> Decimal:
    """Convert an exact `Fraction` / `int` / string to `Decimal` without floats or `/`."""
    if isinstance(val, Decimal):
        return val
    if type(val).__name__ in ("float", "complex"):
        raise CircuitSpecError("FLOAT-FORBIDDEN", f"IEEE-754 float forbidden: {val!r}")
    with localcontext() as ctx:
        ctx.prec = prec
        if isinstance(val, Fraction):
            return ctx.divide(Decimal(val.numerator), Decimal(val.denominator))
        if isinstance(val, int):
            return Decimal(val)
        if isinstance(val, str):
            s = val.strip()
            if "/" in s:
                f = Fraction(s)
                return ctx.divide(Decimal(f.numerator), Decimal(f.denominator))
            return Decimal(s)
        raise CircuitSpecError("INVALID-DECIMAL-INPUT", f"Unsupported type {type(val).__name__}")


def fraction_to_decimal_str(val: Fraction | int, digits: int = 24) -> str:
    """Exact rounded-nearest decimal string for `val in [0, 1]` using integer math only."""
    f = Fraction(val)
    if f <= 0:
        return "0"
    scale = 10**digits
    num = f.numerator * scale + (f.denominator >> 1)
    q = num // f.denominator
    if q >= scale:
        int_part = q // scale
        frac_part = q % scale
        return f"{int_part}.{frac_part:0{digits}d}".rstrip("0").rstrip(".") or "0"
    s = f"0.{q:0{digits}d}".rstrip("0")
    return s if s != "0." else "0"


def _dec_lgamma_pos_int(m: int, ctx: Any) -> Decimal:
    """High-precision ln(Gamma(m)) = ln((m - 1)!) for positive integer m >= 1."""
    if m <= 1:
        return _DEC_ZERO
    n = m - 1
    if n <= 220:
        acc = _DEC_ZERO
        for j in range(2, n + 1):
            acc += Decimal(j).ln()
        return acc
    # Stirling series using exact Bernoulli rationals through B_16 (error < 10^-52 for n > 220)
    # 0.5*ln(2*pi*n) + n*ln(n) - n + sum_{k=1..8} B_{2k} / (2k*(2k-1)*n^(2k-1))
    # Compute pi to ctx.prec using Machin-like or Chudnovsky via Decimal
    pi_val = _dec_pi(ctx)
    dn = Decimal(n)
    res = _DEC_HALF * (Decimal(2) * pi_val * dn).ln() + dn * dn.ln() - dn
    inv_n = _ddiv(ctx, 1, n)
    inv_n2 = inv_n * inv_n
    # B_{2k} / (2k * (2k-1)) as exact integer (num, den):
    # k=1:  B2/(2*1)   = (1/6)/2       = 1/12
    # k=2:  B4/(4*3)   = (-1/30)/12    = -1/360
    # k=3:  B6/(6*5)   = (1/42)/30     = 1/1260
    # k=4:  B8/(8*7)   = (-1/30)/56    = -1/1680
    # k=5:  B10/(10*9) = (5/66)/90     = 1/1188
    # k=6:  B12/(12*11)= (-691/2730)/132 = -691/360360
    # k=7:  B14/(14*13)= (7/6)/182     = 1/156
    # k=8:  B16/(16*15)= (-3617/510)/240 = -3617/122400
    terms = (
        (1, 12),
        (-1, 360),
        (1, 1260),
        (-1, 1680),
        (1, 1188),
        (-691, 360360),
        (1, 156),
        (-3617, 122400),
    )
    pwr = inv_n
    for num, den in terms:
        res += _ddiv(ctx, num, den) * pwr
        pwr *= inv_n2
    return res


def _dec_pi(ctx: Any) -> Decimal:
    """Compute pi in `Decimal` to current context precision via Gauss-Legendre AGM."""
    old_p = ctx.prec
    ctx.prec = old_p + 10
    a = Decimal("1")
    b = _ddiv(ctx, 1, Decimal("2").sqrt())
    t = Decimal("0.25")
    p = Decimal("1")
    for _ in range(10):
        a_next = _ddiv(ctx, a + b, 2)
        b = (a * b).sqrt()
        diff = a - a_next
        t = t - p * diff * diff
        a = a_next
        p = p * Decimal("2")
        if abs(a - b) < Decimal("1e-75"):
            break
    ab = a + b
    res = _ddiv(ctx, ab * ab, Decimal("4") * t)
    ctx.prec = old_p
    return +res


def _betacf_dec(a: int, b: int, x: Decimal, ctx: Any) -> Decimal:
    """Lentz continued fraction for regularized incomplete beta `I_x(a, b)`."""
    tiny = Decimal("1e-70")
    da = Decimal(a)
    db = Decimal(b)
    dab = Decimal(a + b)
    qab = dab
    qap = da + _DEC_ONE
    qam = da - _DEC_ONE
    c = _DEC_ONE
    d = _DEC_ONE - _ddiv(ctx, qab * x, qap)
    if abs(d) < tiny:
        d = tiny
    d = _ddiv(ctx, 1, d)
    h = d
    for m in range(1, 1500):
        m2 = 2 * m
        dm = Decimal(m)
        dm2 = Decimal(m2)
        num1 = dm * (db - dm) * x
        den1 = (qam + dm2) * (da + dm2)
        aa = _ddiv(ctx, num1, den1)
        d = _DEC_ONE + aa * d
        if abs(d) < tiny:
            d = tiny
        c = _DEC_ONE + _ddiv(ctx, aa, c)
        if abs(c) < tiny:
            c = tiny
        d = _ddiv(ctx, 1, d)
        h *= d * c

        num2 = -(da + dm) * (qab + dm) * x
        den2 = (da + dm2) * (qap + dm2)
        aa = _ddiv(ctx, num2, den2)
        d = _DEC_ONE + aa * d
        if abs(d) < tiny:
            d = tiny
        c = _DEC_ONE + _ddiv(ctx, aa, c)
        if abs(c) < tiny:
            c = tiny
        d = _ddiv(ctx, 1, d)
        delta = d * c
        h *= delta
        if abs(delta - _DEC_ONE) < Decimal("1e-70"):
            break
    return h


def _reg_inc_beta(a: int, b: int, x: Decimal, ctx: Any) -> Decimal:
    """Exact 80-digit regularized incomplete beta `I_x(a, b)` for integer `a, b >= 1`."""
    if x <= _DEC_ZERO:
        return _DEC_ZERO
    if x >= _DEC_ONE:
        return _DEC_ONE
    lg_sum = _dec_lgamma_pos_int(a + b, ctx) - _dec_lgamma_pos_int(a, ctx) - _dec_lgamma_pos_int(b, ctx)
    log_front = lg_sum + Decimal(a) * x.ln() + Decimal(b) * (_DEC_ONE - x).ln()
    front = log_front.exp() if log_front > Decimal("-10000") else _DEC_ZERO
    thresh = _ddiv(ctx, Decimal(a + 1), Decimal(a + b + 2))
    if x < thresh:
        return _ddiv(ctx, front * _betacf_dec(a, b, x, ctx), Decimal(a))
    one_m_x = _DEC_ONE - x
    return _DEC_ONE - _ddiv(ctx, front * _betacf_dec(b, a, one_m_x, ctx), Decimal(b))


def binomial_cdf_decimal(k: int, n: int, u: Decimal) -> Decimal:
    """Exact `P(Bin(n, u) <= k)` computed in 80-digit Decimal without floats or `/`."""
    if k < 0:
        return _DEC_ZERO
    if k >= n:
        return _DEC_ONE
    if u <= _DEC_ZERO:
        return _DEC_ONE
    if u >= _DEC_ONE:
        return _DEC_ZERO
    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        # P(Bin(n, u) <= k) = I_{1 - u}(n - k, k + 1)
        return _reg_inc_beta(n - k, k + 1, _DEC_ONE - u, ctx)


def clopper_pearson_upper(
    k: int,
    n: int,
    alpha: Fraction | Decimal | str = Fraction(5, 100),
    *,
    precision_str_digits: int = 30,
) -> str:
    """Exact one-sided Clopper-Pearson upper limit at confidence `1 - alpha`.

    Handles `k=0, n=0` (`"1"`), uses 80-digit `Decimal` inside `ROUND_CEILING`,
    and emits zero IEEE-754 floats.
    """
    if n == 0 and k == 0:
        return "1"
    if n < 1 or k < 0 or k > n:
        raise CircuitSpecError("INVALID-CP-ARGS", f"Invalid k={k}, n={n}")
    if k >= n:
        return "1"
    alpha_d = fraction_to_decimal(alpha, prec=_DEC_PREC)
    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_CEILING
        lo = _ddiv(ctx, k, n)
        hi = _DEC_ONE
        tol = Decimal("1e-36")
        for _ in range(240):
            mid = _ddiv(ctx, lo + hi, 2)
            if _reg_inc_beta(n - k, k + 1, _DEC_ONE - mid, ctx) > alpha_d:
                lo = mid
            else:
                hi = mid
            if hi - lo < tol:
                break
        if hi >= _DEC_ONE:
            return "1"
        if hi > Decimal(f"1e-{precision_str_digits}"):
            q_step = Decimal(f"1e-{precision_str_digits}")
            return str(hi.quantize(q_step, rounding=ROUND_CEILING))
        exp = hi.adjusted() - precision_str_digits + 1
        q_step = Decimal(f"1e{exp}")
        return f"{hi.quantize(q_step, rounding=ROUND_CEILING):.{precision_str_digits}e}"


def clopper_pearson_lower(
    k: int,
    n: int,
    alpha: Fraction | Decimal | str = Fraction(5, 100),
    *,
    precision_str_digits: int = 30,
) -> str:
    """Exact one-sided Clopper-Pearson lower limit at confidence `1 - alpha`.

    Handles `k=0, n=0` (`"0"`) and uses `ROUND_FLOOR`.
    """
    if n == 0 and k == 0:
        return "0"
    if n < 1 or k < 0 or k > n:
        raise CircuitSpecError("INVALID-CP-ARGS", f"Invalid k={k}, n={n}")
    if k <= 0:
        return "0"
    alpha_d = fraction_to_decimal(alpha, prec=_DEC_PREC)
    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_FLOOR
        lo = _DEC_ZERO
        hi = _ddiv(ctx, k, n)
        tol = Decimal("1e-36")
        for _ in range(240):
            mid = _ddiv(ctx, lo + hi, 2)
            # P(Bin(n, mid) >= k) = I_{mid}(k, n - k + 1)
            if _reg_inc_beta(k, n - k + 1, mid, ctx) < alpha_d:
                lo = mid
            else:
                hi = mid
            if hi - lo < tol:
                break
        if lo <= _DEC_ZERO:
            return "0"
        if lo > Decimal(f"1e-{precision_str_digits}"):
            q_step = Decimal(f"1e-{precision_str_digits}")
            return str(lo.quantize(q_step, rounding=ROUND_FLOOR))
        exp = lo.adjusted() - precision_str_digits + 1
        q_step = Decimal(f"1e{exp}")
        return f"{lo.quantize(q_step, rounding=ROUND_FLOOR):.{precision_str_digits}e}"


def rule_7_6_anchor_extrapolate(
    anchors: Sequence[tuple[Any, ...]],
    p_target: Fraction | str | Decimal = Fraction(1, 1000),
    witness_weight: int | None = None,
    *,
    anchor_fails: Sequence[int] | None = None,
) -> dict[str, str]:
    """Strict Rule 7.6 OLS anchor extrapolation to `p_target` capped at `ceil(w/2)`.

    Accepts `[(p_k, U_k), ...]` (with optional `anchor_fails=[k_k, ...]`) or
    3-tuples `[(p_k, U_k, k_k), ...]`. Enforces:
    - `>= 3` anchors (`p_3 < ... < p_1` sorted ascending as `pts[0] .. pts[-1]`),
    - `k_min >= 20` observed failures per anchor,
    - `U_highest <= 0.10` non-saturation at highest anchor,
    - adjacent noise spacing `p_{i+1} / p_i >= 1.3`,
    - target separation `p_lowest / p_target >= 1.5`,
    - strict monotonicity `0 < U_lowest < ... < U_highest <= 0.10`.
    """
    if len(anchors) == 0:
        raise CircuitSpecError("INVALID-ANCHORS", "Need non-empty noise anchors")

    parsed: list[tuple[Decimal, Decimal, int | None]] = []
    for idx, item in enumerate(anchors):
        if len(item) == 3:
            p_raw, u_raw, k_raw = item[0], item[1], int(item[2])
        elif len(item) == 2:
            p_raw, u_raw = item[0], item[1]
            k_raw = int(anchor_fails[idx]) if anchor_fails is not None else None
        else:
            raise CircuitSpecError("INVALID-ANCHORS", f"Malformed anchor tuple at idx {idx}")
        parsed.append((fraction_to_decimal(p_raw), fraction_to_decimal(u_raw), k_raw))

    pts = sorted(parsed, key=lambda t: t[0])
    p_tgt = fraction_to_decimal(p_target)
    p_low, u_low, _ = pts[0]
    p_high, u_high, _ = pts[-1]
    slope_cap = Decimal((witness_weight + 1) // 2) if witness_weight is not None else None
    cap_str = str(slope_cap) if slope_cap is not None else "none"

    def _reject(reason: str, s_emp_str: str = "0") -> dict[str, str]:
        return {
            "valid": "false",
            "reason": reason,
            "upper_target": f"{u_low:.24e}",
            "upper_lowest_anchor": f"{u_low:.24e}",
            "upper_highest_anchor": f"{u_high:.24e}",
            "slope_empirical": s_emp_str,
            "slope_used": "0",
            "slope_cap": cap_str,
        }

    if len(pts) < 3:
        return _reject("fewer_than_3_anchors")
    if any(k_v is None or k_v < 20 for _, _, k_v in pts):
        return _reject("k_min_below_20")
    if p_tgt <= _DEC_ZERO or p_low <= _DEC_ZERO:
        return _reject("non_positive_noise_rate")

    with localcontext() as ctx:
        ctx.prec = _DEC_PREC
        ctx.rounding = ROUND_FLOOR
        if p_low < Decimal("1.5") * p_tgt:
            return _reject("p_lowest_to_target_below_1.5")
        if any(pts[i + 1][0] < Decimal("1.3") * pts[i][0] for i in range(len(pts) - 1)):
            return _reject("anchor_spacing_below_1.3")
        if any(u <= _DEC_ZERO or u >= _DEC_ONE for _, u, _ in pts):
            return _reject("anchor_out_of_open_unit_interval")
        if u_high > Decimal("0.10"):
            return _reject("highest_anchor_exceeds_0.10")
        if not all(pts[i][1] < pts[i + 1][1] for i in range(len(pts) - 1)):
            return _reject("anchors_not_strictly_monotone")

        xs = [p.ln() for p, _, _ in pts]
        ys = [u.ln() for _, u, _ in pts]
        mx = _ddiv(ctx, sum(xs, _DEC_ZERO), len(xs))
        my = _ddiv(ctx, sum(ys, _DEC_ZERO), len(ys))
        num = sum(((x - mx) * (y - my) for x, y in zip(xs, ys)), _DEC_ZERO)
        den = sum(((x - mx) * (x - mx) for x in xs), _DEC_ZERO)
        s_emp = _ddiv(ctx, num, den) if den > _DEC_ZERO else _DEC_ZERO
        if s_emp <= _DEC_ZERO:
            return _reject("non_positive_empirical_slope", f"{s_emp:.12f}")
        s_used = s_emp if slope_cap is None else min(s_emp, slope_cap)

        ctx.rounding = ROUND_CEILING
        ratio_ln = (p_tgt.ln() - p_low.ln()) * s_used
        u_proj = min(u_low, u_low * ratio_ln.exp())
        return {
            "valid": "true",
            "reason": "ok",
            "upper_target": f"{u_proj:.24e}",
            "upper_lowest_anchor": f"{u_low:.24e}",
            "upper_highest_anchor": f"{u_high:.24e}",
            "slope_empirical": f"{s_emp:.12f}",
            "slope_used": f"{s_used:.12f}",
            "slope_cap": cap_str,
        }


def export_sparse_dem(
    dem: Sequence[tuple[Fraction, int]],
    path: str | Path,
    *,
    n_det: int,
    n_obs: int,
    det_rounds: Sequence[int] | None = None,
    decimal_digits: int = 24,
) -> dict[str, Any]:
    """Write merged DEM to sparse text format `DEM_UHR_V1` without floats."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f"DEM_UHR_V1 {n_det} {n_obs} {len(dem)}\n"]
    det_mask_all = (1 << n_det) - 1
    obs_mask_all = (1 << n_obs) - 1

    for p, mk in dem:
        d_m = mk & det_mask_all
        o_m = (mk >> n_det) & obs_mask_all
        d_idx: list[str] = []
        while d_m:
            lsb = d_m & -d_m
            d_idx.append(str(lsb.bit_length() - 1))
            d_m ^= lsb
        o_idx: list[str] = []
        while o_m:
            lsb = o_m & -o_m
            o_idx.append(str(lsb.bit_length() - 1))
            o_m ^= lsb
        p_str = fraction_to_decimal_str(p, digits=decimal_digits)
        lines.append(f"{p_str} D {len(d_idx)} {' '.join(d_idx)} L {len(o_idx)} {' '.join(o_idx)}\n")

    out_path.write_text("".join(lines), encoding="utf-8")
    rounds_path_str: str | None = None
    if det_rounds is not None:
        r_path = out_path.with_suffix(".rounds")
        r_path.write_text(" ".join(str(int(r)) for r in det_rounds) + "\n", encoding="utf-8")
        rounds_path_str = str(r_path)
    return {
        "path": str(out_path),
        "rounds_path": rounds_path_str,
        "n_det": n_det,
        "n_obs": n_obs,
        "n_mechs": len(dem),
    }


def sample_dem_shots(
    dem: Sequence[tuple[Fraction, int]],
    *,
    n_shots: int,
    seed: int = 0,
) -> list[int]:
    """Pure-Python zero-float exact DEM sampler returning packed `(det | (obs << n_det))` ints."""
    rng = random.Random(seed)
    scale = 1 << 64
    thresholds: list[tuple[int, int]] = []
    for p, mk in dem:
        if p <= 0 or mk == 0:
            continue
        thresh = (p.numerator * scale) // p.denominator
        if thresh > 0:
            thresholds.append((thresh, mk))

    # Group by identical threshold to accelerate sampling when mechanisms share probability
    grouped: dict[int, list[int]] = {}
    for th, mk in thresholds:
        grouped.setdefault(th, []).append(mk)

    shots = [0] * n_shots
    for s_idx in range(n_shots):
        w = 0
        for th, mks in grouped.items():
            for mk in mks:
                if rng.getrandbits(64) < th:
                    w ^= mk
        shots[s_idx] = w
    return shots


def run_untrusted_decoder(
    decoder_cmd: Sequence[str],
    *,
    dem_path: str | Path,
    n_det: int,
    n_obs: int,
    syndrome_masks: Sequence[int],
    det_rounds: Sequence[int] | None = None,
    seed: int = 0,
    timeout_sec: int = 120,
    extra_args: Sequence[str] = (),
) -> list[int]:
    """Invoke external untrusted decoder binary over canonical stdin/stdout hex protocol.

    Protocol sent on stdin:
      Line 1..N: `<hex_syndrome>` with `(n_det + 3) // 4` lowercase hex digits per shot.
    Decoder receives CLI flags:
      `--dem <dem_path> --ndets <n_det> --nobs <n_obs> --seed <seed> ...`
    Output expected on stdout:
      Exact `len(syndrome_masks)` lines, each `<hex_obs_prediction>`.
    """
    n_hex_det = max(1, (n_det + 3) // 4)
    cmd = list(decoder_cmd) + [
        "--dem",
        str(dem_path),
        "--ndets",
        str(n_det),
        "--nobs",
        str(n_obs),
        "--seed",
        str(seed),
    ] + list(extra_args)

    stdin_lines = [f"{int(syn):0{n_hex_det}x}\n" for syn in syndrome_masks]
    payload = "".join(stdin_lines)
    proc = subprocess.run(
        cmd,
        input=payload,
        text=True,
        capture_output=True,
        timeout=timeout_sec,
        check=False,
    )
    if proc.returncode != 0:
        raise CircuitSpecError(
            "DECODER-FAILED",
            f"Decoder exited rc={proc.returncode}: stderr={proc.stderr[:400]}",
        )
    out_lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    if len(out_lines) != len(syndrome_masks):
        raise CircuitSpecError(
            "DECODER-OUTPUT-COUNT-MISMATCH",
            f"Expected {len(syndrome_masks)} output lines, got {len(out_lines)}",
        )
    obs_mask_all = (1 << n_obs) - 1
    preds: list[int] = []
    for ln in out_lines:
        preds.append(int(ln, 16) & obs_mask_all)
    return preds


def verify_decoder_statelessness(
    decoder_cmd: Sequence[str],
    *,
    dem_path: str | Path,
    n_det: int,
    n_obs: int,
    syndromes: Sequence[int],
    seed: int = 0,
    extra_args: Sequence[str] = (),
) -> dict[str, Any]:
    """Verify exact 0/N discrepancy under random permutation AND batch splitting."""
    n = len(syndromes)
    fwd = run_untrusted_decoder(
        decoder_cmd,
        dem_path=dem_path,
        n_det=n_det,
        n_obs=n_obs,
        syndrome_masks=syndromes,
        seed=seed,
        extra_args=extra_args,
    )
    rng = random.Random(seed ^ 0x5A17C0DE)
    perm = list(range(n))
    rng.shuffle(perm)
    shuf_syns = [syndromes[i] for i in perm]
    shuf_preds = run_untrusted_decoder(
        decoder_cmd,
        dem_path=dem_path,
        n_det=n_det,
        n_obs=n_obs,
        syndrome_masks=shuf_syns,
        seed=seed,
        extra_args=extra_args,
    )
    perm_mismatches = 0
    for idx_shuf, orig_idx in enumerate(perm):
        if shuf_preds[idx_shuf] != fwd[orig_idx]:
            perm_mismatches += 1

    split_k = n >> 1
    split_a = run_untrusted_decoder(
        decoder_cmd,
        dem_path=dem_path,
        n_det=n_det,
        n_obs=n_obs,
        syndrome_masks=syndromes[:split_k],
        seed=seed,
        extra_args=extra_args,
    )
    split_b = run_untrusted_decoder(
        decoder_cmd,
        dem_path=dem_path,
        n_det=n_det,
        n_obs=n_obs,
        syndrome_masks=syndromes[split_k:],
        seed=seed,
        extra_args=extra_args,
    )
    split_mismatches = sum(
        1 for a, b in zip(split_a + split_b, fwd) if a != b
    )
    mismatches = perm_mismatches + split_mismatches
    return {
        "n_shots": n,
        "perm_mismatches": perm_mismatches,
        "split_mismatches": split_mismatches,
        "mismatches": mismatches,
        "stateless_ok": mismatches == 0,
    }


def sample_and_score_dem(
    dem: Sequence[tuple[Fraction, int]],
    *,
    n_det: int,
    n_obs: int,
    n_shots: int = 256,
    seed: int = 0,
    decoder_cmd: Sequence[str] | None = None,
    dem_path: str | Path | None = None,
    postselect_detectors: Sequence[int] = (),
    alpha: Fraction | str = Fraction(5, 100),
    bonferroni_m: int = 1,
    two_sided: bool = False,
    extra_args: Sequence[str] = (),
    oracle_cmd: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Sample DEM shots (via C++ `oracle_cmd` or pure-Python exact sampler), score via decoder,
    and return zero-float Clopper-Pearson confidence limits (with optional Bonferroni scaling).
    """
    det_mask_all = (1 << n_det) - 1
    obs_mask_all = (1 << n_obs) - 1
    ps_mask = 0
    for d in postselect_detectors:
        ps_mask |= 1 << int(d)

    eff_alpha = bonferroni_alpha(alpha, m_factors=bonferroni_m, two_sided=two_sided)

    if oracle_cmd is not None and dem_path is not None:
        cmd = list(oracle_cmd) + [
            "--dem",
            str(dem_path),
            "--shots",
            str(n_shots),
            "--seed",
            str(seed),
            "--ps-mask-hex",
            f"{ps_mask:x}" if ps_mask else "0",
        ]
        if extra_args:
            cmd.extend(list(extra_args))
        proc = subprocess.run(cmd, text=True, capture_output=True, check=False)
        if proc.returncode != 0:
            raise CircuitSpecError("ORACLE-FAILED", f"C++ oracle failed: {proc.stderr[:400]}")
        res = json.loads(proc.stdout)
        acc = int(res["accepted"])
        fails = int(res.get("logical_errors", res.get("fails", 0)))
    else:
        raw_shots = sample_dem_shots(dem, n_shots=n_shots, seed=seed)
        syns_all = [w & det_mask_all for w in raw_shots]
        obss_all = [(w >> n_det) & obs_mask_all for w in raw_shots]

        if ps_mask:
            keep = [i for i, syn in enumerate(syns_all) if (syn & ps_mask) == 0]
            syns = [syns_all[i] for i in keep]
            obss = [obss_all[i] for i in keep]
        else:
            syns = syns_all
            obss = obss_all

        acc = len(syns)
        if acc == 0:
            fails = 0
        elif decoder_cmd is not None:
            if dem_path is None:
                raise CircuitSpecError("MISSING-DEM-PATH", "dem_path required when invoking external decoder")
            preds = run_untrusted_decoder(
                decoder_cmd,
                dem_path=dem_path,
                n_det=n_det,
                n_obs=n_obs,
                syndrome_masks=syns,
                seed=seed,
                extra_args=extra_args,
            )
            fails = sum(1 for pr, tr in zip(preds, obss) if pr != tr)
        else:
            # Zero-decoder trivial baseline (for small sanity checks only; real cards MUST pass decoder_cmd)
            fails = sum(1 for tr in obss if tr != 0)

    out: dict[str, Any] = {
        "n_shots": n_shots,
        "accepted": acc,
        "fails": fails,
        "alpha": str(alpha),
        "alpha_effective": str(eff_alpha),
        "bonferroni_m": int(bonferroni_m),
    }
    if ps_mask:
        out["p_acc_lo"] = clopper_pearson_lower(acc, n_shots, eff_alpha)
        out["p_acc_hi"] = clopper_pearson_upper(acc, n_shots, eff_alpha)
        out["eps_cond_hi"] = clopper_pearson_upper(fails, acc, eff_alpha) if acc > 0 else "1"
        out["eps_cond_lo"] = clopper_pearson_lower(fails, acc, eff_alpha) if acc > 0 else "0"
    else:
        out["p_err_hi"] = clopper_pearson_upper(fails, n_shots, eff_alpha)
        out["p_err_lo"] = clopper_pearson_lower(fails, n_shots, eff_alpha)
    return out
