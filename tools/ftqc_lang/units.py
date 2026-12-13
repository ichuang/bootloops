"""Exact typed quantities, gas/bit-length primitives, and float-free units for FTQL (Layer 1).

Zero IEEE-754 floats; zero `ast.Div` (`/`).
`MAX_INT_BITS` defaults to `None` (`Q2`: no fixed hardcoded bit cap; operand-size
arithmetic gas is the primary resource meter, while `max_int_bits` may be set
explicitly as an optional parameter).
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from fractions import Fraction
import sys
from typing import Any, NoReturn

DEFAULT_MAX_ARITH_GAS = 50_000_000
MAX_ALLOC_WORDS = 2_000_000
MAX_INT_BITS: int | None = None
MAX_STR_LEN = 200_000         # L_str = 200,000 chars
MAX_RAT_STR_LEN = 350_000     # L_rat = 350,000 chars
NOISE_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")
_CHUNK_DIGITS = 9
_CHUNK_BASE = 1_000_000_000
_TEN_POW_CACHE: dict[int, int] = {}

_ACTIVE_MAX_INT_BITS: ContextVar[int | None] = ContextVar("ftql_active_max_int_bits", default=None)
_ACTIVE_GAS_FN: ContextVar[Callable[[int], None] | None] = ContextVar("ftql_active_gas_fn", default=None)
_ACTIVE_ALLOC_WORDS_FN: ContextVar[Callable[[int], None] | None] = ContextVar("ftql_active_alloc_words_fn", default=None)


def beta_int(val: int) -> int:
    """Exact bit-length metric max(1, bit_length(|val|))."""
    av = -val if val < 0 else val
    bl = av.bit_length()
    return bl if bl > 0 else 1


def beta_rat(val: Fraction | Rat) -> int:
    """Exact rational bit-length metric max(beta_int(n), beta_int(d))."""
    f = val.value if isinstance(val, Rat) else val
    bn = beta_int(f.numerator)
    bd = beta_int(f.denominator)
    return bn if bn >= bd else bd


def gamma_1_cost(b: int) -> int:
    """Linear-op arithmetic gas cost 1 + (b // 64)."""
    return 1 + (b // 64)


def gamma_2_cost(b: int) -> int:
    """Quadratic-op arithmetic gas cost 1 + max((b * b) // 4096, b // 64)."""
    q = (b * b) // 4096
    l = b // 64
    return 1 + (q if q >= l else l)


def g_mul_cost(ba: int, bb: int) -> int:
    """Product/div/mod arithmetic gas cost 1 + max((ba * bb) // 4096, max(ba, bb) // 64)."""
    q = (ba * bb) // 4096
    m = (ba if ba >= bb else bb) // 64
    return 1 + (q if q >= m else m)


def decimal_bits_ub(digits: int) -> int:
    """Upper bound 1 + (D * 332193) // 100000 guaranteeing 10**D < 2**b_lit."""
    if digits <= 0:
        return 1
    return 1 + (digits * 332193) // 100000


def digits_lb_from_bits(bits: int) -> int:
    """Lower bound on base-10 digits of |v| >= 2**(bits - 1)."""
    if bits <= 1:
        return 1
    return ((bits - 1) * 30102) // 100000 + 1


def _words_for_int(val: int) -> int:
    return 1 + (beta_int(val) // 64)


def _words_for_rat(val: Fraction | Rat) -> int:
    return 1 + (beta_rat(val) // 64)


def _safe_err_val(val: Any) -> str:
    """Bounded scalar-only value formatter for exceptions (never dumps containers/addresses/giant ints)."""
    if val is None or type(val) is bool:
        return str(val)
    if type(val) is int:
        b = beta_int(val)
        if b <= 256:
            return str(val)
        return f"<int {b} bits>"
    if type(val) is str:
        if len(val) <= 64:
            return repr(val)
        return repr(val[:64]) + "...(truncated)"
    if isinstance(val, Rat):
        n, d = val.value.numerator, val.value.denominator
        if beta_int(n) <= 128 and beta_int(d) <= 128:
            return f"rat({n}, {d})"
        return f"<rat {beta_rat(val)} bits>"
    if isinstance(val, Ticks):
        return f"ticks({_safe_err_val(val.count)})"
    if isinstance(val, Rounds):
        return f"rounds({_safe_err_val(val.count)}, kappa={_safe_err_val(val.kappa)})"
    if isinstance(val, Qubits):
        return f"qubits({_safe_err_val(val.count)})"
    return f"<{type(val).__name__}>"


def _resolve_bit_cap(explicit: int | None) -> int | None:
    if explicit is not None:
        return explicit
    ctx_cap = _ACTIVE_MAX_INT_BITS.get()
    if ctx_cap is not None:
        return ctx_cap
    return MAX_INT_BITS


def _charge_active_gas(cost: int, gas_charge_fn: Callable[[int], None] | None = None) -> None:
    if gas_charge_fn is not None:
        gas_charge_fn(cost)
        return
    fn = _ACTIVE_GAS_FN.get()
    if fn is not None:
        fn(cost)


def _charge_active_alloc_words(words: int, alloc_words_fn: Callable[[int], None] | None = None) -> None:
    if alloc_words_fn is not None:
        alloc_words_fn(words)
        return
    fn = _ACTIVE_ALLOC_WORDS_FN.get()
    if fn is not None:
        fn(words)


@contextmanager
def sandbox_scalar_context(
    *,
    max_int_bits: int | None = None,
    gas_charge_fn: Callable[[int], None] | None = None,
    alloc_words_fn: Callable[[int], None] | None = None,
) -> Iterator[None]:
    """Bind optional per-evaluation max_int_bits, gas, and scalar-word hooks safely via ContextVar."""
    tok_b = _ACTIVE_MAX_INT_BITS.set(max_int_bits)
    tok_g = _ACTIVE_GAS_FN.set(gas_charge_fn)
    tok_w = _ACTIVE_ALLOC_WORDS_FN.set(alloc_words_fn)
    try:
        yield
    finally:
        _ACTIVE_ALLOC_WORDS_FN.reset(tok_w)
        _ACTIVE_GAS_FN.reset(tok_g)
        _ACTIVE_MAX_INT_BITS.reset(tok_b)


@contextmanager
def _unlimited_int_str_digits() -> Iterator[None]:
    """Locally disable CPython 4300-digit cap ONLY after gas and max_str_len validation."""
    old = sys.get_int_max_str_digits()
    if old == 0:
        yield
        return
    sys.set_int_max_str_digits(0)
    try:
        yield
    finally:
        sys.set_int_max_str_digits(old)


def _pow10(
    exp: int,
    *,
    max_int_bits: int | None = None,
    gas_charge_fn: Callable[[int], None] | None = None,
) -> int:
    if exp < 0:
        raise ValueError(f"SANDBOX-FORBIDDEN: negative power of 10: {exp}")
    b10 = decimal_bits_ub(exp)
    cap = _resolve_bit_cap(max_int_bits)
    if cap is not None and b10 > cap:
        raise ValueError(f"SANDBOX-LIMIT: power of 10 exponent {exp} (~{b10} bits) exceeds max_int_bits={cap}")
    _charge_active_gas(gamma_2_cost(b10), gas_charge_fn)
    if exp in _TEN_POW_CACHE:
        return _TEN_POW_CACHE[exp]
    res = 10 ** exp
    if cap is not None and res.bit_length() > cap:
        raise ValueError(f"SANDBOX-LIMIT: 10**{exp} result exceeds {cap} bits")
    if len(_TEN_POW_CACHE) < 128 and b10 <= 131072:
        _TEN_POW_CACHE[exp] = res
    return res


def check_int_bits(
    val: int,
    label: str = "int",
    *,
    cap: int | None = None,
    max_int_bits: int | None = None,
) -> int:
    eff_cap = _resolve_bit_cap(max_int_bits if max_int_bits is not None else cap)
    if eff_cap is not None:
        bl = (-val if val < 0 else val).bit_length()
        if bl > eff_cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} result exceeds {eff_cap} bits (got {bl})")
    return val


def precheck_int_mul(
    a: int,
    b: int,
    label: str = "mul",
    *,
    cap: int | None = None,
    max_int_bits: int | None = None,
) -> None:
    eff_cap = _resolve_bit_cap(max_int_bits if max_int_bits is not None else cap)
    if eff_cap is None:
        return
    la = (-a if a < 0 else a).bit_length()
    lb = (-b if b < 0 else b).bit_length()
    if la > eff_cap or lb > eff_cap:
        raise ValueError(f"SANDBOX-LIMIT: {label} operand bit_lengths ({la}, {lb}) exceed {eff_cap}")


def precheck_int_pow(
    base: int,
    exp: int,
    label: str = "pow",
    *,
    cap: int | None = None,
    max_int_bits: int | None = None,
) -> None:
    if isinstance(exp, bool) or type(exp) is not int:
        raise ValueError(f"INVALID-OP: exponent must be int, got {_safe_err_val(exp)}")
    if exp < 0:
        raise ValueError(f"SANDBOX-FORBIDDEN: negative exponent {exp} not allowed in {label}")
    if exp > 1024:
        raise ValueError(f"SANDBOX-LIMIT: {label} exponent {exp} > 1024")
    ab = -base if base < 0 else base
    eff_cap = _resolve_bit_cap(max_int_bits if max_int_bits is not None else cap)
    if eff_cap is not None:
        bl = ab.bit_length()
        if bl > eff_cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} base bit_length {bl} > {eff_cap}")
        if ab >= 2 and exp > 0 and (bl - 1) * exp >= eff_cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} result exceeds {eff_cap} bits (min_bits={(bl - 1) * exp + 1})")


def _parse_decimal_int_chunked(
    digits: str,
    *,
    max_bits: int | None = None,
    label: str = "int",
    gas_charge_fn: Callable[[int], None] | None = None,
) -> int:
    if not digits:
        return 0
    if not digits.isascii() or not digits.isdigit():
        raise ValueError(f"INVALID-RATIONAL: {label}: invalid decimal digits")
    b_lit = decimal_bits_ub(len(digits))
    cap = _resolve_bit_cap(max_bits)
    if cap is not None:
        if len(digits) == 1:
            if int(digits).bit_length() > cap:
                raise ValueError(f"SANDBOX-LIMIT: {label} integer exceeds {cap} bits")
        elif b_lit > cap and len(digits) * 30102 // 100000 >= cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} integer exceeds {cap} bits")
    _charge_active_gas(gamma_2_cost(b_lit), gas_charge_fn)
    if len(digits) <= 4000:
        acc = int(digits)
    else:
        acc = 0
        for idx in range(0, len(digits), _CHUNK_DIGITS):
            chunk = digits[idx : idx + _CHUNK_DIGITS]
            acc = acc * _pow10(len(chunk), max_int_bits=max_bits, gas_charge_fn=gas_charge_fn) + int(chunk)
    if cap is not None and acc.bit_length() > cap:
        raise ValueError(f"SANDBOX-LIMIT: {label} integer exceeds {cap} bits")
    return acc


def format_int_capped(
    val: int,
    *,
    max_len: int = MAX_STR_LEN,
    label: str = "int",
    gas_charge_fn: Callable[[int], None] | None = None,
) -> str:
    if isinstance(val, bool) or type(val) is not int:
        raise ValueError(f"TYPE-ERROR: {label} expects int, got {type(val).__name__}")
    b = beta_int(val)
    d_lb = digits_lb_from_bits(b)
    if d_lb > max_len:
        raise ValueError(f"SANDBOX-LIMIT: {label} string length >= {d_lb} > {max_len}")
    _charge_active_gas(gamma_2_cost(b), gas_charge_fn)
    with _unlimited_int_str_digits():
        out = str(val)
    if len(out) > max_len:
        raise ValueError(f"SANDBOX-LIMIT: {label} string length {len(out)} > {max_len}")
    return out


def format_rat_capped(
    val: Any,
    *,
    max_len: int = MAX_STR_LEN,
    label: str = "rat",
    precision: int | None = None,
    gas_charge_fn: Callable[[int], None] | None = None,
) -> str:
    f = val.value if isinstance(val, Rat) else exact_fraction(val, label)
    n, d = f.numerator, f.denominator
    b_n = beta_int(n)
    b_d = beta_int(d)
    b_r = b_n if b_n >= b_d else b_d
    if precision is not None:
        if isinstance(precision, bool) or type(precision) is not int or precision < 0 or precision > max_len:
            raise ValueError(f"SANDBOX-LIMIT: {label} invalid decimal precision {_safe_err_val(precision)}")
        scale = _pow10(precision, gas_charge_fn=gas_charge_fn)
        _charge_active_gas(gamma_2_cost(b_r), gas_charge_fn)
        neg = n < 0
        an = -n if neg else n
        scaled = (an * scale + (d // 2)) // d
        if scaled == 0:
            s_raw = "0" * (precision + 1)
        else:
            s_raw = format_int_capped(scaled, max_len=max_len, label=label, gas_charge_fn=gas_charge_fn)
            if len(s_raw) <= precision:
                s_raw = ("0" * (precision + 1 - len(s_raw))) + s_raw
        if precision == 0:
            out = ("-" if neg and scaled != 0 else "") + s_raw
        else:
            head = s_raw[:-precision]
            tail = s_raw[-precision:]
            out = ("-" if neg and scaled != 0 else "") + f"{head}.{tail}"
        if len(out) > max_len:
            raise ValueError(f"SANDBOX-LIMIT: {label} formatted length {len(out)} > {max_len}")
        return out

    d_lb_total = digits_lb_from_bits(b_n) + (0 if d == 1 else 1 + digits_lb_from_bits(b_d))
    if d_lb_total > max_len:
        raise ValueError(f"SANDBOX-LIMIT: {label} string length >= {d_lb_total} > {max_len}")
    _charge_active_gas(gamma_2_cost(b_n) + (0 if d == 1 else gamma_2_cost(b_d)), gas_charge_fn)
    with _unlimited_int_str_digits():
        out = str(n) if d == 1 else f"{n}/{d}"
    if len(out) > max_len:
        raise ValueError(f"SANDBOX-LIMIT: {label} string length {len(out)} > {max_len}")
    return out


def _parse_signed_int_str(
    raw: str,
    *,
    max_bits: int | None = None,
    label: str = "int",
    gas_charge_fn: Callable[[int], None] | None = None,
) -> int:
    s = raw.strip()
    if not s:
        raise ValueError(f"INVALID-RATIONAL: {label}: empty integer string")
    if len(s) > MAX_STR_LEN:
        raise ValueError(f"SANDBOX-LIMIT: {label}: int string length {len(s)} > {MAX_STR_LEN}")
    neg = False
    if s[0] in ("+", "-"):
        neg = s[0] == "-"
        s = s[1:]
    if not s or not s.isascii() or not s.isdigit():
        raise ValueError(f"INVALID-RATIONAL: {label}: invalid int literal")
    v = _parse_decimal_int_chunked(s, max_bits=max_bits, label=label, gas_charge_fn=gas_charge_fn)
    return -v if neg else v


def _parse_fraction_str_safe(
    raw: str,
    label: str = "value",
    *,
    cap_bits: bool = True,
    max_int_bits: int | None = None,
    gas_charge_fn: Callable[[int], None] | None = None,
) -> Fraction:
    s = raw.strip()
    if not s:
        raise ValueError(f"INVALID-RATIONAL: {label}: empty string")
    if len(s) > MAX_RAT_STR_LEN:
        raise ValueError(f"SANDBOX-LIMIT: {label}: rational string length {len(s)} > {MAX_RAT_STR_LEN}")
    if "e" in s or "E" in s:
        raise ValueError(f"SANDBOX-LIMIT: {label}: scientific notation ('e'/'E') forbidden in rational string")
    if "_" in s:
        raise ValueError(f"INVALID-RATIONAL: {label}: underscores forbidden in rational string")
    eff_cap = _resolve_bit_cap(max_int_bits)
    if eff_cap is not None and not cap_bits:
        eff_cap = 2 * eff_cap

    if "/" in s:
        parts = s.split("/")
        if len(parts) != 2:
            raise ValueError(f"INVALID-RATIONAL: {label}: invalid fraction syntax")
        num_s, den_s = parts[0].strip(), parts[1].strip()
        num = _parse_signed_int_str(num_s, max_bits=eff_cap, label=f"{label}.num", gas_charge_fn=gas_charge_fn)
        den = _parse_signed_int_str(den_s, max_bits=eff_cap, label=f"{label}.den", gas_charge_fn=gas_charge_fn)
        if den == 0:
            raise ValueError(f"INVALID-RATIONAL: {label}: division by zero")
        _charge_active_gas(gamma_2_cost(max(beta_int(num), beta_int(den))), gas_charge_fn)
        res = Fraction(num, den)
    elif "." in s:
        neg = False
        body = s
        if body[0] in ("+", "-"):
            neg = body[0] == "-"
            body = body[1:]
        dparts = body.split(".")
        if len(dparts) != 2 or (not dparts[0] and not dparts[1]):
            raise ValueError(f"INVALID-RATIONAL: {label}: invalid decimal syntax")
        int_s, frac_s = dparts[0], dparts[1]
        if (int_s and (not int_s.isascii() or not int_s.isdigit())) or (
            frac_s and (not frac_s.isascii() or not frac_s.isdigit())
        ):
            raise ValueError(f"INVALID-RATIONAL: {label}: invalid decimal digits")
        int_v = _parse_decimal_int_chunked(int_s, max_bits=eff_cap, label=f"{label}.int", gas_charge_fn=gas_charge_fn) if int_s else 0
        frac_nz = frac_s.rstrip("0")
        if not frac_nz:
            res = Fraction(-int_v if neg else int_v, 1)
        else:
            frac_v = _parse_decimal_int_chunked(frac_nz, max_bits=eff_cap, label=f"{label}.frac", gas_charge_fn=gas_charge_fn)
            scale = _pow10(len(frac_nz), max_int_bits=eff_cap, gas_charge_fn=gas_charge_fn)
            total_num = int_v * scale + frac_v
            if neg:
                total_num = -total_num
            _charge_active_gas(gamma_2_cost(max(beta_int(total_num), beta_int(scale))), gas_charge_fn)
            res = Fraction(total_num, scale)
    else:
        iv = _parse_signed_int_str(s, max_bits=eff_cap, label=label, gas_charge_fn=gas_charge_fn)
        res = Fraction(iv, 1)

    if eff_cap is not None:
        if beta_rat(res) > eff_cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} rational exceeds {eff_cap} bits")
    return res


def reject_floats(obj: Any, path: str = "ftql") -> None:
    """Recursively refuse any IEEE-754 float or complex value."""
    if isinstance(obj, (float, complex)):
        raise ValueError(f"FLOAT-FORBIDDEN: {path}: IEEE-754 float {obj!r} is forbidden in FTQL")
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            reject_floats(v, f"{path}[{i}]")


def exact_fraction(
    val: Any,
    label: str = "value",
    *,
    max_int_bits: int | None = None,
    gas_charge_fn: Callable[[int], None] | None = None,
) -> Fraction:
    """Convert int/str/Fraction/Rat cleanly without touching IEEE-754 floats."""
    if isinstance(val, (float, complex, bool)):
        raise ValueError(f"FLOAT-FORBIDDEN: {label}: expected exact rational, got {type(val).__name__} {_safe_err_val(val)}")
    cap = _resolve_bit_cap(max_int_bits)
    if isinstance(val, Rat):
        if cap is not None and beta_rat(val.value) > cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} Rat exceeds {cap} bits")
        return val.value
    if isinstance(val, Fraction):
        if cap is not None and beta_rat(val) > cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} Fraction exceeds {cap} bits")
        return val
    if type(val) is int:
        check_int_bits(val, label, max_int_bits=cap)
        return Fraction(val, 1)
    if isinstance(val, str):
        return _parse_fraction_str_safe(val, label, cap_bits=True, max_int_bits=cap, gas_charge_fn=gas_charge_fn)
    raise ValueError(f"INVALID-RATIONAL: {label}: expected exact int, str, or Rat, got {_safe_err_val(val)}")


def rat_str(val: Any) -> str:
    """Serialize an exact rational cleanly as '0', 'n', or 'num/den' without float."""
    f = val.value if isinstance(val, Rat) else exact_fraction(val, "rat_str")
    with _unlimited_int_str_digits():
        if f.denominator == 1:
            return str(f.numerator)
        return f"{f.numerator}/{f.denominator}"


def ceil_div(num: int, den: int) -> int:
    """Exact integer ceiling division without `/` (`ast.Div`) or floats."""
    if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
        raise ValueError(f"INVALID-OP: ceil_div expects integers, got ({_safe_err_val(num)}, {_safe_err_val(den)})")
    if den <= 0:
        raise ValueError(f"INVALID-OP: ceil_div denominator must be positive, got {_safe_err_val(den)}")
    check_int_bits(num, "ceil_div.num")
    check_int_bits(den, "ceil_div.den")
    _charge_active_gas(g_mul_cost(beta_int(num), beta_int(den)))
    res = -((-num) // den)
    check_int_bits(res, "ceil_div.res")
    _charge_active_alloc_words(_words_for_int(res))
    return res


def floor_div(num: int, den: int) -> int:
    """Exact integer floor division without `/` (`ast.Div`) or floats."""
    if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
        raise ValueError(f"INVALID-OP: floor_div expects integers, got ({_safe_err_val(num)}, {_safe_err_val(den)})")
    if den == 0:
        raise ValueError("INVALID-OP: floor_div division by zero")
    check_int_bits(num, "floor_div.num")
    check_int_bits(den, "floor_div.den")
    _charge_active_gas(g_mul_cost(beta_int(num), beta_int(den)))
    res = num // den
    check_int_bits(res, "floor_div.res")
    _charge_active_alloc_words(_words_for_int(res))
    return res


def exact_pos_int(val: Any, label: str = "int") -> int:
    if isinstance(val, bool) or type(val) is not int or val <= 0:
        raise ValueError(f"INVALID-INT: {label}: expected positive integer, got {_safe_err_val(val)}")
    return check_int_bits(val, label)


def exact_nonneg_int(val: Any, label: str = "int") -> int:
    if isinstance(val, bool) or type(val) is not int or val < 0:
        raise ValueError(f"INVALID-INT: {label}: expected nonnegative integer, got {_safe_err_val(val)}")
    return check_int_bits(val, label)


@dataclass(frozen=True)
class Rat:
    """Exact rational number wrapper supporting +, -, *, comparisons, and bounded integer powers."""

    value: Fraction

    def __init__(self, num: Any, den: Any = None):
        if den is None:
            v = exact_fraction(num, "Rat")
        elif isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
            raise ValueError(f"INVALID-RATIONAL: rat(n, d) expects integer arguments, got ({_safe_err_val(num)}, {_safe_err_val(den)})")
        elif den == 0:
            raise ValueError("INVALID-RATIONAL: zero denominator")
        else:
            check_int_bits(num, "Rat.num")
            check_int_bits(den, "Rat.den")
            _charge_active_gas(gamma_2_cost(max(beta_int(num), beta_int(den))))
            v = Fraction(num, den)
            cap = _resolve_bit_cap(None)
            if cap is not None and beta_rat(v) > cap:
                raise ValueError(f"SANDBOX-LIMIT: Rat value exceeds {cap} bits")
        _charge_active_alloc_words(_words_for_rat(v))
        object.__setattr__(self, "value", v)

    @staticmethod
    def _coerce_other(other: Any) -> Fraction:
        if isinstance(other, Rat):
            return other.value
        if type(other) is int:
            check_int_bits(other, "Rat.other")
            return Fraction(other, 1)
        if isinstance(other, Fraction):
            cap = _resolve_bit_cap(None)
            if cap is not None and beta_rat(other) > cap:
                raise ValueError(f"SANDBOX-LIMIT: Rat value exceeds {cap} bits")
            return other
        raise ValueError(f"TYPE-ERROR: expected Rat or int, got {type(other).__name__}")

    def _binary_op(self, other: Any, op: str) -> Rat:
        ov = self._coerce_other(other)
        b_max = max(beta_rat(self.value), beta_rat(ov))
        _charge_active_gas(gamma_2_cost(b_max))
        if op == "+":
            res = self.value + ov
        elif op == "-":
            res = self.value - ov
        elif op == "r-":
            res = ov - self.value
        elif op == "*":
            res = self.value * ov
        else:
            raise ValueError(f"INVALID-OP: unknown Rat op {op!r}")
        cap = _resolve_bit_cap(None)
        if cap is not None and beta_rat(res) > cap:
            raise ValueError(f"SANDBOX-LIMIT: Rat '{op}' result exceeds {cap} bits")
        return Rat(res)

    def __add__(self, other: Any) -> Rat:
        return self._binary_op(other, "+")

    def __radd__(self, other: Any) -> Rat:
        return self._binary_op(other, "+")

    def __sub__(self, other: Any) -> Rat:
        return self._binary_op(other, "-")

    def __rsub__(self, other: Any) -> Rat:
        return self._binary_op(other, "r-")

    def __mul__(self, other: Any) -> Rat:
        return self._binary_op(other, "*")

    def __rmul__(self, other: Any) -> Rat:
        return self._binary_op(other, "*")

    def __neg__(self) -> Rat:
        _charge_active_gas(gamma_1_cost(beta_rat(self.value)))
        return Rat(-self.value)

    def __abs__(self) -> Rat:
        _charge_active_gas(gamma_1_cost(beta_rat(self.value)))
        return Rat(abs(self.value))

    def __truediv__(self, other: Any) -> Rat:
        raise ValueError("DIV-FORBIDDEN: '/' division is forbidden (use rat(num, den) for exact rationals)")

    def __rtruediv__(self, other: Any) -> Rat:
        raise ValueError("DIV-FORBIDDEN: '/' division is forbidden")

    def __pow__(self, exp: Any) -> Rat:
        if isinstance(exp, bool) or type(exp) is not int:
            raise ValueError(f"SANDBOX-LIMIT: Rat exponent must be int, got {_safe_err_val(exp)}")
        if exp < -1024 or exp > 1024:
            raise ValueError(f"SANDBOX-LIMIT: Rat exponent must be in [-1024, 1024], got {exp}")
        if exp == 0:
            _charge_active_gas(1)
            return Rat(1, 1)
        p, q = self.value.numerator, self.value.denominator
        if exp < 0 and p == 0:
            raise ValueError("INVALID-OP: zero raised to negative power")
        e_abs = -exp if exp < 0 else exp
        b_in = beta_rat(self.value)
        b_ub = e_abs * b_in
        cap = _resolve_bit_cap(None)
        if cap is not None and b_in >= 2 and (b_in - 1) * e_abs >= cap:
            raise ValueError(f"SANDBOX-LIMIT: Rat '**' result exceeds {cap} bits")
        _charge_active_gas(gamma_2_cost(b_ub))
        res_f = Fraction(p ** exp, q ** exp) if exp > 0 else Fraction(q ** e_abs, p ** e_abs)
        if cap is not None and beta_rat(res_f) > cap:
            raise ValueError(f"SANDBOX-LIMIT: Rat '**' result exceeds {cap} bits")
        return Rat(res_f)

    def _cmp_other(self, other: Any) -> Fraction:
        ov = self._coerce_other(other)
        _charge_active_gas(gamma_2_cost(max(beta_rat(self.value), beta_rat(ov))))
        return ov

    def __lt__(self, other: Any) -> bool:
        return self.value < self._cmp_other(other)

    def __le__(self, other: Any) -> bool:
        return self.value <= self._cmp_other(other)

    def __gt__(self, other: Any) -> bool:
        return self.value > self._cmp_other(other)

    def __ge__(self, other: Any) -> bool:
        return self.value >= self._cmp_other(other)

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, (Rat, Fraction)) or type(other) is int:
            ov = self._coerce_other(other)
            _charge_active_gas(gamma_2_cost(max(beta_rat(self.value), beta_rat(ov))))
            return self.value == ov
        return False

    def __hash__(self) -> int:
        return hash(self.value)

    def __repr__(self) -> str:
        return format_rat_capped(self)

    def __str__(self) -> str:
        return format_rat_capped(self)


@dataclass(frozen=True)
class Ticks:
    """Physical tick duration (`clock_kappa = 1`)."""

    count: int

    def __init__(self, count: Any):
        c = exact_nonneg_int(count, "ticks")
        _charge_active_alloc_words(_words_for_int(c))
        object.__setattr__(self, "count", c)

    def __add__(self, other: Any) -> Ticks:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot add Ticks and Rounds without rounds_to_ticks()")
        if isinstance(other, Ticks):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return Ticks(self.count + other.count)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {_safe_err_val(other)}")

    def __sub__(self, other: Any) -> Ticks:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot subtract Rounds from Ticks")
        if isinstance(other, Ticks):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return Ticks(exact_nonneg_int(self.count - other.count, "ticks_diff"))
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {_safe_err_val(other)}")

    def __mul__(self, other: Any) -> Ticks:
        k = exact_nonneg_int(other, "ticks scalar")
        precheck_int_mul(self.count, k, label="ticks *")
        _charge_active_gas(g_mul_cost(beta_int(self.count), beta_int(k)))
        return Ticks(self.count * k)

    def __rmul__(self, other: Any) -> Ticks:
        k = exact_nonneg_int(other, "ticks scalar")
        precheck_int_mul(k, self.count, label="ticks *")
        _charge_active_gas(g_mul_cost(beta_int(k), beta_int(self.count)))
        return Ticks(k * self.count)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count < other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {_safe_err_val(other)}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count <= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {_safe_err_val(other)}")

    def __gt__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count > other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {_safe_err_val(other)}")

    def __ge__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count >= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {_safe_err_val(other)}")

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks and Rounds")
        if isinstance(other, Ticks):
            _charge_active_gas(gamma_1_cost(min(beta_int(self.count), beta_int(other.count))))
            return self.count == other.count
        return False

    def __repr__(self) -> str:
        return f"ticks({_safe_err_val(self.count)})"


@dataclass(frozen=True)
class Rounds:
    """Syndrome/surface code round duration (`default kappa = 6 physical ticks/round`)."""

    count: int
    kappa: int = 6

    def __init__(self, count: Any, kappa: Any = 6):
        c = exact_nonneg_int(count, "rounds")
        kp = exact_pos_int(kappa, "rounds.kappa")
        _charge_active_alloc_words(_words_for_int(c) + _words_for_int(kp))
        object.__setattr__(self, "count", c)
        object.__setattr__(self, "kappa", kp)

    def __add__(self, other: Any) -> Rounds:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot add Rounds and Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return Rounds(self.count + other.count, self.kappa)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {_safe_err_val(other)}")

    def __sub__(self, other: Any) -> Rounds:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot subtract Ticks from Rounds")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return Rounds(exact_nonneg_int(self.count - other.count, "rounds_diff"), self.kappa)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {_safe_err_val(other)}")

    def __mul__(self, other: Any) -> Rounds:
        k = exact_nonneg_int(other, "rounds scalar")
        precheck_int_mul(self.count, k, label="rounds *")
        _charge_active_gas(g_mul_cost(beta_int(self.count), beta_int(k)))
        return Rounds(self.count * k, self.kappa)

    def __rmul__(self, other: Any) -> Rounds:
        k = exact_nonneg_int(other, "rounds scalar")
        precheck_int_mul(k, self.count, label="rounds *")
        _charge_active_gas(g_mul_cost(beta_int(k), beta_int(self.count)))
        return Rounds(k * self.count, self.kappa)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count < other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {_safe_err_val(other)}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count <= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {_safe_err_val(other)}")

    def __gt__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count > other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {_safe_err_val(other)}")

    def __ge__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count >= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {_safe_err_val(other)}")

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds and Ticks")
        if isinstance(other, Rounds):
            _charge_active_gas(gamma_1_cost(min(beta_int(self.count), beta_int(other.count))))
            return self.count == other.count and self.kappa == other.kappa
        return False

    def __repr__(self) -> str:
        c_s = _safe_err_val(self.count)
        return f"rounds({c_s})" if self.kappa == 6 else f"rounds({c_s}, kappa={_safe_err_val(self.kappa)})"


@dataclass(frozen=True)
class Qubits:
    """Physical qubit count wrapper."""

    count: int

    def __init__(self, count: Any):
        c = exact_nonneg_int(count, "qubits")
        _charge_active_alloc_words(_words_for_int(c))
        object.__setattr__(self, "count", c)

    def __add__(self, other: Any) -> Qubits:
        if isinstance(other, Qubits):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return Qubits(self.count + other.count)
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {_safe_err_val(other)}")

    def __mul__(self, other: Any) -> Qubits:
        k = exact_nonneg_int(other, "qubits scalar")
        precheck_int_mul(self.count, k, label="qubits *")
        _charge_active_gas(g_mul_cost(beta_int(self.count), beta_int(k)))
        return Qubits(self.count * k)

    def __rmul__(self, other: Any) -> Qubits:
        k = exact_nonneg_int(other, "qubits scalar")
        precheck_int_mul(k, self.count, label="qubits *")
        _charge_active_gas(g_mul_cost(beta_int(k), beta_int(self.count)))
        return Qubits(k * self.count)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count < other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {_safe_err_val(other)}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count <= other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {_safe_err_val(other)}")

    def __gt__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count > other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {_safe_err_val(other)}")

    def __ge__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            _charge_active_gas(gamma_1_cost(max(beta_int(self.count), beta_int(other.count))))
            return self.count >= other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {_safe_err_val(other)}")

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            _charge_active_gas(gamma_1_cost(min(beta_int(self.count), beta_int(other.count))))
            return self.count == other.count
        return False

    def __repr__(self) -> str:
        return f"qubits({_safe_err_val(self.count)})"


def rat(num: Any, den: Any = None) -> Rat:
    return Rat(num, den)


def ticks(n: Any) -> Ticks:
    return Ticks(n)


def rounds(r: Any, kappa: Any = 6) -> Rounds:
    return Rounds(r, kappa=kappa)


def qubits(q: Any) -> Qubits:
    return Qubits(q)


def rounds_to_ticks(dur: Any, kappa: Any = None) -> Ticks:
    """Explicitly convert Rounds (or Ticks) to physical Ticks."""
    if isinstance(dur, Ticks):
        return dur
    if isinstance(dur, Rounds):
        use_k = dur.kappa if kappa is None else exact_pos_int(kappa, "kappa")
        precheck_int_mul(dur.count, use_k, label="rounds_to_ticks")
        _charge_active_gas(g_mul_cost(beta_int(dur.count), beta_int(use_k)))
        return Ticks(dur.count * use_k)
    raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks or Rounds, got {_safe_err_val(dur)}")


def ticks_to_int(dur: Any) -> int:
    """Extract integer physical ticks; refuses raw unconverted Rounds."""
    if isinstance(dur, Rounds):
        raise ValueError("MIXED-CLOCK-UNIT: expected Ticks, got unconverted Rounds (wrap with rounds_to_ticks())")
    if isinstance(dur, Ticks):
        return dur.count
    if isinstance(dur, int) and not isinstance(dur, bool) and dur >= 0:
        return dur
    raise ValueError(f"INVALID-CLOCK-VALUE: expected Ticks or nonnegative int, got {_safe_err_val(dur)}")


def rounds_to_int(dur: Any) -> int:
    """Extract integer code rounds; refuses Ticks."""
    if isinstance(dur, Ticks):
        raise ValueError("MIXED-CLOCK-UNIT: expected Rounds, got Ticks")
    if isinstance(dur, Rounds):
        return dur.count
    if isinstance(dur, int) and not isinstance(dur, bool) and dur >= 0:
        return dur
    raise ValueError(f"INVALID-CLOCK-VALUE: expected Rounds or nonnegative int, got {dur!r}")


def qubits_to_int(val: Any) -> int:
    if isinstance(val, Qubits):
        return val.count
    if isinstance(val, int) and not isinstance(val, bool) and val >= 0:
        return val
    raise ValueError(f"INVALID-QUBITS-VALUE: expected Qubits or nonnegative int, got {val!r}")


def raise_refusal(
    code: str,
    message: str,
    *,
    explanation: dict[str, Any] | None = None,
) -> NoReturn:
    """Raise ValueError annotated with machine-readable refusal code & zero-float explanation."""
    exc = ValueError(message)
    setattr(exc, "refusal_code", str(code))
    if explanation is not None:
        reject_floats(explanation, f"refusal.{code}")
        setattr(exc, "explanation", explanation)
    else:
        setattr(exc, "explanation", None)
    raise exc
