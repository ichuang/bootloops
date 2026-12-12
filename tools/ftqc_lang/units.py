"""Exact rational and clock/qubit unit system for FTQL (zero floats, zero ast.Div)."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Any, NoReturn

MAX_INT_BITS = 1 << 20        # B = 1,048,576 bits (post-reduction scalar cap)
MAX_STR_LEN = 200_000         # L_str = 200,000 chars
MAX_RAT_STR_LEN = 350_000     # L_rat = 350,000 chars
NOISE_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")
_CHUNK_DIGITS = 9
_CHUNK_BASE = 1_000_000_000
_TEN_POW_CACHE: dict[int, int] = {0: 1, 9: _CHUNK_BASE}


def _pow10(exp: int) -> int:
    if exp < 0:
        raise ValueError(f"negative power of 10: {exp}")
    if exp in _TEN_POW_CACHE:
        return _TEN_POW_CACHE[exp]
    if (exp * 332193) // 100000 > 2 * MAX_INT_BITS + 64:
        raise ValueError(f"SANDBOX-LIMIT: power of 10 exponent {exp} exceeds 2B bits")
    res = 10 ** exp
    if len(_TEN_POW_CACHE) < 128:
        _TEN_POW_CACHE[exp] = res
    return res


def check_int_bits(val: int, label: str = "int", *, cap: int = MAX_INT_BITS) -> int:
    if isinstance(val, bool) or type(val) is not int:
        raise ValueError(f"INVALID-INT: {label}: expected int, got {val!r}")
    if val.bit_length() > cap:
        raise ValueError(f"SANDBOX-LIMIT: {label} bit_length {val.bit_length()} > {cap}")
    return val


def precheck_int_mul(a: int, b: int, label: str = "mul", *, cap: int = MAX_INT_BITS) -> None:
    if a == 0 or b == 0:
        return
    la = abs(a).bit_length()
    lb = abs(b).bit_length()
    if la > cap or lb > cap or (la + lb - 2) >= cap:
        raise ValueError(f"SANDBOX-LIMIT: {label} operand bit_lengths ({la}, {lb}) exceed {cap}")


def precheck_int_pow(base: int, exp: int, label: str = "pow", *, cap: int = MAX_INT_BITS) -> None:
    if isinstance(exp, bool) or type(exp) is not int:
        raise ValueError(f"INVALID-OP: exponent must be int, got {exp!r}")
    if exp < 0:
        raise ValueError(f"SANDBOX-LIMIT: negative exponent {exp} not allowed in {label}")
    ab = abs(base)
    if ab.bit_length() > cap:
        raise ValueError(f"SANDBOX-LIMIT: {label} base bit_length {ab.bit_length()} > {cap}")
    if ab >= 2 and exp > 0:
        if exp > cap or (ab.bit_length() - 1) * exp >= cap:
            raise ValueError(f"SANDBOX-LIMIT: {label} result exceeds {cap} bits")


def _parse_decimal_int_chunked(
    digits: str,
    *,
    max_len: int = MAX_RAT_STR_LEN,
    max_bits: int = MAX_INT_BITS,
    label: str = "int",
) -> int:
    if len(digits) > max_len:
        raise ValueError(f"SANDBOX-LIMIT: {label} string length {len(digits)} > {max_len}")
    if not digits or not digits.isascii() or not digits.isdigit():
        raise ValueError(f"INVALID-RATIONAL: {label}: invalid digits")
    d_nz = digits.lstrip("0")
    if not d_nz:
        return 0
    if len(d_nz) > 1 and ((len(d_nz) - 1) * 332192) // 100000 >= max_bits:
        raise ValueError(f"SANDBOX-LIMIT: {label} exceeds {max_bits} bits")
    acc = 0
    n = len(d_nz)
    pos = 0
    while pos < n:
        end = min(n, pos + _CHUNK_DIGITS)
        chunk = d_nz[pos:end]
        w = end - pos
        base = _CHUNK_BASE if w == _CHUNK_DIGITS else _pow10(w)
        acc = acc * base + int(chunk)
        if acc.bit_length() > max_bits:
            raise ValueError(f"SANDBOX-LIMIT: {label} bit_length {acc.bit_length()} > {max_bits}")
        pos = end
    return acc


def format_int_capped(val: int, *, max_len: int = MAX_STR_LEN, label: str = "int") -> str:
    if isinstance(val, bool) or type(val) is not int:
        raise ValueError(f"INVALID-INT: {label}: expected int, got {val!r}")
    if val == 0:
        return "0"
    neg = val < 0
    u = -val if neg else val
    bits = u.bit_length()
    if bits <= 14000:
        s = ("-" if neg else "") + str(u)
        if len(s) > max_len:
            raise ValueError(f"SANDBOX-LIMIT: str({label}) length {len(s)} > {max_len}")
        return s
    digits_lb = ((bits - 1) * 30102) // 100000 + 1
    if (1 if neg else 0) + digits_lb > max_len:
        raise ValueError(f"SANDBOX-LIMIT: str({label}) length >= {digits_lb} > {max_len}")

    def _fmt_pos(x: int) -> str:
        if x == 0:
            return "0"
        if x.bit_length() <= 14000:
            return str(x)
        half = max(3500, ((x.bit_length() - 1) * 30102) // 200000)
        hi, lo = divmod(x, _pow10(half))
        if hi == 0:
            return _fmt_pos(lo)
        return _fmt_pos(hi) + _fmt_pos(lo).zfill(half)

    s = ("-" if neg else "") + _fmt_pos(u)
    if len(s) > max_len:
        raise ValueError(f"SANDBOX-LIMIT: str({label}) length {len(s)} > {max_len}")
    return s


def format_rat_capped(val: Any, *, max_len: int = MAX_STR_LEN, label: str = "rat") -> str:
    f = exact_fraction(val, label)
    if f == 0:
        return "0"
    ns = format_int_capped(f.numerator, max_len=max_len, label=f"{label}.num")
    if f.denominator == 1:
        return ns
    ds = format_int_capped(f.denominator, max_len=max_len, label=f"{label}.den")
    if len(ns) + 1 + len(ds) > max_len:
        raise ValueError(f"SANDBOX-LIMIT: str({label}) length {len(ns) + 1 + len(ds)} > {max_len}")
    return f"{ns}/{ds}"


def _parse_signed_int_str(raw: str, *, max_bits: int, label: str) -> int:
    s = raw.strip()
    if not s:
        raise ValueError(f"INVALID-RATIONAL: {label}: empty integer string")
    neg = False
    if s[0] == "-":
        neg = True
        s = s[1:]
    elif s[0] == "+":
        s = s[1:]
    v = _parse_decimal_int_chunked(s, max_bits=max_bits, label=label)
    return -v if neg else v


def _parse_fraction_str_safe(raw: str, label: str = "value", *, cap_bits: bool = True) -> Fraction:
    s = raw.strip()
    if not s:
        raise ValueError(f"INVALID-RATIONAL: {label}: empty string")
    if len(s) > MAX_RAT_STR_LEN:
        raise ValueError(f"SANDBOX-LIMIT: {label}: rational string length {len(s)} > {MAX_RAT_STR_LEN}")
    if "e" in s or "E" in s:
        raise ValueError(f"SANDBOX-LIMIT: {label}: scientific notation ('e'/'E') forbidden in rational string")
    if "_" in s:
        raise ValueError(f"INVALID-RATIONAL: {label}: underscores forbidden in rational string")
    bits_cap = MAX_INT_BITS if cap_bits else 2 * MAX_INT_BITS

    if "/" in s:
        parts = s.split("/")
        if len(parts) != 2:
            raise ValueError(f"INVALID-RATIONAL: {label}: malformed fraction {raw!r}")
        num = _parse_signed_int_str(parts[0], max_bits=bits_cap, label=f"{label}.num")
        den = _parse_signed_int_str(parts[1], max_bits=bits_cap, label=f"{label}.den")
        if den == 0:
            raise ValueError(f"INVALID-RATIONAL: {label}: zero denominator")
        f = Fraction(num, den)
    elif "." in s:
        neg = False
        body = s
        if body[0] == "-":
            neg = True
            body = body[1:]
        elif body[0] == "+":
            body = body[1:]
        parts = body.split(".")
        if len(parts) != 2:
            raise ValueError(f"INVALID-RATIONAL: {label}: malformed decimal {raw!r}")
        int_s, frac_s = parts
        if not int_s and not frac_s:
            raise ValueError(f"INVALID-RATIONAL: {label}: malformed decimal {raw!r}")
        if (int_s and (not int_s.isascii() or not int_s.isdigit())) or (
            frac_s and (not frac_s.isascii() or not frac_s.isdigit())
        ):
            raise ValueError(f"INVALID-RATIONAL: {label}: non-digit character in decimal {raw!r}")
        frac_nz = frac_s.rstrip("0")
        int_v = _parse_decimal_int_chunked(int_s, max_bits=2 * MAX_INT_BITS, label=f"{label}.int") if int_s else 0
        if not frac_nz:
            f = Fraction(-int_v if neg else int_v, 1)
        else:
            frac_v = _parse_decimal_int_chunked(frac_nz, max_bits=2 * MAX_INT_BITS, label=f"{label}.frac")
            den = _pow10(len(frac_nz))
            total_num = int_v * den + frac_v
            if total_num.bit_length() > 2 * MAX_INT_BITS + 1:
                raise ValueError(f"SANDBOX-LIMIT: {label} decimal numerator exceeds 2B+1 pre-GCD bits")
            f = Fraction(-total_num if neg else total_num, den)
    else:
        n = _parse_signed_int_str(s, max_bits=bits_cap, label=label)
        f = Fraction(n, 1)

    if cap_bits:
        if abs(f.numerator).bit_length() > MAX_INT_BITS or f.denominator.bit_length() > MAX_INT_BITS:
            raise ValueError(f"SANDBOX-LIMIT: {label} reduced rational exceeds {MAX_INT_BITS} bits")
    return f


def reject_floats(obj: Any, path: str = "ftql") -> None:
    """Reject any IEEE-754 float or complex value recursively."""
    if isinstance(obj, (float, complex)):
        raise ValueError(f"FLOAT-FORBIDDEN: {path}: IEEE-754 float {obj!r} is forbidden")
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            reject_floats(item, f"{path}[{idx}]")


def exact_fraction(val: Any, label: str = "value") -> Fraction:
    """Convert int, Fraction, Rat, or exact decimal/rational string to Fraction without float."""
    if isinstance(val, (float, complex)) or isinstance(val, bool):
        raise ValueError(f"FLOAT-FORBIDDEN: {label}: invalid numeric type {type(val).__name__}")
    if isinstance(val, Rat):
        return val.value
    if isinstance(val, Fraction):
        if abs(val.numerator).bit_length() > MAX_INT_BITS or val.denominator.bit_length() > MAX_INT_BITS:
            raise ValueError(f"SANDBOX-LIMIT: {label} Fraction exceeds {MAX_INT_BITS} bits")
        return val
    if type(val) is int:
        check_int_bits(val, label)
        return Fraction(val, 1)
    if isinstance(val, str):
        return _parse_fraction_str_safe(val, label, cap_bits=True)
    raise ValueError(f"INVALID-RATIONAL: {label}: expected exact int, str, or Rat, got {val!r}")


def rat_str(val: Any) -> str:
    """Serialize an exact rational cleanly as '0', 'n', or 'num/den' without float."""
    f = exact_fraction(val, "rat_str")
    if f == 0:
        return "0"
    ns = format_int_capped(f.numerator, max_len=MAX_RAT_STR_LEN, label="rat_str.num")
    if f.denominator == 1:
        return ns
    ds = format_int_capped(f.denominator, max_len=MAX_RAT_STR_LEN, label="rat_str.den")
    return f"{ns}/{ds}"


def ceil_div(num: int, den: int) -> int:
    """Exact integer ceiling division for positive integer denominator."""
    if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
        raise ValueError("ceil_div requires exact integer arguments")
    check_int_bits(num, "ceil_div.num")
    check_int_bits(den, "ceil_div.den")
    if den <= 0:
        raise ValueError(f"ceil_div requires positive denominator, got {den}")
    res = (num + den - 1) // den
    check_int_bits(res, "ceil_div.result")
    return res


def floor_div(num: int, den: int) -> int:
    """Exact integer floor division."""
    if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
        raise ValueError("floor_div requires exact integer arguments")
    check_int_bits(num, "floor_div.num")
    check_int_bits(den, "floor_div.den")
    if den == 0:
        raise ZeroDivisionError("integer division by zero")
    res = num // den
    check_int_bits(res, "floor_div.result")
    return res


def exact_pos_int(val: Any, label: str = "int") -> int:
    if isinstance(val, bool) or type(val) is not int or val < 1:
        raise ValueError(f"INVALID-INT: {label}: expected integer >= 1, got {val!r}")
    check_int_bits(val, label)
    return val


def exact_nonneg_int(val: Any, label: str = "int") -> int:
    if isinstance(val, bool) or type(val) is not int or val < 0:
        raise ValueError(f"INVALID-INT: {label}: expected integer >= 0, got {val!r}")
    check_int_bits(val, label)
    return val


@dataclass(frozen=True)
class Rat:
    """Exact immutable rational number disallowing `/` operator directly in FTQL."""

    value: Fraction

    def __init__(self, num: Any, den: Any = None):
        if den is None:
            v = exact_fraction(num, "rat")
            if abs(v.numerator).bit_length() > MAX_INT_BITS or v.denominator.bit_length() > MAX_INT_BITS:
                raise ValueError(f"SANDBOX-LIMIT: Rat value exceeds {MAX_INT_BITS} bits")
            object.__setattr__(self, "value", v)
        else:
            if isinstance(num, bool) or isinstance(den, bool) or type(num) is not int or type(den) is not int:
                raise ValueError(f"INVALID-RATIONAL: rat(num, den) requires exact integers, got ({num!r}, {den!r})")
            if den <= 0:
                raise ValueError(f"INVALID-RATIONAL: rat denominator must be > 0, got {den}")
            check_int_bits(num, "rat.num")
            check_int_bits(den, "rat.den")
            v = Fraction(num, den)
            if abs(v.numerator).bit_length() > MAX_INT_BITS or v.denominator.bit_length() > MAX_INT_BITS:
                raise ValueError(f"SANDBOX-LIMIT: Rat value exceeds {MAX_INT_BITS} bits")
            object.__setattr__(self, "value", v)

    def to_json(self) -> str:
        return rat_str(self.value)

    def __str__(self) -> str:
        return format_rat_capped(self.value, max_len=MAX_STR_LEN, label="Rat.__str__")

    def _coerce(self, other: Any) -> Fraction:
        return exact_fraction(other, "Rat operand")

    def _checked_add(self, a: Fraction, b: Fraction) -> Rat:
        p1, q1 = a.numerator, a.denominator
        p2, q2 = b.numerator, b.denominator
        if (abs(p1).bit_length() + q2.bit_length() > 2 * MAX_INT_BITS + 1) or (
            abs(p2).bit_length() + q1.bit_length() > 2 * MAX_INT_BITS + 1
        ):
            raise ValueError("SANDBOX-LIMIT: Rat '+' pre-GCD operand exceeds 2B+1 bits")
        res = a + b
        if abs(res.numerator).bit_length() > MAX_INT_BITS or res.denominator.bit_length() > MAX_INT_BITS:
            raise ValueError(f"SANDBOX-LIMIT: Rat '+' result exceeds {MAX_INT_BITS} bits")
        return Rat(res)

    def _checked_mul(self, a: Fraction, b: Fraction) -> Rat:
        p1, q1 = a.numerator, a.denominator
        p2, q2 = b.numerator, b.denominator
        if p1 == 0 or p2 == 0:
            return Rat(0, 1)
        g1 = math.gcd(abs(p1), q2)
        g2 = math.gcd(abs(p2), q1)
        rp1 = p1 // g1
        rq2 = q2 // g1
        rp2 = p2 // g2
        rq1 = q1 // g2
        precheck_int_mul(rp1, rp2, label="Rat '*' num")
        precheck_int_mul(rq1, rq2, label="Rat '*' den")
        num = rp1 * rp2
        den = rq1 * rq2
        check_int_bits(num, "Rat '*' num")
        check_int_bits(den, "Rat '*' den")
        return Rat(Fraction(num, den))

    def __add__(self, other: Any) -> Rat:
        return self._checked_add(self.value, self._coerce(other))

    def __radd__(self, other: Any) -> Rat:
        return self._checked_add(self._coerce(other), self.value)

    def __sub__(self, other: Any) -> Rat:
        return self._checked_add(self.value, -self._coerce(other))

    def __rsub__(self, other: Any) -> Rat:
        return self._checked_add(self._coerce(other), -self.value)

    def __mul__(self, other: Any) -> Rat:
        return self._checked_mul(self.value, self._coerce(other))

    def __rmul__(self, other: Any) -> Rat:
        return self._checked_mul(self._coerce(other), self.value)

    def __truediv__(self, other: Any) -> Rat:
        raise ValueError("DIV-FORBIDDEN: '/' division on Rat is forbidden; use exact_inv or integer '//'")

    def __rtruediv__(self, other: Any) -> Rat:
        raise ValueError("DIV-FORBIDDEN: '/' division is forbidden")

    def __pow__(self, exp: Any) -> Rat:
        if isinstance(exp, bool) or type(exp) is not int:
            raise ValueError(f"SANDBOX-LIMIT: Rat exponent must be int, got {exp!r}")
        if exp < -1024 or exp > 1024:
            raise ValueError(f"SANDBOX-LIMIT: Rat exponent must be in [-1024, 1024], got {exp}")
        if exp == 0:
            return Rat(1, 1)
        p, q = self.value.numerator, self.value.denominator
        if exp < 0:
            if p == 0:
                raise ZeroDivisionError("0 cannot be raised to a negative power")
            if p < 0:
                p, q = -q, -p
            else:
                p, q = q, p
            e = -exp
        else:
            e = exp
        precheck_int_pow(p, e, label="Rat ** num")
        precheck_int_pow(q, e, label="Rat ** den")
        rn = p ** e
        rd = q ** e
        check_int_bits(rn, "Rat ** num")
        check_int_bits(rd, "Rat ** den")
        return Rat(Fraction(rn, rd))

    def __neg__(self) -> Rat:
        return Rat(-self.value)

    def __pos__(self) -> Rat:
        return self

    def __abs__(self) -> Rat:
        return Rat(abs(self.value))

    def __lt__(self, other: Any) -> bool:
        return self.value < self._coerce(other)

    def __le__(self, other: Any) -> bool:
        return self.value <= self._coerce(other)

    def __gt__(self, other: Any) -> bool:
        return self.value > self._coerce(other)

    def __ge__(self, other: Any) -> bool:
        return self.value >= self._coerce(other)

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, (Ticks, Rounds, Qubits)) or other is None:
            return False
        if isinstance(other, (Rat, Fraction, int)) and not isinstance(other, bool):
            return self.value == self._coerce(other)
        return False

    def __hash__(self) -> int:
        return hash(self.value)

    def __repr__(self) -> str:
        return f"rat({self.value.numerator}, {self.value.denominator})"


@dataclass(frozen=True)
class Ticks:
    """Physical tick duration (`clock_kappa = 1`)."""

    count: int

    def __init__(self, count: Any):
        object.__setattr__(self, "count", exact_nonneg_int(count, "ticks"))

    def __add__(self, other: Any) -> Ticks:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot add Ticks and Rounds without rounds_to_ticks()")
        if isinstance(other, Ticks):
            return Ticks(self.count + other.count)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __sub__(self, other: Any) -> Ticks:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot subtract Rounds from Ticks")
        if isinstance(other, Ticks):
            return Ticks(exact_nonneg_int(self.count - other.count, "ticks_diff"))
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __mul__(self, other: Any) -> Ticks:
        return Ticks(self.count * exact_nonneg_int(other, "ticks scalar"))

    def __rmul__(self, other: Any) -> Ticks:
        return Ticks(exact_nonneg_int(other, "ticks scalar") * self.count)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count < other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count <= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __gt__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count > other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __ge__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks with Rounds")
        if isinstance(other, Ticks):
            return self.count >= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks, got {other!r}")

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, Rounds):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Ticks and Rounds")
        return isinstance(other, Ticks) and self.count == other.count

    def __repr__(self) -> str:
        return f"ticks({self.count})"


@dataclass(frozen=True)
class Rounds:
    """Syndrome/surface code round duration (`default kappa = 6 physical ticks/round`)."""

    count: int
    kappa: int = 6

    def __init__(self, count: Any, kappa: Any = 6):
        object.__setattr__(self, "count", exact_nonneg_int(count, "rounds"))
        object.__setattr__(self, "kappa", exact_pos_int(kappa, "rounds.kappa"))

    def __add__(self, other: Any) -> Rounds:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot add Rounds and Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return Rounds(self.count + other.count, self.kappa)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __sub__(self, other: Any) -> Rounds:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot subtract Ticks from Rounds")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return Rounds(exact_nonneg_int(self.count - other.count, "rounds_diff"), self.kappa)
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __mul__(self, other: Any) -> Rounds:
        return Rounds(self.count * exact_nonneg_int(other, "rounds scalar"), self.kappa)

    def __rmul__(self, other: Any) -> Rounds:
        return Rounds(exact_nonneg_int(other, "rounds scalar") * self.count, self.kappa)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count < other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count <= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __gt__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count > other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __ge__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds with Ticks")
        if isinstance(other, Rounds):
            if other.kappa != self.kappa:
                raise ValueError(f"MIXED-CLOCK-UNIT: mismatched kappa {self.kappa} vs {other.kappa}")
            return self.count >= other.count
        raise ValueError(f"MIXED-CLOCK-UNIT: expected Rounds, got {other!r}")

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, Ticks):
            raise ValueError("MIXED-CLOCK-UNIT: cannot compare Rounds and Ticks")
        return isinstance(other, Rounds) and self.count == other.count and self.kappa == other.kappa

    def __repr__(self) -> str:
        return f"rounds({self.count})" if self.kappa == 6 else f"rounds({self.count}, kappa={self.kappa})"


@dataclass(frozen=True)
class Qubits:
    """Physical qubit count wrapper."""

    count: int

    def __init__(self, count: Any):
        object.__setattr__(self, "count", exact_nonneg_int(count, "qubits"))

    def __add__(self, other: Any) -> Qubits:
        if isinstance(other, Qubits):
            return Qubits(self.count + other.count)
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {other!r}")

    def __mul__(self, other: Any) -> Qubits:
        return Qubits(self.count * exact_nonneg_int(other, "qubits scalar"))

    def __rmul__(self, other: Any) -> Qubits:
        return Qubits(exact_nonneg_int(other, "qubits scalar") * self.count)

    def __lt__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            return self.count < other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {other!r}")

    def __le__(self, other: Any) -> bool:
        if isinstance(other, Qubits):
            return self.count <= other.count
        raise ValueError(f"TYPE-ERROR: expected Qubits, got {other!r}")

    def __repr__(self) -> str:
        return f"qubits({self.count})"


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
        return Ticks(dur.count * use_k)
    raise ValueError(f"MIXED-CLOCK-UNIT: expected Ticks or Rounds, got {dur!r}")


def ticks_to_int(dur: Any) -> int:
    """Extract integer physical ticks; refuses raw unconverted Rounds."""
    if isinstance(dur, Rounds):
        raise ValueError("MIXED-CLOCK-UNIT: expected Ticks, got unconverted Rounds (wrap with rounds_to_ticks())")
    if isinstance(dur, Ticks):
        return dur.count
    if isinstance(dur, int) and not isinstance(dur, bool) and dur >= 0:
        return dur
    raise ValueError(f"INVALID-CLOCK-VALUE: expected Ticks or nonnegative int, got {dur!r}")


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
