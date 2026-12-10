"""Exact zero-float cyclotomic ring Z[omega_{2^p}] and outward-rounded rational arithmetic.

All computations use arbitrary-precision Python ints, Fractions, and Decimals.
Zero IEEE-754 float literals, float()/complex() calls, or ast.Div operators.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from typing import Any, Iterable, Sequence

DEFAULT_SIG = 50


def parse_exact_fraction(value: int | str | Fraction) -> Fraction:
    """Parse an int, rational string ('a/b' or decimal), or Fraction without float."""
    if isinstance(value, Fraction):
        return value
    if type(value) is int:
        return Fraction(value, 1)
    if isinstance(value, str):
        s = value.strip()
        if not s:
            raise ValueError("Empty rational string")
        if "/" in s:
            num_s, den_s = s.split("/", 1)
            return Fraction(int(num_s.strip()), int(den_s.strip()))
        return Fraction(Decimal(s))
    raise TypeError(f"Unsupported or float type rejected by zero-float gate: {type(value)!r}")


def frac_div(num: Fraction | int, den: Fraction | int) -> Fraction:
    """Exact rational quotient without `/` operator."""
    nf = parse_exact_fraction(num)
    df = parse_exact_fraction(den)
    if df == 0:
        raise ZeroDivisionError("Division by zero")
    return nf * Fraction(df.denominator, df.numerator)


def _fraction_to_decimal_exact_bound(x: Fraction, sig: int, rounding: str) -> Decimal:
    if sig < 1:
        raise ValueError("sig must be >= 1")
    if x == 0:
        return Decimal(0)
    ctx = Context(prec=sig, rounding=rounding)
    guard = Context(prec=sig + 24, rounding=rounding)
    approx = guard.divide(Decimal(x.numerator), Decimal(x.denominator))
    return ctx.plus(approx)


def round_up_decimal(x: Fraction | int, sig: int = DEFAULT_SIG) -> Decimal:
    return _fraction_to_decimal_exact_bound(parse_exact_fraction(x), sig, ROUND_CEILING)


def round_down_decimal(x: Fraction | int, sig: int = DEFAULT_SIG) -> Decimal:
    return _fraction_to_decimal_exact_bound(parse_exact_fraction(x), sig, ROUND_FLOOR)


def round_up_str(x: Fraction | int, sig: int = DEFAULT_SIG) -> str:
    fx = parse_exact_fraction(x)
    return format(round_up_decimal(fx, sig), "f" if fx == 0 else "g")


def round_down_str(x: Fraction | int, sig: int = DEFAULT_SIG) -> str:
    fx = parse_exact_fraction(x)
    return format(round_down_decimal(fx, sig), "f" if fx == 0 else "g")


@dataclass(frozen=True)
class ZOmegaPow2:
    """Exact element of Z[omega_m] where m = 2^p >= 4, omega_m = exp(2*pi*i / m).

    Because Phi_m(x) = x^{m//2} + 1 is irreducible over Q, {1, omega_m, ..., omega_m^{m//2 - 1}}
    is an integral Z-basis of rank half_m = m // 2.
    """

    m: int
    coeffs: tuple[int, ...]

    def __post_init__(self) -> None:
        if type(self.m) is not int or self.m < 4 or (self.m & (self.m - 1)) != 0:
            raise ValueError(f"m must be a power of two >= 4, got {self.m!r}")
        half = self.m >> 1
        if len(self.coeffs) != half:
            raise ValueError(f"Expected {half} coeffs for Z[omega_{self.m}], got {len(self.coeffs)}")
        for c in self.coeffs:
            if type(c) is not int:
                raise TypeError(f"Cyclotomic coefficients must be exact int, got {type(c)!r}")

    @property
    def half(self) -> int:
        return self.m >> 1

    @classmethod
    def zero(cls, m: int) -> ZOmegaPow2:
        return cls(m, (0,) * (m >> 1))

    @classmethod
    def one(cls, m: int) -> ZOmegaPow2:
        c = [0] * (m >> 1)
        c[0] = 1
        return cls(m, tuple(c))

    @classmethod
    def from_int(cls, m: int, val: int) -> ZOmegaPow2:
        if type(val) is not int:
            raise TypeError("Expected int")
        c = [0] * (m >> 1)
        c[0] = val
        return cls(m, tuple(c))

    @classmethod
    def omega_pow(cls, m: int, k: int) -> ZOmegaPow2:
        """Return omega_m^k in canonical Z-basis."""
        half = m >> 1
        r = k % m
        c = [0] * half
        if r < half:
            c[r] = 1
        else:
            c[r - half] = -1
        return cls(m, tuple(c))

    @classmethod
    def sqrt2(cls, m: int) -> ZOmegaPow2:
        """Return sqrt(2) = omega_8 - omega_8^3 inside Z[omega_m] (requires m >= 8)."""
        if m < 8:
            raise ValueError("sqrt(2) requires m >= 8")
        step = m >> 3
        return cls.omega_pow(m, step) - cls.omega_pow(m, 3 * step)

    def is_zero(self) -> bool:
        return all(c == 0 for c in self.coeffs)

    def __neg__(self) -> ZOmegaPow2:
        return ZOmegaPow2(self.m, tuple(-c for c in self.coeffs))

    def __add__(self, other: ZOmegaPow2 | int) -> ZOmegaPow2:
        if type(other) is int:
            return self + ZOmegaPow2.from_int(self.m, other)
        if isinstance(other, ZOmegaPow2):
            if other.m != self.m:
                raise ValueError(f"Mismatched cyclotomic orders {self.m} vs {other.m}")
            return ZOmegaPow2(self.m, tuple(a + b for a, b in zip(self.coeffs, other.coeffs)))
        return NotImplemented

    def __radd__(self, other: int) -> ZOmegaPow2:
        return self.__add__(other)

    def __sub__(self, other: ZOmegaPow2 | int) -> ZOmegaPow2:
        if type(other) is int:
            return self - ZOmegaPow2.from_int(self.m, other)
        if isinstance(other, ZOmegaPow2):
            if other.m != self.m:
                raise ValueError(f"Mismatched cyclotomic orders {self.m} vs {other.m}")
            return ZOmegaPow2(self.m, tuple(a - b for a, b in zip(self.coeffs, other.coeffs)))
        return NotImplemented

    def __mul__(self, other: ZOmegaPow2 | int) -> ZOmegaPow2:
        if type(other) is int:
            return ZOmegaPow2(self.m, tuple(c * other for c in self.coeffs))
        if isinstance(other, ZOmegaPow2):
            if other.m != self.m:
                raise ValueError(f"Mismatched cyclotomic orders {self.m} vs {other.m}")
            half = self.half
            out = [0] * half
            for i, a in enumerate(self.coeffs):
                if a == 0:
                    continue
                for j, b in enumerate(other.coeffs):
                    if b == 0:
                        continue
                    idx = i + j
                    if idx < half:
                        out[idx] += a * b
                    else:
                        out[idx - half] -= a * b
            return ZOmegaPow2(self.m, tuple(out))
        return NotImplemented

    def __rmul__(self, other: int) -> ZOmegaPow2:
        return self.__mul__(other)

    def conj(self) -> ZOmegaPow2:
        """Complex conjugate: omega_m^j -> omega_m^{-j} = -omega_m^{half - j} for j > 0."""
        half = self.half
        out = [self.coeffs[0]] + [0] * (half - 1)
        for j in range(1, half):
            c = self.coeffs[j]
            if c:
                out[half - j] -= c
        return ZOmegaPow2(self.m, tuple(out))

    def abs_sq(self) -> ZOmegaPow2:
        return self * self.conj()

    def exact_int_if_rational(self) -> int | None:
        if all(c == 0 for c in self.coeffs[1:]):
            return self.coeffs[0]
        return None

    def exact_norm_sq_q(self) -> Fraction | None:
        """Return |z|^2 as exact Fraction if it lies in Q (always true when z is proportional to root of unity or real Q)."""
        ns = self.abs_sq()
        v = ns.exact_int_if_rational()
        return Fraction(v, 1) if v is not None else None

    def div_exact_int(self, d: int) -> ZOmegaPow2:
        if d == 0:
            raise ZeroDivisionError("Division by zero")
        for c in self.coeffs:
            if c % d != 0:
                raise ValueError(f"Coefficient {c} not divisible by {d}")
        return ZOmegaPow2(self.m, tuple(c // d for c in self.coeffs))

    def to_dict(self) -> dict[str, Any]:
        return {"m": self.m, "coeffs": list(self.coeffs)}


def zomega_inner_product(m: int, vec_a: Sequence[ZOmegaPow2], vec_b: Sequence[ZOmegaPow2]) -> ZOmegaPow2:
    """Exact Hermitian inner product <a|b> = sum_x conj(a_x) * b_x in Z[omega_m]."""
    if len(vec_a) != len(vec_b):
        raise ValueError("Vector length mismatch")
    acc = ZOmegaPow2.zero(m)
    for a, b in zip(vec_a, vec_b):
        acc = acc + (a.conj() * b)
    return acc


def zomega_norm_sq_sum(m: int, vec: Sequence[ZOmegaPow2]) -> ZOmegaPow2:
    return zomega_inner_product(m, vec, vec)


def eval_binomial_tail_exact(n: int, d: int, p: Fraction) -> Fraction:
    """Exact sum_{w=d+1}^n C(n,w) p^w (1-p)^(n-w)."""
    from math import comb

    pf = parse_exact_fraction(p)
    q = Fraction(1, 1) - pf
    acc = Fraction(0, 1)
    for w in range(d + 1, n + 1):
        acc += comb(n, w) * (pf ** w) * (q ** (n - w))
    return acc
