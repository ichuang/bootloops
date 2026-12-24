"""Exact rational helpers used by every layer: outward rounding, binomial tails, probabilities, field checks."""

from fractions import Fraction
from math import comb


SIG = 50


def up(x, sig=SIG):
    """Smallest decimal with `sig` significant digits that is at least x (x >= 0)."""
    x = Fraction(x)
    if x <= 0:
        return Fraction(0)
    # decimal exponent within one of the true one, from bit lengths (no string conversion)
    e = ((x.numerator.bit_length() - x.denominator.bit_length()) * 30103) // 100000
    scale = sig + 1 - e
    num = x * (Fraction(10) ** scale)
    n = -((-num.numerator) // num.denominator)                 # ceiling
    return Fraction(n) / (Fraction(10) ** scale)


def down(x, sig=SIG):
    """Largest decimal with `sig` significant digits that is at most x (x >= 0)."""
    x = Fraction(x)
    if x <= 0:
        return Fraction(0)
    e = ((x.numerator.bit_length() - x.denominator.bit_length()) * 30103) // 100000
    scale = sig + 1 - e
    if scale <= 0:
        step = Fraction(10) ** (-scale)
        q = x / step
        return Fraction(q.numerator // q.denominator) * step
    num = x * (Fraction(10) ** scale)
    n = num.numerator // num.denominator                       # floor
    return Fraction(n) / (Fraction(10) ** scale)


def binomial_tail(n, t, q):
    """P[Bin(n, q) > t], exactly."""
    q = Fraction(q)
    if not 0 <= q <= 1:
        raise ValueError("a per-coordinate rate outside [0, 1]")
    if t < 0:
        return Fraction(1)
    if t >= n:
        return Fraction(0)
    a, d = q.numerator, q.denominator                          # integers throughout, one reduction at the end
    b = d - a
    if t + 1 <= n - t:                                         # the shorter of the two sums
        low = sum(comb(n, k) * a ** k * b ** (n - k) for k in range(0, t + 1))
        return Fraction(d ** n - low, d ** n)
    return Fraction(sum(comb(n, k) * a ** k * b ** (n - k) for k in range(t + 1, n + 1)), d ** n)


def sci(x, digits=4):
    """Decimal string not below x, with `digits` significant digits."""
    x = Fraction(x)
    if x <= 0:
        return "0"
    e = ((x.numerator.bit_length() - x.denominator.bit_length()) * 30103) // 100000
    while x >= Fraction(10) ** (e + 1):
        e += 1
    while x < Fraction(10) ** e:
        e -= 1
    m = x / Fraction(10) ** e * 10 ** (digits - 1)
    n = -((-m.numerator) // m.denominator)                     # ceiling
    if n == 10 ** digits:
        n, e = 10 ** (digits - 1), e + 1
    s = str(n)
    return (s[0] + "." + s[1:] + f"e{e}") if digits > 1 else f"{s}e{e}"


def probability(value):
    if type(value) not in (str, int):
        raise ValueError(
            "probability must be an exact integer, decimal string or fraction string"
        )
    try:
        rate = Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise ValueError("invalid exact probability") from error
    if not 0 <= rate <= 1:
        raise ValueError("probability outside [0,1]")
    return rate


def fields(obj, *keys):
    if not isinstance(obj, dict) or set(obj) != set(keys):
        raise ValueError(f"expected fields {keys}")


def names(items):
    if not isinstance(items, list) or any(
        not isinstance(i, str) or not i for i in items
    ):
        raise ValueError("location IDs must be nonempty strings in a list")
    if len(items) != len(set(items)):
        raise ValueError("duplicate location ID")
    return frozenset(items)
