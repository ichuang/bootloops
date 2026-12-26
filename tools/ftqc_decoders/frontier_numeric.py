"""Nonnegative outward dyadic mass intervals and optional Arb trace arithmetic.

A dyadic endpoint (m, e) denotes m * 2**e; nonzero m has at most
63 bits. All operations round their two endpoints independently outward.
"""
from contextlib import contextmanager
from dataclasses import dataclass
from fractions import Fraction

BITS = 63


def _round(m, e, upward):
    if m < 0:
        raise ValueError("negative mass")
    if not m:
        return (0, 0)
    shift = max(0, m.bit_length() - BITS)
    if shift:
        q, r = divmod(m, 1 << shift)
        m = q + bool(upward and r)
        e += shift
        if m.bit_length() > BITS:
            m >>= 1
            e += 1
    return (m, e)


def _fraction_endpoint(value, upward):
    value = Fraction(value)
    if value < 0:
        raise ValueError("negative mass")
    if not value:
        return (0, 0)
    n, d = value.numerator, value.denominator
    # Choose a scale giving a 63-bit quotient, correcting the bit-length
    # estimate without constructing a shift proportional to the exponent gap.
    k = n.bit_length() - d.bit_length()
    if k >= 0:
        if n < (d << k):
            k -= 1
    elif (n << -k) < d:
        k -= 1
    e = k - (BITS - 1)
    if e >= 0:
        q, r = divmod(n, d << e)
    else:
        q, r = divmod(n << -e, d)
    return _round(q + bool(upward and r), e, upward)


def _add(a, b, upward):
    if not a[0]:
        return b
    if not b[0]:
        return a
    # Align near the larger operand's highest bit. Bits below the guard
    # region are represented by a sticky flag, avoiding huge shifts.
    top = max(a[0].bit_length() + a[1], b[0].bit_length() + b[1])
    scale = top - BITS - 2
    total = 0
    sticky = False
    for m, e in (a, b):
        delta = e - scale
        if delta >= 0:
            total += m << delta
        elif -delta >= m.bit_length():
            sticky = True
        else:
            q, r = divmod(m, 1 << -delta)
            total += q
            sticky |= bool(r)
    # The guard region ensures discarded parts cannot carry beyond its low
    # bit: there are only two terms and each remainder is strictly below it.
    # If both had remainders, use exact alignment within the bounded region;
    # here at most one operand can have discarded bits because the other is
    # the operand defining top and has at most 63 significant bits.
    if sticky:
        total = (total << 1) | 1
        scale -= 1
    return _round(total, scale, upward)


def _mul(a, b, upward):
    return _round(a[0] * b[0], a[1] + b[1], upward)


def endpoint_fraction(endpoint):
    m, e = endpoint
    return Fraction(m << e, 1) if e >= 0 else Fraction(m, 1 << -e)


@dataclass(frozen=True)
class Mass:
    lower: tuple
    upper: tuple

    @classmethod
    def from_fraction(cls, value):
        if not isinstance(value, (Fraction, int)):
            raise TypeError("mass must be an exact rational")
        return cls(_fraction_endpoint(value, False), _fraction_endpoint(value, True))

    def __add__(self, other):
        if not isinstance(other, Mass):
            return NotImplemented
        return Mass(_add(self.lower, other.lower, False),
                    _add(self.upper, other.upper, True))

    def __mul__(self, other):
        if not isinstance(other, Mass):
            return NotImplemented
        return Mass(_mul(self.lower, other.lower, False),
                    _mul(self.upper, other.upper, True))

    def raw(self):
        return {"lower": list(self.lower), "upper": list(self.upper)}


@contextmanager
def arb_precision(bits):
    """Temporarily set python-flint precision, restoring it on all exits."""
    if not isinstance(bits, int) or bits < 2:
        raise ValueError("precision must be an integer at least 2")
    try:
        from flint import ctx
    except ImportError as exc:
        raise ImportError("Arb arithmetic requires python-flint") from exc
    old = ctx.prec
    ctx.prec = bits
    try:
        yield
    finally:
        ctx.prec = old


class ArbMass:
    """Arb interval mass; perform all operations within arb_precision."""
    def __init__(self, value):
        self.value = value

    @classmethod
    def from_fraction(cls, value):
        if not isinstance(value, (Fraction, int)):
            raise TypeError("mass must be an exact rational")
        value = Fraction(value)
        if value < 0:
            raise ValueError("negative mass")
        from flint import arb
        return cls(arb(value.numerator) / arb(value.denominator))

    def __add__(self, other):
        if not isinstance(other, ArbMass):
            return NotImplemented
        return ArbMass(self.value + other.value)

    def __mul__(self, other):
        if not isinstance(other, ArbMass):
            return NotImplemented
        return ArbMass(self.value * other.value)

    def raw(self):
        # man_exp returns exact binary mantissa and exponent for exact balls.
        midpoint = self.value.mid().man_exp()
        radius = self.value.rad().man_exp()
        return {"midpoint": [int(midpoint[0]), int(midpoint[1])],
                "radius": [int(radius[0]), int(radius[1])]}
