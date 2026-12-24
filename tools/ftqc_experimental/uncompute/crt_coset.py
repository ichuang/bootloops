"""Uniform approximation to modular addition in a fixed CRT coset encoding."""

from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt


def _dimensions(width, padding_bits):
    if type(width) is not int or not 1 <= width <= 1024:
        raise ValueError("width must be an integer between 1 and 1024")
    if type(padding_bits) is not int or not 0 <= padding_bits <= 256:
        raise ValueError("padding_bits must be an integer between 0 and 256")
    return 1 << width, 1 << padding_bits


def _sqrt_error_upper(span):
    """Upward dyadic rounding of sqrt(2/span) to 64 significant fractional bits more than its scale."""
    scale = 1 << (64 + (span.bit_length()//2))
    numerator = isqrt(2*scale*scale // span)
    if numerator*numerator*span < 2*scale*scale:
        numerator += 1
    return min(Fraction(1), Fraction(numerator, scale))


def verify_coset_layout(width, padding_bits, moduli):
    """Check disjoint encoded columns and that used integer translates fit the CRT range."""
    period, span = _dimensions(width, padding_bits)
    if not isinstance(moduli,(tuple,list)) or not moduli:
        raise ValueError("expected a nonempty CRT factor list")
    capacity = 1
    for m in moduli:
        if type(m) is not int or m < 2 or gcd(capacity, m) != 1:
            raise ValueError("CRT factors must be pairwise coprime integers greater than one")
        capacity *= m
    guard = (span+1)*period
    if capacity < guard:
        raise ValueError("insufficient CRT range for the final translated coset")
    # A wrapped logical column differs on two *distinct* orthogonal edge
    # labels. Edges for different logical columns have disjoint supports.
    return dict(width=width, padding_bits=padding_bits, period=period, span=span,
                moduli=list(moduli), product=capacity, guard=guard,
                largest_translated_integer=guard-2,
                nontrivial_difference_gram_diagonal=str(Fraction(2,span)),
                ideal_half_diamond_upper=str(_sqrt_error_upper(span)),
                logical_inputs_covered=period, known_addends_covered=period,
                boundary="fixed uniform computational-basis CRT coset isometry, ideal inverse and flagged complement",
                internal_transform=False, packed_bch_conversion_included=False)


@lru_cache(maxsize=32)
def _prime_moduli(width,padding_bits):
    period,span = _dimensions(width,padding_bits)
    primes = []
    capacity = 1
    candidate = 2
    while capacity < period*(span+1):
        if all(candidate % p for p in primes if p <= isqrt(candidate)):
            primes.append(candidate)
            capacity *= candidate
        candidate += 1
    return tuple(primes)


def coset_plan(width,padding_bits):
    """Supply the same ordered prime moduli for every input and classical addend."""
    return verify_coset_layout(width,padding_bits,_prime_moduli(width,padding_bits))


def verify_digit_shifts(addend, moduli, shifts):
    """Bind the public integer to its actual canonical digit rotations."""
    if type(addend) is not int or addend < 0:
        raise ValueError("expected a nonnegative integer addend")
    if not isinstance(moduli,(tuple,list)) or not isinstance(shifts,(tuple,list)) or len(shifts)!=len(moduli):
        raise ValueError("rotation count must match the CRT moduli")
    if not moduli or any(type(m) is not int or m < 2 for m in moduli):
        raise ValueError("invalid CRT moduli")
    if any(type(s) is not int or s != addend % m for m,s in zip(moduli,shifts)):
        raise ValueError("physical digit rotation differs from the requested addend")
    return True
