"""Paired logical coordinates and sparse read parities for packed BCH CSS memory."""

from functools import lru_cache
from hashlib import sha256

from . import bch, gf2
from .basis import pair_css_representatives
from .codes import CSSCode
from .packed_idle import Block, _algebra, _cosets


@lru_cache(maxsize=16)
def _parameters(n, radius):
    if type(n) is not int or not 7 <= n <= 2047 or (n & (n + 1)):
        raise ValueError("expected a primitive BCH length 2^m-1 from 7 through 2047")
    if type(radius) is not int or not 1 <= radius < n // 2:
        raise ValueError("invalid BCH radius")
    zeros = {j for orbit in _cosets(n, radius) for j in orbit}
    if any((-j) % n in zeros for j in zeros):
        raise ValueError("BCH code must contain its dual")
    block = Block(n, n - 2*len(zeros), radius)
    _, field, alpha, g, gdual = _algebra(block)
    return block, field, alpha, g, gdual


def _flat(n, radius, field, alpha):
    # The nonzero elements of span(1,z,...,z^(d-1)) are the field
    # representatives 1 through 2^d-1 in this polynomial basis.
    dimension = (2*radius + 1).bit_length()
    point = 1
    mask = 0
    for j in range(n):
        if point < (1 << dimension):
            mask |= 1 << j
        point = bch._pmulmod(point, alpha, field)
    if point != 1 or mask.bit_count() != (1 << dimension)-1:
        raise ArithmeticError("field traversal does not enumerate the expected flat")
    return mask


@lru_cache(maxsize=8)
def bch_basis(n=2047, radius=31):
    """Return immutable tuples (Xs, Zs) for one fixed basis of all k logical slots."""
    block, field, alpha, g, dual = _parameters(n, radius)
    checks = [dual << i for i in range(n - dual.bit_length() + 1)]
    anchor = _flat(n, radius, field, alpha)
    if bch._pmod(anchor, g) or not gf2.dot(anchor, anchor):
        raise ArithmeticError("flat must be an odd classical codeword")
    quotient = gf2.Echelon(checks)
    if not quotient.add(anchor):
        raise ArithmeticError("flat is a stabilizer")
    chosen = [anchor]

    def select(v):
        if gf2.dot(anchor, v):
            v ^= anchor
        if quotient.add(v):
            chosen.append(v)

    # Prefer short read parities. Remaining generator shifts complete C modulo
    # the stabilizers even if shifts of this flat span only a proper subspace.
    shifted = anchor
    for _ in range(1, n):
        shifted = ((shifted << 1) & ((1 << n)-1)) | (shifted >> (n-1))
        select(shifted)
        if len(chosen) == block.k:
            break
    for i in range(n - g.bit_length() + 1):
        if len(chosen) == block.k:
            break
        select(g << i)
    if len(chosen) != block.k:
        raise ArithmeticError("failed to complete the logical basis")
    code = CSSCode("packed BCH", n, checks, checks)
    # This existing elimination routine preserves its first argument of
    # representatives. Here those are the physical *Z* addresses.
    zs, xs = pair_css_representatives(code, chosen, chosen)
    index = min(3, block.k-1)
    for rows in (xs, zs):
        rows[0], rows[index] = rows[index], rows[0]
    if xs[index] != anchor or zs[index] != anchor:
        raise ArithmeticError("changed the anchored X/Z pair")
    return tuple(xs), tuple(zs)


@lru_cache(maxsize=8)
def _basis_digest(n, radius):
    xs, zs = bch_basis(n, radius)
    digest = sha256()
    for pair in zip(xs, zs):
        for mask in pair:
            digest.update(mask.to_bytes((n+7)//8, "little"))
    return digest.hexdigest()


def check_read_support(n, radius, slot, support):
    """Reject any Z parity that leaks a gauge variable or reads another logical bit."""
    block, _, _, g, _ = _parameters(n, radius)
    if type(slot) is not int or not 0 <= slot < block.k:
        raise ValueError("logical slot outside the packed code")
    if (not isinstance(support, (list, tuple)) or
            any(type(j) is not int or not 0 <= j < n for j in support)
            or len(set(support)) != len(support)):
        raise ValueError("invalid or duplicate physical coordinate")
    vector = gf2.from_supp(support)
    if bch._pmod(vector, g):
        raise ValueError("read support has nonzero BCH syndrome")
    xs, _ = bch_basis(n, radius)
    if any(gf2.dot(x, vector) != (j == slot) for j, x in enumerate(xs)):
        raise ValueError("read support has incorrect logical address")
    return True


def bch_address(n=2047, radius=31, slot=3):
    """Certificate for a named read parity in the packed code's specified basis."""
    block, field, alpha, g, dual = _parameters(n, radius)
    if type(slot) is not int or not 0 <= slot < block.k:
        raise ValueError("logical slot outside the packed code")
    xs, zs = bch_basis(n, radius)
    support = gf2.supp(zs[slot])
    check_read_support(n, radius, slot, support)
    return dict(n=n, k=block.k, radius=radius, slot=slot, weight=len(support),
                support=support, x_support=gf2.supp(xs[slot]), generator=hex(g),
                dual_generator=hex(dual), field=hex(field), primitive_element=hex(alpha),
                coordinate_order="index j evaluates at alpha^j",
                basis_sha256=_basis_digest(n, radius),
                basis_rule="flat anchored at min(3,k-1); projected cyclic shifts then generator translates; dual X pairing",
                other_slots_preserved=block.k-1)
