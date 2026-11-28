"""Degree-graded punctured Reed–Muller blocks for coordinatewise Toffoli gates.

See CARRY_RM.md for the logical isometry, the distance proof, and the wire order.
Parameter and gate queries do not construct matrices.
"""

from .codes import CSSCode


def _check_degree(m, r):
    if type(m) is not int or m < 1:
        raise ValueError("m must be a positive integer")
    if type(r) is not int or not 0 <= r < m:
        raise ValueError("degree must be an integer in 0..m-1")


def code_parameters(m, r):
    """Exact asymmetric CSS distances for the origin-punctured degree-r block."""
    _check_degree(m, r)
    d_x = (1 << (m - r)) - 1
    d_z = (1 << (r + 1)) - 1
    d = min(d_x, d_z)
    return dict(m=m, r=r, n=(1 << m) - 1, k=1, d_x=d_x, d_z=d_z,
                d=d, t=(d - 1) // 2)


def ccx_check(m, u, v, w):
    """Whether a coordinatewise CCX realizes logical CCX on all encoded inputs."""
    for degree in (u, v, w):
        _check_degree(m, degree)
    return dict(u=u, v=v, w=w, valid=u + v <= w)


def carry_profile(m, r):
    """Ordered five-block register and its two successive coordinatewise CCXs."""
    _check_degree(m, r)
    degrees = [r, r, 2 * r, r, 3 * r]
    blocks = [code_parameters(m, degree) for degree in degrees]
    gates = []
    for wires in ([0, 1, 2], [2, 3, 4]):
        gate = ccx_check(m, *(degrees[wire] for wire in wires))
        gates.append(dict(wires=wires, **gate))
    return dict(m=m, r=r, n=blocks[0]["n"], degrees=degrees, blocks=blocks,
                gates=gates, d=min(b["d"] for b in blocks),
                t=min(b["t"] for b in blocks))


def _shortened_rows(m, degree):
    """Positive-degree monomials, bit j-1 recording evaluation at point j."""
    rows = []
    for mask in range(1, 1 << m):
        if mask.bit_count() <= degree:
            rows.append(sum(1 << (point - 1) for point in range(1, 1 << m)
                            if point & mask == mask))
    # CSSCode represents a trivial stabilizer row space with a zero row.
    return rows or [0]


def make_code(m, r):
    """Materialize CSS checks in binary point order. Intended for small m."""
    params = code_parameters(m, r)
    return CSSCode(f"PuncturedRM(m={m},r={r})", params["n"],
                   _shortened_rows(m, r), _shortened_rows(m, m - r - 1),
                   dict(family="punctured_rm", m=m, r=r))
