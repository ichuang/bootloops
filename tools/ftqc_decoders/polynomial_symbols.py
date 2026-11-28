"""Inner CSS symbol error/erasure decoder and read-two moment bounds."""

from fractions import Fraction
from math import isqrt

from ftqc_codes.polynomial_digit import polynomial_digit
from ftqc_codes.gf2 import dot, rank, nullspace, Echelon
from ftqc_compose.tails import binomial_tail, up


def symbol_profile(bits, name):
    if type(bits) is not int or not 1 <= bits <= 12:
        raise ValueError("polynomial symbol requires one through twelve logical bits")
    if name == "parity":
        n = 2*((bits+3)//2)
        rows = [(1<<n)-1]
    elif name == "affine24":
        n = 24
        rows = [(1<<n)-1]+[sum(((i>>k)&1)<<i for i in range(n)) for k in range(5)]
    else:
        raise ValueError("unknown polynomial inner code")
    if rank(rows) != len(rows) or any(dot(a,b) for a in rows for b in rows):
        raise ValueError("invalid CSS check space")
    # Fix a concrete computational CSS basis at both boundaries.
    span = Echelon(rows)
    logical_x = []
    for word in nullspace(rows,n):
        if word not in span:
            span.add(word)
            logical_x.append(word)
    if len(logical_x) != n-2*len(rows) or bits > len(logical_x):
        raise ValueError("insufficient symbol capacity")
    columns = [sum(((r>>i)&1)<<j for j,r in enumerate(rows)) for i in range(n)]
    if any(c==0 for c in columns):
        raise ValueError("undetectable singleton")
    if name == "affine24" and (len(set(columns)) != n or any(c%2 != 1 for c in columns)):
        raise ValueError("distance-four syndrome columns required")
    return dict(name=name,n=n,checks=rows,k=len(logical_x),basis=logical_x,
                data_bits=bits,flag_at_marks=1 if name=="parity" else 2)


def symbol_syndrome_recovery(profile,sx,sz):
    """Return a binary Pauli (X mask, Z mask), or None to declare an erasure."""
    rows = profile["checks"]
    if any(type(s) is not int or not 0 <= s < 1<<len(rows) for s in (sx,sz)):
        raise ValueError("invalid binary sector syndrome")
    if (sx,sz) == (0,0):
        return (0,0)
    if profile["name"] == "affine24":
        for i in range(profile["n"]):
            c = sum(((r>>i)&1)<<j for j,r in enumerate(rows))
            if (sx,sz) in ((c,0),(0,c),(c,c)):
                return ((1<<i) if sx else 0,(1<<i) if sz else 0)
    return None


def _sqrt_up(x):
    scale = 1<<100
    lo = isqrt(x.numerator*scale*scale//x.denominator)
    return Fraction(lo+(lo*lo*x.denominator < x.numerator*scale*scale),scale)


def digit_fault_bound(modulus, depth, p, profile):
    """A common fixed deadline, all shifts, disjoint bit copies, at most two symbols per location."""
    parameters = polynomial_digit(modulus)
    if profile != symbol_profile(parameters["symbol_qubits"],profile["name"]):
        raise ValueError("inner decoder profile differs from the verified field-symbol code")
    if type(depth) is not int or depth < 0 or not 0 <= p <= 1:
        raise ValueError("invalid physical depth or elementary fault probability")
    q = up(1-(1-p)**depth,24)
    n, t = profile["n"], profile["flag_at_marks"]
    one = binomial_tail(n,t-1,q)
    two = binomial_tail(n,t,q)
    distance = parameters["distance"]
    # Evaluate squared tilts on the read-two moment, then take its square root.
    # Since every field order is odd, only sqrt of one small moment is needed.
    best, selected = Fraction(1), Fraction(1)
    for y in map(Fraction,("5/4","3/2","7/4","2","5/2","3","7/2","4","5","6","8","12","16","32")):
        moment = up(1+(y*y-1)*one+(y**4-y*y)*two,24)
        bound = up(moment**(modulus//2)*_sqrt_up(moment)/y**distance,24)
        if bound < best:
            best, selected = bound, y
    return dict(upper=str(best if p else 0),tilt=str(selected),bit_mark_upper=str(q),
                distance=distance,flag_at_marks=t,unknown_at_marks=t+1)
