"""Terminal Clifford-transported syndrome decoding with concatenated coset costs."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb

from ftqc_compose.stochastic import probability
from ftqc_compose.tails import up
from .rail_shift_bound import _backward, _enumerate_ticks, _sector_recovery


@lru_cache(None)
def _cosets():
    code, _, _ = _sector_recovery("golay")
    stabilizers = [0]
    for row in code.hx:
        stabilizers += [s ^ row for s in stabilizers]
    odd = [s ^ ((1 << code.n)-1) for s in stabilizers]
    return tuple(stabilizers), tuple(odd)


def coset_costs(reference, levels):
    """Minimum binary weights in the two cosets of a same-syndrome representative."""
    if type(levels) is not int or not 1 <= levels <= 5:
        raise ValueError("expected one to five Golay levels")
    if type(reference) is not int or reference < 0 or reference.bit_length() > 23**levels:
        raise ValueError("invalid sector representative")
    cosets = _cosets()
    if levels == 1:
        return tuple(min((reference ^ word).bit_count() for word in coset) for coset in cosets)
    child_width = 23**(levels-1)
    mask = (1 << child_width)-1
    children = [coset_costs((reference >> (i*child_width)) & mask, levels-1) for i in range(23)]
    return tuple(min(sum(pair[(word >> i) & 1] for i, pair in enumerate(children))
                     for word in coset) for coset in cosets)


@lru_cache(None)
def _spectrum():
    return tuple(sorted(Counter(w.bit_count() for w in _cosets()[1]).items()))


@lru_cache(None)
def _conditional_moments(tilt):
    """Enclose E[tilt^(-margin) | K] for a uniform K-subset of marked leaves."""
    spectrum = _spectrum()
    distance = min(w for w, _ in spectrum)
    result = []
    for k in range(24):
        sets = comb(23, k)
        moment = tilt**(-distance)
        for m in range(distance-2, -distance-1, -2):
            count = 0
            for weight, multiplicity in spectrum:
                threshold = (weight-m+1)//2
                ways = sum(comb(weight,j)*comb(23-weight,k-j)
                           for j in range(max(threshold,k+weight-23,0),min(k,weight)+1))
                count += multiplicity*ways
            cdf = Fraction(min(sets,count),sets)
            moment += (tilt**(-m) - tilt**(-m-2))*cdf
        result.append(moment)
    return tuple(result)


@lru_cache(maxsize=8192)
def sector_upper(count, p, levels, tilt=Fraction(9,5)):
    """Envelope for adversarial Pauli labels inside independent location marks."""
    if type(count) is not int or count < 0 or not 0 <= p <= 1 or tilt <= 1:
        raise ValueError("invalid cone, probability or moment tilt")
    if type(levels) is not int or not 1 <= levels <= 5:
        raise ValueError("expected one to five Golay levels")
    if not count or not p:
        return Fraction(0)
    q = up(1-(1-p)**count,24)
    moments = _conditional_moments(tilt)
    b = up(sum(comb(23,k)*q**k*(1-q)**(23-k)*moment for k,moment in enumerate(moments)),24)
    for _ in range(1,levels):
        if b >= 1:
            return Fraction(1)
        b = max(Fraction(1,10**96),up(sum(n*b**w for w,n in _spectrum()),24))
    return min(Fraction(1),b)


def transported_cones(stages, cut, width):
    """Source IDs on both sides in the same cut frame; post-location Pauli faults."""
    ticks, locations = _enumerate_ticks(stages,width)
    if type(cut) is not int or not 0 <= cut <= len(ticks):
        raise ValueError("cut must be an elementary tick boundary")
    early, late = ticks[:cut], list(reversed(ticks[cut:]))
    def sources(x,z):
        return _backward(early,x,z) | _backward(late,x,z)
    return [(sources(0,1<<i),sources(1<<i,0)) for i in range(width)],len(ticks),locations


def transported_bound(stages, cut, width, p, levels=3):
    p = p if isinstance(p,Fraction) else probability(p)
    cones,depth,locations = transported_cones(stages,cut,width)
    rows = []
    for i,(x,z) in enumerate(cones):
        x_bound, z_bound = (sector_upper(len(s),p,levels) for s in (x,z))
        rows.append(dict(rail=i,x_sources=len(x),z_sources=len(z),
                         x_upper=str(x_bound),z_upper=str(z_bound)))
    upper = min(Fraction(1),sum(Fraction(r["x_upper"])+Fraction(r["z_upper"]) for r in rows))
    return dict(cut=cut,depth=depth,locations_per_coordinate=locations,levels=levels,
                coordinates=23**levels, tilt="9/5", logical_weight_spectrum=list(_spectrum()),
                code_sha256=_sector_recovery("golay")[0].sha256(), rows=rows, upper=str(upper))
