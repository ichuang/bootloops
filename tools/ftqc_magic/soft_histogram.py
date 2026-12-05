"""Banked exact framed-projector contraction. Only the Python standard library."""
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import groupby
from pathlib import Path

PINS = {
    3: ('8a50ba3fad13bad9d146d202c840bd229838045e9432da607aa76191d375131d',
        (26, 191, 146)),
    5: ('4b41d9d5ec4308c35e69d491fe5aec26f05136d248f5084554678837e74be01f',
        (62, 378, 426)),
}
# Masks in SOFT's original site numbers. Each branch's ideal pullback is positive.
INPUT_SUPPORT = (1 << 0) | (1 << 3) | (1 << 9)
INPUT_CHARACTERS = ((0, 0), (INPUT_SUPPORT, INPUT_SUPPORT), (INPUT_SUPPORT, 0))


def contract_histogram(distance, p, moments, directory=Path(__file__).resolve().parent):
    """Return (a,b) for the exact conditional overlap a+b sqrt(2).

    moments maps Hermitian (X mask,Z mask) to integer (a,b), all with one
    common positive denominator, from the causal accepted-prefix state.
    """
    if type(distance) is not int or distance not in PINS:
        raise ValueError('unsupported pinned surface distance')
    if type(p) is not Fraction or not 0 <= p <= 1:
        raise ValueError('requires Fraction p in [0,1]')
    a0,b0 = moments[0,0]
    if b0 or a0 <= 0:
        raise ValueError('requires positive rational herald probability')
    digest, maxima = PINS[distance]
    raw = gzip.decompress((directory / f'hist-d{distance}.txt.gz').read_bytes())
    if sha256(raw).hexdigest() != digest:
        raise ValueError('physical exponent histogram digest mismatch')
    factors = (1-2*p, 1-4*p/3, 1-16*p/15)
    den = 1
    powers = []
    for m, q in zip(maxima, factors):
        powers.append([q.numerator**i * q.denominator**(m-i) for i in range(m+1)])
        den *= q.denominator**m
    wf, ws, wt = powers
    by_logical = [0, 0, 0]
    counts = [0, 0, 0]
    # Bank rows are ordered by (logical label, flip, depol1, depol2).
    def rows():
        for line in raw.splitlines():
            j,f,s,t,n = map(int,line.split())
            yield (j,f,s), t, n
    for (j,f,s), group in groupby(rows(),key=lambda row:row[0]):
        subtotal = 0
        for _, t, n in group:
            subtotal += wt[t]*n
            counts[j] += n
        by_logical[j] += wf[f]*ws[s]*subtotal
    cardinality = 1 << (distance**2-1)
    if counts != [cardinality]*3:
        raise ValueError('full projector multiplicity mismatch')
    a = b = 0
    for j,(character, v) in enumerate(zip(INPUT_CHARACTERS,by_logical)):
        x,y = moments.get(character, (0,0))
        # Two common-denominator numerators for 1 or 1/sqrt(2) times (x+y sqrt(2)).
        x,y = (2*y,x) if j else (2*x,2*y)
        a += x*v
        b += y*v
    denominator = 4*cardinality*a0*den
    return Fraction(a,denominator), Fraction(b,denominator)
