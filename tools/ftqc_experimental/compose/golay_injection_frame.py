"""Transport an arbitrary Pauli on a prepared, otherwise ideal Golay CCZ source.

The map stops on the three physical data blocks after the consumer's final H.
The caller supplies the observed three nearest-word parities and must propagate
the returned physical Pauli and logical Clifford through the actual suffix.
"""
from functools import lru_cache
from itertools import combinations
from .golay_carry_repair import SITE_COUNT, basis


def syndrome(mask):
    rows,_=basis()
    return sum(((row&mask).bit_count()%2)<<i for i,row in enumerate(rows))


@lru_cache(maxsize=1)
def syndrome_leaders():
    out={}
    for n in range(4):
        for locs in combinations(range(SITE_COUNT),n):
            bits=sum(1<<j for j in locs)
            key=syndrome(bits)
            if key in out: raise ValueError("ambiguous signed code")
            out[key]=bits
    if len(out)!=2048: raise ValueError("incomplete syndrome table")
    return out


def logical_shift(mask):
    if type(mask)!=int or not 0<=mask<1<<SITE_COUNT:
        raise ValueError("expected a 23-bit mask")
    return (mask^syndrome_leaders()[syndrome(mask)]).bit_count()%2


def feedforward(bits):
    pairs=tuple(bits[2-i] for i in (0,1,2))  # CZ(0,1), CZ(0,2), CZ(1,2)
    singles=tuple(bits[(i+1)%3]*bits[(i+2)%3] for i in range(3))
    return pairs,singles


def transfer(resource_x,resource_z,observed):
    """Clean incoming logical data, exact raw source masks (lists in block order)."""
    if any(len(v)!=3 for v in (resource_x,resource_z,observed)) or any(type(b)!=int or b not in (0,1) for b in observed):
        raise ValueError("three source blocks and three logical outcomes required")
    shift=tuple(logical_shift(x) for x in resource_x)
    for z in resource_z: logical_shift(z)
    true=tuple(b^d for b,d in zip(observed,shift))
    p1,s1=feedforward(observed);p0,s0=feedforward(true)
    return dict(readout_shift=shift, observed=tuple(observed), underlying_outcome=true,
                diagonal_cz_before_final_h=tuple(a^b for a,b in zip(p1,p0)),
                diagonal_z_before_final_h=tuple(a^b for a,b in zip(s1,s0)),
                raw_data_x=(0,0,resource_z[2]),raw_data_z=(resource_z[0],resource_z[1],0))
