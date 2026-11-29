"""Exact signed-column audit of public addition by measuring one additive share."""
import argparse
from itertools import product
import json


def column(modulus, rows, value):
    return {(*head,(value-sum(head))%modulus)
            for head in product(range(modulus),repeat=rows-1)}


def recover_branch(incoming, modulus, outcome, addend, syndrome,
                   *, corrupt_shift=0, wrong_phase=False):
    """Sparse coefficients as powers of exp(2 pi i/M); common normalization omitted."""
    support = {}
    for word in incoming:
        if word[0] != outcome:
            continue
        first = (outcome+addend+corrupt_shift)%modulus
        # Measure the stabilizer S = X_1 X_2^{-1}. Its eigenspace
        # omega^{-k} has projector M^{-1} sum_j omega^{kj} S^j.
        for j in range(modulus):
            new = ((first+j)%modulus,(word[1]-j)%modulus,*word[2:])
            if new in support:
                raise ValueError("unaccounted interference in the recovered branch")
            correction = 0 if wrong_phase else -syndrome*new[0]
            support[new] = (syndrome*j+correction)%modulus
    return support


def verify(modulus,rows):
    if modulus<2 or rows<2:
        raise ValueError("need at least two values and two shares")
    branches = 0
    for shift,read,k in product(range(modulus),repeat=3):
        common_phase = None
        for logical in range(modulus):
            signed = recover_branch(column(modulus,rows,logical),modulus,read,shift,k)
            if set(signed) != column(modulus,rows,(logical+shift)%modulus):
                raise ValueError("wrong encoded shifted column")
            phases = set(signed.values())
            if len(phases)!=1:
                raise ValueError("residual relative phase within an encoded column")
            phase = phases.pop()
            if common_phase is not None and phase != common_phase:
                raise ValueError("measurement leaked logical relative phase")
            common_phase = phase
            branches += 1
    return dict(modulus=modulus,rows=rows,verified_branch_columns=branches,
                probability_per_outcome_and_syndrome=f"1/{modulus**2}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modulus",type=int,default=4)
    parser.add_argument("--rows",type=int,default=2)
    args = parser.parse_args()
    print(json.dumps(verify(args.modulus,args.rows),indent=2))
