"""A column-count lower bound for an entire ripple built from pointwise CSS carries."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from .cuccaro_screen import patch_ambiguity
from .cuccaro_reverse import logical_rows


def pilot(m):
    # Evaluate linear polynomials at the non-origin points. Each factor is
    # an independent logical-one word. The target grade is m-1 and the
    # product can have a single one but never vanish.
    n=(1<<m)-1
    factors=m-1
    words=[sum((1^((a&x).bit_count()%2))<<(x-1) for x in range(1,n+1))
           for a in range(1<<m)]
    logical_zero=[w^((1<<n)-1) for w in words]
    balance=[sum((w>>i)&1 for w in words) for i in range(n)]
    if min(balance)!=max(balance) or balance[0]*2!=len(words):
        raise ValueError("unbalanced logical-one representatives")
    hist=Counter()
    for chosen in product(words,repeat=factors):
        out=(1<<n)-1
        for w in chosen:
            out &= w
        if not out or out.bit_count()%2!=1:
            raise ValueError("product left target logical-one coset")
        hist[out.bit_count()]+=1
    mean=Fraction(sum(k*c for k,c in hist.items()),sum(hist.values()))
    if mean!=Fraction(n,2**factors):
        raise ValueError("mean disagrees with coordinatewise calculation")
    if any(not any((w>>i)&1 for w in logical_zero) for i in range(n)):
        raise ValueError("unmasked input coordinate")
    return dict(factors=factors,coordinates=n,enumerated_input_tuples=sum(hist.values()),
                product_weight_histogram={str(k):v for k,v in sorted(hist.items())},mean_weight=str(mean))


def report(bits=512):
    if type(bits)!=int or bits<3:
        raise ValueError("carry chain requires at least three bits")
    p=Fraction(1,10000)
    target=Fraction(1,10**10)
    rows=logical_rows(3)
    lower=patch_ambiguity(len([j for j in range(9) if rows[0]>>j&1]),p)
    if lower<target:
        raise ValueError("the three-site terminal complement test does not exclude an unmasked coordinate")
    factors=bits-1
    return dict(width=bits,addend=1,independent_quantum_input_factors=factors,
                final_live_carry="product of x_0 through x_(width-2)",
                necessary_transversal_columns=str(2**factors),one_input_register_physical_qubits_at_least=str(9*(2**factors)),
                input_coordinate_exposure_lower=str(lower),p=str(p),required_upper_strictly_below=str(target),
                hypotheses="one fixed partition into common scalar binary surface-patch coordinates throughout a pointwise product ladder; independent CSS input code columns and positive target logical-X coset weight",
                explicit_examples=[pilot(m) for m in (2,3,4)],
                complete_adder_certificate=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=report()
    if args.verify:
        if json.loads(args.verify.read_text())!=result:
            parser.exit(2,"pointwise ripple width receipt mismatch\n")
        print("Verified three finite product distributions and the 512-bit column lower bound.")
    else:
        print(json.dumps(result,indent=2))
