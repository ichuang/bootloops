"""Exact distance, circuit-depth, and information bounds for RM carry-role re-entry."""

import argparse
import json
from fractions import Fraction
from itertools import combinations,product
from math import comb
from pathlib import Path

from ftqc_codes.codes import rotated_surface,rotated_boundaries
from .cuccaro_gauge import SIMPLEX, DSPACE, ONES, span


def x_distance(space,logical):
    return min((w^logical).bit_count() for w in space)


def distance_data():
    p = rotated_surface(3)
    lx = sum(1<<i for i in rotated_boundaries(3)["right"])
    ordinary,dual = span(SIMPLEX), span(DSPACE)
    return x_distance(ordinary,ONES),x_distance(dual,ONES),x_distance(span(p.hx),lx)


def square_cone(t):
    # Count the union of the grid balls around a straight three-site strip.
    return sum(1 for x in range(-t,t+3) for y in range(-t,t+1)
               if min(abs(x-i)+abs(y) for i in range(3)) <= t)


def nested_bounds(levels):
    old = new = 0
    dx_new,dx_old,patch = distance_data()
    for _ in range(levels):
        # Log of the support ratio for the same fixed input bit. The leaf
        # patch exponents cancel since its basis columns have equal size.
        old = 15*old + len(DSPACE)
        new = 15*new + len(SIMPLEX)
    w_in = patch*dx_old**levels
    w_out = patch*dx_new**levels
    t=0
    while w_in*2**t < w_out:
        t+=1
    s=0
    while dx_old**levels*square_cone(s) < w_out:
        s+=1
    return dict(levels=levels,input_x_weight=w_in,output_x_weight=w_out,
                min_two_qubit_layers=t,min_square_grid_layers=s,
                coherent_monomial_output_workspace_qubits=old-new)


def repetition_error(n,p):
    # Genie reveals each subset modulo complement. Disjoint pairs are
    # enumerated explicitly rather than assuming a binomial-tail expression.
    result=0
    for mask in range(1 << (n-1)):
        k=mask.bit_count()
        result += min(p**k*(1-p)**(n-k),p**(n-k)*(1-p)**k)
    return result


def css_check(n):
    # Enumerate each binary subspace once and one representative of every
    # nonzero coset. First test transversal CCX by all physical coset pairs.
    spaces={frozenset({0})}
    for w in range(1,1<<n):
        spaces |= {frozenset(c | {v^w for v in c}) for c in spaces}
    tested=passing=0
    for c in spaces:
        representatives={min(w^v for v in c) for w in range(1<<n)}
        for ell in sorted(representatives-{0}):
            tested+=1
            one={v^ell for v in c}
            if any((u&v) not in (one if a and b else c)
                   for a,b in product(range(2),repeat=2)
                   for u in (one if a else c) for v in (one if b else c)):
                continue
            passing+=1
            # Independently locate a single physical Z grading both full cosets.
            if not any(all(((w>>j)&1)==bit for bit,words in enumerate((c,one))
                           for w in words) for j in range(n)):
                raise ValueError("transversal CSS example escaped the distance-one obstruction")
    return dict(length=n,css_cosets=tested,preserving_ccx=passing)


def cleaned_commutators(k):
    # Truth tables for the clean-workspace synthesis and every finite
    # difference. Controls are the low k bits, target is the next bit.
    work = tuple(range(k+1,2*k-1))
    ladder = [(0,1,work[0])]
    for i in range(2,k-1):
        ladder.append((work[i-2],i,work[i-1]))
    tape=ladder+[(work[-1],k-1,k)]+ladder[::-1]
    table=[]
    for x in range(1<<(k+1)):
        y=x
        for a,b,t in tape:
            if y>>a&1 and y>>b&1:
                y ^= 1<<t
        if y != (x^((int(x%(1<<k)==(1<<k)-1))<<k)):
            raise ValueError("clean workspace or multi-control action failed")
        table.append(y)
    for i in range(k):
        inv={v:j for j,v in enumerate(table)}
        table=[table[inv[x^(1<<i)]^(1<<i)] for x in range(len(table))]
    if table != [x^(1<<k) for x in range(len(table))]:
        raise ValueError("nested commutator failed to produce target X")
    return dict(controls=k,clean_work_bits=k-2,logical_ccx_count=len(tape),
                tested_basis_columns=len(table),final_action="X on target")


def receipt():
    data=distance_data()
    if data!=(7,3,3):
        raise ValueError("RM or surface logical X distance differs")
    if any(square_cone(t)!=2*t*t+6*t+3 for t in range(36)):
        raise ValueError("strip cone mismatch")
    rate=Fraction(1,10000)
    for n in range(1,9):
        half=Fraction(1,2)*comb(n,n//2)*rate**(n//2)*(1-rate)**(n//2) if n%2==0 else 0
        expected=half+sum(comb(n,i)*rate**i*(1-rate)**(n-i) for i in range(n//2+1,n+1))
        if repetition_error(n,rate)!=expected:
            raise ValueError("genie-assisted cut error disagrees with binomial posterior")
    return dict(ordinary_rm_x=7,dual_rm_x=3,surface_x=3,
                coherent_role_conversion=[nested_bounds(h) for h in (1,7,8)],
                systematic_decode_cut_d3_half_diamond_lower=str(repetition_error(3,rate)),
                one_bare_qubit_cut_lower=str(repetition_error(1,rate)),
                exhaustive_css_ordinary_roles=[css_check(n) for n in range(1,6)],
                clean_commutator_controls=[cleaned_commutators(n) for n in (3,4,5,8,10)])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    rec=receipt()
    if args.verify:
        if rec!=json.loads(args.verify.read_text()):
            raise SystemExit("role bounds receipt mismatch")
        print("Verified RM role-conversion and coherent column-factorization checks.")
    else:
        print(json.dumps(rec,indent=2))
