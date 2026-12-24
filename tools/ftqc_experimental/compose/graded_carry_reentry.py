"""Exact syndrome conversion for the actual grade-six to grade-two pair interface."""
import argparse
from collections import Counter
import json
from math import comb
from pathlib import Path

from ftqc_compose.__main__ import digest


def gauge_rows(m,low,high):
    if not 0<=low<high<m:
        raise ValueError("expected 0 <= low < high < m")
    rows=[]
    for k in reversed(range(low+1,high+1)):
        for monomial in range(1,1<<m):
            if monomial.bit_count()!=k:
                continue
            direction=next(1<<j for j in range(m) if not monomial&(1<<j))
            submask=monomial
            sites=[]
            while True:
                sites.append(direction|submask)
                if not submask:
                    break
                submask=(submask-1)&monomial
            rows.append((monomial,direction,tuple(sorted(sites))))
    return rows


def correction(rows,observed):
    """Recover the high-degree coefficients in descending total degree."""
    if len(observed)!=len(rows):
        raise ValueError("incorrect gauge record length")
    coeff={}
    for bit,(s,direction,_) in zip(observed,rows):
        if bit not in (0,1):
            raise ValueError("expected binary outcomes")
        coeff[s]=bit^coeff.get(s|direction,0)
    return coeff


def report():
    m,low,high,height=9,2,6,3
    rows=gauge_rows(m,low,high)
    count=sum(comb(m,j) for j in range(low+1,high+1))
    if len(rows)!=count:
        raise ValueError("incomplete gauge basis")
    # Evaluate actual affine-flat checks on every monomial, including the
    # constant. One row on the unpunctured 512-site cube is never allocated
    # to the origin. Use packed support masks for the inner products.
    high_basis=[s for s in range(1<<m) if s.bit_count()<=high]
    evaluations={s:sum(1<<(q-1) for q in range(1,1<<m) if q&s==s) for s in high_basis}
    masks=[sum(1<<(q-1) for q in sites) for _,_,sites in rows]
    for s in high_basis:
        obs=[(mask&evaluations[s]).bit_count()%2 for mask in masks]
        outcome=correction(rows,obs)
        if any(bit!=(s==j) for j,bit in outcome.items()):
            raise ValueError("correction fails on code basis")
    n=2**m-1
    nodes=sum(n**j for j in range(height))
    # A unitary on a square grid expands a straight three-site support by
    # at most this many sites. The input X is a union of disjoint strips.
    strips=(2**(m-high)-1)**height
    dst_weight=3*(2**(m-low)-1)**height
    depth=0
    while strips*(2*depth**2+6*depth+3)<dst_weight:
        depth+=1
    return dict(m=m,low=low,high=high,levels=height,gauges_per_node=count,nodes=nodes,
                total_gauge_bits=nodes*count,code_basis_columns_checked=len(high_basis),
                check_weight_counts={str(k):v for k,v in sorted(Counter(len(s) for _,_,s in rows).items())},
                gauge_rows_sha256=digest(rows),clear_branch_probability="2^(-%d)"%(nodes*count),
                input_x_weight=3*strips,output_x_weight=dst_weight,
                exact_coherent_square_grid_ticks_at_least=depth,
                noiseless_branch_map="identity on carry with input-independent syndrome probability",
                physical_noisy_conversion_certified=False)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=report()
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            parser.exit(2,"graded carry reentry differs\n")
        print("Verified all gauge checks and branch corrections on the polynomial basis.")
    else:
        print(json.dumps(result,indent=2))
