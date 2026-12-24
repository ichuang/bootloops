"""Independent native-carry-pair audit using exact CCZ Walsh spectra and rank recurrences."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product, combinations
from math import comb
import json
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from .protected_pair import PATCHES, CHECKS, gate_rows, check_rows


def odd(x):
    return x.bit_count()%2


@lru_cache(None)
def walsh(dx):
    # Fourier support of (-1)^(abc + (a,b,c + dx)_product).
    return tuple(k for k in range(8) if sum((-1)**((a==7)^((a^dx)==7)^odd(k&a))
                                            for a in range(8)))


def fault_alphabet(op):
    g,*w=op
    if g in ("M","MX"):
        return ((0,0,0),(0,0,1<<w[0]))
    return [(sum(1<<q for q,i in zip(w,v) if i&1),
             sum(1<<q for q,i in zip(w,v) if i&2),0)
            for v in product(range(4),repeat=len(w))]


def move(elements,gates,checks=CHECKS):
    for g,*w in gates:
        if g=="I":
            continue
        result=set()
        for x,z,h in elements:
            q=w[0]
            if g=="CCZ":
                sel=sum(((x>>q)&1)<<i for i,q in enumerate(w))
                for term in walsh(sel):
                    d=sum(1<<q for i,q in enumerate(w) if term>>i&1)
                    result.add((x,z^d,h))
                continue
            if g=="CX":
                a,b=w
                x^=((x>>a)&1)<<b
                z^=((z>>b)&1)<<a
            elif g=="H":
                s=((x^z)>>q)&1
                x^=s<<q
                z^=s<<q
            elif g in ("R","RX","M","MX"):
                if g=="M":
                    h^=x&(1<<q)
                if g=="MX":
                    h^=z&(1<<q)
                x&=~(1<<q)
                z&=~(1<<q)
            elif g in ("X_IF","Z_IF"):
                s=next(s for _,a,_,_,s in checks if q==a)
                if (h>>s)&1:
                    if g=="X_IF":x^=1<<q
                    else:z^=1<<q
            else:
                raise ValueError(g)
            result.add((x,z,h))
        elements=result
    return elements


def check_branch_circuit(rows):
    # Work in the monitored basis of each check. On the X check conjugating
    # every wire by H reverses every CX. Both cases reduce to exact
    # permutations of four bit registers, including the two cold meters.
    for axis,a,b,r,s in CHECKS:
        reg={a,b,r,s}
        for da,db in product(range(2),repeat=2):
            bits={a:da,b:db}
            read={}
            for row in rows:
                for g,*w in row:
                    if reg.isdisjoint(w) or g=="I":
                        continue
                    if not set(w)<=reg:
                        raise ValueError("check crosses the other detector")
                    q=w[0]
                    if g=="CX":
                        i,j=w if axis=="Z" else reversed(w)
                        bits[j]^=bits[i]
                    elif g==("R" if axis=="Z" else "RX"):
                        bits[q]=0
                    elif g==("M" if axis=="Z" else "MX"):
                        read[q]=bits.pop(q)
                    elif g==("X_IF" if axis=="Z" else "Z_IF"):
                        bits[q]^=read[s]
                    else:
                        raise ValueError("nonclassical monitored-basis gate")
            if read!={r:0,s:da^db} or bits!={a:db,b:db}:
                raise ValueError("check reveals logical data or has incorrect feedback")


def check_grade_products():
    # A product of multilinear Boolean monomials is indexed by the union.
    # Including the empty monomial tests both values at the missing origin.
    evaluation=[sum(1<<j for j in range(512) if j&v==v) for v in range(512)]
    checks=0
    for degree in (2,4):
        for i in range(512):
            if i.bit_count()>degree:
                continue
            for j in range(512):
                if j.bit_count()>2:
                    continue
                k=i|j
                word=evaluation[i]&evaluation[j]
                if k.bit_count()>degree+2 or word!=evaluation[k] or (word&1)!=int(i==j==0):
                    raise ValueError("coordinate product fails the target grade or logical bit")
                checks+=1
    return checks


def sources():
    pre,mid,post=gate_rows(True,0),check_rows(),gate_rows(True,1)
    tape=pre+mid+post
    all_sectors=[[] for _ in range(10)]
    for t,row in enumerate(tape):
        if t<len(pre):
            suffix=pre[t+1:]+mid
        elif t<len(pre)+len(mid):
            suffix=tape[t+1:len(pre)+len(mid)]
        else:
            suffix=list(reversed(post[:t-len(pre)-len(mid)+1]))
        gates=[g for layer in suffix for g in layer if g[0]!="I"]
        for op in row:
            errors=move(fault_alphabet(op),gates)
            for j,block in enumerate(PATCHES):
                for axis in range(2):
                    masks=frozenset(sum(int(bool(e[axis]&(1<<q)))<<i for i,q in enumerate(block)) for e in errors)
                    if masks!={0}:
                        all_sectors[2*j+axis].append(masks)
    return tape,all_sectors


def decoder():
    code=rotated_surface(3)
    tables=[]
    for checks,logical in ((code.hz,7),(code.hx,73)):
        chosen={}
        for w in sorted(range(512),key=lambda w:(w.bit_count(),w)):
            chosen.setdefault(tuple(odd(w&h) for h in checks),w)
        tables.append([odd((w^chosen[tuple(odd(w&h) for h in checks)])&logical) for w in range(512)])
    return tables


def cover(sites,bad):
    harmful=sum(any(bad[w] for w in s) for s in sites)
    good=[s for s in sites if not any(bad[w] for w in s)]
    @lru_cache(None)
    def conflict(a,b):
        return any(bad[i^j] for i in a for j in b)
    pairs=sum(conflict(a,b) for a,b in combinations(good,2))
    return (harmful,pairs,comb(len(good),3))


def quadratic_spectrum(m):
    # Extend an alternating matrix by one row and column. A new row in
    # its old row space leaves rank unchanged; every other row adds two.
    forms={0:1}
    for size in range(m):
        nxt=Counter()
        for r,k in forms.items():
            nxt[r]+=k*(1<<r)
            if size>r:
                nxt[r+2]+=k*((1<<size)-(1<<r))
        forms=nxt
    n=1<<m
    counts=Counter()
    for r,k in forms.items():
        delta=1<<(m-r//2)
        for s in (-1,1):
            counts[(n+s*delta)//2]+=k*(1<<r)
        counts[n//2]+=2*k*(n-(1<<r))
    return counts


@lru_cache(None)
def dual_spectrum(m):
    n=1<<m
    counts=quadratic_spectrum(m)
    nwords=sum(counts.values())
    out={}
    for w in range(1,33):
        a=sum(mult*sum((-1)**j*comb(v,j)*comb(n-v,w-j)
                       for j in range(max(0,w-n+v),min(w,v)+1))
              for v,mult in counts.items())
        k,rem=divmod(w*a,n*nwords)
        if rem or k<0:
            raise ValueError("nonintegral logical multiplicity")
        if k:
            out[w-1]=k
    return out


def outer(m,degree,q):
    n=(1<<m)-1
    if degree!=m-3:
        first=1<<(m-degree-1)
        return min(Fraction(1),comb(n,first)*q**first)
    words=dual_spectrum(m)
    total=comb(n,17)*q**17
    for w in range(17):
        hits=sum(cnt*sum(comb(d,j)*comb(n-d,w-j)
                         for j in range((d+1)//2,min(d,w)+1))
                 for d,cnt in words.items())
        total+=min(comb(n,w),hits)*q**w*(1-q)**(n-w)
    return min(Fraction(1),total)


def audit():
    check_branch_circuit(check_rows())
    monomials=check_grade_products()
    tape,sets=sources()
    tables=decoder()
    covers=[cover(v,tables[j%2]) for j,v in enumerate(sets)]
    p=Fraction(1,10000)
    q=[a*p+b*p*p+c*p**3 for a,b,c in covers]
    scale=10**30
    for _ in range(3):
        q=[Fraction(-(-outer(9,r,s)*scale//1),scale)
           for r,s in zip((2,6,2,6,4,4,2,6,6,2),q)]
    total=sum(q)
    if total>=Fraction(1,10**10):
        raise ValueError("independent cover exceeds the full target")
    return dict(native_ticks=len(tape),locations_per_tile=sum(map(len,tape)),
                monomial_products=monomials,sectors=list(map(list,covers)),audit_upper=str(total),
                scope="three m=9 graded levels; native connected CCZ, five arbitrary registers, one final recovery")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    r=audit()
    if args.verify:
        if r!=json.loads(args.verify.read_text()):
            cli.exit(2,"independent two-carry audit differs\n")
        print("Verified the native pair with an independent Walsh and weight-spectrum calculation.")
    else:
        print(json.dumps(r,indent=2))
