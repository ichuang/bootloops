"""Independent exhaustive tests of the joint high-to-low reverse-sum encoding."""
import argparse
from itertools import combinations, product
from math import prod
import json
from pathlib import Path


def evaluations(m,degree):
    # Construct evaluation words directly from multilinear coefficients at
    # non-origin points, using lexicographic subsets of variables.
    words=[0]
    for k in range(1,degree+1):
        for monomial in combinations(range(m),k):
            row=sum(int(all(x>>i&1 for i in monomial))<<(x-1) for x in range(1,1<<m))
            words.extend(w^row for w in words.copy())
    return set(words)


def check(m,lo,hi):
    n=(1<<m)-1
    one=(1<<n)-1
    low=evaluations(m,lo)
    high=evaluations(m,hi)
    if not low<high or one in high:
        raise ValueError("invalid local logical spaces")
    reps=set()
    pending=high.copy()
    while pending:
        v=min(pending)
        reps.add(v)
        pending.difference_update(w^v for w in low)
    # Decode each supported physical word to its local protected bit and
    # a gauge representative. Use arbitrary complex logical amplitudes.
    decode={b*one^r^u:(b,r) for b,r,u in product((0,1),reps,low)}
    alpha={(0,0):(1,2),(0,1):(-3,4),(1,0):(2,-5),(1,1):(-4,-1)}
    good={}
    for c,d in product((0,1),repeat=2):
        for u,v in product(high,low):
            a,b=c*one^u,d*one^v
            good[a,a^b]=alpha[c,d]
    def predicted(corrupt=False):
        out={}
        for a,(yc,r) in decode.items():
            for b,(yd,s) in decode.items():
                if s!=r:
                    continue
                z=alpha[yc,yd^yc]
                if corrupt and yc and r:
                    z=(-z[0],-z[1])
                out[a,b]=z
        return out
    # Directly construct the factored output in time linear in its support.
    expected={}
    for yc,yd,r,u,v in product((0,1),(0,1),reps,low,low):
        expected[yc*one^r^u,yd*one^r^v]=alpha[yc,yd^yc]
    if expected!=good or len(good)!=4*len(high)*len(low):
        raise ValueError("physical output fails the coherent tensor factorization")
    if m<=3 and (predicted()!=good or predicted(True)==good):
        raise ValueError("logical-gauge phase mutation escaped")
    # Enumerate every local Pauli of each CSS sector, evaluating its action
    # directly on computational representatives and both logical labels.
    dressed_x=[]; dressed_z=[]
    for w in range(1,1<<n):
        if w in decode and decode[w][0]==1:
            if not all(decode[a^w][0]==1-b for a,(b,_) in decode.items()):
                raise ValueError("X sign depends on gauge")
            dressed_x.append(w.bit_count())
        if w.bit_count()%2 and all((w&v).bit_count()%2==0 for v in low):
            # A fixed gauge block has constant phase at c=0, opposite at
            # c=1 because every pair differs by exactly the all-ones word.
            dressed_z.append(w.bit_count())
    dx,dz=min(dressed_x),min(dressed_z)
    if (dx,dz)!=((1<<(m-hi))-1,(1<<(lo+1))-1):
        raise ValueError("wrong local dressed distances")
    return dict(m=m,low=lo,high=hi,gauge_dimension=len(reps),
                joint_computational_terms=len(good),dressed_X=dx,dressed_Z=dz,
                minimum_X_count=dressed_x.count(dx),minimum_Z_count=dressed_z.count(dz))


def crossed(extra):
    # Cross the two three-site codes in opposite order. H has even words
    # independently in each triple; L repeats each of three bits, constrained
    # to even parity. The second control adds one shared nonzero generator.
    inner=(0,3,5,6)
    h={u|(v<<3)|(w<<6) for u,v,w in product(inner,repeat=3)}
    l={sum(7<<(3*i) for i in range(3) if a>>i&1) for a in inner}
    if extra:
        l.update(a^3 for a in l.copy())
    j=h&l
    both={a^b for a,b in product(h,l)}
    if h<=l or l<=h or 511 in both:
        raise ValueError("invalid crossed control")
    reps={min(a^v for v in j) for a in h}
    if len(reps)*len(j)!=len(h):
        raise ValueError("bad quotient representatives")
    observed=set()
    target=set()
    for c,d in product((0,1),repeat=2):
        for u,v in product(h,l):
            a=c*511^u;b=d*511^v
            observed.add((a,a^b,c,d))
        for r,v,w in product(reps,j,l):
            target.add((c*511^r^v,(c^d)*511^r^w,c,d))
    if observed!=target:
        raise ValueError("crossed mixed levels do not factor")
    def zx(phase,source):
        dx=min((511^v).bit_count() for v in source)
        dz=min(w.bit_count() for w in range(1,512) if w.bit_count()%2 and
               all((w&v).bit_count()%2==0 for v in phase))
        return [dx,dz]
    return dict(coordinates=9,shared_generators_added=int(extra),H=len(h),L=len(l),J=len(j),
                common_gauge_dimension=len(reps),verified_terms=len(observed),
                C_dressed_XZ=zx(j,h),D_dressed_XZ=zx(l,both))


def report():
    levels=[(3,0,1,1),(6,2,0,0),(6,0,2,3),(5,4,0,0),(9,1,2,0),(9,1,3,4)]
    dx=3*prod(2**(m-max(a+b,d))-1 for m,a,b,d in levels)
    dz=3*prod(2**(min(a+b,d)+1)-1 for m,a,b,d in levels)
    return dict(scope="ideal high-to-low CNOT output encoding on an arbitrary logical pair",
                producer_levels=levels,nested_local_dressed_lower_X=dx,nested_local_dressed_lower_Z=dz,
                checks=[check(3,1,2),check(4,1,2)],crossed=[crossed(False),crossed(True)],
                future_nonlinear_handoff_certified=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    r=report()
    if args.verify:
        if json.loads(args.verify.read_text())!=json.loads(json.dumps(r)):
            cli.exit(2,"subsystem audit mismatch\n")
        print("Verified coherent reverse-sum gauge factorization and local dressed distances.")
    else:
        print(json.dumps(r,indent=2))
