"""Two surface-patch Toffolis with active carry checks and graded outer codes."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import comb, prod
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from ftqc_codes.carry_rm import carry_profile
from ftqc_decoders.carry_bound import carry_sector_bound
from ftqc_compose.__main__ import digest
from .surface_universal import ROOTS, code_checks, recovery_table, schedule, signed_columns, step
from .carry_handoff import _ceil_probability

P = Fraction(1, 10_000)
PATCHES = tuple(tuple(9*(r+y)+c+x for y in range(3) for x in range(3))
                for c,r in ((0,0),(3,0),(3,3),(6,3),(6,6)))
DATA = set().union(*PATCHES)
# Two disjoint boundary checks on C, each with two disposable meters.
CHECKS = (("Z",PATCHES[2][0],PATCHES[2][3],29,38),
          ("X",PATCHES[2][6],PATCHES[2][7],57,58))
METERS = {q for _,_,_,r,s in CHECKS for q in (r,s)}


def fill(ops,live):
    occupied = [q for g,*qs in ops for q in qs]
    if len(set(occupied)) != len(occupied) or not set(occupied)<=live:
        raise ValueError("overlapping gates or wrong site")
    for g,*qs in ops:
        if g in ("CX","CCZ") and any(abs(q//9-r//9)+abs(q%9-r%9) != 1 for q,r in zip(qs,qs[1:])):
            raise ValueError("nonlocal interaction")
    return ops+[("I",q) for q in sorted(live-set(occupied))]


def gate_rows(native,second):
    rows = schedule()
    signed_columns(rows)
    if native:
        rows = rows[:3]+[[("CCZ",*ROOTS)]]+rows[-3:]
    def place(q):
        return (q//6+3*second)*9+q%6+3*second
    return [fill([(g,*map(place,qs)) for g,*qs in layer if g!="I"],DATA) for layer in rows]


def check_rows():
    rows = [[] for _ in range(7)]
    code = rotated_surface(3)
    for axis,a,b,r,s in CHECKS:
        support = (1<<PATCHES[2].index(a))|(1<<PATCHES[2].index(b))
        if support not in (code.hz if axis=="Z" else code.hx):
            raise ValueError("active check is not a positive carry stabilizer")
        reset,read,feedback = ("R","M","X_IF") if axis=="Z" else ("RX","MX","Z_IF")
        cx = (lambda i,j: ("CX",i,j)) if axis=="Z" else (lambda i,j: ("CX",j,i))
        rows[0].extend([(reset,r),(reset,s)])
        rows[1].extend([cx(a,r),cx(b,s)])
        rows[2].append(cx(r,s))
        rows[3].append(cx(a,r))
        rows[4].extend([(read,r),(read,s)])
        rows[6].append((feedback,a))
    return [fill(ops, DATA|METERS if i<=4 else DATA) for i,ops in enumerate(rows)]


def active_response(x,z,flips,remaining):
    """Clifford propagation relative to ideal + check outcomes on encoded input."""
    for row in remaining:
        for g,q,*args in row:
            bit = 1<<q
            if g=="CX":
                r,=args
                x ^= ((x>>q)&1)<<r
                z ^= ((z>>r)&1)<<q
            elif g in ("R","RX","M","MX"):
                if g in ("M","MX"):
                    flips ^= (x if g=="M" else z)&bit
                x &= ~bit
                z &= ~bit
            elif g in ("X_IF","Z_IF"):
                meter = next(s for _,a,_,_,s in CHECKS if a==q)
                if flips>>meter&1:
                    if g=="X_IF":
                        x ^= bit
                    else:
                        z ^= bit
            elif g!="I":
                raise ValueError(g)
    return x,z


def transport(components,op):
    if op[0]!="CCZ":
        return step(components,op)
    terms=set()
    for x,z in components:
        free={0}
        for q in op[1:]:
            if (x>>q)&1:
                for r in op[1:]:
                    if r!=q:
                        free |= {w^(1<<r) for w in free}
        terms.update((x,z^w) for w in free)
    return terms


def native_modes(op):
    g,*qs=op
    if g in ("M","MX"):
        return [(0,0,0),(0,0,1<<qs[0])]
    return [(sum((a&1)<<q for a,q in zip(v,qs)),sum((a>>1)<<q for a,q in zip(v,qs)),0)
            for v in product(range(4),repeat=len(qs))]


def leaf_modes(native):
    left,right = gate_rows(native,0),gate_rows(native,1)
    active = check_rows()
    rows = left+active+right
    location_modes = []
    @lru_cache(None)
    def through_check(x,z):
        return active_response(x,z,0,active)
    for t,row in enumerate(rows):
        for op in row:
            modes=native_modes(op)
            if len(left)<=t<len(left)+len(active):
                terms={active_response(x,z,b,active[t-len(left)+1:]) for x,z,b in modes}
            else:
                terms={(x,z) for x,z,_ in modes}
                after=left[t+1:] if t<len(left) else right[:t-len(left)-len(active)+1][::-1]
                for layer in after:
                    for gate in layer:
                        terms=transport(terms,gate)
                if t<len(left):
                    terms={through_check(x,z) for x,z in terms}
            location_modes.append(terms)
    return rows,location_modes


def leaf_sources(native):
    rows,location_modes=leaf_modes(native)
    sources=[[] for _ in range(10)]
    for terms in location_modes:
        for j,patch in enumerate(PATCHES):
            for ax in range(2):
                masks=frozenset(sum(((a[ax]>>q)&1)<<i for i,q in enumerate(patch)) for a in terms)
                if masks!={0}:
                    sources[2*j+ax].append(masks)
    return rows,sources


def count_cover(sources,table):
    groups=Counter(sources)
    safe=[(s,n) for s,n in groups.items() if not any(table[x] for x in s)]
    singles=sum(groups.values())-sum(n for _,n in safe)
    pairs=0
    for j,(s,n) in enumerate(safe):
        for k,(t,m) in enumerate(safe[:j+1]):
            if any(table[a^b] for a in s for b in t):
                pairs+=comb(n,2) if j==k else n*m
    triples=comb(sum(n for _,n in safe),3)
    return dict(single=singles,pair=pairs,triple=triples,
                locations=len(sources),upper=str(singles*P+pairs*P**2+triples*P**3))


def report(native=True,levels=None):
    if levels is None:
        levels=[(9,2)]*3
    rows,sources=leaf_sources(native)
    code=rotated_surface(3)
    code_checks()
    tables=[recovery_table(code.hz,7),recovery_table(code.hx,73)]
    covers=[count_cover(s,tables[i%2]) for i,s in enumerate(sources)]
    errors=[Fraction(c["upper"]) for c in covers]
    values=[]
    for m,r in levels:
        params=carry_profile(m,r)
        new=[]
        for j,q in enumerate(errors):
            degree=params["degrees"][j//2]
            if j%2:
                degree=m-degree-1
            new.append(_ceil_probability(carry_sector_bound(m,degree,q,independent=True)))
        errors=new
        values.append(list(map(str,errors)))
    upper=min(Fraction(1),sum(errors))
    leaves=prod(2**m-1 for m,_ in levels)
    return dict(menu="native-CCZ" if native else "Clifford+T",p=str(P),degrees_levels=levels,
                primitive="CCX(A,B;C), active measured X and Z stabilizers on C, CCX(C,D;E)",
                basis="all five inputs arbitrary and reference entangled; one terminal recovery",
                active_feedback=[list(c) for c in CHECKS],depth=len(rows),occupied_peak_qubits=49*leaves,
                bounding_rectangle_sites=81*leaves,logical_coordinate_cells=leaves,
                physical_locations=sum(map(len,rows))*leaves,leaf_sha256=digest(rows),leaf_covers=covers,
                sector_bounds=values,half_diamond_upper=str(upper),target_achieved=upper<Fraction(1,10**10),
                complete_cuccaro_certificate=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--primary",action="store_true")
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    result=json.loads(json.dumps(report(not args.primary)))
    if args.verify:
        if json.loads(args.verify.read_text())!=result:
            raise SystemExit("protected pair receipt mismatch")
        print("Verified the two protected Toffolis and active carry checks.")
    else:
        print(json.dumps(result,indent=2))
