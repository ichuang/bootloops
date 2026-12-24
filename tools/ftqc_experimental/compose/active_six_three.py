"""Three consecutive native surface carry gates with two active physical handoffs."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import prod
import json
from pathlib import Path

from ftqc_codes.carry_rm import ccx_check
from ftqc_codes.codes import rotated_surface
from ftqc_decoders.carry_bound import carry_sector_bound
from ftqc_compose.__main__ import digest
from .carry_handoff import _ceil_probability
from .protected_pair import check_rows, count_cover, gate_rows, native_modes, transport
from .surface_universal import recovery_table

SIDE=12
PATCHES=tuple(tuple((r+y)*SIDE+c+x for y in range(3) for x in range(3))
              for c,r in ((0,0),(3,0),(3,3),(6,3),(6,6),(9,6),(9,9)))
DATA=set().union(*PATCHES)

def lift(q,delta):
    return SIDE*(q//9+delta)+q%9+delta

def shifted(rows,delta):
    result=[]
    for row in rows:
        moved=[(op,*[lift(q,delta) for q in qs]) for op,*qs in row]
        used=[q for op,*qs in moved for q in qs]
        if len(set(used))!=len(used):
            raise ValueError("overlapping operations")
        for op,*qs in moved:
            if len(qs)>1 and any(abs(a//SIDE-b//SIDE)+abs(a%SIDE-b%SIDE)!=1
                                 for a,b in zip(qs,qs[1:])):
                raise ValueError("nonlocal gate")
        result.append(moved+[("I",q) for q in sorted(DATA-set(used))])
    return result

def circuit(native):
    return [shifted(gate_rows(native,0),0),shifted(check_rows(),0),
            shifted(gate_rows(native,1),0),shifted(check_rows(),3),
            shifted(gate_rows(native,1),3)]

def advance(terms,rows,feedback):
    # Pauli signs and branch amplitudes can be discarded when bounding a
    # linear span. Every measurement in this check is deterministic on the
    # ideal data. Error-induced record differences remain in the frame.
    for row in rows:
        for op in row:
            g,q,*rest=op
            if g=="I":
                continue
            mask=1<<q
            if g in ("M","MX","R","RX"):
                terms={(x&~mask,z&~mask, b^((x if g=="M" else z)&mask) if g in ("M","MX") else b)
                       for x,z,b in terms}
            elif g in ("X_IF","Z_IF"):
                m=1<<feedback[q]
                terms={(x^(mask if g=="X_IF" and b&m else 0),z^(mask if g=="Z_IF" and b&m else 0),b)
                       for x,z,b in terms}
            else:
                terms={(u,v,b) for x,z,b in terms for u,v in transport({(x,z)},op)}
    return terms

def leaf_groups(native):
    from .protected_pair import CHECKS
    blocks=circuit(native)
    a,b,d,e,f=blocks
    feedback={lift(x,delta):lift(s,delta) for _,x,_,_,s in CHECKS for delta in (0,3)}
    rows=a+b+d+e+f
    cut=len(rows)-len(f)
    @lru_cache(None)
    def suffix(t,x,z,flips):
        if t>=cut:
            return frozenset({(x,z)})
        out=set()
        for u,v,w in advance({(x,z,flips)},(rows[t],),feedback):
            out.update(suffix(t+1,u,v,w))
        return frozenset(out)

    groups=[]
    for t,row in enumerate(rows):
        for op in row:
            terms=set()
            for x,z,flips in native_modes(op):
                if t<cut:
                    terms.update(suffix(t+1,x,z,flips))
                else:
                    terms.update((x,z) for x,z,_ in advance({(x,z,flips)}, reversed(rows[cut:t+1]),feedback))
            groups.append(frozenset(terms))
    return rows,groups

def covers(native):
    rows,groups=leaf_groups(native)
    sources=[Counter() for i in range(14)]
    for terms in groups:
        for j,patch in enumerate(PATCHES):
            for axis in (0,1):
                masks=frozenset(sum((term[axis]>>q&1)<<k for k,q in enumerate(patch)) for term in terms)
                if masks!={0}:
                    sources[2*j+axis][masks]+=1
    code=rotated_surface(3)
    tables=[recovery_table(code.hz,7),recovery_table(code.hx,73)]
    return rows,[count_cover(list(s.elements()),tables[i%2]) for i,s in enumerate(sources)]

def degrees(inputs):
    a,b,d,f=inputs
    return [a,b,a+b,d,a+b+d,f,a+b+d+f]

def triple_bound(covers,levels):
    errors=[Fraction(c["upper"]) for c in covers]
    trace=[]
    for m,inputs in levels:
        ds=degrees(inputs)
        for j in (0,2,4):
            if not ccx_check(m,*ds[j:j+3])["valid"]:
                raise ValueError("illegal graded role assignment")
        errors=[_ceil_probability(carry_sector_bound(m,ds[i//2] if i%2==0 else m-1-ds[i//2],q,independent=True))
                for i,q in enumerate(errors)]
        trace.append(list(map(str,errors)))
    return min(Fraction(1),sum(errors)),trace


def idle_bound(rows):
    from .cuccaro_gauge import span
    from .cuccaro_screen import patch_ambiguity
    patch=rotated_surface(3)
    touched={q for row in rows for g,*qs in row if g!="I" for q in qs}
    passive={}
    for j in (0,1,3,5,6):
        target=j==6
        strings=([0b010010010,0b100100100] if target else [7,7<<3])
        stabilizers=span(patch.hx if target else patch.hz)
        if strings[0]^strings[1] not in stabilizers:
            raise ValueError("surface representatives inequivalent")
        if any((s&opp).bit_count()%2!=1 for s in strings for opp in ([7] if target else [73])):
            raise ValueError("surface representatives have wrong logical action")
        selected=[[q for i,q in enumerate(PATCHES[j]) if s>>i&1] for s in strings]
        if any(q in touched for string in selected for q in string):
            raise ValueError("logical row exposed to an active operation")
        passive[str(j)]=selected
    p=Fraction(1,10000)
    q=(1-(1-2*p)**len(rows))/2
    # Downward rounding of both monotone input arguments preserves the bound.
    grid=10**30
    q=Fraction(q*grid//1,grid)
    e=patch_ambiguity(9,q)
    odd=Fraction((2*e*(1-e))*grid//1,grid)
    if odd<Fraction(1,10**10):
        raise ValueError("two-string exclusion does not reach the target")
    return dict(physical_rows_in_each_coordinate=passive,idle_ticks=len(rows),odd_site_probability_lower=str(q),
                two_equivalent_strings_half_diamond_lower=str(odd),
                input_minimum_degree=2,output_minimum_codimension=3,
                minimum_one_layer_m=11,minimum_one_layer_coordinates=2047)

def report():
    rows,cs=covers(True)
    profiles=[(7,(1,1,2,1)),(8,(1,2,2,1)),(9,(2,1,2,2)),(9,(2,2,2,2))]
    examples=[]
    for m,degs in profiles:
        upper,trace=triple_bound(cs,[(m,degs)])
        examples.append(dict(m=m,degrees=degrees(degs),sector_upper=trace[0],joint_upper=str(upper)))
    return dict(primitive="CCX(A,B;C), active C checks, CCX(C,D;E), active E checks, CCX(E,F;G)",
                menu="native connected three-site CCZ",p="1/10000",physical_depth=len(rows),
                peak_occupied_per_coordinate=max(sum(len(op)-1 for op in row) for row in rows),
                locations_per_coordinate=sum(map(len,rows)),native_tape_sha256=digest(rows),
                leaf_sector_covers=cs,sampled_finite_upper_bounds=examples,necessary_one_layer_conditions=idle_bound(rows),
                full_strict_upper_certificate=False)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    r=report()
    if args.verify:
        if json.loads(args.verify.read_text())!=r:
            parser.exit(2,"three-carry receipt mismatch\n")
        print("Verified the full native three-carry circuit, its finite bounds and its one-layer exclusion.")
    else:
        print(json.dumps(r,indent=2))
