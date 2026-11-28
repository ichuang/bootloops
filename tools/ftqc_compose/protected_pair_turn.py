"""A physical top-bit CNOT between the forward and reverse carry Toffolis."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import prod, comb
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from ftqc_codes.carry_rm import ccx_check
from ftqc_decoders.carry_bound import carry_sector_bound
from .carry_handoff import _ceil_probability
from .__main__ import digest
from . import protected_pair as pair

# Widen the last two columns of E; F occupies the site immediately to its right.
# Both Toffolis touch only column zero on E, which stays at the old junction.
def place(q):
    y,x=divmod(q,9)
    return 12*y+(6+2*(x-6) if y>=6 and x>=6 else x)


PATCHES=[tuple(map(place,b)) for b in pair.PATCHES]
PATCHES.append(tuple(q+1 for q in PATCHES[-1]))
DATA=set().union(*PATCHES)
FCX=[("CX",e,f) for e,f in zip(*PATCHES[-2:])]
METERS=set(map(place,pair.METERS))


def tape():
    def remap(layer):
        return [(g,*map(place,q)) for g,*q in layer if g!="I"]
    def fill(ops,live):
        used=[q for _,*qs in ops for q in qs]
        if len(set(used))!=len(used) or not set(used)<=live:
            raise ValueError("overlapping or out-of-layout operands")
        for g,*qs in ops:
            if g in ("CX","CCZ") and any(abs(a//12-b//12)+abs(a%12-b%12)!=1 for a,b in zip(qs,qs[1:])):
                raise ValueError("nonlocal pulse")
        return ops+[("I",q) for q in sorted(live-set(used))]
    start=[fill(remap(row),DATA) for row in pair.gate_rows(True,0)]
    checks=[fill(remap(row),DATA|METERS if t<=4 else DATA) for t,row in enumerate(pair.check_rows())]
    end=[fill(remap(row),DATA) for row in pair.gate_rows(True,1)]
    return start,checks,end,[fill(FCX,DATA)],end


def active(x,z,flips,rows):
    # Convert the native linear indexing to the active-check transport's grid
    # for the 5 common roles; store the other data's Pauli separately.
    back={place(q):q for q in pair.DATA|pair.METERS}
    def mapping(w,ids):
        return sum(((w>>q)&1)<<r for q,r in ids.items())
    xr,zr,br=(mapping(v,back) for v in (x,z,flips))
    physical=[[(g,*(back[q] for q in qs)) for g,*qs in row if qs[0] in back] for row in rows]
    xo,zo=pair.active_response(xr,zr,br,physical)
    inv={r:q for q,r in back.items()}
    fm=sum(1<<q for q in PATCHES[-1])
    return mapping(xo,inv)|(x&fm),mapping(zo,inv)|(z&fm)


def compressed():
    start,checks,second,central,_=tape()
    e,f=PATCHES[-2:]
    attach=dict(zip(e,f))
    layers=[]
    for layer in second[:3]:
        ops=[g for g in layer if g[0]!="I"]
        partner=[(g,*(attach[x] for x in qs)) for g,*qs in ops if qs[0] in attach]
        used={x for _,*qs in ops+partner for x in qs}
        layers.append(ops+partner+[("I",q) for q in sorted(DATA-used)])
    reverse_edges=set(e[::3])
    toggle=[("CX",f,e) if e in reverse_edges else ("CX",e,f) for _,e,f in FCX]
    busy={x for _,*qs in toggle for x in qs}
    center=toggle+[("I",q) for q in sorted(DATA-busy)]
    return start,checks,layers,second[3],center

def projected_covers(start,checks,end,pullback):
    """Visit physical locations; pull each suffix fault to the shared cut."""
    locs=[]
    for t,row in enumerate(start+checks+end):
        for op in row:
            modes=pair.native_modes(op)
            if t<len(start):
                terms={(x,z) for x,z,_ in modes}
                for layer in start[t+1:]:
                    for g in layer:
                        terms=pair.transport(terms,g)
                terms={active(x,z,0,checks) for x,z in terms}
                later=[]
            elif t<len(start)+len(checks):
                terms={active(x,z,f,checks[t-len(start)+1:]) for x,z,f in modes}
                later=[]
            else:
                k=t-len(start)-len(checks)
                terms={(x,z) for x,z,_ in modes}
                later=pullback(k)
            for layer in later:
                for g in layer:
                    terms=pair.transport(terms,g)
            locs.append(terms)
    sources=[[] for _ in range(12)]
    for terms in locs:
        for i,patch in enumerate(PATCHES):
            for ax in range(2):
                masks=frozenset(sum(((a[ax]>>q)&1)<<j for j,q in enumerate(patch)) for a in terms)
                if masks!={0}:
                    sources[2*i+ax].append(masks)
    code=rotated_surface(3)
    tabs=[pair.recovery_table(code.hz,7),pair.recovery_table(code.hx,73)]
    return [pair.count_cover(s,tabs[i%2]) for i,s in enumerate(sources)]


def covers():
    start,checks,prep,ccz,copy=compressed()
    end=prep+[ccz,copy,ccz]+prep[::-1]
    return projected_covers(start,checks,end,lambda k:end[:k+1][::-1])


LEVELS=((9,2,2,2),(7,1,1,2),(8,2,2,2),(9,2,2,2),(7,2,2,1))


def held_bank(ticks,coords,levels=LEVELS):
    # Distinct idle opportunities for every qubit at every tick. Mark a site
    # if any idle fails; a logical-sector adversary may choose any submask.
    code=rotated_surface(3)
    site=1-(1-pair.P)**ticks
    histories=[]
    for axis,(checks,logical) in enumerate(((code.hz,7),(code.hx,73))):
        table=pair.recovery_table(checks,logical)
        bad=[w for w in range(512) if any(err&~w==0 and fail for err,fail in enumerate(table))]
        q=sum(site**w.bit_count()*(1-site)**(9-w.bit_count()) for w in bad)
        q=_ceil_probability(q)
        path=[str(q)]
        for m,a,_,_ in levels:
            q=_ceil_probability(carry_sector_bound(m,m-a-1 if axis else a,q,independent=True))
            path.append(str(q))
        histories.append(path)
    count=1025-6  # reserve even the literal operand's high bit and carry-in
    risk=count*sum(Fraction(h[-1]) for h in histories)
    return dict(spectators=count,sites=9*count*coords,idle_locations=9*count*coords*ticks,
                per_patch_sector_histories=histories,spectator_half_diamond_upper=str(risk))


def report():
    start,checks,prep,ccz,copy=compressed()
    proof=covers()
    qs=[Fraction(c["upper"]) for c in proof]
    histories=[]
    for m,a,b,d in LEVELS:
        c,e=a+b,a+b+d
        roles=(a,b,c,d,e,e)
        if not all(ccx_check(m,u,v,w)["valid"] for u,v,w in ((a,b,c),(c,d,e))):
            raise ValueError("outer gates violate polynomial multiplication degrees")
        new=[]
        for j,q in enumerate(qs):
            degree=roles[j//2]
            if j%2:
                degree=m-1-degree
            new.append(_ceil_probability(carry_sector_bound(m,degree,q,independent=True)))
        qs=new
        histories.append(list(map(str,qs)))
    upper=sum(qs)
    tape=start+checks+prep+[ccz,copy,ccz]+prep[::-1]
    coords=prod(2**r[0]-1 for r in LEVELS)
    bank=held_bank(len(tape),coords)
    bank["whole_interval_upper"]=str(upper+Fraction(bank["spectator_half_diamond_upper"]))
    bank["whole_interval_peak_qubits"]=58*coords+bank["sites"]
    return dict(operation="two forward carry Toffolis, central top sum and first reverse Toffoli",
                menu="native-CCZ",p=str(pair.P),upper=str(upper),
                target_achieved=upper<Fraction(1,10**10),coordinates=coords,
                occupied_qubits=58*coords,reserved_rectangle_sites=108*coords,
                physical_ticks=len(tape),physical_locations=sum(map(len,tape))*coords,
                leaf_signature=digest(tape),spectrum_degrees_m_a_b_d=list(map(list,LEVELS)),
                leaf_sector_covers=proof,outer_sector_histories=histories,
                boundary="six arbitrary ideally encoded input registers; one mathematical terminal recovery",
                optional_literal_register_bank=bank,complete_adder_certificate=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    result=report()
    if args.verify:
        if json.loads(args.verify.read_text())!=result:
            raise SystemExit("turnaround receipt mismatch")
        print("Verified the two carries, central sum and first reverse Toffoli.")
    else:
        print(json.dumps(result,indent=2))
