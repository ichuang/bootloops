"""The first reverse Cuccaro sum enters a joint graded CSS output code."""
import argparse
from fractions import Fraction
import json
from math import prod
from pathlib import Path

from ftqc_codes.carry_rm import code_parameters, make_code
from .cuccaro_gauge import span
from .protected_pair_turn import DATA, PATCHES, projected_covers, compressed, held_bank
from ftqc_compose.__main__ import digest
from .carry_handoff import _ceil_probability
from ftqc_decoders.carry_bound import carry_sector_bound


def cleanup():
    a=PATCHES[2][6:9]
    b=PATCHES[3][::3]
    first=[("CX",a[0],a[1]),("CX",b[1],b[0])]
    second=[("CX",a[1],a[2]),("CX",b[2],b[1])]
    ops=[first,second,[("CX",a[2],b[2])],second,first]
    rows=[]
    for op in ops:
        used=[q for _,*qs in op for q in qs]
        if len(used)!=len(set(used)) or any(abs(i//12-j//12)+abs(i%12-j%12)!=1 for _,i,j in op):
            raise ValueError("invalid reverse sum geometry")
        rows.append(op+[("I",q) for q in sorted(DATA-set(used))])
    return rows


def fill(ops):
    used=[q for _,*qs in ops for q in qs]
    if len(set(used))!=len(used) or not set(used)<=DATA:
        raise ValueError("invalid matching")
    for gate,*qs in ops:
        if gate in ("CX","CCZ") and any(abs(a//12-b//12)+abs(a%12-b%12)!=1 for a,b in zip(qs,qs[1:])):
            raise ValueError("nonlocal gate")
    return ops+[("I",q) for q in sorted(DATA-set(used))]


def fused():
    start,checks,prep,ccz,copy=compressed()
    gate=next(g for g in ccz if g[0]=="CCZ")
    _,u,v,w=gate
    d0,d1,d2=PATCHES[3][::3]
    if v!=d2:
        raise ValueError("unexpected parity root")
    layers=[fill([g for g in prep[0] if g[0]!="I"]+[("CX",d1,d0)]),*prep[1:],fill([("CX",d2,d1)])]
    reverse_sum=fill([("CX",u,v)])
    end=layers+[ccz,copy,ccz,reverse_sum]+layers[::-1]
    def pull(k):
        if k<len(layers)+2:
            return end[:k+1][::-1]
        top=dict(zip(*PATCHES[-2:]))[w]
        return end[len(layers)+3:k+1][::-1]+[copy,[("CCZ",u,v,top)]]+layers[::-1]
    return start,checks,end,pull


def coset_check():
    # Ground the coupled-gauge claim on a shorter pair, independent of the
    # projected fault simulator. Enumerate every positive computational term.
    m,l,h=3,1,2
    low=set(span(make_code(m,l).hx))
    high=set(span(make_code(m,h).hx))
    one=(1<<((1<<m)-1))-1
    if not low<high or one in high:
        raise ValueError("invalid CSS gauge tower")
    reps={min(w^u for u in low) for w in high}
    translates={tuple(sorted(w^k for k in low)) for w in reps}
    samples=0
    for c in (0,1):
        for d in (0,1):
            actual={(c*one^u,d*one^v^c*one^u) for u in high for v in low}
            expected={(c*one^u,(c^d)*one^v) for t in translates for u in t for v in t}
            if expected!=actual or len(actual)!=len(low)*len(high):
                raise ValueError("coupled subsystem coset or normalization differs")
            samples+=len(actual)
    # A single wrong X/Z logical on either local subsystem can be realized
    # by a high-degree nonzero-constant X or a shortened-low-orthogonal Z.
    dx=min(w.bit_count() for w in (one^u for u in high))
    dz=min(w.bit_count() for w in range(one+1) if w.bit_count()%2 and
           all((w&u).bit_count()%2==0 for u in low))
    if (dx,dz)!=(code_parameters(m,h)["d_x"],code_parameters(m,l)["d_z"]):
        raise ValueError("wrong subsystem distances")
    # Also test crossing stabilizer spaces, as in the compiled levels.
    a=set(span([3,5]))
    b=set(span([3,9]))
    j=a&b
    rr={min(w^u for u in j) for w in a}
    if a<=b or b<=a or 31 in {x^y for x in a for y in b}:
        raise ValueError("invalid crossing-space control")
    crossing=0
    for c in (0,1):
        for d in (0,1):
            actual={(c*31^u,(c^d)*31^u^v) for u in a for v in b}
            want={(c*31^r^i,(c^d)*31^r^v) for r in rr for i in j for v in b}
            if actual!=want or len(want)!=len(a)*len(b):
                raise ValueError("crossing spaces lost a logical column or a norm")
            crossing+=len(want)
    return dict(m=m,low=l,high=h,coupled_computational_terms=samples,
                crossing_space_terms=crossing,
                shared_gauge_cosets=len(reps),single_block_subsystem_dx=dx,single_block_subsystem_dz=dz)


def report():
    start,checks,end,pull=fused()
    proof=projected_covers(start,checks,end,pull)
    qs=[Fraction(r["upper"]) for r in proof]
    dx=dz=3  # ordinary rotated surface leaf
    hist=[]
    levels=((3,0,1,1),(6,2,0,0),(6,0,2,3),(5,4,0,0),(9,1,2,0),(9,1,3,4))
    for m,a,b,d in levels:
        h=a+b
        dx*=code_parameters(m,max(h,d))["d_x"]
        dz*=code_parameters(m,min(h,d))["d_z"]
        degrees=(a,b,h,d,h+d,h+d)
        ys=[]
        for j,q in enumerate(qs):
            r=degrees[j//2]
            ys.append(_ceil_probability(carry_sector_bound(m,m-1-r if j%2 else r,q,independent=True)))
        qs=ys
        hist.append(list(map(str,qs)))
    upper=min(Fraction(1),sum(qs))
    coords=prod(2**m-1 for m,*_ in levels)
    bank=held_bank(len(start+checks+end),coords,levels)
    bank["whole_interval_upper"]=str(min(Fraction(1),upper+Fraction(bank["spectator_half_diamond_upper"])))
    bank["whole_interval_peak_qubits"]=58*coords+bank["sites"]
    # At the second inside-out level A can carry u=x1 whereas D's
    # zero-constant degree-zero representative is identically zero.
    m,a,b,d=levels[1]
    u=sum(1<<(j-1) for j in range(1,1<<m) if j&1)
    if d!=0 or a<1 or u not in make_code(m,a).hx:
        raise ValueError("bad next-reverse gauge witness")
    return dict(next_reverse_gauge_witness=dict(level=2,zero_representative_of_A=str(u),
                B_gauge=0,D_gauge=0,C_plus_D_gauge_if_logical_B_zero="0",
                C_plus_D_gauge_if_logical_B_one=str(u)),
                menu="native-CCZ",scope="two forward carries, active carry checks, central sum, first reverse Toffoli and reverse CNOT from C into D",
                finite_control=coset_check(),output="C and D have independent logical qubits and correlated gauge cosets",
                individual_subsystem_d_x_lower=dx,individual_subsystem_d_z_lower=dz,
                levels=list(map(list,levels)),p="1/10000",depth=len(start+checks+end),
                occupied_qubits=58*coords,optional_literal_register_bank=bank,
                elementary_tape_sha256=digest(start+checks+end),leaf_covers=proof,
                histories=hist,segment_half_diamond_upper=str(upper),target_achieved=upper<Fraction(1,10**10),
                full_adder_certified=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    row=report()
    if args.verify:
        if json.loads(args.verify.read_text())!=row:
            raise SystemExit("reverse CNOT subsystem receipt mismatch")
        print("Verified the coupled output code and its circuit-level screen.")
    else:
        print(json.dumps(row,indent=2))
