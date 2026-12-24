"""Complete six-pivot physical RM15 role conversion between two one-level Toffolis."""

import argparse
import json
from collections import Counter,defaultdict
from fractions import Fraction
from math import comb
from itertools import product
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from ftqc_compose.__main__ import digest
from .cuccaro_gauge import SIMPLEX, DSPACE, ONES, six_pivots, span
from .surface_universal import schedule as toffoli, signed_columns, code_checks, step

WIDTH = 45
PATCH_X = 0b100100100
PATCH_Z = 0b111000000


def geometry():
    slots = [[] for _ in range(5)]
    for j in range(15):
        ox,oy = 9*(j%5),6*(j//5)
        for blocks,(x,y) in zip(slots,((0,0),(3,0),(3,3),(6,3),(6,6))):
            blocks.append(tuple((oy+y+r)*WIDTH+ox+x+c for r in range(3) for c in range(3)))
    live = frozenset(q for role in slots for patch in role for q in patch)
    if len(live)!=675:
        raise ValueError("patch overlap")
    return slots,live


def neighbors(q,live):
    return sorted(v for v in (q-1,q+1,q-WIDTH,q+WIDTH)
                  if v in live and abs(v%WIDTH-q%WIDTH)+abs(v//WIDTH-q//WIDTH)==1)


def schedule_gates(gates):
    last=defaultdict(int)
    layers=[]
    for op in gates:
        t=max(last[q] for q in op[1:])
        if t==len(layers):
            layers.append([])
        layers[t].append(op)
        for q in op[1:]:
            last[q]=t+1
    return layers


def adjoint_gate(op):
    return ({"S":"SDG","SDG":"S"}.get(op[0],op[0]),*op[1:])


def pivot(slots,live,u,v):
    xword={q for j,p in enumerate(slots[2]) if j in u for i,q in enumerate(p) if PATCH_X>>i&1}
    zword={q for j,p in enumerate(slots[2]) if j in v for i,q in enumerate(p) if PATCH_Z>>i&1}
    active=xword|zword
    overlap=len(xword&zword)
    if overlap%2!=1:
        raise ValueError("pivot must be anti-Hermitian")
    initial_basis=[]
    for q in sorted(xword):
        if q in zword:
            initial_basis.append(("SDG",q))
        initial_basis.append(("H",q))
    # Choose a central live site. All intermediate sites contain live logical
    # data; cancelling the parity network restores them even on dirty inputs.
    best=None
    for root in sorted(active):
        tree={root:None}
        order=[root]
        depth={root:0}
        for q in order:
            for w in neighbors(q,live):
                if w not in tree:
                    tree[w]=q
                    order.append(w)
                    depth[w]=depth[q]+1
        if not active<=tree.keys():
            raise ValueError("disconnected live-data routing graph")
        score=(max(depth[q] for q in active),sum(depth[q] for q in active),root)
        if best is None or score<best[0]:
            best=(score,root,tree,order)
    _,root,tree,order=best
    zsites=set(active)
    gates=list(initial_basis)
    for q in reversed(order[1:]):
        if q not in zsites:
            continue
        w=tree[q]
        if w not in zsites:
            gates.append(("CX",w,q))
            zsites.add(w)
        gates.append(("CX",q,w))
        zsites.remove(q)
    if zsites!={root}:
        raise ValueError("failed to collect parity")
    # Independently propagate the signed Hermitian P with convention i^s X^x Z^z.
    x=sum(1<<q for q in xword)
    z=sum(1<<q for q in zword)
    phase=overlap%4
    for gate,q,*others in gates:
        a,b=(x>>q)&1,(z>>q)&1
        if gate=="H":
            phase+=2*a*b
            x^=(a^b)<<q
            z^=(a^b)<<q
        elif gate=="SDG":
            phase-=a
            z^=a<<q
        elif gate=="CX":
            r,=others
            x^=a<<r
            z^=((z>>r)&1)<<q
    if x or z!=1<<root or phase%4:
        raise ValueError("signed physical parity is not positive Z on root")
    sign="SDG" if overlap%4==1 else "S"
    tape=schedule_gates([*gates,(sign,root),*(adjoint_gate(g) for g in reversed(gates))])
    return tape,dict(root=root,central_phase=sign,physical_pauli_weight=len(active),depth=len(tape))


def check_cosets(pivots):
    active=span(DSPACE)
    for row in pivots:
        u=sum(1<<(q-1) for q in row["u"])
        v=sum(1<<(q-1) for q in row["v"])
        if u not in active or (u&v).bit_count()%2!=1 or v.bit_count()%2:
            raise ValueError("bad gauge stabilizer signs")
        for b in (0,1):
            amplitudes=Counter()
            for w in active:
                w^=b*ONES
                amplitudes[w]+=1
                amplitudes[w^u]+=1-2*((v&(w^u)).bit_count()%2)
            want={w^(b*ONES) for w in active if (w&v).bit_count()%2==0}
            if {w for w,k in amplitudes.items() if k}!=want or any(amplitudes[w]!=2 for w in want):
                raise ValueError("signed pivot coset map failed")
        active={w for w in active if (w&v).bit_count()%2==0}
    if active!=span(SIMPLEX):
        raise ValueError("conversion leaves unfixed gauges")


def toffoli_layer(second):
    basic=toffoli()
    signed_columns(basic)
    rows=[]
    for tick in basic:
        layer=[]
        for j in range(15):
            x=9*(j%5)+3*second
            y=6*(j//5)+3*second
            for gate,*qs in tick:
                if gate!="I":
                    layer.append((gate,*[(y+q//6)*WIDTH+x+q%6 for q in qs]))
        rows.append(layer)
    return rows


def endpoint_signs(slots):
    # A physical Pauli's integer signature packs all 670 stabilizer parities
    # followed by the 10 logical parities. X and Z signatures add by XOR.
    xx=defaultdict(int)
    zz=defaultdict(int)
    patch=rotated_surface(3)
    checks=[]
    logical=[]
    for role,blocks in enumerate(slots):
        for block in blocks:
            for typ,rows in (("X",patch.hx),("Z",patch.hz)):
                for row in rows:
                    checks.append((typ,[q for i,q in enumerate(block) if row>>i&1]))
        for typ,rows,leafmask in (("X",DSPACE if role==4 else SIMPLEX,PATCH_X),
                                  ("Z",SIMPLEX if role==4 else DSPACE,PATCH_Z)):
            def support(row):
                return [q for j,block in enumerate(blocks) if row>>j&1
                        for i,q in enumerate(block) if leafmask>>i&1]
            checks.extend((typ,support(row)) for row in rows)
            logical.append((typ,support(ONES)))
    if len(checks)!=670:
        raise ValueError("wrong stabilizer dimension")
    for j,(typ,sites) in enumerate(checks+logical):
        table=zz if typ=="X" else xx
        for q in sites:
            table[q]^=1<<j
    return xx,zz,len(checks)


def edge_fault_components(pull_back):
    """Pauli span of each projected label at its local Toffoli boundary."""
    rows=toffoli()
    for t,row in enumerate(rows):
        later=rows[:t+1][::-1] if pull_back else rows[t+1:]
        for gate,*qs in row:
            for labels in product(range(4), repeat=len(qs)):
                if not any(labels):
                    continue
                x=sum((a&1)<<q for q,a in zip(qs,labels))
                z=sum((a>>1)<<q for q,a in zip(qs,labels))
                components={(x,z)}
                for layer in later:
                    for op in layer:
                        components=step(components,op)
                yield components


def edge_audit(xx,zz,slots,second):
    # The local span is an upper cover of the exact non-Clifford Fourier
    # terms. A unique logical tag for every syndrome suffices even for their
    # coherent superpositions. The inverse suffix appears only in the
    # mathematical endpoint description.
    signs=set()
    which=(2,3,4) if second else (0,1,2)
    from .surface_universal import PATCHES
    local_components=list(edge_fault_components(bool(second)))
    for j in range(15):
        xsign={}
        zsign={}
        for role,local in zip(which,PATCHES):
            for q,site in zip(local,slots[role][j]):
                xsign[q]=xx[site]
                zsign[q]=zz[site]
        def signature(x,z):
            v=0
            for mask,table in ((x,xsign),(z,zsign)):
                while mask:
                    bit=mask&-mask
                    v^=table[bit.bit_length()-1]
                    mask^=bit
            return v
        for comps in local_components:
            signs.update(signature(x,z) for x,z in comps)
    for role in set(range(5))-set(which):
        for patch in slots[role]:
            for q in patch:
                signs.update((xx[q],zz[q],xx[q]^zz[q]))
    return signs

def singleton_audit(rows,slots,live):
    xx,zz,n=endpoint_signs(slots)
    suffix_signs=edge_audit(xx,zz,slots,1)
    mask=(1<<n)-1
    variants=defaultdict(set)
    first={}
    direct=pair=None
    nloc=nmodes=0
    # Cache equivalent projected label sets while still visiting every location.
    hist=Counter()
    for time in reversed(range(len(rows))):
        layer=rows[time]
        busy={q for g in layer for q in g[1:]}
        ops=layer+[("I",q) for q in sorted(live-busy)]
        for gate,*wires in ops:
            options=[[0,xx[q],zz[q],xx[q]^zz[q]] for q in wires]
            for labels in product(range(4),repeat=len(wires)):
                if not any(labels):
                    continue
                sig=options[0][labels[0]]
                if len(wires)==2:
                    sig^=options[1][labels[1]]
                hist[sig]+=1
                s,logical=sig&mask,sig>>n
                if sig not in first:
                    first[sig]=(time,gate,list(wires),"".join("IXZY"[i] for i in labels))
                if not s and logical and direct is None:
                    direct=first[sig]
                if pair is None and variants[s]-{logical}:
                    alternate=next(iter(variants[s]-{logical}))
                    earlier=first[(alternate<<n)|s]
                    if (earlier[0],earlier[2])!=(time,list(wires)):
                        pair=[earlier,(time,gate,list(wires),"".join("IXZY"[i] for i in labels))]
                variants[s].add(logical)
        nloc+=len(ops)
        nmodes+=sum(4**(len(g)-1)-1 for g in ops)
        for gate,q,*other in layer:
            if gate=="CX":
                r,=other
                xx[q]^=xx[r]
                zz[r]^=zz[q]
            elif gate=="H":
                xx[q],zz[q]=zz[q],xx[q]
            elif gate in ("S","SDG"):
                xx[q]^=zz[q]
            else:
                raise ValueError("non-Clifford conversion gate")
    if sum(hist.values())!=nmodes:
        raise ValueError("missing singleton labels")
    prefix_signs=edge_audit(xx,zz,slots,0)
    combined=defaultdict(set)
    combined[0].add(0)
    for sig in {*prefix_signs,*suffix_signs,*hist}:
        combined[sig&mask].add(sig>>n)
    return dict(full_tape_syndromes=len(combined),
                full_tape_incompatible_syndromes=sum(len(v)>1 for v in combined.values()),
                full_tape_distinct_prefix_span_signatures=len(prefix_signs),
                full_tape_distinct_suffix_span_signatures=len(suffix_signs),locations=nloc,nonidentity_single_label_tests=nmodes,
                distinct_syndromes=len(variants),syndromes_with_incompatible_logicals=sum(len(v)>1 for v in variants.values()),
                undetectable_nontrivial_single=direct,complementary_locations=pair)


def memory_witness(slots,full):
    # Look among weight-three outer Z representatives on the first control.
    # Pick one whole inner logical-Z row in each selected patch, all idle.
    touched={q for row in full for op in row for q in op[1:]}
    good={}
    patch=rotated_surface(3)
    for j,blocks in enumerate(slots[0]):
        for i in range(3):
            physical=blocks[3*i:3*i+3]
            mask=7<<(3*i)
            if mask^PATCH_Z not in span(patch.hz):
                raise ValueError("row is not an equivalent logical Z")
            if touched.isdisjoint(physical):
                good[j]=list(physical)
                break
    for w in sorted(v^ONES for v in span(DSPACE)):
        js=[j for j in range(15) if w>>j&1]
        if len(js)==3 and all(j in good for j in js):
            break
    else:
        raise ValueError("no always-idle weight-nine logical found")
    p=Fraction(1,10000)
    def posterior(t):
        rate=(1-(1-2*p)**t)/2
        return sum(comb(9,i)*rate**i*(1-rate)**(9-i) for i in range(5,10))
    t=0
    while posterior(t)<Fraction(1,10**10):
        t+=1
    previous,first=posterior(t-1),posterior(t)
    fmt=10**24
    q=(1-(1-2*p)**len(full))/2
    den=10**18
    q=Fraction(q*den//1,den)
    e=sum(comb(9,i)*q**i*(1-q)**(9-i) for i in range(5,10))
    lower=Fraction(e*den//1,den)
    return dict(block="first ordinary control",outer_sites_one_based=[j+1 for j in js],
                nine_physical_Z_sites=[q for j in js for q in good[j]],
                independent_idle_ticks_per_site=len(full),site_odd_error_lower=str(q),
                half_diamond_lower=str(lower),first_duration_failing_strict_target=t,
                previous_duration_upper=str(Fraction(-(-previous*fmt//1),fmt)),
                first_duration_lower=str(Fraction(first*fmt//1,fmt)))


def receipt():
    slots,live=geometry()
    code_checks()
    selected=six_pivots()
    check_cosets(selected)
    tape=[]
    summaries=[]
    for row in selected:
        u={i-1 for i in row["u"]}
        v={i-1 for i in row["v"]}
        layers,stats=pivot(slots,live,u,v)
        tape+=layers
        summaries.append({**row,**stats})
    prefix=toffoli_layer(0)
    suffix=toffoli_layer(1)
    full=prefix+tape+suffix
    for layer in full:
        used=[q for gate,*qs in layer for q in qs]
        if len(used)!=len(set(used)) or set(used)-live:
            raise ValueError("invalid layer or site")
        if any(op[2] not in neighbors(op[1],live) for op in layer if op[0]=="CX"):
            raise ValueError("nonlocal CNOT")
    audit=singleton_audit(tape,slots,live)
    if audit["full_tape_incompatible_syndromes"] or audit["undetectable_nontrivial_single"]:
        raise ValueError("the endpoint fails to correct all single-location faults")
    return dict(operation="two consecutive CCX carry updates with a complete one-layer RM role switch",
                levels=1,ancillary_qubits=0,physical_data_qubits=len(live),
                rectangle=[WIDTH,21],pivots=summaries,conversion_depth=len(tape),
                full_depth=len(full),full_occupied_qubit_ticks=len(full)*len(live),
                full_physical_locations=sum(len(live)-sum(op[0]=="CX" for op in row) for row in full),
                nonidentity_full_tape_single_location_modes=sum(3*len(live)+9*sum(op[0]=="CX" for op in row) for row in full),
                gate_histogram=dict(Counter(op[0] for row in full for op in row)),
                single_fault_conversion_audit=audit,full_tape_memory_witness=memory_witness(slots,full),
                native_tape_sha256=digest(full),idle_convention="one idle on every other live data wire each tick")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    result=json.loads(json.dumps(receipt()))
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            raise SystemExit("six-pivot circuit receipt mismatch")
        print("Verified the full one-node role switch, two physical Toffolis and single-fault audit.")
    else:
        print(json.dumps(result,indent=2))
