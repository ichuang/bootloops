"""Distributed cold-cat gauge measurement between two surface-based carry gates."""
import argparse
from collections import Counter, deque
from fractions import Fraction
import json
from pathlib import Path
from ftqc_compose.__main__ import digest
from .cuccaro_gauge import DSPACE, SIMPLEX, ONES, six_pivots, span
from .cuccaro_six_pivots import geometry, toffoli_layer, WIDTH, PATCH_Z, PATCH_X
from .active_cut import block_labels

STRIDE=2*WIDTH+1
HEIGHT=43

def pos(q):
    return (2*(q//WIDTH))*STRIDE+2*(q%WIDTH)


def neighbors(q):
    return [v for v in (q-1,q+1,q-STRIDE,q+STRIDE) if 0<=v<HEIGHT*STRIDE and abs(q%STRIDE-v%STRIDE)+abs(q//STRIDE-v//STRIDE)==1]


def lifted_ccx(which):
    tape=[]
    for row in toffoli_layer(which):
        bridge=[]
        unary=[]
        for g,a,*other in row:
            if other:
                b=other[0]
                i,j=pos(a),pos(b)
                bridge.append((i,(i+j)//2,j))
            else:
                unary.append((g,pos(a)))
        if bridge:
            for k in range(4):
                tape.append((unary if not k else [])+
                            [("CX",u,v) for i,m,j in bridge for u,v in [(i,m) if k%2==0 else (m,j)]])
        else:
            tape.append(unary)
    return tape


def cat_round(slots,data,pivot):
    word=lambda idx,mask: sorted(q for j in idx for i,q in enumerate(slots[2][j-1]) if mask>>i&1)
    target=word(pivot["v"],PATCH_Z)
    fix=word(pivot["u"],PATCH_X)
    probes={pos(q)+1:q for q in target}
    # Minimize the greatest distance to an attached probe across candidate roots.
    root=min(probes,key=lambda q:(max(abs(q%STRIDE-v%STRIDE)+abs(q//STRIDE-v//STRIDE)
                                      for v in probes),q))
    parent={root:None}
    todo=deque([root])
    while todo and not probes.keys()<=parent.keys():
        q=todo.popleft()
        for v in neighbors(q):
            if v not in data and v not in parent:
                parent[v]=q
                todo.append(v)
    if not probes.keys()<=parent.keys():
        raise ValueError("cannot connect probe meters")
    tree={root}
    for v in probes:
        while v not in tree:
            tree.add(v)
            v=parent[v]
    clock={root:0}
    fans=[]
    for q,v in parent.items():
        if q in tree and v is not None:
            t=clock[v]
            if t==len(fans):
                fans.append([])
            fans[t].append(("CX",v,q))
            clock[q]=clock[v]=t+1
    # A leaf-wise CZ synthesized by H on data, CX from probe, H on data.
    # No routing qubit couples to the data. All tree nodes participate in the X readout.
    h=[("H",pos(q)) for q in target]
    tape=[[("RX" if q==root else "R",q) for q in sorted(tree)],*fans,h,
          [("CX",m,pos(q)) for m,q in probes.items()],h,
          [("MX",q) for q in sorted(tree)]]
    # Pairwise XOR fan-in and fan-out of the sign under the benchmark's
    # two-input/disjoint classical operations, no measurement postselection.
    service=(len(tree)-1).bit_length()+(len(fix)-1).bit_length()
    tape.extend([[] for _ in range(service)])
    tape.append([("X_IF",pos(q)) for q in fix])
    hooks=[]
    for t,row in enumerate(fans,1):
        for _,a,b in row:
            subtree={b}
            for v,w in parent.items():
                if w in subtree:
                    subtree.add(v)
            support=tuple(sorted(probes[q] for q in subtree&probes.keys()))
            if support:
                hooks.append((support,t,a,b))
    return tape,tree,hooks,dict(cold_cat_qubits=len(tree),probe_legs=len(probes),fanout_depth=len(fans),
                               classical_parity_and_distribution_ticks=service)


def locate_hook_obstruction(slots,all_hooks):
    # Z errors on these particular factory locations commute with all later
    # gauge observations after propagation from the cat. Search specifically
    # the cat-X hooks, excluding all data faults and spectator idles.
    from .cuccaro_six_pivots import endpoint_signs
    _,zz,n=endpoint_signs(slots)
    sxmask=(1<<n)-1
    modes={}
    for sites,t,a,b in all_hooks:
        sig=0
        for q in sites:
            sig^=zz[q]
        if sig:
            modes.setdefault(sig,(sites,t,a,b))
    seen={0:(0,())}
    def check(sig,faults):
        key=sig&sxmask
        if key not in seen:
            seen[key]=(sig,faults)
        elif seen[key][0]!=sig:
            pick=seen[key][1]+faults
            odd=[f for f in dict.fromkeys(pick) if pick.count(f)%2]
            return hook_result(slots,odd)
        return None
    for sig,f in modes.items():
        witness=check(sig,(f,))
        if witness:
            return witness
    for a,fa in modes.items():
        for b,fb in modes.items():
            if a<b:
                witness=check(a^b,(fa,fb))
                if witness:
                    return witness
    return None


def hook_result(slots,modes):
    z=0
    faults=[]
    for sites,t,a,b in modes:
        for q in sites:
            z^=1<<q
        faults.append(dict(one_based_tick=t,gate=["CX",a,b],label="IX",physical_data_Z=list(sites)))
    logical=block_labels((0,z),slots,{4})
    if [r["logical"] for r in logical]!=["I","I","Z","I","I"]:
        raise ValueError("hook obstruction does not give carry Z")
    p=Fraction(1,10000)
    m=len(faults)
    mass=lambda k:p**k*(1-p)**(m-k)
    bound=sum(min(mass(k.bit_count()),mass(m-k.bit_count())) for k in range(1<<(m-1)))
    return dict(native_faults=faults,terminal_carry_logical="Z",half_diamond_lower=str(bound))


def report():
    slots,live=geometry()
    data={pos(q) for q in live}
    tape=lifted_ccx(0)
    coupons=[]
    epoch=[]
    area=set(data)
    space=span(DSPACE)
    smaller=span(SIMPLEX)
    dual_min=min((v^ONES).bit_count() for v in space)
    for pivot in six_pivots():
        r,tree,hooks,stats=cat_round(slots,data,pivot)
        coupons.extend((s,len(tape)+t+1,a,b) for s,t,a,b in hooks)
        tape+=r
        area.update(tree)
        u=sum(1<<(j-1) for j in pivot["u"])
        v=sum(1<<(j-1) for j in pivot["v"])
        reduced={w for w in space if not ((w&v).bit_count()%2)}
        if u not in space or (u&v).bit_count()%2!=1 or not smaller<=reduced:
            raise ValueError("invalid gauge branch")
        # Confirm both signs and both logical columns, including physical X feedback.
        for bit in range(2):
            for sign in range(2):
                column={w^bit*ONES for w in space if (((w^bit*ONES)&v).bit_count()%2)==sign}
                if {w^(sign*u) for w in column}!={w^bit*ONES for w in reduced}:
                    raise ValueError("gauge sign changed the logical bit")
        space=reduced
        epoch.append(stats)
    tape+=lifted_ccx(1)
    if space!=smaller:
        raise ValueError("conversion incomplete")
    gates=Counter()
    for layer in tape:
        wires=[q for op in layer for q in op[1:]]
        if len(wires)!=len(set(wires)):
            raise ValueError("site collision")
        area.update(wires)
        for op,*qs in layer:
            gates[op]+=1
            if op=="CX" and qs[1] not in neighbors(qs[0]):
                raise ValueError("nonlocal gate")
    gates["I"]=len(area)*len(tape)-sum(gates.values())-gates["CX"]
    return dict(reserved_sites=len(area),ticks=len(tape),peak_qubit_ticks=len(area)*len(tape),
                area="data plus all used cold/bridge sites reserved throughout; one noisy idle otherwise",
                native_tape_sha256=digest(tape),locations=sum(gates.values()),gate_counts=gates,
                cold_gauge_rounds=epoch,minimum_snapshot_physical_logical_support_in_conversion=3*dual_min,
                snapshot_scope="resolved gauge branches and coherent data couplings, excluding faults during cat creation or faulty classical records",
                cold_cat_hook_search=locate_hook_obstruction(slots,coupons),full_target_certified=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    result=json.loads(json.dumps(report()))
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            cli.exit(2,"cold-cat carry conversion receipt mismatch\n")
        print("Verified the cold-cat switch and its factory fault test.")
    else:
        print(json.dumps(result,indent=2))
