"""A decoder-independent moving-carry obstruction in the actively monitored two-Toffoli circuit."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from .active_six import bridge, embed, report as active_report
from .cuccaro_gauge import DSPACE, SIMPLEX, six_pivots, span
from .cuccaro_six_pivots import PATCH_X, PATCH_Z, geometry, pivot


STEP = 309  # zero-based converter step
CUT_WORD = ((419,"X"),(464,"X"),(500,"Z"),(509,"Z"))


def transport(word, rows):
    x,z = word
    for row in rows:
        for gate, q, *others in row:
            a,b = (x>>q)&1,(z>>q)&1
            if gate == "CX":
                t, = others
                x ^= a<<t
                z ^= ((z>>t)&1)<<q
            elif gate == "H":
                x ^= (a^b)<<q
                z ^= (a^b)<<q
            elif gate in ("S","SDG"):
                z ^= a<<q
            else:
                raise ValueError("non-Clifford gate in conversion")
    return x,z


def block_labels(word, slots, dual_roles):
    x,z = word
    patch = rotated_surface(3)
    result = []
    for k,reg in enumerate(slots):
        outer_x=outer_z=0
        for j,leaf in enumerate(reg):
            a=sum(((x>>q)&1)<<i for i,q in enumerate(leaf))
            b=sum(((z>>q)&1)<<i for i,q in enumerate(leaf))
            if any((a&h).bit_count()%2 for h in patch.hz) or any((b&h).bit_count()%2 for h in patch.hx):
                raise ValueError("nonzero inner syndrome")
            outer_x |= ((a&PATCH_Z).bit_count()%2)<<j
            outer_z |= ((b&PATCH_X).bit_count()%2)<<j
        sx,sz = (DSPACE,SIMPLEX) if k in dual_roles else (SIMPLEX,DSPACE)
        if any((outer_z&s).bit_count()%2 for s in sx) or any((outer_x&s).bit_count()%2 for s in sz):
            raise ValueError("nonzero outer syndrome")
        xsites=[j+1 for j in range(15) if outer_x>>j&1]
        zsites=[j+1 for j in range(15) if outer_z>>j&1]
        result.append(dict(outer_x=xsites,outer_z=zsites,
                           logical="IXZY"[(len(xsites)%2)+2*(len(zsites)%2)]))
    return result


def report():
    slots,live=geometry()
    tape=[]
    for row in six_pivots():
        ops,_=pivot(slots,live,{q-1 for q in row["u"]},{q-1 for q in row["v"]})
        tape.extend(ops)
    word=tuple(sum(1<<q for q,axis in CUT_WORD if axis==a) for a in ("X","Z"))
    ingress=block_labels(transport(word,reversed(tape[:STEP+1])),slots,{2,4})
    egress=block_labels(transport(word,tape[STEP+1:]),slots,{4})
    for labels in (ingress,egress):
        if [v["logical"] for v in labels] != ["I","I","X","I","I"]:
            raise ValueError("candidate does not implement carry X")
    expanded=list(bridge(tape[STEP]))
    layer=expanded[-1]
    labels={}
    for q,axis in CUT_WORD:
        data=embed(q)
        op=next((op for op in layer if data in op[1:]),("I",data))
        labels.setdefault(op,["I"]*(len(op)-1))[op[1:].index(data)]=axis
    if len(labels) != 4:
        raise ValueError("unexpected physical cut segmentation")
    # Directly add the lesser mass of every disjoint complementary pair.
    p=Fraction(1,10000)
    m=len(labels)
    mass=lambda k:p**k*(1-p)**(m-k)
    error=sum(min(mass(w.bit_count()),mass(m-w.bit_count())) for w in range(1<<(m-1)))
    active=active_report()
    return dict(source_step_zero_based=STEP,active_tape_sha256=active["native_tape_sha256"],
                one_based_native_tick=active["end_of_conversion_step_309_one_based_tick"],
                source_pauli=dict(CUT_WORD),native_faults=[dict(gate=list(g),label="".join(v)) for g,v in labels.items()],
                ingress=ingress,egress=egress,independent_rate=str(p),half_diamond_lower=str(error),
                target_excluded=error>=Fraction(1,10**10))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    r=json.loads(json.dumps(report()))
    if args.verify:
        if r!=json.loads(args.verify.read_text()):
            parser.exit(2,"active carry-cut certificate differs\n")
        print("Verified the four-location logical carry cut.")
    else:
        print(json.dumps(r,indent=2))
