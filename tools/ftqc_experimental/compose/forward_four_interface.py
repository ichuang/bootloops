"""Two exact interface witnesses for appending a fourth monitored surface carry."""
import argparse
import json
from pathlib import Path

from ftqc_compose.__main__ import digest
from .protected_forward_three import LEVELS, overlap_circuit
from .active_six_three import PATCHES
from .protected_pair import gate_rows

SIDE = 15


def widen(q):
    y,x = divmod(q,12)
    return y*SIDE+x


def fourth_tape():
    first, checks, middle, monitor, last, _ = overlap_circuit()
    source = first + checks + middle + [m+g for m,g in zip(monitor,last)]
    seven = [tuple(map(widen,p)) for p in PATCHES]
    h, i = (tuple((y+r)*SIDE+x+c for r in range(3) for c in range(3))
            for x,y in ((12,9),(12,12)))
    patches = [*seven,h,i]
    data = set().union(*patches)
    prefix = [[(g,*map(widen,qs)) for g,*qs in row] +
              [("I",q) for q in sorted(set(h+i))] for row in source]
    upper,lower = seven[-1][0],seven[-1][3]
    r,s = upper-1,lower-1
    if data.intersection((r,s)):
        raise ValueError("fourth stage meters overlap data")
    check = [[("R",r),("R",s)], [("CX",upper,r),("CX",lower,s)],
             [("CX",r,s)], [("CX",upper,r)], [("M",r),("M",s)], [], [("X_IF",upper)]]
    def place(q):
        y,x = divmod(q,9)
        return (y+9)*SIDE+x+9
    suffix = []
    for t,row in enumerate(gate_rows(True,0)):
        gate = [(op,*map(place,qs)) for op,*qs in row if op!="I"]
        ops = gate+check[t]
        used = [q for _,*qs in ops for q in qs]
        if len(used)!=len(set(used)):
            raise ValueError("concurrent boundary check collides with the fourth gate")
        for _,*qs in ops:
            if any(abs(a//SIDE-b//SIDE)+abs(a%SIDE-b%SIDE)!=1 for a,b in zip(qs,qs[1:])):
                raise ValueError("fourth-stage gate leaves the adjacent grid")
        live = data|{r,s} if t<5 else data
        suffix.append(ops+[("I",q) for q in sorted(live-set(used))])
    return patches, prefix, suffix


def report():
    patches,prefix,suffix = fourth_tape()
    m,a,b,d,f = LEVELS[0]
    h = f
    if (m,a,b,d,f,h)!=(4,1,0,1,1,1):
        raise ValueError("innermost witness no longer fits input grades")
    size = 1<<m
    one = (1<<(size-1))-1
    xs = [sum(1<<(q-1) for q in range(1,size) if q & (1<<j)) for j in range(m)]
    A,D,F,H = xs
    B = one
    C = E = G = I = 0
    C ^= A&B
    E ^= C&D
    G ^= E&F
    I ^= G&H
    constants = [v.bit_count() % 2 for v in (C,E,G,I)]
    if constants != [0,0,0,1] or I != 1<<(size-2):
        raise ValueError("fourth carry full monomial no longer aliases its constant")
    # In the appended Toffoli the second root is the logical Z representative
    # of H after gathering its bottom row. See the signed fault transport test.
    pulse = next(op for op in suffix[3] if op[0]=="CCZ")
    hrow = list(patches[-2][6:])
    if pulse[2]!=hrow[0]:
        raise ValueError("fault is not at the H row-parity root")
    return dict(physical_ticks=len(prefix)+len(suffix), prefix_ticks=len(prefix),
                cell_sha256=digest(prefix+suffix), cell_locations=sum(map(len,prefix+suffix)),
                locations_in_last_gate_and_check=sum(map(len,suffix)),
                natural_input_grades="three-forward grades; H copies F, I copies G",
                alias=dict(inner_variables=m, A=xs[0],B=B,C_input=0,D=xs[1],
                           E_input=0,F=xs[2],G_input=0,H=xs[3],I_input=0,
                           intermediate_words=[C,E,G,I],
                           punctured_output_parities=constants,
                           ideal_fourth_carry_constant=0),
                degree_zero_H=dict(grid_width=SIDE,physical_tick=len(prefix)+4,
                                   physical_gate=list(pulse),site=pulse[2],
                                   fault="Z",output_surface_row=hrow,
                                   half_diamond_minimax_lower="1/10000"),
                full_adder_certified=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    row=report()
    if args.verify:
        if row!=json.loads(args.verify.read_text()):
            raise SystemExit("fourth carry interface witness mismatch")
        print("Verified fourth-stage parity alias and exposed H phase representative.")
    else:
        print(json.dumps(row,indent=2))
