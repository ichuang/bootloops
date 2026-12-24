"""End-to-end constant-specialized Cuccaro addition on the top three of 512 input bits."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from ftqc_compose.__main__ import digest
from .carry_handoff import _ceil_probability
from ftqc_decoders.carry_bound import carry_sector_bound
from .protected_pair import count_cover, native_modes, transport
from .surface_universal import PATCHES, ROOTS, recovery_table, schedule, signed_columns

LIVE = set().union(*PATCHES)
P = Fraction(1, 10000)


def layer(ops):
    used = [q for _,*qs in ops for q in qs]
    if not set(used) <= LIVE or len(used) != len(set(used)):
        raise ValueError("illegal patch matching")
    for g,*qs in ops:
        if g in ("CX","CCZ") and any(abs(a%6-b%6)+abs(a//6-b//6)!=1 for a,b in zip(qs,qs[1:])):
            raise ValueError("nonlocal gate")
    return ops + [("I",q) for q in sorted(LIVE-set(used))]


def patch_cnot(control,target):
    ctl,tgt = PATCHES[control],PATCHES[target]
    # Both representatives end at adjacent corners. The target X basis turns
    # the joint logical operation into a controlled phase of three-bit parities.
    a = tuple(ctl[i] for i in ((6,7,8) if control==0 else (8,7,6)))
    b = tuple(tgt[i] for i in ((0,3,6) if control==0 else (6,3,0)))
    had = [("H",q) for q in b]
    prep = [[("CX",v[k],v[k+1]) for v in (a,b)] for k in range(2)]
    cz = [[("H",b[-1])],[("CX",a[-1],b[-1])],[("H",b[-1])]]
    return [layer(r) for r in (had,*prep,*cz,*reversed(prep),had)]


def patch_x(wires):
    return layer([("X",PATCHES[w][i]) for w in wires for i in (0,3,6)])


def arithmetic(command,native):
    if type(command) is not int or not 0 <= command < 8:
        raise ValueError("top command must fit three bits")
    low,mid,high = (command>>j&1 for j in range(3))
    rows = []
    if low:
        if mid:
            rows.append(patch_x([0,1]))
        ccx = schedule()
        signed_columns(ccx)
        if native:
            ccx = [*ccx[:3],layer([("CCZ",*ROOTS)]),*ccx[-3:]]
        rows.extend(ccx)
        if mid:
            rows.append(patch_x([0,1]))
        rows.extend(patch_cnot(0,1))
    elif mid:
        rows.extend(patch_cnot(1,2))
    toggles = [i for i,b in enumerate((low,mid,high^(mid&low))) if b]
    if toggles:
        rows.append(patch_x(toggles))
    return rows


def physical_covers(rows):
    # At most one coherent nonlinear gate. Transport each site's complete error
    # span to the actual output. No inverse gate appears in this decoder.
    code=rotated_surface(3)
    tables=[recovery_table(code.hz,7),recovery_table(code.hx,73)]
    sources=[[] for _ in range(6)]
    for t,row in enumerate(rows):
        for op in row:
            terms={(x,z) for x,z,_ in native_modes(op)}
            for later in rows[t+1:]:
                for gate in later:
                    if gate[0] not in ("I","X"):
                        terms=transport(terms,gate)
            for j,patch in enumerate(PATCHES):
                for axis in range(2):
                    modes=frozenset(sum(((term[axis]>>q)&1)<<i for i,q in enumerate(patch))
                                    for term in terms)
                    if modes!={0}:
                        sources[2*j+axis].append(modes)
    return [count_cover(s,tables[i%2]) for i,s in enumerate(sources)]


def report(native=False):
    width=512
    rows=[]
    for cmd in range(8):
        gates=arithmetic(cmd,native)
        covers=physical_covers(gates)
        depth=len(gates)
        # Every other patch, on the same layout for all public commands,
        # has nine independent lines. Distance three corrects one line.
        dirty=1-(1-P)**depth
        held=36*dirty**2
        errs=[Fraction(c["upper"]) for c in covers]+[held,held]
        rows.append(dict(command=cmd,ticks=depth,tape_sha256=digest(gates),
                         active_leaf_locations=sum(map(len,gates)),leaf_sector_covers=covers,
                         leaf_sector_upper=list(map(str,errs)),levels=[]))
    cells=1
    for _ in range(6):
        cells*=127
        for row in rows:
            before=row["levels"][-1] if row["levels"] else row["leaf_sector_upper"]
            values=[]
            for s,(q,degree) in enumerate(zip(before,(2,4,2,4,4,2,2,4))):
                values.append(_ceil_probability(carry_sector_bound(7,degree,Fraction(q),independent=True)))
            row["levels"].append(list(map(str,values)))
            row["whole_upper"]=str(sum(values[:6])+(width-3)*sum(values[6:]))
        if max(Fraction(row["whole_upper"]) for row in rows) < Fraction(1,10**10):
            break
    upper=max(Fraction(row["whole_upper"]) for row in rows)
    qubits=9*width*cells
    depth=max(row["ticks"] for row in rows)
    return dict(width=width,menu="native-CCZ" if native else "Clifford+T",
                commands="a=k*2^509 for k=0,...,7",full_word_arbitrary_reference=True,
                all_addends_certified=False,code="rotated d3 leaves; graded punctured RM(7) layers, degrees 2,2,4 and spectator degree 2",
                levels=len(rows[0]["levels"]),cells=cells,p=str(P),worst_half_diamond_upper=str(upper),
                target_achieved=upper<Fraction(1,10**10),peak_qubits=qubits,max_ticks=depth,
                max_qubit_ticks=depth*qubits,rows=rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native",action="store_true")
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=report(args.native)
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            parser.exit(2,"top-slice circuit differs\n")
        print("Verified all eight full-register command channels.")
    else:
        print(json.dumps(result,indent=2))
