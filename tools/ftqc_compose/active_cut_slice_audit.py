"""Independent signed-operation and probability audit for the 512-bit top-slice commands."""
import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from .cuccaro_top_slice import arithmetic, patch_cnot
from .surface_universal import PATCHES, ROOTS, schedule
from .active_cut_pair_audit import fault_alphabet, move, cover, decoder, outer


def patch_word(patch,mask):
    return sum(1<<q for j,q in enumerate(patch) if mask>>j&1)


def clifford(x,z,s,rows):
    for layer in rows:
        for g,q,*w in layer:
            a,b=(x>>q)&1,(z>>q)&1
            if g=="H":
                s+=2*a*b
                x^=(a^b)<<q
                z^=(a^b)<<q
            elif g=="CX":
                r=w[0]
                x^=a<<r
                z^=((z>>r)&1)<<q
            elif g!="I":
                raise ValueError("invalid CNOT template gate")
    return x,z,s%4


def gate_templates(native):
    code=rotated_surface(3)
    xx=[patch_word(p,73) for p in PATCHES]
    zz=[patch_word(p,7) for p in PATCHES]
    templates=[]
    for a,b in ((0,1),(1,2)):
        tape=patch_cnot(a,b)
        # The two Clifford unitaries have identical signed action on all
        # 54 physical Pauli generators; hence they differ by one scalar.
        ctl=sum(1<<j for j in PATCHES[a][-3:])
        tgt=xx[b]
        for q in set().union(*PATCHES):
            for x,z in ((1<<q,0),(0,1<<q)):
                expected=(x^(tgt if (x&ctl).bit_count()%2 else 0),
                          z^(ctl if (z&tgt).bit_count()%2 else 0),0)
                if clifford(x,z,0,tape)!=expected:
                    raise ValueError("signed physical logical CNOT differs")
        if (ctl^zz[a]) not in {patch_word(PATCHES[a],s) for s in group(code.hz)}:
            raise ValueError("control parity differs from logical Z")
        templates.append((tape,([a],b)))
    cc=schedule()
    if native:
        live=set().union(*PATCHES)
        cc=cc[:3]+[[("CCZ",*ROOTS)]+[("I",q) for q in sorted(live-set(ROOTS))]]+cc[-3:]
    zlines=[PATCHES[0][-3:],PATCHES[1][-3:],PATCHES[2][::3]]
    active=sum((list(r) for r in zlines),[])
    for row in (cc[0],cc[-1]):
        if {q for g,q,*_ in row if g=="H"}!=set(zlines[-1]):
            raise ValueError("CCX basis toggle incomplete")
    for vals in product(range(2),repeat=9):
        bits=dict(zip(active,vals))
        orig=bits.copy()
        phase=0
        for layer in cc[1:-1]:
            for g,q,*w in layer:
                if g=="CX":bits[w[0]]^=bits[q]
                elif g in ("T","TDG"):phase+=(1 if g=="T" else -1)*bits[q]
                elif g=="CCZ":phase+=4*bits[q]*bits[w[0]]*bits[w[1]]
                elif g!="I":raise ValueError(g)
        truth=all(sum(orig[j] for j in r)%2 for r in zlines)
        if bits!=orig or phase%8!=4*truth:
            raise ValueError("CCX signed physical truth table failed")
    templates.append((cc,([0,1],2)))
    return templates


def group(rows):
    out={0}
    for r in rows:out|={r^h for h in out}
    return out


def truth(tape,templates,cmd):
    # Canonicalize order only inside a parallel layer; its operations are disjoint.
    normalize=lambda rows:[sorted(r) for r in rows]
    tape=normalize(tape)
    choices=[(normalize(t),op) for t,op in templates]
    gates=[]
    while tape:
        for t,op in choices:
            if tape[:len(t)]==t:
                gates.append(op)
                tape=tape[len(t):]
                break
        else:
            touched={q for g,q,*_ in tape[0] if g=="X"}
            if any(g[0] not in ("X","I") for g in tape[0]) or not touched:
                raise ValueError("unrecognized physical operation")
            for j,p in enumerate(PATCHES):
                if set(p[::3])<=touched:
                    touched-=set(p[::3])
                    gates.append(([],j))
            if touched:
                raise ValueError("X mask is not an exact positive logical X")
            tape=tape[1:]
    for k in range(8):
        out=k
        for c,t in gates:
            if all((out>>q)&1 for q in c):out^=1<<t
        if out!=(k+cmd)%8:
            raise ValueError("complete command has the wrong permutation")


def move_both(terms,g):
    if g[0] in ("T","TDG"):
        # T conjugation leaves Z fixed while X and Y have a two-term span.
        q=g[1]
        out=set(terms)
        out.update((x,z^(1<<q),h) for x,z,h in terms if x>>q&1)
        return out
    if g[0] in ("X","I"):
        # Conjugation by X changes only scalar Pauli phases. Keeping the
        # whole span is conservative even when amplitudes interfere.
        return terms
    return move(terms,[g])


def leaf(rows):
    sets=[[] for _ in range(6)]
    for t,r in enumerate(rows):
        suffix=[g for l in rows[t+1:] for g in l if g[0] not in ("I","X")]
        for op in r:
            terms=fault_alphabet(op)
            for g in suffix:terms=move_both(terms,g)
            for j,patch in enumerate(PATCHES):
                for k in range(2):
                    s=frozenset(sum(((e[k]>>q)&1)<<i for i,q in enumerate(patch)) for e in terms)
                    if s!={0}:sets[2*j+k].append(s)
    tabs=decoder()
    p=Fraction(1,10000)
    a=[]
    for k,sites in enumerate(sets):
        u,v,w=cover(sites,tabs[k%2])
        a.append(u*p+v*p**2+w*p**3)
    # All other registers have one independent idle per data site per tick.
    idle=36*(1-(1-p)**len(rows))**2
    return a+[idle,idle]


def audit(native=False):
    templates=gate_templates(native)
    allrows=[arithmetic(j,native) for j in range(8)]
    for j,t in enumerate(allrows):
        truth(t,templates,j)
        for row in t:
            wires=[q for _,*qs in row for q in qs]
            if len(wires)!=27 or len(set(wires))!=27:
                raise ValueError("active leaf site census differs")
    errs=[leaf(t) for t in allrows]
    scale=10**32
    for h in range(1,7):
        errs=[[Fraction(-(-outer(7,d,p)*scale//1),scale)
               for p,d in zip(e,(2,4,2,4,4,2,2,4))] for e in errs]
        bounds=[sum(e[:6])+509*sum(e[6:]) for e in errs]
        if max(bounds)<Fraction(1,10**10):
            return dict(menu="native" if native else "primary",truth_columns=64,
                        levels=h,max_ticks=max(map(len,allrows)),
                        qubits=512*9*127**h,upper=str(max(bounds)))
    raise ValueError("independent bound did not reach target")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=[audit(False),audit(True)]
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            parser.exit(2,"top-slice independent audit differs\n")
        print("Verified the physical signed action and full-register bound for eight commands on both menus.")
    else:
        print(json.dumps(result,indent=2))
