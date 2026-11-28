"""Noisy compatible-plaquette extraction interleaved with an actual two-carry tape."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from ftqc_codes.codes import rotated_plaquettes, rotated_surface
from ftqc_faults.audit.library import surface
from .cuccaro_gauge import six_pivots, span, DSPACE, ONES
from .cuccaro_six_pivots import geometry, pivot, toffoli_layer, WIDTH, check_cosets
from .surface_universal import code_checks

# Translate the integer checkerboard so that every site fits in an unsigned ID.
STRIDE=80

def site(x,y):
    if not -3<=x<77 or not -47<=y<28:
        raise ValueError("site outside layout")
    return (y+47)*STRIDE+x+3

def xy(q):
    return q%STRIDE-3,q//STRIDE-47

def embed(q):
    x,y=q%WIDTH,q//WIDTH
    return site(x+y,y-x)

def multiply(a,b):
    x,z,s=a
    u,v,t=b
    return x^u,z^v,(s+t+2*((z&u).bit_count()%2))%4


class InverseTableau:
    def __init__(self, live, slots):
        self.x={q:(1<<q,0,0) for q in live}
        self.z={q:(0,1<<q,0) for q in live}
        code=rotated_surface(3)
        self.basis={}
        for reg in slots:
            for patch in reg:
                for h in code.hx:
                    self.add(sum(1<<q for i,q in enumerate(patch) if h>>i&1),0)
                for h in code.hz:
                    self.add(0,sum(1<<q for i,q in enumerate(patch) if h>>i&1))
        self.cached={}

    def add(self,x,z):
        # The binary CSS row spaces have independent reductions.
        v=x or z
        which=bool(z)
        while v:
            k=(which,v.bit_length()-1)
            if k not in self.basis:
                self.basis[k]=v
                return
            v^=self.basis[k]

    def is_member(self,x,z):
        for which,v in ((False,x),(True,z)):
            while v:
                w=self.basis.get((which,v.bit_length()-1))
                if w is None:
                    return False
                v^=w
        return True

    def outcome(self,kind,supp):
        cols=self.x if kind=="X" else self.z
        word=(0,0,0)
        for q in supp:
            word=multiply(word,cols[q])
        if word not in self.cached:
            x,z,phase=word
            self.cached[word]=(phase//2 if phase in (0,2) and self.is_member(x,z) else None)
        return self.cached[word]

    def advance(self,layer):
        for g,q,*rest in layer:
            if g=="CX":
                t,=rest
                self.x[q]=multiply(self.x[q],self.x[t])
                self.z[t]=multiply(self.z[q],self.z[t])
            elif g=="H":
                self.x[q],self.z[q]=self.z[q],self.x[q]
            elif g in ("S","SDG"):
                x,z,k=multiply(self.x[q],self.z[q])
                self.x[q]=(x,z,(k+(-1 if g=="S" else 1))%4)
            else:
                raise ValueError("unexpected converter gate")


def checks(slots):
    standard=surface(3,1,"Z").ticks[1:-1]
    out=[]
    for role,reg in enumerate(slots):
        for j,patch in enumerate(reg):
            x0,y0=patch[0]%WIDTH,patch[0]//WIDTH
            for h,(kind,(r,c),cells) in enumerate(rotated_plaquettes(3)):
                meter=site(x0+y0+c+r-1, y0-x0+r-c)
                supp=tuple(patch[i] for i in cells.values())
                tape=[]
                for row in standard:
                    ops=[]
                    for op in row:
                        if op.name!="I" and 9+h in op.qs:
                            qs=tuple(meter if q==9+h else embed(patch[q]) for q in op.qs)
                            ops.append((op.name,*qs))
                    tape.append(ops)
                color=((x0//3)+(y0//3))%2
                out.append((role,j,kind,supp,meter,color,tape))
    return out


def bridge(layer):
    single=[]
    batches=[]
    for gate,q,*others in layer:
        a=embed(q)
        if gate!="CX":
            single.append((gate,a))
            continue
        b=embed(others[0])
        ax,ay=xy(a)
        bx,by=xy(b)
        if abs(ax-bx)!=1 or abs(ay-by)!=1:
            raise ValueError("source CNOT not physically adjacent before embedding")
        candidates=(site(ax,by),site(bx,ay))
        for used,ws in batches:
            m=next((c for c in candidates if c not in used),None)
            if m is not None:
                break
        else:
            used,ws=set(),[]
            batches.append((used,ws))
            m=candidates[0]
        used.add(m)
        ws.append((a,m,b))
    rows=[]
    for _,ws in batches:
        left=[("CX",a,m) for a,m,b in ws]
        right=[("CX",m,b) for a,m,b in ws]
        rows.extend([left,right,left,right])
    if not rows:
        rows=[[]]
    rows[0]=rows[0]+single
    return rows


def extraction(checks_with_signs):
    result=[]
    for color in range(2):
        group=[c for c,sign in checks_with_signs if c[5]==color]
        if group:
            result.extend([op for c in group for op in c[6][t]] for t in range(6))
    return result


def ambiguity(times,p=Fraction(1,10000)):
    # Keep one ambiguous (weight-one,weight-two) local complement pair on
    # each of the three rows. All other fault choices may be given away.
    flag=3*p*(1-p)
    den=10**24
    # Repeated downward rounding controls denominator growth.
    chance=Fraction(0)
    for _ in range(times):
        chance=Fraction((chance+(1-chance)*flag)*den//1,den)
    return chance**3*(3*p*p*(1-p)+p**3)


def report(period=4):
    if type(period)!=int or period<1:
        raise ValueError("positive extraction spacing required")
    slots,old=geometry()
    code_checks()
    pivots=six_pivots()
    check_cosets(pivots)
    conversion=[]
    for p in pivots:
        conversion.extend(pivot(slots,old,{j-1 for j in p["u"]},{j-1 for j in p["v"]})[0])
    blocks=(toffoli_layer(0),conversion,toffoli_layer(1))
    plaquettes=checks(slots)
    live={embed(q) for q in old}
    for rows in blocks:
        for row in rows:
            for gates in bridge(row):
                live.update(q for op in gates for q in op[1:])
    live.update(c[4] for c in plaquettes)
    inv=InverseTableau(old,slots)
    witness={embed(q) for j in (0,1,2) for q in slots[0][j][:3]}
    if len(witness)!=9 or (ONES^7) not in span(DSPACE):
        raise ValueError("nine-site word is not the ordinary outer logical")
    hash_tape=sha256()
    hash_records=sha256()
    stats=Counter()
    sampled=Counter()
    plusminus=Counter()
    opportunities=0
    cut_tick=None
    sample_row_detections=Counter()
    def emit(layer,safe):
        nonlocal opportunities
        used=[q for op in layer for q in op[1:]]
        if len(set(used))!=len(used) or set(used)-live:
            raise ValueError("simultaneous site collision")
        for op,*qs in layer:
            if op=="CX" and sum(abs(a-b) for a,b in zip(xy(qs[0]),xy(qs[1])))!=1:
                raise ValueError("nonlocal native CNOT")
            stats[op]+=1
        stats["I"]+=len(live)-len(used)
        stats["ticks"]+=1
        hash_tape.update(json.dumps(layer,separators=(",",":")).encode()+b"\n")
        if safe and witness.isdisjoint(used):
            opportunities+=1
        if safe and witness.intersection(used):
            raise ValueError("claimed passive rows touched by computational gate")
    for epoch,rows in enumerate(blocks):
        touched={q for row in rows for op in row for q in op[1:]}
        for t,row in enumerate(rows):
            for ops in bridge(row):
                emit(ops,True)
            if epoch==1 and t==309:
                cut_tick=stats["ticks"]
            if epoch==1:
                inv.advance(row)
            if (t+1)%period and t!=len(rows)-1:
                continue
            selected=[]
            for c in plaquettes:
                role,j,kind,supp,meter,color,_=c
                if epoch==1:
                    sign=inv.outcome(kind,supp)
                else:
                    sign=0 if touched.isdisjoint(supp) else None
                if sign is not None:
                    selected.append((c,sign))
                    sampled[role]+=1
                    plusminus[sign]+=1
                    if kind=="X":
                        for q in supp:
                            if embed(q) in witness:
                                sample_row_detections[embed(q)]+=1
                    hash_records.update(f"{epoch},{t},{role},{j},{meter},{sign}\n".encode())
            for layer in extraction(selected):
                # Only sample the new faults at arithmetic boundaries. During
                # extraction the measurements may distinguish two subsets;
                # each complete local projective instrument commutes with
                # the *full* individual three-site logical row.
                emit(layer,False)
    duration=stats.pop("ticks")
    locations=sum(stats.values())
    if locations!=len(live)*duration-stats["CX"]:
        raise ValueError("idle census mismatch")
    lower=ambiguity(opportunities)
    return dict(input="five ideally encoded one-level ordinary/dual registers and arbitrary reference",
                primary_noise_rate="1/10000",extraction_spacing_source_ticks=period,
                source_depths=list(map(len,blocks)),measured_checks_by_register=list(sampled[i] for i in range(5)),
                positive_ideal_records=plusminus[0],negative_ideal_records=plusminus[1],
                end_of_conversion_step_309_one_based_tick=cut_tick,
                witness_site_X_checks_by_site=[sample_row_detections[q] for q in sorted(witness)],
                native_tape_sha256=hash_tape.hexdigest(),ideal_record_sha256=hash_records.hexdigest(),
                reserved_sites=len(live),depth=duration,qubit_ticks=len(live)*duration,locations=locations,
                gates=dict(stats),physical_witness_sites=sorted(witness),sampled_fault_ticks=opportunities,
                any_decoder_half_diamond_lower=str(lower),fails_target=lower>=Fraction(1,10**10))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    args=cli.parse_args()
    r=report()
    if args.verify:
        if r!=json.loads(args.verify.read_text()):
            cli.exit(2,"active carry-pair receipt differs\n")
        print("Verified active extraction and its undetectable outer phase ambiguity.")
    else:
        print(json.dumps(r,indent=2))
