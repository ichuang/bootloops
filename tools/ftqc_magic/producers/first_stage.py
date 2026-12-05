"""Check the d5 input endpoint via independent physical syndrome tomography.

This reads the literal 42-wire prefix, removes unprepared spectators, relabels
the remaining physical sites by their explicit coordinates, and contracts all
Pauli expectations of each syndrome block from the raw gates.
"""
import argparse
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile

from ftqc_magic.soft_pauli import ExactPoint, read_circuit

if not __debug__:
    raise RuntimeError("physical evidence production requires Python assertions enabled")

parser=argparse.ArgumentParser()
parser.add_argument('release',type=Path)
parser.add_argument('--point',default='p001')
parser.add_argument('--generate-p',type=F,help='Generate a fresh physical first-stage endpoint at p')
args=parser.parse_args()
inputs=args.release/'data/inputs'
d5=(inputs/'soft_cultivation_d5_p0005.stim').read_text()
d3=(inputs/'clifft_d3_p001.stim').read_text()
coordinates=r'QUBIT_COORDS\((\d+), (\d+)\) (\d+)'
lookup={(x,y):int(q) for x,y,q in re.findall(coordinates,d3)}
mapping={int(q):lookup[(x,y)] for x,y,q in re.findall(coordinates,d5) if (x,y) in lookup}
prefix,growth=d5.split('### d3 -> d5 Grow')
norm=[]
discarded=0
for line in prefix.splitlines():
    s=line.strip()
    if not s or s.startswith(('#','QUBIT_COORDS','SHIFT_COORDS','TICK')):
        continue
    if s.startswith('DETECTOR'):
        norm.append(s)
        continue
    op,targets=s.split(' ',1)
    qs=list(map(int,targets.split()))
    if any(q not in mapping for q in qs):
        assert op=='DEPOLARIZE1(0.005)'
        discarded+=sum(q not in mapping for q in qs)
        qs=[q for q in qs if q in mapping]
    if qs:
        norm.append(op.replace('0.005','0.001')+' '+' '.join(str(mapping[q]) for q in qs))
# Discarding spectator idles during the prefix is valid for the simulation of
# the *first-stage reduced density* simply by partial trace. For the wider
# circuit also check a reset precedes every interaction with such spectators.
seen=set()
for line in growth.splitlines():
    m=re.match(r'^([A-Z_0-9]+)(?:\([^)]*\))? (.*)',line)
    if not m or m[1] in ('QUBIT_COORDS','DETECTOR','SHIFT_COORDS','OBSERVABLE_INCLUDE','MPP','DEPOLARIZE1','DEPOLARIZE2','X_ERROR','Z_ERROR'):continue
    for q in (int(token) for token in m[2].split() if not token.startswith("rec[")):
        if q not in seen and q not in mapping:
            assert m[1] in ('R','RX')
        seen.add(q)
norm+=['MPP X7','OBSERVABLE_INCLUDE(0) rec[-1]']
with tempfile.TemporaryDirectory() as d:
    path=Path(d)/'d5-compressed-prefix.stim';path.write_text('\n'.join(norm)+'\n')
    ops,free,locations=read_circuit(path)
    refops,reffree,_=read_circuit(Path(__file__).resolve().parents[1]/'wan_zapirain/d3-prefix-with-diagnostic.stim')
    assert len(ops)==len(refops) and free==reffree
    # Physical identities may be listed in different order in a simultaneous noise layer.
    # Explicit equivalence of the reduced streams is reported below, with the source d5 being used.
    same=ops==refops
    assert same
    table=None if args.generate_p is not None else json.loads((args.release/f'data/endpoints/{args.point}_first_stage.json').read_text())
    p=args.generate_p if table is None else F(table['p'])
    if not 0<=p<=1:raise ValueError(p)
    sim=ExactPoint(p)
    for op,tg,record in ops:
        if record==free:break
        sim.apply(op,tg)
coeff={(int(x),int(z)):tuple(map(int,v)) for x,z,v in zip(sim.x,sim.z,sim.v)}
faces=[sum(1<<q for q in f) for f in [[0,3,7,10],[3,7,9,12],[7,10,12,13]]]
allq=sum(1<<q for q in [0,3,7,9,10,12,13])

def prod(a,b):
    x,z,u=a; X,Z,v=b
    # i^phase X^x Z^z convention
    return x^X,z^Z,(u+v+2*(z&X).bit_count())%4

stabilizers=[]
for i in range(64):
    pauli=(0,0,0)
    for j,q in enumerate(faces):
        if i>>j&1:pauli=prod(pauli,(q,0,0))
        if i>>(j+3)&1:pauli=prod(pauli,(0,q,0))
    stabilizers.append(pauli)

denom=int(table['denominator']) if table is not None else None
generated=[]
checks={'trace':0,'X':0,'Y':0,'Z':0}
for sx in range(8):
    for sz in range(8):
        weights=[F(int(k),denom) for k in table['numerators'][sx][sz]] if table is not None else [F(0)]*4
        moments={}
        wi,wx,wz,wy=weights
        for label,logical,expected in [
            ('trace',(0,0,0),(sum(weights),0)),
            ('X',(allq,0,0),(0,(wi+wx-wz-wy)/2)),
            ('Y',(allq,allq,1),(0,(-wi+wx+wz-wy)/2)),
            ('Z',(0,allq,0),(0,0))]:
            a=b=0
            for idx,stab in enumerate(stabilizers):
                x,z,phase=prod(stab,logical)
                phase=(phase-(x&z).bit_count())%4
                assert phase in (0,2)
                sign=1 if ((idx&(sx|(sz<<3))).bit_count()+phase//2)%2==0 else -1
                da,db=coeff.get((x,z),(0,0))
                a+=sign*da; b+=sign*db
            value=(F(a,64*sim.denominator),F(b,64*sim.denominator))
            moments[label]=value
            if table is not None and value!=expected:
                raise ArithmeticError((sx,sz,label,value,expected))
            checks[label]+=1
        if table is None:
            tr,x,y,z=[moments[q] for q in ['trace','X','Y','Z']]
            assert tr[1]==x[0]==y[0]==z[0]==z[1]==0
            mass=tr[0]
            xplus=mass/2+x[1]
            yminus=mass/2-y[1]
            wi=min(xplus,yminus)
            wx,wy=xplus-wi,yminus-wi
            wz=mass-wi-wx-wy
            factor=[wi,wx,wz,wy]
            assert all(w>=0 for w in factor)
            assert sum(factor)==mass and (wi+wx-wz-wy)/2==x[1] and (-wi+wx+wz-wy)/2==y[1]
            generated.append(factor)
if table is None:
    common=math.lcm(*(w.denominator for row in generated for w in row))
    values=[[list(map(lambda w:str(w.numerator*(common//w.denominator)),row)) for row in generated[j:j+8]] for j in range(0,64,8)]
    print(json.dumps(dict(p=str(p),denominator=str(common),numerators=values,circuit_sha256=hashlib.sha256(d5.encode()).hexdigest(),
          construction='Positive extremal coupling of x-positive and y-negative Pauli-tag marginals from physical syndrome-resolved tomography. All 256 moments reproduced.'),indent=2))
    raise SystemExit
print(json.dumps({'d5_sha256':hashlib.sha256(d5.encode()).hexdigest(),'p':table['p'],
    'sha256_first_stage':hashlib.sha256((args.release/f'data/endpoints/{args.point}_first_stage.json').read_bytes()).hexdigest(),
    'omitted_one_wire_spectator_channels':discarded,'compressed_raw_locations':locations,
    'agrees_instruction_by_instruction_after_relabelling':same,'exact_block_moment_checks':checks,
    'scope':'All 64 syndrome blocks and the four logical density observables of each. Tag weights need not be individually identifiable.'},indent=2))
