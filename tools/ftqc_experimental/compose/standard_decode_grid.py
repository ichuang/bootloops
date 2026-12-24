"""Compile a CSS decode/compute/encode grid baseline and prove its information-loss floor."""
from fractions import Fraction
import hashlib
import json

from ftqc_codes.codes import rotated_surface
from ftqc_uncompute.adapters.qiskit_qasm3 import parse_qasm3_with_metadata
from ftqc_uncompute.arith_verify import verify_arithmetic_channel_qasm3
from .surface_universal import path_ccz

RECIPE = "rotated3-decode-wire-1"

def _columns():
    patch = rotated_surface(3)
    columns = [73, *patch.hx]
    span = {0}
    for column in columns:
        if column in span:
            raise ArithmeticError("dependent CSS generators")
        span |= {v ^ column for v in span}
    for k in range(9):
        if (1 << k) not in span:
            columns.append(1 << k)
            span |= {v ^ (1 << k) for v in span}
    return columns

def encoder():
    """Synthesize the nine-bit basis change by binary row additions."""
    cols = _columns()
    rows = [sum(((c >> i) & 1) << j for j,c in enumerate(cols)) for i in range(9)]
    reduce = []
    def add(a,b):
        rows[b] ^= rows[a]
        reduce.append(("CX",a,b))
    for i in range(9):
        pivot = next(k for k in range(i,9) if rows[k] & (1 << i))
        if pivot != i:
            add(pivot,i)
            add(i,pivot)
            add(pivot,i)
        for k in range(9):
            if k != i and rows[k] & (1 << i):
                add(i,k)
    assert rows == [1 << i for i in range(9)]
    return [("H",k) for k in range(1,5)] + list(reversed(reduce))

def compile_grid(qasm, task, *, emit=None):
    logical = verify_arithmetic_channel_qasm3(qasm,task)
    if logical["status"] != "proved":
        raise ValueError("logical channel required")
    circ,_ = parse_qasm3_with_metadata(qasm)
    if not 1 <= circ.num_qubits <= 32 or len(circ.ops)>4096:
        raise ValueError("outside the bounded decode-grid dialect")
    width = 3*circ.num_qubits
    reserved = 3*width
    digest = hashlib.sha256()
    ticks = active = prefix = 0
    in_first = True
    def tick(op, sites=(), condition=None, record=None):
        nonlocal ticks,active,prefix
        if len(sites)==2:
            a,b=sites
            if abs(a%width-b%width)+abs(a//width-b//width)!=1:
                raise ArithmeticError("nonadjacent physical gate")
        if any(s<0 or s>=reserved for s in sites):
            raise ArithmeticError("unoccupied site")
        row = [op,list(sites),condition,record]
        digest.update((json.dumps(row,separators=(",",":"))+"\n").encode())
        if emit is not None:
            emit(row)
        ticks += 1
        active += len(sites)
        if in_first:
            if any(site%width>=3 for site in sites):
                raise ArithmeticError("decoder escapes input patch")
            prefix += 9 - (len(sites)==2)
    def swap(a,b):
        for pair in ((a,b),(b,a),(a,b)):
            tick("CX",pair)
    def cx(a,b,condition=None):
        path=[a]
        while path[-1]%width != b%width:
            path.append(path[-1]+(1 if path[-1]%width<b%width else -1))
        while path[-1] != b:
            path.append(path[-1]+(width if path[-1]<b else -width))
        if len(path)<2:
            raise ArithmeticError("coincident operands")
        for i in range(len(path)-2):
            swap(path[i],path[i+1])
        tick("CX",path[-2:],condition)
        for i in reversed(range(len(path)-2)):
            swap(path[i],path[i+1])
    def site(w,k=0):
        return 3*w+k%3+(k//3)*width
    transforms=encoder()
    def transform(w, sequence):
        for op,*args in sequence:
            sites=[site(w,k) for k in args]
            if op=="CX":
                cx(*sites)
            else:
                tick(op,sites)
    ports=logical["ports"]
    if not ports["inputs"] or ports["inputs"][0]!=0:
        raise ValueError("input wire zero required for this profile")
    transform(0,reversed(transforms))
    in_first=False
    tick("IDLE")
    for w in ports["inputs"]:
        if w!=0:
            transform(w,reversed(transforms))
    for w in range(circ.num_qubits):
        if w not in ports["inputs"]:
            for k in range(9):
                tick("RESET",[site(w,k)])
    condition=None
    for op in circ.ops:
        kind=op.kind
        args=[site(w) for w in op.qubits]
        if kind=="INFO_TAG":
            continue
        if kind=="PUSH_CONDITION":
            if condition is not None:
                raise ValueError("nested conditions outside the profile")
            condition=op.condition
        elif kind=="POP_CONDITION":
            condition=None
        elif kind=="HMR":
            if condition is not None:
                raise ValueError("conditional measurement outside the profile")
            t,=args
            tick("H",[t])
            tick("MZ",[t],record=op.bits[0])
            tick("RESET",[t])
        elif kind=="CCX":
            a,b,c=args
            tick("H",[c],condition)
            for layer in path_ccz(a,b,c):
                for g,i,*rest in layer:
                    if g=="CX":
                        cx(i,rest[0],condition)
                    else:
                        tick(g,[i],condition)
            tick("H",[c],condition)
        elif kind=="CZ":
            a,b=args
            tick("H",[b],condition)
            cx(a,b,condition)
            tick("H",[b],condition)
        elif kind=="CX":
            cx(*args,condition)
        elif kind=="X":
            tick("X",args,condition)
        else:
            raise ValueError(f"unsupported logical operation {kind}")
    for w in ports["outputs"]:
        transform(w,transforms)
    p=Fraction(1,10000)
    lower=p*max(Fraction(0), 1-prefix*p)  # Bernoulli lower bound on the clean prefix.
    return dict(recipe=RECIPE,ideal_channel_proved=True,logical=logical,
                qasm_sha256=logical["qasm_sha256"],schedule_sha256=digest.hexdigest(),
                schedule_encoding="One JSON row per tick; idle on every other site. Conditional primitives reserve their tick; V_active counts all enabled.",
                Q_peak=reserved,D_ticks=ticks,V_QxD=reserved*ticks,V_active=active,
                prefix_patch_locations=prefix,unknown_site=0,eps_total_lower=str(lower),
                lower_theorem="Bell reference and complete replacement of first decoded qubit",status="EXCLUDES_TARGET")

def evaluate(qasm,task):
    return compile_grid(qasm,task)
