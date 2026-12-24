"""Compile pilot arithmetic on ordinary rotated patches and audit its live storage."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json

from ftqc_codes.codes import rotated_surface
from ftqc_uncompute.arith_verify import parse_qasm3_with_metadata, verify_arithmetic_channel_qasm3
from ftqc_uncompute.ir_kickmix import ANNOTATION_OPS
from .surface_universal import path_ccz

RECIPE = "rotated3-parity-bus-1"
P = Fraction(1, 10000)
WINDOW = 18


def encoding_rows():
    """RREF of the positive X stabilizers for preparing logical zero."""
    rows = list(rotated_surface(3).hx)
    pivot = 0
    for i in range(9):
        j = next((j for j in range(pivot, len(rows)) if rows[j] >> i & 1), None)
        if j is None:
            continue
        rows[pivot], rows[j] = rows[j], rows[pivot]
        for j in range(len(rows)):
            if j != pivot and rows[j] >> i & 1:
                rows[j] ^= rows[pivot]
        pivot += 1
    return tuple(((v & -v).bit_length()-1, v) for v in rows)


def idle_floor(ticks, p=P):
    """Paired I/Z histories on one weight-three logical string under IID-Dep."""
    contraction = (1 - 4*p/3)**ticks
    z = (1-contraction)/4
    identity = 1-3*z
    return 3*identity*z*z + z**3


class GridTape:
    """The disjoint row of logical patches has a fourth row for nearest-neighbor routing."""
    def __init__(self, wires, keep=False):
        self.width = 3*wires
        self.sites = 4*self.width
        self.ticks = 0
        self.active = 0
        self.counts = Counter()
        self.first = {}
        self.hash = sha256()
        self.rows = [] if keep else None
        self.bits = set()
        self.records = {}

    def patch(self, w):
        return [row*self.width+3*w+col for row in range(3) for col in range(3)]

    def tick(self, ops):
        """Each item is (primitive, sites, classical index or None). Unused sites idle."""
        ops = list(ops)
        used = set()
        for name, sites, bit in ops:
            if len(set(sites)) != len(sites) or used.intersection(sites):
                raise ValueError("overlapping operands")
            if any(i < 0 or i >= self.sites for i in sites):
                raise ValueError("site outside installed rectangle")
            if name in {"CX", "CX_IF"}:
                a,b = sites
                if abs(a%self.width-b%self.width) + abs(a//self.width-b//self.width) != 1:
                    raise ValueError("nonadjacent CX")
                if name=="CX_IF" and bit not in self.bits:
                    raise ValueError("missing classical measurement")
            elif name not in {"H","X","T","TDG","MX","RESET"} or len(sites)!=1:
                raise ValueError("unknown physical primitive")
            used.update(sites)
            for site in sites:
                self.first.setdefault(site,self.ticks)
            self.counts[name] += 1
        data=json.dumps(ops,separators=(",",":")).encode()+b"\n"
        self.hash.update(data)
        if self.rows is not None:
            self.rows.append(ops)
        self.active += len(used)
        self.ticks += 1

    def layer(self, name, sites):
        self.tick((name,(site,),None) for site in sites)

    def path(self, a, b):
        """Move through endpoint patches and the empty strip, avoiding every third patch."""
        if a==b:
            raise ValueError("coincident endpoints")
        x,y = a%self.width, a//self.width
        tx,ty = b%self.width, b//self.width
        points=[a]
        def walk(xx,yy):
            nonlocal x,y
            while (x,y)!=(xx,yy):
                x += (xx>x)-(xx<x)
                y += (yy>y)-(yy<y)
                points.append(y*self.width+x)
        if x//3!=tx//3:
            walk(x,3)
        walk(tx,y)
        walk(tx,ty)
        return points

    def route_cx(self,a,b,bit=None):
        path=self.path(a,b)
        hops=list(zip(path[:-2],path[1:-1]))
        def swap(i,j):
            for src,dst in ((i,j),(j,i),(i,j)):
                self.tick([("CX",(src,dst),None)])
        for i,j in hops:
            swap(i,j)
        self.tick([("CX" if bit is None else "CX_IF",tuple(path[-2:]),bit)])
        for i,j in reversed(hops):
            swap(i,j)

    def zero(self,w):
        block=self.patch(w)
        self.layer("RESET",block)
        rows=encoding_rows()
        self.layer("H",[block[p] for p,_ in rows])
        for p,mask in rows:
            for i in range(9):
                if i!=p and mask>>i&1:
                    self.route_cx(block[p],block[i])

    def parity_gate(self,kind,ports,bit=None):
        lines=[]
        for k,w in enumerate(ports):
            patch=self.patch(w)
            lines.append(patch[::3] if kind=="CCX" and k==2 else patch[6:9])
        if kind=="CCX":
            self.layer("H",lines[-1])
        for i in range(2):
            self.tick(("CX",(line[i],line[i+1]),None) for line in lines)
        roots=[line[-1] for line in lines]
        if kind=="CCX":
            for gates in path_ccz(*roots):
                for gate,*args in gates:
                    if gate=="CX":
                        self.route_cx(*args)
                    else:
                        self.layer(gate,args)
        else:
            self.layer("H",[roots[1]])
            self.route_cx(*roots,bit)
            self.layer("H",[roots[1]])
        for i in (1,0):
            self.tick(("CX",(line[i],line[i+1]),None) for line in lines)
        if kind=="CCX":
            self.layer("H",lines[-1])

    def logical(self,kind,qs,bit=None):
        if kind=="X" and bit is None:
            self.layer("X",self.patch(qs[0])[::3])
        elif kind=="CX" and bit is None:
            for a,b in zip(self.patch(qs[0]),self.patch(qs[1])):
                self.route_cx(a,b)
        elif kind=="CZ" or (kind=="CCX" and bit is None):
            self.parity_gate(kind,qs,bit)
        elif kind=="HMR" and bit is not None and bit not in self.bits:
            # Measure all sites in X. The xor of the left column is the logical X result.
            patch=self.patch(qs[0])
            self.tick(("MX",(site,),9*bit+i) for i,site in enumerate(patch))
            self.bits.add(bit)
            self.records[bit]=[9*bit+i for i in (0,3,6)]
            self.zero(qs[0])
        else:
            raise ValueError("unsupported logical operation or condition")

    def summary(self):
        return dict(Q_peak=self.sites,D_ticks=self.ticks,V_QxD=self.sites*self.ticks,
                    V_active=self.active,idle_site_ticks=self.sites*self.ticks-self.active,
                    primitive_counts=dict(sorted(self.counts.items())),
                    schedule_sha256=self.hash.hexdigest(),record_parities=self.records)


def compile_carry(qasm,task,keep=False,record_cuts=False):
    theorem=verify_arithmetic_channel_qasm3(qasm,task)
    if not theorem.get("exact_channel") or task["task"] not in ("CQ-Add","QQ-Add") or task["width"]!=8:
        raise ValueError("requires a proved eight-bit carry channel")
    circuit,_=parse_qasm3_with_metadata(qasm)
    if circuit.num_qubits>24:
        raise ValueError("recipe allows at most 24 patches")
    if sum(op.kind not in ANNOTATION_OPS for op in circuit.ops)>256:
        raise ValueError("recipe allows at most 256 operations")
    tape=GridTape(circuit.num_qubits,keep)
    inputs=theorem["ports"]["inputs"]
    for w in sorted(set(range(circuit.num_qubits))-set(inputs)):
        tape.zero(w)
    init_ticks=tape.ticks
    tape.cut_ticks=[]
    condition=None
    for op in circuit.ops:
        if op.kind in ANNOTATION_OPS:
            continue
        if op.kind=="PUSH_CONDITION" and condition is None:
            condition=op.condition
        elif op.kind=="POP_CONDITION" and condition is not None:
            condition=None
        elif op.kind=="HMR" and condition is None:
            tape.logical("HMR",op.qubits,op.bits[0])
            if record_cuts:
                tape.cut_ticks.append(tape.ticks)
        else:
            if op.condition is not None and condition is not None:
                raise ValueError("nested conditions")
            tape.logical(op.kind,op.qubits,condition if condition is not None else op.condition)
            if record_cuts:
                tape.cut_ticks.append(tape.ticks)
    if condition is not None:
        raise ValueError("unclosed condition")
    return tape,theorem,init_ticks


def evaluate(qasm,task):
    """Return the noise exclusion and recomputed resource counts for this fixed recipe."""
    tape,theorem,init_ticks=compile_carry(qasm,task)
    inputs=theorem["ports"]["inputs"]
    # Preserve the input choice; every pair considered below is orthogonal at ideal output.
    wire=max(inputs,key=lambda w:min(tape.first.get(i,tape.ticks) for i in tape.patch(w)))
    patch=tape.patch(wire)
    quiet=min(tape.first.get(i,tape.ticks) for i in patch)
    if quiet<WINDOW:
        raise ValueError("unsupported spectator witness")
    lower=idle_floor(WINDOW)
    return dict(tape.summary(),recipe=RECIPE, status="EXCLUDES_TARGET",
                qasm_sha256=theorem["qasm_sha256"],problem_sha256=theorem["problem_spec_sha256"],
                logical_circuit_sha256=theorem["circuit_sha256"],ideal_channel_proved=True,
                noise="IID-Dep",p="1/10000",calls=1,eps_total_lower=str(lower),
                lower_bound_witness=dict(wire=wire,patch_sites=patch,logical_Z_sites=patch[6:9],
                                         initial_quiet_ticks=quiet,used_prefix_ticks=WINDOW,
                                         charged_initialization_ticks=init_ticks,
                                         metric="referenced half diamond"),
                active_volume_convention="maximum over measurement records; all-one record attains it")
