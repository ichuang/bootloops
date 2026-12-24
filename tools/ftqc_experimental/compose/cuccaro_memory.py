"""Finite arbitrary-input memory bound for repeated six-tick rotated-patch rounds."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path

from ftqc_codes.codes import rotated_plaquettes
from ftqc_faults.audit.library import surface
from ftqc_compose.__main__ import digest


def signatures(d, axis, bad=False):
    if d < 3 or not d % 2 or axis not in ("X", "Z"):
        raise ValueError("expected an odd distance and X or Z sector")
    circ = surface(d, 1, axis, bad)
    rows = circ.ticks[1:-1]
    checks = list(rotated_plaquettes(d))
    selected = [(i, cells) for i, (kind, _, cells) in enumerate(checks) if kind == axis]
    count = len(selected)
    data = d*d
    # Labels 0..count-1 and count..2*count-1 name detector slices t and t+1.
    col = [set() for _ in range(circ.n)]
    measurement = {}
    for j,(i,cells) in enumerate(selected):
        measurement[data+i] = {j,j+count}
        for q in cells.values():
            col[q].add(count+j)
    logical = range(d) if axis == "Z" else range(0,data,d)
    for q in logical:
        col[q].add(-1)
    # Rotate the checkerboard by 45 degrees to the elementary square grid.
    coords = [(r+c,r-c) for r in range(d) for c in range(d)]
    coords += [(r+c-1,r-c) for _,(r,c),_ in checks]
    if len(set(coords)) != circ.n:
        raise ValueError("overlapping data or meter sites")
    actual = Counter()
    for row in reversed(rows):
        for op in row:
            g, q = op.name, op.qs[0]
            if g in ("M","MX"):
                if col[q]:
                    raise ValueError("meter live past readout")
                col[q] = measurement.get(q,set()).copy()
                choices = [col[q]]
            elif g == "CX":
                t = op.qs[1]
                if sum(abs(a-b) for a,b in zip(coords[q],coords[t])) != 1:
                    raise ValueError("nonlocal extraction CNOT")
                choices = [col[q],col[t],col[q]^col[t]]
            elif g in ("I","R","RX"):
                choices = [col[q]]
            else:
                raise ValueError(g)
            actual.update({tuple(sorted(c)) for c in choices if c})
            if g == "CX":
                if axis == "Z":
                    col[q] = col[q]^col[t]
                else:
                    col[t] = col[t]^col[q]
            elif g in ("R","RX"):
                if col[q] and (g == "RX") != (axis == "X"):
                    raise ValueError("random check parity at a cold reset")
                col[q] = set()
    # Check the noiseless parity pullbacks before any errors are considered.
    for q in range(data):
        expected = {j for j,(_,cells) in enumerate(selected) if q in cells.values()}
        if q in logical:
            expected.add(-1)
        if col[q] != expected:
            raise ValueError("round does not preserve the requested checks and logical")
    taped = [[(op.name,*op.qs) for op in row] for row in rows]
    return actual,count,taped


def periodic_edges(actual, count):
    edges = Counter()
    for signature, multiplicity in actual.items():
        bit = int(-1 in signature)
        ends = sorted((s % count,s//count) for s in signature if s >= 0)
        if len(ends) == 1:
            key = (ends[0][0],-1,0,bit)
        elif len(ends) == 2:
            (u,tu),(v,tv) = ends
            key = (u,v,tv-tu,bit)
        else:
            raise ValueError("non-graphlike elementary fault")
        edges[key] += multiplicity
    return edges


def walk_bound(edges, count):
    scale, precision = 10**6, 10**65
    adj = [[] for _ in range(count)]
    boundary = []
    for (u,v,dt,bit),m in edges.items():
        # Keep different temporal offsets separate when weighting parallel edges.
        weight = isqrt((4*m*scale**2-1)//10000)+1
        if v < 0:
            boundary.append((u,bit,weight))
        else:
            adj[u].append((v,bit,weight))
            adj[v].append((u,bit,weight))
    signs = {}
    for root in range(count):
        if root in signs:
            continue
        signs[root] = 0
        stack = [root]
        while stack:
            u = stack.pop()
            for v,b,_ in adj[u]:
                if v not in signs:
                    signs[v] = signs[u]^b
                    stack.append(v)
                elif signs[v] != signs[u]^b:
                    raise ValueError("harmful interior cycle")
    start,finish = [],[0]*count
    for u,bit,weight in boundary:
        if bit == signs[u]:
            start.append((u,weight))
        else:
            finish[u] += weight*(precision//scale)
    if not start or not any(finish):
        raise ValueError("missing spatial boundary")
    norm = max(sum(w for _,_,w in row) for row in adj)
    if norm >= scale:
        raise ValueError("walk series does not contract")
    x = [0]*count
    for _ in range(140):
        x = [h+(sum(w*x[v] for v,_,w in row)+scale-1)//scale for h,row in zip(finish,adj)]
    resid = max(0,max(scale*(h-y)+sum(w*x[v] for v,_,w in row)
                       for h,y,row in zip(finish,x,adj)))
    extra = (resid+scale-norm-1)//(scale-norm)
    x = [y+extra for y in x]
    if any(scale*(y-h)<sum(w*x[v] for v,_,w in row) for y,h,row in zip(x,finish,adj)):
        raise ValueError("invalid periodic supersolution")
    upper = Fraction(sum(w*x[u] for u,w in start),scale*precision)
    return upper,norm


def passive_limit():
    """First tick at which independent uniform Pauli noise destroys entanglement."""
    ticks = 1
    while 3*7499**ticks > 7500**ticks:
        ticks *= 2
    low = ticks//2
    while low+1 < ticks:
        mid = (low+ticks)//2
        if 3*7499**mid <= 7500**mid:
            ticks = mid
        else:
            low = mid
    return ticks


def report(distance,rounds,patches):
    if rounds < 1 or patches < 1:
        raise ValueError("expected positive rounds and patch count")
    errors = {}
    norms = {}
    for axis in ("X","Z"):
        actual,count,tape = signatures(distance,axis)
        upper,norms[axis] = walk_bound(periodic_edges(actual,count),count)
        errors[axis] = (rounds+1)*upper
    total = sum(errors.values())*patches
    return dict(distance=distance,rounds=rounds,patches=patches,p="1/10000",
                schedule_sha256=digest(tape),sites_per_patch=2*distance**2-1,
                passive_entanglement_breaking_ticks=passive_limit(),
                elementary_ticks=6*rounds,locations_per_patch_round=sum(map(len,tape)),
                row_norm_millionths=norms,one_patch_sector_upper={a:str(v) for a,v in errors.items()},
                whole_memory_half_diamond_upper=str(min(1,total)),below_adder_target=total<Fraction(1,10**10),
                boundary="arbitrary ideally encoded input, one ideal terminal recovery",
                complete_adder_certificate=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--distance",type=int,default=39)
    parser.add_argument("--rounds",type=int,default=10**7)
    parser.add_argument("--patches",type=int,default=1023)
    parser.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = report(args.distance,args.rounds,args.patches)
    if args.verify:
        if json.loads(args.verify.read_text()) != result:
            parser.exit(2,"memory receipt mismatch\n")
        print("Verified periodic quantum memory.")
    else:
        print(json.dumps(result,indent=2))
