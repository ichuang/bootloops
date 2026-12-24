"""Exact short memory witnesses for distance-three surface leaves and a noisy CNOT join."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from math import isqrt, prod
from pathlib import Path

from ftqc_decoders.carry_bound import carry_sector_bound
from ftqc_compose.__main__ import digest
from .cuccaro_memory import periodic_edges, signatures, walk_bound

P = Fraction(1, 10000)
SCALE = 10**6
A = tuple(10*(r-c+2)+r+c for r in range(3) for c in range(3))
B = tuple(q+5 for q in A)


@lru_cache(None)
def path_cover(multiplicities):
    """Union only inclusion-minimal subsets with at least half the decoder weight."""
    q = [m*P for m in multiplicities]
    whole = prod(q)
    upper = Fraction()
    for mask in range(1, 1 << len(q)):
        selected = [value for i,value in enumerate(q) if (mask >> i) & 1]
        weight_product = prod(selected)
        if weight_product**2 <= whole and all((weight_product/value)**2 > whole for value in selected):
            upper += weight_product
    return upper


def short_paths(axis, limit=7):
    if not 2 <= limit <= 8:
        raise ValueError("expected 2 through 8 edges")
    actual, count, tape = signatures(3, axis)
    edges = periodic_edges(actual, count)
    all_walks, _ = walk_bound(edges, count)
    adj = defaultdict(list)
    end = defaultdict(list)
    start = []
    for (u,v,dt,logical),m in edges.items():
        if v < 0:
            if logical:
                end[u].append(m)
            else:
                start.append((u,m))
        else:
            if logical:
                raise ValueError("need a vertex sign transform for this round")
            adj[u].append((v,dt,m))
            adj[v].append((u,-dt,m))

    # Match cuccaro_memory.walk_bound's exact upward-rounded edge coefficients.
    def factor(m):
        return Fraction(isqrt((4*m*SCALE**2-1)//10000)+1, SCALE)

    exits = [sum((factor(m) for m in end[i]), Fraction()) for i in range(count)]
    short_walks = Fraction()
    for length in range(2, limit+1):
        short_walks += sum(factor(m)*exits[u] for u,m in start)
        exits = [sum(factor(m)*exits[v] for v,_,m in adj[u]) for u in range(count)]
    if short_walks > all_walks:
        raise ValueError("short walk subtraction exceeds supersolution")

    paths = Counter()
    def extend(u, time, used, visited):
        for m in end[u]:
            paths[tuple(sorted(used+(m,)))] += 1
        if len(used)+1 < limit:
            for v,dt,m in adj[u]:
                vertex = (v,time+dt)
                if vertex not in visited:
                    extend(*vertex, used+(m,), visited|{vertex})
    for u,m in start:
        extend(u,0,(m,),{(u,0)})
    short = sum(n*path_cover(ms) for ms,n in paths.items())
    remaining = all_walks-short_walks
    return dict(simple_paths=sum(paths.values()), short=str(short), long=str(remaining),
                per_start_upper=str(short+remaining), memory_schedule_sha256=digest(tape))


def join():
    """Reset spare sites then use nearest-neighbor stable permutation routing on five rows."""
    sites = range(50)
    target = {q:q for q in A} | {q:q-4 for q in B}
    for y in range(5):
        row = range(10*y,10*y+10)
        empty = [q for q in row if q not in target]
        destinations = [q for q in row if q not in target.values()]
        target.update(zip(empty,destinations))
    labels = list(sites)
    rows = [[("I" if q in A or q in B else "R", q) for q in sites]]

    def tick(pairs):
        busy = {q for pair in pairs for q in pair}
        if len(busy) != 2*len(pairs) or any(abs(c%10-t%10)+abs(c//10-t//10)!=1 for c,t in pairs):
            raise ValueError("overlap or nonlocal CNOT in join")
        return [("CX",c,t) for c,t in pairs]+[("I",q) for q in sites if q not in busy]

    for phase in range(10):
        if all(target[q] == i for i,q in enumerate(labels)):
            break
        swaps = []
        for y in range(5):
            for x in range(phase%2,9,2):
                u = 10*y+x
                v = u+1
                if target[labels[u]] > target[labels[v]]:
                    labels[u],labels[v] = labels[v],labels[u]
                    swaps.append((u,v))
        for pairs in (swaps,[(b,a) for a,b in swaps],swaps):
            rows.append(tick(pairs))
    if any(target[q] != i for i,q in enumerate(labels)):
        raise ValueError("routing did not finish")
    rows.append(tick([(a+1,a) for a in A]))
    return rows


def suffix_sources(rows, patch, axis):
    """Count locations with any input-frame Pauli component on the selected patch."""
    columns = {q:1<<i for i,q in enumerate(patch)}
    count = 0
    for row in rows:
        for gate,q,*args in row:
            if gate == "CX":
                t, = args
                u,v = (q,t) if axis == "X" else (t,q)
                columns[u] = columns.get(u,0)^columns.get(v,0)
            if any(columns.get(i,0) for i in (q,*args)):
                count += 1
    return count


def report():
    rows = join()
    registers, rounds, layers = 1025, 595, 4
    paths = {axis:short_paths(axis) for axis in ("X","Z")}
    sources = {axis:[suffix_sources(rows,patch,axis) for patch in (A,B)] for axis in paths}
    upper = max((rounds+1)*Fraction(paths[axis]["per_start_upper"])
                + P*max(*sources[axis], 9*len(rows)) for axis in paths)
    leaf = upper
    recursion = []
    for _ in range(layers):
        next_upper = carry_sector_bound(5,2,upper,independent=True)
        precision = 10**35
        upper = Fraction(-(-next_upper.numerator*precision//next_upper.denominator), precision)
        recursion.append(str(upper))
    total = min(1,2*registers*upper)
    return dict(p=str(P), registers=registers, rounds=rounds,
                hold_ticks=6*rounds, joining_ticks=len(rows), total_ticks=6*rounds+len(rows),
                join_sha256=digest(rows), short_paths=paths, join_sector_locations=sources,
                leaf_sector_upper=str(leaf), symmetric_rm31_levels=layers,
                sector_recursion=recursion, whole_interval_half_diamond_upper=str(total),
                peak_occupied=max(registers*17,50+(registers-2)*9)*31**layers,
                reserved_sites=(50+(registers-2)*17)*31**layers,
                below_target=total<Fraction(1,10**10),
                operation="identity storage on 1025 inputs followed by one physical CNOT on two inputs",
                boundary="ideal encoded inputs on d3 leaves with four common degree-two RM31 layers; one final decoder")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = report()
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            parser.exit(2, "active memory and CNOT receipt mismatch\n")
        print("Verified the entire active storage and CNOT interval.")
    else:
        print(json.dumps(result, indent=2))
