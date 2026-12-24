"""First measurement-free gauge pivot on dual RM15 over physical dual d3 patches."""

import argparse
import json
from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from ftqc_codes.gf2 import dot, nullspace, supp
from ftqc_compose.__main__ import digest
from ftqc.exact import sci, up

P = Fraction(1,10000)
U = sum(1 << (j-1) for j in (2,3,4,5))
V = sum(1 << (j-1) for j in (1,3,8,10))
ONES = (1 << 15)-1
SIMPLEX = tuple(sum((j >> i & 1) << (j-1) for j in range(1,16)) for i in range(4))
DSPACE = tuple(nullspace([*SIMPLEX,ONES],15))
SIDE_X,SIDE_Y = 20,21


def span(gens):
    out = {0}
    for g in gens:
        out |= {w ^ g for w in out}
    return out


def pivot_check():
    # Positive X^u stabilizes the entire dual code. On its states the
    # unitary (I+Z^v X^u)/sqrt(2) projects coherently onto +Z^v.
    words = span(DSPACE)
    if U not in words or V not in words or not dot(U,V):
        raise ValueError("incorrect complementary gauge pivot")
    for b in (0,1):
        amplitudes = defaultdict(int)
        opposite = defaultdict(int)
        for w in words:
            s = w ^ (b*ONES)
            amplitudes[s] += 1
            amplitudes[s ^ U] += 1-2*dot(s ^ U,V)
            opposite[s] += 1
            opposite[s ^ U] -= 1-2*dot(s ^ U,V)
        expected = {w ^ (b*ONES) for w in words if not dot(w,V)}
        if ({w for w,a in amplitudes.items() if a} != expected or
                any(amplitudes[w] != 2 for w in expected) or len(expected) != 512):
            raise ValueError("gauge pivot changed the logical state")
        if any(a and not dot(w,V) for w,a in opposite.items()):
            raise ValueError("wrong sign of the root phase escaped detection")
        if sum(dot(w,V) for w in words)*2 != len(words):
            raise ValueError("omitting the gauge pivot escaped detection")
    return len(words)*2


def geometry():
    positions = [*supp(U|V), *[i for i in range(15) if not ((U|V)>>i & 1)]]
    patches = {}
    pauli = {}
    for j,wire in enumerate(positions):
        ox,oy = 4*(j%5),7*(j//5)
        block = [(oy+2*r)*SIDE_X+ox+c for r in range(3) for c in range(3)]
        patches[wire] = block
        # The dual of the raw d3 code has logical X on the bottom row and
        # logical Z on the right column. These supports intersect once.
        for i,q in enumerate(block):
            x = bool(U >> wire & 1 and i//3 == 2)
            z = bool(V >> wire & 1 and i%3 == 2)
            if x or z:
                pauli[q] = "Y" if x and z else ("X" if x else "Z")
    return patches,pauli


def route(patches, pauli):
    data = {q for block in patches.values() for q in block}
    available = set(range(SIDE_X*SIDE_Y)) - (data - set(pauli))
    # Pick one fixed tree for this single small gauge pivot; only clean
    # routing ancillas and sites in the known erasure region may be touched.
    def neighbors(q):
        return [v for v in (q-1,q+1,q-SIDE_X,q+SIDE_X) if v in available
                and abs(q%SIDE_X-v%SIDE_X)+abs(q//SIDE_X-v//SIDE_X)==1]
    best = None
    for root in sorted(available-set(pauli)):
        parent = {root:None}
        todo = deque([root])
        while todo:
            q = todo.popleft()
            for v in neighbors(q):
                if v not in parent:
                    parent[v]=q
                    todo.append(v)
        if not set(pauli) <= parent.keys():
            continue
        used = {root}
        for q in pauli:
            while q not in used:
                used.add(q)
                q = parent[q]
        children = defaultdict(list)
        for q in sorted(used-{root}):
            children[parent[q]].append(q)
        edges = defaultdict(list)
        def finish(q):
            results = sorted((finish(v),v) for v in children[q])
            last = 0
            for ready,v in results:
                last = max(last,ready)+1
                edges[last].append(("CX",v,q))
            return last
        ticks = finish(root)
        key = ticks,len(used),root
        if best is None or key<best[0]:
            best = key,[edges[t] for t in range(1,ticks+1)],used
    if best is None:
        raise ValueError("unroutable physical word")
    (steps,_,root),edges,used = best
    # A Y basis change is SDG, H in circuit order. H is its own inverse.
    local = [[("SDG",q) for q,p in pauli.items() if p=="Y"],
             [("H",q) for q,p in pauli.items() if p in "XY"]]
    raw = [[("R",q) for q in sorted(used-set(pauli))], *local, *edges,
           [("SDG",root)], *reversed(edges), local[1],
           [("S",q) for _,q in local[0]]]
    # Independent parity-column test over arbitrary physical input labels.
    state = {q:1<<q if q in pauli else 0 for q in used}
    initial = state.copy()
    for idx,row in enumerate(edges+edges[::-1]):
        sites = [q for _,a,b in row for q in (a,b)]
        if len(sites)!=len(set(sites)):
            raise ValueError("overlapping parity-tree gates")
        for _,a,b in row:
            if b not in neighbors(a):
                raise ValueError("nonlocal parity tree")
            state[b] ^= state[a]
        if idx+1==steps and state[root] != sum(1<<q for q in pauli):
            raise ValueError("incorrect parity rotation")
    if state != initial:
        raise ValueError("parity work not restored")
    live = data | used
    tape = []
    for row in raw:
        busy = {q for op,*qs in row for q in qs}
        tape.append(row+[("I",q) for q in sorted(live-busy)])
    return tape,sorted(used-data)


def signed_pivot(tape,patches,meters):
    """Independent adjoint of the physical Clifford tape, including signs."""
    def physical(mask,axis):
        support = (6,7,8) if axis == "X" else (2,5,8)
        return sum(1 << patches[i][q] for i in supp(mask) for q in support)

    def pull(x,z,omit_phase=False):
        exponent=0
        for row in reversed(tape):
            for op,q,*args in reversed(row):
                xb,zb = x>>q & 1,z>>q & 1
                if op == "H":
                    exponent += 2*xb*zb
                    if xb != zb:
                        x ^= 1<<q
                        z ^= 1<<q
                elif op in ("S","SDG"):
                    if omit_phase and len([k for k in row if k[0] != "I"])==1 and q in meters:
                        continue
                    exponent += xb*(1 if op=="SDG" else -1)
                    z ^= xb<<q
                elif op == "CX":
                    t,=args
                    x ^= xb<<t
                    z ^= (z>>t & 1)<<q
                elif op not in ("R","I"):
                    raise ValueError("unrecognized physical gate")
        meter_mask = sum(1<<q for q in meters)
        if x & meter_mask:
            raise ValueError("output sign depends on a cold meter's random X")
        return x,z & ~meter_mask,exponent%4

    v,u=physical(V,"Z"),physical(U,"X")
    if pull(0,v) != (u,0,0) or pull(0,v,True) == (u,0,0):
        raise ValueError("incorrect signed physical gauge pullback or broken control")
    for axis in ("X","Z"):
        mask = physical(ONES,axis)
        x,z=(mask,0) if axis=="X" else (0,mask)
        if pull(x,z) != (x,z,0):
            raise ValueError("logical Pauli of retained qubit changed")


@lru_cache(None)
def sector_table(n, checks, logical, erased):
    # Choose a minimum weight on the unerased sites, then a fixed binary
    # representative. Every Pauli label supported in the erased set is free.
    kept = ((1<<n)-1) ^ erased
    synd = [0]*(1<<n)
    pred = {}
    sig = [sum(((h>>i)&1)<<j for j,h in enumerate(checks)) for i in range(n)]
    for w in range(1,1<<n):
        bit = w & -w
        synd[w] = synd[w ^ bit] ^ sig[bit.bit_length()-1]
    order = sorted(range(1<<n),key=lambda w:((w & kept).bit_count(),w))
    for w in order:
        pred.setdefault(synd[w],dot(w,logical))
    bad = bytearray(1<<n)
    for w in range(1<<n):
        if pred[synd[w]] != dot(w,logical):
            bad[w & kept] = 1
    for i in supp(kept):
        bit = 1<<i
        for w in range(1<<n):
            if w & bit:
                bad[w] |= bad[w^bit]
    return bytes(bad)


def sector_bound(n, checks, logical, erased, rates):
    bad = sector_table(n,checks,logical,erased)
    if bad[0]:
        return Fraction(1)
    # Factor every probability over distinct occupied children. Evaluate the
    # Bernoulli polynomial with shared denominator and a single final reduction.
    dist = {0:1}
    den = 1
    for i in supp(((1<<n)-1)^erased):
        a,b = rates[i].as_integer_ratio()
        old = dist
        dist = {}
        for mask,mass in old.items():
            dist[mask] = mass*(b-a)
            dist[mask | (1<<i)] = mass*a
        den *= b
    return up(Fraction(sum(mass for mask,mass in dist.items() if bad[mask]),den),24)


def result():
    checked = pivot_check()
    patches,pauli = geometry()
    tape,meters = route(patches,pauli)
    signed_pivot(tape,patches,meters)
    depth = len(tape)
    q = up(1-(1-P)**depth,24)
    patch = rotated_surface(3)
    outputs = {}
    for axis,checks,logical,outer_checks in (
            ("X",tuple(patch.hx),sum(1<<i for i in (2,5,8)),SIMPLEX),
            ("Z",tuple(patch.hz),sum(1<<i for i in (6,7,8)),DSPACE)):
        child = []
        for i in range(15):
            erased = sum(1<<j for j,site in enumerate(patches[i]) if site in pauli)
            child.append(sector_bound(9,checks,logical,erased,[q]*9))
        lost = sum(1<<i for i,r in enumerate(child) if r==1)
        upper = sector_bound(15,outer_checks,ONES,lost,child)
        if upper == 1:
            raise ValueError("pivot footprint erases a logical observable")
        outputs[axis] = dict(erased_children=supp(lost),child_upper=list(map(str,child)),upper=str(upper))
    total = sum(Fraction(row["upper"]) for row in outputs.values())
    return dict(scope="first coherent RM gauge pivot on dual d3 children",
                input="ideal dual RM15 over dual d3 patches; arbitrary reference",
                output="ideal terminal recovery to partially fixed RM logical basis",
                checked_field_words=checked, u_sites_one_based=[i+1 for i in supp(U)],
                v_sites_one_based=[i+1 for i in supp(V)], p=str(P),depth=depth,
                footprint=[SIDE_X,SIDE_Y],peak_reserved_sites=SIDE_X*SIDE_Y,
                occupied_qubit_ticks=sum(sum(len(op)-1 for op in row) for row in tape),
                physical_locations=sum(map(len,tape)),tape_sha256=digest(tape),
                active_pauli={str(q):a for q,a in sorted(pauli.items())},reset_meters=meters,
                physical_signed_pullbacks=["new Z gauge to old +X gauge","logical X","logical Z"],
                outside_site_dirty=str(q),sectors=outputs,half_diamond_upper=str(min(1,total)),
                upper_sci=sci(total,8), target_achieved=total<Fraction(1,10**10))


def six_pivots():
    """Choose six commuting-Z pivots and check their combined signed map."""
    # Restrict the current X stabilizer space by one new absorbing Z check.
    active = span(DSPACE)
    ordinary = span(SIMPLEX)
    out = []
    candidates = sorted(span(DSPACE),key=lambda w:(w.bit_count(),w))
    for j in range(6):
        v = V if not j else next(w for w in candidates if any(dot(w,u) for u in active))
        u = U if not j else next(w for w in candidates if w in active and dot(w,v))
        reduced = {w for w in active if not dot(w,v)}
        for b in (0,1):
            words = {w ^ (b*ONES) for w in active}
            if {w ^ u for w in words} != words or dot(v,ONES):
                raise ValueError("wrong logical sign during re-entry")
            if {w for w in words if not dot(w,v)} != {w ^ (b*ONES) for w in reduced}:
                raise ValueError("wrong projected logical column")
        if 2*len(reduced) != len(active):
            raise ValueError("dependent gauge pivot")
        active = reduced
        out.append(dict(u=[i+1 for i in supp(u)],v=[i+1 for i in supp(v)]))
    if active != ordinary:
        raise ValueError("incomplete gauge fixing")
    return out


def joined(root,pivot):
    from .cuccaro_clifford_join import (
        RESEARCH_BLOBS,
        RESEARCH_COMMIT,
        bind_research,
        terminal_h_signatures,
        upper_step,
    )
    surface = bind_research(root)
    from raw_t import columns,schedule
    from raw_t_outer import adjoint_check,groups_bound,observations
    raw = json.loads((surface/"raw_t.json").read_text())
    rows,pivots,_,_ = schedule()
    if json.loads(json.dumps(rows)) != raw["schedule"]:
        raise ValueError("raw T tape mismatch")
    _,groups = columns(rows,pivots)
    adjoint_check(rows,pivots,groups)
    # On each inactive leaf the H tick and every subsequent data idle have
    # the same terminal Pauli response after transporting them back across H.
    groups += terminal_h_signatures()*(1+pivot["depth"])
    tables = []
    for branch in (0,1):
        counts = defaultdict(Counter)
        for group in groups:
            for key,effect in {observations(v,branch) for v in group}:
                counts[key][effect] += 1
        table = {k:min(m,key=lambda e:(-m[e],e)) for k,m in counts.items()}
        table[0,0,0] = (0,0,0)
        tables.append(table)

    @lru_cache(None)
    def fails(v):
        for branch,table in enumerate(tables):
            key,effect = observations(v,branch)
            if table.get(key,(0,0,0)) != effect:
                return True
        return False

    leaf = groups_bound(groups,fails)
    regular = upper_step(Fraction(leaf["upper"]))
    exceptional = Fraction(1)
    history = [dict(level=1,ordinary=str(regular),active_path="1")]
    while exceptional >= Fraction(1,10**10):
        # At the next node a bad exceptional child needs at least one bad
        # sibling; even a good exceptional child cannot save two bad siblings.
        exceptional = up(1-(1-regular)**14
                         -(1-exceptional)*14*regular*(1-regular)**13,32)
        regular = upper_step(regular)
        if len(history)>32:
            raise ValueError("specified outer protection did not close")
        history.append(dict(level=len(history)+1,ordinary=str(regular),
                            active_path=str(exceptional)))
    n = 15**len(history)
    interval = pivot["depth"]
    active_extra = pivot["occupied_qubit_ticks"]-135*interval
    sites = 28*n
    depth = len(rows)+1+interval
    return dict(research_reference_commit=RESEARCH_COMMIT,research_git_blobs=RESEARCH_BLOBS,
                operation="full protected T then H, then first gauge pivot on one innermost RM node",
                output="all CSS layers dual with one named partly fixed innermost node",
                inactive_leaf_locations=len(groups),inactive_leaf_bound=leaf,history=history,
                levels=len(history),raw_gate="TDG and conditional SDG" if len(history)%2 else "T and conditional S",
                leaves=n,peak_reserved_sites=sites,depth=depth,qubit_ticks=sites*depth,
                occupied_qubit_ticks=n*(raw["occupied_qubit_ticks"]+9+9*interval)+active_extra,
                physical_locations=n*len(groups)+pivot["physical_locations"]-135*interval,
                ideal_intermediate_recoveries=0,exact_half_diamond_upper=str(exceptional))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify",type=Path)
    cli.add_argument("--research-root",type=Path)
    args=cli.parse_args()
    pivot=result()
    proof=dict(installed_pivot=pivot,ideal_full_reentry=six_pivots())
    if args.research_root:
        proof["joined"]=joined(args.research_root,pivot)
    if args.verify:
        saved=json.loads(args.verify.read_text())
        if not args.research_root:
            saved.pop("joined",None)
        if proof != saved:
            raise SystemExit("gauge-pivot receipt mismatch")
        print("Replayed the coherent gauge pivot" +
              (" and full joined protected T-H history." if args.research_root else "."))
    else:
        print(json.dumps(proof,indent=2))
