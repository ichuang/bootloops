"""Independent signed-Walsh fault audit for the physical reverse CCX."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb

from . import active_cut_pair_audit as independent


@lru_cache(None)
def derivative(dx):
    # Integer Walsh spectrum, denominator eight. X^x Z^z is our basis.
    return [(k, weight) for k in range(8)
            if (weight := sum((-1)**((v==7)^((v^dx)==7)^((v&k).bit_count()%2))
                              for v in range(8)))]


def conjugate(label, gates):
    # Only terms within this single Pauli label interfere. Labels emitted
    # by a failed location are alternative choices of the adversary.
    terms = {label: 1}
    for gate, *qs in gates:
        if gate == "CCZ":
            new = Counter()
            for (x,z), coeff in terms.items():
                dx = sum(((x >> q) & 1) << i for i,q in enumerate(qs))
                for k,weight in derivative(dx):
                    add_z = sum(1 << q for i,q in enumerate(qs) if k >> i & 1)
                    new[x, z ^ add_z] += weight * coeff
            terms = {key:c for key,c in new.items() if c}
        elif gate == "CX":
            a,b = qs
            terms = {(x ^ ((x>>a&1)<<b), z ^ ((z>>b&1)<<a)): c
                     for (x,z),c in terms.items()}
        elif gate == "H":
            q, = qs
            new = {}
            for (x,z), c in terms.items():
                flip = (x ^ z) & (1 << q)
                new[x ^ flip, z ^ flip] = -c if x & z & (1 << q) else c
            terms = new
        else:
            raise ValueError(f"unexpected unitary {gate}")
    return set(terms)


def leaf_covers(start, checks, end, patches, feedback):
    source = [[] for _ in range(2*len(patches))]
    cut = len(start) + len(checks)
    tape = start + checks + end
    for index,row in enumerate(tape):
        before_cut = index < cut
        layers = tape[index+1:cut] if before_cut else tape[cut:index+1][::-1]
        gates = [g for layer in layers for g in layer if g[0] != "I"]
        for op in row:
            labels = independent.fault_alphabet(op)
            if before_cut:
                errors = {(x,z) for x,z,_ in independent.move(labels,gates,feedback)}
            else:
                errors = set()
                for x,z,_ in labels:
                    errors.update(conjugate((x,z),gates))
            for j,patch in enumerate(patches):
                for axis in (0,1):
                    masks = frozenset(sum(((v[axis]>>q)&1)<<i for i,q in enumerate(patch))
                                      for v in errors)
                    if masks != {0}:
                        source[2*j+axis].append(masks)
    decoders = independent.decoder()
    return [independent.cover(s, decoders[i%2]) for i,s in enumerate(source)]


@lru_cache(None)
def prefix(m,degree):
    n = 1 << m
    other = m-1-degree
    def low(r):
        if r == 0:
            return {0:1, n:1}
        if r == 1:
            return {0:1, n//2:2*(n-1), n:1}
        return independent.quadratic_spectrum(m)
    if degree <= 2:
        counts = low(degree)
        weights = {w-1:w*k//n for w,k in counts.items() if 0<w<=32 and k}
    elif other <= 2:
        dual = low(other)
        size = sum(dual.values())
        weights = {}
        for w in range(1,min(n,32)+1):
            moment = sum(k*sum((-1)**j*comb(h,j)*comb(n-h,w-j)
                               for j in range(max(0,w-n+h),min(w,h)+1))
                         for h,k in dual.items())
            count,rem = divmod(moment*w,size*n)
            if rem:
                raise ValueError("nonintegral punctured-word multiplicity")
            if count:
                weights[w-1] = count
    else:
        h = m-degree
        size = 1 << h
        flats = Fraction(1)
        for j in range(h):
            flats *= Fraction(n-(1<<j),size-(1<<j))
        weights = {size-1:int(flats)}
        return weights, min(16,size//2)
    return weights,min(16,n-1)


def sector(m,degree,q):
    if not 0 <= q <= 1:
        raise ValueError("bad probability")
    if q in (0,1):
        return q
    n = (1<<m)-1
    first = 1 << (m-degree-1)
    words, limit = prefix(m,degree)
    limit = max(first-1,limit)
    a,b = q.numerator,q.denominator
    # Sum the safe mass; this includes the full binomial tail as unsafe.
    good = 0
    for w in range(limit+1):
        possibilities = comb(n,w)
        bad = sum(k * sum(comb(d,h)*comb(n-d,w-h)
                          for h in range(max((d+1)//2,w-(n-d)),min(d,w)+1))
                  for d,k in words.items()) if w>=first else 0
        good += max(0,possibilities-bad)*a**w*(b-a)**(n-w)
    grid = 10**35
    return Fraction(grid - good*grid//(b**n),grid)


def recurse(covers, levels):
    q = [sum(Fraction(k,10000**j) for j,k in enumerate(row,1)) for row in covers]
    for m,*grades in levels:
        q = [sector(m,m-1-grades[i//2] if i%2 else grades[i//2],value)
             for i,value in enumerate(q)]
    return q


def held_errors(ticks, levels, count=1019):
    # Count distinctly marked subsets on all nine leaf data sites.
    probabilities = []
    idle_numerator = 10000**ticks - 9999**ticks
    p = Fraction(idle_numerator,10000**ticks)
    for index,winners in enumerate(independent.decoder()):
        bad = [x for x,outcome in enumerate(winners) if outcome]
        weights = Counter(mark.bit_count() for mark in range(512)
                          if any(mark & fail == fail for fail in bad))
        q = sum(k*p**w*(1-p)**(9-w) for w,k in weights.items())
        grid = 10**35
        q = Fraction(-(-q*grid//1),grid)
        for m,grade,*_ in levels:
            q = sector(m,m-grade-1 if index else grade,q)
        probabilities.append(q)
    return count*sum(probabilities)


def audit_case(include_sum):
    # The entered tape and grading are the shared specification. No producer
    # pullback, fault simulator, sector counter or arithmetic is called.
    from .protected_reverse import circuit, SIX_LEVELS, SEVEN_LEVELS
    from .protected_pair_turn import PATCHES, place
    from .protected_pair import CHECKS
    levels = SEVEN_LEVELS if include_sum else SIX_LEVELS
    pre,checks,end,_ = circuit(include_sum)
    feedback = [(axis,*map(place,qubits)) for axis,*qubits in CHECKS]
    rows = leaf_covers(pre,checks,end,PATCHES,feedback)
    active = sum(recurse(rows,levels))
    tick_count = len(pre+checks+end)
    total = active+held_errors(tick_count,levels)
    return dict(ticks=tick_count,leaf_counts=[list(row) for row in rows],
                active_upper=str(active),full_bank_upper=str(total))


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sum",action="store_true")
    parser.add_argument("--verify",type=Path,help="check the producer's complete receipt")
    args = parser.parse_args()
    result = audit_case(args.sum)
    if args.verify:
        receipt = json.loads(args.verify.read_text())
        leaf = [[r["single"],r["pair"],r["triple"]] for r in receipt["leaf_covers"]]
        expected = dict(ticks=receipt["physical_ticks"],leaf_counts=leaf,
                        active_upper=receipt["active_half_diamond_upper"],
                        full_bank_upper=receipt["full_bank"]["whole_interval_upper"])
        if result != expected:
            parser.exit(1,"independent reverse noise audit disagrees with receipt\n")
        print("Verified exact signed-Pauli fault counts and both exact error sums.")
    else:
        print(json.dumps(result,indent=2))
