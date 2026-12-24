"""A nearest-neighbor Clifford+T Toffoli on three RM15-over-rotated patches."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from ftqc_codes.gf2 import dot
from ftqc_compose.__main__ import digest
from .cuccaro_gauge import SIMPLEX, DSPACE, ONES, span
from ftqc.exact import binomial_tail, up

# In a 6x6 square use the NW, NE, and SE 3x3 patches. Each logical
# representative runs from its remote end toward the internal junction.
PATCHES = tuple(tuple(6*(y+r)+x+c for r in range(3) for c in range(3))
                for x,y in ((0,0),(3,0),(3,3)))
LINES = ((12,13,14), (17,16,15), (33,27,21))
ROOTS = tuple(line[-1] for line in LINES)
P = Fraction(1, 10_000)


def path_ccz(a,b,c):
    """A phase-exact seven-T CCZ on the adjacent path a,b,c."""
    # The T phases implement 4abc=a+b+c-(a^b)-(b^c)-(a^c)+(a^b^c) mod 8.
    return [[('T',i) for i in (a,b,c)], [('CX',a,b)], [('TDG',b)],
              [('CX',b,c)], [('T',c),('CX',a,b)], [('CX',b,c)],
              [('TDG',c),('CX',a,b)], [('CX',b,c)], [('TDG',c),('CX',a,b)],
              [('CX',b,c)]]


def schedule():
    a,b,c = ROOTS
    basis = [('H',q) for q in LINES[2]]
    prep = [[('CX',line[i],line[i+1]) for line in LINES] for i in range(2)]
    center = path_ccz(a,b,c)
    raw = [basis,*prep,*center,*reversed(prep),basis]
    live = set().union(*PATCHES)
    tape = []
    for row in raw:
        used = [q for _,*args in row for q in args]
        if not set(used) <= live or len(set(used)) != len(used):
            raise ValueError("invalid matching")
        for op,i,*args in row:
            if op=='CX':
                j,=args
                if abs(i//6-j//6)+abs(i%6-j%6)!=1:
                    raise ValueError("nonlocal gate")
        tape.append(row+[('I',q) for q in sorted(live-set(used))])
    return tape


def signed_columns(tape):
    """Test all 512 active bitstrings in the local basis between end H gates."""
    if any({q for op,q,*_ in row if op=='H'} != set(LINES[2])
           for row in (tape[0],tape[-1])):
        raise ValueError("wrong target Fourier basis")
    for bits in product(range(2),repeat=9):
        words = dict(zip(sum(LINES,()), bits))
        initial = words.copy()
        phase = 0
        for row in tape[1:-1]:
            for op,q,*args in row:
                if op=='CX':
                    words[args[0]] ^= words[q]
                elif op in ('T','TDG'):
                    phase += (1 if op=='T' else -1)*words[q]
                elif op!='I':
                    raise ValueError("unexpected phase-network gate")
        target = 4
        for line in LINES:
            target *= sum(initial[q] for q in line)%2
        if words != initial or (phase-target)%8:
            raise ValueError("wrong signed parity-column action")


def code_checks():
    """Check the representative Paulis and every relative RM control product."""
    patch = rotated_surface(3)
    for k,block in enumerate(PATCHES):
        line = sum(1<<block.index(q) for q in LINES[k])
        opposite = 0b111 if k==2 else 0b001001001
        checks = patch.hz if k==2 else patch.hx
        if any(dot(line,h) for h in checks) or not dot(line,opposite):
            raise ValueError("not a logical representative")
    low,high = span(SIMPLEX),span(DSPACE)
    if len(low)!=16 or len(high)!=1024:
        raise ValueError("wrong RM dimensions")
    # X/Z weights in both orientations exclude nontrivial weight-1,2 logicals.
    for w in range(1,1<<15):
        if w.bit_count()>2:
            continue
        if ((not any(dot(w,h) for h in low) and w not in high)
            or (not any(dot(w,h) for h in high) and w not in low)):
            raise ValueError("RM distance below three")
    for a,b in product(range(2),repeat=2):
        for u,v in product(low,repeat=2):
            word = ((u^(a*ONES)) & (v^(b*ONES))) ^ ((a*b)*ONES)
            if word not in high:
                raise ValueError("controlled addition leaves target coset")


def role_obstruction():
    """Preserving placements of the literal coordinatewise Toffoli."""
    low,high = span(SIMPLEX),span(DSPACE)
    spaces = {1:low,2:high}
    x1,x2,x3,x4 = SIMPLEX
    proof = {}
    for a,b,c in product((1,2),repeat=3):
        # Try small monomials that realize each possible excessive degree.
        u,v = (x1&x2,x3) if a==2 else ((x3,x1&x2) if b==2 else (x1,x2))
        if u not in spaces[a] or v not in spaces[b]:
            raise ValueError("invalid logical-zero controls")
        w = u&v
        passing = (a,b,c)==(1,1,2)
        if (w in spaces[c]) != passing:
            raise ValueError("unexpected role witness")
        if not passing:
            zcheck = next(h for h in (low if c==2 else high) if dot(h,w))
            proof[f"{a}{b}{c}"] = dict(u=u,v=v,output=w,flipped_z_check=zcheck)
    # Both stages are evaluated on one physical basis path of the all-zero
    # encoded column, including a zero representative on each fresh target.
    first = x1 & x2
    second = first & x3
    if first not in high or first in low or second in high or not dot(second,x4):
        raise ValueError("wrong two-carry obstruction")
    return dict(degrees="1 ordinary, 2 dual; controls followed by target",
                preserving_roles="112",failed_assignments=proof,
                first_carry_one_based=[j for j in range(1,16) if first>>(j-1)&1],
                second_carry_one_based=[j for j in range(1,16) if second>>(j-1)&1],
                failed_z_check_one_based=[j for j in range(1,16) if x4>>(j-1)&1])


def recovery_table(checks,logical):
    """Minimum-weight sector section, with a deterministic integer tie break."""
    prediction = {}
    table = []
    syndromes = [tuple(dot(w,h) for h in checks) for w in range(512)]
    for w in sorted(range(512),key=lambda w:(w.bit_count(),w)):
        prediction.setdefault(syndromes[w],dot(w,logical))
    for w,key in enumerate(syndromes):
        table.append(prediction[key]!=dot(w,logical))
    return table


def step(components,op):
    """Transport a linear span of Pauli words, ignoring coefficient cancellations."""
    name,i,*args = op
    if name=='I':
        return components
    result = set()
    m = 1<<i
    for x,z in components:
        if name=='CX':
            j,=args
            result.add((x^(((x>>i)&1)<<j), z^(((z>>j)&1)<<i)))
        elif name=='H':
            flip = (x^z)&m
            result.add((x^flip,z^flip))
        elif name in ('T','TDG'):
            result.add((x,z))
            if x&m:
                result.add((x,z^m))
        else:
            raise ValueError("unexpected error propagation gate")
    return result


def malignant_locations(tape):
    patch = rotated_surface(3)
    bad_x = recovery_table(patch.hz,0b111)
    bad_z = recovery_table(patch.hx,0b001001001)

    def fails(x,z):
        for block in PATCHES:
            xs = sum(((x>>q)&1)<<i for i,q in enumerate(block))
            zs = sum(((z>>q)&1)<<i for i,q in enumerate(block))
            if bad_x[xs] or bad_z[zs]:
                return True
        return False

    locations = []
    checked = 0
    for tick,row in enumerate(tape):
        for gate,op in enumerate(row):
            operands = op[1:]
            # One union of every single-location tensor Pauli label.
            components = set()
            for labels in product(range(4),repeat=len(operands)):
                x = sum((lab&1)<<q for lab,q in zip(labels,operands))
                z = sum((lab>>1)<<q for lab,q in zip(labels,operands))
                components.add((x,z))
            checked += len(components)-1
            for later in tape[tick+1:]:
                for g in later:
                    components = step(components,g)
            if any(fails(x,z) for x,z in components):
                locations.append((tick,gate))
    return locations,checked


def receipt():
    tape = schedule()
    code_checks()
    signed_columns(tape)
    wrong = [[('TDG',*op[1:]) if op[0]=='T' and len(op)>1 and op[1]==ROOTS[0]
              else op for op in row] for row in tape]
    try:
        signed_columns(wrong)
    except ValueError:
        pass
    else:
        raise ValueError("wrong root phase escaped the signed-column control")
    malignant,labels = malignant_locations(tape)
    from .surface_universal_check import audit
    independently_malignant = audit(tape,PATCHES,LINES[2])
    if independently_malignant != malignant:
        raise ValueError("exact Fourier and propagated-span singleton masks disagree")
    if not malignant:
        raise ValueError("missing physical error control")
    locations = sum(map(len,tape))
    count = len(malignant)
    # A global bad coordinate includes every malignant singleton and every
    # pair of remaining physical locations, including idles on other data.
    q = count*P + comb(locations-count,2)*P**2
    levels = [str(q)]
    while q>=Fraction(1,10**10):
        next_q = up(binomial_tail(15,1,q),32)
        if next_q>=q:
            raise ValueError("outer protection fails to contract")
        levels.append(str(next_q))
        q = next_q
    # Independent binomial-tail route via the union of all size-two subsets.
    # The upward-rounded recursion above also agrees via the direct mass sum.
    current = Fraction(levels[0])
    for encoded in levels[1:]:
        direct = sum(comb(15,k)*current**k*(1-current)**(15-k) for k in range(2,16))
        if not direct <= Fraction(encoded) <= comb(15,2)*current**2:
            raise ValueError("invalid rounded outer recurrence")
        current = Fraction(encoded)
    n = 15**(len(levels)-1)
    return dict(operation="one coherent Toffoli; arbitrary encoded input and reference",
                control_outer="ordinary RM15 at every layer",
                target_outer="dual RM15 at every layer", leaf="three ordinary rotated d3 patches",
                boundary="ideal code inputs; one terminal syndrome decoder; no interior correction",
                p=str(P),levels=len(levels)-1,level_bounds=levels,
                uniform_half_diamond_upper=str(q),signed_columns=512,rm_control_pairs=1024,
                physical_locations_per_leaf=locations,singleton_labels_processed=labels,
                independent_exact_phase_audit_locations=len(independently_malignant),
                role_obstruction=role_obstruction(),
                malignant_singleton_locations=malignant,malignant_singletons=count,
                other_site_pairs=comb(locations-count,2),
                tape=tape,tape_sha256=digest(tape),leaf_copies=n,depth=len(tape),
                physical_qubits=27*n,footprint_reserved_sites=36*n,
                occupied_qubit_ticks=27*n*len(tape),elementary_locations=locations*n)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--verify',type=Path)
    args = parser.parse_args()
    proof = receipt()
    if args.verify:
        if json.loads(json.dumps(proof))!=json.loads(args.verify.read_text()):
            raise SystemExit("surface Toffoli receipt mismatch")
        print("Replayed the protected physical Toffoli.")
    else:
        print(json.dumps(proof,indent=2))
