"""Independent coherent-lift, circuit census, and paired-copy moment audit.

From the BootLoops root run:
PYTHONPATH=tools python3 -B -m ftqc_compose.runway_audit tools/ftqc_compose/examples/runway-adder-512.receipt.json

The shared inputs are the physical mesh generator, the prime list, the candidate
tilts, and the definitions of the quantum codes. The oracle does not import
the producer's conditional-moment evaluator, routing proof, or overlap routine.
"""

import argparse
import json
from collections import Counter, defaultdict
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

from ftqc_gadgets.cyclic_mesh import mesh_layout, mesh_route


def check(condition, message):
    if not condition:
        raise ValueError(message)


def radix_columns(radices, height, moduli):
    """Compare V* translation V to exact weighted sums, retaining every sign."""
    width = prod(radices)
    length = 2*height - 1
    scales = [prod(radices[:i]) for i in range(len(radices))]
    weights = [min(j+1, length-j) for j in range(length)]
    norm = sum(v*v for v in weights)

    def key(word):
        return tuple(t % m for m in moduli for t in word)

    columns = {}
    inverse = {}
    for x in range(width):
        digits = [(x//s) % r for s,r in zip(scales,radices)]
        entries = []
        for lifts in product(range(length), repeat=len(radices)):
            word = tuple(
                bit + radix*lifts[i] - (lifts[i-1] if i else 0) + length-1
                for i,(bit,radix) in enumerate(zip(digits,radices)))
            entry = key(word)
            if entry in inverse:
                raise ValueError("lift collides in CRT space")
            amplitude = prod(weights[j] for j in lifts)
            inverse[entry] = x,amplitude
            entries.append((word,amplitude))
        columns[x] = entries

    for a in range(width):
        digits = [(a//s) % r for s,r in zip(scales,radices)]
        for x,entries in columns.items():
            overlap = 0
            for word,amplitude in entries:
                translated = key([v+b for v,b in zip(word,digits)])
                if translated in inverse:
                    dest,other = inverse[translated]
                    check(dest==(x+a)%width, "off-diagonal logical overlap")
                    overlap += amplitude*other
            # Crossing each prefix boundary increments one digit's lift.
            boundaries = [r*s for r,s in zip(radices,scales)]
            carries = sum(x%b + a%b >= b for b in boundaries)
            expected = norm**(len(radices)-carries) * (norm-height)**carries
            check(overlap==expected, "incorrect projected logical amplitude")
    return width**2,len(inverse)


def scaled_controls():
    cases = (((2,4,2),2,(5,7)), ((4,2),3,(7,11)), ((2,2,4),3,(5,11)))
    counts = [radix_columns(*case) for case in cases]
    try:
        radix_columns((2,4),3,(3,))
    except ValueError as exc:
        check(str(exc)=="lift collides in CRT space", "incorrect negative-control failure")
    else:
        raise ValueError("undersized CRT capacity escaped detection")
    return tuple(sum(column) for column in zip(*counts))


def routes(prime):
    """Trace output tokens backward through all shifts, checking each matching."""
    mesh = mesh_layout(prime)
    placed = mesh["placement"]
    columns = mesh["width"]
    sites = columns*mesh["height"]
    worst = [0]*prime
    swaps = []
    for shift in range(prime):
        route = mesh_route(prime,shift)
        check(len(route)==columns+mesh["height"], "unexpected routing duration")
        labels = [None]*sites
        counts = [0]*prime
        for j,v in enumerate(placed):
            labels[v] = j
        for layer in reversed(route):
            touched = set()
            for i,k in layer:
                check(0<=i<sites and 0<=k<sites and i not in touched and k not in touched,
                      "invalid simultaneous routing edges")
                check(abs(i//columns-k//columns)+abs(i%columns-k%columns)==1,
                      "nonlocal routing edge")
                touched.update((i,k))
                a,b = labels[i],labels[k]
                if a is not None and b is not None:
                    counts[a] += 3
                    counts[b] += 3
                labels[i],labels[k] = b,a
        check([labels[k] for k in placed]==[(j+shift)%prime for j in range(prime)],
              "incorrect terminal placement")
        worst = [max(a,b) for a,b in zip(worst,sorted(counts))]
        swaps.append(sum(map(len,route)))
    return sorted(Counter(worst).items()),swaps,sites,3*(columns+mesh["height"])


def decimal_bound(value, rounding=ROUND_CEILING):
    value = Fraction(value)
    with localcontext() as ctx:
        ctx.rounding = rounding
        return Decimal(value.numerator)/Decimal(value.denominator)


def paired_moment(n, threshold, shared, depth, p, tilt):
    """Conditionally independent copies agree on shared indicators of a rail."""
    # Positive joint probabilities from the exact indicator distribution.
    clean = (1-p)**depth
    clean_both = (1-p)**(2*depth-shared)
    probabilities = ((0,0,clean_both), (0,1,clean-clean_both),
                     (1,0,clean-clean_both), (1,1,1-2*clean+clean_both))
    transitions = [(a,b,decimal_bound(v)) for a,b,v in probabilities]
    state = {(0,0):Decimal(1)}
    for _ in range(n):
        new = defaultdict(Decimal)
        for (i,j),mass in state.items():
            for a,b,v in transitions:
                key = min(threshold+1,i+a), min(threshold+1,j+b)
                new[key] += mass*v
        state = new

    def charge(marks):
        return min(2, max(0, marks-threshold+1))

    weights = [decimal_bound(tilt**k) for k in range(5)]
    return sum(mass*weights[charge(i)+charge(j)] for (i,j),mass in state.items())


def oracle(receipt, precision):
    spec = receipt["spec"]
    widths = spec["widths"]
    blocks = len(widths)
    depth = receipt["deadline"]
    p = Fraction(spec["p"])
    height = spec["height"]
    radices = [1<<w for w in widths]
    radix = max(radices)
    maximum = 2*(radix-1) + (radix+1)*(2*height-2)
    capacity = prod(m for m,_ in spec["digits"])
    check(capacity>maximum and receipt["capacity"]==capacity and
          receipt["capacity_required"]==maximum+1, "CRT capacity mismatch")
    check([(digit["prime"], receipt["profiles"][digit["profile"]]["name"])
           for digit in receipt["digits"]]==[tuple(pair) for pair in spec["digits"]],
          "digit specifications differ")
    check(len(receipt["chunks"])==blocks and sum(widths)==receipt["width"],
          "chunk census differs")

    qubits = cx = shifts = max_depth = 0
    physical = Decimal(0)
    with localcontext() as ctx:
        ctx.prec = precision
        ctx.rounding = ROUND_CEILING
        for idx,digit in enumerate(receipt["digits"]):
            m = digit["prime"]
            name = spec["digits"][idx][1]
            bits = (m-1).bit_length()
            check(name=="parity" or (name=="affine16" and bits<=6), "unknown code")
            n,t = (16,2) if name=="affine16" else (2*((bits+3)//2),1)
            profile = receipt["profiles"][digit["profile"]]
            check((n,t)==(profile["n"],profile["flag_at_marks"]), "wrong inner parameters")
            hist,swaps,area,local_depth = routes(m)
            shifts += len(swaps)
            qubits += blocks*n*area
            max_depth = max(max_depth,local_depth)
            check(digit["qubits"]==n*area and digit["mesh_depth"]==local_depth,
                  "digit resource census differs")
            records = digit["fault"]
            check([list(h) for h in hist]==records["shared_tick_histogram"],
                  "incorrect shared indicator histogram")
            y = Fraction(records["tilt"])
            distance = (m+1)//2
            check(y>1 and records["distance"]==distance, "invalid Chernoff witness")
            moments = [paired_moment(n,t,s,depth,p,y)**k for s,k in hist]
            # Decimal.sqrt rounds to nearest even. One successor encloses it.
            numerator = prod(moments).sqrt().next_plus()
            rate = numerator / decimal_bound(y**distance,ROUND_FLOOR)
            check(Fraction(rate)<=Fraction(records["upper"]), "understated digit bound")
            physical += blocks*rate

            addend = spec["addend"]
            for radix,chunk in zip(radices,receipt["chunks"]):
                addend,command = divmod(addend,radix)
                shift = next(i for i in range(m) if (command+i*distance)%m==0)
                count = 3*n*swaps[shift]
                route = chunk["routes"][idx]
                check(chunk["command"]==command and route["prime"]==m and
                      (route["shift"],route["compiled_cx"])==(shift,count),
                      "compiled command or gate census differs")
                cx += count
        volume = qubits*max_depth
        held = (qubits,max_depth,volume,cx,volume-2*cx,volume-cx)
        fields = ("physical_qubits","deadline","qubit_ticks","compiled_cx",
                  "compiled_idles","compiled_locations")
        check(held==tuple(receipt[f] for f in fields), "global resource census differs")
        # Closed-form norm from summing j² on the two sides of the tent.
        norm = height**2 + (height-1)*height*(2*height-1)//3
        overlap = Fraction(norm-height,norm)
        minimum = overlap**blocks
        intrinsic = 1-minimum + (1-minimum**2)/2
        check(overlap==Fraction(receipt["one_carry_overlap"]) and
              intrinsic==Fraction(receipt["intrinsic_upper"]), "incorrect intrinsic bound")
        check(Fraction(physical)<=Fraction(receipt["physical_upper"]),
              "incorrect physical contribution")
        total = physical+decimal_bound(intrinsic)
        check(Fraction(total)<=Fraction(receipt["uniform_half_diamond_upper"])<Fraction(spec["target"]),
              "incorrect whole-channel bound or missed target")
        return shifts,held,physical,total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    args = parser.parse_args()
    source = json.loads(args.receipt.read_text())
    pairs, support = scaled_controls()
    shifts,counts,physical,total = oracle(source,55)
    _,_,physical_high,total_high = oracle(source,85)
    check(Decimal(0)<=total-total_high<Decimal("1e-60") and
          Decimal(0)<=physical-physical_high<Decimal("1e-60"),
          "precision cross-check failed")
    print(f"Verified {pairs} small input/addend pairs and {support} support words.")
    print(f"Verified {shifts} routes, {counts[0]} qubits, {counts[1]} ticks and {counts[2]} qubit-ticks.")
    print(f"Paired-copy whole-channel upper (85-digit outward arithmetic) {total_high}")


if __name__ == "__main__":
    main()
