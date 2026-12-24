"""Protect four-bit surface carry cells with a quantum Shor code over the cyclic alphabet."""
import argparse
from fractions import Fraction
import json
from math import comb, prod
from pathlib import Path

from ftqc_compose.__main__ import digest
from .carry_handoff import _ceil_probability
from .cuccaro_four_root import circuit, CORNERS, PATCHES, P
from .protected_pair import transport


def mark_count(rows):
    """Union of the eight surface output-generator cones on the same elementary tape."""
    terms = set()
    for patch,corner in zip(PATCHES,CORNERS):
        y,x = divmod(corner,3)
        terms.add((0,sum(1<<q for q in patch[3*y:3*y+3])))
        terms.add((sum(1<<q for q in patch[x::3]),0))
    count = 0
    for row in reversed(rows):
        for op in row:
            g,*sites = op
            mask = sum(1<<s for s in sites)
            if any((x|z)&mask for x,z in terms):
                count += 1
                if g in ("H","CX","CCZ"):
                    terms = transport(terms,op)
                elif g == "R":
                    terms = {(x,z&~mask) for x,z in terms if not x&mask}
                elif g not in ("I","X"):
                    raise ValueError("unknown operation in observable cone")
    return count


def shor_cover(side, active, idle):
    """s children in one row run the translation; the other s(s-1) children idle."""
    if side < 3 or side%2 != 1 or not (0 <= active <= 1 and 0 <= idle <= 1):
        raise ValueError("expected an odd square side >=3 and valid rates")
    majority = side//2+1
    bad_shift = comb(side,majority)*(active**majority+(side-1)*idle**majority)
    active_row = min(1,side*active)
    idle_row = min(1,side*idle)
    bad_phase = (comb(side-1,majority)*idle_row**majority
                 + comb(side-1,majority-1)*active_row*idle_row**(majority-1))
    return _ceil_probability(min(1, bad_shift+bad_phase))


def difference_witness(modulus, command, order):
    """First nonzero mixed unit difference of the carry on a sum of row shares."""
    if modulus < 2 or not 0 <= command < modulus or order < 2:
        raise ValueError("invalid public carry or difference order")
    for base in range(modulus):
        delta = sum((-1)**(order-j)*comb(order,j)
                    * (((base+j)%modulus+command)//modulus) for j in range(order+1))
        if delta % modulus:
            return [base,delta%modulus]
    return None


def interface():
    rows = []
    for k in range(1,16):
        witnesses = [difference_witness(16,k,s) for s in (2,7,21)]
        if None in witnesses:
            raise ValueError("cross-word mixed difference vanished")
        rows.append(dict(low_word_command=k, orders=[2,7,21], base_and_residue=witnesses))
    long_case = difference_witness(16,1,15)
    if long_case != [0,1]:
        raise ValueError("missing odd factor in the long increment")
    return dict(alphabet="Z/16Z", incoming_carries=rows,
                full_increment=dict(independent_lower_words=127,
                                    tested_shares_per_word=15,
                                    total_distinct_input_shares=127*15,
                                    mixed_difference_mod_16=pow(long_case[1],127,16)),
                scope="exact code-preserving computational permutations from independent word shares",
                fault_threshold_result=False)


def report():
    sides = (3,7)
    width = 512
    words = width//4
    registers = []
    for k in range(16):
        rows = circuit(k)
        duration = len(rows)
        marks = mark_count(rows)
        # No internal correction. At the endpoint only the active leaves use
        # root extraction; all other leaves use ordinary d3 surface recovery.
        site = 1-(1-P)**duration
        idle = _ceil_probability(min(1,4*comb(9,2)*site**2))
        active = _ceil_probability(1-(1-P)**marks)
        history = [[str(active),str(idle)]]
        for s in sides:
            active,idle = shor_cover(s,active,idle),shor_cover(s,idle,idle)
            history.append([str(active),str(idle)])
        upper = min(1,active+(words-1)*idle)
        registers.append(dict(high_nibble=k, ticks=duration, tape_sha256=digest(rows),
                              cone_union_locations=marks, active_and_idle_word_upper=history,
                              full_register_half_diamond_upper=str(upper)))
    peak = words*36*prod(sides)**2 + prod(sides)
    total = max(Fraction(r["full_register_half_diamond_upper"]) for r in registers)
    return dict(width=width, p=str(P), menu="native connected CCZ", public_addends="k * 2^508 for 0 <= k < 16",
                shor_sides_inside_out=list(sides), word_alphabet="Z/16Z", commands=registers,
                whole_register_upper=str(total), passes=total<Fraction(1,10**10),
                peak_qubits=peak, max_ticks=max(r["ticks"] for r in registers),
                full_addend_family=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--interface",action="store_true",help="test cross-word carry locality")
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=interface() if args.interface else report()
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            parser.exit(2,"four-bit cyclic-word receipt mismatch\n")
        print("Verified the cross-word carry witnesses." if args.interface else
              "Verified sixteen full-register translations over surface carry cells.")
    else:
        print(json.dumps(result,indent=2))
