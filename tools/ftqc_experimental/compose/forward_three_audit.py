"""Audit both active monitors and the all-orders risk of three forward carries."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from .active_cut_pair_audit import fault_alphabet, move, decoder, cover
from .four_root_audit import pauli_step
from .protected_forward_three import overlap_circuit, PATCHES, LEVELS
from .reverse_shared_noise_audit import conjugate, recurse, held_errors


def active_gates(rows):
    return [op for row in rows for op in row if op[0] != "I"]


def check_commutation(unitary, observables):
    gates = active_gates(unitary)
    scale = 8 ** sum(op[0]=="CCZ" for op in gates)
    for observable in observables:
        terms = {observable:1}
        for op in gates:
            terms = pauli_step(terms,op)
        if terms != {observable:scale}:
            raise ValueError("gate changes transferred monitor or feedback Pauli")


def audit():
    pre,checks,middle,monitor,last,fb = overlap_circuit()
    upper,lower = PATCHES[4][0],PATCHES[4][3]
    check_commutation(middle,[(1<<upper,0),(0,(1<<upper)|(1<<lower))])
    feedback = [(None,a,None,None,s) for a,s in fb.items()]
    sources = [[] for _ in range(14)]
    def record(errors):
        for i,patch in enumerate(PATCHES):
            for axis in (0,1):
                masks = frozenset(sum(((v[axis]>>q)&1)<<k for k,q in enumerate(patch))
                                  for v in errors)
                if masks != {0}:
                    sources[2*i+axis].append(masks)
    def instrument(labels,rows):
        return {(x,z) for x,z,_ in move(labels,active_gates(rows),feedback)}
    def backwards(labels,rows):
        errors = set()
        for x,z,*_ in labels:
            errors.update(conjugate((x,z),active_gates(rows[::-1])))
        return errors
    def cold(edges):
        return ((x,z,0) for x,z in edges)
    # Pull the second monitor back across the entire middle gate, using
    # measured observables and corrections whose exact commutation was checked.
    before = pre + checks
    for i,row in enumerate(before):
        for op in row:
            marked = instrument(fault_alphabet(op),before[i+1:])
            record(instrument(cold(marked),monitor))
    for i,row in enumerate(middle):
        for op in row:
            marked = backwards(fault_alphabet(op),middle[:i+1])
            record(instrument(cold(marked),monitor))
    for i,row in enumerate(monitor):
        for op in row:
            record(backwards(instrument(fault_alphabet(op),monitor[i+1:]),middle))
    for i,row in enumerate(last):
        for op in row:
            record(backwards(fault_alphabet(op),middle+last[:i+1]))
    tables = decoder()
    counts = [cover(v,tables[i%2]) for i,v in enumerate(sources)]
    grades = [(m,a,b,a+b,d,min((m-1)//2,m-1-f),f,(m-1)//2)
              for m,a,b,d,f in LEVELS]
    active = sum(recurse(counts,grades))
    return counts,active,active+held_errors(28,grades,1018)


def verify(receipt):
    counts,active,total = audit()
    expected = [(row["single"],row["pair"],row["triple"]) for row in receipt["leaf_covers"]]
    if (counts != expected or active != Fraction(receipt["active_half_diamond_upper"])
        or total != Fraction(receipt["full_bank"]["whole_interval_upper"])):
        raise ValueError("three-carry independent audit disagrees")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",required=True,type=Path)
    args = parser.parse_args()
    verify(json.loads(args.verify.read_text()))
    print("Verified both signed monitor commutators, 42 location counts and the full-bank probability.")
