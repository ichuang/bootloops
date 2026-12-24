"""Independent composition of the continuous surface-memory and voted-share costs."""
import argparse
from fractions import Fraction
from functools import lru_cache
import json
from math import comb
from pathlib import Path

from .cuccaro_memory import signatures, periodic_edges, walk_bound


def check_votes(count,pairs,padded):
    """Evaluate the installed network on every Boolean column at once."""
    n = 1 << count
    ones = (1 << n)-1
    columns = [(ones // ((1 << (1 << i))+1)) << (1 << i) for i in range(count)]
    if padded:
        columns.insert(0,0)
    for row in pairs:
        seen = set()
        for lo,hi in row:
            if lo in seen or hi in seen or lo==hi:
                raise ValueError("voter comparator shares a wire in a single stage")
            seen.update((lo,hi))
            a,b = columns[lo],columns[hi]
            columns[lo],columns[hi] = a&b,a|b
    observed = columns[len(columns)//2]
    target = bytearray(n//8)
    for pattern in range(n):
        if pattern.bit_count() > count//2:
            target[pattern//8] |= 1 << (pattern%8)
    if observed!=int.from_bytes(target,"little"):
        raise ValueError("voter misses a majority pattern")


@lru_cache(None)
def per_start(distance):
    # Reuse the established finite surface-memory lemma at its natural unit
    # (one patch, one start slice) instead of the share-storage calculator.
    value = Fraction()
    for axis in ("Z","X"):
        rows,n,_ = signatures(distance,axis)
        value += walk_bound(periodic_edges(rows,n),n)[0]
    return value


def audit(schedule,calculation,primary):
    n = 512
    p = Fraction(1,10000)
    sx = schedule["gate_service"]
    # Price a complete lane from its occupied pulse slots and verify disjoint
    # placement on the adjacent line, including pulse or idle on every qubit.
    lengths,risks = {},{}
    for gate,arity,expected in (("CX",2,7),("CCX",3,37 if primary else 16)):
        tape = sx[gate]["lane_tape"]
        count = 0
        for layer in tape:
            sites = [q for op in layer for q in op[1:]]
            if sorted(sites)!=list(range(arity)):
                raise ValueError("incomplete lane tick")
            if any(abs(a-b)!=1 for op in layer for a,b in zip(op[1:],op[2:])):
                raise ValueError("lane is not on one adjacent line")
            count += len(layer)
        if count!=expected or len(tape)!=(4 if arity==2 else (15 if primary else 6)):
            raise ValueError("wrong elementary lane count or depth")
        risks[gate] = comb(15,8)*(p*count)**8
        lengths[gate] = 4 + len(tape) + 4*len(schedule["sorter_layers"])
    check_votes(15,schedule["sorter_layers"],True)
    # Take the odd/even n=9 majority network from its specification.
    pairs = [[(i,i+1) for i in range(t%2,8,2)] for t in range(9)]
    check_votes(9,pairs,False)
    # Forward and reverse carries have N-2 nonlinear steps each. The central
    # sum, N-2 reverse sums and two public low-bit loads/clears are physical CXs.
    count_ccx = 2*(n-2)
    count_cx = 1 + (n-2) + 2
    service_ticks = 6 + count_ccx*lengths["CCX"] + count_cx*lengths["CX"]
    if service_ticks!=schedule["deadline_ticks"]:
        raise ValueError("public-mask or pulse service timing differs")
    faulty_vote = count_ccx*risks["CCX"] + count_cx*risks["CX"]
    # Read first, nine disjoint-pair sorting phases; then four copy stages,
    # one reset and one output pulse at the end of each complete call.
    duration = service_ticks + 1 + 3*9 + 4 + 2
    cycles = (duration+5)//6
    def bad(copies):
        return n*comb(9,5)*(1-(1-p)**copies)**5
    if len(calculation)!=2:
        raise ValueError("missing comparison distance")
    for row,distance in zip(calculation,(25,27)):
        area = n*(2*distance**2-1)+9*n
        if 3*15>9*n or row["io_sites"]!=9*n or row["evaluator_sites"]!=3*15:
            raise ValueError("voted lanes fail to fit emptied readout sites")
        if (row["distance"]!=distance or row["bank_rounds_per_call"]!=cycles
                or row["padding_before_final_fanout"]!=6*cycles-duration):
            raise ValueError("wrong distance or surface-round padding")
        if (Fraction(row["input_error"])!=bad(1) or Fraction(row["output_error"])!=bad(2)
            or Fraction(row["write_read_error_at_internal_join"])!=bad(3)
            or Fraction(row["evaluator_error"])!=faulty_vote):
            raise ValueError("wrong component probability")
        if len(row["calls"])!=2:
            raise ValueError("missing single or repeated call")
        for calls,joined in enumerate(row["calls"],1):
            ticks = 6*calls*cycles
            memory = n*(calls*cycles+1)*per_start(distance)
            total = memory + bad(1) + (calls-1)*bad(3) + bad(2) + calls*faulty_vote
            if (joined["calls"]!=calls or joined["peak_qubits"]!=area or
                joined["ticks"]!=ticks or joined["qubit_ticks"]!=ticks*area or
                Fraction(joined["bank_error"])!=memory or Fraction(joined["upper"])!=total or
                joined["meets_target"]!=(total<Fraction(1,10**10))):
                raise ValueError("joined channel resource or probability ledger differs")


def verify_menu(primary):
    root = Path(__file__).parent / "examples"
    evaluator = "cuccaro-measured-eval" + ("-primary" if primary else "") + "-512.receipt.json"
    menu = "primary" if primary else "native"
    calculation = root / f"cuccaro-measured-share-{menu}-512.receipt.json"
    audit(json.loads((root/evaluator).read_text()),json.loads(calculation.read_text()),primary)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary",action="store_true")
    verify_menu(parser.parse_args().primary)
    print("Verified both distances, one and two calls, both majority circuits and the three-location join.")
