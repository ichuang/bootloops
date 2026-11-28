"""Test a systematic carry decode/re-encode against the complete Cuccaro increment."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from .cuccaro_screen import patch_ambiguity
from .cuccaro_reverse import logical_rows
from .cuccaro_memory import passive_limit
from .cuccaro_role_bounds import nested_bounds
from .surface_universal import schedule


def increment_witness(n):
    if type(n) is not int or n < 4:
        raise ValueError("expected width at least four")
    words = [0, (1 << n)-1]
    states = words.copy()

    def apply(*wires):
        *controls, target = wires
        for i, state in enumerate(states):
            if all(state >> q & 1 for q in controls):
                states[i] ^= 1 << target

    apply(n)
    sites = []
    for bit in range(n-1):
        x,y,z = n+bit,bit,n+bit-1 if bit else 2*n
        apply(x,y)
        apply(x,z)
        apply(z,y,x)
        if 1 <= bit < n-2:
            if [s >> x & 1 for s in states] != [0,1]:
                raise ValueError("carry does not distinguish the two columns")
            sites.append(x)
    apply(2*n-2,n-1)
    apply(2*n-1,n-1)
    for bit in reversed(range(n-1)):
        x,y,z = n+bit,bit,n+bit-1 if bit else 2*n
        apply(z,y,x)
        apply(x,z)
        apply(z,y)
    apply(n)
    if states != [(x+1) % (1<<n) for x in words]:
        raise ValueError("complete outputs or restored scratch differ")
    if len(sites) != n-3:
        raise ValueError("incomplete inter-Toffoli cuts")
    # One physical cut and one correlated reference phase are enough. Do
    # not multiply this probability by the number of possible cuts.
    logical_rows(3)
    p,target = Fraction(1,10_000),Fraction(1,10**10)
    lower = patch_ambiguity(3,p)
    gate_ticks = len(schedule())
    conversion_ticks = nested_bounds(7)["min_square_grid_layers"]
    wait = (n-2)*gate_ticks + len(sites)*conversion_ticks
    eb = passive_limit()
    return dict(width=n,addend=1,control_words=list(map(str,words)),ideal_outputs=states,
                inter_toffoli_carries_tested=len(sites),first_and_last_cut_wire=[sites[0],sites[-1]],
                permitted_cut="one carry is stored as its unmasked computational value on one d3 rotated patch at a fixed tick",
                p=str(p),target=str(target),allowed_whole_adder_half_diamond_lower=str(lower),
                target_exceeded_by=str(lower/target),systematic_route_refuted=lower>=target,
                passive_top_patch=dict(coherent_seven_level_gate_ticks=gate_ticks,
                                       coherent_role_switch_ticks_at_least=conversion_ticks,
                                       forward_wait_lower=wait,entanglement_breaking_after=eb,
                                       half_diamond_lower="1/2" if wait>=eb else "0",
                                       assumptions="top bit's full input block idles until central CNOT, serial installed Toffolis and separate coherent grid role conversions"))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width",type=int,default=512)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=increment_witness(args.width)
    if args.verify:
        if result != json.loads(args.verify.read_text()):
            parser.exit(2,"Cuccaro carry-cut witness mismatch\n")
        print("Verified the full increment witness at every systematic carry cut.")
    else:
        print(json.dumps(result,indent=2))
