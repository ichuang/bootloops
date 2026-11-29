"""Surface memory and physical I/O for a measured cyclic share of a quantum word."""
import argparse
from fractions import Fraction
from functools import lru_cache
import json
from math import comb
from pathlib import Path

from ftqc_codes.codes import rotated_plaquettes
from .cuccaro_memory import report as surface_memory

P = Fraction(1, 10000)
COPIES = 9


def comparisons():
    # Each pair has three sequential Boolean gates: XOR, AND, then XOR.
    return [[(i,i+1) for i in range(phase%2,COPIES-1,2)] for phase in range(COPIES)]


def vote(readings):
    if len(readings) != COPIES or any(bit not in (0,1) for bit in readings):
        raise ValueError("expected nine binary readings")
    values=list(readings)
    for pairs in comparisons():
        parity=[values[i]^values[j] for i,j in pairs]
        lower=[values[i]&values[j] for i,j in pairs]
        higher=[t^lo for t,lo in zip(parity,lower)]
        for (i,j),lo,hi in zip(pairs,lower,higher):
            values[i],values[j]=lo,hi
    return values[COPIES//2]


def fanout():
    live=1
    stages=[]
    while live<COPIES:
        extra=min(live,COPIES-live)
        stages.append([(i,live+i) for i in range(extra)])
        live+=extra
    return stages


def io(width):
    if type(width) is not int or width<1:
        raise ValueError("expected a positive word width")
    input_bad = width*comb(COPIES,5)*P**5
    copy_bad = 1-(1-P)**2
    output_bad = width*comb(COPIES,5)*copy_bad**5
    join_bad = width*comb(COPIES,5)*(1-(1-P)**3)**5
    return dict(physical_copies_per_bit=COPIES, io_sites=width*COPIES,
                destructive_z_readout_locations=width*COPIES,
                vote_classical_gates=3*width*sum(map(len,comparisons())),
                read_and_vote_ticks=1+3*len(comparisons()),
                classical_fanout_ticks=len(fanout()), fanout_xors=width*sum(map(len,fanout())),
                final_reset_locations=width*COPIES, final_x_or_idle_locations=width*COPIES,
                fanout_and_write_ticks=len(fanout())+2,
                input_vote_error_upper=str(input_bad),output_majority_error_upper=str(output_bad),
                consecutive_write_then_read_error_upper=str(join_bad))


@lru_cache(None)
def surface_spec(distance):
    # One round gives two start slices. The physical generator and integer
    # walk supersolution are identical for any finite round count thereafter.
    base=surface_memory(distance,1,1)
    per_start=sum(Fraction(x) for x in base["one_patch_sector_upper"].values())/2
    sites={(r+c,r-c) for r in range(distance) for c in range(distance)}
    sites.update((r+c-1,r-c) for _,(r,c),_ in rotated_plaquettes(distance))
    if len(sites)!=base["sites_per_patch"]:
        raise ValueError("surface layout does not match memory certificate")
    span=[1+max(s[i] for s in sites)-min(s[i] for s in sites) for i in (0,1)]
    return base, per_start, span


def report(evaluator_ticks=160000, width=512, shares=2, distance=29):
    if type(evaluator_ticks) is not int or evaluator_ticks<0 or shares not in (2,3):
        raise ValueError("expected nonnegative evaluator ticks and two or three shares")
    framing=io(width)
    bare=evaluator_ticks+framing["read_and_vote_ticks"]+framing["fanout_and_write_ticks"]
    rounds=(bare+5)//6
    ticks=6*rounds
    patches=(shares-1)*width
    base,per_start,span=surface_spec(distance)
    bank=min(Fraction(1),patches*(rounds+1)*per_start)
    combined=min(Fraction(1),bank+Fraction(framing["input_vote_error_upper"])
                 +Fraction(framing["output_majority_error_upper"]))
    return dict(width=width,shares=shares,p=str(P),evaluator_ticks=evaluator_ticks,total_ticks=ticks,
                padding_before_final_fanout=ticks-bare,surface_rounds=rounds,coherent_patches=patches,
                surface_distance=distance,sites_per_patch=base["sites_per_patch"],grid_box_per_patch=span,
                patch_schedule_sha256=base["schedule_sha256"],memory_locations_per_patch_round=base["locations_per_patch_round"],
                elementary_memory_locations=rounds*patches*base["locations_per_patch_round"],
                occupied_memory_qubits=patches*base["sites_per_patch"],framing=framing,
                memory_plus_io_peak_qubits=patches*base["sites_per_patch"]+framing["io_sites"],
                memory_per_start_slice_all_patches=str(patches*per_start),
                memory_half_diamond_upper=str(bank),memory_plus_io_error_upper=str(combined),
                window_is_below_target=combined<Fraction(1,10**10),
                scope="coherent share storage and measured-share endpoints; evaluator faults and sites are separate")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evaluator-ticks",type=int,default=160000)
    parser.add_argument("--width",type=int,default=512)
    parser.add_argument("--shares",type=int,choices=(2,3),default=2)
    parser.add_argument("--distance",type=int,default=29)
    parser.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=report(args.evaluator_ticks,args.width,args.shares,args.distance)
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            parser.exit(2,"measured-share memory receipt mismatch\n")
        print("Verified the coherent storage interval and measured-share I/O.")
    else:
        print(json.dumps(result,indent=2))
