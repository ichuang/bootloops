"""A physical Cuccaro evaluation on reliable classical input and output records."""
import argparse
from fractions import Fraction
import json
from math import comb
from pathlib import Path

from ftqc_compose.__main__ import digest
from .cuccaro_public_frame import compile_addend
from .surface_universal import path_ccz

P = Fraction(1,10_000)
LANES = 15


def lane(arity, *, primary=False):
    """One line of neighboring sites. I includes a disabled X_IF at load."""
    if arity not in (2,3):
        raise ValueError("expected CX or CCX")
    target = arity-1
    circuit = [[("R",q) for q in range(arity)],
               [("X_IF",q) for q in range(arity)]]
    if arity==3:
        h = [("I",0), ("I",1), ("H",2)]
        center = path_ccz(0,1,2) if primary else [[("CCZ",0,1,2)]]
        circuit.append(h)
        for layer in center:
            used = {q for op in layer for q in op[1:]}
            circuit.append(layer+[("I",q) for q in range(arity) if q not in used])
        circuit.append(h)
    else:
        circuit.append([("CX",0,1)])
    circuit.append([("M",q) for q in range(arity)])
    return circuit


def fanout():
    # Slot zero retains the original; its fifteen other slots feed the lanes.
    return [[(q,q+(1<<t)) for q in range(1<<t)] for t in range(4)]


def sorting_network():
    """Sixteen-wire bitonic sorting network. Each tuple is (low port, high port)."""
    layers = []
    for end in (2,4,8,16):
        stride = end//2
        while stride:
            pairs = []
            for i in range(16):
                j = i^stride
                if j>i:
                    pairs.append((j,i) if i&end else (i,j))
            layers.append(pairs)
            stride //= 2
    return layers


def voter(readings, network):
    if len(readings)!=LANES:
        raise ValueError("fifteen independent readings are required")
    wires = [0, *readings]
    for pairs in network:
        for i,j in pairs:
            u,v = wires[i], wires[j]
            wires[i], wires[j] = u&v, 1^((1^u)&(1^v))
    return wires[8]


def service(arity, *, primary=False):
    tape = lane(arity, primary=primary)
    locations = sum(map(len,tape))
    # If eight lanes have any faulty location, charge their specified
    # 8-subset. This event only involves elementary indicators.
    fail = comb(LANES,8)*(locations*P)**8
    depth = len(fanout())+len(tape)+4*len(sorting_network())
    return dict(arity=arity, lane_tape=[[list(op) for op in tick] for tick in tape],
                lane_elementary_locations=locations, physical_ticks=len(tape),
                ticks_including_classical_service=depth,
                per_gate_bad_support_upper=str(fail))


def run_on_records(width, addend, word, read_targets):
    """Drive each physical gate from the previous records and vote its fifteen readings."""
    prefix,common,suffix = compile_addend(width,addend)
    if not 0<=word<1<<width:
        raise ValueError("input record exceeds register")
    network = sorting_network()
    state = word
    for gate in prefix+common+suffix:
        target = gate[-1]
        if len(gate)==1:
            state ^= 1<<target
        else:
            inputs = tuple((state>>q)&1 for q in gate)
            readout = voter(read_targets(inputs), network)
            state = (state & ~(1<<target)) | (readout<<target)
    return state


def report(width=512, *, primary=False):
    _,path,_ = compile_addend(width,0)
    if any(len(set(g))!=len(g) for g in path):
        raise ValueError("classical fanout gates require distinct operand registers")
    ccx_count = sum(len(g)==3 for g in path)
    cx_count = sum(len(g)==2 for g in path)
    # Two low-bit CNOTs occur in the prefixes for odd commands.
    cx_worst = cx_count+2
    cx,ccx = service(2, primary=primary),service(3, primary=primary)
    # One tick initializes the reliable scratch and constants, two copies
    # per command bit are available in two more ticks, then adjacent XORs.
    # One parallel layer of controlled XORs at entry and another at exit
    # apply all public masks, including the separately targeted low output.
    public_ticks = 6
    total_ticks = public_ticks + ccx_count*ccx["ticks_including_classical_service"]+cx_worst*cx["ticks_including_classical_service"]
    upper = ccx_count*Fraction(ccx["per_gate_bad_support_upper"])+cx_worst*Fraction(cx["per_gate_bad_support_upper"])
    return dict(width=width, boundary="given reliable classical input records and public command; output in reliable classical records",
                p=str(P), native_connected_CCZ=not primary, physical_lanes=LANES,
                peak_quantum_sites=3*LANES, width_of_lane=3,
                common_gates=len(path), common_path_sha256=digest(path),
                wire_records=2*width-1, common_ccx=ccx_count, common_cx=cx_count,
                worst_case_extra_public_cx=2, public_mask_ticks=public_ticks,
                input_fanout_layers=[[list(pair) for pair in layer] for layer in fanout()],
                sorter_layers=[[list(pair) for pair in layer] for layer in sorting_network()],
                classical_sorter_ticks=4*len(sorting_network()),
                gate_service={"CX":cx,"CCX":ccx},
                deadline_ticks=total_ticks, required_six_tick_storage_rounds=(total_ticks+5)//6,
                all_command_record_failure_upper=str(upper), target_met=upper<Fraction(1,10**10),
                certifies_unknown_quantum_input=False)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",type=Path)
    cli.add_argument("--primary",action="store_true",help="use the Clifford+T menu")
    args=cli.parse_args()
    row=report(primary=args.primary)
    if args.verify:
        if row!=json.loads(args.verify.read_text()):
            raise SystemExit("measured Cuccaro evaluation receipt mismatch")
        print("Verified the public-command measured Cuccaro record evaluator.")
    else:
        print(json.dumps(row,indent=2))
