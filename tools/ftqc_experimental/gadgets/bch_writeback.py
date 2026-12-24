"""Dense nearest-neighbor update of packed slot x3 from a live rail carry."""

from ftqc_codes.bch_address import bch_address, bch_basis
from .bch_fetch_tape import BORROWER, FIRST_MEMORY, RAILS, WIDTH, _parallel, _toward_middle, fetch_geometry
from .rail_shift_tape import _bits, _occupied, _physical_operations


def _dirty_cx(path):
    """Nearest-neighbor CX between endpoints, restoring arbitrary intermediates."""
    n = len(path)-1
    edges = list(range(n))
    if n > 1:
        edges += list(range(n-2,-1,-1)) + list(range(1,n)) + list(range(n-2,0,-1))
    return [[("CX",path[i],path[i+1])] for i in edges]


def writeback_tape(constants):
    """Append these three sections directly to fetch_tape(constants)."""
    k = _bits(constants)[2]
    site = {xy:i for i,xy in enumerate(fetch_geometry())}
    near = 1-k
    receiver = _toward_middle(site,range(16),[near,near+2],7)
    receiver += _dirty_cx([site[7,y] for y in (near+2,near+1,near)])

    # Reverse each CX's arrow in the read-parity tree. After coupling,
    # undoing this tree broadcasts the root into its exact 63-site support.
    parity = [[("CX",site[x,y],site[x,y+1]) for x in range(3,12)] for y in range(-8,-2)]
    parity += _toward_middle(site,range(3,12),[-2],7)
    memory = [[("CX",t,c) for _,c,t in tick] for tick in parity]
    coupling = _dirty_cx([site[7,y] for y in range(near,-3,-1)])
    return [_parallel(receiver,memory), [_occupied(tick,WIDTH) for tick in coupling],
            _parallel(receiver[::-1],memory[::-1])]


def verify_writeback_tape(constants, tape):
    """Check three linear maps and their lack of phase on arbitrary raw input."""
    k = _bits(constants)[2]
    geo = fetch_geometry()
    source = geo.index((7,1-k))
    root = geo.index((7,-2))
    stages = _physical_operations(tape,geo,[range(WIDTH)]*3)
    selected = sum(1<<w for w in range(RAILS) if ((w>>4)&1) ^ k)
    rows = [1<<i for i in range(WIDTH)]
    for cut, ops in enumerate(stages):
        for op in ops:
            if op[0] != "CX":
                raise ValueError("writeback requires a phase-free CNOT network")
            _,c,t = op
            rows[t] ^= rows[c]
        if cut == 0:
            if rows[source] != selected or rows[BORROWER] != 1<<BORROWER:
                raise ValueError("incorrect receiver parity or borrowed bit")
            if any(v>>RAILS for v in rows[:RAILS]) or any(
                    v & ((1<<FIRST_MEMORY)-1) for v in rows[FIRST_MEMORY:]):
                raise ValueError("receiver and memory must reduce independently")
            coupled = rows.copy()
            coupled[root] ^= selected
        elif cut == 1 and rows != coupled:
            raise ValueError("incorrect coupling or unrestored intermediary")
    expected = [(1<<i) ^ (selected if i >= FIRST_MEMORY else 0) for i in range(WIDTH)]
    if rows != expected:
        raise ValueError("incorrect final controlled memory update or unrestored receiver")
    address = bch_address()
    if len(address["support"]) != WIDTH-FIRST_MEMORY or address["support"] != address["x_support"]:
        raise ValueError("writeback requires the same 63 coordinates for logical X and Z")
    mask = sum(1<<j for j in address["x_support"])
    _, zs = bch_basis()
    if any((mask & z).bit_count()%2 != (j == 3) for j,z in enumerate(zs)):
        raise ValueError("write support fails the full logical-slot pairing")
    return dict(verified_cuts=3, verified_raw_generators=WIDTH, selected_rails=selected.bit_count(),
                address_basis_sha256=address["basis_sha256"], packed_slot=3,
                other_slots_preserved=len(zs)-1, borrowed_port_restored=True,
                receiver_restored=True, phases_preserved=True,
                ticks_by_stage=[len(s) for s in tape], locations_by_stage=[sum(map(len,s)) for s in tape])


def writeback_diagnostic():
    """Replay both circuits without recovery between them on a 512-bit allocation."""
    from fractions import Fraction
    from itertools import product
    from math import prod

    from ftqc_compose.__main__ import digest
    from ftqc_experimental.decoders.rail_shift_bound import rail_shift_bound
    from ftqc_experimental.uncompute.rail_shift import verify_workload_prefix
    from .bch_fetch_tape import fetch_tape, verify_fetch_tape

    p, target = Fraction(1,10000), Fraction(1,10**10)
    levels = ["golay"]*3
    idle_sites = bch_address()["n"]-(WIDTH-FIRST_MEMORY)
    cases = []
    for bits in product(range(2),repeat=3):
        before, after = fetch_tape(bits), writeback_tape(bits)
        prefix = verify_fetch_tape(bits,before)
        compiler = verify_workload_prefix(512,bits)
        update = verify_writeback_tape(bits,after)
        tape = before+after
        active = rail_shift_bound(tape,p,levels,WIDTH)
        depth = active["depth"]
        idle = rail_shift_bound([[[("I",0)] for _ in range(depth)]],p,levels,1)
        upper = min(Fraction(1), Fraction(active["upper"])+idle_sites*Fraction(idle["upper"]))
        limiting = max(active["rail_bounds"],key=lambda row:Fraction(row["upper"]))
        copies = prod(code["n"] for code in active["levels"])
        qubits = (WIDTH+idle_sites)*copies
        cases.append(dict(bits=list(bits), fetch_check_sha256=digest(prefix),
                          compiler_prefix_sha256=digest(compiler), writeback_check=update,
                          joined_tape_sha256=digest(tape), joined_fault_evidence_sha256=digest(active),
                          limiting_rail=limiting, depth=depth, physical_qubits=qubits,
                          physical_locations=active["physical_locations"]+idle_sites*copies*depth,
                          qubit_ticks=qubits*depth, active_upper=active["upper"],
                          idle_upper_per_site=idle["upper"], upper=str(upper)))
    worst = max(Fraction(case["upper"]) for case in cases)
    return dict(scope="packed x3 fetch, three forward carries and immediate x3 sum update",
                width=512, packed_slot=3, idle_sites=idle_sites, internal_recovery=False,
                levels=levels, p=str(p), target=str(target), target_achieved=worst < target,
                worst_upper=str(worst), full_adder_certified=False, cases=cases)


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path,metavar="RECEIPT")
    args = parser.parse_args()
    result = writeback_diagnostic()
    if args.verify:
        if json.loads(args.verify.read_text()) != result:
            raise SystemExit("writeback diagnostic differs from stored receipt")
        print("Verified joined writeback diagnostic")
    else:
        print(json.dumps(result,sort_keys=True,indent=2))
