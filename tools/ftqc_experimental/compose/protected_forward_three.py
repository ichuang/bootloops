"""Three surface carry stages with the second active check concurrent with the third gate."""
import argparse
from fractions import Fraction
import json
from math import prod
from pathlib import Path

from ftqc_codes.codes import rotated_surface
from ftqc_compose.__main__ import digest
from .active_six_three import DATA, SIDE, PATCHES, advance, circuit, lift
from .carry_handoff import _recover
from .protected_pair import CHECKS, count_cover, native_modes, recovery_table, transport
from .protected_pair_turn import held_bank

LEVELS = ((4, 1, 0, 1, 1), (6, 0, 3, 2, 0), (5, 2, 0, 0, 2),
          (8, 2, 1, 2, 2), (9, 2, 2, 2, 2), (9, 2, 2, 2, 2))


def overlap_circuit():
    first, checks, middle, _, third = circuit(True)
    upper, lower = PATCHES[4][0], PATCHES[4][3]
    r, s = upper-1, lower-1
    owned = {upper, lower, r, s}
    if owned & DATA != {upper, lower}:
        raise ValueError("fresh E check meters overlap data")
    feedback = {lift(q,0):lift(v,0) for _,q,_,_,v in CHECKS}
    feedback[upper] = s
    measurement = [[("R",r),("R",s)], [("CX",upper,r),("CX",lower,s)],
                   [("CX",r,s)], [("CX",upper,r)], [("M",r),("M",s)],
                   [], [("X_IF",upper)]]
    monitor, last = [], []
    for t, (gates, row) in enumerate(zip(measurement, third)):
        if any(op[0] != "I" and owned.intersection(op[1:]) for op in row):
            raise ValueError("third gate overlaps the check")
        last.append([op for op in row if not owned.intersection(op[1:])])
        used = {q for op in gates for q in op[1:]}
        live = owned if t < 5 else {upper, lower}
        monitor.append(gates + [("I",q) for q in sorted(live-used)])
    return first, checks, middle, monitor, last, feedback


def covers():
    first, checks, middle, monitor, last, feedback = overlap_circuit()
    upper, lower = PATCHES[4][0], PATCHES[4][3]
    sources = [[] for _ in range(14)]

    def capture(terms):
        for i, patch in enumerate(PATCHES):
            for axis in (0, 1):
                masks = frozenset(sum((term[axis]>>q & 1)<<j for j,q in enumerate(patch))
                                  for term in terms)
                if masks != {0}:
                    sources[2*i+axis].append(masks)

    def through(terms, rows):
        return {(x,z) for x,z,_ in advance(terms, rows, feedback)}

    def backward(terms, rows):
        for row in reversed(rows):
            for op in row:
                if op[0] != "I":
                    terms = transport(terms, op)
        return terms

    def checked(terms):
        # The complete middle gate commutes with the measured Z pair
        # and with the single-site X correction, including off the codespace.
        return {(x ^ (1<<upper) if ((x>>upper)^(x>>lower))&1 else x, z)
                for x,z in terms}

    before = first + checks
    for i, row in enumerate(before):
        for op in row:
            capture(checked(through(set(native_modes(op)), before[i+1:])))
    for i, row in enumerate(middle):
        for op in row:
            terms = {(x,z) for x,z,_ in native_modes(op)}
            capture(checked(backward(terms, middle[:i+1])))
    for i, row in enumerate(monitor):
        for op in row:
            capture(backward(through(set(native_modes(op)), monitor[i+1:]), middle))
    for i, row in enumerate(last):
        for op in row:
            terms = {(x,z) for x,z,_ in native_modes(op)}
            capture(backward(terms, middle + last[:i+1]))

    code = rotated_surface(3)
    tables = [recovery_table(code.hz,7), recovery_table(code.hx,73)]
    return [count_cover(src, tables[i%2]) for i,src in enumerate(sources)]


def report():
    first, checks, middle, monitor, last, _ = overlap_circuit()
    rows = first + checks + middle + [a+b for a,b in zip(monitor,last)]
    leaf = covers()
    qs = [Fraction(r["upper"]) for r in leaf]
    histories, sectors, bank_levels = [], [], []
    for m,a,b,d,f in LEVELS:
        c = a+b
        e = min((m-1)//2, m-1-f)
        g = (m-1)//2
        if max(c+d, e)+f >= m:
            raise ValueError("third product may alias the punctured constant")
        roles = (a,b,c,d,e,f,g)
        sectors.append([m,*roles])
        bank_levels.append((m,a,b,d))
        qs = [_recover(m, m-1-roles[j//2] if j%2 else roles[j//2], v)
              for j,v in enumerate(qs)]
        histories.append(list(map(str, qs)))
    coords = prod(2**m-1 for m,*_ in LEVELS)
    bank = held_bank(len(rows), coords, bank_levels, count=1025-len(PATCHES))
    # The two fresh second-check meters may occupy other physical sites
    # from those used at the first bank. Price their union for the whole tape.
    sites = {q for row in rows for op in row for q in op[1:]}
    peak = max(len({q for op in row for q in op[1:]}) for row in rows)
    bank["whole_interval_sites"] = bank["sites"] + len(sites)*coords
    bank["whole_interval_peak_qubits"] = bank["sites"] + peak*coords
    total = min(Fraction(1),sum(qs)+Fraction(bank["spectator_half_diamond_upper"]))
    bank["whole_interval_upper"] = str(total)
    return dict(menu="native connected CCZ", p="1/10000",
                scope="three forward carry Toffolis, active checks on C and E",
                physical_ticks=len(rows), cell_locations=sum(map(len,rows)),
                cell_reserved_sites=len(sites), cell_peak_occupied=peak,
                coordinates=coords, cell_sha256=digest(rows), leaf_covers=leaf,
                levels=sectors, sector_histories=histories, active_half_diamond_upper=str(min(Fraction(1),sum(qs))),
                full_bank=bank, passes_whole_interval=total<Fraction(1,10**10),
                full_adder_certified=False)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", type=Path)
    args = cli.parse_args()
    data = report()
    if args.verify:
        if data != json.loads(args.verify.read_text()):
            raise SystemExit("concurrent carry-check receipt mismatch")
        print("Verified the three forward carries and both active handoffs.")
    else:
        print(json.dumps(data,indent=2))
