"""Four joined forward carries and packed x3 sum, with physically prepared raw buses."""

from collections import Counter
from fractions import Fraction
from itertools import product

from ftqc_codes import gf2
from ftqc_codes.bch_address import bch_address, bch_basis, check_read_support
from ftqc_decoders.character_basis import select_characters
from ftqc_decoders.window_margin import batch_cones, check_data_basis, window_sector_upper
from ftqc_gadgets.packed_four_window import (BORROWER, FIRST_MEMORY, LEFT, WIDTH, geometry,
                                             prepared_window_tape, verify_prepared_window,
                                             verify_window_compiler)
from ftqc.exact import sci


def four_window_result():
    from .__main__ import digest

    address = bch_address()
    support = address["support"]
    check_read_support(address["n"], address["radius"], 3, support)
    mask = gf2.from_supp(support)
    _, zs = bch_basis()
    if (len(support) != WIDTH-FIRST_MEMORY or address["x_support"] != support or
            any(gf2.dot(mask, z) != (i == 3) for i, z in enumerate(zs))):
        raise ValueError("incompatible BCH X/Z support or selective write pairing")
    p, target = Fraction(1, 10000), Fraction(1, 10**10)
    raw_zero = tuple(range(LEFT, BORROWER))
    idle_sites = address["n"]-len(support)
    coordinates = 23**4
    qubits = (WIDTH+idle_sites)*coordinates
    cases = []
    for public in product(range(2), repeat=4):
        physical = prepared_window_tape(public)
        action = verify_prepared_window(public, physical)
        compiler = verify_window_compiler(512, public)
        ledger = prepared_window_tape(public, physical=False)
        if (physical[0][1:] != ledger[0][1:] or physical[1:] != ledger[1:] or
                ledger[0][0] != [("I", q) for q in range(WIDTH)]):
            raise ValueError("physical and fault tapes disagree beyond the post-preparation source labels")
        masks = select_characters(ledger, WIDTH, raw_zero=raw_zero, shorten_above=299)
        check_data_basis(WIDTH, raw_zero, masks)
        counts, depth, locations = batch_cones(ledger, WIDTH, masks)
        histogram = Counter(counts)
        active = sum(number*window_sector_upper(size, p) for size, number in histogram.items())
        idles = 2*idle_sites*window_sector_upper(depth, p)
        upper = min(Fraction(1), active+idles)
        cases.append(dict(public=list(public), physical_tape_sha256=digest(physical),
                          compiler_prefix=compiler, signed_action=action,
                          masks=[hex(m) for m in masks], source_count_sha256=digest(counts),
                          source_histogram=[list(pair) for pair in sorted(histogram.items())],
                          active_upper=str(active), idle_upper=str(idles), upper=str(upper),
                          upper_sci=sci(upper, 6), largest_cone=max(counts), depth=depth,
                          physical_locations=(locations+idle_sites*depth)*coordinates,
                          raw_preparations=len(raw_zero)*coordinates, qubit_ticks=qubits*depth))
    worst = max(Fraction(row["upper"]) for row in cases)
    return dict(schema="ftqc_packed_prepared_four_window-1", scope="four forward carries and packed x3 sum",
                width=512, complete_adder=False, internal_recovery=False,
                interface="revised fixed eight-label-bit one-hot bank; original x3 on packed BCH slot 3; "
                          "third carry target starts zero; terminal ideal stabilizer recovery",
                packed_slot=3, address_basis_sha256=address["basis_sha256"],
                active_geometry=geometry(True), active_encoded_sites=WIDTH-len(raw_zero),
                raw_bus_locations=list(raw_zero), idle_bch_sites=idle_sites,
                levels=["golay"]*4, coordinates=coordinates, physical_qubits=qubits,
                decoder="minimum-weight concatenated Golay in 640 independent endpoint directions, "
                        "with raw bus computational-basis readouts",
                noise="independent post-location marks at probability at most p; arbitrary local Pauli labels",
                p=str(p), target=str(target), target_achieved=worst < target,
                upper=str(worst), upper_sci=sci(worst, 6), max_depth=max(r["depth"] for r in cases),
                max_qubit_ticks=max(r["qubit_ticks"] for r in cases), cases=cases)


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", type=Path)
    mode.add_argument("-o", "--output", type=Path)
    args = parser.parse_args()
    result = four_window_result()
    payload = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.verify:
        if json.loads(args.verify.read_text()) != json.loads(payload):
            parser.exit(2, "packed four-window receipt differs from replay\n")
        print("Verified four forward carries and the packed x3 sum on all 16 settings")
    elif args.output:
        args.output.write_text(payload)
    else:
        print(payload, end="")
