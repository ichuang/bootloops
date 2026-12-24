"""Joined packed BCH fetch, three forward carries and selective slot-3 writeback."""

from fractions import Fraction
from itertools import product

from ftqc_codes.bch_address import bch_address, check_read_support
from ftqc_experimental.decoders.transported_golay import sector_upper, transported_bound
from ftqc_experimental.gadgets.bch_fetch_tape import (
    FIRST_MEMORY,
    WIDTH,
    fetch_geometry,
    fetch_tape,
    verify_fetch_tape,
)
from ftqc_experimental.gadgets.bch_writeback import verify_writeback_tape, writeback_tape
from ftqc_experimental.uncompute.rail_shift import verify_workload_prefix

from ftqc_compose.__main__ import digest
from ftqc.exact import probability
from ftqc.exact import fields
from ftqc.exact import sci


def packed_writeback_result(spec):
    fields(spec,"kind","width","golay_levels","cuts","p","target")
    width = spec["width"]
    if type(width) is not int or not 5 <= width <= 512:
        raise ValueError("expected width 5 through 512")
    cuts = spec["cuts"]
    if not isinstance(cuts,list) or len(cuts) != 2:
        raise ValueError("declare a common decoder cut for each third public bit")
    p, target = probability(spec["p"]), probability(spec["target"])
    levels = spec["golay_levels"]
    address = bch_address()
    check_read_support(address["n"],address["radius"],3,address["support"])
    if len(address["support"]) != WIDTH-FIRST_MEMORY:
        raise ValueError("named source address must fill the physical read/write interface")
    packed_slots = 2*width-2-7
    if packed_slots > address["k"]:
        raise ValueError("workload exceeds the packed logical capacity")
    idle_sites = address["n"]-len(address["support"])
    cases = []
    limiting = None
    for bits in product(range(2),repeat=3):
        prefix,write = fetch_tape(bits),writeback_tape(bits)
        signed = verify_fetch_tape(bits,prefix)
        update = verify_writeback_tape(bits,write)
        compiler = verify_workload_prefix(width,bits)
        tape = prefix+write
        evidence = transported_bound(tape,cuts[bits[-1]],WIDTH,p,levels)
        depth = evidence["depth"]
        idle_upper = min(Fraction(1),2*idle_sites*sector_upper(depth,p,levels))
        upper = min(Fraction(1), Fraction(evidence["upper"])+idle_upper)
        coordinates = evidence["coordinates"]
        qubits = (WIDTH+idle_sites)*coordinates
        row = dict(constants=list(bits),fetch_sha256=digest(signed),compiler_sha256=digest(compiler),
                   writeback=update,tape_sha256=digest(tape),decoder_sha256=digest(evidence),
                   cut=evidence["cut"],depth=depth,physical_qubits=qubits,qubit_ticks=qubits*depth,
                   physical_locations=coordinates*(evidence["locations_per_coordinate"]+idle_sites*depth),
                   max_sector_cone=max(max(r["x_sources"],r["z_sources"]) for r in evidence["rows"]),
                   active_upper=evidence["upper"],idle_upper=str(idle_upper),upper=str(upper))
        if limiting is None or upper > Fraction(limiting[0]["upper"]):
            limiting = row,evidence
        cases.append(row)
    worst,evidence = limiting
    upper = Fraction(worst["upper"])
    return dict(status="conditional",scope="packed x3 read, three forward carries, immediate selective x3 sum update",
                width=width,p=str(p),target=str(target),packed_slot=3,packed_workload_slots=packed_slots,
                unaddressed_memory_sites=idle_sites,address_basis_sha256=address["basis_sha256"],
                address_support=address["support"],geometry_sha256=digest(fetch_geometry()),
                entry="ideal registered packed BCH and receiving rail encoding, arbitrary reference",
                exit="terminal Clifford-transported minimum-weight Golay recovery, packed and rail decoding with flag",
                noise="independent elementary location indicators, arbitrary operand Pauli labels",
                internal_recovery=False,full_adder_certified=False,limiting_constants=worst["constants"],
                max_depth=max(r["depth"] for r in cases),max_physical_qubits=worst["physical_qubits"],
                max_qubit_ticks=max(r["qubit_ticks"] for r in cases),cases=cases,
                limiting_decoder=evidence,upper=str(upper),upper_sci=sci(upper,8),target_achieved=upper<target)
