"""One physical transfer of both Pauli operators for a packed BCH sum update."""

from fractions import Fraction
from itertools import product

from ftqc_codes.bch_address import bch_address, bch_basis, check_read_support
from ftqc.exact import sci
from ftqc_experimental.decoders.character_basis import character_bound, character_upper, select_characters
from ftqc_experimental.uncompute.rail_shift import _pass_stage, verify_workload_prefix
from .bch_fetch_tape import BORROWER, FIRST_MEMORY, RAILS, WIDTH, _old_match, _old_value, _parallel
from .rail_shift_tape import _bits, _occupied, _physical_operations, _swaps


# Each line circuit concentrates both all-X and all-Z on one site. The
# endpoints are the middle of the nine sites and the last of the seven.
_HORIZONTAL = (
    ((1, 0), (3, 4), (7, 8)), ((2, 1), (6, 7)),
    ((2, 3), (5, 6), (7, 8)), ((1, 0), (2, 3), (5, 4), (8, 7)),
    ((0, 1), (3, 2), (4, 5), (7, 6)), ((1, 2), (4, 3), (6, 5)),
    ((2, 3), (5, 4)), ((3, 4),),
)
_VERTICAL = (
    ((0, 1), (5, 6)), ((1, 2), (4, 5)), ((0, 1), (2, 3)),
    ((1, 0), (3, 4)), ((2, 1), (4, 3), (5, 6)), ((3, 2), (4, 5)),
    ((4, 3), (5, 6)), ((5, 4),), ((6, 5),),
)


def fused_geometry():
    """A fixed square grid; each Fourier branch adjoins a different borrower edge."""
    sites = []
    for w in range(RAILS):
        c, z, d, v = ((w >> q) & 1 for q in (2, 3, 4, 5))
        sites.append(((1 - 2*v) * (1 + 2*(w & 3) + c), 2*z + d))
    sites.append((0, 0))
    sites.extend((x, y) for y in range(-7, 0) for x in range(-4, 5))
    return sites


def _swap_gates(edges):
    return [[op for op in tick if op[0] != "I"] for tick in _swaps(edges, width=WIDTH)]


def fused_tape(constants):
    """Two carry permutations, transfer, local carry, local sum, and restoration."""
    a0, a1, k = _bits(constants)
    near = 1-k
    site = {xy: i for i, xy in enumerate(fused_geometry())}

    # In each branch XOR the selected rows across one dirty row, then fold
    # horizontally. When necessary, swap the results to the borrower edges.
    columns = (*range(-8, 0), *range(1, 9))
    fold = [[("CX", site[x, near+2-i], site[x, near+1-i]) for x in columns]
            for i in (0, 1, 0, 1)]
    fold.extend([[("CX", site[s*x, near], site[s*(x-1), near]) for s in (-1, 1)]
                 for x in range(8, 1, -1)])
    if near:
        fold += _swap_gates([(site[s, 1], site[s, 0]) for s in (-1, 1)])
    receiver = _old_match(0, a0) + _old_match(1, a1) + fold

    memory = [[("CX", site[i-4, y], site[j-4, y]) for i, j in tick for y in range(-7, 0)]
              for tick in _HORIZONTAL]
    memory += [[("CX", site[0, i-7], site[0, j-7]) for i, j in tick] for tick in _VERTICAL]
    memory += _swap_gates([(site[0, -1], BORROWER)])
    pre = _parallel(receiver, memory)

    f, g = site[-1, 0], site[1, 0]
    phases = [("Z", w) for w in range(48, 64)] if k else []
    carry = [[("H", f)] + phases, [("CX", BORROWER, f)], [("H", f)]]
    write = [[("CX", f, BORROWER)], [("CX", g, BORROWER)]]
    undo = _parallel(fold[::-1], memory[::-1])
    return [pre[:3], pre[3:6], pre[6:], [_occupied(t, WIDTH) for t in carry],
            [_occupied(t, WIDTH) for t in write], undo]


def verify_fused_tape(constants, tape):
    """Check the receiver cuts, both transfer operators and the signed raw endpoint."""
    bits = _bits(constants)
    k = bits[2]
    geometry = fused_geometry()
    all_sites, receiving = range(WIDTH), range(FIRST_MEMORY)
    _physical_operations(tape, geometry, [all_sites]*3 + [receiving]*2 + [all_sites])
    f, g = (geometry.index((s, 0)) for s in (-1, 1))
    memory = ((1 << WIDTH)-1) ^ ((1 << FIRST_MEMORY)-1)
    gens = [[1 << i, 0, 0] for i in all_sites] + [[0, 1 << i, 0] for i in all_sites]
    after_load = None
    for cut, stage in enumerate(tape):
        _pass_stage(gens, stage)
        if any(x or sign for x, _, sign in gens[WIDTH:]):
            raise ValueError("vacuum or its phase pattern changed")
        perm = [_old_value(w, bits, min(cut+1, 2)) for w in range(RAILS)]
        selected = [((w >> 4) & 1) ^ k for w in perm]
        for i, (x, z, sign) in enumerate(gens[:WIDTH]):
            picked = i < RAILS and selected[i]
            phase_pick = bool(picked and perm[i] & 32)
            if cut < 2 and i < FIRST_MEMORY:
                if x != 1 << (perm[i] if i < RAILS else i):
                    raise ValueError("incorrect first or second carry")
            if cut == 2:
                if ((x >> BORROWER) & 1) != (i >= FIRST_MEMORY):
                    raise ValueError("receiver does not hold the named memory parity")
                if ((x >> f) & 1, (x >> g) & 1) != (phase_pick, bool(picked and not phase_pick)):
                    raise ValueError("wrong carried receiver branch")
            if cut in (3, 4) and x != after_load[i] ^ ((int(picked) << BORROWER) if cut == 4 else 0):
                raise ValueError("incorrect carry or write at the local cut")
            if cut == 5:
                want = (1 << (perm[i] if i < RAILS else i)) ^ (memory if picked else 0)
                if x != want:
                    raise ValueError("incorrect packed write or borrower restoration")
            want_sign = cut >= 3 and i < RAILS and k and perm[i] & 48 == 48
            if sign != bool(want_sign):
                raise ValueError("incorrect linear phase")
            for j in range(i+1, WIDTH):
                odd = (z & gens[j][0]).bit_count() % 2
                if odd != (cut >= 3 and phase_pick and j >= FIRST_MEMORY):
                    raise ValueError("incorrect quadratic phase")
        if cut == 2:
            after_load = [x for x, _, _ in gens[:WIDTH]]
            logical_x = 0
            for x in after_load[FIRST_MEMORY:]:
                logical_x ^= x
            if logical_x != 1 << BORROWER:
                raise ValueError("transfer does not transport the packed logical X")
    for d, b in product(range(2), repeat=2):
        if (((d ^ k)*b) ^ (d*k)) != (d+b+k)//2:
            raise ArithmeticError("Fourier phase disagrees with binary majority")
    return dict(cuts=6, raw_generators=WIDTH, quadratic_coefficients_per_cut=WIDTH*(WIDTH-1)//2,
                transferred_x_and_z=True, restored_borrower=True,
                ticks_by_stage=[len(stage) for stage in tape])


def fused_certificate():
    """Replay eight signed circuits, each through a single terminal recovery."""
    from ftqc_compose.__main__ import digest

    address = bch_address()
    support = address["support"]
    check_read_support(address["n"], address["radius"], 3, support)
    if len(support) != WIDTH - FIRST_MEMORY or support != address["x_support"]:
        raise ValueError("BCH address must expose the same X and Z on 63 sites")
    mask = sum(1 << j for j in support)
    _, zs = bch_basis()
    if any((mask & z).bit_count() % 2 != (i == 3) for i, z in enumerate(zs)):
        raise ValueError("write changes another BCH logical slot")
    levels = ["golay", "qr47"]
    idle_sites = address["n"]-len(support)
    p, target = Fraction(1, 10000), Fraction(1, 10**10)
    cases = []
    for bits in product(range(2), repeat=3):
        tape = fused_tape(bits)
        action = verify_fused_tape(bits, tape)
        masks = select_characters(tape, WIDTH)
        bound = character_bound(tape, WIDTH, p, masks)
        depth = bound["depth"]
        spectator = 2*idle_sites*character_upper(depth, p)
        upper = min(1, Fraction(bound["upper"]) + spectator)
        physical_qubits = (WIDTH + idle_sites)*bound["coordinates"]
        cases.append(dict(bits=list(bits), signed_action=action, tape_sha256=digest(tape),
                          workload_prefix_sha256=digest(verify_workload_prefix(512, bits)),
                          fault_evidence_sha256=digest(bound),
                          character_basis=[row["mask"] for row in bound["rows"]],
                          largest_character_cone=max(row["sources"] for row in bound["rows"]),
                          active_upper=bound["upper"], spectator_upper=str(spectator),
                          upper=str(upper), upper_sci=sci(upper, 6), depth=depth,
                          physical_qubits=physical_qubits, qubit_ticks=physical_qubits*depth,
                          physical_locations=bound["locations_per_coordinate"]*bound["coordinates"] +
                          idle_sites*bound["coordinates"]*depth))
    worst = max(Fraction(row["upper"]) for row in cases)
    return dict(scope="packed x3 fetch, first three forward carries and immediate x3 sum update",
                width=512, scratch=510, packed_workload_slots=1015, packed_slot=3,
                address_basis_sha256=address["basis_sha256"], idle_sites=idle_sites,
                geometry=fused_geometry(), levels=levels, boundary="ideal input and terminal decoder",
                internal_recovery=False, full_adder_certified=False, p=str(p), target=str(target),
                target_achieved=worst < target, worst_upper=str(worst), upper_sci=sci(worst, 6), cases=cases)


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, metavar="RECEIPT")
    args = parser.parse_args()
    encoded = json.dumps(fused_certificate(), sort_keys=True, indent=2)
    if args.verify:
        if json.loads(args.verify.read_text()) != json.loads(encoded):
            raise SystemExit("fused certificate differs from receipt")
        print("Verified fused BCH fetch, carry and writeback")
    else:
        print(encoded)
