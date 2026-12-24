"""Carry transfer by exchanging a folded rail parity with an arbitrary binary port."""

from ftqc_gadgets.carry_rails import _stage_route
from .rail_shift_tape import OLD, _apply, _bits, _occupied, _physical_operations, _swaps, geometry

BINARY = 32
FIRST_LABEL = 33
WIDTH = 37


def folded_geometry():
    """Old reflected plaquettes, one independent binary site, and four receiving rails."""
    return geometry()[:OLD] + [(8,1), (8,2), (9,2), (8,0), (9,1)]


def folded_shift_tape(constants):
    """Two old carries, physical exchange, receiving carry and inverse exchange."""
    a0, a1, k = _bits(constants)
    stages = [_swaps(_stage_route(i, bit, "plaquettes")[0], width=WIDTH)
              for i, bit in enumerate((a0, a1))]
    site = {point: i for i, point in enumerate(folded_geometry())}
    fold = [[("CX",site[x,2],site[x,1]) for x in range(8)]]
    fold += [[("CX",site[x,1],site[x+1,1])] for x in range(7)]
    fold = [_occupied(row, WIDTH) for row in fold]
    swap = _swaps([(site[7,1], BINARY)], width=WIDTH)
    stages.append(fold + swap)
    # v=1 at labels 2,3. The CZ term is D * v * (b XOR k).
    phase_site = FIRST_LABEL + 2 + (1-k)
    first = [("H", phase_site)]
    if k:
        first.append(("Z", FIRST_LABEL+3))
    stages.append([_occupied(row, WIDTH) for row in
                   (first, [("CX", BINARY, phase_site)], [("H", phase_site)])])
    # Build separate output lists so editing the returned cut cannot silently
    # edit its matching inverse in the caller's verification controls.
    stages.append([list(row) for row in reversed(stages[2])])
    return stages


def _working_mask(old, h, label, positions, site):
    """Literal output bits for a folded one-excitation label and the exchanged borrower."""
    x, y = positions[old]
    if y in (1,2):
        mask = sum(1 << site[j,1] for j in range(x,8))
        if y == 2:
            mask |= 1 << old
    else:
        mask = 1 << old
    root = 1 << site[7,1]
    d = (old >> 4) & 1
    return (mask & ~root) | (h * root) | (d << BINARY) | (1 << (FIRST_LABEL+label))


def verify_folded_shift_tape(constants, tape):
    """Check signed physical occupation columns for all five cuts, including the fold."""
    bits = _bits(constants)
    positions = folded_geometry()
    site = {point: i for i, point in enumerate(positions)}
    old_sites, new_sites, all_sites = range(OLD), range(OLD,WIDTH), range(WIDTH)
    operations = _physical_operations(tape, positions, [old_sites,old_sites,all_sites,new_sites,all_sites])
    for start in range(OLD):
        for h in range(2):
            for label in range(4):
                old, sign, hadamards = start, 1, 0
                port = (h << BINARY) | (1 << (FIRST_LABEL+label))
                state = {(1 << start) | port: 1}
                for s, stage in enumerate(operations):
                    for op in stage:
                        state = _apply(state, op)
                        hadamards += op[0] == "H"
                    if s < 2:
                        j = 2*s
                        maj = (((old >> j) & 1) + ((old >> (j+1)) & 1) + bits[s])//2
                        old ^= maj << (j+2)
                    if s == 3:
                        majority = ((old >> 4) + (label & 1) + bits[2])//2
                        sign = (-1)**((label >> 1)*majority)
                    if s in (2,3):
                        key = _working_mask(old,h,label,positions,site)
                    else:
                        key = (1 << old) | port
                    if hadamards % 2 or state != {key: sign * (1 << (hadamards//2))}:
                        raise ValueError(f"signed folded action mismatch at cut {s+1} input {(start,h,label)}")
    return dict(verified_columns=256, verified_cuts=5,
                ticks_by_stage=[len(stage) for stage in tape],
                locations_by_stage=[sum(len(tick) for tick in stage) for stage in tape])
