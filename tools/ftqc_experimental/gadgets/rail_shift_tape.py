"""Physically load an independent receiving rail window, then perform its carry."""

from ftqc_gadgets.carry_rails import _stage_route

OLD = 32
WIDTH = 40


def _bits(constants):
    if (not isinstance(constants, (list, tuple)) or len(constants) != 3 or
            any(type(bit) is not int or bit not in (0, 1) for bit in constants)):
        raise ValueError("expected three public integer bits")
    return tuple(constants)


def geometry():
    """Site index to square-grid position for one disjoint coordinate tile."""
    points = []
    for w in range(OLD):
        c, z, d = (w >> 2) & 1, (w >> 3) & 1, (w >> 4) & 1
        points.append((2*(w & 3) + c, 3-d if z else d))
    for r in range(8):
        points.append((8 + (r >> 1), r & 1))
    return points


def _occupied(operations, width=WIDTH):
    used = {q for _, *sites in operations for q in sites}
    return operations + [("I", q) for q in range(width) if q not in used]


def _swaps(edges, signs=(), width=WIDTH):
    forward = [("CX", i, j) for i, j in edges]
    reverse = [("CX", j, i) for i, j in edges]
    # The sign sites are disjoint from every swapped pair.
    return [_occupied(forward + [("Z", q) for q in signs], width),
            _occupied(reverse, width), _occupied(forward, width)]


def shift_tape(constants):
    """Dense ticks for the old carries and a shift through a restored borrowed port."""
    a0, a1, a2 = _bits(constants)
    stages = [_swaps(_stage_route(i, bit, "plaquettes")[0])
              for i, bit in enumerate((a0, a1))]
    site = {point: i for i, point in enumerate(geometry())}
    # Bit d equals one at every old site in rows 1 and 2. Fold perpendicular
    # pairs and accumulate the parity along row 1 toward the common boundary.
    reduce = [[("CX", site[x, 2], site[x, 1]) for x in range(8)]]
    for x in range(7):
        reduce.append([("CX", site[x, 1], site[x+1, 1])])
    # Accumulate the parity of all four u=1 rails toward the same boundary.
    for i, x in enumerate((11, 10, 9), start=5):
        reduce[i].append(("CX", site[x, 1], site[x-1, 1]))
    left, right = site[7, 1], site[8, 1]
    cz = [[("H", right)], [("CX", left, right)], [("H", right)]]
    bridge = [*reduce, *cz, *reversed(reduce)]
    edges, signs = [], []
    for b in (0, 1):
        # Only the v=1 rails participate. On that pair u is the low label bit.
        q = OLD + 4 + 2*b
        if b != a2:
            edges.append((q, q+1))
        elif a2:
            signs.extend((q, q+1))
    stages.append(_swaps(edges))  # cancel the original borrowed-bit contribution
    stages.append([_occupied(tick) for tick in bridge])
    stages.append(_swaps(edges, signs))
    stages.append([_occupied(tick) for tick in bridge])
    return stages


def _physical_operations(tape, points, active_sites):
    """Strip idles after verifying a complete local schedule and its section domains."""
    if not isinstance(tape, (list, tuple)) or len(tape) != len(active_sites) or not all(tape):
        raise ValueError("expected a nonempty physical stage at every cut")
    width = len(points)
    stages = []
    for stage, ticks in enumerate(tape):
        operations = []
        for tick in ticks:
            used = set()
            for op in tick:
                if not isinstance(op, (tuple, list)) or not op:
                    raise ValueError("malformed physical operation")
                name, *sites = op
                if name not in ("CX", "I", "H", "Z") or len(sites) != (2 if name == "CX" else 1):
                    raise ValueError("unsupported physical gate or arity")
                if (any(type(q) is not int or not 0 <= q < width for q in sites)
                        or len(set(sites)) != len(sites) or used.intersection(sites)):
                    raise ValueError("invalid or overlapping physical site")
                used.update(sites)
                if name == "I":
                    continue
                if any(q not in active_sites[stage] for q in sites):
                    raise ValueError("operation bypasses the window boundary")
                if name == "CX":
                    a, b = (points[q] for q in sites)
                    if sum(abs(x-y) for x,y in zip(a,b)) != 1:
                        raise ValueError("nonlocal physical gate")
                operations.append(tuple(op))
            if len(used) != width:
                raise ValueError("missing occupied site or idle")
        stages.append(operations)
    return stages


def _apply(state, op):
    name, q, *right = op
    mask = 1 << q
    if name == "CX":
        target = 1 << right[0]
        return {(word ^ target if word & mask else word): amp for word, amp in state.items()}
    if name == "Z":
        return {word: -amp if word & mask else amp for word, amp in state.items()}
    # Keep integer path amplitudes. Each H contributes a common sqrt(2)
    # denominator. Destructive interference cancels unequal output paths.
    out = {}
    for word, amp in state.items():
        lo = word & ~mask
        hi = lo | mask
        out[lo] = out.get(lo, 0) + amp
        out[hi] = out.get(hi, 0) + (-amp if word & mask else amp)
    return {word: amp for word, amp in out.items() if amp}


def verify_shift_tape(constants, tape):
    """Verify the physical map and relative signs at all six committed cuts."""
    bits = _bits(constants)
    old_sites, new_sites, all_sites = range(OLD), range(OLD, WIDTH), range(WIDTH)
    operations = _physical_operations(tape, geometry(),
                                      [old_sites,old_sites,new_sites,all_sites,new_sites,all_sites])
    for start in range(OLD):
        for incoming in range(8):
            old, new = start, incoming
            state = {(1 << old) | (1 << (OLD+new)): 1}
            negative = False
            hadamards = 0
            for s, stage in enumerate(operations):
                for op in stage:
                    state = _apply(state, op)
                    hadamards += op[0] == "H"
                if s < 2:
                    i = 2*s
                    majority = (bits[s] + ((old >> i) & 1) + ((old >> (i+1)) & 1)) // 2
                    old ^= majority << (i+2)
                elif s in (3, 5):
                    negative ^= bool((old >> 4) & (new & 1))
                else:
                    b, v = (new >> 1) & 1, new >> 2
                    # A Boolean function of h has two values. Its Fourier
                    # character in h shifts u by their XOR and signs the
                    # amplitude by the value at h=0 when v=1.
                    f0 = (b + bits[2]) // 2
                    f1 = (1 + b + bits[2]) // 2
                    if s == 4:
                        negative ^= bool(v * f0)
                    new ^= v * (f0 ^ f1)
                key = (1 << old) | (1 << (OLD+new))
                sign = -1 if negative else 1
                if hadamards % 2 or state != {key: sign * (1 << (hadamards//2))}:
                    raise ValueError(f"signed rail action mismatch at cut {s+1} input {(start,incoming)}")
    return dict(verified_columns=OLD*8, verified_cuts=6,
                ticks_by_stage=[len(stage) for stage in tape],
                locations_by_stage=[sum(len(tick) for tick in stage) for stage in tape])
