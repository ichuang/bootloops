"""Physical fetch from 63 BCH coordinates into a bank that contains no input x3."""

from .rail_shift_tape import _bits, _occupied, _physical_operations, _swaps
from ftqc_experimental.uncompute.rail_shift import _pass_stage

RAILS = 64
BORROWER = 64
FIRST_MEMORY = 65
WIDTH = 128


def fetch_geometry():
    points = []
    for w in range(RAILS):
        c, z, d, v = ((w >> q) & 1 for q in (2,3,4,5))
        points.append((2*((w & 3) + 4*z) + c, 2*(1-v) + d))
    points.append((7,-1))
    points.extend((x,y) for y in range(-8,-1) for x in range(3,12))
    return points


def _toward_middle(site, xs, ys, center):
    """XOR each horizontal row to its central site, with disjoint CXs per tick."""
    xs, ys = list(xs), list(ys)
    left, right = xs[0], xs[-1]
    layers = []
    while left < center or right > center:
        tick = []
        left_target = None
        if left < center:
            left_target = left+1
            tick.extend(("CX",site[left,y],site[left_target,y]) for y in ys)
            left += 1
        if right > center and right-1 != left_target:
            tick.extend(("CX",site[right,y],site[right-1,y]) for y in ys)
            right -= 1
        layers.append(tick)
    return layers


def _old_match(stage, bit):
    target = 2 + 2*stage
    edges = []
    for w in range(RAILS):
        if not (w >> target) & 1:
            x, y = ((w >> j) & 1 for j in (target-2,target-1))
            if x+y+bit >= 2:
                edges.append((w,w^(1<<target)))
    return [[op for op in tick if op[0] != "I"] for tick in _swaps(edges,width=WIDTH)]


def _parallel(left,right):
    return [_occupied((left[t] if t < len(left) else []) +
                      (right[t] if t < len(right) else []),WIDTH)
            for t in range(max(len(left),len(right)))]


def fetch_tape(constants):
    """Return five sections of fully occupied elementary grid ticks per inner coordinate."""
    a0,a1,k = _bits(constants)
    site = {xy:i for i,xy in enumerate(fetch_geometry())}
    # Fold from the far side of the packed support toward the receiver first.
    memory = [[("CX",site[x,y],site[x,y+1]) for x in range(3,12)]
              for y in range(-8,-2)]
    memory += _toward_middle(site,range(3,12),[-2],7)
    root = site[7,-2]
    swap = [[op for op in t if op[0] != "I"]
            for t in _swaps([(root,BORROWER)],width=WIDTH)]
    load = memory + swap
    selected_y = 1-k
    fold = _toward_middle(site,range(16),[selected_y],7)
    receives = _old_match(0,a0) + _old_match(1,a1) + fold
    pre = _parallel(receives,load)
    phase_site = site[7,selected_y]
    phase = [[("H",phase_site)]]
    if k:
        phase[0].extend(("Z",w) for w in range(48,64))
    if selected_y == 0:
        phase.append([("CX",BORROWER,phase_site)])
    else:
        # Remote CX across one dirty intermediary. The four CXs restore it.
        middle = site[7,0]
        phase += [[("CX",BORROWER,middle)],[("CX",middle,phase_site)]] * 2
    phase.append([("H",phase_site)])
    local = [_occupied(tick,WIDTH) for tick in phase]
    undo = _parallel(list(reversed(fold)), list(reversed(load)))
    return [pre[:3],pre[3:6],pre[6:],local,undo]


def _old_value(w, bits, count):
    for s in range(count):
        j = 2*s
        maj = (bits[s] + ((w>>j)&1) + ((w>>(j+1))&1))//2
        w ^= maj << (j+2)
    return w


def verify_fetch_tape(constants,tape):
    """Match the complete linear basis action and every signed quadratic coefficient."""
    bits = _bits(constants)
    geo = fetch_geometry()
    all_sites = range(WIDTH)
    _physical_operations(tape,geo,[all_sites,all_sites,all_sites,range(FIRST_MEMORY),all_sites])
    mem = ((1<<WIDTH)-1) ^ ((1<<FIRST_MEMORY)-1)
    root = geo.index((7,-2))
    phase_site = geo.index((7,1-bits[2]))
    gen = [[1<<i,0,0] for i in all_sites] + [[0,1<<i,0] for i in all_sites]
    load_images = None
    for cut, ticks in enumerate(tape):
        _pass_stage(gen,ticks)
        if any(x or sign for x,_,sign in gen[WIDTH:]):
            raise ValueError(f"fetch does not preserve vacuum at cut {cut+1}")
        perm = [_old_value(i,bits,min(2,cut+1)) for i in range(RAILS)]
        selected = {i for i,w in enumerate(perm) if w&32 and ((w>>4)&1) != bits[2]}
        for i,(x,z,sign) in enumerate(gen[:WIDTH]):
            if cut in (0,1,4):
                if i < RAILS:
                    good = x == 1<<perm[i]
                elif cut == 4 or i == BORROWER:
                    good = x == 1<<i
                else:
                    good = not x & ~mem
            else:
                if i < RAILS:
                    good = (not x & (mem | (1<<BORROWER))
                            and ((x>>phase_site)&1) == (i in selected))
                elif i == BORROWER:
                    good = x == 1<<root
                else:
                    good = (bool(x & (1<<BORROWER)) and not x & ((1<<RAILS)-1)
                            and not x & (1<<root))
            if not good:
                raise ValueError(f"incorrect linear fetch at cut {cut+1}, input generator {i}")
            expected_sign = cut >= 3 and i < RAILS and bits[2] and (perm[i]&48)==48
            if sign != bool(expected_sign):
                raise ValueError(f"incorrect linear phase at cut {cut+1}, generator {i}")
            for j in range(i+1, WIDTH):
                # Order X_i before X_j when applying their product to vacuum.
                cross = (z & gen[j][0]).bit_count() % 2
                if cross != (cut >= 3 and i in selected and j >= FIRST_MEMORY):
                    raise ValueError(f"incorrect quadratic phase at cut {cut+1}, pair {(i,j)}")
        if cut == 2:
            load_images = [r[0] for r in gen[:WIDTH]]
        if cut == 3 and load_images != [r[0] for r in gen[:WIDTH]]:
            raise ValueError("local carry changed the stored raw data")
    # Reconcile the proven physical phase with integer majority for both
    # Fourier branches and both possible address eigenvalues.
    for start in range(32):
        d = _old_value(start,bits,2) >> 4
        for b in range(2):
            want = (d+b+bits[2])//2
            if ((b*(d^bits[2])) ^ (bits[2]*d)) != want:
                raise ValueError("phase does not translate target by the third carry")
    return dict(verified_cuts=5, raw_input_bits=WIDTH, verified_linear_generators=WIDTH,
                quadratic_coefficients_per_cut=WIDTH*(WIDTH-1)//2,
                selected_source_ports=list(range(FIRST_MEMORY,WIDTH)), fetched_receiver_port=BORROWER,
                borrowed_port_restored=True, all_raw_memory_ports_restored=True,
                ticks_by_stage=[len(s) for s in tape],
                locations_by_stage=[sum(map(len,s)) for s in tape])
