"""Physical fourth-carry construction and an explicit malignant location.

The serial square-grid circuit has no workspace outside the packed-fetch input.
Its intentionally exposed physical target makes it a diagnostic, not an FT gadget.
"""
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from itertools import product

from ftqc_codes.bch_address import bch_address, bch_basis
from ftqc_experimental.uncompute.carry_workload import constant_adder
from .bch_fetch_tape import fetch_geometry
from .carry_tape import carry_schedule, verify_schedule


COPIES = 23**3
PITCH = 16


def memory_layout():
    """Complete the registered tile to a 16 by 132 rectangle in each copy."""
    first = fetch_geometry()
    used = set(first)
    points = first + [(x,y) for y in range(-128,4) for x in range(16) if (x,y) not in used]
    old = bch_address()['support']
    other = sorted(set(range(2047))-set(old))
    return points, dict(zip(old+other, points[65:]))


def fourth_slot(width=512):
    if not 6 <= width <= 512:
        raise ValueError('the fourth forward carry requires at least six data bits')
    external = {0, 1, 2, 4, width, width+1, width+2}
    packed = [wire for wire in range(2*width-2) if wire not in external and wire != 3]
    slots = [slot for slot in range(1365) if slot != 3]
    return slots[packed.index(width+3)]


def address_stars(xs, zs):
    """Logical CXs on raw BCH sites isolating a named anticommuting pair."""
    common = set(xs) & set(zs)
    if len(common)%2 != 1:
        raise ValueError('the packed X and Z do not anticommute')
    pivot = min(common)
    gather = [('CX',q,pivot) for q in zs if q != pivot]
    fanout = [('CX',pivot,q) for q in xs if q != pivot]
    return pivot, gather + fanout


def inner_step(right):
    """Concentrate XXX and ZZZ on the leftmost of three consecutive tiles."""
    left, middle = right-2, right-1
    return [(middle,right), (left,middle), (right,left)]


def distance(a,b):
    return abs(a[0]-b[0])+abs(a[1]-b[1])


def routed_length(length):
    if length < 1:
        raise ValueError('remote CX requires distinct sites')
    return 1 if length == 1 else 4*length-4


def local_route(a,b):
    """One remote CX expanded in time order on a horizontal-then-vertical path."""
    x,y = a
    path = [a]
    while x != b[0]:
        x += 1 if x < b[0] else -1
        path.append((x,y))
    while y != b[1]:
        y += 1 if y < b[1] else -1
        path.append((x,y))
    length = len(path)-1
    routed_length(length)
    sweeps = [range(length)] if length == 1 else [
        range(length), range(length-2,-1,-1), range(1,length), range(length-2,0,-1)]
    for sweep in sweeps:
        for j in sweep:
            yield ('CX',path[j],path[j+1])


def fourth_core(bit):
    """Gate macros on the 64 isolated rail bits, borrower 64 and BCH target 65."""
    if type(bit) is not int or bit not in (0,1):
        raise ValueError('expected one public bit')
    h,t = 64,65
    yield ('H',t)
    if bit:
        yield ('CZ',h,t)
        yield ('X',h)
    for low in range(32):
        high = low+32
        dirty = (low+1)%32
        yield ('CX',high,low)
        # With low holding low XOR high, add t*h*low into high.
        for _ in range(2):
            yield ('CCX',t,h,dirty)
            yield ('CCX',dirty,low,high)
        yield ('CX',high,low)
    if bit:
        yield ('X',h)
    yield ('H',t)


@lru_cache(maxsize=1)
def ccx_leaf():
    schedule = carry_schedule(0,0,'clifford_t')
    verify_schedule(schedule,0,0,'clifford_t')
    return [op for tick in schedule[0] for op in tick if op[0] != 'I']


def primitive_core(bit):
    for name,*q in fourth_core(bit):
        if name == 'CCX':
            for op,*indices in ccx_leaf():
                yield (op, *(q[i] for i in indices))
        elif name == 'CZ':
            yield ('H',q[1])
            yield ('CX',*q)
            yield ('H',q[1])
        else:
            yield (name,*q)


def verify_core(bit, macros):
    """Verify each two-branch signed rail column at fixed target X eigenvalue."""
    expected_h = ('H',65)
    if macros[0] != expected_h or macros[-1] != expected_h:
        raise ValueError('packed target Fourier transform missing')
    for old,c,h,u in product(range(32),range(2),range(2),range(2)):
        signed = {}
        for v in range(2):
            word = (1 << (old+32*v)) | (h<<64) | (u<<65)
            phase = v*c
            for name,*w in macros[1:-1]:
                if name == 'CZ':
                    phase ^= ((word>>w[0]) & (word>>w[1]) & 1)
                elif name in ('CCX','CX','X'):
                    if all((word>>j)&1 for j in w[:-1]):
                        word ^= 1<<w[-1]
                else:
                    raise ValueError('unexpected core primitive')
            signed[word] = (-1)**phase
        carry = (c+h+bit)//2
        want = {((1 << (old+32*v)) | (h<<64) | (u<<65)): (-1)**(v*c+u*carry)
                for v in range(2)}
        if signed != want:
            raise ValueError(f'fourth signed carry differs on {(old,c,h,u)}')
    return 256


def witness(bits, width=512):
    """Bind a clean input with only x3 and x4 in |+> to the exact compiler prefix."""
    if len(bits) != 4 or any(type(k) is not int or k not in (0,1) for k in bits):
        raise ValueError('expected four public bits')
    d = 1-bits[2]
    addend = 1 + sum(bit << (j+1) for j,bit in enumerate(bits))
    ops = constant_adder(width,addend).ops[:sum(1+5*k for k in bits)]
    for x,h in product(range(2),repeat=2):
        input_word = 7*d | x<<3 | h<<4
        word = input_word
        for op in ops:
            if all((word>>q)&1 for q in op.qubits[:-1]):
                word ^= 1<<op.qubits[-1]
        want = (input_word | ((3*d)<<width) | (x<<(width+2))
                | (((x+h+bits[3])//2)<<(width+3)))
        if word != want:
            raise ValueError('clean-scratch compiler witness failed')
    return 4


@lru_cache(maxsize=2)
def _routes(bit):
    points,memory = memory_layout()
    address = bch_address(slot=fourth_slot())
    pivot,stars = address_stars(address['x_support'],address['support'])
    pivots = tuple(points[:65]+[memory[pivot]])

    def segments(seq):
        ends, depth = [],0
        for name,*q in seq:
            depth += routed_length(distance(*q)) if name == 'CX' else 1
            ends.append(depth)
        return tuple(ends),tuple(seq)

    outer = segments([('CX',memory[i],memory[j]) for _,i,j in stars])
    core = segments([(name,*(pivots[i] for i in q)) for name,*q in primitive_core(bit)])
    return pivots,outer,core


def _routed_tick(segments, index):
    ends,ops = segments
    pos = bisect_right(ends,index)
    name,*q = ops[pos]
    if name != 'CX':
        return ops[pos]
    tick = index - (ends[pos-1] if pos else 0)
    return list(local_route(*q))[tick]


def physical_tick(bit,index):
    """Return a compressed elementary tick for the 25,696,704-site rectangle.

    (gate, copies) means repeat this one gate with x translated by 16*i,
    0 <= i < copies. Every remaining occupied site takes one noisy idle.
    """
    if type(bit) is not int or bit not in (0,1) or type(index) is not int:
        raise ValueError('expected a public bit and an integral tick index')
    pivots,outer,core = _routes(bit)
    outer_depth,core_depth = outer[0][-1],core[0][-1]
    sizes = [routed_length(PITCH*abs(i-j)) for i,j in inner_step(2)]
    block_depth = ((COPIES-1)//2)*sum(sizes)
    inner_depth = len(pivots)*block_depth
    start = outer_depth+inner_depth
    total = 2*start+core_depth
    if not 0 <= index < total:
        raise ValueError('physical tick outside fourth-carry schedule')
    if start <= index < start+core_depth:
        return _routed_tick(core,index-start),1
    if index >= start+core_depth:
        index = total-1-index
    if index < outer_depth:
        return _routed_tick(outer,index),COPIES

    port,remaining = divmod(index-outer_depth,block_depth)
    level,pulse = divmod(remaining,sum(sizes))
    x,y = pivots[port]
    for (i,j),size in zip(inner_step(COPIES-1-2*level),sizes):
        if pulse < size:
            return list(local_route((x+PITCH*i,y),(x+PITCH*j,y)))[pulse],1
        pulse -= size
    raise ArithmeticError('inner extractor pulse missing')


def diagnostic():
    points,memory = memory_layout()
    slot = fourth_slot()
    address = bch_address(slot=slot)
    xs,zs = address['x_support'],address['support']
    pivot,stars = address_stars(xs,zs)
    xmask = sum(1<<j for j in xs)
    zmask = sum(1<<j for j in zs)
    for _,i,j in stars:
        xmask ^= ((xmask>>i)&1)<<j
        zmask ^= ((zmask>>j)&1)<<i
    if xmask != 1<<pivot or zmask != 1<<pivot:
        raise ValueError('BCH pair was not concentrated onto the indicated site')
    _,all_z = bch_basis()
    bad_x = sum(1<<j for j in xs)
    if any((bad_x&z).bit_count()%2 != (k == slot) for k,z in enumerate(all_z)):
        raise ValueError('terminal fault is not a single named logical X')
    outer_ticks = sum(routed_length(distance(memory[i],memory[j])) for _,i,j in stars)
    inner_ticks = 66*((COPIES-1)//2)*sum(routed_length(PITCH*abs(i-j)) for i,j in inner_step(2))
    qubits = len(points)*COPIES
    pivots = points[:65]+[memory[pivot]]
    cases = []
    for k in range(2):
        cols = verify_core(k,list(fourth_core(k)))
        counts = Counter()
        for name,*q in primitive_core(k):
            counts[name] += routed_length(distance(*(pivots[i] for i in q))) if name == 'CX' else 1
        depth = 2*(outer_ticks+inner_ticks)+sum(counts.values())
        # Outer BCH stars execute a local CX concurrently in every replicated tile.
        total_cx = counts['CX'] + 2*inner_ticks + 2*outer_ticks*COPIES
        cases.append(dict(public_bit=k,signed_core_columns=cols,core_gates=dict(counts),depth=depth,
                          qubit_ticks=depth*qubits,physical_locations=depth*qubits-total_cx))
    return dict(scope='fourth forward carry on the restored 512-bit packed-fetch interface',
                packed_target_wire=515, packed_target_slot=slot, raw_target_pivot=pivot,
                x_weight=len(xs),z_weight=len(zs), packed_basis_sha256=address['basis_sha256'],
                physical_qubits=qubits, outer_ticks_one_direction=outer_ticks,
                inner_ticks_one_direction=inner_ticks, previously_certified_ticks_included=False,
                width=512,public_witness_columns=sum(witness(bits) for bits in product(range(2),repeat=4)),
                cases=cases,noise_model_worst_case_lower='1/10000',fault='X after final target H',
                output='restored registered encoding, ordinary noiseless terminal syndrome decoding',
                target_achieved=False,full_adder_certified=False)


if __name__ == '__main__':
    import json
    print(json.dumps(diagnostic(),indent=2,sort_keys=True))
