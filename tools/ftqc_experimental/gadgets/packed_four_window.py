"""Four arithmetic carries and a BCH sum in a changed, eight-bit receiving bank."""
from itertools import product

from .bch_fused import _HORIZONTAL, _VERTICAL
from .rail_shift_tape import _occupied, _physical_operations
from ftqc_experimental.uncompute.rail_shift import _pass_stage

RAILS = 256
LEFT, RIGHT = 256,272
BRIDGES = (288,289,290,291)
BORROWER = 292
FIRST_MEMORY = 293
WIDTH = 356


def _row(bank,local,compact):
    slot=(bank+2)%4 if compact else bank
    return 4*slot+(3-local if compact and slot==0 else local)


def geometry(compact=False):
    points = []
    # Bank bits from low to high are x0,x1,c1,x2,c2,v3,x4,v4.
    for w in range(RAILS):
        c,z,d,v = [(w>>i)&1 for i in (2,3,4,5)]
        points.append(((1-2*v)*(2+2*(w&3)+c),_row(w//64,2*z+d,compact)))
    points += [(-1,y) for y in range(16)] + [(1,y) for y in range(16)]
    points += [(0,y) for y in ((2,3,4,5) if compact else (8,9,12,13))]
    points.append((0,0))
    return points+[(x,y) for y in range(-7,0) for x in range(-4,5)]


def _swaps(edges):
    forward = [('CX',a,b) for a,b in edges]
    return [forward,[('CX',b,a) for a,b in edges],forward]


def _majority(w, stage, public):
    i = 2*stage
    return (((w>>i)&1)+((w>>(i+1))&1)+public)//2


def _old(w,bits):
    for stage in (0,1):
        w ^= _majority(w,stage,bits[stage])<<(2*stage+2)
    return w


def _phases(w,k,l):
    d,v,h,u=[(w>>i)&1 for i in (4,5,6,7)]
    # The coefficient of packed x3 and the independent phase at x3=0.
    chosen = (v ^ (u*(h^l)))
    return (d^k)*chosen, (k*d*chosen)^(u*l*h)


def _parallel(a,b):
    return [(a[i] if i<len(a) else [])+(b[i] if i<len(b) else [])
            for i in range(max(len(a),len(b)))]


def _asap(tape):
    """Move each gate to the first tick permitted by the preceding gate on each operand."""
    free=[0]*WIDTH
    timeline=[]
    for tick in tape:
        for op in tick:
            sites=op[1:]
            t=max(free[q] for q in sites)
            if t==len(timeline):
                timeline.append([])
            timeline[t].append(op)
            for q in sites:
                free[q]=t+1
    return timeline


def window_tape(bits,compact=False,prepared=False):
    if len(bits)!=4 or any(type(k) is not int or k not in (0,1) for k in bits):
        raise ValueError('expected four public bits')
    a,b,k,l=bits
    near=1-k
    site={p:i for i,p in enumerate(geometry(compact))}
    old=[]
    for stage,public in enumerate((a,b)):
        mask=1<<(2*stage+2)
        edges=[(w,w^mask) for w in range(RAILS) if not w&mask and _majority(w,stage,public)]
        old += _swaps(edges)
    signs=[[('Z',w) for w in range(RAILS) if _phases(w,k,l)[1]]]
    # Each half-bank collects the row-pair d != k to its near vertical edge.
    columns = [*range(-9,-1),*range(2,10)]
    fold=[[('CX',site[x,_row(bank,near+2-i,compact)],site[x,_row(bank,near+1-i,compact)])
           for x in columns for bank in range(4)]
          for i in (0,1,0,1)]
    roots=[_row(bank,near,compact) for bank in range(4)]
    fold += [[('CX',site[s*x,y],site[s*(x-1),y]) for y in roots for s in (-1,1)]
             for x in range(9,2,-1)]
    fold.append([('CX',site[2*s,y],site[s,y]) for y in roots for s in (-1,1)])
    # Exactly one bank has v4*(x4 XOR l)=1. Exchange its two clean-lane
    # copies; all four bridge qubits may have arbitrary incoming states.
    sy=_row(2+(1-l),near,compact)
    if prepared:
        # The middle starts zero; retaining L XOR R there lets the two
        # outer sites exchange in four local pulses. It is uncomputed later.
        fold += [[('CX',site[i,sy],site[j,sy])] for i,j in [(-1,0),(1,0),(0,-1),(0,1)]]
    else:
        for x0,x1 in [(-1,0),(0,1),(-1,0)]:
            fold.extend(_swaps([(site[x0,sy],site[x1,sy])]))
    fold += [[('CX',site[s,y],site[s,y-1]) for s in (-1,1)]
             for y in range(12+near,0,-1)]

    memory=[[('CX',site[i-4,y],site[j-4,y]) for i,j in layer for y in range(-7,0)]
            for layer in _HORIZONTAL]
    memory += [[('CX',site[0,i-7],site[0,j-7]) for i,j in layer] for layer in _VERTICAL]
    memory += _swaps([(site[0,-1],BORROWER)])
    if compact:
        # Memory and receiver are disjoint until the local carry. Fold late
        # to avoid holding the transferred pair while the four banks work.
        fold = _asap(fold)
        receiver = old+signs+fold
        memory_pre = [[] for _ in range(max(0,len(receiver)-len(memory)))] + memory
        pre = _parallel(receiver,memory if prepared else memory_pre)
    else:
        pre = _parallel(old+signs+fold,memory)
    carry = [[('H',LEFT)],[('CX',BORROWER,LEFT)],[('H',LEFT)]]
    write = [[('CX',LEFT,BORROWER)],[('CX',RIGHT,BORROWER)]]
    memory_undo=memory[::-1]
    if prepared:
        memory_undo=[[] for _ in range(max(0,len(fold)-len(memory)))]+memory_undo
    undo = _parallel(fold[::-1],memory_undo)
    return [[_occupied(t,WIDTH) for t in stage] for stage in [pre[:3],pre[3:6],pre[6:],carry,write,undo]]


def verify_window(bits,tape,compact=False,prepared=False):
    site_list=range(WIDTH)
    _physical_operations(tape,geometry(compact),[site_list]*6)
    a,b,k,l=bits
    gens = [[1<<i,0,0] for i in site_list]+[[0,1<<i,0] for i in site_list]
    raw=[*range(RAILS),*range(BORROWER if prepared else BRIDGES[0],WIDTH)]
    mem_mask=sum(1<<i for i in range(FIRST_MEMORY,WIDTH))
    mapped=[_old(i,bits) if i<RAILS else i for i in site_list]
    for cut,stage in enumerate(tape):
        _pass_stage(gens,stage)
        if any(x or s for x,_,s in gens[WIDTH:]):
            raise ValueError('physical vacuum mismatch')
        if cut in (0,1):
            for w in range(RAILS):
                want=w ^ (_majority(w,0,a)<<2) if cut==0 else mapped[w]
                if gens[w][0] != 1<<want:
                    raise ValueError('wrong raw first/second carry label')
        if cut==2:
            logical_x=0
            for i in raw:
                x=gens[i][0]
                picked = int(i<RAILS and ((mapped[i]>>4)&1)!=k)
                phase = _phases(mapped[i],k,l)[0] if i<RAILS else 0
                if ((x>>LEFT)&1,(x>>RIGHT)&1,(x>>BORROWER)&1)!=(phase,picked^phase,int(i>=FIRST_MEMORY)):
                    raise ValueError('missing raw memory or wrong receiver parity')
                if i>=FIRST_MEMORY:
                    logical_x^=x
            if logical_x != 1<<BORROWER:
                raise ValueError('logical X of memory failed to reach receiver')
    for j,i in enumerate(raw):
        x,z,s=gens[i]
        picked = int(i<RAILS and ((mapped[i]>>4)&1)!=k)
        phase,linear=_phases(mapped[i],k,l) if i<RAILS else (0,0)
        if x != ((1<<mapped[i]) ^ (mem_mask if picked else 0)) or s!=linear:
            raise ValueError('unrestored raw site or wrong sign or sum')
        for m in raw[j+1:]:
            if (z&gens[m][0]).bit_count()%2 != int(phase and m>=FIRST_MEMORY):
                raise ValueError('incorrect receiver-memory phase')
    for w in range(RAILS):
        u=_old(w,bits)
        d,v,h,t=[(u>>i)&1 for i in (4,5,6,7)]
        for x in range(2):
            third=(d+x+k)//2
            fourth=(third+h+l)//2
            f,g=_phases(u,k,l)
            if ((f*x)^g)!=((v*third)^(t*fourth)):
                raise ValueError('signed output does not encode both compiler carries')
    return dict(cuts=6,unrestricted_raw_input_bits=len(raw),known_zero_service_sites=WIDTH-len(raw),
                ticks_by_section=[len(s) for s in tape],signed_rail_memory_branches=512)


def verify_window_compiler(width,bits):
    """Reconcile eight receiver label bits with the first four actual compiler operations."""
    from ftqc_experimental.uncompute.carry_workload import constant_adder

    if type(width) is not int or not 6 <= width <= 512:
        raise ValueError('the fourth compiler carry needs six or more bits')
    public=sum(b<<(j+1) for j,b in enumerate(bits))|1
    steps=constant_adder(width,public).ops[:sum(1+5*b for b in bits)]
    ports=(0,1,width,2,width+1,4,3,width+3)
    for word in range(256):
        initial=sum(((word>>j)&1)<<q for j,q in enumerate(ports))
        state=initial
        for op in steps:
            if all((state>>q)&1 for q in op.qubits[:-1]):
                state ^= 1<<op.qubits[-1]
        raw=word&31
        h,x3,t=[(word>>j)&1 for j in (5,6,7)]
        updated=_old(raw,bits)
        d=(updated>>4)&1
        c3=(d+x3+bits[2])//2
        c4=t^((c3+h+bits[3])//2)
        expect=((initial & ~((1<<width)|(1<<(width+1))|(1<<(width+3))))
                | (((updated>>2)&1)<<width) | (d<<(width+1))
                | (c3<<(width+2)) | (c4<<(width+3)))
        if state!=expect:
            raise ValueError('four-window carry action disagrees with the emitted compiler')
    return dict(prefix_operations=len(steps),width=width,basis_inputs_checked=256,
                first_two_carry_wires=[width,width+1],fourier_carry_wires=[width+2,width+3],
                x3_slot=3,x4_receiver_bit=6,third_target_initially_zero=True)


def prepared_window_tape(bits, *, physical=True):
    """A noisy physical |0> prep at every cold site; other occupied sites idle.

    physical=False substitutes I at the same elementary location only for the
    post-location Pauli ledger. The source ID and future fault cone are identical.
    """
    stages=window_tape(bits,compact=True,prepared=True)
    pre=[('P0' if physical and LEFT<=i<BORROWER else 'I',i) for i in range(WIDTH)]
    return [[pre,*stages[0]],*stages[1:]]


def verify_prepared_window(bits,tape):
    """Validate physical input operations before checking the induced raw isometry."""
    if not tape or not tape[0] or sorted(tape[0][0])!=sorted(
            ('P0' if LEFT<=q<BORROWER else 'I',q) for q in range(WIDTH)):
        raise ValueError('first tick must prepare every cold site and idle every input')
    ledger=[[[('I',q) for q in range(WIDTH)],*tape[0][1:]],*tape[1:]]
    return verify_window(bits,ledger,compact=True,prepared=True)
