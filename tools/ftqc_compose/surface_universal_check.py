"""Independent phase-polynomial and CSS-coset check of the surface Toffoli leaf."""

from collections import defaultdict
from itertools import product


def parity(a,b):
    return (a & b).bit_count()%2


def css_sectors(checks, stabilizers, logical):
    """Compare both cosets against the literal decoder's (weight, integer) tie rule."""
    group = {0}
    for w in stabilizers:
        group |= {v^w for v in group}
    # The competing error cosets differ by the opposite logical word.
    def key(w):
        return w.bit_count(),w
    result = []
    for w in range(512):
        good = min((w^s for s in group),key=key)
        bad = min((w^s^logical for s in group),key=key)
        if any(parity(h,good^bad) for h in checks):
            raise ValueError("different logical decisions have different syndromes")
        result.append(key(bad)<key(good))
    return result


def audit(tape, patches, fourier_basis):
    """Evaluate exact coefficients of each propagated fault in the Pauli basis.

    The suffix between the local H layers is a signed permutation. Following
    two basis strings differing by x through its CX gates keeps their XOR
    constant at equal phases. A T on a differing bit contributes a factor
    (1+i Z^s)/sqrt(2), where s is the current linear form in the input bits.
    The adjoint phase contributes its complex conjugate. Integer coefficients
    below retain all cancellations, dropping only a common scalar.
    """
    from ftqc_codes.codes import rotated_surface
    code = rotated_surface(3)
    bad_x = css_sectors(code.hz,code.hx,0b001001001)
    bad_z = css_sectors(code.hx,code.hz,0b111)
    live = set().union(*patches)
    target_h = sum(1<<j for j in fourier_basis)
    result = []
    for tick,row in enumerate(tape):
        suffix = [op for following in tape[tick+1:-1] for op in following if op[0]!='I']
        # Describe the suffix as one invertible GF(2) matrix and a diagonal
        # phase polynomial on the inputs, using each site's basis column.
        forms = {q:1<<q for q in live}
        phases = []
        for name,j,*args in suffix:
            if name=='CX':
                forms[args[0]] ^= forms[j]
            else:
                if name not in ('T','TDG'):
                    raise ValueError("invalid diagonal network")
                phases.append((forms[j],1 if name=='T' else -1))
        transport = {}
        def output_z(z):
            if z not in transport:
                v = z
                for op,j,*args in suffix:
                    if op=='CX' and v>>args[0]&1:
                        v ^= 1<<j
                transport[z] = v
            return transport[z]

        for idx,(_, *sites) in enumerate(row):
            failed = False
            for labels in product(range(4),repeat=len(sites)):
                x = sum((lab&1)<<j for lab,j in zip(labels,sites))
                z = sum((lab>>1)<<j for lab,j in zip(labels,sites))
                xf = sum(parity(x,s)<<j for j,s in forms.items())
                coeff = {z:(1,0)}
                for mask,sign in phases:
                    if not parity(x,mask):
                        continue
                    new = defaultdict(lambda:[0,0])
                    for w,(a,b) in coeff.items():
                        new[w][0] += a
                        new[w][1] += b
                        new[w^mask][0] -= sign*b
                        new[w^mask][1] += sign*a
                    coeff = {w:(a,b) for w,(a,b) in new.items() if a or b}
                for w in coeff:
                    zf = output_z(w)
                    flips = (xf^zf)&target_h if tick<len(tape)-1 else 0
                    for block in patches:
                        xx = sum((((xf^flips)>>j)&1)<<i for i,j in enumerate(block))
                        zz = sum((((zf^flips)>>j)&1)<<i for i,j in enumerate(block))
                        if bad_x[xx] or bad_z[zz]:
                            failed = True
            if failed:
                result.append((tick,idx))
    return result
