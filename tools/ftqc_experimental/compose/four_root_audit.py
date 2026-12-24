"""Signed independent check of the four-bit surface sum and its causal cones."""
from collections import Counter

from .reverse_shared_noise_audit import derivative


def pauli_step(terms, op):
    """Exact Heisenberg step on integer-scaled canonical X^x Z^z coefficients."""
    g,*qs = op
    result = Counter()
    for (x,z),coeff in terms.items():
        if g == "R":
            bit = 1 << qs[0]
            # Reset to |0>. Bra/ket projection removes X and gives +1 on Z.
            if x & bit:
                continue
            z &= ~bit
        elif g == "H":
            bit = 1 << qs[0]
            if x & z & bit:
                coeff = -coeff
            delta = (x ^ z) & bit
            x ^= delta
            z ^= delta
        elif g == "CX":
            a,b = qs
            x ^= ((x>>a)&1)<<b
            z ^= ((z>>b)&1)<<a
        elif g in ("X","Z"):
            axis = z if g=="X" else x
            coeff *= -1 if axis & (1<<qs[0]) else 1
        elif g == "CCZ":
            dx = sum(((x>>q)&1)<<i for i,q in enumerate(qs))
            for k,count in derivative(dx):
                dz = sum(1<<q for i,q in enumerate(qs) if k>>i&1)
                result[x,z^dz] += coeff*count
            continue
        elif g != "I":
            raise ValueError(g)
        result[x,z] += coeff
    return {key:c for key,c in result.items() if c}


def root_truth(rows,ports,meter,word):
    sites = {q:i for i,q in enumerate((*ports,meter))}
    amplitudes = {word:1}
    n_h = 0
    for row in rows:
        for g,*qs in row:
            if g == "I":
                continue
            indices = [sites[q] for q in qs]
            bit = 1 << indices[-1]
            if g == "H":
                out = Counter()
                for v,c in amplitudes.items():
                    out[v & ~bit] += c
                    out[v | bit] += -c if v&bit else c
                amplitudes = {v:c for v,c in out.items() if c}
                n_h += 1
            elif g == "CCZ":
                mask = sum(1<<i for i in indices)
                amplitudes = {v:-c if v&mask==mask else c for v,c in amplitudes.items()}
            elif g == "CX":
                a,_ = indices
                amplitudes = {v ^ (bit if v>>a&1 else 0):c for v,c in amplitudes.items()}
            elif g == "X":
                amplitudes = {v^bit:c for v,c in amplitudes.items()}
            elif g == "Z":
                amplitudes = {v:-c if v&bit else c for v,c in amplitudes.items()}
            elif g == "R":
                if qs!=[meter] or any(v&bit for v in amplitudes):
                    raise ValueError("unexpected reset in root arithmetic")
            else:
                raise ValueError(g)
    if n_h % 2:
        raise ValueError("unexpected irrational output normalization")
    return amplitudes, 1 << (n_h//2)


def check_command(tape,patches,ports,meter,command):
    """Check all signed arithmetic columns and exact supports before each gate."""
    prefix,suffix = tape[:3],tape[-3:]
    if [[op for op in row if op[0]!="I"] for row in prefix] != [
            [op for op in row if op[0]!="I"] for row in reversed(suffix)]:
        raise ValueError("surface decompression differs")
    for word in range(16):
        amps,scale = root_truth(tape[3:-3],ports,meter,word)
        if amps != {(word+command)%16:scale}:
            raise ValueError(f"wrong signed sum or dirty meter at {command}, {word}")
    counts = []
    for patch,port in zip(patches,ports):
        y,x = divmod(patch.index(port),3)
        zrow = sum(1<<q for q in patch[y*3:y*3+3])
        xcol = sum(1<<q for q in patch[x::3])
        for obs,root in (((0,zrow),(0,1<<port)),((xcol,0),(1<<port,0))):
            terms = {obs:1}
            for row in prefix:
                for op in row:
                    terms = pauli_step(terms,op)
            if terms != {root:1}:
                raise ValueError("surface compression fails signed generator")
            terms = {obs:1}
            count = 0
            for row in reversed(tape):
                for op in reversed(row):
                    mask = sum(1<<q for q in op[1:])
                    if any((x|z)&mask for x,z in terms):
                        count += 1
                    terms = pauli_step(terms,op)
            counts.append(count)
    return counts


def report():
    from .cuccaro_four_root import circuit, cone_counts, PATCHES, PORTS, T
    result = []
    for command in range(16):
        rows = circuit(command)
        exact = check_command(rows,PATCHES,PORTS,T,command)
        cover = cone_counts(rows)
        if len(cover)!=8 or any(x>y for x,y in zip(exact,cover)):
            raise ValueError("reported causal cone misses an exact support")
        result.append(exact)
    return result


if __name__ == "__main__":
    import json
    print(json.dumps(report(),indent=2))
