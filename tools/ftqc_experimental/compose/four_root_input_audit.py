"""Independent physical-cone and coherent-gauge audit for sixteen public shifts."""
import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from .cuccaro_four_root import circuit, PATCHES, PORTS, T
from .four_root_audit import pauli_step, root_truth
from .reverse_shared_noise_audit import sector


def input_cones(rows):
    counts = []
    for patch,port in zip(PATCHES,PORTS):
        y,x = divmod(patch.index(port),3)
        for observable in ((0,sum(1<<q for q in patch[y*3:y*3+3])),
                           (sum(1<<q for q in patch[x::3]),0)):
            terms = {observable:1}
            hits = 0
            for layer in rows:
                for op in layer:
                    # At reset T is still absent from every input observable.
                    if op[0]=="R" and any((a|b)&(1<<T) for a,b in terms):
                        raise ValueError("nonunitary preparation in an active input cone")
                    terms = pauli_step(terms,op)
                    mask = sum(1<<q for q in op[1:])
                    hits += any((a|b)&mask for a,b in terms)
            counts.append(hits)
    return counts


def correction_terms(command):
    # Finite differences of signed circuit truth, independently of the
    # ripple formulas. The original bit is removed from its output.
    rows = circuit(command,retain_meter=True)
    values = []
    for word in range(16):
        state,norm = root_truth(rows[3:-3],PORTS,T,word)
        if state != {(word+command)%16:norm}:
            raise ValueError("unclean scratch or incorrect signed arithmetic")
        values.append(next(iter(state)) ^ word)
    for bit in (1,2,4,8):
        for i in range(16):
            if i & bit:
                values[i] ^= values[i ^ bit]
    result = []
    for bit in range(4):
        terms = [i for i,v in enumerate(values) if v>>bit&1]
        if any(term >= 1<<bit for term in terms):
            raise ValueError("nontriangular four-bit correction")
        result.append(terms)
    return result


def evaluate(terms,words,one):
    out = 0
    for term in terms:
        monomial = one
        for bit,word in enumerate(words):
            if term>>bit&1:
                monomial &= word
        out ^= monomial
    return out


def audit_gauges(terms, command):
    # Four distinct linear gauges allow genuine cubic cross terms at the top.
    one = (1<<15)-1
    basis = [sum(1<<(j-1) for j in range(1,16) if j>>b&1) for b in range(4)]
    samples = 0
    for logical,gauge_mask in product(range(16),repeat=2):
        gauges = [v if gauge_mask>>i&1 else 0 for i,v in enumerate(basis)]
        raw = [g ^ (one if logical>>i&1 else 0) for i,g in enumerate(gauges)]
        # Independent pointwise reference uses ordinary integer addition.
        out = [0]*4
        for j in range(15):
            word = sum(((v>>j)&1)<<b for b,v in enumerate(raw))
            val = (word+command)%16
            for b in range(4):
                out[b] |= ((val>>b)&1)<<j
        labels = [v.bit_count()%2 for v in out]
        if sum(bit<<i for i,bit in enumerate(labels)) != (logical+command)%16:
            raise ValueError("physical parity labels fail")
        inbits,prior,restored = [],[],[]
        for i,(label,word) in enumerate(zip(labels,out)):
            correction = evaluate(terms[i],prior,one)
            scalar = evaluate(terms[i],inbits,1)
            x = label ^ scalar
            u = word ^ (label*one) ^ correction ^ (scalar*one)
            inbits.append(x)
            prior.append(u ^ (x*one))
            restored.append(u)
        if restored != gauges:
            raise ValueError("command-controlled extraction leaked a logical bit into the gauges")
        samples += 1
    return samples


@lru_cache(None)
def three_layers(count,phase):
    p = 1-Fraction(9999,10000)**count
    history = []
    for _ in range(3):
        p = sector(7,4 if phase else 2,p)
        history.append(str(p))
    return history


def verify(receipt):
    totals = []
    for command in range(16):
        cells = circuit(command,retain_meter=True)
        if any(("I",T) not in row for row in cells[-3:]):
            raise ValueError("the decoder must receive the held physical work qubit")
        terms = correction_terms(command)
        audit_gauges(terms,command)
        counts = input_cones(cells)+[3*len(cells)]*2
        histories = list(map(list,zip(*(three_layers(v,j%2) for j,v in enumerate(counts)))))
        q = list(map(Fraction,histories[-1]))
        total = sum(q[:8])+508*sum(q[8:])
        row = receipt["rows"][command]
        if (counts!=row["input_cones"] or histories!=row["layer_bounds"] or
            str(total)!=row["whole_upper"] or row["command"]!=command):
            raise ValueError("four-root input proof disagrees with receipt")
        totals.append(total)
    if len(receipt["rows"])!=16 or max(totals)!=Fraction(receipt["half_diamond_upper"]):
        raise ValueError("missing command or wrong worst-case bound")
    return max(totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",type=Path,required=True)
    args = parser.parse_args()
    print(verify(json.loads(args.verify.read_text())))
