"""Bilinear GF(2) algorithms for benchmarks 13 (GF(2^24) inversion) and 15 (12x12 matmul).

A bilinear algorithm is a list of rank-1 terms (amask, bmask, omask): product
(XOR of a_i, i in amask) * (XOR of b_j, j in bmask) is XORed into every output
bit in omask. In the L-PPM program each term is one ``and_new`` (one TOF state).

Benchmark 13 sources (read):
  * I. van Hoof, "Space-efficient quantum multiplication of polynomials for binary
    finite fields with sub-quadratic Toffoli gate count", QIC 20 (2020) 721-735,
    arXiv:1910.02849v2, Sec. 4.2 / Alg. 4: split k = ceil(n/2), f = f0 + f1 x^k,
    alpha = f0 g0, beta = f1 g1, gamma = (f0+f1)(g0+g1),
    f g = (1 + x^k) alpha + x^k gamma + x^k (1 + x^k) beta; Alg. 4 makes 2 calls of
    size k and one of size n-k, recursively (Alg. 3), base case one Toffoli.
    Toffoli count M(n) = 2 M(ceil(n/2)) + M(floor(n/2)), M(1) = 1.
    ``karatsuba_terms`` reproduces his Table 5 Algorithm-4 TOF column exactly
    (see ``HOO20_TABLE5`` and tests/test_gfmul.py).
    Reduction mod m(x) is linear, so it only changes each term's omask.
  * Banegas-Bernstein-van Hoof-Lange, TCHES 2021(1) 451-472, Sec. 6.2 Alg. 2
    (FLT_DIV, Itoh-Tsujii Theorem 2 chain): n-1 = sum_s 2^{k_s}, k1 > ... > kt;
    Step 1: f_i = f_{i-1}^{2^{2^{i-1}}} f_{i-1}, i = 1..k1;
    Step 2: f_{k1+s} = f_{k1+s-1}^{2^{2^{k_{s+1}}}} f_{k_{s+1}}, s = 1..t-1;
    Step 3: f^{-1} = (f_{k1+t-1})^2; then uncompute.  ``flt_chain`` returns it.
    (f_i here holds f^{2^{e_i}-1}; the paper writes f^{2^{2^i}-1} for Step 1.)

Benchmark 15 source: AlphaTensor (Fawzi et al., Nature 610 (2022) 47-53)
published mod-2 factorizations, github.com/deepmind/alphatensor
algorithms/factorizations_f2.npz (sha256 70f09f34...db2da), keys '3,3,3'
(rank 23) and '4,4,4' (rank 47), exported to data/alphatensor_f2_333_444.json.
They decompose the symmetrized tensor T[i*b+j][j*c+k][k*a+i] (A,B -> (AB)^T).
"""
from __future__ import annotations

import json
import random
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

Term = Tuple[int, int, int]  # (amask, bmask, omask)

# van Hoof 2020, Table 5: degree n -> Algorithm 4 TOF gates.
HOO20_TABLE5 = {2: 3, 4: 9, 8: 27, 16: 81, 32: 243, 64: 729, 127: 2185, 128: 2187,
                163: 4387, 233: 6323, 256: 6561, 283: 10273, 571: 31171, 1024: 59049}


# ---------------------------------------------------------------- GF(2)[x] ----
def clmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def polymod(a: int, m: int) -> int:
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a


def gf_mul(a: int, b: int, m: int) -> int:
    return polymod(clmul(a, b), m)


def gf_inv(a: int, m: int) -> int:
    """Brute-force-free inverse by exponentiation a^(2^n - 2); 0 -> 0."""
    n = m.bit_length() - 1
    r, base, e = 1, a, (1 << n) - 2
    while e:
        if e & 1:
            r = gf_mul(r, base, m)
        base = gf_mul(base, base, m)
        e >>= 1
    return r


def tof_count(n: int) -> int:
    """van Hoof recursion M(n) = 2 M(ceil(n/2)) + M(floor(n/2)), M(1) = 1."""
    if n == 1:
        return 1
    k = (n + 1) // 2
    return 2 * tof_count(k) + tof_count(n - k)


def karatsuba_terms(n: int) -> List[Term]:
    """Unreduced polynomial product of two size-n polynomials (van Hoof split k=ceil(n/2)).

    Returns terms (S, S, omask) with omask over degrees 0..2n-2 (a and b use the
    same index set S, as in Karatsuba).
    """
    if n == 1:
        return [(1, 1, 1)]
    k = (n + 1) // 2
    out: List[Term] = []
    one_xk = lambda om: om ^ (om << k)  # multiply by (1 + x^k)
    # alpha = f0 g0 (size k): coefficient (1 + x^k)
    for s, _, om in karatsuba_terms(k):
        out.append((s, s, one_xk(om)))
    # gamma = (f0 + f1)(g0 + g1) (size k): coefficient x^k
    for s, _, om in karatsuba_terms(k):
        ss = s
        for i in range(k):
            if (s >> i) & 1 and i + k < n:
                ss |= 1 << (i + k)
        out.append((ss, ss, om << k))
    # beta = f1 g1 (size n - k): coefficient x^k (1 + x^k)
    for s, _, om in karatsuba_terms(n - k):
        out.append((s << k, s << k, one_xk(om) << k))
    assert all(s & ~((1 << n) - 1) == 0 for s, _, _ in out)
    return out


def reduce_terms(terms: Sequence[Term], m: int) -> List[Term]:
    """Reduce each term's omask (unreduced degrees) modulo m(x): linear."""
    out = []
    for a, b, om in terms:
        r = polymod(om, m) if om else 0
        out.append((a, b, r))
    return out


def gf_mul_terms(m: int) -> List[Term]:
    n = m.bit_length() - 1
    return reduce_terms(karatsuba_terms(n), m)


def eval_terms(terms: Sequence[Term], av: int, bv: int) -> int:
    r = 0
    for a, b, om in terms:
        if bin(a & av).count("1") & 1 and bin(b & bv).count("1") & 1:
            r ^= om
    return r


def check_gf_terms(m: int, trials: int = 2000, seed: int = 0) -> None:
    n = m.bit_length() - 1
    terms = gf_mul_terms(m)
    rng = random.Random(seed)
    for _ in range(trials):
        a, b = rng.getrandbits(n), rng.getrandbits(n)
        assert eval_terms(terms, a, b) == gf_mul(a, b, m), (a, b)
    assert len(terms) == tof_count(n)


# ----------------------------------------------------------------- linear ----
def frob_matrix(m: int, power: int) -> List[int]:
    """Rows L[i] (mask over input coefficients) of x -> x^(2^power) mod m.

    Output coefficient i of y^(2^power) = XOR of y_j for j in L[i].
    """
    n = m.bit_length() - 1
    cols = []
    for j in range(n):
        v = 1 << j
        for _ in range(power):
            v = gf_mul(v, v, m)
        cols.append(v)
    return [sum(((cols[j] >> i) & 1) << j for j in range(n)) for i in range(n)]


def compose_mask(rows: Sequence[int], mask: int) -> int:
    """Mask over source bits of XOR_{i in mask} (row i)."""
    r = 0
    i = 0
    while mask:
        if mask & 1:
            r ^= rows[i]
        mask >>= 1
        i += 1
    return r


def flt_chain(n: int):
    """BBvHL21 Alg. 2 chain for n.

    Returns (steps, final) where steps is a list of (dst, src_sq, sq_power, src_mul):
    f_dst = f_src_sq^(2^sq_power) * f_src_mul, and f^{-1} = f_final^2.
    f_0 = f. exps[i] = e_i with f_i = f^(2^e_i - 1).
    """
    nm1 = n - 1
    ks = [b for b in range(nm1.bit_length() - 1, -1, -1) if (nm1 >> b) & 1]
    k1, t = ks[0], len(ks)
    steps = []
    exps = {0: 1}
    for i in range(1, k1 + 1):
        steps.append((i, i - 1, exps[i - 1], i - 1))
        exps[i] = 2 * exps[i - 1]
    for s in range(1, t):
        src, mul = k1 + s - 1, ks[s]
        steps.append((k1 + s, src, exps[mul], mul))
        exps[k1 + s] = exps[src] + exps[mul]
    final = k1 + t - 1
    assert exps[final] == n - 1
    return steps, final, exps


# ------------------------------------------------------------------ matmul ----
DATA = Path(__file__).resolve().parent / "data" / "alphatensor_f2_333_444.json"


def load_factors(key: str):
    d = json.loads(DATA.read_text())[key]
    return d["u"], d["v"], d["w"]  # each: list over rank of list of 0/1 (length a*b etc.)


def matmul_terms_square(nb: int, u, v, w) -> List[Term]:
    """(nb,nb,nb) symmetrized factors -> terms with masks over row-major entries.

    amask over A[i][j] (bit i*nb+j), bmask over B[j][k] (bit j*nb+k),
    omask over C[i][k] (bit i*nb+k). Symmetrized w index k*nb+i <-> C[i][k].
    """
    out = []
    for r in range(len(u)):
        am = sum(1 << x for x in range(nb * nb) if u[r][x] & 1)
        bm = sum(1 << x for x in range(nb * nb) if v[r][x] & 1)
        om = 0
        for x in range(nb * nb):
            if w[r][x] & 1:
                k, i = divmod(x, nb)
                om |= 1 << (i * nb + k)
        out.append((am, bm, om))
    return out


def kron_terms(outer: Sequence[Term], n_out: int, inner: Sequence[Term], n_in: int) -> List[Term]:
    """Block composition: outer algorithm on n_out x n_out blocks of size n_in."""
    N = n_out * n_in

    def lift(mo: int, mi: int) -> int:
        r = 0
        for X in range(n_out * n_out):
            if (mo >> X) & 1:
                I, J = divmod(X, n_out)
                for x in range(n_in * n_in):
                    if (mi >> x) & 1:
                        i, j = divmod(x, n_in)
                        r |= 1 << ((I * n_in + i) * N + (J * n_in + j))
        return r

    out = []
    for ao, bo, oo in outer:
        for ai, bi, oi in inner:
            out.append((lift(ao, ai), lift(bo, bi), lift(oo, oi)))
    return out


def matmul_terms_12() -> List[Term]:
    t3 = matmul_terms_square(3, *load_factors("3,3,3"))
    t4 = matmul_terms_square(4, *load_factors("4,4,4"))
    return kron_terms(t3, 3, t4, 4)


def matmul_naive(A: int, B: int, n: int) -> int:
    C = 0
    for i in range(n):
        for k in range(n):
            s = 0
            for j in range(n):
                s ^= ((A >> (i * n + j)) & 1) & ((B >> (j * n + k)) & 1)
            C |= s << (i * n + k)
    return C


def check_matmul_terms(terms: Sequence[Term], n: int, trials: int = 200, seed: int = 0) -> None:
    rng = random.Random(seed)
    for _ in range(trials):
        A, B = rng.getrandbits(n * n), rng.getrandbits(n * n)
        assert eval_terms(terms, A, B) == matmul_naive(A, B, n)
    # unit-vector checks: exact tensor on basis pairs a few at random
    for _ in range(trials):
        A, B = 1 << rng.randrange(n * n), 1 << rng.randrange(n * n)
        assert eval_terms(terms, A, B) == matmul_naive(A, B, n)


def mask_bits(m: int) -> List[int]:
    out, i = [], 0
    while m:
        if m & 1:
            out.append(i)
        m >>= 1
        i += 1
    return out


# ------------------------------------------------------------ circuit side ----
def bilinear_fresh(prog, terms: Sequence[Term], aq, bq, n_out: int, a_rows=None):
    """Fresh output register c = bilinear(a, b): and_new per term, c_k = copy_new(XOR of w's), unand.

    a_rows: optional linear map applied to operand a (a_eff[i] = XOR aq[j], j in a_rows[i])
    -- used to fold the Frobenius squarings of BBvHL Alg. 2 into the parities.
    Returns list of output qubits.
    """
    from .prog import P
    ws, forms = _make_products(prog, terms, aq, bq, a_rows)
    outs = []
    for k in range(n_out):
        src = [ws[r] for r, (_, _, om) in enumerate(terms) if (om >> k) & 1]
        assert src, "output coefficient with no contributing product"
        outs.append(prog.copy_new(P(*src)))
    for w, (pa, pb) in zip(ws, forms):
        prog.unand(w, pa, pb)
    return outs


def unbilinear_fresh(prog, terms, aq, bq, outs, a_rows=None):
    """Inverse of bilinear_fresh: recompute products, uncopy outputs, unand."""
    from .prog import P
    ws, forms = _make_products(prog, terms, aq, bq, a_rows)
    for k, c in enumerate(outs):
        src = [ws[r] for r, (_, _, om) in enumerate(terms) if (om >> k) & 1]
        t_meas = c.free_at  # prog.uncopy X-measures c in this cycle
        prog.uncopy(c, P(*src))
        # prog.uncopy (shared file, not edited) pushes the Z fix onto src's frames but
        # does not record that src must stay alive until the bit exists. When c is
        # measured later than the recomputed w's would otherwise be unand'ed, the w
        # measurement would fold a future bit. Record the dependency explicitly.
        for w in src:
            w.free_at = max(w.free_at, t_meas + 1)
    for w, (pa, pb) in zip(ws, forms):
        prog.unand(w, pa, pb)


def _make_products(prog, terms, aq, bq, a_rows):
    from .prog import P
    ws, forms = [], []
    for am, bm, _ in terms:
        if a_rows is not None:
            am = compose_mask(a_rows, am)
        pa = P(*[aq[i] for i in mask_bits(am)])
        pb = P(*[bq[i] for i in mask_bits(bm)])
        # Workaround for prog.and_new edge case (shared file, not edited): when the
        # two parities share a qubit and a's qubits become free later than b's
        # (ta > tb), and_new issues the a-PPM at ta first and then the b-PPM at the
        # earlier cycle tb on the shared qubit -> assertion. a*b is symmetric, so
        # swap the operands in that case (same product, same TOF count).
        if {id(q) for q in pa.qubits} & {id(q) for q in pb.qubits}:
            ta = max(q.free_at for q in pa.qubits)
            tb = max(q.free_at for q in pb.qubits)
            if ta > tb:
                pa, pb = pb, pa
        ws.append(prog.and_new(pa, pb))
        forms.append((pa, pb))
    return ws, forms


def bilinear_accumulate(prog, terms: Sequence[Term], aq, bq, cq) -> None:
    """c ^= bilinear(a, b) on an existing register: per term and_new, cx_multi fan-out, unand."""
    from .prog import P
    for am, bm, om in terms:
        pa = P(*[aq[i] for i in mask_bits(am)])
        pb = P(*[bq[i] for i in mask_bits(bm)])
        w = prog.and_new(pa, pb)
        prog.cx_multi(P(w), [cq[i] for i in mask_bits(om)])
        prog.unand(w, pa, pb)


def gf_inverse_into(prog, xq, yq, m: int) -> None:
    """y ^= x^{-1} in GF(2)[x]/m (0 -> 0): BBvHL21 Alg. 2 with van Hoof multiplier."""
    from .prog import P
    n = m.bit_length() - 1
    terms = gf_mul_terms(m)
    steps, final, exps = flt_chain(n)
    f: Dict[int, list] = {0: list(xq)}
    done = []
    for dst, src, pw, mul in steps:
        rows = frob_matrix(m, pw)
        f[dst] = bilinear_fresh(prog, terms, f[src], f[mul], n, a_rows=rows)
        done.append((dst, src, pw, mul, rows))
    sq = frob_matrix(m, 1)
    for i in range(n):
        prog.xor_into(yq[i], P(*[f[final][j] for j in mask_bits(sq[i])]))
    for dst, src, pw, mul, rows in reversed(done):
        unbilinear_fresh(prog, terms, f[src], f[mul], f[dst], a_rows=rows)
        del f[dst]
