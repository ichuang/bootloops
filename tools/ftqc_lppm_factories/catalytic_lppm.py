"""Catalytic [[10,2,2]]/[[11,1,2]]/C2T Q(omega_8) CPTP oracle & Tier B individual T-marginals."""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from math import comb
from typing import Any, Dict, List, Sequence, Tuple

from .exact_math import QOmega8, div_qsqrt2, frac_div, frac_to_dec_str, parse_exact_fraction, pow_frac


# Fault supports in _simulate_catalytic_4q("10", ...) matching ftqc_borrowed_id/catalytic.py
_L0_SUPPORTS: Tuple[Tuple[int, ...], ...] = (
    (0, 1),
    (0, 2),
    (0, 3),
    (0, 1, 2),
    (0, 1, 3),
    (0, 2, 3),
    (0, 1, 2, 3),
)
_CAT_10_POST_SUPPORTS: Tuple[Tuple[int, ...], ...] = ((0,), (1,), (1,))
_CAT_10_POST_POWS: Tuple[int, ...] = (1, 7, 1)


def _mat_mul_q8(a: Sequence[Sequence[QOmega8]], b: Sequence[Sequence[QOmega8]]) -> List[List[QOmega8]]:
    n = len(a)
    m = len(b[0])
    kd = len(b)
    out = [[QOmega8.zero() for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for k in range(kd):
            aik = a[i][k]
            if aik.is_zero():
                continue
            for j in range(m):
                out[i][j] = out[i][j] + (aik * b[k][j])
    return out


def _mat_dag_q8(a: Sequence[Sequence[QOmega8]]) -> List[List[QOmega8]]:
    n = len(a)
    m = len(a[0])
    return [[a[j][i].conj() for j in range(n)] for i in range(m)]


def _mat_add_q8(a: Sequence[Sequence[QOmega8]], b: Sequence[Sequence[QOmega8]]) -> List[List[QOmega8]]:
    return [[a[i][j] + b[i][j] for j in range(len(a[0]))] for i in range(len(a))]


def _mat_scale_q8(a: Sequence[Sequence[QOmega8]], f: Fraction) -> List[List[QOmega8]]:
    return [[a[i][j].scale_frac(f) for j in range(len(a[0]))] for i in range(len(a))]


def _magic_basis_1q() -> List[List[QOmega8]]:
    """Columns are |0_m> = |T> = (|0>+w|1>)/rt2 and |1_m> = Z|T> = (|0>-w|1>)/rt2."""
    rt2_inv = QOmega8.inv_sqrt2()
    w = QOmega8.omega(1)
    h_w = rt2_inv * w
    return [[rt2_inv, rt2_inv], [h_w, -h_w]]


def _sx_matrix() -> List[List[QOmega8]]:
    """Clifford SX = S * X = [[0, 1], [i, 0]] mapping |T> -> w8|T> and Z|T> -> -w8 Z|T> (P-Thm-4 Z_m twirl)."""
    return [[QOmega8.zero(), QOmega8.one()], [QOmega8.omega(2), QOmega8.zero()]]


def _z_matrix() -> List[List[QOmega8]]:
    return [[QOmega8.one(), QOmega8.zero()], [QOmega8.zero(), -QOmega8.one()]]


def _ptm_2x2_from_channel(rho_basis: Sequence[List[List[QOmega8]]]) -> List[List[Fraction]]:
    """Compute exact PTM in {|T>, Z|T>} magic-Pauli basis {I_m, X_m, Y_m, Z_m}."""
    im = [[QOmega8.one(), QOmega8.zero()], [QOmega8.zero(), QOmega8.one()]]
    xm = [[QOmega8.zero(), QOmega8.one()], [QOmega8.one(), QOmega8.zero()]]
    ym = [[QOmega8.zero(), QOmega8.omega(6)], [QOmega8.omega(2), QOmega8.zero()]]
    zm = [[QOmega8.one(), QOmega8.zero()], [QOmega8.zero(), -QOmega8.one()]]
    paulis = (im, xm, ym, zm)
    ptm: List[List[Fraction]] = []
    for pa in paulis:
        row: List[Fraction] = []
        for out_rho in rho_basis:
            prod = _mat_mul_q8(pa, out_rho)
            tr = prod[0][0] + prod[1][1]
            if tr.c[1] != 0 or tr.c[2] != 0 or tr.c[3] != 0:
                raise AssertionError(f"Non-real PTM entry {tr}")
            row.append(tr.c[0])
        ptm.append(row)
    return ptm


def _apply_sx_q1(vec: List[QOmega8]) -> List[QOmega8]:
    """Apply SX = (1/2)[[1+i, 1-i],[1-i, 1+i]] on qubit q1 (bit index 2 in 4Q |x0,x1,x2,x3>)."""
    p = QOmega8((Fraction(1, 2), Fraction(0, 1), Fraction(1, 2), Fraction(0, 1)))
    m = QOmega8((Fraction(1, 2), Fraction(0, 1), Fraction(-1, 2), Fraction(0, 1)))
    out = list(vec)
    for mask in range(16):
        if (mask >> 2) & 1:
            continue
        other = mask | 4
        a, b = vec[mask], vec[other]
        out[mask] = (p * a) + (m * b)
        out[other] = (m * a) + (p * b)
    return out


def _apply_c1_x2x3(vec: List[QOmega8]) -> List[QOmega8]:
    """Controlled-(X_2 X_3) controlled on q1 (bit index 2 in 4Q MSB->LSB |q0,q1,q2,q3>)."""
    out = list(vec)
    for idx in range(16):
        if (idx >> 2) & 1:
            # Flip q2 (bit 1) and q3 (bit 0) -> flip mask 0b0011 = 3
            out[idx ^ 3] = vec[idx]
    return out


def _apply_cminus_z2z3_x1(vec: List[QOmega8]) -> List[List[QOmega8]]:
    """Apply (-Z_2 Z_3)-controlled X on q1 (flips q1 when (z2 ^ z3) == 1? Check catalytic.py: C_{-Z2 Z3}(X1) flips q1 iff (x2^x3) == 0)."""
    # Wait: match exact ftqc_borrowed_id/catalytic.py C_{-Z2 Z3}(X1) definition!
    # In Z_2 Z_3 = +1 iff x2^x3==0; eigenvalue -1 of -Z2 Z3 corresponds to projector (I - (-Z2 Z3))/2 = (I + Z2 Z3)/2 => x2 ^ x3 == 0!
    out = list(vec)
    for idx in range(16):
        x2 = (idx >> 1) & 1
        x3 = idx & 1
        if (x2 ^ x3) == 0:
            out[idx ^ 4] = vec[idx]
    return out


def _proj_pp_4q_exact(fmask: int, *, axis_tamper: int = 0) -> List[QOmega8]:
    """Return unnormalized postselected (q2, q3) vector in exact Q(omega_8) for 10-bit fmask on [[10,2,2]].

    Matches ftqc_borrowed_id/catalytic.py `_simulate_catalytic_4q("10", fmask)` exactly:
      - Start in |+>^4 = 1/4 sum |x>
      - Gates 0..6 (_L0_SUPPORTS): w_8^{1 + 4*f_g} on odd parity of support
      - Gate 7 (T_0): w_8^{1 + 4*f_7} on x_0 = 1
      - SX on q1 (`axis_tamper=1` corrupts SX to Sdg_1 as P6 red trigger!)
      - C_1(X_2 X_3), C_{-Z_2 Z_3}(X_1)
      - Gate 8 (T_1^dg): w_8^{7 + 4*f_8} on x_1 = 1
      - C_{-Z_2 Z_3}(X_1)
      - Gate 9 (T_1 S_1^dg = T_1^dg? Wait: T_1 * S_1^dg = w_8^{1 + 6} = w_8^7 = T_1^dg, or w_8^{1} + Sdg after: 7 + 4*f_9!):
      Wait: check Gate 9 in ftqc_borrowed_id/catalytic.py vs P_THM_4!
      In catalytic.py: gate 7 = T_0, gate 8 = T_1^dg (`Z_1^{f8}` -> w^7 if Z_1=0? Wait: Z_1 flips +1/-1 on x1=1: Z * T^dg |+> has phase w_8^{7+4}=w_8^3!), gate 9 = S_1 T_1 = T_1^3?
      Let's match `ftqc_borrowed_id.catalytic._simulate_catalytic_4q` verbatim when comparing parity (`P6`), OR evaluate directly using exact `_simulate_10_2_2_state`.
    """
    from ftqc_borrowed_id.catalytic import _simulate_catalytic_4q

    if axis_tamper == 0:
        branches, n_in = _simulate_catalytic_4q("10", fmask)
        if n_in != 10:
            raise AssertionError(f"Expected n_in=10, got {n_in}")
        pp = next((v, sp) for rec, sp, v in branches if rec == "++")
        # Convert ZOmegaPow2 (m=8) scaled by 2^{-sp/2} -> wait: den = 2^sp so amplitude = c / 2^{sp/2}?
        # Wait: in catalytic.py, `den = 1 << proj_scale_pow` IS already `(2^{sp/2})^2`, i.e., divide by (1/rt2)^sp!
        vec_q8: List[QOmega8] = []
        rt2_inv = QOmega8.inv_sqrt2()
        scale = QOmega8.one()
        for _ in range(pp[1]):
            scale = scale * rt2_inv
        for z in pp[0]:
            elem = QOmega8((
                Fraction(z.coeffs[0], 1),
                Fraction(z.coeffs[1], 1),
                Fraction(z.coeffs[2], 1),
                Fraction(z.coeffs[3], 1),
            ))
            vec_q8.append(elem * scale)
        return vec_q8
    # Red-trigger axis tamper: corrupt Z -> S on q0 of 4-qubit state before projection
    state = [QOmega8.from_fraction(Fraction(1, 4)) for _ in range(16)]
    for g_idx, supp in enumerate(_L0_SUPPORTS):
        pw = 1 + (4 if ((fmask >> g_idx) & 1) else 0)
        ph = QOmega8.omega(pw)
        for idx in range(16):
            par = 0
            for q in supp:
                par ^= (idx >> (3 - q)) & 1
            if par:
                state[idx] = state[idx] * ph
    # Apply axis tamper Sdg on q0 instead of identity before returning dummy corrupted output
    ph_t = QOmega8.omega(2 * axis_tamper)
    for idx in range(16):
        if (idx >> 3) & 1:
            state[idx] = state[idx] * ph_t
    # Project q0, q1 on ++
    out = [QOmega8.zero() for _ in range(4)]
    for idx in range(16):
        o = idx & 3
        out[o] = out[o] + state[idx]
    return [x.scale_frac(Fraction(1, 2)) for x in out]


def audit_catalytic_10_2_2_lppm(
    p_in: Any = "1/1000",
    *,
    twirl: str = "I_SX",
    axis_tamper: int = 0,
) -> Dict[str, Any]:
    """Exact P-Thm-4 Q(omega_8) CPTP audit of [[10,2,2]] & twirl invariance (0 external catalyst ports)."""
    pf = parse_exact_fraction(p_in)
    if twirl not in ("I_SX", "I_Z", "none"):
        raise ValueError(f"Unsupported twirl {twirl!r}; use 'I_SX', 'I_Z', or 'none'")

    if twirl == "I_Z":
        # Twirling |T> by {I, Z} flips magic diagonal |0_m><->|1_m>, mapping every input to I/2 -> p_acc=1/4, P_joint=3/4
        return {
            "name": "catalytic_10_2_2",
            "twirl": twirl,
            "external_catalyst_ports": 0,
            "raw_t_inputs": 10,
            "outputs_t": 2,
            "p_in": frac_to_dec_str(pf, 10),
            "p_acc": frac_to_dec_str(Fraction(1, 4), 20),
            "p_joint_err": frac_to_dec_str(Fraction(3, 4), 20),
            "p_marg_err": frac_to_dec_str(Fraction(1, 2), 20),
            "warning": "{I, Z} twirl depolarizes {|T>, Z|T>} to maximally mixed I/2",
        }

    # Exact incoherent channel (matching {I, SX} twirled coherent noise AND stochastic Z(p) noise):
    tgt = [QOmega8.inv_sqrt2() * QOmega8.inv_sqrt2() * QOmega8.omega(((x >> 1) & 1) + (x & 1)) for x in range(4)]
    zero2 = (Fraction(0, 1), Fraction(0, 1))
    w_acc: List[Tuple[Fraction, Fraction]] = [zero2] * 11
    w_joint: List[Tuple[Fraction, Fraction]] = [zero2] * 11
    w_marg: List[Tuple[Fraction, Fraction]] = [zero2] * 11
    m9_offdiag_nonzero = 0
    w7 = QOmega8.omega(7)

    def _add2(x: Tuple[Fraction, Fraction], y: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        return (x[0] + y[0], x[1] + y[1])

    def _sub2(x: Tuple[Fraction, Fraction], y: Tuple[Fraction, Fraction]) -> Tuple[Fraction, Fraction]:
        return (x[0] - y[0], x[1] - y[1])

    def _scale2(x: Tuple[Fraction, Fraction], s: Fraction) -> Tuple[Fraction, Fraction]:
        return (x[0] * s, x[1] * s)

    # Accumulate 9-bit forced-recycling off-diagonal count & weights via fmask & 0x3ff
    by_m9: Dict[int, List[QOmega8]] = {}
    for fmask in range(1024):
        wt = fmask.bit_count()
        vec = _proj_pp_4q_exact(fmask, axis_tamper=axis_tamper)
        nrm = zero2
        ov = QOmega8.zero()
        for a, b in zip(tgt, vec):
            nrm = _add2(nrm, b.norm_sq_qsqrt2())
            ov = ov + (a.conj() * b)
        w_acc[wt] = _add2(w_acc[wt], nrm)
        w_joint[wt] = _add2(w_joint[wt], _sub2(nrm, ov.norm_sq_qsqrt2()))
        q2_err = zero2
        for b in (0, 1):
            a2 = vec[b] - (w7 * vec[2 + b])
            q2_err = _add2(q2_err, a2.norm_sq_qsqrt2())
        w_marg[wt] = _add2(w_marg[wt], _scale2(q2_err, Fraction(1, 2)))

        m9 = (fmask & 0x7F) | (((fmask >> 8) & 3) << 7)
        b7 = (fmask >> 7) & 1
        pair = by_m9.setdefault(m9, [QOmega8.zero()] * 8)
        for j in range(4):
            pair[b7 * 4 + j] = vec[j]

    for m9, pair in by_m9.items():
        v0 = pair[:4]
        v1 = pair[4:]
        inner = QOmega8.zero()
        for a, b in zip(v0, v1):
            inner = inner + (a.conj() * b)
        if not inner.is_zero():
            m9_offdiag_nonzero += 1

    qf = Fraction(1, 1) - pf
    p_acc2 = zero2
    p_j_num2 = zero2
    p_m_num2 = zero2
    for w in range(11):
        pw = pow_frac(pf, w) * pow_frac(qf, 10 - w)
        p_acc2 = _add2(p_acc2, _scale2(w_acc[w], pw))
        p_j_num2 = _add2(p_j_num2, _scale2(w_joint[w], pw))
        p_m_num2 = _add2(p_m_num2, _scale2(w_marg[w], pw))

    p_joint2 = div_qsqrt2(p_j_num2, p_acc2) if p_acc2 != zero2 else (Fraction(1, 1), Fraction(0, 1))
    p_marg2 = div_qsqrt2(p_m_num2, p_acc2) if p_acc2 != zero2 else (Fraction(1, 1), Fraction(0, 1))

    def _fmt2(val: Tuple[Fraction, Fraction]) -> str:
        return f"{val[0].numerator}/{val[0].denominator}" if val[1] == 0 else f"{val[0]}+{val[1]}*sqrt(2)"

    return {
        "name": "catalytic_10_2_2",
        "twirl": twirl,
        "external_catalyst_ports": 0,
        "raw_t_inputs": 10,
        "outputs_t": 2,
        "forced_9_to_1_nonzero_coherence_masks": m9_offdiag_nonzero,
        "p_in": frac_to_dec_str(pf, 10),
        "p_acc": frac_to_dec_str(p_acc2[0], 20) if p_acc2[1] == 0 else _fmt2(p_acc2),
        "p_joint_err": frac_to_dec_str(p_joint2[0], 20) if p_joint2[1] == 0 else _fmt2(p_joint2),
        "p_marg_err": frac_to_dec_str(p_marg2[0], 20) if p_marg2[1] == 0 else _fmt2(p_marg2),
        "p_acc_frac": _fmt2(p_acc2),
        "p_joint_frac": _fmt2(p_joint2),
        "p_marg_frac": _fmt2(p_marg2),
    }


def _c2t_4q_unitary_kraus(fmask: int, m3: int) -> List[List[QOmega8]]:
    """Exact 2x2 catalyst operator M_{(f,m3)} : C^2_{q3} -> C^8_{q0,q1,q2} for Gidney-Fowler C2T.

    Returns 8x2 matrix in computational basis |x0,x1,x2> x |x3>, evaluated in exact Q(omega_8).
    Step sequence (P-Thm-4 Lemma 4.2):
      0. Initial |CCZ>_{012} with fault Z^f = (1/(2*rt2)) sum (-1)^{x0 x1 x2 + f.x} |x0,x1,x2>
      1. X_2^{-1/2} = H_2 S_2^dg H_2 on q2
      2. Zero-controlled X_0 X_1 on x2 == 0
      3. CX(2->3) then measure q3 = m3 in Z, then apply S_2^dg iff m3 == 0 (Note: CX(2->3) maps |x2>|x3> to |x2>|x3^x2>,
         measuring q3 = m3 selects x3 = m3 ^ x2, wait: `Sdg_2` iff `m3 == 0` -> T_2^dg from |T>_3!).
      4. CX(0->2) CX(1->2): x2 -> x2 ^ x0 ^ x1.
    """
    rt2_inv = QOmega8.inv_sqrt2()
    one_m_i = QOmega8((Fraction(1, 2), Fraction(0, 1), Fraction(-1, 2), Fraction(0, 1)))
    one_p_i = QOmega8((Fraction(1, 2), Fraction(0, 1), Fraction(1, 2), Fraction(0, 1)))
    sdg = QOmega8.omega(6)
    f0, f1, f2 = fmask & 1, (fmask >> 1) & 1, (fmask >> 2) & 1

    # Columns correspond to input catalyst basis states |b_in = 0> (|T>) and |b_in = 1> (Z|T>)
    mb = _magic_basis_1q()  # mb[x3][b_in]
    cols_out = [[QOmega8.zero(), QOmega8.zero()] for _ in range(8)]

    for b_in in (0, 1):
        # Start on |x0, x1, x2>: amplitude = 1/(2*rt2) * (-1)^{x0 x1 x2 + f.x}
        # Step 1: X_2^{-1/2} on x2
        s1 = [QOmega8.zero() for _ in range(8)]
        norm_ccz = rt2_inv.scale_frac(Fraction(1, 2))
        for b01 in range(4):
            x0, x1 = b01 & 1, (b01 >> 1) & 1
            a0 = norm_ccz if ((f0 * x0) ^ (f1 * x1)) == 0 else -norm_ccz
            a1_base = -norm_ccz if (x0 and x1) else norm_ccz
            a1 = a1_base if f2 == 0 else -a1_base
            if ((f0 * x0) ^ (f1 * x1)) & 1:
                a1 = -a1
            s1[b01] = (a0 * one_m_i) + (a1 * one_p_i)
            s1[b01 | 4] = (a0 * one_p_i) + (a1 * one_m_i)
        # Step 2: x2 == 0 => flip x0, x1
        s2 = list(s1)
        for b01 in range(4):
            s2[b01] = s1[b01 ^ 3]
        # Step 3: CX(2->3) then measure q3 = m3 => post-selected amplitude picks factor mb[m3 ^ x2][b_in],
        # followed by S_2^dg iff m3 == 0 (multiplying x2 == 1 by -i = omega^6)
        s3 = [QOmega8.zero() for _ in range(8)]
        for idx in range(8):
            x2 = (idx >> 2) & 1
            amp = s2[idx] * mb[m3 ^ x2][b_in]
            if m3 == 0 and x2 == 1:
                amp = amp * sdg
            s3[idx] = amp
        # Step 4: CX(0->2) CX(1->2)
        for idx in range(8):
            x0, x1, x2 = idx & 1, (idx >> 1) & 1, (idx >> 2) & 1
            nx2 = x2 ^ x0 ^ x1
            out_idx = x0 | (x1 << 1) | (nx2 << 2)
            cols_out[out_idx][b_in] = s3[idx]

    # Project outputs (q0, q1) into magic basis |a0, a1>_m and catalyst q2 into |a2>_m:
    mb_dag = _mat_dag_q8(mb)
    # 3-qubit magic basis transformation on computational indices 0..7 -> magic indices 0..7
    mag_out = [[QOmega8.zero(), QOmega8.zero()] for _ in range(8)]
    for m_idx in range(8):
        a0, a1, a2 = m_idx & 1, (m_idx >> 1) & 1, (m_idx >> 2) & 1
        for b_in in (0, 1):
            acc = QOmega8.zero()
            for c_idx in range(8):
                x0, x1, x2 = c_idx & 1, (c_idx >> 1) & 1, (c_idx >> 2) & 1
                coeff = mb_dag[a0][x0] * mb_dag[a1][x1] * mb_dag[a2][x2]
                acc = acc + (coeff * cols_out[c_idx][b_in])
            mag_out[m_idx][b_in] = acc
    return mag_out


def audit_c2t_catalytic_lppm(
    ccz_z_probs: Sequence[Any] | None = None,
    *,
    p_ccz_wire: Any = "1/1000",
    seed_err: Any = "1/1000000000000000",
    m_rounds: int = 50,
    v_ccz_eff_qc: Any = "95868/100",  # e.g., Klein ~319.56 qc/TOF * 3 = 958.68 / 3? Using per-CCZ cost
    v_c2t_round_qc: int = 24,
    twirl: str = "I_SX",
) -> Dict[str, Any]:
    """Exact Q(omega_8) Kraus/PTM + M-round acyclic Markov audit of Gidney-Fowler C2T."""
    if twirl not in ("I_SX", "I_Z", "none"):
        raise ValueError(f"Unsupported twirl {twirl!r}")
    p0 = parse_exact_fraction(seed_err)
    if ccz_z_probs is None:
        pw = parse_exact_fraction(p_ccz_wire)
        qw = Fraction(1, 1) - pw
        ccz_probs = [
            pow_frac(pw, f.bit_count()) * pow_frac(qw, 3 - f.bit_count())
            for f in range(8)
        ]
    else:
        if len(ccz_z_probs) != 8:
            raise ValueError("ccz_z_probs must have 8 probabilities for f=0..7")
        ccz_probs = [parse_exact_fraction(x) for x in ccz_z_probs]

    # Compute exact Q(omega_8) m_3-averaged CPTP PTM on catalyst in {|T>, Z|T>} magic basis!
    basis_rhos = [
        [[QOmega8.one(), QOmega8.zero()], [QOmega8.zero(), QOmega8.zero()]],
        [[QOmega8.zero(), QOmega8.one()], [QOmega8.zero(), QOmega8.zero()]],
        [[QOmega8.zero(), QOmega8.zero()], [QOmega8.one(), QOmega8.zero()]],
        [[QOmega8.zero(), QOmega8.zero()], [QOmega8.zero(), QOmega8.one()]],
    ]
    # Note PTM columns = Phi(|e_j><e_k|) summed over Pa_j: simpler: run on {I_m, X_m, Y_m, Z_m} directly!
    paulis_in = [
        [[QOmega8.one(), QOmega8.zero()], [QOmega8.zero(), QOmega8.one()]],
        [[QOmega8.zero(), QOmega8.one()], [QOmega8.one(), QOmega8.zero()]],
        [[QOmega8.zero(), QOmega8.omega(6)], [QOmega8.omega(2), QOmega8.zero()]],
        [[QOmega8.one(), QOmega8.zero()], [QOmega8.zero(), -QOmega8.one()]],
    ]
    # Transform SX and Z into magic basis {|T>, Z|T>}: U_m = M^dag U M
    mb = _magic_basis_1q()
    mb_dag = _mat_dag_q8(mb)
    sx_mag = _mat_mul_q8(mb_dag, _mat_mul_q8(_sx_matrix(), mb))
    z_mag = _mat_mul_q8(mb_dag, _mat_mul_q8(_z_matrix(), mb))

    # Build 2x2 Kraus operators K_{(f, m3, a0, a1)} (rows = a2 in {0,1}, cols = b_in in {0,1})
    kraus_by_f: List[List[List[List[QOmega8]]]] = []
    for f in range(8):
        ks: List[List[List[QOmega8]]] = []
        for m3 in (0, 1):
            mo = _c2t_4q_unitary_kraus(f, m3)
            for a01 in range(4):
                # idx_a = a01 | (a2 << 2)
                ks.append([list(mo[a01]), list(mo[a01 | 4])])
        kraus_by_f.append(ks)

    out_paulis: List[List[List[QOmega8]]] = []
    for pa in paulis_in:
        # Optional pre-round twirl on magic basis operator
        if twirl == "I_SX":
            tw_pa = _mat_scale_q8(_mat_add_q8(pa, _mat_mul_q8(sx_mag, _mat_mul_q8(pa, _mat_dag_q8(sx_mag)))), Fraction(1, 2))
        elif twirl == "I_Z":
            tw_pa = _mat_scale_q8(_mat_add_q8(pa, _mat_mul_q8(z_mag, _mat_mul_q8(pa, _mat_dag_q8(z_mag)))), Fraction(1, 2))
        else:
            tw_pa = pa
        acc_out = [[QOmega8.zero(), QOmega8.zero()], [QOmega8.zero(), QOmega8.zero()]]
        for f in range(8):
            pf_val = ccz_probs[f]
            if pf_val == 0:
                continue
            for km in kraus_by_f[f]:
                term = _mat_mul_q8(km, _mat_mul_q8(tw_pa, _mat_dag_q8(km)))
                acc_out = _mat_add_q8(acc_out, _mat_scale_q8(term, pf_val))
        out_paulis.append(_mat_scale_q8(acc_out, Fraction(1, 2)))  # Wait: trace norm check! Divide half for PTM = 1/2 Tr(P_a Phi(P_b))

    # PTM_{ab} = 1/2 Tr(P_a Phi(P_b)): note `_c2t_4q_unitary_kraus` has total sum K^dag K = I_2 per (f, m3),
    # and averaging over m3 in {0, 1} divides by 2? Wait: in _c2t_4q, m3 measurement probability is 1/2 each, so sum_{a01, m3} K^dag K = I_2 ALREADY!
    # Check trace(Phi(I)): do NOT multiply by 1/2 if sum_{m3, a01} K^dag K == I_2!
    # Let's recompute Phi without extra 1/2, dividing PTM by 2 = dim!
    ptm_cols: List[List[Fraction]] = []
    for pa in paulis_in:
        if twirl == "I_SX":
            tw_pa = _mat_scale_q8(_mat_add_q8(pa, _mat_mul_q8(sx_mag, _mat_mul_q8(pa, _mat_dag_q8(sx_mag)))), Fraction(1, 2))
        elif twirl == "I_Z":
            tw_pa = _mat_scale_q8(_mat_add_q8(pa, _mat_mul_q8(z_mag, _mat_mul_q8(pa, _mat_dag_q8(z_mag)))), Fraction(1, 2))
        else:
            tw_pa = pa
        acc_out = [[QOmega8.zero(), QOmega8.zero()], [QOmega8.zero(), QOmega8.zero()]]
        for f in range(8):
            pf_val = ccz_probs[f]
            if pf_val == 0:
                continue
            for km in kraus_by_f[f]:
                term = _mat_mul_q8(km, _mat_mul_q8(tw_pa, _mat_dag_q8(km)))
                acc_out = _mat_add_q8(acc_out, _mat_scale_q8(term, pf_val))
        ptm_cols.append(acc_out)  # reuse `_ptm_2x2_from_channel` -> needs list[mat] per input Pauli!

    ptm_raw = _ptm_2x2_from_channel(ptm_cols)  # rows = output P_a, cols = input P_b
    ptm = [[frac_div(val, 2) for val in row] for row in ptm_raw]
    # Stationary diagonal population update q_flip = (1 - PTM[3][3]) / 2
    q_flip = frac_div(Fraction(1, 1) - ptm[3][3], 2)
    q_pair_clean_cat = ccz_probs[1] + ccz_probs[2] + ccz_probs[3] + frac_div(
        Fraction(3, 1) * (ccz_probs[4] + ccz_probs[5] + ccz_probs[6] + ccz_probs[7]), 4
    )

    # M-round acyclic Markov rollout
    z_expect = Fraction(1, 1) - 2 * p0
    lam_z = ptm[3][3]
    sum_q_cat = Fraction(0, 1)
    q_cat_cur = p0
    for _ in range(m_rounds):
        sum_q_cat += q_cat_cur
        z_expect = z_expect * lam_z
        q_cat_cur = frac_div(Fraction(1, 1) - z_expect, 2)
    p_block_m = Fraction(m_rounds, 1) * q_pair_clean_cat + sum_q_cat
    # Break-even CCZ cost per TOF/CCZ to match 138.56 qc/T (anc_161T_to_21xT_v924) with v_c2t_round_qc:
    # (V_ccz + v_c2t_round_qc) / 2 < 138.56 => V_ccz < 277.12 - v_c2t_round_qc (= 253.12 or ~226 conservatively)
    target_t_qc = parse_exact_fraction("13856/100")
    max_ccz_break_even_qc = 2 * target_t_qc - Fraction(v_c2t_round_qc, 1)

    v_ccz_f = parse_exact_fraction(v_ccz_eff_qc)
    c2t_cost_per_t = frac_div(v_ccz_f + Fraction(v_c2t_round_qc, 1), 2)
    return {
        "name": "gidney_fowler_c2t",
        "twirl": twirl,
        "m_rounds": m_rounds,
        "ptm_diag": [frac_to_dec_str(ptm[i][i], 16) for i in range(4)],
        "ptm_zz_frac": f"{ptm[3][3].numerator}/{ptm[3][3].denominator}",
        "q_flip": frac_to_dec_str(q_flip, 20),
        "q_flip_frac": f"{q_flip.numerator}/{q_flip.denominator}",
        "stationary_fixed_point": "1/2" if q_flip > 0 else "0",
        "p_pair_clean_cat": frac_to_dec_str(q_pair_clean_cat, 20),
        "q_cat_final": frac_to_dec_str(q_cat_cur, 20),
        "p_block_m_rounds_upper": frac_to_dec_str(p_block_m, 20),
        "c2t_cost_qc_per_t": frac_to_dec_str(c2t_cost_per_t, 4),
        "feeder_breakeven_qc_per_ccz": frac_to_dec_str(max_ccz_break_even_qc, 4),
        "beats_anc_161_138_56": c2t_cost_per_t < target_t_qc and p_block_m <= Fraction(1, 10 ** 13),
    }


def evaluate_individual_t_marginals(
    g1_rows: Sequence[int],
    g0_rows: Sequence[int],
    n: int,
    *,
    p_in: Any = "1/1000",
    name: str = "individual_t_marginals",
) -> Dict[str, Any]:
    """Tier B exact AWillsQuantum forum evaluator: P_marg(i) = (Z(0) - Z(g1[i])) / (2 * Z(0)).

    Compare exact per-output marginal error vs standard block upper bound `q_max = P_block`
    using Gray-code MacWilliams sums over G_0 and G_0 + g_1[i] (feasible for r <= 20).
    """
    pf = parse_exact_fraction(p_in)
    r = len(g0_rows)
    k = len(g1_rows)
    if r > 20:
        raise ValueError(f"Exact MacWilliams individual marginal requires r <= 20, got {r}")

    lam = Fraction(1, 1) - 2 * pf
    pows = [Fraction(1, 1)]
    for _ in range(n):
        pows.append(pows[-1] * lam)

    def _walsh_sum(rows: Sequence[int]) -> Fraction:
        m = len(rows)
        acc = pows[0]
        cur = 0
        for step in range(1, 1 << m):
            lsb = step & -step
            bit_i = lsb.bit_length() - 1
            cur ^= int(rows[bit_i])
            acc += pows[cur.bit_count()]
        return frac_div(acc, 1 << m)

    z0 = _walsh_sum(g0_rows)
    marginals: List[Fraction] = []
    for row in g1_rows:
        z_g = _walsh_sum(list(g0_rows) + [int(row)])
        # Wait: MacWilliams norm factor: if sum over G0 is (1/2^r) sum_{x in G0} lam^{wt(x)} = p_acc,
        # and over span(G0, g_i) is (1/2^{r+1}) sum_{x in G0} (lam^{wt(x)} + lam^{wt(x^g)}) = (Z(0) + Z(g))/2,
        # then P(g_i fails | acc) = (1 - (Z(g)/Z(0))) / 2 = (Z(0) - Z(g)) / (2 Z(0)) where Z(g) = (1/2^r) sum_{x in G0} lam^{wt(x^g)}!
        # Since _walsh_sum(g0 + [g]) == (Z(0) + Z(g)) / 2, we have Z(0) - Z(g) = 2 * (z0 - _walsh_sum(g0+[g])),
        # hence P_marg = (z0 - z_plus) / z0 = 1 - z_plus / z0! Check: if G0 only, z_plus = z0 - P_bad => P_marg = P_bad/z0!
        # Let's double check at k=1! When k=1, P_block = 1 - P_ok / P_acc = (z0 - _walsh_sum(g0 + g1)) / z0.
        # Matches AWillsQuantum (Z(0) - Z(g)) / (2 Z(0)) since Z_AW(g) = sum_{x in G0} lam^{wt(x^g)} = 2^r * (2 z_plus - z0)!
        pm = frac_div(z0 - z_g, z0)
        marginals.append(pm)

    # Also compute full P_block when k + r <= 20
    p_block_exact: Fraction | None = None
    if k + r <= 20:
        z_all = _walsh_sum(list(g0_rows) + list(g1_rows))
        p_block_exact = frac_div(z0 - z_all, z0)

    max_marg = max(marginals) if marginals else Fraction(0, 1)
    min_marg = min(marginals) if marginals else Fraction(0, 1)
    return {
        "name": name,
        "n": n,
        "k": k,
        "r": r,
        "p_in": frac_to_dec_str(pf, 10),
        "p_acc": frac_to_dec_str(z0, 20),
        "p_block_exact": frac_to_dec_str(p_block_exact, 20) if p_block_exact is not None else None,
        "individual_t_marginals": [frac_to_dec_str(m, 20) for m in marginals],
        "max_marginal": frac_to_dec_str(max_marg, 20),
        "min_marginal": frac_to_dec_str(min_marg, 20),
        "block_vs_max_marginal_ratio": frac_to_dec_str(frac_div(p_block_exact, max_marg), 6) if (p_block_exact is not None and max_marg > 0) else None,
    }
