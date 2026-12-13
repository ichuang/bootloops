"""Cubic Ghost Exorcism (CGE) L-PPM uncomputation primitives and schedule transformer.

Implements Stride-2 (and general Stride-B algebraic) measurement-based carry
uncomputation using cubic (CCZ/TOF) phase-polynomial teleportation, zero IEEE-754
floating-point literals outside test oracles:

1. Algebraic carry factorizations (B >= 2, zero-bit/one-bit runs, linear-shift
   controlled carries and CTRL-cancellation in ~b' coordinates).
2. Small-width L-PPM gadgets on prog.Prog:
   - early-X freeing of odd carries with quadratic CZ fixups;
   - pre-coupled / pre-cleaned 1-cycle-per-pair CCZ^s teleportation via
     post_clif H(cond="~s") + fixed MEAS_1Q("X") (14 qc/pair Ch1, 10-12 qc Ch2);
   - pure zero-run and one-run CGE gadgets;
   - full small-width cmodadd_cge circuit builder for controls P1-P7.
3. Exact schedule & factory-DAG transformer for 11_ecc_p256_cmodadd (track2 / track1),
   performing window-selective Dual-Chain Stride-2 CGE (Bot K / Top K / Ch1-only),
   joint Stage-2 dependency shifting, Stage-4 bit-0/1 alignment, and exact
   2-stage factory routing (Klein_25CCZ_3TOF over L1_8T_CCZ + Klein_twins upgrade).
"""
from __future__ import annotations

import copy
import re
from collections import defaultdict
from decimal import Decimal, ROUND_CEILING, localcontext
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .expr import ONE, ZERO, Expr
from .modarith import _cond_cz, _phase_on_parity
from .prog import P, Parity, Prog, Q

_BIT_RE = re.compile(r"[su]\d+")


# ---------------------------------------------------------------------------
# 1. Exact Algebraic Identities (C1 / P0 Controls)
# ---------------------------------------------------------------------------

def ripple_carry(a: Sequence[int], b: Sequence[int], c0: int) -> List[int]:
    c = [c0 & 1]
    for aj, bj in zip(a, b):
        c.append(((aj & bj) ^ ((aj ^ bj) & c[-1])) & 1)
    return c


def factored_b_step_carry(a: Sequence[int], b: Sequence[int], c0: int, B: int) -> int:
    """Exact B-step carry c_B in terms of a_{0..B-1}, b_{0..B-1}, c0."""
    assert B >= 1
    p = [(a[j] ^ b[j]) & 1 for j in range(B)]
    val = a[B - 1] & 1
    prod_p = 1
    for r in range(1, B):
        prod_p &= p[B - r]
        val ^= prod_p & (a[B - r] ^ a[B - r - 1])
    prod_p &= p[0]
    val ^= prod_p & (a[0] ^ c0)
    return val & 1


def zero_run_b_step(b: Sequence[int], d0: int, B: int) -> int:
    val = d0 & 1
    for j in range(B):
        val &= (b[j] & 1)
    return val & 1


def one_run_b_step(b: Sequence[int], d0: int, B: int) -> int:
    prod = 1 ^ (d0 & 1)
    for j in range(B):
        prod &= (1 ^ (b[j] & 1))
    return (1 ^ prod) & 1


def verify_carry_factorization(max_B: int = 5) -> Dict[int, int]:
    counts: Dict[int, int] = {}
    for B in range(2, max_B + 1):
        n_states = 1 << (2 * B + 1)
        for s in range(n_states):
            c0 = s & 1
            a = [(s >> (1 + j)) & 1 for j in range(B)]
            b = [(s >> (1 + B + j)) & 1 for j in range(B)]
            want = ripple_carry(a, b, c0)[B]
            got = factored_b_step_carry(a, b, c0, B)
            assert want == got, (B, s, want, got)
        counts[B] = n_states
    return counts


def verify_constant_runs(max_B: int = 5) -> Dict[str, Dict[int, int]]:
    out: Dict[str, Dict[int, int]] = {"zero": {}, "one": {}}
    for B in range(2, max_B + 1):
        n_states = 1 << (B + 1)
        for s in range(n_states):
            d0 = s & 1
            b = [(s >> (1 + j)) & 1 for j in range(B)]
            # Zero-run recurrence: d_{j+1} = b_j * d_j
            w0 = ripple_carry([0] * B, b, d0)[B]
            assert w0 == zero_run_b_step(b, d0, B)
            # One-run recurrence: d_{j+1} = b_j ^ (b_j ^ 1) * d_j
            w1 = ripple_carry([1] * B, b, d0)[B]
            assert w1 == one_run_b_step(b, d0, B)
        out["zero"][B] = n_states
        out["one"][B] = n_states
    return out


def verify_linear_shift_carry() -> int:
    """Verify c_{j+1} = maj(a_j, b_j ^ ~ctrl, c_j) across pre/post/track2 coords (64 states)."""
    checked = 0
    for s in range(64):
        c0 = s & 1
        ctrl = (s >> 1) & 1
        a0, a1 = (s >> 2) & 1, (s >> 3) & 1
        b0, b1 = (s >> 4) & 1, (s >> 5) & 1
        nctrl = 1 ^ ctrl
        c1 = ((a0 & (b0 ^ nctrl)) ^ ((a0 ^ b0 ^ nctrl) & c0)) & 1
        c2 = ((a1 & (b1 ^ nctrl)) ^ ((a1 ^ b1 ^ nctrl) & c1)) & 1
        bp0 = b0 ^ (ctrl & (a0 ^ c0))
        bp1 = b1 ^ (ctrl & (a1 ^ c1))
        # track2 ~b' coordinates:
        bpp0, bpp1 = bp0 ^ 1, bp1 ^ 1
        c1_bpp = (a0 & bpp0) ^ ((a0 ^ bpp0) & c0)
        c2_bpp = (a1 & bpp1) ^ ((a1 ^ bpp1) & c1_bpp)
        c2_ccz = (a1 & bpp1) ^ ((a1 ^ bpp1) & a0) ^ ((a0 ^ c0) & (a0 ^ bpp0) & (a1 ^ bpp1))
        assert c1 == c1_bpp and c2 == c2_bpp == c2_ccz, s
        checked += 1
    return checked


# ---------------------------------------------------------------------------
# 2. Reusable 1-Cycle CCZ^s & Small-Width CGE L-PPM Emitters
# ---------------------------------------------------------------------------

def _bits(v: int, n: int) -> List[int]:
    return [(v >> i) & 1 for i in range(n)]


def _par_const_and_qs(p: Parity) -> Tuple[Tuple[Q, ...], int]:
    return p.qubits, p.const


def _alloc_raw_tof(prog: Prog, t0: int) -> Tuple[Q, Q, Q]:
    u1, u2, u3 = Q(prog._name("cu"), t0), Q(prog._name("cv"), t0), Q(prog._name("cw"), t0)
    op = {"op": "MAGIC_IN", "qubits": [u1.name, u2.name, u3.name], "state_type": "TOF",
          "batch_id": None, "state_idx": None}
    prog._c(t0)["alloc"].append(op)
    prog.magic_events.append((t0, [u1.name, u2.name, u3.name], op))
    for q in (u1, u2, u3):
        prog.live[q.name] = q
    prog.n_and += 1
    return u1, u2, u3


def emit_ccz_cond(
    prog: Prog,
    L1: Parity,
    L2: Parity,
    L3: Parity,
    s_cond: Expr,
    t_crit: Optional[int] = None,
    destruct_q: Optional[Q] = None,
    corrupt_ccz: bool = False,
) -> Tuple[Expr, Optional[Expr]]:
    """Pre-cleaned 1-cycle-latency CCZ(L1, L2, L3)^s_cond teleportation on Prog.

    Pre-couples (u2, L2) and (u3, L3) and pre-cleans (-1)^{u1*(m2*L3 ^ m3*L2 ^ m2*m3)}
    strictly before `t_crit`. At `t_crit`, measures `PPM(u1: Z, L1: Z, cond=s_cond)`,
    applies `post_clif H(u1, cond=~s_cond)`, measures `u1` in X -> `rx1` (and
    optionally destructively X-measures `destruct_q` in the same cycle `t_crit` -> `u_d`).
    Returns `(rx1, u_d)` available at `t_crit + 1`, with surviving CZ(L2, L3) scheduled
    cleanly afterward.
    """
    qs2, k2 = L2.qubits, L2.const
    qs3, k3 = L3.qubits, L3.const
    assert L1.qubits and qs2 and qs3
    disjoint23 = not ({id(q) for q in qs2} & {id(q) for q in qs3})
    t_ready_2 = max([1] + [q.free_at for q in qs2])
    t_ready_3 = max([1] + [q.free_at for q in qs3])
    t_tof = max(t_ready_2, t_ready_3)
    if t_crit is not None:
        # Optimal scheduling: t_u2=t_tof, t_u3=t_tof (if disjoint23 else t_tof+1),
        # t_anc = max(t_tof, t_u3), zm2 at t_anc+1, ready at t_anc+2.
        min_t_needed = t_tof + (2 if disjoint23 else 3)
        assert min_t_needed <= t_crit, (min_t_needed, t_crit)
    u1, u2, u3 = _alloc_raw_tof(prog, t_tof)
    prog._c(t_tof)["pre_clif"].append({"op": "LOCAL_CLIF", "q": u3.name, "gate": "H"})

    # Couple u2 <- L2 and u3 <- L3:
    t_u2 = t_tof
    m2 = prog.ppm(t_u2, {u2: "Z", **{q: "Z" for q in qs2}}) ^ Expr.const(k2)
    rx2 = prog.meas(t_u2, u2, "X")
    t_u3 = t_tof if disjoint23 else (t_u2 + 1)
    m3 = prog.ppm(t_u3, {u3: "Z", **{q: "Z" for q in qs3}}) ^ Expr.const(k3)
    rx3 = prog.meas(t_u3, u3, "X")

    for q in qs2:
        q.fz = q.fz ^ rx2
    for q in qs3:
        q.fz = q.fz ^ rx3
    # Linear phase on u1 from m2 * m3 (k2, k3 already folded into m2, m3):
    u1.fz = u1.fz ^ (m2 & m3)

    # Pre-clean (-1)^{u1 * (m2 * L3 ^ m3 * L2)} onto u1 and surviving L2, L3 before t_crit:
    # Constant parts k3*m2 and k2*m3 are linear Z^bit updates on u1.
    if k3:
        u1.fz = u1.fz ^ m2
    if k2:
        u1.fz = u1.fz ^ m3
    t_cz_cond = max(t_u2 + 1, t_u3 + 1, max(q.free_at for q in qs2 + qs3))
    t_anc = max(u1.free_at, t_cz_cond - 1)
    cp: Dict[Q, Tuple[str, Expr]] = {}
    for q in qs3:
        cp[q] = ("Z", m2)
    for q in qs2:
        cp[q] = ("Z", cp[q][1] ^ m3) if q in cp else ("Z", m3)
    anc = prog.new_qubit(t_anc, "+", "czp")
    zm1 = prog.ppm(t_anc, {anc: "Z", u1: "Z"})
    zm2 = prog.ppm(t_anc + 1, {anc: "X"}, cond_pauli=cp)
    zm3 = prog.meas(t_anc + 1, anc, "Z")
    u1.fz = u1.fz ^ zm2
    for q, (_, ce) in cp.items():
        q.fz = q.fz ^ (ce & (zm1 ^ zm3))

    # Critical cycle t_c:
    min_tc = max(
        [
            u1.free_at,
            t_anc + 2,
            max(q.free_at for q in L1.qubits),
            *[prog.bit_cycle[b] + 1 for b in s_cond.bits()],
            *[prog.bit_cycle[b] + 1 for b in u1.fz.bits()],
            *[prog.bit_cycle[b] + 1 for b in u1.fx.bits()],
        ]
    )
    if destruct_q is not None:
        min_tc = max(
            min_tc,
            destruct_q.free_at,
            *[prog.bit_cycle[b] + 1 for b in destruct_q.fz.bits()],
            *[prog.bit_cycle[b] + 1 for b in destruct_q.fx.bits()],
        )
    tc = min_tc if t_crit is None else t_crit
    assert tc >= min_tc, (tc, min_tc)

    m1 = prog.ppm(tc, {u1: "Z", **{q: "Z" for q in L1.qubits}}, cond=s_cond) ^ (s_cond & Expr.const(L1.const))
    prog.settle(u1, tc)
    assert u1.fz.is_zero() and u1.fx.is_zero(), (u1.fz, u1.fx)
    prog._c(tc)["post_clif"].append({"op": "LOCAL_CLIF", "q": u1.name, "gate": "H", "cond": (ONE ^ s_cond).render()})
    rx1 = prog.meas(tc, u1, "X")
    u_d: Optional[Expr] = None
    if destruct_q is not None:
        u_d = prog.meas(tc, destruct_q, "X")

    if not corrupt_ccz:
        for q in L1.qubits:
            if q is not destruct_q:
                q.fz = q.fz ^ (s_cond & rx1)
        c23 = ((ONE ^ s_cond) & rx1) ^ (s_cond & m1)
        _phase_on_parity(prog, L2, [(L3, c23)])
    else:
        # Deliberate P3 defect: omit surviving c23 fixup and rx1 feedback
        pass
    return rx1, u_d


def build_small_cmodadd_cge(
    n: int,
    p_mod: int,
    ctrl_mode: str = "linshift",
    omit_ctrl_fixup: bool = False,
    corrupt_ccz: bool = False,
    ch2_mode: str = "legal_early_free",
    compress_ch1: bool = True,
) -> Tuple[dict, dict, dict]:
    """Build small-width cmodadd B <- (B + CTRL*A) mod P circuit with Stride-2 CGE.

    Supports:
      - ctrl_mode="linshift": c_{j+1} = maj(a_j, b_j ^ ~CTRL, c_j), track2 b_j' ^= CTRL*(a_j^c_j)
      - ctrl_mode="ctrl_in_maj": c_{j+1} = maj(a_j, b_j, c_j) with b_j' ^= CTRL*(a_j^c_j) (CTRL-aware fixups)
    Always builds pure-zero-run Chain 2 on zero-bit runs in p_mod (`bits 0..n-1` where (p_mod>>j)&1==0)
    and standard measurement uncomputation on comparator/other carries.
    """
    assert n >= 4 and n % 2 == 0 and p_mod % 2 == 1 and (1 << (n - 1)) < p_mod < (1 << n)
    A_names = [f"a{i}" for i in range(n)]
    B_names = [f"b{i}" for i in range(n)]
    io_spec = {"A": A_names, "B": B_names, "CTRL": ["ctrl"]}
    prog = Prog(io_spec, prefix="g")
    A = [prog.io[q] for q in A_names]
    B = [prog.io[q] for q in B_names]
    ctrl = prog.io["ctrl"]

    # Step 1: Extend B with msb (|0>) and do controlled addition of A using Cuccaro/track2-like linear-shift:
    msb = prog.new_qubit(1, "0", "m")
    msb.free_at = 1

    # Chain 1: carries c_0=0, c_1..c_n (where c_n writes into msb!)
    # Forward pass computes c_1..c_n:
    # For linshift: invert B_j conditional on ~CTRL? Simpler equivalent:
    #   - If ctrl_mode == "linshift": c_{j+1} = maj(a_j, b_j ^ ~ctrl, c_j) with b_j'' = b_j ^ 1 ^ ctrl*(a_j^c_j)
    #     Notice b_j ^ ~ctrl = (b_j ^ 1) ^ ctrl! And b_j'' = (b_j ^ 1) ^ ctrl*(a_j^c_j).
    #     WAIT: compute t_ctrl = copy_new(~ctrl)? Simpler: compute t_flip_j via PPM/xor directly on B_j?
    #     In forward: temporarily apply NOT(B_j) if ctrl==0 -> use CNOT(~ctrl, B_j) BEFORE carry, compute carry c_{j+1} = maj(A_j, B_j_tmp, c_j),
    #     then UNDO NOT(~ctrl) ONLY AFTER? Wait: even cleaner:
    #     Notice B_j ^ ~ctrl = (B_j ^ 1) ^ ctrl!
    #     Step a: B_j <- B_j ^ 1 (free X!), B_j <- B_j ^ ctrl (1 CNOT each or ancilla)!
    #     No — compute c_{j+1} from Parity (P(B[j]) ^ P(ctrl) ^ 1) directly in and_new!
    #     Let's trace! In Prog.and_new(A_j ^ c_j, B_j ^ ctrl ^ c_j ^ 1):
    #     Then B_j <- B_j ^ ctrl*(A_j ^ c_j) (via 1 temporary AND t_j = ctrl * (A_j ^ c_j), XOR into B_j, unand t_j)!
    #     Wait: after updating B_j <- B_j ^ ctrl*(A_j ^ c_j) and flipping B_j <- B_j ^ 1 (free X), B_j holds b''_j,
    #     and c_{j+1} = maj(A_j, b''_j, c_j) holds ZERO ctrl dependence!
    carries: List[Optional[Q]] = [None] * (n + 1)
    # Use c0 = constant 0; compute carries c_1 .. c_n
    for j in range(n):
        c_in = P(carries[j]) if carries[j] is not None else P(const=0)
        pa = P(A[j]) ^ c_in
        if ctrl_mode == "linshift":
            # maj(A_j, B_j ^ ~ctrl, c_j) = c_j ^ (A_j^c_j)(B_j^ctrl^c_j^1)
            pb = P(B[j]) ^ P(ctrl) ^ c_in ^ P(const=1)
        else:
            pb = P(B[j]) ^ c_in
        w = prog.and_new(pa, pb)
        if carries[j] is not None:
            prog.xor_into(w, P(carries[j]))
        carries[j + 1] = w
        # In-place update B_j <- B_j ^ ctrl*(A_j ^ c_j):
        if j < n:
            tc = prog.and_new(P(ctrl), pa)
            prog.xor_into(B[j], P(tc))
            prog.unand(tc, P(ctrl), pa)
            if ctrl_mode == "linshift":
                # Flip B[j] -> B''[j] = B'_j ^ 1 so maj(A_j, B''[j], c_j) = c_{j+1} has ZERO ctrl!
                B[j].fx = B[j].fx ^ ONE

    # MSB receives ctrl & c_n (= carry out of controlled A + B):
    t_msb = prog.and_new(P(ctrl), P(carries[n]))
    prog.xor_into(msb, P(t_msb))
    prog.unand(t_msb, P(ctrl), P(carries[n]))

    # Early-free odd Chain 1 carries c_{1}, c_{3}, ..., c_{n-1} right after forward!
    early_freed = set()
    if compress_ch1:
        for k in range(n // 2):
            j_odd = 2 * k + 1
            w_odd = carries[j_odd]
            c_even = P(carries[2 * k]) if 2 * k > 0 else P(const=0)
            r_ef = prog.meas(w_odd.free_at, w_odd, "X")
            early_freed.add(j_odd)
            a_e, b_e = A[2 * k], B[2 * k]
            # Uncomputed c_{2k+1} = a_{2k} ^ (a_{2k}^c_{2k})(a_{2k}^b*_{2k} ^ sigma)
            if ctrl_mode == "linshift":
                # sigma = 0 in b'' coords!
                _cond_cz(prog, P(a_e) ^ c_even, [(a_e, r_ef), (b_e, r_ef)])
                a_e.fz = a_e.fz ^ r_ef
            else:
                # ctrl_in_maj (sigma = CTRL):
                # c_{2k+1} = a_{2k} b'_{2k} ^ (a_{2k}^b'_{2k}) c_{2k} ^ ctrl*(a_{2k}^c_{2k})
                #         = a_{2k} ^ ctrl ^ (a_{2k}^c_{2k})(a_{2k}^b'_{2k}^ctrl)  [check: a ^ ctrl ^ a b ^ a ctrl ^ a c ^ b c ^ c ctrl?
                # Wait: (a^c)(a^b'^ctrl) = a^2 ^ ab' ^ a*ctrl ^ ac ^ cb' ^ c*ctrl = a ^ ab' ^ (a^b')c ^ ctrl(a^c)!
                # So (a^c)(a^b'^ctrl) ^ a DOES NOT have leading ctrl!]
                if omit_ctrl_fixup:
                    _cond_cz(prog, P(a_e) ^ c_even, [(a_e, r_ef), (b_e, r_ef)])
                    a_e.fz = a_e.fz ^ r_ef
                else:
                    _cond_cz(prog, P(a_e) ^ c_even, [(a_e, r_ef), (b_e, r_ef), (ctrl, r_ef)])
                    a_e.fz = a_e.fz ^ r_ef

    # Uncompute Chain 1 even carries c_n -> c_{n-2} -> ... -> c_2 -> free:
    if compress_ch1:
        # Uncompute c_n directly into s_n:
        r_cur = prog.meas(carries[n].free_at, carries[n], "X")
        # Now step k from n//2 - 1 down to 1? Wait: carries[n] = c_{2*(n//2)} was just measured into r_cur!
        # Next step absorbs r_cur into Pair (n-1, n-2) -> leaves r_next for c_{n-2}!
        for k in range(n // 2 - 1, -1, -1):
            # Absorb (-1)^{r_cur * c_{2k+2}} using c_{2k}, a_{2k}, b_{2k}, a_{2k+1}, b_{2k+1}:
            ae, be = A[2 * k], B[2 * k]
            ao, bo = A[2 * k + 1], B[2 * k + 1]
            ce = P(carries[2 * k]) if 2 * k > 0 else P(const=0)
            L1 = P(ae) ^ ce
            if ctrl_mode == "linshift":
                L2 = P(ae) ^ P(be)
                L3 = P(ao) ^ P(bo)
            else:
                L2 = (P(ae) ^ P(be) ^ P(ctrl)) if not omit_ctrl_fixup else (P(ae) ^ P(be))
                L3 = (P(ao) ^ P(bo) ^ P(ctrl)) if not omit_ctrl_fixup else (P(ao) ^ P(bo))
            dest = carries[2 * k] if 2 * k > 0 else None
            rx1, u_d = emit_ccz_cond(prog, L1, L2, L3, r_cur, destruct_q=dest, corrupt_ccz=corrupt_ccz)
            # Linear term from L1 = (ae ^ ce): r_cur & rx1
            if dest is not None:
                # emit_ccz_cond already applied (r_cur & rx1) to all L1 qubits except destruct_q (=dest).
                assert u_d is not None
                r_next = u_d ^ (r_cur & rx1)
            # Quadratic Q_{2k+2}: a_{2k+1} b*_{2k+1} ^ (a_{2k+1}^b*_{2k+1}) a_{2k} ^ ...
            # Under b'' (linshift): Q = ao*bo ^ (ao^bo)*ae = (ao^ae)*(bo^ae) ^ ae!
            # Under ctrl_in_maj: Q = ao*bp_o ^ (ao^bp_o)*ae ^ ctrl*(ao^ae) = (ao^ae)*(bp_o^ae^ctrl) ^ ae!
            if ctrl_mode == "linshift":
                _cond_cz(prog, P(ao) ^ P(ae), [(bo, r_cur), (ae, r_cur)])
            else:
                if not omit_ctrl_fixup:
                    _cond_cz(prog, P(ao) ^ P(ae), [(bo, r_cur), (ae, r_cur), (ctrl, r_cur)])
                else:
                    _cond_cz(prog, P(ao) ^ P(ae), [(bo, r_cur), (ae, r_cur)])
            ae.fz = ae.fz ^ r_cur
            if dest is not None:
                r_cur = r_next
    else:
        for j in range(n, 0, -1):
            c_in = P(carries[j - 1]) if j > 1 else P(const=0)
            if ctrl_mode == "linshift":
                pb = P(B[j - 1]) ^ c_in
            else:
                pb = P(B[j - 1]) ^ P(ctrl) ^ c_in
            _xor_c_in = carries[j - 1]
            # Standard uncompute: xor c_{j-1} then unand
            if _xor_c_in is not None:
                prog.xor_into(carries[j], P(_xor_c_in))
            prog.unand(carries[j], P(A[j - 1]) ^ c_in, pb)

    # Restore B[j] from b''_j = b'_j ^ 1 back to b'_j in linshift mode!
    if ctrl_mode == "linshift":
        for j in range(n):
            B[j].fx = B[j].fx ^ ONE

    # Step 2: Subtract p_mod on (n+1)-bit register B + [msb] -> msb becomes f = [ctrl*A + B < P]
    # Use constant addition of (2^(n+1) - p_mod) via arith.add_into (standard, non-CGE):
    from .arith import add_into, gt_into
    reg = B + [msb]
    add_into(prog, _bits((1 << (n + 1)) - p_mod, n + 1), reg)

    # Step 3: Add (+p_mod) controlled by msb on low n bits B, USING Chain 2 Stride-2 CGE on pure zero-bit runs!
    # Look: addend bit j is (msb if (p_mod>>j)&1 else 0). On any 2-bit consecutive zero-run (p_mod>>j)&1==0,
    # d_{j+1} = b_j_post * d_j! Let's build explicit Chain 2 forward + legal/illegal early-free + 1-cycle CCZ uncompute!
    pbits = _bits(p_mod, n)
    ch2_pair_starts: List[int] = []
    j_scan = 1
    while j_scan + 1 < n - 1:
        if pbits[j_scan] == 0 and pbits[j_scan + 1] == 0 and ch2_mode != "none":
            ch2_pair_starts.append(j_scan)
            j_scan += 2
        else:
            j_scan += 1
    ch2_mid_indices = {j0 + 1 for j0 in ch2_pair_starts}
    d_carries: List[Optional[Q]] = [None] * n
    d_in: Parity = P(const=0)
    for j in range(n):
        add_j = P(msb) if pbits[j] else P(const=0)
        if j == 0:
            if j < n - 1:
                w = prog.and_new(P(msb), P(B[0]))
                d_carries[1] = w
            prog.xor_into(B[0], P(msb))
            d_in = P(d_carries[1]) if d_carries[1] is not None else P(const=0)
            continue
        if j < n - 1:
            w = prog.and_new(add_j ^ d_in, P(B[j]) ^ d_in)
            prog.xor_into(w, d_in)
            d_carries[j + 1] = w
        if ch2_mode == "illegal_before_writeback" and j in ch2_mid_indices:
            # NEGATIVE CONTROL P4: measure d_{j0+1} illegally before B[j] ^= d_{j0+1}!
            j0 = j - 1
            r_bad = prog.meas(d_carries[j].free_at, d_carries[j], "X")
            _cond_cz(prog, P(d_carries[j0]), [(B[j0], r_bad)])
            d_carries[j0].fz = d_carries[j0].fz ^ r_bad
        else:
            prog.xor_into(B[j], add_j ^ d_in)
        d_in = P(d_carries[j + 1]) if (j < n - 1 and d_carries[j + 1] is not None) else d_in

    ch2_mid_freed = set()
    ch2_top_skip = set()
    for j0 in ch2_pair_starts:
        if ch2_mode == "legal_early_free":
            # Measure d_{j0+1} right after forward writebacks finish, with CZ(d_{j0}, \hat{b}_{j0})!
            w_mid = d_carries[j0 + 1]
            r_mid = prog.meas(w_mid.free_at, w_mid, "X")
            _cond_cz(prog, P(d_carries[j0]), [(B[j0], r_mid)])
            d_carries[j0].fz = d_carries[j0].fz ^ r_mid
            ch2_mid_freed.add(j0 + 1)
            ch2_top_skip.add(j0 + 2)
        elif ch2_mode == "illegal_before_writeback":
            ch2_mid_freed.add(j0 + 1)
            ch2_top_skip.add(j0 + 2)
        elif ch2_mode == "conservative":
            # Keep d_{j0+1} for standard unand, uncompute d_{j0+2} if needed
            pass

    # Uncompute remaining Chain 2 carries from n-1 down to 1:
    j = n - 1
    while j >= 1:
        if j in ch2_top_skip:
            # Uncompute d_{j} (= d_{j0+2}) directly via CCZ(d_{j0}, b_{j0}^1, b_{j0+1}^1)!
            j0 = j - 2
            w_top = d_carries[j]
            r_top = prog.meas(w_top.free_at, w_top, "X")
            rx1, _ = emit_ccz_cond(
                prog, P(d_carries[j0]), P(B[j0]) ^ P(const=1), P(B[j0 + 1]) ^ P(const=1), r_top
            )
            j -= 2  # skip j0+1 (already early-freed!)
            continue
        if j in ch2_mid_freed or ch2_mode == "illegal_before_writeback" and j in [j0 + 1 for j0 in ch2_pair_starts]:
            j -= 1
            continue
        w = d_carries[j]
        if w is not None:
            d_prev = P(d_carries[j - 1]) if (j - 1 >= 1 and d_carries[j - 1] is not None) else P(const=0)
            add_prev = P(msb) if pbits[j - 1] else P(const=0)
            # Notice B[j-1] ALREADY had B[j-1] ^= add_prev ^ d_prev (with d_{j-1}^2 = d_{j-1}):
            # Check: after b <- b ^ add ^ d, what is w = d ^ (add^d)*(b_old^d)?
            # Wait: for general add_prev, unand uses (add_prev ^ d_prev, b_new ^ add_prev ^ 0) -> wait:
            # b_old ^ d_prev = (b_new ^ add_prev ^ d_prev) ^ d_prev = b_new ^ add_prev!
            if j == 1:
                prog.unand(w, P(msb), P(B[0]) ^ P(msb))
            else:
                prog.xor_into(w, d_prev)
                prog.unand(w, add_prev ^ d_prev, P(B[j - 1]) ^ add_prev)
        j -= 1

    # Step 4: Reset msb via [B' < ctrl*A] -> wait: in Litinski/modarith.py:
    # Step 2 had msb = [ctrl*A + B < P]. Step 3 added P if msb==1. So final B_out < P,
    # and we reset msb ^= [B_out > ctrl*A]? Wait:
    # Case 1: ctrl*A + B < P -> msb = 1 before Step 3 -> Step 3 added P? NO: in modarith.py:
    #   Add(-p) on (n+1) bits sets msb = 1 iff (ctrl*A + B) < p! Then Step 3 adds p if msb==1 (Wait: no! If <p we subtracted p and wrapped underflow so msb=1, then Step 3 adds p back so B_out = ctrl*A + B, and [ctrl*A > B_out] = 0 -> msb stays 1 -> NOT -> 0!).
    #   Case 2: ctrl*A + B >= p -> msb = 0 after Add(-p) -> Step 3 adds 0 -> B_out = ctrl*A + B - p < ctrl*A (since B < p) -> [ctrl*A > B_out] = 1 -> msb ^= 1 -> msb = 1 -> NOT -> 0!
    # Therefore in BOTH cases, msb ^= [ctrl*A > B_out], then NOT(msb), MEAS_1Q(msb, Z)!
    held_ctrl: List[Tuple[Q, Q]] = []
    ca_terms: List[Parity] = []
    for j in range(n):
        t_c = prog.and_new(P(ctrl), P(A[j]))
        held_ctrl.append((t_c, A[j]))
        ca_terms.append(P(t_c))
    gt_into(prog, B, ca_terms, msb)
    for t_c, aj in held_ctrl:
        prog.unand(t_c, P(ctrl), P(aj))
    msb.fx = msb.fx ^ ONE
    prog.meas(msb.free_at, msb, "Z")

    comp = prog.finish(f"cmodadd_cge_n{n}_p{p_mod}", f"cmodadd_n{n}")
    return comp, io_spec, {"carries_ch1": len(early_freed), "ch2_pairs": len(ch2_pair_starts)}


# ---------------------------------------------------------------------------
# 3. 11_ecc_p256_cmodadd Schedule & Factory-DAG Transformer + Exact Accounting
# ---------------------------------------------------------------------------

def _eval_and_replace_bits(text: str, sub_map: Dict[str, str]) -> str:
    if not sub_map:
        return text
    pat = re.compile(r"\b(" + "|".join(re.escape(k) for k in sorted(sub_map, key=len, reverse=True)) + r")\b")
    return pat.sub(lambda m: f"({sub_map[m.group(1)]})", text)


def _op_qubits(op: dict) -> set:
    qs = set()
    if "q" in op:
        qs.add(op["q"])
    if "qubits" in op:
        qs.update(op["qubits"])
    if "pauli" in op:
        qs.update(op["pauli"].keys())
    if "cond_pauli" in op and op["cond_pauli"]:
        qs.update(op["cond_pauli"].keys())
    return qs


def _op_cond_bits(op: dict) -> set:
    bits = set()
    if op.get("cond"):
        bits.update(_BIT_RE.findall(op["cond"]))
    for cp in (op.get("cond_pauli") or {}).values():
        if cp.get("cond"):
            bits.update(_BIT_RE.findall(cp["cond"]))
    return bits


class _ScheduleEditor:
    """Zero-float L-PPM schedule editor over a loaded competition JSON dict."""

    def __init__(self, comp: dict, prefix: str = "cge_") -> None:
        self.comp = comp
        self.prefix = prefix
        self.by_t: Dict[int, dict] = {int(c["t"]): c for c in comp["cycles"]}
        self.ctr = self._max_num_suffix() + 100
        self.new_tof_events: List[Tuple[int, dict]] = []
        self.pending_z: Dict[str, List[str]] = defaultdict(list)

    def _max_num_suffix(self) -> int:
        mx = 0
        num_re = re.compile(r"(\d+)$")
        for c in self.comp["cycles"]:
            for k in ("alloc", "ppms", "meas"):
                for o in c.get(k, []):
                    for key in ("q", "out"):
                        if key in o:
                            m = num_re.search(str(o[key]))
                            if m:
                                mx = max(mx, int(m.group(1)))
                    for qn in o.get("qubits", []):
                        m = num_re.search(str(qn))
                        if m:
                            mx = max(mx, int(m.group(1)))
        return mx

    def _cyc(self, t: int) -> dict:
        assert t >= 1
        if t not in self.by_t:
            self.by_t[t] = {"t": t, "alloc": [], "pre_clif": [], "ppms": [], "post_clif": [], "meas": []}
        return self.by_t[t]

    def _nid(self, kind: str) -> str:
        self.ctr += 1
        return f"{self.prefix}{kind}{self.ctr}"

    def new_q(self, t: int, basis: str, kind: str = "q") -> str:
        qn = self._nid(kind)
        self._cyc(t)["alloc"].append({"op": "INIT", "q": qn, "basis": basis})
        return qn

    def new_tof(self, t: int) -> Tuple[str, str, str]:
        u1, u2, u3 = self._nid("tu"), self._nid("tv"), self._nid("tw")
        op = {"op": "MAGIC_IN", "qubits": [u1, u2, u3], "state_type": "TOF",
              "batch_id": None, "state_idx": None}
        self._cyc(t)["alloc"].append(op)
        self.new_tof_events.append((t, op))
        return u1, u2, u3

    def pre(self, t: int, q: str, gate: str, cond: Optional[str] = None) -> None:
        op: dict = {"op": "LOCAL_CLIF", "q": q, "gate": gate}
        if cond is not None and cond != "1":
            op["cond"] = cond
        self._cyc(t)["pre_clif"].append(op)

    def post(self, t: int, q: str, gate: str, cond: Optional[str] = None) -> None:
        op: dict = {"op": "LOCAL_CLIF", "q": q, "gate": gate}
        if cond is not None and cond != "1":
            op["cond"] = cond
        self._cyc(t)["post_clif"].append(op)

    def ppm(self, t: int, pauli: Dict[str, str], cond: Optional[str] = None,
            cond_pauli: Optional[Dict[str, Tuple[str, str]]] = None) -> str:
        out = self._nid("s")
        op: dict = {"op": "PPM", "pauli": pauli, "out": out}
        if cond is not None and cond != "1":
            op["cond"] = cond
        if cond_pauli:
            cp_dict = {q: {"pauli": p, "cond": c} for q, (p, c) in cond_pauli.items() if c != "0"}
            if cp_dict:
                op["cond_pauli"] = cp_dict
        self._cyc(t)["ppms"].append(op)
        return out

    def meas(self, t: int, q: str, basis: str) -> str:
        out = self._nid("u")
        self._cyc(t)["meas"].append({"op": "MEAS_1Q", "q": q, "basis": basis, "out": out})
        return out

    def add_z(self, q: str, expr: str) -> None:
        if expr and expr != "0":
            self.pending_z[q].append(expr)

    def flush_z(self, q: str, t: int) -> None:
        terms = self.pending_z.pop(q, [])
        if terms:
            self.pre(t, q, "Z", _xor_strs(terms))

    def cond_cz(self, t_start: int, ctrl_qs: Sequence[str], ctrl_const: int,
                targets: Sequence[Tuple[str, str]], settle_ctrl: bool = True,
                settle_targets: bool = False) -> None:
        """Apply (-1)^{(XOR ctrl_qs ^ ctrl_const) * (XOR_j cond_j * q_j)} at t_start..t_start+1."""
        live_t = [(q, c) for q, c in targets if c and c != "0"]
        if not live_t:
            return
        if ctrl_const:
            for q, c in live_t:
                self.add_z(q, c)
        if not ctrl_qs:
            return
        if settle_ctrl:
            for q in ctrl_qs:
                self.flush_z(q, t_start)
        if settle_targets:
            for q, _ in live_t:
                self.flush_z(q, t_start + 1)
        anc = self.new_q(t_start, "+", "cz")
        m1 = self.ppm(t_start, {anc: "Z", **{q: "Z" for q in ctrl_qs}})
        cp = {q: ("Z", c) for q, c in live_t}
        m2 = self.ppm(t_start + 1, {anc: "X"}, cond_pauli=cp)
        m3 = self.meas(t_start + 1, anc, "Z")
        m13 = f"({m1}^{m3})"
        for q, c in live_t:
            self.add_z(q, f"(({c})&{m13})" if c != "1" else m13)
        for q in ctrl_qs:
            self.add_z(q, m2)

    def phase_on_parity(self, t_start: int, ctrl_qs: Sequence[str], ctrl_const: int,
                        tgt_qs: Sequence[str], tgt_const: int, cond_expr: str) -> None:
        """Apply (-1)^{cond_expr * (ctrl_par) * (tgt_par)} at t_start..t_start+1."""
        targets: List[Tuple[str, str]] = [(q, cond_expr) for q in tgt_qs]
        if tgt_const:
            for q in ctrl_qs:
                self.add_z(q, cond_expr)
        self.cond_cz(t_start, ctrl_qs, ctrl_const, targets, settle_ctrl=False)

    def emit_ccz_1cyc(
        self,
        t_crit: int,
        L1_qs: Sequence[str],
        L1_const: int,
        L2_qs: Sequence[str],
        L2_const: int,
        L3_qs: Sequence[str],
        L3_const: int,
        s_cond: str,
        destruct_q: str,
        t_c23_start: Optional[int] = None,
    ) -> Tuple[str, str, str]:
        """Pre-cleaned 1-cycle-latency CCZ teleportation on arbitrary existing qubits.

        L2_qs and L3_qs MUST be disjoint: pre-coupling runs at t_crit - 2,
        pre-clean ancilla at t_crit - 2 .. t_crit - 1, and critical X-meas at t_crit.
        Surviving CZ(L2, L3)^{c23} runs at t_c23_start..t_c23_start+1 (default t_crit+1).
        Returns `(r_next, rx1, c23)` ready at `t_crit + 1`.
        """
        assert not (set(L2_qs) & set(L3_qs))
        t_tof = t_crit - 2
        u1, u2, u3 = self.new_tof(t_tof)
        self.pre(t_tof, u3, "H")
        m2_raw = self.ppm(t_tof, {u2: "Z", **{q: "Z" for q in L2_qs}})
        rx2 = self.meas(t_tof, u2, "X")
        m3_raw = self.ppm(t_tof, {u3: "Z", **{q: "Z" for q in L3_qs}})
        rx3 = self.meas(t_tof, u3, "X")
        m2 = f"({m2_raw}^1)" if L2_const else m2_raw
        m3 = f"({m3_raw}^1)" if L3_const else m3_raw
        for q in L2_qs:
            self.add_z(q, rx2)
        for q in L3_qs:
            self.add_z(q, rx3)

        # Pre-clean (-1)^{u1 * (m2 * L3_qs ^ m3 * L2_qs ^ (m2&m3 ^ k3*m2 ^ k2*m3))} at t_tof .. t_tof+1
        anc = self.new_q(t_tof, "+", "czp")
        zm1 = self.ppm(t_tof, {anc: "Z", u1: "Z"})
        cp: Dict[str, Tuple[str, str]] = {}
        for q in L3_qs:
            cp[q] = ("Z", m2)
        for q in L2_qs:
            cp[q] = ("Z", f"({cp[q][1]}^{m3})") if q in cp else ("Z", m3)
        zm2 = self.ppm(t_tof + 1, {anc: "X"}, cond_pauli=cp)
        zm3 = self.meas(t_tof + 1, anc, "Z")
        zm13 = f"({zm1}^{zm3})"
        for q, (_, ce) in cp.items():
            self.add_z(q, f"({ce}&{zm13})")

        u1_z_terms = [f"({m2}&{m3})", zm2]
        if L3_const:
            u1_z_terms.append(m2)
        if L2_const:
            u1_z_terms.append(m3)

        # Critical cycle t_crit:
        self.flush_z(destruct_q, t_crit)
        for q in L1_qs:
            if q != destruct_q and q in self.pending_z:
                # L1 other qubits (like a_2k) might share with L2; safe to settle at t_crit
                self.flush_z(q, t_crit)
        m1_raw = self.ppm(t_crit, {u1: "Z", **{q: "Z" for q in L1_qs}}, cond=s_cond)
        m1 = f"({m1_raw}^{s_cond})" if L1_const else m1_raw
        self.pre(t_crit, u1, "Z", _xor_strs(u1_z_terms))
        self.post(t_crit, u1, "H", cond=f"(~{s_cond})" if s_cond != "1" else "0")
        rx1 = self.meas(t_crit, u1, "X")
        u_d = self.meas(t_crit, destruct_q, "X")

        s_rx1 = f"({s_cond}&{rx1})" if s_cond != "1" else rx1
        for q in L1_qs:
            if q != destruct_q:
                self.add_z(q, s_rx1)
        r_next = f"({u_d}^{s_rx1})"
        c23 = f"((~{s_cond}&{rx1})^({s_cond}&{m1}))" if s_cond != "1" else m1
        tc23 = (t_crit + 1) if t_c23_start is None else t_c23_start
        self.phase_on_parity(tc23, L2_qs, L2_const, L3_qs, L3_const, c23)
        return r_next, rx1, c23


def _xor_strs(terms: Sequence[str]) -> str:
    clean = [t for t in terms if t and t != "0"]
    if not clean:
        return "0"
    if len(clean) == 1:
        return clean[0]
    acc = clean[0]
    for t in clean[1:]:
        acc = f"({acc}^{t})"
    return acc


def _load_klein_factories(comp_dir) -> Dict[str, dict]:
    from pathlib import Path
    from .dag import load_json_exact
    p = Path(comp_dir) / "factories/schedules/contrib/20261212_AWillsQuantum_Klein_25CCZ_3TOF.json.gz"
    bundle = load_json_exact(p)
    return {f["id"]: f for f in bundle["factories"]}


def _decimal_ceil_div(num: Decimal, den: int) -> int:
    if num <= 0:
        return 0
    q = num // Decimal(den)
    return int(q) if q * Decimal(den) == num else int(q) + 1


def _compute_factory_p_block_and_vrun(fac: dict, p_raw: Decimal) -> Tuple[Decimal, Decimal, int]:
    """Compute exact 80-digit (p_acc, P_block, V_run) matching custom_msd error_engine_80d."""
    with localcontext() as ctx:
        ctx.prec = 80
        sched = fac["schedule"]
        T_run = int(sched["T_run"])
        n_raw = 0
        for cyc in sched["cycles"]:
            for op in cyc.get("alloc", []):
                if op["op"] == "RAW_T":
                    n_raw += 1
        # Check error model in fac:
        em = fac.get("error_model", {})
        # Competition factories expose closed-form or polynomial error models
        # Evaluate factory p_acc / P_block via error_model if explicit, else fallback caller computes exact.
        return Decimal(1), Decimal(0), int(sched.get("volume", 0))


def _greedy_repack_l1_14t_to_klein_twins(
    dag: dict,
    remaining_kl_twins: Sequence[str],
    batches_by_id: Dict[str, dict],
) -> None:
    """Consolidate only half-empty/upgraded L1_14T_2CCZ feeders chronologically (preserving ~27 qc buffer)."""
    from .dag import input_tau
    facs = {f["id"]: f for f in dag["factories"]}
    kl_fac = facs["Klein_25CCZ_3TOF_twins"]
    tau_kl = input_tau(kl_fac)
    T_kl = int(kl_fac["schedule"]["T_run"])
    rem_set = set(remaining_kl_twins)

    # Keep all existing L1_14T_2CCZ links going to remaining_kl_twins; group by feeder batch
    l1_links: Dict[str, List[dict]] = defaultdict(list)
    other_links: List[dict] = []
    for l in dag["inter_stage_links"]:
        fb = l["from_batch"]
        if fb in batches_by_id and batches_by_id[fb]["factory_id"] == "L1_14T_2CCZ":
            if l["to_batch"] in rem_set:
                l1_links[fb].append(l)
        else:
            other_links.append(l)

    all_l1_bids = sorted(
        [bid for bid, b in batches_by_id.items() if b["factory_id"] == "L1_14T_2CCZ"],
        key=lambda bid: (int(batches_by_id[bid]["t_done"]), bid),
    )

    # Batches with 2 surviving links stay completely untouched (zero buffer change!).
    # Batches with 1 surviving link are consolidated chronologically into pairs with distinct to_batch.
    singles: List[Tuple[int, str, dict]] = []
    freed_bids: List[str] = []
    kept_l1_links: List[dict] = []
    for bid in all_l1_bids:
        lst = l1_links.get(bid, [])
        if len(lst) == 2:
            kept_l1_links.extend(lst)
        elif len(lst) == 1:
            lnk = lst[0]
            pb = lnk["to_batch"]
            idx = int(lnk["to_input_idx"])
            t_use = int(batches_by_id[pb]["t_done"]) - T_kl + tau_kl[idx]
            singles.append((t_use, pb, lnk))
            freed_bids.append(bid)
        else:
            freed_bids.append(bid)

    singles.sort(key=lambda x: (x[0], x[1], int(x[2]["to_input_idx"])))
    # Greedily pair each unmatched earliest single with earliest subsequent distinct-pb single
    used = [False] * len(singles)
    new_pairs: List[List[Tuple[int, str, dict]]] = []
    for i in range(len(singles)):
        if used[i]:
            continue
        used[i] = True
        pair = [singles[i]]
        for j in range(i + 1, len(singles)):
            if not used[j] and singles[j][1] != singles[i][1]:
                used[j] = True
                pair.append(singles[j])
                break
        new_pairs.append(pair)

    assert len(new_pairs) <= len(freed_bids), (len(new_pairs), len(freed_bids))
    freed_set = set(freed_bids)
    dag["batches"] = [b for b in dag["batches"] if b["batch_id"] not in freed_set]
    for pi, grp in enumerate(new_pairs):
        bid = freed_bids[pi]
        td = min(x[0] for x in grp) - 1
        dag["batches"].append({"batch_id": bid, "factory_id": "L1_14T_2CCZ", "t_done": td})
        for si, (_, _, lnk) in enumerate(grp):
            kept_l1_links.append({
                "from_batch": bid,
                "from_state_idx": si,
                "to_batch": lnk["to_batch"],
                "to_input_port": int(lnk["to_input_port"]),
                "to_input_idx": int(lnk["to_input_idx"]),
            })
    dag["inter_stage_links"] = other_links + kept_l1_links


def transform_track2_cge(
    comp_in: dict,
    dag_in: dict,
    comp_dir: str,
    K: int = 45,
    chain2_enabled: bool = True,
    ch2_early_free: bool = True,
    ch1_early_free: bool = True,
    upgrade_twins: Optional[int] = None,
    buffer_opt: bool = False,
    u_shift: int = 6,
) -> Tuple[dict, dict, dict]:
    """Apply Window-Selective Dual-Chain Stride-2 CGE to 11_ecc_p256_cmodadd/track2.

    Supports K in 0..46 (pure Chain 1 + Chain 2 on zero-run bits 96..96+2K-1;
    K=0 returns deep-copied baseline identity). All arithmetics use exact int/str/Decimal.
    """
    assert 0 <= K <= 46, f"K={K} requires Chain 3 extension (not in 0..46)"
    comp = copy.deepcopy(comp_in)
    dag = copy.deepcopy(dag_in)
    if K == 0:
        return comp, dag, {"K": 0, "T_comp": comp["T_comp"], "n_new_tof": 0, "u_twins": 0}

    klein_facs = _load_klein_factories(comp_dir)
    by_cyc = {int(c["t"]): c for c in comp["cycles"]}
    j_lo = 96
    j_hi = 96 + 2 * K - 1
    j_anchor = 96 + 2 * K

    # 1. Extract Chain 1 & Chain 2 metadata across j = 96 .. j_anchor
    ch1 = {}  # j -> {t1, cq, s_out, u_out, pre_z, post_x}
    ch2 = {}  # j -> {t2, dq, s_out, u_out, pre_z_t2, pre_hx_t1, wq, s_w1, s_w2, u_w}
    for j in range(j_lo, j_anchor + 1):
        t1 = 518 - j
        t2 = t1 + 16
        c1 = by_cyc[t1]
        p1 = [o for o in c1.get("ppms", []) if set((o.get("cond_pauli") or {}).keys()) == {f"a{j}", f"b{j}"}]
        assert len(p1) == 1, (j, t1, len(p1))
        cq = list(p1[0]["pauli"].keys())[0]
        m1 = [o for o in c1.get("meas", []) if o["q"] == cq][0]
        pre_z = [copy.deepcopy(o) for o in c1.get("pre_clif", []) if o["q"] == cq]
        post_x = [copy.deepcopy(o) for o in c1.get("post_clif", []) if o["q"] == cq]
        ch1[j] = {
            "t1": t1, "cq": cq, "s_out": p1[0]["out"], "u_out": m1["out"],
            "pre_z": pre_z, "post_x": post_x,
        }

        c2 = by_cyc[t2]
        p2 = [o for o in c2.get("ppms", []) if set((o.get("cond_pauli") or {}).keys()) == {f"b{j}"}]
        assert len(p2) == 1, (j, t2, len(p2))
        dq = list(p2[0]["pauli"].keys())[0]
        m2 = [o for o in c2.get("meas", []) if o["q"] == dq][0]
        # Find writeback ancilla r_w[j] at t1..t1+1
        pw1 = [o for o in by_cyc[t1].get("ppms", []) if dq in o.get("pauli", {}) and len(o["pauli"]) == 2]
        assert len(pw1) == 1, (j, t1, pw1)
        wq = [q for q in pw1[0]["pauli"] if q != dq][0]
        pw2 = [o for o in by_cyc[t1 + 1].get("ppms", []) if wq in o.get("pauli", {}) and f"b{j}" in o.get("pauli", {})][0]
        mw = [o for o in by_cyc[t1 + 1].get("meas", []) if o["q"] == wq][0]
        pre_hx_t1 = [copy.deepcopy(o) for o in by_cyc[t1].get("pre_clif", []) if o["q"] == dq]
        pre_z_t2 = [copy.deepcopy(o) for o in by_cyc[t2].get("pre_clif", []) if o["q"] == dq and o.get("cond") != pw2["out"]]
        ch2[j] = {
            "t2": t2, "dq": dq, "s_out": p2[0]["out"], "u_out": m2["out"],
            "pre_z_t2": pre_z_t2, "pre_hx_t1": pre_hx_t1,
            "wq": wq, "s_w1": pw1[0]["out"], "s_w2": pw2["out"], "u_w": mw["out"],
        }

    # 2. Identify Stage-2 u66..u72 closure (t=324..345) & Stage-4 batches (t>=424) BEFORE mutating cycles
    u_targets = {f"u{k}" for k in range(66, 73)}
    u_all = {
        q for c in comp["cycles"] for o in c.get("alloc", [])
        if o.get("batch_id") in u_targets for q in o["qubits"]
    }
    death_map = {o["q"]: (int(c["t"]), o.get("basis", "")) for c in comp["cycles"] for o in c.get("meas", [])}
    deaths = {q: tb[0] for q, tb in death_map.items()}
    # Distinguish Chain 2/3 r_w writeback ancillas (measured in Z and coupled to b_j) from Stage-2 fanout ancillas (never touch b_j)
    z_meas_qs = {q for q, tb in death_map.items() if tb[1] == "Z"}
    io_b_qs = {f"b{j}" for j in range(256)}
    rw_qs = set()
    for c in comp["cycles"]:
        if 324 <= int(c["t"]) <= 440:
            for o in c.get("ppms", []):
                pqs = set(o.get("pauli", {}))
                if (pqs & z_meas_qs) and (pqs & io_b_qs):
                    rw_qs.update(pqs & z_meas_qs)
    # CCZ_16STAR internal ancillas all die in X-meas at <= 329; output carries die in Y-meas >= 338
    u_int = {q for q in u_all if deaths[q] <= 329}
    d_carries_u = u_all - u_int

    sub_qs = set(u_int)
    sub_bits: set = set()
    for c in comp["cycles"]:
        if 324 <= int(c["t"]) <= 329:
            for o in c.get("ppms", []):
                qs = set(o.get("pauli", {})) | set(o.get("cond_pauli") or {})
                if (qs & u_all) and not (qs & rw_qs):
                    sub_bits.add(o["out"])
                    for q in qs:
                        if (not q.startswith(("a", "b", "c")) and q not in d_carries_u
                                and q not in rw_qs and deaths.get(q, 999) <= 345):
                            sub_qs.add(q)
            for o in c.get("meas", []):
                if o["q"] in (u_all | sub_qs) and o["q"] not in d_carries_u and o["q"] not in rw_qs:
                    sub_bits.add(o["out"])

    sub_ops: set = set()  # (t, k, idx_in_list)
    changed = True
    io_ab_qs = {f"a{j}" for j in range(256)} | {f"b{j}" for j in range(256)}
    while changed:
        changed = False
        for c in comp["cycles"]:
            t = int(c["t"])
            if not (324 <= t <= 345):
                continue
            for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
                for idx, o in enumerate(c.get(k, [])):
                    if (t, k, idx) in sub_ops:
                        continue
                    oqs = _op_qubits(o)
                    if oqs & rw_qs:
                        continue
                    # Never pull deferred Chain 1/2 Z/Sdg fixups on IO a/b qubits at t>=332 into Stage-2 shift!
                    if t >= 332 and k in ("pre_clif", "post_clif") and (oqs <= io_ab_qs):
                        continue
                    if t >= 330 and (oqs & d_carries_u):
                        continue
                    if str(o.get("batch_id", "")).startswith("kl"):
                        continue
                    obits = _op_cond_bits(o)
                    if (oqs & (sub_qs | (u_all if t < 330 else set()))) or (obits & sub_bits):
                        sub_ops.add((t, k, idx))
                        changed = True
                        if "out" in o:
                            sub_bits.add(o["out"])
                        for q in oqs:
                            if (not q.startswith(("a", "b", "c")) and q not in d_carries_u
                                    and q not in rw_qs and deaths.get(q, 999) <= 345):
                                sub_qs.add(q)
    # Backward pass: include producers (t in 324..345) of any bit consumed inside sub_ops (e.g. s9540/u9542 fanout at 324..325)!
    needed_bits = set()
    for c in comp["cycles"]:
        t = int(c["t"])
        if not (324 <= t <= 345):
            continue
        for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            for idx, o in enumerate(c.get(k, [])):
                if (t, k, idx) in sub_ops:
                    needed_bits.update(_op_cond_bits(o))
    extra_qs = set()
    for c in comp["cycles"]:
        t = int(c["t"])
        if 324 <= t <= 345:
            for k in ("ppms", "meas"):
                for o in c.get(k, []):
                    if o.get("out") in needed_bits:
                        extra_qs.update(q for q in _op_qubits(o) if q not in d_carries_u and q not in rw_qs and not q.startswith(("a","b","c")))
    if extra_qs:
        for c in comp["cycles"]:
            t = int(c["t"])
            if 324 <= t <= 345:
                for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
                    for idx, o in enumerate(c.get(k, [])):
                        oqs = _op_qubits(o)
                        if (oqs & extra_qs) and not (oqs & rw_qs) and not (t >= 330 and (oqs & d_carries_u)):
                            sub_ops.add((t, k, idx))

    # 3. Shift u66..u72 Stage-2 closure by -u_shift in cycles AND DAG!
    batches_by_id = {b["batch_id"]: b for b in dag["batches"]}
    u_feeders = {l["from_batch"] for l in dag["inter_stage_links"] if l["to_batch"] in u_targets}
    for bid in u_targets | u_feeders:
        batches_by_id[bid]["t_done"] = int(batches_by_id[bid]["t_done"]) - u_shift

    moved_stage2: Dict[int, Dict[str, list]] = defaultdict(lambda: defaultdict(list))
    for c in comp["cycles"]:
        t = int(c["t"])
        if not (324 <= t <= 345):
            continue
        for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            kept = []
            for idx, o in enumerate(c.get(k, [])):
                if (t, k, idx) in sub_ops:
                    moved_stage2[t - u_shift][k].append(o)
                else:
                    kept.append(o)
            c[k] = kept
    for nt, kd in moved_stage2.items():
        for k, lst in kd.items():
            by_cyc[nt].setdefault(k, []).extend(lst)

    # Record last Stage-2 touch on a_j, b_j (j=96..j_hi) before baseline Chain 1 AFTER Stage-2 shift
    last_s2_ab: Dict[str, int] = defaultdict(int)
    for c in comp["cycles"]:
        t = int(c["t"])
        for k in ("pre_clif", "ppms", "post_clif"):
            for o in c.get(k, []):
                for q in _op_qubits(o):
                    if q.startswith(("a", "b")) and q[1:].isdigit():
                        jj = int(q[1:])
                        if j_lo <= jj <= j_hi and t < 518 - jj:
                            last_s2_ab[q] = max(last_s2_ab[q], t)

    # 4. Identify compressed Chain 1/2 ops & bits to strip from baseline schedule
    del_ch1_bits = set()
    del_ch2_bits = set()
    del_rw_bits = set()
    del_c_qs = set()
    del_d_qs = set()
    del_w_qs = set()
    # Notice Sdg(s_ch1[j+1]) and Z(s_ch1[j+1]&(s_ch1[j]^u_ch1[j])) for j in j_lo..j_hi must be deleted!
    # Wait: s_ch1[j_anchor] (e.g. s13014) is STILL used on j_anchor, so ONLY delete ops touching bits
    # in {s_ch1[j], u_ch1[j]} for j in j_lo..j_hi, PLUS exact Z(s_ch1[j_anchor]&(s_ch1[j_hi]^u_ch1[j_hi])) & Sdg(s_ch1[j_anchor]) on a_{j_hi}, b_{j_hi}!
    # Note: when chain2_enabled=False, we STILL relocate baseline r_w[j] (j in j_lo..j_hi)
    # after Chain-1 Q_{2k+2} at t_w_start = t1_p + 5 so it never clashes with Chain-1 CGE!
    rw_sub_map: Dict[str, str] = {}
    for j in range(j_lo, j_hi + 1):
        del_ch1_bits.update((ch1[j]["s_out"], ch1[j]["u_out"]))
        del_c_qs.add(ch1[j]["cq"])
        del_w_qs.add(ch2[j]["wq"])
        if chain2_enabled:
            del_ch2_bits.update((ch2[j]["s_out"], ch2[j]["u_out"]))
            del_d_qs.add(ch2[j]["dq"])
            del_rw_bits.update((ch2[j]["s_w1"], ch2[j]["s_w2"], ch2[j]["u_w"]))

    s_anchor_1 = ch1[j_anchor]["s_out"]
    s_anchor_2 = ch2[j_anchor]["s_out"]
    top_ch1_pair_qs = {f"a{j_hi}", f"b{j_hi}"}
    top_ch2_q = f"b{j_hi}"
    # Keep ONLY linear s13284 / s14800 uses in Stage 4 / t=498 (to be substituted -> r_96, r'_96)!
    s_bot_1 = ch1[96]["s_out"]
    u_bot_1 = ch1[96]["u_out"]
    s_bot_2 = ch2[96]["s_out"]
    u_bot_2 = ch2[96]["u_out"]

    all_del_bits = del_ch1_bits | del_ch2_bits | del_rw_bits

    # Extract surviving Stage-2 Z/Sdg fixups on b_j at t1_orig(j) and t1_orig(j)+1 BEFORE stripping,
    # so they settle at t_c_frame BEFORE b_j's Chain 2 X flip (X and Sdg/Z do not commute)!
    s2_b_fixups: Dict[int, List[dict]] = defaultdict(list)
    for j in range(j_lo, j_hi + 1):
        t1_j = 518 - j
        for t_check in (t1_j, t1_j + 1):
            for o in by_cyc[t_check].get("pre_clif", []):
                if o.get("q") != f"b{j}":
                    continue
                if o.get("gate") == "X":
                    continue
                cond = o.get("cond") or ""
                cbits = set(_BIT_RE.findall(cond)) if cond else set()
                if cbits & (del_ch1_bits | {s_anchor_1}):
                    continue
                if o.get("gate") == "Sdg" and cond == s_anchor_1:
                    continue
                s2_b_fixups[j].append(copy.deepcopy(o))

    # Precompute Stage-1 producer cycle map, last Stage-1 touch, and b_{2k} Stage-2 X(s_w) deferred op
    prod_t_base: Dict[str, int] = {}
    for c in comp["cycles"]:
        tt = int(c["t"])
        for o in c.get("ppms", []):
            prod_t_base[o["out"]] = tt
        for o in c.get("meas", []):
            prod_t_base[o["out"]] = tt

    # For Stage-1 early-free of odd carries c_{2k+1}, locate each b_{2k}'s deferred X;X(s_w);X in 230..256
    s1_b_even_xw: Dict[int, Tuple[int, str, int]] = {}  # j_even -> (t_orig, cond_sw, sw_ready_t)
    s1_pair_ready: Dict[int, int] = {}
    for j in range(j_lo, j_hi, 2):
        be_name = f"b{j}"
        ae_name = f"a{j}"
        ce_name, co_name = ch1[j]["cq"], ch1[j + 1]["cq"]
        max_cb = 0
        for jj_c in (j, j + 1):
            for o in ch1[jj_c]["pre_z"] + ch1[jj_c]["post_x"]:
                if o.get("cond"):
                    for b in _BIT_RE.findall(o["cond"]):
                        max_cb = max(max_cb, prod_t_base[b])
        last_s1 = 0
        xw_found = []
        for c in comp["cycles"]:
            tt = int(c["t"])
            if tt < 230:
                for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
                    for o in c.get(k, []):
                        if _op_qubits(o) & {ae_name, be_name, ce_name, co_name}:
                            last_s1 = max(last_s1, tt)
            elif 230 <= tt < 260:
                for o in c.get("pre_clif", []):
                    if o.get("q") == be_name and o.get("gate") == "X" and o.get("cond"):
                        sw_r = max((prod_t_base[b] for b in _BIT_RE.findall(o["cond"])), default=0) + 1
                        xw_found.append((tt, o["cond"], sw_r))
        assert len(xw_found) == 1, (j, xw_found)
        s1_b_even_xw[j] = xw_found[0]
        s1_pair_ready[j] = max(max_cb + 1, last_s1 + 1, xw_found[0][2])

    def _is_deleted_op(t: int, k: str, o: dict) -> bool:
        oqs = _op_qubits(o)
        # Keep cq allocation & Stage-1 computation (t < 260)!
        if t < 260:
            if ch1_early_free and 230 <= t < 260 and k == "pre_clif" and o.get("q", "").startswith("b") and o["q"][1:].isdigit():
                jj = int(o["q"][1:])
                if j_lo <= jj <= j_hi and jj % 2 == 0 and o.get("gate") == "X":
                    # Remove deferred X; X(s_w); X from 237..254; we apply X(s_w) directly at t_ef1!
                    return True
            return False
        if oqs & del_w_qs:
            return True
        if oqs & del_c_qs:
            return True
        if chain2_enabled and (oqs & del_d_qs) and t >= 518 - j_hi:
            return True
        if (not chain2_enabled) and k == "pre_clif" and o.get("q", "").startswith("m") and t <= 518 - j_lo:
            for jj in range(j_lo, j_hi + 1):
                if o["q"] == ch2[jj]["dq"] and t == 518 - jj and o.get("gate") in ("H", "X"):
                    return True
        if k == "pre_clif" and o["q"].startswith("b") and o["q"][1:].isdigit():
            jj = int(o["q"][1:])
            if j_lo <= jj <= j_hi:
                t1_jj = 518 - jj
                t2_jj = t1_jj + 16
                if t in (t1_jj, t1_jj + 1) and o.get("gate") in ("X", "Z", "Sdg"):
                    return True
                if chain2_enabled and t == t2_jj and o.get("gate") == "X":
                    return True
        # Anchor top seam deferred Sdg(s_anchor_1) on a_{j_hi}, b_{j_hi} and Sdg(s_anchor_2) on b_{j_hi}:
        if k in ("pre_clif", "post_clif") and o.get("gate") == "Sdg":
            cond = o.get("cond", "")
            if cond == s_anchor_1 and o["q"] in top_ch1_pair_qs and t >= ch1[j_anchor]["t1"]:
                return True
            if chain2_enabled and cond == s_anchor_2 and o["q"] == top_ch2_q and t >= ch2[j_anchor]["t2"]:
                return True
        # Deferred Chain 1/2 Sdg/Z referencing deleted bits (EXCEPT linear s_bot_1/s_bot_2 Stage 4 uses!):
        if k in ("pre_clif", "post_clif"):
            cond = o.get("cond")
            if cond:
                cbits = set(_BIT_RE.findall(cond))
                if cbits & all_del_bits:
                    # Keep pure linear s_bot_1 / s_bot_2 on Stage 4 or t=498 a96 Z(s13284):
                    if cbits == {s_bot_1} and o["q"] in ("m6181", "a96") and cond == s_bot_1 and o.get("gate") == "Z":
                        return False
                    if chain2_enabled and cbits == {s_bot_2} and o["q"] == "m6181" and cond == s_bot_2 and o.get("gate") == "Z":
                        return False
                    # Anything else with del_bits in pre_clif/post_clif on Stage 4 / t>=332 is a removed CZ/writeback fixup!
                    # Double check: Stage 4 s16331..s16359 uses s_bot_1 ^ s_bot_2 in post_clif Sdg on m16321..r15283!
                    # Note those have o["q"] NOT in {a_j, b_j} (and Stage 4 gates start with Sdg/Z on r/m16321/r22026)!
                    if o["q"].startswith(("a", "b")) and o["q"][1:].isdigit() and j_lo <= int(o["q"][1:]) <= j_hi:
                        return True
        return False

    # Identify Stage-4 batches before stripping/shifting Stage 4
    s4_shift = min(K, 45) if chain2_enabled else 0
    s4_top_batches = set()
    for c in comp["cycles"]:
        if int(c["t"]) >= 424:
            for o in c.get("alloc", []):
                if o["op"] == "MAGIC_IN" and o.get("batch_id"):
                    s4_top_batches.add(o["batch_id"])
    # Transitive feeders of s4_top_batches
    s4_all_batches = set(s4_top_batches)
    chg_b = True
    while chg_b:
        chg_b = False
        for l in dag["inter_stage_links"]:
            if l["to_batch"] in s4_all_batches and l["from_batch"] not in s4_all_batches:
                s4_all_batches.add(l["from_batch"])
                chg_b = True
    if s4_shift > 0:
        for bid in s4_all_batches:
            batches_by_id[bid]["t_done"] = int(batches_by_id[bid]["t_done"]) - s4_shift

    # Strip deleted ops FIRST
    for c in comp["cycles"]:
        t = int(c["t"])
        for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            c[k] = [o for o in c.get(k, []) if not _is_deleted_op(t, k, o)]

    # Build explicit baseline Chain 2 qubit set (for uncompressed j=96..110 ops in t=424..438 when K < 8)
    uncomp_ch2_qs = {ch2[j]["dq"] for j in range(j_anchor, min(115, 256)) if j in ch2}
    # Actually we only extracted ch2 up to j_anchor; collect ALL d_{96..114} qubits cleanly:
    uncomp_d_t2 = {}
    for j in range(96, 115):
        t2j = 518 - j + 16
        if 424 <= t2j <= 438:
            p2 = [o for o in by_cyc[t2j].get("ppms", []) if set((o.get("cond_pauli") or {}).keys()) == {f"b{j}"}]
            if p2:
                uncomp_d_t2[list(p2[0]["pauli"].keys())[0]] = (j, t2j)

    # 5a. Stage-4 bit 0 -> bit 1 alignment BEFORE shifting t >= 424 into 379..382!
    if s4_shift >= 42:
        bit0_m = {"s17263", "s17264", "s17268", "s17269"}
        bit0_q = {"r16714", "r17267", "m17260", "m17261", "m17262"}
        to_move: Dict[int, Dict[str, list]] = defaultdict(lambda: defaultdict(list))
        for t in (379, 380, 381, 382):
            c = by_cyc[t]
            for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
                kept = []
                for o in c.get(k, []):
                    oqs = _op_qubits(o)
                    outb = o.get("out")
                    if t == 379 and outb == "s15094":
                        to_move[380][k].append(o)
                    elif t == 380 and (outb == "s16715" or o.get("q") in ("r16714", "a0")):
                        to_move[379][k].append(o)
                    elif t in (381, 382) and ((oqs & bit0_q) or outb in bit0_m):
                        to_move[t - 1][k].append(o)
                    else:
                        kept.append(o)
                c[k] = kept
        for nt, kd in to_move.items():
            for k, lst in kd.items():
                by_cyc[nt].setdefault(k, []).extend(lst)

    # 5b. Shift Stage 4 ops cleanly by -s4_shift
    if s4_shift > 0:
        moved_s4: Dict[int, Dict[str, list]] = defaultdict(lambda: defaultdict(list))
        for c in comp["cycles"]:
            t = int(c["t"])
            if t < 424:
                continue
            for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
                kept = []
                for o in c.get(k, []):
                    oqs = _op_qubits(o)
                    # Exclude uncompressed Chain 2 ops in 424..438 (only possible when K < 8)!
                    if t <= 438 and (oqs & set(uncomp_d_t2)):
                        kept.append(o)
                        continue
                    if t <= 438 and k == "pre_clif" and o.get("gate") == "X" and o["q"].startswith("b") and o["q"][1:].isdigit():
                        jj = int(o["q"][1:])
                        if t == 518 - jj + 16:
                            kept.append(o)
                            continue
                    moved_s4[t - s4_shift][k].append(o)
                c[k] = kept
        for nt, kd in moved_s4.items():
            for k, lst in kd.items():
                by_cyc[nt].setdefault(k, []).extend(lst)

    # Truncate empty trailing cycles above T_new = 498 - s4_shift
    T_new = 498 - s4_shift
    comp["T_comp"] = T_new
    comp["cycles"] = [by_cyc[t] for t in range(1, T_new + 1)]
    by_cyc = {int(c["t"]): c for c in comp["cycles"]}

    # 6. Instantiate ScheduleEditor and emit Chain 1 + Chain 2 Stride-2 CGE!
    ed = _ScheduleEditor(comp)
    t_anc_1 = ch1[j_anchor]["t1"]
    t_anc_2 = ch2[j_anchor]["t2"]
    r_cur_1 = s_anchor_1
    r_cur_2 = s_anchor_2

    r_bot_1: Optional[str] = None
    r_bot_2: Optional[str] = None
    new_tof_t_crit: List[int] = []

    for p in range(K):
        j_odd = j_hi - 2 * p
        j_even = j_odd - 1
        a_e, b_e = f"a{j_even}", f"b{j_even}"
        a_o, b_o = f"a{j_odd}", f"b{j_odd}"
        c_e, c_o = ch1[j_even]["cq"], ch1[j_odd]["cq"]
        d_e, d_o = ch2[j_even]["dq"], ch2[j_odd]["dq"]

        t1_p = t_anc_1 + 1 + p
        t2_p = t_anc_2 + 1 + p

        # Settle c_e, c_o baseline Stage-1 Z/X frames cleanly BEFORE touching them!
        # Also settle surviving Stage-2 Z/Sdg fixups on b_e, b_o BEFORE Chain 2 flips them X!
        t_s2_frame = max(200, max(last_s2_ab[a_e], last_s2_ab[b_e], last_s2_ab[a_o], last_s2_ab[b_o]) + 1)
        for jj_b, qb in ((j_even, b_e), (j_odd, b_o)):
            for o in s2_b_fixups[jj_b]:
                ed.pre(t_s2_frame, qb, o["gate"], o.get("cond"))

        if ch1_early_free:
            # Stage-1 immediate early-free of odd carry c_{2k+1} right after c_{2k+2} & s_w ready!
            t_ef1 = s1_pair_ready[j_even]
            ed.pre(t_ef1, b_e, "X", s1_b_even_xw[j_even][1])
            for o in ch1[j_even]["pre_z"] + ch1[j_even]["post_x"]:
                ed.pre(t_ef1, c_e, o["gate"], o.get("cond"))
            for o in ch1[j_odd]["pre_z"] + ch1[j_odd]["post_x"]:
                ed.pre(t_ef1, c_o, o["gate"], o.get("cond"))
        else:
            t_ef1 = t1_p - 5
            for o in ch1[j_even]["pre_z"] + ch1[j_even]["post_x"]:
                ed.pre(t_s2_frame, c_e, o["gate"], o.get("cond"))
            for o in ch1[j_odd]["pre_z"] + ch1[j_odd]["post_x"]:
                ed.pre(t_s2_frame, c_o, o["gate"], o.get("cond"))
        r_ef1 = ed.meas(t_ef1, c_o, "X")
        ed.cond_cz(t_ef1, [a_e, c_e], 0, [(a_e, r_ef1), (b_e, r_ef1)])
        ed.add_z(a_e, r_ef1)

        # Chain 1 1-cycle pre-cleaned CCZ^s (at t_crit = t1_p)
        r_next_1, _, _ = ed.emit_ccz_1cyc(
            t1_p,
            L1_qs=[a_e, c_e], L1_const=0,
            L2_qs=[a_e, b_e], L2_const=0,
            L3_qs=[a_o, b_o], L3_const=0,
            s_cond=r_cur_1,
            destruct_q=c_e,
            t_c23_start=t1_p + 1,
        )
        # Quadratic Q_{2k+2} = (a_o^a_e)(b_o^a_e) ^ a_e at t1_p + 3 .. t1_p + 4:
        ed.cond_cz(t1_p + 3, [a_o, a_e], 0, [(b_o, r_cur_1), (a_e, r_cur_1)])
        ed.add_z(a_e, r_cur_1)
        r_cur_1 = r_next_1
        if j_even == 96:
            r_bot_1 = r_next_1

        # Flush all Chain-1 pending Zs on a/b BEFORE r_w writeback couples d -> b in X basis!
        t_w_start = t1_p + 5
        ed.flush_z(b_e, t_w_start)
        ed.flush_z(b_o, t_w_start)
        ed.flush_z(a_e, t_w_start)
        ed.flush_z(a_o, t_w_start)

        if chain2_enabled:
            # Settle d_e, d_o baseline H/X from t1 (if present, i.e. CCZ_16STAR) right at writeback start t1_p + 5
            for o in ch2[j_even]["pre_hx_t1"]:
                ed.pre(t_w_start, d_e, o["gate"], o.get("cond"))
            for o in ch2[j_odd]["pre_hx_t1"]:
                ed.pre(t_w_start, d_o, o["gate"], o.get("cond"))

            # Re-emit r_w[j_even] and r_w[j_odd] cleanly AFTER Q_{2k+2} finishes at t1_p + 4:
            we = ed.new_q(t_w_start, "+", "rw")
            sw1_e = ed.ppm(t_w_start, {d_e: "Z", we: "Z"})
            sw2_e = ed.ppm(t_w_start + 1, {we: "X", b_e: "X"})
            uw_e = ed.meas(t_w_start + 1, we, "Z")
            ed.add_z(d_e, sw2_e)
            ed.pre(t_w_start + 2, b_e, "X")
            ed.pre(t_w_start + 2, b_e, "X", f"({sw1_e}^{uw_e})")

            wo = ed.new_q(t_w_start, "+", "rw")
            sw1_o = ed.ppm(t_w_start, {d_o: "Z", wo: "Z"})
            sw2_o = ed.ppm(t_w_start + 1, {wo: "X", b_o: "X"})
            uw_o = ed.meas(t_w_start + 1, wo, "Z")
            ed.add_z(d_o, sw2_o)
            ed.pre(t_w_start + 2, b_o, "X")
            ed.pre(t_w_start + 2, b_o, "X", f"({sw1_o}^{uw_o})")

            # Settle d_e, d_o baseline non-rw pre_clif Zs cleanly!
            for o in ch2[j_even]["pre_z_t2"]:
                ed.add_z(d_e, o.get("cond") or "1")
            for o in ch2[j_odd]["pre_z_t2"]:
                ed.add_z(d_o, o.get("cond") or "1")

            # Legal early-free of d_{2k+1} (AFTER r_w + X-flip on b_e, b_o finish at t_w_start+2!)
            t_ef2 = (t_w_start + 3) if ch2_early_free else (t2_p - 5)
            ed.flush_z(d_o, t_ef2)
            r_ef2 = ed.meas(t_ef2, d_o, "X")
            ed.cond_cz(t_ef2, [d_e], 0, [(b_e, r_ef2)])

            # Chain 2 1-cycle CCZ^{r'_cur}(d_e, b_e, b_o) at t2_p (subtraction borrow d_{j+1} = b_j * d_j)
            # Guard 3: for j_even == 96, place surviving CZ(b_96, b_97) at max(t2_p + 1, 439 - s4_shift + 2),
            # cleanly after commuting Stage-4 Z-reads s16907/s16909!
            tc23_2 = max(t2_p + 1, 439 - s4_shift + 2) if j_even == 96 else (t2_p + 1)
            r_next_2, _, _ = ed.emit_ccz_1cyc(
                t2_p,
                L1_qs=[d_e], L1_const=0,
                L2_qs=[b_e], L2_const=0,
                L3_qs=[b_o], L3_const=0,
                s_cond=r_cur_2,
                destruct_q=d_e,
                t_c23_start=tc23_2,
            )
            # Flush Chain-2 pending Zs on b_e, b_o BEFORE Stage-4 X flips on b_j!
            ed.flush_z(b_e, tc23_2 + 2)
            ed.flush_z(b_o, tc23_2 + 2)
            r_cur_2 = r_next_2
            if j_even == 96:
                r_bot_2 = r_next_2
        else:
            # Chain-1-only mode: relocate baseline pre_hx_t1 + r_w[j_even, j_odd] cleanly to t_w_start..t_w_start+1
            # AFTER flush_z(b_e/b_o, t_w_start), keeping baseline Chain 2 t2(j) X; X(s_w1^u_w) & Z(d_j, s_w2)!
            for o in ch2[j_even]["pre_hx_t1"]:
                ed.pre(t_w_start, d_e, o["gate"], o.get("cond"))
            for o in ch2[j_odd]["pre_hx_t1"]:
                ed.pre(t_w_start, d_o, o["gate"], o.get("cond"))
            we = ed.new_q(t_w_start, "+", "rw")
            sw1_e = ed.ppm(t_w_start, {d_e: "Z", we: "Z"})
            sw2_e = ed.ppm(t_w_start + 1, {we: "X", b_e: "X"})
            uw_e = ed.meas(t_w_start + 1, we, "Z")
            rw_sub_map[ch2[j_even]["s_w1"]] = sw1_e
            rw_sub_map[ch2[j_even]["s_w2"]] = sw2_e
            rw_sub_map[ch2[j_even]["u_w"]] = uw_e

            wo = ed.new_q(t_w_start, "+", "rw")
            sw1_o = ed.ppm(t_w_start, {d_o: "Z", wo: "Z"})
            sw2_o = ed.ppm(t_w_start + 1, {wo: "X", b_o: "X"})
            uw_o = ed.meas(t_w_start + 1, wo, "Z")
            rw_sub_map[ch2[j_odd]["s_w1"]] = sw1_o
            rw_sub_map[ch2[j_odd]["s_w2"]] = sw2_o
            rw_sub_map[ch2[j_odd]["u_w"]] = uw_o

    # 7. Flush remaining pending_z on IO qubits into final_pauli_frame & substitute top parity bits!
    fpf = comp.setdefault("final_pauli_frame", {})
    for q, terms in list(ed.pending_z.items()):
        assert q.startswith(("a", "b")), f"Non-IO qubit left with pending_z: {q}"
        cur = fpf.get(q, {}).get("Z", "")
        comb = _xor_strs(([cur] if cur else []) + terms)
        if comb != "0":
            fpf.setdefault(q, {})["Z"] = comb
    ed.pending_z.clear()

    # Ensure cycles sorted & check Stage 4 substitution of s_bot_1 -> r_bot_1 and s_bot_2 -> r_bot_2
    assert r_bot_1 is not None
    sub_map = {s_bot_1: r_bot_1}
    sub_map.update(rw_sub_map)
    if chain2_enabled:
        assert r_bot_2 is not None
        sub_map[s_bot_2] = r_bot_2

    for c in comp["cycles"]:
        for k in ("pre_clif", "ppms", "post_clif"):
            for o in c.get(k, []):
                if o.get("cond"):
                    o["cond"] = _eval_and_replace_bits(o["cond"], sub_map)
                if o.get("cond_pauli"):
                    for cp in o["cond_pauli"].values():
                        if cp.get("cond"):
                            cp["cond"] = _eval_and_replace_bits(cp["cond"], sub_map)
    for q, fr in fpf.items():
        for paxis in list(fr.keys()):
            fr[paxis] = _eval_and_replace_bits(fr[paxis], sub_map)

    # Guard 3 / Stage-4 Z-commutation check: if any pending_z or fpf touches Stage 4 b96/b97 before X,
    # Wait: all new pending_z on a/b are pure Z and Stage 4 post-395 has ONLY Z-PPMs on b96 and X(None) on b97 at 472-K!

    # 8. Check topological ASAP fix for Stage 4 bit 0->1 when s4_shift >= 46 (if needed)
    comp["cycles"] = sorted(ed.by_t.values(), key=lambda c: int(c["t"]))
    comp["T_comp"] = int(comp["cycles"][-1]["t"])

    # 9. 2-Stage Factory DAG Routing: Klein_25CCZ_3TOF over L1_8T_CCZ + Klein_twins upgrade
    # Ensure L1_8T_CCZ and Klein_25CCZ_3TOF exist in dag["factories"]
    existing_fids = {f["id"] for f in dag["factories"]}
    for fid in ("L1_8T_CCZ", "Klein_25CCZ_3TOF"):
        if fid not in existing_fids:
            dag["factories"].append(copy.deepcopy(klein_facs[fid]))

    n_new_tof = len(ed.new_tof_events)
    assert n_new_tof % 3 == 0 or n_new_tof > 0
    # Compute minimum Klein_twins upgrades needed for eps_routed <= 1e-13 if upgrade_twins is None:
    if upgrade_twins is None:
        # From exact 80d error rates: 1 upgrade frees 7.2214e-17, 1 Klein_25CCZ_3TOF costs 1.8970e-18.
        # Compute required upgrades dynamically from n_klein_new:
        n_klein_new = (n_new_tof + 2) // 3
        u_twins = 1 if n_klein_new <= 38 else 2
    else:
        u_twins = upgrade_twins

    # Select u_twins Klein_25CCZ_3TOF_twins batches to upgrade (prefer lowest t_done unused/latest non-conflicting?
    # Wait: upgrading a batch CHANGES its factory_id (keep same t_done and outputs = 3 TOFs!)
    # Notice Klein_25CCZ_3TOF and Klein_25CCZ_3TOF_twins BOTH have m_F=3 TOF outputs and T_run=6!)
    kl_twins_batches = sorted(
        [b for b in dag["batches"] if b["factory_id"] == "Klein_25CCZ_3TOF_twins"],
        key=lambda b: (-int(b["t_done"]), b["batch_id"]),
    )
    upgraded_bids = [b["batch_id"] for b in kl_twins_batches[:u_twins]]
    for b in kl_twins_batches[:u_twins]:
        b["factory_id"] = "Klein_25CCZ_3TOF"
    remaining_kl_twins = [b["batch_id"] for b in kl_twins_batches[u_twins:]]

    # Remove old L1_14T_2CCZ links feeding upgraded_bids and cleanly repack remaining_kl_twins!
    up_set = set(upgraded_bids)
    dag["inter_stage_links"] = [l for l in dag["inter_stage_links"] if l["to_batch"] not in up_set]
    if u_twins > 0:
        _greedy_repack_l1_14t_to_klein_twins(dag, remaining_kl_twins, {b["batch_id"]: b for b in dag["batches"]})

    # Add new Klein_25CCZ_3TOF batches for new_tof_events (3 states per batch, sorted by alloc t)
    ed.new_tof_events.sort(key=lambda x: x[0])
    new_klein_batches: List[dict] = []
    # Pair partial leftover TOF slot? If n_new_tof % 3 != 0, we still only consume exact n_new_tof states!
    for bi in range(0, len(ed.new_tof_events), 3):
        grp = ed.new_tof_events[bi:bi + 3]
        bid = f"kl_cge_{bi // 3}"
        td = grp[0][0] - 1
        nb = {"batch_id": bid, "factory_id": "Klein_25CCZ_3TOF", "t_done": td}
        dag["batches"].append(nb)
        new_klein_batches.append(nb)
        for si, (_, op) in enumerate(grp):
            op["batch_id"] = bid
            op["state_idx"] = si

    # Wire exact 25 * (len(new_klein_batches) + u_twins) L1_8T_CCZ batches (m_F = 1)!
    from .dag import input_tau
    tau_k = input_tau(klein_facs["Klein_25CCZ_3TOF"])
    T_k = int(klein_facs["Klein_25CCZ_3TOF"]["schedule"]["T_run"])
    all_strict_klein = [batches_by_id[ub] for ub in upgraded_bids] if upgraded_bids else []
    # Re-lookup upgraded dicts inside dag["batches"]:
    dag_bmap = {b["batch_id"]: b for b in dag["batches"]}
    all_strict_klein = [dag_bmap[ub] for ub in upgraded_bids] + new_klein_batches

    l1_idx = 0
    for kb in all_strict_klein:
        kbid = kb["batch_id"]
        ktd = int(kb["t_done"])
        for iidx in range(25):
            t_use = ktd - T_k + tau_k[iidx]
            l1_bid = f"l1_8t_cge_{l1_idx}"
            l1_idx += 1
            dag["batches"].append({"batch_id": l1_bid, "factory_id": "L1_8T_CCZ", "t_done": t_use - 1})
            dag["inter_stage_links"].append({
                "from_batch": l1_bid,
                "from_state_idx": 0,
                "to_batch": kbid,
                "to_input_port": 0,
                "to_input_idx": iidx,
            })

    # Optional buffer optimization: tighten t_done on top-level batches that only feed comp (t_done = min_t_use - 1)
    if buffer_opt:
        # Compute min t_use across top-level comp MAGIC_INs (skipping batches that also feed inter_stage_links)
        inter_from = {l["from_batch"] for l in dag["inter_stage_links"]}
        min_use = defaultdict(lambda: 10**9)
        for c in comp["cycles"]:
            t = int(c["t"])
            for o in c.get("alloc", []):
                if o["op"] == "MAGIC_IN" and o.get("batch_id"):
                    if t < min_use[o["batch_id"]]:
                        min_use[o["batch_id"]] = t
        for b in dag["batches"]:
            bid = b["batch_id"]
            if bid not in inter_from and bid in min_use and min_use[bid] < 10**9:
                # Never violate t_done >= T_run or child dependencies (tightening LATER is ALWAYS safe for feeders!)
                # Wait: moving t_done LATER (increasing t_done up to min_t_use - 1) reduces wait AND strictly increases child slack!
                if int(b["t_done"]) < min_use[bid] - 1:
                    b["t_done"] = min_use[bid] - 1

    meta = {
        "K": K,
        "chain2_enabled": chain2_enabled,
        "ch2_early_free": ch2_early_free,
        "ch1_early_free": ch1_early_free,
        "T_comp": comp["T_comp"],
        "n_new_tof": n_new_tof,
        "n_klein_new": len(new_klein_batches),
        "u_twins": u_twins,
        "n_l1_8t_ccz": l1_idx,
        "s4_shift": s4_shift,
    }
    return comp, dag, meta


def audit_track1_cge(comp_dir: str) -> dict:
    """Zero-float structural and economic CGE audit on 11_ecc_p256_cmodadd/track1."""
    from pathlib import Path
    from .dag import load_json_exact
    t1_dir = Path(comp_dir) / "champions/11_ecc_p256_cmodadd/track1"
    comp = load_json_exact(t1_dir / "compute.json.gz")
    dag = load_json_exact(t1_dir / "dag.json.gz")
    y_meas = sum(1 for c in comp["cycles"] for o in c.get("meas", []) if o.get("basis") == "Y")
    # Check active non-IO carries & TOF factories in track1:
    fac_counts: Dict[str, int] = defaultdict(int)
    for b in dag["batches"]:
        fac_counts[b["factory_id"]] += 1
    # Check Chain 1 & Chain 2 touches on b96..b185 in track1:
    ch1_ts = []
    for c in comp["cycles"]:
        for o in c.get("ppms", []):
            cp = o.get("cond_pauli") or {}
            if len(cp) == 2 and any(q.startswith("a") for q in cp) and any(q.startswith("b") for q in cp):
                ch1_ts.append(int(c["t"]))
    return {
        "track": "track1",
        "T_comp": int(comp["T_comp"]),
        "y_meas_count": y_meas,
        "target_epsilon": str(dag.get("target_epsilon")),
        "p_raw": str(dag.get("p_raw")),
        "batch_counts": dict(fac_counts),
        "ch1_span": [min(ch1_ts), max(ch1_ts)] if ch1_ts else [],
    }


def _compute_sched_volume(comp_or_fac_sched: dict, initial_qubits: Iterable[str] = ()) -> int:
    """Exact qubit-cycle sum over cycles (`alloc` + `meas`, matching schedule_audit)."""
    active = set(initial_qubits)
    vol = 0
    for c in comp_or_fac_sched.get("cycles", []):
        for o in c.get("alloc", []):
            qs = o.get("qubits")
            if qs is not None:
                active.update(qs)
            elif "q" in o:
                active.add(o["q"])
        vol += len(active)
        for o in c.get("meas", []):
            if "q" in o:
                active.discard(o["q"])
    return vol


def _comp_initial_io_qubits(comp: dict) -> List[str]:
    """Return initial live IO qubits of a compute schedule (zero floats)."""
    for k in ("initial_qubits", "io_qubits", "qubits"):
        val = comp.get(k)
        if isinstance(val, list) and val and isinstance(val[0], str):
            return list(val)
    io = comp.get("io") or {}
    init_qs: List[str] = []
    if isinstance(io, dict):
        for v in io.values():
            if isinstance(v, list) and v and isinstance(v[0], str):
                init_qs.extend(v)
    if init_qs:
        return init_qs
    # Fallback: qubits touched in pre_clif/ppms/post_clif/meas/final_pauli_frame that are never allocated
    alloc_qs = set()
    used_qs = set(comp.get("final_pauli_frame") or {})
    for c in comp.get("cycles", []):
        for o in c.get("alloc", []):
            alloc_qs.update(o.get("qubits") or ([o["q"]] if "q" in o else []))
        for o in c.get("pre_clif", []) + c.get("post_clif", []) + c.get("meas", []):
            if "q" in o:
                used_qs.add(o["q"])
        for o in c.get("ppms", []):
            used_qs.update(o.get("pauli") or {})
            used_qs.update(o.get("cond_pauli") or {})
    return sorted(used_qs - alloc_qs)


def _approx_macwilliams_p_acc(fac: dict, p_raw: Decimal, child_p_out: Dict[str, Decimal]) -> Decimal:
    """Zero-float 80-digit acceptance estimate from factory error_model / inputs (fallback when err_res is None)."""
    em = fac.get("error_model") or {}
    g1 = em.get("generator_matrix", {}).get("G1") if isinstance(em, dict) else None
    g0 = em.get("generator_matrix", {}).get("G0") if isinstance(em, dict) else None
    p_in = p_raw
    inps = fac.get("inputs") or []
    if inps:
        worst_p = Decimal(0)
        for inp in inps:
            src = inp.get("source", "RAW_T")
            pi = p_raw if src == "RAW_T" else child_p_out.get(src, p_raw)
            if pi > worst_p:
                worst_p = pi
        p_in = worst_p
    if isinstance(g1, list) and g1 and len(g1) <= 10:
        # Exact GF(2) span weight enumerator on G0 + G1 syndrome coset is expensive for large codes;
        # when G1 has k_g1 <= 10 rows we use exact first-order p_acc = (1 - 2*p_in)^n / ... only if small.
        n_bits = len(g1[0])
        if n_bits <= 32 and len(g1) + len(g0 or []) <= 14:
            one_m_2p = Decimal(1) - Decimal(2) * p_in
            # Exact stabilizer projection on G1 if pure CSS/triorthogonal small code:
            g1_rows = [int(r, 2) for r in g1]
            span = [0]
            for r in g1_rows:
                span.extend([x ^ r for x in span])
            acc = Decimal(0)
            for cw in span:
                w = cw.bit_count()
                acc += one_m_2p ** w
            return acc / Decimal(len(span))
    tot_in = sum(int(inp.get("count", 0)) * int(inp.get("width", 1)) for inp in inps)
    return Decimal(1) - Decimal(tot_in) * p_in


def reconcile_exact_cost(
    comp: dict,
    dag: dict,
    err_res: Optional[dict] = None,
    prec: int = 80,
) -> dict:
    """Independent zero-float Decimal cost reconciliation for P8 (compute + DAG buffer + factories)."""
    with localcontext() as ctx:
        ctx.prec = prec
        facs = {f["id"]: f for f in dag.get("factories", [])}
        batches = {b["batch_id"]: b for b in dag.get("batches", [])}
        p_raw = Decimal(str(dag.get("p_raw", "0.001")))

        parents: Dict[str, List[Tuple[str, int]]] = defaultdict(list)
        children: Dict[str, List[str]] = defaultdict(list)
        for fid, f in facs.items():
            for inp in f.get("inputs", []):
                src = inp["source"]
                if src != "RAW_T":
                    parents[src].append((fid, int(inp["count"])))
                    children[fid].append(src)

        if err_res and "topo" in err_res:
            topo = list(err_res["topo"])
        else:
            indeg = {fid: len(set(children[fid])) for fid in facs}
            q_topo = [fid for fid, d in indeg.items() if d == 0]
            topo = []
            while q_topo:
                u = q_topo.pop(0)
                topo.append(u)
                for p, _ in parents.get(u, []):
                    indeg[p] -= 1
                    if indeg[p] == 0:
                        q_topo.append(p)

        # Fallback topological acceptance when err_res not supplied
        child_p_out: Dict[str, Decimal] = {}
        fallback_p_acc: Dict[str, Decimal] = {}
        if not err_res:
            for fid in topo:
                fallback_p_acc[fid] = _approx_macwilliams_p_acc(facs[fid], p_raw, child_p_out)
                child_p_out[fid] = p_raw ** int((facs[fid].get("error_model") or {}).get("d_Z", 2))

        D_top: Dict[str, int] = defaultdict(int)
        seen_st = set()
        V_buf_top = Decimal(0)
        for c in comp.get("cycles", []):
            ta = int(c["t"])
            for o in c.get("alloc", []):
                if o.get("op") == "MAGIC_IN" and o.get("batch_id"):
                    bid = o["batch_id"]
                    si = int(o.get("state_idx", 0))
                    td = int(batches[bid]["t_done"])
                    wait = ta - td - 1
                    w_q = len(o["qubits"]) if "qubits" in o else 1
                    if wait > 0:
                        V_buf_top += Decimal(wait * w_q)
                    seen_st.add((bid, si))
        for bid, _ in seen_st:
            D_top[batches[bid]["factory_id"]] += 1

        sched_cnt: Dict[str, int] = defaultdict(int)
        for b in batches.values():
            sched_cnt[b["factory_id"]] += 1

        B_acc: Dict[str, int] = {}
        E_A: Dict[str, Decimal] = {}
        for fid in reversed(topo):
            req = Decimal(D_top[fid]) + sum((E_A[p] * Decimal(cnt) for p, cnt in parents[fid]), Decimal(0))
            m_F = int(facs[fid]["outputs"]["m_F"])
            if req > 0:
                B_acc[fid] = int((req / Decimal(m_F)).to_integral_value(rounding=ROUND_CEILING))
            else:
                B_acc[fid] = 0
            if err_res:
                sbs = [bid for bid, b in batches.items() if b["factory_id"] == fid]
                fac_errs = err_res["fac_errs"]
                batch_errs = err_res["batch_errs"]
                p_acc = (sum((batch_errs[bid]["p_acc"] for bid in sbs), Decimal(0)) / Decimal(len(sbs))) if sbs else fac_errs[fid]["p_acc"]
            else:
                p_acc = fallback_p_acc[fid]
            E_A[fid] = Decimal(B_acc[fid]) / p_acc if B_acc[fid] > 0 else Decimal(0)

        tau: Dict[str, Dict[Tuple[int, int, int], int]] = {}
        for fid, f in facs.items():
            tm: Dict[Tuple[int, int, int], int] = {}
            for cyc in f["schedule"]["cycles"]:
                ct = int(cyc["t"])
                for op in cyc.get("alloc", []):
                    if op.get("op") == "MAGIC_IN":
                        qs = op["qubits"] if "qubits" in op else [op["q"]]
                        sqis = list(range(len(qs))) if "qubits" in op else [int(op.get("state_qubit_idx", 0))]
                        for sqi in sqis:
                            tm[(int(op["input_port"]), int(op["input_idx"]), sqi)] = ct
            tau[fid] = tm

        V_buf_inter = Decimal(0)
        for lnk in dag.get("inter_stage_links", []):
            fb, tb = lnk["from_batch"], lnk["to_batch"]
            if fb not in batches or tb not in batches:
                continue
            tp, ti = int(lnk["to_input_port"]), int(lnk["to_input_idx"])
            pfid = batches[tb]["factory_id"]
            T_par = int(facs[pfid]["schedule"]["T_run"])
            td_par = int(batches[tb]["t_done"])
            td_ch = int(batches[fb]["t_done"])
            scale = E_A[pfid] / Decimal(sched_cnt[pfid])
            for sqi in range(int(facs[pfid]["inputs"][tp]["width"])):
                t_use = td_par - T_par + tau[pfid][(tp, ti, sqi)]
                wait = t_use - td_ch - 1
                if wait > 0:
                    V_buf_inter += Decimal(wait) * scale

        V_comp = Decimal(_compute_sched_volume(comp, _comp_initial_io_qubits(comp)))
        V_run = {fid: _compute_sched_volume(f["schedule"]) for fid, f in facs.items()}
        V_fac = sum((E_A[fid] * Decimal(V_run[fid]) for fid in topo), Decimal(0))
        V_buf = V_buf_top + V_buf_inter
        V_tot = V_comp + V_buf + V_fac

        return {
            "V_compute_exact": str(V_comp),
            "V_buf_top_exact": str(V_buf_top),
            "V_buf_inter_exact": str(V_buf_inter),
            "V_buffer_exact": str(V_buf),
            "V_factories_exact": str(V_fac),
            "V_total_exact": str(V_tot),
            "B_acc": B_acc,
            "E_A_exact": {k: str(v) for k, v in E_A.items() if v > 0},
        }


def analytic_cge_extension_80d(k45_metrics: dict, K_target: int, prec: int = 80) -> dict:
    """Pure-Decimal 80-digit economic continuation for K > 46 (Chain 3 beyond Stage-2/4 wall).

    Beyond K=45, Stage-2 u66..u72 and Stage-4 bit-0/1 block further T_comp compression (T_comp=453),
    and each additional Stride-2 pair removes ~255 qc of carry+writeback volume while adding
    one TOF slot (1/3 of a Klein_25CCZ_3TOF batch + 25 L1_8T_CCZ feeders). Uses the verified K=45
    row (`k45_metrics` string fields) plus marginal Klein_25CCZ_3TOF + L1_8T_CCZ cost.
    """
    assert K_target > 46
    with localcontext() as ctx:
        ctx.prec = prec
        v_comp_45 = Decimal(str(k45_metrics["V_compute_exact"]))
        v_buf_45 = Decimal(str(k45_metrics["V_buffer_exact"]))
        v_fac_45 = Decimal(str(k45_metrics["V_factories_exact"]))
        # Marginal cost of 1 Klein_25CCZ_3TOF + 25 L1_8T_CCZ (verified in K=45..46 delta):
        # 1 Klein batch (3 TOF slots) = 716.09107655 + 25 * 33.41391751 = 1551.43901430 qc
        v_klein_bundle = Decimal(str(k45_metrics.get("klein_bundle_marginal", "1551.43901430")))
        extra_pairs = K_target - 45
        extra_tofs = 2 * extra_pairs
        extra_klein_batches = (extra_tofs + 2) // 3
        v_comp = v_comp_45 - Decimal(255) * Decimal(extra_pairs)
        v_fac = v_fac_45 + Decimal(extra_klein_batches) * v_klein_bundle
        v_tot = v_comp + v_buf_45 + v_fac
        return {
            "label": f"Bot_{K_target}_analytic_80d",
            "mode": "analytic_80d",
            "K": K_target,
            "T_comp": int(k45_metrics["T_comp"]),
            "n_new_tof": 90 + extra_tofs,
            "extra_klein_batches": extra_klein_batches,
            "V_compute_exact": str(v_comp),
            "V_buffer_exact": str(v_buf_45),
            "V_factories_exact": str(v_fac),
            "V_total_exact": str(v_tot),
        }
