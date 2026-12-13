"""Executed Logic Gates on Concatenated Quantum RS-over-BB Architectures (`LG-1` to `LG-5`).

Implements zero-float exact rational verification and competition spec design for:
  - Path 1 (`path1_fetch_alu`): Cold RS-over-BB archive + `LG-1` Steane/Pauli-frame bridge + Hot 2D surface ALU.
  - Path 2 (`path2_transversal_rs`): Transversal BB `tcx` / `fold_H` + self-dual F_{2^6} GRS (or |Psi_CZ> teleport)
    + two-tier RS-CCZ ([8,1,2]_8 over F_8[x]) magic distillation for Track W1 (`calls=1`) and Track W2 SIMD.

Zero IEEE-754 floats; integer (`int`) and `Fraction` arithmetic only.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, isqrt
from typing import Any

from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2 as fgf2
from ftqc_codes.galois_qudits import gf2s_field
from ftqc_codes import quantum_rs as qrs

from .tails import SIG, down, up

_SCALE36 = 10 ** 36


def _ceil_frac(frac: Fraction, scale: int = _SCALE36) -> Fraction:
    """Conservatively round non-negative Fraction upward when denominator exceeds scale."""
    if frac.denominator <= scale or frac.numerator <= 0:
        return frac
    q = (frac.numerator * scale + frac.denominator - 1) // frac.denominator
    return Fraction(q, scale)


def _floor_frac(frac: Fraction, scale: int = 10 ** 12) -> Fraction:
    """Conservatively round non-negative Fraction downward when denominator exceeds scale."""
    if frac.denominator <= scale or frac.numerator <= 0:
        return frac
    q = (frac.numerator * scale) // frac.denominator
    return Fraction(q, scale)
_ALL_GATE_KEYS = ("CX", "CZ", "SWAP", "H", "HMR", "T", "TDG", "CCZ", "CCX", "CSWAP", "AND")
_CANON_RS_CACHE: dict[tuple[int, int, int, str], dict[str, Any]] = {}


def _cached_canonical_rs_code(s_data: int, n_outer: int, d_outer: int, basis_mode: str = "self_dual") -> dict[str, Any]:
    key = (int(s_data), int(n_outer), int(d_outer), str(basis_mode))
    hit = _CANON_RS_CACHE.get(key)
    if hit is None:
        if key[0] > 12 and key[0] % 6 == 0 and key[1] <= 64:
            from ftqc_uhr_gadgets.two_tier_uhr_factory import build_parallel_grs_uhr_code

            hit = build_parallel_grs_uhr_code(
                key[0],
                n_outer=key[1],
                d_outer=key[2],
                s_sym=6,
                basis_mode=key[3],
            )
        else:
            hit = qrs.canonical_rs_code(key[0], key[1], key[2], basis_mode=key[3])
        _CANON_RS_CACHE[key] = hit
    return hit


def _rat_up(frac: Fraction) -> str:
    """Exact reduced rational ceiling >= frac with SIG significant digits."""
    f = Fraction(frac)
    return "0" if f == 0 else str(up(f, SIG))


def _rat_down(frac: Fraction) -> str:
    """Exact reduced rational floor <= frac with SIG significant digits."""
    f = Fraction(frac)
    if f <= 0:
        return "0"
    if f == 1:
        return "1"
    return str(down(f, SIG))


def _frac_str(x: Fraction) -> str:
    return f"{x.numerator}/{x.denominator}"


def _reject_floats(obj: Any, where: str = "spec") -> None:
    if type(obj).__name__ in ("float", "complex"):
        raise ValueError(f"{where}: IEEE-754 float {obj!r} forbidden in zero-float certifier")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reject_floats(v, f"{where}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _reject_floats(v, f"{where}[{i}]")


def _pos_int(val: Any, name: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{name}: expected positive int, got {val!r}")
    return val


def _nonneg_int(val: Any, name: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{name}: expected non-negative int, got {val!r}")
    return val


def _nonneg_rat(val: Any, name: str) -> Fraction:
    if type(val).__name__ in ("float", "complex"):
        raise ValueError(f"{name}: IEEE-754 float forbidden")
    if isinstance(val, int):
        f = Fraction(val, 1)
    elif isinstance(val, Fraction):
        f = val
    elif isinstance(val, str):
        f = Fraction(val.strip())
    else:
        raise ValueError(f"{name}: expected int or Fraction string, got {val!r}")
    if f < 0:
        raise ValueError(f"{name}: expected non-negative rational, got {val!r}")
    return f


def _ceil_sqrt_frac(x: Fraction, scale: int = 10**24) -> Fraction:
    """Exact rational upper bound u >= sqrt(x) using integer isqrt."""
    if x < 0:
        raise ValueError(f"Cannot take sqrt of negative rational {x}")
    if x == 0:
        return Fraction(0, 1)
    num = x.numerator * scale * scale
    den = x.denominator
    rad = (num + den - 1) // den
    r = isqrt(rad)
    while r * r < rad:
        r += 1
    return Fraction(r, scale)


def _patch_qubits(d: int, n_patches: int) -> int:
    raw = n_patches * (2 * d * d)
    return (raw * 5 + 3) // 4


def _apply_f2_matrix_rows(row_mask: int, mat: list[list[int]], n_blk: int) -> int:
    out = 0
    for blk in range(n_blk):
        sym = (row_mask >> (12 * blk)) & 0xFFF
        nsym = 0
        for i in range(12):
            bit = 0
            mi = mat[i]
            for j in range(12):
                if mi[j] and ((sym >> j) & 1):
                    bit ^= 1
            if bit:
                nsym |= 1 << i
        out |= nsym << (12 * blk)
    return out


# =====================================================================
# Circuit Gate & Cut Analyzer (`C77`, Path 1 N_min_xfer, Path 2 DAG)
# =====================================================================

def analyze_circuit_gates_and_cuts(
    qasm3: str,
    *,
    q_hot: int | None = None,
    s_data: int = 12,
) -> dict[str, Any]:
    """Parse OpenQASM 3.0 arithmetic circuit to extract exact gate counts, ASAP depths, and LRU cut count."""
    from ftqc_uncompute.adapters.qiskit_qasm3 import parse_qasm3_with_metadata

    circ, _meta = parse_qasm3_with_metadata(qasm3)
    q_max = max((max(op.qubits, default=-1) + 1 for op in circ.ops), default=0)
    q_alg = max(1, int(getattr(circ, "num_qubits", getattr(circ, "n_qubits", q_max)) or q_max))
    counts: dict[str, int] = {k: 0 for k in _ALL_GATE_KEYS}
    counts.update({"S": 0, "X": 0, "Z": 0, "R": 0, "COND_FIXUP": 0})

    qubit_ready_total = [0] * q_alg
    qubit_ready_cx = [0] * q_alg
    qubit_ready_ccz = [0] * q_alg
    qubit_ready_h = [0] * q_alg

    active_qubits: set[int] = set()
    op_qubit_seq: list[tuple[int, ...]] = []

    for op in circ.ops:
        k = op.kind
        if k in ("PUSH_CONDITION", "POP_CONDITION", "INFO_TAG", "DEBUG_PRINT"):
            continue
        qargs = tuple(int(q) for q in getattr(op, "qubits", ()))
        if not qargs:
            q_tuple = getattr(op, "targets", ()) + getattr(op, "controls", ())
            qargs = tuple(int(q) for q in q_tuple)

        if k == "Z_POW":
            red = op.angle % Fraction(2, 1)
            if red == Fraction(1, 4):
                counts["T"] += 1
            elif red == Fraction(7, 4):
                counts["TDG"] += 1
            elif red in (Fraction(1, 2), Fraction(3, 2)):
                counts["S"] += 1
            elif red == Fraction(1, 1):
                counts["Z"] += 1
        elif k in counts:
            counts[k] += 1
        if getattr(op, "condition", None) is not None:
            counts["COND_FIXUP"] += 1

        if qargs:
            active_qubits.update(qargs)
            op_qubit_seq.append(qargs)
            if k in ("CX", "CZ", "SWAP", "CCZ", "CCX", "CSWAP", "AND", "H", "HMR", "Z_POW", "X", "Z", "S", "R"):
                t_start = max((qubit_ready_total[q] for q in qargs if 0 <= q < q_alg), default=0) + 1
                for q in qargs:
                    if 0 <= q < q_alg:
                        qubit_ready_total[q] = t_start
            if k in ("CX", "CZ", "SWAP"):
                layer_inc = 3 if k == "SWAP" else 1
                t_c = max((qubit_ready_cx[q] for q in qargs if 0 <= q < q_alg), default=0) + layer_inc
                for q in qargs:
                    if 0 <= q < q_alg:
                        qubit_ready_cx[q] = t_c
            elif k in ("CCZ", "CCX", "CSWAP", "AND"):
                t_m = max((qubit_ready_ccz[q] for q in qargs if 0 <= q < q_alg), default=0) + 1
                for q in qargs:
                    if 0 <= q < q_alg:
                        qubit_ready_ccz[q] = t_m
            elif k in ("H", "HMR"):
                t_h = max((qubit_ready_h[q] for q in qargs if 0 <= q < q_alg), default=0) + 1
                for q in qargs:
                    if 0 <= q < q_alg:
                        qubit_ready_h[q] = t_h

    # Exact LRU cache simulation over hot surface ALU of capacity `cap_q`
    n_active = max(1, len(active_qubits))
    cap_q = max(3, int(q_hot)) if q_hot is not None else max(3, n_active)
    cache_order: list[int] = []
    transfers = 0
    for qargs in op_qubit_seq:
        for q in qargs:
            if q in cache_order:
                cache_order.remove(q)
                cache_order.append(q)
            else:
                if len(cache_order) >= cap_q:
                    cache_order.pop(0)
                    transfers += 1  # dirty writeback eviction
                cache_order.append(q)
                transfers += 1  # cold fetch load
    transfers += len(cache_order)  # final writeback of active working set

    d_cx = max(qubit_ready_cx, default=0)
    d_ccz = max(qubit_ready_ccz, default=0)
    d_h = max(qubit_ready_h, default=0)
    d_logical = max(qubit_ready_total, default=0)
    k_outer = max(2, (q_alg + s_data - 1) // s_data)

    return {
        "q_alg": q_alg,
        "active_qubits": len(active_qubits),
        "q_hot_capacity": cap_q,
        "k_outer": k_outer,
        "counts": counts,
        "D_CX": d_cx,
        "D_CCZ": d_ccz,
        "D_H": d_h,
        "D_logical": d_logical,
        "N_min_xfer": max(2 * len(active_qubits), transfers),
        "n_ccz_total": counts["CCZ"] + counts["CCX"] + counts["CSWAP"] + counts["AND"],
        "n_cx_total": counts["CX"] + counts["CZ"] + 3 * counts["SWAP"],
        "n_t_total": counts["T"] + counts["TDG"],
        "n_h_total": counts["H"] + counts["HMR"],
    }


# =====================================================================
# LG-1 Bridge Transfer Verifier (`C78`)
# =====================================================================

def _lookup_registry_entry(
    kind: str,
    *,
    p_needed: Fraction,
    noise: str,
    exact_params: dict[str, Any],
) -> tuple[str, str, dict[str, Any]] | None:
    """Find the tightest registered Organizers' Registry entry (`Physical_p >= p_needed`)."""
    from ftqc import registry as ftqc_reg

    reg = ftqc_reg._ACTIVE_REGISTRY
    if not isinstance(reg, dict):
        return None
    entries = reg.get("entries")
    if not isinstance(entries, dict):
        return None

    best: tuple[Fraction, int, str, str, dict[str, Any]] | None = None
    for reg_id, ent in entries.items():
        if not isinstance(ent, dict) or ent.get("kind") != kind:
            continue
        ep = ent.get("parameters")
        if not isinstance(ep, dict):
            continue
        if str(ep.get("noise", "")) != noise:
            continue
        ok = True
        for k, v in exact_params.items():
            if ep.get(k) != v:
                ok = False
                break
        if not ok:
            continue
        try:
            ep_p = Fraction(str(ep.get("physical_p", "0")))
        except (ValueError, ZeroDivisionError):
            continue
        if ep_p < p_needed:
            continue
        mgf_pref = 0 if (noise == "depolarizing" and ep.get("mgf_mode") == "bernoulli") else 1
        sha = str(ent.get("sha256", ""))
        if len(sha) != 64:
            continue
        cand = (ep_p, mgf_pref, reg_id, sha, dict(ep))
        if best is None or (cand[0], cand[1], cand[2]) < (best[0], best[1], best[2]):
            best = cand
    if best is None:
        return None
    return best[2], best[3], best[4]


def _eval_surface_patch_pair(
    d_hot: int,
    p: Fraction,
    dec_noise: str,
    eff_rates: dict[str, Fraction] | None,
    bridge_registry_id: str | None = None,
    bridge_registry_sha256: str | None = None,
    peierls_options: dict[str, Any] | None = None,
    max_rate: Fraction | None = None,
) -> tuple[Fraction, str]:
    from ftqc.registry import verify_registry_bound
    from .surface_magic_factory import _cached_surface_surgery_ler, _canonical_peierls_tuple, _canonical_rates_tuple

    chk_p = max_rate if max_rate is not None else max([p] + (list(eff_rates.values()) if eff_rates else []))
    if p == 0 and (eff_rates is None or all(v == 0 for v in eff_rates.values())):
        return Fraction(0, 1), "exact_zero_noise"
    if bridge_registry_id:
        _ent, payload, _sha = verify_registry_bound(
            kind="surface_peierls",
            reg_id=bridge_registry_id,
            expected_sha256=bridge_registry_sha256,
        )
        epar = _ent.get("parameters", {})
        if str(epar.get("circuit_kind", "")) != "patch_pair":
            raise ValueError(f"C78-BRIDGE-KIND: {bridge_registry_id!r} circuit_kind={epar.get('circuit_kind')!r} != 'patch_pair'")
        if int(epar.get("distance", 0)) < d_hot or int(epar.get("rounds", 0)) < d_hot:
            raise ValueError(f"C78-BRIDGE-DISTANCE: registry surface distance/rounds < d_hot={d_hot}")
        if str(epar.get("noise", "")) != dec_noise:
            raise ValueError(f"C78-BRIDGE-NOISE-MISMATCH: {epar.get('noise')!r} != {dec_noise!r}")
        if Fraction(str(epar.get("physical_p", "0"))) < chk_p:
            raise ValueError(f"C78-BRIDGE-UNDERPRICED-P: {epar.get('physical_p')!r} < {chk_p}")
        res = payload.get("result", payload)
        return _nonneg_rat(res.get("ler_hi_exact", res.get("ler_hi")), "bridge.ler_hi_exact"), "registry_surface_peierls"

    nr_strs = None if eff_rates is None else {k: _frac_str(v) for k, v in eff_rates.items()}
    nr_key = _canonical_rates_tuple(nr_strs)
    po_key = _canonical_peierls_tuple(peierls_options)
    ler = _cached_surface_surgery_ler(d_hot, d_hot, _frac_str(p), dec_noise, nr_key, po_key)
    return ler, "live_matching_peierls"


def verify_lg1_transfer(
    transfer_spec: dict[str, Any],
    p: Fraction,
    noise_model: str,
    *,
    outer_code: dict[str, int],
    noise_rates: dict[str, Fraction] | None = None,
    strict: bool = True,
    bb_blk_step_err: Fraction = Fraction(0, 1),
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Verify an LG-1 Steane/Pauli-frame bridge transfer between cold RS-BB memory and hot surface ALU."""
    _reject_floats(transfer_spec, "transfer_spec")
    n_outer = _pos_int(outer_code["n_outer"], "outer_code.n_outer")
    d_outer = _pos_int(outer_code["d_outer"], "outer_code.d_outer")

    d_hot = _pos_int(transfer_spec.get("d_hot", 0), "lg1_transfer.d_hot")
    if d_hot < 5:
        raise ValueError(f"C78-HOT-ALU-UNSHIELDED: d_hot={d_hot} < 5")

    w_blk = _pos_int(transfer_spec.get("w_blk", 0), "lg1_transfer.w_blk")
    if w_blk < d_outer:
        raise ValueError(f"C78-LG1-UNDERWEIGHT-SUPPORT: w_blk={w_blk} < d_outer={d_outer}")
    if strict and w_blk < n_outer:
        raise ValueError(f"C78-LG1-UNDERWEIGHT-SUPPORT: FIRE-1A requires w_blk >= n_outer ({w_blk} < {n_outer})")

    r_maj = _pos_int(transfer_spec.get("r_maj", 0), "lg1_transfer.r_maj")
    if r_maj < d_outer:
        raise ValueError(f"C78-MAJ-ROUNDS-INSUFFICIENT: r_maj={r_maj} < d_outer={d_outer}")
    if r_maj % 2 == 0 and not bool(transfer_spec.get("allow_even_r_maj", False)):
        raise ValueError(f"C78-EVEN-R-MAJ: even r_maj={r_maj} refused without allow_even_r_maj=True")
    if bool(transfer_spec.get("strict_gt_on_even", False)):
        raise ValueError("TIMELIKE-TIE-UNSOUND: strict > r_maj/2 forbidden on even r_maj")
    t_maj = (r_maj + 1) // 2

    b_batch = _pos_int(transfer_spec.get("b", 1), "lg1_transfer.b")
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    is_zero = p == 0 and (noise_rates is None or all(v == 0 for v in noise_rates.values()))

    if bool(transfer_spec.get("uncosted_cat_retry", False)) or str(transfer_spec.get("retry_pricing", "fixed_deadline")) == "mean_latency":
        raise ValueError("C70-UNCOSTED-CAT-RETRY: LG-1 bridge_bank must use finite retry_cap and fixed deadline")

    bank = transfer_spec.get("bridge_bank")
    if not isinstance(bank, dict):
        raise ValueError("C78-MISSING-BRIDGE-BANK: LG-1 transfer requires explicit RSBB-3 bridge_bank")
    if bool(bank.get("subnormalized", False)):
        raise ValueError("C70-UNCOSTED-CAT-RETRY: bridge_bank cannot be sub-normalized")
    b_cap = _pos_int(bank.get("retry_cap", 0), "bridge_bank.retry_cap")
    slots_per_bank = _pos_int(bank.get("slots_per_bank", 1), "bridge_bank.slots_per_bank")
    p_acc_lo = _nonneg_rat(bank.get("accept_prob_lower", "0"), "bridge_bank.accept_prob_lower")
    if p_acc_lo <= 0 or p_acc_lo > 1:
        raise ValueError(f"C78-BRIDGE-BANK-PACC: accept_prob_lower must be in (0, 1], got {p_acc_lo}")
    eps_br_cond = Fraction(0, 1) if is_zero else _nonneg_rat(bank.get("cond_error_upper", "0"), "bridge_bank.cond_error_upper")
    bank_qubits = _nonneg_int(bank.get("bank_qubits", 0), "bridge_bank.bank_qubits")
    bank_ticks = _pos_int(bank.get("bank_ticks", 20), "bridge_bank.bank_ticks")

    max_rate = max([p] + (list(noise_rates.values()) if noise_rates else []))
    eps_surf_br, prov_surf = _eval_surface_patch_pair(
        d_hot,
        p,
        dec_noise,
        noise_rates,
        transfer_spec.get("bridge_registry_id"),
        transfer_spec.get("bridge_registry_sha256"),
        peierls_options=peierls_options,
        max_rate=max_rate,
    )

    p_blk_step = Fraction(0, 1) if is_zero else max(
        bb_blk_step_err,
        _nonneg_rat(transfer_spec.get("p_blk_step_upper", "0"), "lg1_transfer.p_blk_step_upper"),
    )

    # FIRE-1B: strictly charge b * eps_surf_br + w_blk * p_blk_step + b * eps_br_cond
    if bool(transfer_spec.get("omit_b_surf_factor", False)):
        raise ValueError("C78-FIRE1B-OMITTED-B-SURF: batched bridge must charge b * eps_surf_br")

    q_rnd = Fraction(0, 1) if is_zero else min(
        Fraction(1, 1),
        Fraction(b_batch) * eps_br_cond + Fraction(w_blk) * p_blk_step + Fraction(b_batch) * eps_surf_br,
    )
    bank_exhaust = Fraction(0, 1) if is_zero else min(
        Fraction(1, 1),
        Fraction(b_batch * r_maj) * ((Fraction(1, 1) - p_acc_lo) ** (slots_per_bank * b_cap)),
    )
    if is_zero:
        maj_err = Fraction(0, 1)
    elif noise_model == "LS":
        maj_err = min(Fraction(1, 1), Fraction(comb(r_maj, t_maj)) * (q_rnd ** t_maj))
    else:
        maj_err = qrs.binom_tail_exact(r_maj, t_maj, q_rnd)

    transfer_err = min(Fraction(1, 1), bank_exhaust + maj_err)
    unit_ticks = _pos_int(transfer_spec.get("unit_ticks", max(bank_ticks, r_maj * 20)), "lg1_transfer.unit_ticks")
    min_req_bridge_q = b_batch * _nonneg_int(transfer_spec.get("phys_q_per_bb", 144), "lg1_transfer.phys_q_per_bb") + bank_qubits + _patch_qubits(d_hot, b_batch)
    decl_bridge_q = _pos_int(transfer_spec.get("bridge_qubits", min_req_bridge_q), "lg1_transfer.bridge_qubits")
    if decl_bridge_q < min_req_bridge_q:
        raise ValueError(f"C78-BRIDGE-QUBITS-UNDERPRICED: {decl_bridge_q} < {min_req_bridge_q}")

    return {
        "d_hot": d_hot,
        "w_blk": w_blk,
        "r_maj": r_maj,
        "t_maj": t_maj,
        "b": b_batch,
        "q_rnd_exact": q_rnd,
        "eps_surf_br_exact": eps_surf_br,
        "bank_exhaust_exact": bank_exhaust,
        "maj_err_exact": maj_err,
        "transfer_error_exact": transfer_err,
        "transfer_error_upper": _rat_up(transfer_err),
        "unit_ticks": unit_ticks,
        "bridge_qubits": decl_bridge_q,
        "provenance": prov_surf,
    }


# =====================================================================
# Path 2 Helpers: BB Fold-H Self-Dual F_{2^6} GRS & Two-Tier RS-CCZ
# =====================================================================

def _bb_fold_h_m_sigma(bb_code: str) -> list[list[int]]:
    code = fc_codes.load(bb_code)
    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise ValueError(f"Expected BB code for fold_h, got {bb_code!r}")
    l, m = int(meta["l"]), int(meta["m"])
    half_n = l * m
    n = code.n
    tau_perm = [
        (1 - q // half_n) * half_n + ((-((q % half_n) // m)) % l) * m + ((-((q % half_n) % m)) % m)
        for q in range(n)
    ]

    def perm_vec(v: int) -> int:
        out = 0
        for q in fgf2.supp(v):
            out |= 1 << tau_perm[q]
        return out

    ex, ez = fgf2.Echelon(code.hx), fgf2.Echelon(code.hz)
    raw_lx = [v for v in fgf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in fgf2.nullspace(code.hx, n) if ez.add(v)]
    lx, _lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    return [[fgf2.dot(perm_vec(lx[i]), lx[j]) for j in range(12)] for i in range(12)]


def verify_bb_fold_h_outer_code(
    outer_spec: dict[str, Any],
    fold_h_spec: dict[str, Any],
    *,
    bb_code: str = "bb72",
) -> dict[str, Any]:
    """Verify Path 2 Fold-H compatibility against alternating BB logical action M_sigma != I_12."""
    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

    _reject_floats(outer_spec, "outer_code")
    _reject_floats(fold_h_spec, "fold_h")
    code_obj = load_uhr_css_code(bb_code)
    is_bb = (getattr(code_obj, "meta", {}) or {}).get("family") == "bb"
    fh_mode = str(fold_h_spec.get("mode", ""))
    s_data = _pos_int(outer_spec.get("s_data", 12), "outer_code.s_data")
    n_outer = _pos_int(outer_spec["n_outer"], "outer_code.n_outer")
    d_outer = _pos_int(outer_spec["d_outer"], "outer_code.d_outer")

    if fh_mode == "self_dual_f64":
        if not is_bb:
            raise ValueError(
                f"C80-NON-SELF-DUAL-FOLD-H: self_dual_f64 requires alternating BB code, got {bb_code!r}"
            )
        m_bb = _bb_fold_h_m_sigma(bb_code)
        ident = [[1 if i == j else 0 for j in range(12)] for i in range(12)]
        if m_bb == ident:
            raise ValueError(f"Internal error: expected alternating M_sigma != I_12 on {bb_code}")

    if fh_mode == "self_dual_f64":
        if s_data != 12 or n_outer > 64:
            raise ValueError(
                f"C80-NON-SELF-DUAL-FOLD-H: self_dual_f64 requires s_data=12 and n_outer <= 64, got s={s_data}, n={n_outer}"
            )
        alphas = fold_h_spec.get("alphas")
        vs = fold_h_spec.get("vs")
        f12 = gf2s_field(12)
        sub64 = {x for x in range(1, f12.q) if f12.frobenius(x, 6) == x}
        sub64_all = sub64 | {0}
        if len(sub64) != 63:
            raise RuntimeError("GF(2^6) subfield search inside GF(2^12) failed")

        if alphas is None or vs is None:
            alphas_use = sorted(sub64)[:n_outer]
            vs_use = []
            for i in range(n_outer):
                prod = 1
                for j in range(n_outer):
                    if j != i:
                        prod = f12.mul(prod, alphas_use[i] ^ alphas_use[j])
                vs_use.append(f12.pow(f12.inv(prod), 1 << 11))
        else:
            alphas_use = [int(a) for a in alphas]
            vs_use = [int(v) for v in vs]
            if len(alphas_use) != n_outer or len(set(alphas_use)) != n_outer:
                raise ValueError("C80-NON-SELF-DUAL-FOLD-H: alphas must be n_outer distinct elements")
            if any(a not in sub64_all for a in alphas_use) or any(v not in sub64 for v in vs_use):
                raise ValueError("C80-NON-SELF-DUAL-FOLD-H: alphas and vs must lie in subfield F_{2^6} (with v_i != 0)")

        qrs_out = qrs.canonical_rs_code(
            12, n_outer, d_outer, basis_mode="non_normal_self_dual", alphas=alphas_use, vs=vs_use
        )
        if qrs_out["us"] != qrs_out["vs"] or qrs_out["hx"] != qrs_out["hz"]:
            raise ValueError("C80-NON-SELF-DUAL-FOLD-H: u_i != v_i or H_X != H_Z for Fold-H outer code")

        b0 = f12.build_non_normal_self_dual_basis()
        t_phi6 = [[f12.trace(f12.mul(b0[mu], f12.frobenius(b0[nu], 6))) for nu in range(12)] for mu in range(12)]
        ez = fgf2.Echelon(qrs_out["hz"])
        if not all(_apply_f2_matrix_rows(row, t_phi6, n_outer) in ez for row in qrs_out["hx"]):
            raise ValueError("C80-NON-SELF-DUAL-FOLD-H: outer code not preserved by BB Fold-H T_{phi^6} action")

        return {
            "mode": "self_dual_f64",
            "bb_code": bb_code,
            "m_sigma_alternating": True,
            "self_dual_f64_verified": True,
            "ancilla_blocks": 0,
            "unit_error_exact": Fraction(0, 1),
        }

    if fh_mode == "psi_cz_teleport":
        _cached_canonical_rs_code(s_data, n_outer, d_outer, str(outer_spec.get("basis_mode", "self_dual")))
        anc_blks = _pos_int(fold_h_spec.get("ancilla_blocks", 0), "fold_h.ancilla_blocks")
        if anc_blks < n_outer:
            raise ValueError(f"C80-FOLD-H-TELEPORT-ANCILLA: ancilla_blocks={anc_blks} < n_outer={n_outer}")
        cat_rounds = _pos_int(fold_h_spec.get("cat_verify_rounds", 0), "fold_h.cat_verify_rounds")
        if cat_rounds < d_outer:
            raise ValueError(f"C80-FOLD-H-CAT-VERIFY: cat_verify_rounds={cat_rounds} < d_outer={d_outer}")
        unit_err = _nonneg_rat(fold_h_spec.get("psi_cz_error_upper", "0"), "fold_h.psi_cz_error_upper")
        return {
            "mode": "psi_cz_teleport",
            "bb_code": bb_code,
            "m_sigma_alternating": bool(is_bb),
            "ancilla_blocks": anc_blks,
            "cat_verify_rounds": cat_rounds,
            "unit_error_exact": unit_err,
        }

    raise ValueError(
        f"C80-NON-SELF-DUAL-FOLD-H: fold_h.mode must be 'self_dual_f64' or 'psi_cz_teleport', got {fh_mode!r}"
    )


def certify_two_tier_rs_ccz_factory(
    factory_spec: dict[str, Any],
    p_inner_ccz: Fraction,
    p_tcx_blk: Fraction,
    *,
    outer_code: dict[str, int],
    p_mem_blk: Fraction = Fraction(0, 1),
    strict: bool = True,
) -> dict[str, Any]:
    """Certify LG-3 two-tier outer [8,1,2]_8 over F_8[x] RS-CCZ distillation factory."""
    _reject_floats(factory_spec, "factory_spec")
    k_outer = _pos_int(outer_code["n_outer"] - 2 * (outer_code["d_outer"] - 1), "k_outer")
    n_outer = _pos_int(outer_code["n_outer"], "n_outer")
    d_outer = _pos_int(outer_code["d_outer"], "d_outer")

    scheme = str(factory_spec.get("scheme", ""))
    if scheme != "two-tier-rs-ccz":
        raise ValueError(f"C79-INVALID-PATH2-MAGIC: Path 2 requires 'two-tier-rs-ccz', got {scheme!r}")
    if bool(factory_spec.get("same_shot_multi_ccz", False)) or not bool(factory_spec.get("cross_factory_interleaved", True)):
        raise ValueError(
            "C79-SAME-SHOT-CCZ-CORRELATION: 64T->2CCZ inside single [8,1,2]_8 block forbidden; require cross-factory interleaving"
        )

    s_data = _pos_int(factory_spec.get("s_data", 12), "two_tier_rs_ccz.s_data")
    k_reg = _pos_int(factory_spec.get("K_reg", 0), "two_tier_rs_ccz.K_reg")
    req_k_reg = s_data * k_outer
    if k_reg < req_k_reg:
        raise ValueError(f"C79-UNDERPROVISIONED-RS-CCZ: K_reg={k_reg} < {s_data}*k_outer={req_k_reg}")

    l_out = _nonneg_int(factory_spec.get("outer_stages", 1), "two_tier_rs_ccz.outer_stages")
    if l_out > 5:
        raise ValueError(f"outer_stages={l_out} exceeds supported [0, 1, 2, 3, 4, 5]")

    w_inj = _pos_int(factory_spec.get("tier1_injection_weight", d_outer), "two_tier_rs_ccz.tier1_injection_weight")
    if strict and w_inj < d_outer:
        raise ValueError(f"C79-UNDERCOSTED-TIER1-INJECTION: tier1_injection_weight={w_inj} < d_outer={d_outer}")

    p_in = min(Fraction(1, 1), max(Fraction(0, 1), p_inner_ccz))
    p_mem = max(Fraction(0, 1), p_mem_blk)
    is_zero = p_in == 0 and p_tcx_blk == 0 and p_mem == 0
    eps_rs_ec = Fraction(0, 1) if is_zero else qrs.rs_tier1_space_failure(n_outer, d_outer, p_tcx_blk, noise_model="LS")
    eps_cliff_unit = Fraction(0, 1) if is_zero else min(
        Fraction(1, 1),
        max(
            _nonneg_rat(factory_spec.get("outer_clifford_error_upper", "0"), "outer_clifford_error_upper"),
            eps_rs_ec,
        ),
    )
    anc_bank_err = Fraction(0, 1) if is_zero else _nonneg_rat(factory_spec.get("ancilla_bank_error_upper", "0"), "ancilla_bank_error_upper")
    bank_retry_cap = _pos_int(factory_spec.get("bank_retry_cap", 6), "two_tier_rs_ccz.bank_retry_cap")
    bank_p_acc = _nonneg_rat(factory_spec.get("bank_accept_prob_lower", "999/1000"), "two_tier_rs_ccz.bank_accept_prob_lower")
    if bank_p_acc <= 0 or bank_p_acc > 1:
        raise ValueError("C70-UNCOSTED-CAT-RETRY: two_tier_rs_ccz bank_accept_prob_lower must be in (0, 1]")

    # Per-symbol Tier-1 raw infidelity after FT outer |0> prep + w_inj tcx injections + destructive X + RS EC
    p_raw_sym = Fraction(0, 1) if is_zero else min(
        Fraction(1, 1),
        p_in + Fraction(3 * w_inj, 1) * p_tcx_blk + Fraction(3, 1) * p_mem + Fraction(3, 1) * eps_rs_ec,
    )
    clifford_twirl = bool(factory_spec.get("clifford_twirl", True))
    eps_cliff_stage = min(Fraction(1, 1), Fraction(7, 1) * eps_cliff_unit) if clifford_twirl else eps_cliff_unit

    def _stoch_step(p_s: Fraction, cliff_stage: Fraction, k_out: int) -> tuple[Fraction, Fraction]:
        if p_s == 0:
            return max(Fraction(0, 1), Fraction(1, 1) - cliff_stage), cliff_stage
        p_acc_sym_raw = (Fraction(1, 1) - p_s) ** 8
        p_acc_joint = max(Fraction(0, 1), (p_acc_sym_raw ** k_out) - cliff_stage)
        if p_acc_sym_raw <= 0:
            return Fraction(0, 1), Fraction(1, 1)
        p_fail_sym_raw = sum(
            (Fraction(comb(8, w)) * (p_s ** w) * ((Fraction(1, 1) - p_s) ** (8 - w)) for w in range(2, 9)),
            Fraction(0, 1),
        )
        next_sym_err = _ceil_frac(min(Fraction(1, 1), p_fail_sym_raw / p_acc_sym_raw + cliff_stage))
        return p_acc_joint, next_sym_err

    def _coh_step(err_in: Fraction, cliff_stage: Fraction) -> tuple[Fraction, Fraction]:
        if err_in == 0:
            return max(Fraction(0, 1), Fraction(1, 1) - cliff_stage), cliff_stage
        u_s = _ceil_sqrt_frac(err_in)
        tail = sum((Fraction(comb(8, w)) * (u_s ** w) for w in range(2, 9)), Fraction(0, 1))
        err_coh = _ceil_frac(min(Fraction(1, 1), tail * tail))
        p_acc = max(Fraction(0, 1), ((Fraction(1, 1) - err_in) ** 4 - tail) ** 2 - cliff_stage)
        return p_acc, min(Fraction(1, 1), err_coh + cliff_stage)

    if l_out == 0:
        p_acc_final = Fraction(1, 1)
        n_banks = 0
        out_err = min(Fraction(1, 1), Fraction(k_outer, 1) * p_raw_sym + eps_cliff_unit)
    else:
        accs: list[Fraction] = []
        if clifford_twirl:
            cur_sym_err = p_raw_sym
            for s_idx in range(1, l_out + 1):
                p_acc_s, cur_sym_err = _stoch_step(cur_sym_err, eps_cliff_stage, k_outer)
                if strict and p_acc_s <= 0:
                    raise ValueError(f"C79-RS8-PACC-ZERO: stage-{s_idx} outer [8,1,2]_8 acceptance <= 0")
                accs.append(p_acc_s)
        else:
            cur_err = min(Fraction(1, 1), Fraction(k_outer, 1) * p_raw_sym)
            for s_idx in range(1, l_out + 1):
                p_acc_s, cur_err = _coh_step(cur_err, eps_cliff_stage)
                if strict and p_acc_s <= 0:
                    raise ValueError(f"C79-RS8-PACC-ZERO: stage-{s_idx} outer [8,1,2]_8 acceptance <= 0")
                accs.append(p_acc_s)
        p_acc_final = min(accs)
        if strict and (not is_zero) and bank_p_acc > p_acc_final:
            raise ValueError(
                f"C79-OVERSTATED-BANK-PACC: bank_accept_prob_lower={bank_p_acc} > exact p_acc_joint={p_acc_final}"
            )
        # HS-5 8-ary tree union bound across l_out stages: (8^l_out - 1)/7 banks and one fewer lower clifford
        n_banks = (8 ** l_out - 1) // 7
        n_lower_cliffs = n_banks - 1
        bank_exhaust_unit = Fraction(0, 1) if is_zero else min(
            Fraction(1, 1),
            (Fraction(1, 1) - bank_p_acc) ** bank_retry_cap,
        )
        eps_bank_unit = min(Fraction(1, 1), anc_bank_err + bank_exhaust_unit)
        lead_err = min(Fraction(1, 1), Fraction(k_outer, 1) * cur_sym_err) if clifford_twirl else cur_err
        out_err = min(
            Fraction(1, 1),
            lead_err + Fraction(n_lower_cliffs, 1) * eps_cliff_stage + Fraction(n_banks, 1) * eps_bank_unit,
        )

    phys_q_per_bb = _pos_int(factory_spec.get("phys_q_per_blk", factory_spec.get("phys_q_per_bb", 144)), "phys_q_per_bb")
    p_in_conc = _pos_int(
        factory_spec.get("inner_parallel_factories", 1 if l_out == 0 else min(8, 8 ** l_out)),
        "two_tier_rs_ccz.inner_parallel_factories",
    )
    min_outer_triples = 1 if l_out == 0 else (7 * l_out + 1) + bank_retry_cap
    inner_unit_q = _nonneg_int(factory_spec.get("inner_factory_unit_qubits", 0), "inner_factory_unit_qubits")
    min_fac_q = 3 * min_outer_triples * n_outer * phys_q_per_bb + p_in_conc * inner_unit_q
    decl_fac_q = _pos_int(factory_spec.get("unit_qubits", min_fac_q), "two_tier_rs_ccz.unit_qubits")
    if decl_fac_q < min_fac_q:
        raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: two_tier_rs_ccz unit_qubits={decl_fac_q} < {min_fac_q}")

    inner_unit_t = _nonneg_int(factory_spec.get("inner_factory_unit_ticks", 0), "inner_factory_unit_ticks")
    t_tcx_fac = _nonneg_int(factory_spec.get("t_tcx", 21), "two_tier_rs_ccz.t_tcx")
    raw_triples = (8 ** l_out) * k_outer
    raw_inner_cycles = (raw_triples + p_in_conc - 1) // p_in_conc
    t_mem_floor = _pos_int(factory_spec.get("t_mem", 20), "two_tier_rs_ccz.t_mem")
    min_fac_t = max(
        t_mem_floor,
        raw_inner_cycles * inner_unit_t
        + ((raw_triples * w_inj * t_tcx_fac + p_in_conc - 1) // p_in_conc)
        + n_banks * 2 * t_tcx_fac,
    )
    decl_fac_t = _pos_int(factory_spec.get("unit_ticks", min_fac_t), "two_tier_rs_ccz.unit_ticks")
    if decl_fac_t < min_fac_t:
        raise ValueError(f"FACTORY-LATENCY-MISMATCH: two_tier_rs_ccz unit_ticks={decl_fac_t} < {min_fac_t}")

    return {
        "scheme": "two-tier-rs-ccz",
        "outer_stages": l_out,
        "K_reg": k_reg,
        "p_raw_sym_exact": p_raw_sym,
        "p_acc_joint_exact": p_acc_final,
        "output_error_exact": out_err,
        "output_error_upper": _rat_up(out_err),
        "accept_prob_lower": _rat_down(p_acc_final),
        "accept_prob_lower_exact": p_acc_final,
        "unit_qubits": decl_fac_q,
        "unit_ticks": decl_fac_t,
        "outputs_per_batch": s_data * k_outer,
    }


# =====================================================================
# End-to-End Path 1 & Path 2 Spec Verifiers
# =====================================================================

def _verify_path1_or_path2_terms(
    terms: list[dict[str, Any]],
    p: Fraction,
    noise_model: str,
    dec_cfg: dict[str, Any],
    eff_rates: dict[str, Fraction],
    *,
    strict: bool,
) -> dict[str, Any]:
    from ftqc.registry import verify_registry_bound, verify_registry_cluster_term

    is_zero = p == 0 and all(v == 0 for v in eff_rates.values())
    by_role: dict[str, Fraction] = {}
    counts_by_role: dict[str, int] = {}
    min_r_cert: int | None = None
    max_phys_blk = 0
    summaries: list[dict[str, Any]] = []

    for idx, ct in enumerate(terms):
        reg_id = ct.get("registry_id")
        if not isinstance(reg_id, str) or not reg_id:
            raise ValueError(f"C69-CLUSTER-UNVERIFIED: certified_cluster_terms[{idx}] missing registry_id")
        cnt = _pos_int(ct.get("count", 1), f"certified_cluster_terms[{idx}].count")
        role = str(ct.get("role", "data_window"))

        if is_zero:
            _e, payload, sha = verify_registry_bound(
                kind="cluster_cert", reg_id=reg_id, expected_sha256=ct.get("registry_sha256")
            )
            ler_t = Fraction(0, 1)
            _p_res = payload.get("result", payload) if isinstance(payload, dict) else {}
            _qs_e = _e.get("qldpc_study", {}) if isinstance(_e.get("qldpc_study"), dict) else {}
            r_cert = int(_p_res.get("certified_component_radius", _p_res.get("r_cert", 2)))
            n_phys_blk = int(_e.get("physical_qubits_per_block", _p_res.get("physical_qubits_per_block", 0)))
            w_ticks_t = int(ct.get("window_ticks", _e.get("window_ticks", _p_res.get("window_ticks", 21 if role == "tcx_gate" else 20))))
            vcr_code = _e.get("code") or _p_res.get("code") or _qs_e.get("code") or ct.get("code")
            vcr_sec = str(_e.get("sector") or _p_res.get("sector") or _qs_e.get("sector") or ct.get("sector") or "XZ").upper()
            subthresh = True
        else:
            vcr = verify_registry_cluster_term(
                ct,
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=eff_rates,
            )
            ler_t = Fraction(vcr["ler_exact"])
            sha = str(vcr["sha256"])
            r_cert = int(vcr["r_cert"])
            n_phys_blk = int(vcr.get("physical_qubits_per_block", 0))
            w_ticks_reg = vcr.get("window_ticks")
            if str(vcr.get("model_scope", "")) == "circuit" and w_ticks_reg is not None and int(w_ticks_reg) >= 2:
                if ct.get("window_ticks") is not None and int(ct["window_ticks"]) > int(w_ticks_reg):
                    raise ValueError(
                        f"WINDOW-TICKS-INFLATED: term {reg_id!r} window_ticks={ct['window_ticks']} > certified {w_ticks_reg}"
                    )
                w_ticks_t = int(w_ticks_reg)
            else:
                max_static_wt = int(w_ticks_reg) if (w_ticks_reg is not None and int(w_ticks_reg) >= 2) else 20
                decl_wt = int(ct.get("window_ticks", max_static_wt))
                if decl_wt > max_static_wt:
                    raise ValueError(
                        f"WINDOW-TICKS-INFLATED: term {reg_id!r} window_ticks={decl_wt} > allowed {max_static_wt}"
                    )
                w_ticks_t = decl_wt
            vcr_code = vcr.get("code") or ct.get("code")
            vcr_sec = str(vcr.get("sector") or ct.get("sector") or "XZ").upper()
            subthresh = bool(vcr["asymptotic_subthreshold"])
            if strict and not subthresh:
                raise ValueError(f"ABOVE-KP-THRESHOLD: registry term {reg_id!r} not subthreshold at p={p}")

        if r_cert < 1:
            raise ValueError(f"CLUSTER-ORDER-TOO-SMALL: {reg_id!r} r_cert={r_cert}")
        min_r_cert = r_cert if min_r_cert is None else min(min_r_cert, r_cert)
        max_phys_blk = max(max_phys_blk, n_phys_blk)
        by_role[role] = by_role.get(role, Fraction(0, 1)) + cnt * ler_t
        counts_by_role[role] = counts_by_role.get(role, 0) + cnt
        summaries.append({
            "registry_id": reg_id,
            "sha256": sha,
            "role": role,
            "count": cnt,
            "r_cert": r_cert,
            "ler_exact": ler_t,
            "ler_upper": "0" if is_zero else str(ler_t),
            "unit_ler_hi": "0" if is_zero else str(ler_t),
            "window_ticks": w_ticks_t,
            "sector": vcr_sec,
            "code": vcr_code,
            "physical_qubits_per_block": n_phys_blk,
            "asymptotic_subthreshold": subthresh,
        })

    return {
        "by_role_err": by_role,
        "counts_by_role": counts_by_role,
        "min_r_cert": min_r_cert or 1,
        "max_phys_blk": max_phys_blk,
        "summaries": summaries,
    }


def verify_path1_fetch_alu(
    ft_spec: dict[str, Any],
    p: Fraction,
    noise_model: str,
    sched_info: dict[str, Any],
    closed_box: bool,
    *,
    strict: bool,
    eff_rates: dict[str, Fraction],
    verify_magic_fn: Any,
    strict_v4: bool = False,
) -> tuple[Fraction, dict[str, Any]]:
    """Verify Path 1 (Cold RS-BB Archive + LG-1 Bridge + Hot 2D Surface ALU)."""
    from .surface_magic_factory import (
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
    )

    _reject_floats(ft_spec, "ft_bound")
    is_zero = p == 0 and all(v == 0 for v in eff_rates.values())
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    po = ft_spec.get("peierls_options")
    if po is not None and not isinstance(po, dict):
        raise ValueError("ft_bound.peierls_options must be a dict")
    po_key = _canonical_peierls_tuple(po)

    outer = ft_spec.get("outer_code")
    if not isinstance(outer, dict):
        raise ValueError("concat-rs-bb requires outer_code")
    s_data = _pos_int(outer.get("s_data", 12), "outer_code.s_data")
    n_outer = _pos_int(outer["n_outer"], "outer_code.n_outer")
    d_outer = _pos_int(outer["d_outer"], "outer_code.d_outer")
    _cached_canonical_rs_code(s_data, n_outer, d_outer, str(outer.get("basis_mode", "self_dual")))

    lgl = ft_spec.get("logical_gate_lowering")
    if not isinstance(lgl, dict) or str(lgl.get("path", "")) != "path1_fetch_alu":
        raise ValueError("C77-UNCOSTED-OUTER-LOGICAL-GATE: Path 1 requires logical_gate_lowering.path='path1_fetch_alu'")

    dec_cfg = ft_spec.get("decoder", {"algorithm": "equivariant_localized", "detector_range": 2})
    terms = ft_spec.get("certified_cluster_terms")
    if not isinstance(terms, list) or not terms:
        raise ValueError("C69-CLUSTER-UNVERIFIED: Path 1 requires cold BB certified_cluster_terms")
    tinfo = _verify_path1_or_path2_terms(terms, p, noise_model, dec_cfg, eff_rates, strict=strict)

    d_ticks = int(sched_info.get("D_ticks", 0))
    total_cold_wins = tinfo["counts_by_role"].get("data_window", 0)
    t_cold_win = max([int(s["window_ticks"]) for s in tinfo["summaries"] if s["role"] == "data_window"], default=20)
    if strict and d_ticks > 0:
        req_cold_wins = 2 * n_outer * ((d_ticks + t_cold_win - 1) // t_cold_win)
        if total_cold_wins < req_cold_wins:
            raise ValueError(
                f"INSUFFICIENT-CLUSTER-WINDOWS: cold data_window count {total_cold_wins} < {req_cold_wins}"
            )

    num_ec = _pos_int(ft_spec.get("num_ec_cycles", 1), "num_ec_cycles")
    data_win_err = tinfo["by_role_err"].get("data_window", Fraction(0, 1))
    p_blk_epoch = Fraction(0, 1) if is_zero else min(Fraction(1, 1), data_win_err / Fraction(n_outer * num_ec))
    outer_cold_err = Fraction(0, 1) if is_zero else min(
        Fraction(1, 1),
        Fraction(num_ec) * qrs.rs_tier1_space_failure(n_outer, d_outer, p_blk_epoch, noise_model=noise_model),
    )

    # LG-1 bridge transfer check
    lg1_spec = lgl.get("lg1_transfer")
    if not isinstance(lg1_spec, dict):
        raise ValueError("C78-MISSING-LG1-TRANSFER: Path 1 requires logical_gate_lowering.lg1_transfer")
    calls_decl = _pos_int(ft_spec.get("calls", 1), "calls")
    n_xfer_decl = _pos_int(lgl.get("n_transfers", 0), "logical_gate_lowering.n_transfers")
    min_xfer_per_call = _pos_int(lgl.get("n_min_xfer_per_call", 1), "logical_gate_lowering.n_min_xfer_per_call")
    if n_xfer_decl < calls_decl * min_xfer_per_call:
        raise ValueError(f"C78-INSUFFICIENT-TRANSFERS: n_transfers={n_xfer_decl} < {calls_decl * min_xfer_per_call}")

    bb_step_err = Fraction(0, 1)
    if not is_zero and tinfo["summaries"]:
        bb_step_err = max(s["ler_exact"] for s in tinfo["summaries"])
    lg1_res = verify_lg1_transfer(
        lg1_spec,
        p,
        noise_model,
        outer_code={"n_outer": n_outer, "d_outer": d_outer},
        noise_rates=eff_rates,
        strict=strict,
        bb_blk_step_err=bb_step_err,
        peierls_options=po,
    )
    xfer_err_total = min(Fraction(1, 1), Fraction(n_xfer_decl) * lg1_res["transfer_error_exact"])

    # Hot 2D surface ALU check (`d_hot >= 5`, `matching_peierls`)
    hot_alu = lgl.get("hot_alu")
    if not isinstance(hot_alu, dict):
        raise ValueError("C78-MISSING-HOT-ALU: Path 1 requires logical_gate_lowering.hot_alu")
    d_hot = _pos_int(hot_alu.get("d_hot", 0), "hot_alu.d_hot")
    if d_hot < 5:
        raise ValueError(f"C78-HOT-ALU-UNSHIELDED: hot_alu.d_hot={d_hot} < 5")
    if d_hot != lg1_res["d_hot"]:
        raise ValueError(f"C78-HOT-ALU-MISMATCH: hot_alu.d_hot={d_hot} != lg1_transfer.d_hot={lg1_res['d_hot']}")
    q_hot = _pos_int(hot_alu.get("q_hot", 0), "hot_alu.q_hot")
    n_alu_cliff_wins = _pos_int(hot_alu.get("clifford_windows", 1), "hot_alu.clifford_windows")
    n_alu_mem_wins = _nonneg_int(hot_alu.get("memory_windows", q_hot), "hot_alu.memory_windows")

    if is_zero:
        hot_alu_err = Fraction(0, 1)
    else:
        from ftqc.registry import verify_registry_bound

        max_rate = max([p] + list(eff_rates.values()))
        nr_strs = {k: _frac_str(v) for k, v in eff_rates.items()}
        nr_key = _canonical_rates_tuple(nr_strs)

        surg_rid = hot_alu.get("surgery_registry_id")
        if isinstance(surg_rid, str) and surg_rid:
            _se, spay, _ssha = verify_registry_bound(
                kind="surface_peierls", reg_id=surg_rid, expected_sha256=hot_alu.get("surgery_registry_sha256")
            )
            spar = _se.get("parameters", {})
            if str(spar.get("circuit_kind", "")) != "patch_pair" or int(spar.get("distance", 0)) < d_hot or int(spar.get("rounds", 0)) < d_hot:
                raise ValueError(f"C78-HOT-ALU-REGISTRY: {surg_rid!r} incompatible with patch_pair d_hot={d_hot}")
            if str(spar.get("noise", "")) != dec_noise or Fraction(str(spar.get("physical_p", "0"))) < max_rate:
                raise ValueError(f"C78-HOT-ALU-REGISTRY: {surg_rid!r} noise/p < {dec_noise}/{max_rate}")
            sres = spay.get("result", spay)
            eps_surg = _nonneg_rat(sres.get("ler_hi_exact", sres.get("ler_hi")), "hot_alu.surgery_ler")
        else:
            eps_surg = _cached_surface_surgery_ler(d_hot, d_hot, _frac_str(p), dec_noise, nr_key, po_key)

        mem_rid = hot_alu.get("memory_registry_id")
        if isinstance(mem_rid, str) and mem_rid:
            _me, mpay, _msha = verify_registry_bound(
                kind="surface_peierls", reg_id=mem_rid, expected_sha256=hot_alu.get("memory_registry_sha256")
            )
            mpar = _me.get("parameters", {})
            if str(mpar.get("circuit_kind", "")) != "surface_memory" or int(mpar.get("distance", 0)) < d_hot or int(mpar.get("rounds", 0)) < d_hot:
                raise ValueError(f"C78-HOT-ALU-REGISTRY: {mem_rid!r} incompatible with surface_memory d_hot={d_hot}")
            if str(mpar.get("noise", "")) != dec_noise or Fraction(str(mpar.get("physical_p", "0"))) < max_rate:
                raise ValueError(f"C78-HOT-ALU-REGISTRY: {mem_rid!r} noise/p < {dec_noise}/{max_rate}")
            mres = mpay.get("result", mpay)
            eps_mem = _nonneg_rat(mres.get("ler_hi_exact", mres.get("ler_hi")), "hot_alu.memory_ler")
        else:
            eps_mem = _cached_surface_memory_ler(d_hot, d_hot, _frac_str(p), dec_noise, nr_key, po_key)
        hot_alu_err = min(Fraction(1, 1), Fraction(n_alu_cliff_wins) * eps_surg + Fraction(n_alu_mem_wins) * eps_mem)

    # C79: magic factories feed hot ALU (never direct 2D injection into unbridged RS)
    if bool(ft_spec.get("direct_magic_into_multi_block_rs", False)):
        raise ValueError("C79-DIRECT-MAGIC-INJECTION-INTO-RS: Path 1 magic must feed hot surface ALU only")
    try:
        magic_err, derived_facs = verify_magic_fn(
            ft_spec, p, noise_model, eff_rates, sched_info, closed_box, strict, strict_v4=strict_v4
        )
    except TypeError:
        magic_err, derived_facs = verify_magic_fn(ft_spec, p, noise_model, eff_rates, sched_info, closed_box, strict)

    # Space accounting: Q_peak >= Q_cold + Q_hot + Q_bridge + Q_fac
    phys_q_per_bb = max(144, tinfo["max_phys_blk"])
    q_cold = n_outer * phys_q_per_bb
    q_hot_phys = _patch_qubits(d_hot, q_hot)
    q_bridge = lg1_res["bridge_qubits"]
    q_fac = int(sched_info.get("peak_factory_qubits", 0))
    if not q_fac:
        q_fac = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
    q_peak = int(sched_info.get("Q_peak", 0))
    min_q_peak = q_cold + q_hot_phys + q_bridge + q_fac
    if strict and q_peak < min_q_peak:
        raise ValueError(
            f"C78-SPACE-UNDERPRICED: Q_peak={q_peak} < Q_cold({q_cold})+Q_hot({q_hot_phys})+Q_bridge({q_bridge})+Q_fac({q_fac})={min_q_peak}"
        )

    retry_tail = Fraction(0, 1) if is_zero else (sched_info.get("retry_exhaustion_upper", Fraction(0, 1)) + Fraction(n_xfer_decl) * lg1_res["bank_exhaust_exact"])
    total_ft = min(Fraction(1, 1), outer_cold_err + xfer_err_total + hot_alu_err + magic_err + retry_tail)

    eng_out = str(ft_spec.get("engine", "concat-rs-bb"))
    res_ft = {
        "engine": eng_out,
        "mode": "path1_fetch_alu",
        "path": "path1_fetch_alu",
        "noise_model": noise_model,
        "physical_p": str(p),
        "outer_code": {"s_data": s_data, "n_outer": n_outer, "k_outer": n_outer - 2 * (d_outer - 1), "d_outer": d_outer},
        "certified_cluster_terms": [{k: v for k, v in s.items() if k != "ler_exact"} for s in tinfo["summaries"]],
        "lg1_transfer": {k: v for k, v in lg1_res.items() if not isinstance(v, Fraction)},
        "hot_alu": {"d_hot": d_hot, "q_hot": q_hot, "hot_alu_qubits": q_hot_phys, "hot_alu_error_upper": _rat_up(hot_alu_err)},
        "qldpc_factories": derived_facs,
        "data_qubits": q_cold + q_hot_phys,
        "surgery_bridge_qubits": q_bridge,
        "factory_qubits": q_fac,
        "cluster_error_upper": "0" if is_zero else _rat_up(outer_cold_err),
        "outer_error_upper": "0" if is_zero else _rat_up(outer_cold_err),
        "transfer_error_upper": "0" if is_zero else _rat_up(xfer_err_total),
        "hot_alu_error_upper": "0" if is_zero else _rat_up(hot_alu_err),
        "magic_error_upper": "0" if is_zero else _rat_up(magic_err),
        "ancilla_error_upper": "0",
        "retry_exhaustion_upper": "0" if is_zero else _rat_up(retry_tail),
        "effective_fault_order": min(d_outer * (tinfo["min_r_cert"] + 1), (d_hot + 1) // 2),
    }
    return total_ft, res_ft


def verify_path2_transversal_rs(
    ft_spec: dict[str, Any],
    p: Fraction,
    noise_model: str,
    sched_info: dict[str, Any],
    closed_box: bool,
    *,
    strict: bool,
    eff_rates: dict[str, Fraction],
    strict_v4: bool = False,
) -> tuple[Fraction, dict[str, Any]]:
    """Verify Path 2 (Transversal BB tcx/fold_H + self-dual F_{2^6} GRS / |Psi_CZ> + two-tier RS-CCZ)."""
    _reject_floats(ft_spec, "ft_bound")
    is_zero = p == 0 and all(v == 0 for v in eff_rates.values())

    outer = ft_spec.get("outer_code")
    if not isinstance(outer, dict):
        raise ValueError("concat-rs-bb requires outer_code")
    s_data = _pos_int(outer.get("s_data", 12), "outer_code.s_data")
    n_outer = _pos_int(outer["n_outer"], "outer_code.n_outer")
    d_outer = _pos_int(outer["d_outer"], "outer_code.d_outer")
    k_outer = n_outer - 2 * (d_outer - 1)
    if d_outer < 3 or k_outer < 1 or n_outer > (1 << s_data):
        raise ValueError(f"Invalid outer GRS parameters (s={s_data}, n={n_outer}, d={d_outer})")

    lgl = ft_spec.get("logical_gate_lowering")
    if not isinstance(lgl, dict) or str(lgl.get("path", "")) != "path2_transversal_rs":
        raise ValueError("C77-UNCOSTED-OUTER-LOGICAL-GATE: Path 2 requires logical_gate_lowering.path='path2_transversal_rs'")

    calls_decl = _pos_int(ft_spec.get("calls", 1), "calls")
    w1_option = str(lgl.get("w1_option", "2b_qalg_codewords"))
    q_alg = _pos_int(lgl.get("q_alg", 1), "logical_gate_lowering.q_alg")
    n_ccz_per_call = _nonneg_int(lgl.get("n_ccz_per_call", 0), "logical_gate_lowering.n_ccz_per_call")
    n_cx_per_call = _nonneg_int(lgl.get("n_cx_per_call", 0), "logical_gate_lowering.n_cx_per_call")
    n_h_per_call = _nonneg_int(lgl.get("n_h_per_call", 0), "logical_gate_lowering.n_h_per_call")
    d_ccz = _nonneg_int(lgl.get("D_CCZ", 0), "logical_gate_lowering.D_CCZ")
    d_cx = _nonneg_int(lgl.get("D_CX", 0), "logical_gate_lowering.D_CX")
    d_h = _nonneg_int(lgl.get("D_H", 0), "logical_gate_lowering.D_H")

    if calls_decl > 1 and calls_decl > s_data * k_outer:
        raise ValueError(f"C80-SIMD-EXCEEDS-WIDTH: calls={calls_decl} > s_data*k_outer={s_data * k_outer}")
    if calls_decl == 1 and k_outer > 1 and w1_option not in ("2b_qalg_codewords", "2a_lane_extract"):
        raise ValueError(f"C80-TRACK-W1-CROSS-LANE: calls=1 with k_outer={k_outer} requires w1_option in ('2b_qalg_codewords', '2a_lane_extract')")

    dec_cfg = ft_spec.get("decoder", {"algorithm": "equivariant_localized", "detector_range": 2})
    terms = ft_spec.get("certified_cluster_terms")
    if not isinstance(terms, list) or not terms:
        raise ValueError("C69-CLUSTER-UNVERIFIED: Path 2 requires certified_cluster_terms")
    tinfo = _verify_path1_or_path2_terms(terms, p, noise_model, dec_cfg, eff_rates, strict=strict)

    # Require certified `tcx` term when D_CX > 0 or D_CCZ > 0, and `fold_h` term when D_H > 0
    cnt_tcx = tinfo["counts_by_role"].get("tcx_gate", 0)
    cnt_fold_h = tinfo["counts_by_role"].get("fold_h_gate", 0)
    cnt_idle = tinfo["counts_by_role"].get("spectator_idle", 0) + tinfo["counts_by_role"].get("data_window", 0)
    cnt_tcx_x = sum(s["count"] for s in tinfo["summaries"] if s["role"] == "tcx_gate" and s["sector"] in ("X", "XZ"))
    cnt_tcx_z = sum(s["count"] for s in tinfo["summaries"] if s["role"] == "tcx_gate" and s["sector"] in ("Z", "XZ"))
    cnt_idle_x = sum(
        s["count"]
        for s in tinfo["summaries"]
        if s["role"] in ("spectator_idle", "data_window") and s["sector"] in ("X", "XZ")
    )
    cnt_idle_z = sum(
        s["count"]
        for s in tinfo["summaries"]
        if s["role"] in ("spectator_idle", "data_window") and s["sector"] in ("Z", "XZ")
    )
    fold_h_spec = lgl.get("fold_h")
    use_psi_cz = isinstance(fold_h_spec, dict) and str(fold_h_spec.get("mode", "")) == "psi_cz_teleport"
    if (d_cx > 0 or d_ccz > 0 or (d_h > 0 and use_psi_cz)) and cnt_tcx < 1:
        raise ValueError("C80-MISSING-TCX-CERT: Path 2 CX/CCZ/teleported-H gates require certified tcx_gate cluster terms")
    if d_h > 0 and not use_psi_cz and cnt_fold_h < 1:
        raise ValueError("C80-MISSING-FOLD-H-CERT: Path 2 Hadamard gates require certified fold_h_gate cluster terms")

    bb_code = str(lgl.get("bb_code", "bb72"))
    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

    code_obj = load_uhr_css_code(bb_code)
    is_bb_code = (getattr(code_obj, "meta", {}) or {}).get("family") == "bb"
    phys_q_per_bb = (
        144
        if bb_code == "bb72"
        else (
            max(288, tinfo["max_phys_blk"])
            if is_bb_code
            else max(code_obj.n + len(code_obj.hx) + len(code_obj.hz), tinfo["max_phys_blk"])
        )
    )
    # Fold-H outer algebraic symmetry verification whenever H gates exist or self_dual_f64 declared
    fh_res = None
    if d_h > 0 or isinstance(fold_h_spec, dict):
        if not isinstance(fold_h_spec, dict):
            raise ValueError("C80-NON-SELF-DUAL-FOLD-H: Path 2 with H gates requires logical_gate_lowering.fold_h")
        fh_res = verify_bb_fold_h_outer_code(outer, fold_h_spec, bb_code=bb_code)
    else:
        _cached_canonical_rs_code(s_data, n_outer, d_outer, str(outer.get("basis_mode", "self_dual")))

    is_uhr_mode = (not is_bb_code) or (s_data != 12) or (str(ft_spec.get("engine", "")) == "concat-rs-uhr")
    if strict:
        for s_term in tinfo["summaries"]:
            t_code = str(s_term.get("code") or "")
            if (is_uhr_mode or strict_v4) and not t_code:
                raise ValueError(f"REGISTRY-PARAM-MISMATCH: term {s_term['registry_id']!r} missing code metadata")
            if t_code and t_code.lower() != bb_code.lower():
                raise ValueError(
                    f"REGISTRY-PARAM-MISMATCH: cluster term {s_term['registry_id']!r} code={t_code!r} != bb_code={bb_code!r}"
                )

    # LG-4 timing & HS-3 spectator/waiting idle verification (live window ticks from verified registry terms)
    min_tcx_term = max([int(s["window_ticks"]) for s in tinfo["summaries"] if s["role"] == "tcx_gate"], default=21)
    if is_bb_code and min_tcx_term < 21:
        min_tcx_term = 21
    t_tcx = _pos_int(lgl.get("T_tcx", min_tcx_term), "logical_gate_lowering.T_tcx")
    if t_tcx < min_tcx_term:
        raise ValueError(f"C80-TCX-TICKS-TOO-SMALL: T_tcx={t_tcx} < {min_tcx_term}")
    t_meas = _pos_int(lgl.get("T_meas", 1), "logical_gate_lowering.T_meas")
    delta_lat = _nonneg_int(lgl.get("Delta_lat", 0), "logical_gate_lowering.Delta_lat")
    t_tele = _pos_int(lgl.get("T_tele", 0), "logical_gate_lowering.T_tele")
    req_t_tele = 4 * t_tcx + 4 * t_meas
    if d_ccz > 0 and t_tele < req_t_tele:
        raise ValueError(f"C80-T-TELE-TOO-SMALL: T_tele={t_tele} < 4*T_tcx+4*T_meas={req_t_tele}")
    min_fh_term = max([int(s["window_ticks"]) for s in tinfo["summaries"] if s["role"] == "fold_h_gate"], default=min_tcx_term if use_psi_cz else 21)
    t_fold_h = _pos_int(lgl.get("T_fold_h", min_fh_term), "logical_gate_lowering.T_fold_h")
    if d_h > 0:
        if use_psi_cz and fh_res is not None and is_uhr_mode:
            req_psi_t = (2 + int(fh_res["cat_verify_rounds"])) * t_tcx + 2 * t_meas
            if t_fold_h < req_psi_t:
                raise ValueError(f"C80-FOLD-H-TICKS-TOO-SMALL: psi_cz_teleport T_fold_h={t_fold_h} < {req_psi_t}")
        elif t_fold_h < min_fh_term:
            raise ValueError(f"C80-FOLD-H-TICKS-TOO-SMALL: T_fold_h={t_fold_h} < {min_fh_term}")

    req_d_ticks = d_ccz * (t_tele + delta_lat) + d_cx * t_tcx + d_h * t_fold_h
    d_ticks = int(sched_info.get("D_ticks", 0))
    if strict and d_ticks < req_d_ticks:
        raise ValueError(f"C80-LATENCY-UNDERPRICED: D_ticks={d_ticks} < D_CCZ*(T_tele+Delta_lat)+D_CX*T_tcx+D_H*T_fold_h={req_d_ticks}")

    # HS-3 mandatory spectator & Delta_lat waiting idle block-ticks
    t_mem_win = max(
        [int(s["window_ticks"]) for s in tinfo["summaries"] if s["role"] in ("spectator_idle", "data_window")],
        default=20,
    )
    spec_blks_ccz = max(0, q_alg - 3) * n_outer * (t_tele + delta_lat) + min(3, q_alg) * n_outer * (delta_lat + t_tcx + t_meas)
    spec_blks_cx = max(0, q_alg - 2) * n_outer * t_tcx
    spec_blks_h = max(0, q_alg - 1) * n_outer * t_fold_h
    req_idle_blks = d_ccz * spec_blks_ccz + d_cx * spec_blks_cx + d_h * spec_blks_h
    req_idle_wins = (req_idle_blks + t_mem_win - 1) // t_mem_win
    if strict and cnt_idle < req_idle_wins:
        raise ValueError(f"C80-MISSING-SPECTATOR-IDLE: spectator_idle windows {cnt_idle} < required ceil({req_idle_blks}/{t_mem_win})={req_idle_wins}")
    if strict and is_uhr_mode:
        if (d_cx > 0 or d_ccz > 0 or (d_h > 0 and use_psi_cz)) and (cnt_tcx_x < 1 or cnt_tcx_z < 1):
            raise ValueError(
                f"MISSING-SECTOR-REGISTRY: UHR Path 2 requires both X ({cnt_tcx_x}) and Z ({cnt_tcx_z}) tcx_gate cluster terms"
            )
        if cnt_idle_x < req_idle_wins or cnt_idle_z < req_idle_wins:
            raise ValueError(
                f"C80-MISSING-SPECTATOR-IDLE: UHR Path 2 per-sector spectator_idle windows (X={cnt_idle_x}, Z={cnt_idle_z}) < required {req_idle_wins}"
            )

    # Two-tier RS-CCZ magic verification (`C79`)
    cons_res = ft_spec.get("consumed_resources", {})
    q_facs = ft_spec.get("qldpc_factories", {})
    n_ccz_needed = max(1, calls_decl * max(n_ccz_per_call, 1)) if n_ccz_per_call > 0 else 0
    magic_err = Fraction(0, 1)
    derived_facs: dict[str, Any] = {}
    if n_ccz_needed > 0:
        if not cons_res or not q_facs:
            raise ValueError("C79-MISSING-TWO-TIER-MAGIC: Path 2 CCZ workload requires consumed_resources & qldpc_factories")
        total_cons = sum(int(v) for k, v in cons_res.items() if "ancilla" not in k)
        if total_cons < n_ccz_needed:
            raise ValueError(f"C76-FREE-SIMD-MAGIC-OR-LATENCY: consumed magic {total_cons} < calls*n_ccz={n_ccz_needed}")

        tcx_unit_err = sum((s["ler_exact"] for s in tinfo["summaries"] if s["role"] == "tcx_gate"), Fraction(0, 1))
        mem_unit_err = sum(
            (s["ler_exact"] for s in tinfo["summaries"] if s["role"] in ("spectator_idle", "data_window")),
            Fraction(0, 1),
        )
        out_cap_w1 = calls_decl == 1 and w1_option == "2b_qalg_codewords"
        for rkind, rcnt_raw in cons_res.items():
            ncnt = _pos_int(rcnt_raw, f"consumed_resources[{rkind!r}]")
            matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
            if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
                raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
            qf = q_facs.get(rkind)
            if not isinstance(qf, dict):
                raise ValueError(f"C79-MISSING-FACTORY: missing qldpc_factories[{rkind!r}]")
            qf_scheme = str(qf.get("scheme", "two-tier-rs-ccz"))
            use_uhr_two_tier = strict_v4 or qf_scheme == "uhr-two-tier-rs-ccz" or s_data != 12 or str(ft_spec.get("engine", "")) == "concat-rs-uhr"
            if use_uhr_two_tier:
                from ftqc.registry import verify_registry_bound
                from ftqc_uhr_gadgets.two_tier_uhr_factory import certify_uhr_two_tier_rs_ccz_factory

                in_out_per_batch = None
                qf_eff = dict(qf)
                if is_zero:
                    p_in_ccz = Fraction(0, 1)
                elif isinstance(qf.get("inner_factory"), dict):
                    from .algorithm_cert import _certify_surface_in_qldpc_slot, _certify_v4_qldpc_factory_slot
                    from .qldpc_magic_factories import SURFACE_ROUND_FACTORY_SCHEMES

                    infac = qf["inner_factory"]
                    insch = str(infac.get("scheme", ""))
                    if insch in ("two-tier-rs-ccz", "uhr-two-tier-rs-ccz"):
                        raise ValueError(f"RECURSIVE-TWO-TIER-FACTORY: inner_factory cannot use {insch!r}")
                    in_dec_cfg = ft_spec.get("decoder", {"algorithm": "equivariant_localized", "detector_range": 1})
                    in_dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
                    if insch in SURFACE_ROUND_FACTORY_SCHEMES:
                        _in_err_tot, ires = _certify_surface_in_qldpc_slot(
                            insch,
                            infac,
                            f"{rkind}.inner_factory",
                            p,
                            in_dec_noise,
                            {"factories": []},
                            1,
                            False,
                            strict_v4=True,
                        )
                    else:
                        _in_err_tot, ires = _certify_v4_qldpc_factory_slot(
                            insch,
                            infac,
                            f"{rkind}.inner_factory",
                            p,
                            noise_model,
                            in_dec_noise,
                            in_dec_cfg,
                            {"factories": []},
                            1,
                            False,
                            eff_rates,
                        )
                    p_in_ccz = _nonneg_rat(
                        ires.get("output_error_exact", ires.get("output_error_upper", "1")),
                        f"{rkind}.inner_factory.output_error",
                    )
                    in_q = int(ires.get("unit_qubits", 0))
                    in_t = int(ires.get("unit_ticks", 0))
                    if strict and (in_q <= 0 or in_t <= 0):
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: {rkind}.inner_factory returned invalid footprint ({in_q}x{in_t})"
                        )
                    qf_eff["inner_factory_unit_qubits"] = max(int(qf.get("inner_factory_unit_qubits", 0)), in_q)
                    qf_eff["inner_factory_unit_ticks"] = max(int(qf.get("inner_factory_unit_ticks", 0)), in_t)
                    if "outputs_per_batch" in ires:
                        in_out_per_batch = _pos_int(int(ires["outputs_per_batch"]), "inner.outputs_per_batch")
                elif isinstance(qf.get("inner_ccz_registry_id"), str) and qf["inner_ccz_registry_id"]:
                    _ie, ipay, _isha = verify_registry_bound(
                        kind="magic_factory",
                        reg_id=str(qf["inner_ccz_registry_id"]),
                        expected_sha256=qf.get("inner_ccz_registry_sha256"),
                    )
                    ires = ipay.get("result", ipay)
                    p_in_ccz = _nonneg_rat(
                        ires.get("output_error_exact", ires.get("output_error_upper", "1")),
                        f"{rkind}.inner_ccz_registry.output_error",
                    )
                    in_q = int(ires.get("unit_qubits", 0))
                    in_t = int(ires.get("unit_ticks", 0))
                    if str(ires.get("mode", "")).startswith("surface-") and "unit_rounds" not in ires:
                        in_t = 6 * in_t
                    if strict and (in_q <= 0 or in_t <= 0):
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: registry[{qf['inner_ccz_registry_id']}] missing positive unit_qubits/unit_ticks"
                        )
                    qf_eff["inner_factory_unit_qubits"] = max(int(qf.get("inner_factory_unit_qubits", 0)), in_q)
                    qf_eff["inner_factory_unit_ticks"] = max(int(qf.get("inner_factory_unit_ticks", 0)), in_t)
                    if "outputs_per_batch" in ires:
                        in_out_per_batch = _pos_int(int(ires["outputs_per_batch"]), "inner.outputs_per_batch")
                else:
                    raise ValueError(
                        f"UNVERIFIED-TIER1-SEED: {rkind} ({qf_scheme}) in UHR mode requires live inner_factory or inner_ccz_registry_id"
                    )
                mres = certify_uhr_two_tier_rs_ccz_factory(
                    qf_eff,
                    p_in_ccz,
                    tcx_unit_err,
                    outer_code={"n_outer": n_outer, "d_outer": d_outer},
                    k_in=s_data,
                    p_mem_blk=mem_unit_err,
                    phys_q_per_blk=phys_q_per_bb,
                    t_tcx=t_tcx,
                    t_mem=t_mem_win,
                    inner_outputs_per_batch=in_out_per_batch,
                    strict=strict,
                )
            else:
                p_in_ccz = Fraction(0, 1) if is_zero else _nonneg_rat(qf.get("inner_ccz_error_upper", "0"), f"{rkind}.inner_ccz_error_upper")
                mres = certify_two_tier_rs_ccz_factory(
                    qf,
                    p_in_ccz,
                    tcx_unit_err,
                    outer_code={"n_outer": n_outer, "d_outer": d_outer},
                    p_mem_blk=mem_unit_err,
                    strict=strict,
                )
            from .surface_magic_factory import assert_no_pooled_retry_boxes

            assert_no_pooled_retry_boxes(matching_boxes, f"{qf_scheme} ({rkind})")
            eff_out_cap = 1 if out_cap_w1 else int(mres["outputs_per_batch"])
            if strict:
                for fb in matching_boxes:
                    if int(fb.get("outputs_per_delivery", 1)) > eff_out_cap:
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} overstates outputs_per_delivery={fb.get('outputs_per_delivery')} > {eff_out_cap}"
                        )
                    if int(fb.get("unit_qubits", 0)) < int(mres["unit_qubits"]) or int(fb.get("unit_ticks", 0)) < int(mres["unit_ticks"]):
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb.get('unit_qubits')}x{fb.get('unit_ticks')}) < ({mres['unit_qubits']}x{mres['unit_ticks']})"
                        )
                    if Fraction(fb.get("accept_prob_lower", "0")) > mres["accept_prob_lower_exact"]:
                        raise ValueError(
                            f"C79-OVERSTATED-BANK-PACC: schedule {fb['name']!r} accept_prob_lower > exact {mres['accept_prob_lower_exact']}"
                        )
            n_batches_used = (ncnt + eff_out_cap - 1) // eff_out_cap
            magic_err = min(Fraction(1, 1), magic_err + Fraction(n_batches_used) * mres["output_error_exact"])
            from .algorithm_cert import _sanitize_factory_receipt_dict

            derived_facs[rkind] = _sanitize_factory_receipt_dict(
                {k: v for k, v in mres.items() if not isinstance(v, Fraction)}
            )

    # Outer error over all time slices (active tcx + fold_h + spectator idle windows across epochs)
    # Conservative bound: p_blk_epoch never averages high-error active windows below peak single-window ler_exact.
    num_ec = _pos_int(ft_spec.get("num_ec_cycles", max(1, d_ccz + d_cx + d_h)), "num_ec_cycles")
    tot_blk_err = (
        tinfo["by_role_err"].get("tcx_gate", Fraction(0, 1))
        + tinfo["by_role_err"].get("fold_h_gate", Fraction(0, 1))
        + tinfo["by_role_err"].get("spectator_idle", Fraction(0, 1))
        + tinfo["by_role_err"].get("data_window", Fraction(0, 1))
    )
    active_regs = q_alg if w1_option == "2b_qalg_codewords" else 4
    avg_blk_epoch = tot_blk_err / Fraction(max(1, active_regs * n_outer * num_ec))
    max_win_ler = max((s["ler_exact"] for s in tinfo["summaries"]), default=Fraction(0, 1))
    p_blk_epoch = Fraction(0, 1) if is_zero else min(Fraction(1, 1), max(avg_blk_epoch, max_win_ler))
    outer_err = Fraction(0, 1) if is_zero else min(
        Fraction(1, 1),
        Fraction(active_regs * num_ec) * qrs.rs_tier1_space_failure(n_outer, d_outer, p_blk_epoch, noise_model=noise_model),
    )

    if d_h > 0 and fh_res is not None and fh_res.get("mode") == "psi_cz_teleport" and is_uhr_mode and not is_zero:
        tcx_all_err = sum((s["ler_exact"] for s in tinfo["summaries"] if s["role"] == "tcx_gate"), Fraction(0, 1))
        mem_all_err = sum(
            (s["ler_exact"] for s in tinfo["summaries"] if s["role"] in ("spectator_idle", "data_window")),
            Fraction(0, 1),
        )
        psi_floor = Fraction(2, 1) * qrs.rs_tier1_space_failure(
            n_outer,
            d_outer,
            min(Fraction(1, 1), Fraction(2, 1) * tcx_all_err + mem_all_err),
            noise_model=noise_model,
        )
        if strict and fh_res["unit_error_exact"] < psi_floor:
            raise ValueError(
                f"C80-UNDERCOSTED-PSI-CZ-TELEPORT: psi_cz_error_upper={fh_res['unit_error_exact']} < RS floor {psi_floor}"
            )
    anc_fold_q_use = (
        int(fh_res["ancilla_blocks"]) * phys_q_per_bb
        if (d_h > 0 and fh_res is not None and fh_res.get("mode") == "psi_cz_teleport")
        else 0
    )
    q_data = active_regs * n_outer * phys_q_per_bb + anc_fold_q_use
    q_fac = int(sched_info.get("peak_factory_qubits", 0))
    if not q_fac:
        q_fac = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
    q_peak = int(sched_info.get("Q_peak", 0))
    if strict and q_peak < q_data + q_fac:
        raise ValueError(f"C80-SPACE-UNDERPRICED: Q_peak={q_peak} < Q_data({q_data}) + Q_fac({q_fac}) = {q_data + q_fac}")

    fold_anc_err = Fraction(0, 1) if (is_zero or fh_res is None) else Fraction(d_h * q_alg) * fh_res["unit_error_exact"]
    retry_tail = Fraction(0, 1) if is_zero else sched_info.get("retry_exhaustion_upper", Fraction(0, 1))
    total_ft = min(Fraction(1, 1), outer_err + magic_err + fold_anc_err + retry_tail)

    eng_out = str(ft_spec.get("engine", "concat-rs-bb"))
    res_ft = {
        "engine": eng_out,
        "mode": "path2_transversal_rs",
        "path": "path2_transversal_rs",
        "calls": calls_decl,
        "noise_model": noise_model,
        "physical_p": str(p),
        "outer_code": {"s_data": s_data, "n_outer": n_outer, "k_outer": k_outer, "d_outer": d_outer},
        "certified_cluster_terms": [{k: v for k, v in s.items() if k != "ler_exact"} for s in tinfo["summaries"]],
        "fold_h": {k: (str(v) if isinstance(v, Fraction) else v) for k, v in fh_res.items()} if fh_res else None,
        "qldpc_factories": derived_facs,
        "data_qubits": q_data,
        "surgery_bridge_qubits": 0,
        "factory_qubits": q_fac,
        "spectator_idle_block_ticks": req_idle_blks,
        "cluster_error_upper": "0" if is_zero else _rat_up(outer_err),
        "outer_error_upper": "0" if is_zero else _rat_up(outer_err),
        "magic_error_upper": "0" if is_zero else _rat_up(magic_err),
        "ancilla_error_upper": "0" if is_zero else _rat_up(fold_anc_err),
        "retry_exhaustion_upper": "0" if is_zero else _rat_up(retry_tail),
        "effective_fault_order": d_outer * (tinfo["min_r_cert"] + 1),
    }
    return total_ft, res_ft


# =====================================================================
# Competition Spec Designers (Path 1 & Path 2)
# =====================================================================

def design_path1_rs_over_bb_spec(
    problem: dict[str, Any],
    *,
    qasm3: str | None = None,
    cert_root: Any = None,
    bb_code: str = "bb72",
    d_outer: int = 3,
    d_hot: int | None = None,
    q_hot: int = 4,
    r_maj: int | None = None,
    b_batch: int = 1,
    detector_range: int = 2,
    cluster_w: str = "w4",
    magic_distances: tuple[int, int, int] | None = None,
    calls: int | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Design a valid strict-mode Path 1 (`path1_fetch_alu`) competition spec for `problem`."""
    from ftqc.registry import verify_registry_cluster_term
    from .algorithm_cert import _run_logical_checks
    from .lowering_audit import extract_required_logical_counts
    from .rs_over_bb import _resolve_problem_qasm3
    from .surface_magic_factory import (
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
        certify_surface_ccz_factory,
        certify_surface_rm15_factory,
    )

    p_str = str(problem["p"])
    p_val = Fraction(p_str)
    target_eps = Fraction(str(problem["target_eps"]))
    strict_less = bool(problem.get("strict_less", False))
    noise_model = str(problem.get("noise_model", "IID-Dep"))
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    use_po: dict[str, Any] = (
        dict(peierls_options)
        if peierls_options is not None
        else ({"mgf_mode": "legacy"} if dec_noise == "local-stochastic" else {"mgf_mode": "bernoulli"})
    )
    po_key = _canonical_peierls_tuple(use_po)
    react_lat = int(problem.get("latency_ticks", problem.get("reaction_latency_ticks", 0)))
    use_calls = int(problem.get("calls", 1)) if calls is None else int(calls)
    program_qasm = _resolve_problem_qasm3(problem, qasm3=qasm3, cert_root=cert_root)
    prob_spec = dict(problem.get("problem_spec", {}))
    logical_checks = [{"kind": "qasm3-arith", "problem_spec": prob_spec, "qasm3": program_qasm}]
    lout = _run_logical_checks(logical_checks, None)
    extract_required_logical_counts(lout)

    dag = analyze_circuit_gates_and_cuts(program_qasm, q_hot=q_hot, s_data=12)
    q_alg = dag["q_alg"]
    s_data = 12
    k_outer = max(2, (q_alg + s_data - 1) // s_data)

    phys_q_per_bb = 144 if bb_code == "bb72" else 288
    reg_x = f"{bb_code}_bbp_r2_x_{cluster_w}"
    reg_z = f"{bb_code}_bbp_r2_z_{cluster_w}"
    dec_cfg = {"algorithm": "equivariant_localized", "detector_range": detector_range}
    rates = {k: Fraction(str(v)) for k, v in problem["noise_rates"].items()} if "noise_rates" in problem else None
    rates_str = {k: _frac_str(v) for k, v in rates.items()} if rates else None
    eff_rates_ver = rates if rates is not None else {k: p_val for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    eff_nr_key = _canonical_rates_tuple({k: _frac_str(v) for k, v in eff_rates_ver.items()})
    max_rate = max([p_val] + (list(rates.values()) if rates else []))
    vx = verify_registry_cluster_term({"registry_id": reg_x}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
    vz = verify_registry_cluster_term({"registry_id": reg_z}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)

    n_ccz_per_call = dag["n_ccz_total"]
    n_t_per_call = dag["n_t_total"]
    d_hot_cands = [d_hot] if d_hot is not None else ([5] if p_val == 0 else [7, 9, 11, 13, 15, 17, 19, 21])
    if magic_distances is not None:
        mag_cands = [magic_distances]
    elif p_val == 0:
        mag_cands = [(3, 5, 7)]
    elif max_rate <= Fraction(1, 100000):
        mag_cands = [(5, 7, 11), (7, 11, 15)]
    else:
        mag_cands = [(7, 11, 15), (7, 13, 17), (7, 13, 19), (9, 13, 17), (9, 15, 19), (9, 15, 21)]
    do_cands = [d_outer] if p_val == 0 else [d_outer, d_outer + 2, d_outer + 4, d_outer + 6]
    sp_cache: dict[tuple[str, int], tuple[str, str, Fraction] | None] = {}
    fac_res_cache: dict[tuple[str, int, int, int], dict[str, Any]] = {}
    fac_cfg_cache: dict[tuple[str, int, int, int], tuple[str, dict[str, Any], int]] = {}

    def _lookup_sp(ckind: str, dist: int) -> tuple[str, str, Fraction] | None:
        if p_val == 0:
            return None
        skey = (ckind, dist)
        if skey in sp_cache:
            return sp_cache[skey]
        hit = _lookup_registry_entry(
            "surface_peierls",
            p_needed=max_rate,
            noise=dec_noise,
            exact_params={"circuit_kind": ckind, "distance": dist, "rounds": dist},
        )
        if hit is None:
            sp_cache[skey] = None
            return None
        rid, sha, _ep = hit
        from ftqc.registry import verify_registry_bound

        _e, payload, _s = verify_registry_bound(kind="surface_peierls", reg_id=rid, expected_sha256=sha)
        res = payload.get("result", payload)
        out_sp = (rid, sha, _nonneg_rat(res.get("ler_hi_exact", res.get("ler_hi")), f"{rid}.ler_hi"))
        sp_cache[skey] = out_sp
        return out_sp

    def _get_fac(cur_mag: tuple[int, int, int]) -> tuple[str, dict[str, Any], dict[str, Any], int]:
        d0, d1, d2 = cur_mag
        if n_ccz_per_call > 0 and n_t_per_call > 0:
            rkind = "ccz_d2"
            scheme = "surface-ccz"
            n_magic_needed = max(1, use_calls * (n_ccz_per_call + n_t_per_call))
        elif n_t_per_call > 0 and n_ccz_per_call == 0:
            rkind = "t_d2"
            scheme = "surface-rm15"
            n_magic_needed = max(1, use_calls * n_t_per_call)
        else:
            rkind = "ccz_d2"
            scheme = "surface-ccz"
            n_magic_needed = max(1, use_calls * max(1, n_ccz_per_call))
        ckey = (scheme, d0, d1, d2)
        if ckey in fac_cfg_cache and ckey in fac_res_cache:
            rk_c, fcfg_c, nmn_c = fac_cfg_cache[ckey]
            return rk_c, dict(fcfg_c), fac_res_cache[ckey], nmn_c
        fac_cfg: dict[str, Any] = (
            {"scheme": scheme, "d0": d0, "d1": d1, "d2": d2, "stages": 2, "peierls_options": dict(use_po)}
            if scheme == "surface-rm15"
            else {"scheme": scheme, "d0": d0, "d1": d1, "d2": d2, "peierls_options": dict(use_po)}
        )
        if p_val > 0:
            ex_p: dict[str, Any] = {"scheme": scheme, "d0": d0, "d1": d1, "d2": d2}
            if scheme == "surface-rm15":
                ex_p["stages"] = 2
            hit = _lookup_registry_entry("magic_factory", p_needed=max_rate, noise=dec_noise, exact_params=ex_p)
            if hit is not None:
                rid, sha, _ep = hit
                from ftqc.registry import verify_registry_bound

                _e, payload, _s = verify_registry_bound(kind="magic_factory", reg_id=rid, expected_sha256=sha)
                fac_cfg["registry_id"] = rid
                fac_cfg["registry_sha256"] = sha
                fac_res_cache[ckey] = dict(payload.get("result", payload))
        if ckey not in fac_res_cache:
            if scheme == "surface-ccz":
                fac_res_cache[ckey] = certify_surface_ccz_factory({
                    "physical_p": _frac_str(max_rate), "noise": dec_noise, "d0": d0, "d1": d1, "d2": d2, "output_kind": rkind,
                    "peierls_options": dict(use_po),
                })
            else:
                fac_res_cache[ckey] = certify_surface_rm15_factory({
                    "physical_p": _frac_str(max_rate), "noise": dec_noise, "d0": d0, "d1": d1, "d2": d2, "stages": 2,
                    "peierls_options": dict(use_po),
                })
        fac_cfg_cache[ckey] = (rkind, dict(fac_cfg), n_magic_needed)
        return rkind, fac_cfg, fac_res_cache[ckey], n_magic_needed

    def _choose_r_maj(cur_do: int, cur_dh: int, sp_pp: tuple[str, str, Fraction] | None) -> tuple[int, dict[str, Any]]:
        n_outer = k_outer + 2 * (cur_do - 1)
        is_zero = p_val == 0 and all(v == 0 for v in eff_rates_ver.values())
        bb_step_err = max(Fraction(vx["ler_exact"]), Fraction(vz["ler_exact"]))
        p_br_acc_lo = "999/1000" if p_val > 0 else "1/1"
        if r_maj is not None:
            rm_cands = [r_maj + 1 if r_maj % 2 == 0 else r_maj]
        elif is_zero:
            rm_cands = [cur_do + 1 if cur_do % 2 == 0 else cur_do]
        else:
            base_rm = cur_do + 1 if cur_do % 2 == 0 else cur_do
            rm_cands = [base_rm, base_rm + 2, base_rm + 4]
        n_xfer_total = use_calls * dag["N_min_xfer"]
        last_res: tuple[int, dict[str, Any]] | None = None
        for cand_rm in rm_cands:
            lg1_spec_pre: dict[str, Any] = {
                "d_hot": cur_dh,
                "w_blk": n_outer,
                "r_maj": cand_rm,
                "b": b_batch,
                "phys_q_per_bb": phys_q_per_bb,
                "bridge_bank": {
                    "retry_cap": 6,
                    "slots_per_bank": 1,
                    "accept_prob_lower": p_br_acc_lo,
                    "cond_error_upper": "0" if is_zero else "1/1000000000",
                    "bank_qubits": phys_q_per_bb,
                    "bank_ticks": max(20, cand_rm * 20),
                },
            }
            if sp_pp is not None:
                lg1_spec_pre["bridge_registry_id"] = sp_pp[0]
                lg1_spec_pre["bridge_registry_sha256"] = sp_pp[1]
            lg1_res = verify_lg1_transfer(
                lg1_spec_pre,
                p_val,
                noise_model,
                outer_code={"n_outer": n_outer, "d_outer": cur_do},
                noise_rates=eff_rates_ver,
                strict=True,
                bb_blk_step_err=bb_step_err,
                peierls_options=use_po,
            )
            last_res = (cand_rm, lg1_res)
            if is_zero or Fraction(n_xfer_total) * lg1_res["transfer_error_exact"] < (target_eps / 4):
                return last_res
        assert last_res is not None
        return last_res

    def _non_magic_err(cur_do: int, cur_dh: int) -> Fraction:
        if p_val == 0 and all(v == 0 for v in eff_rates_ver.values()):
            return Fraction(0, 1)
        cliff_wins = max(1, use_calls * (dag["n_cx_total"] + dag["n_h_total"] + max(1, n_ccz_per_call)))
        mem_wins = max(q_hot, use_calls * q_hot * max(1, dag["D_logical"]))
        sp_pp = _lookup_sp("patch_pair", cur_dh)
        sp_mem = _lookup_sp("surface_memory", cur_dh)
        eps_surg = sp_pp[2] if sp_pp is not None else _cached_surface_surgery_ler(cur_dh, cur_dh, _frac_str(p_val), dec_noise, eff_nr_key, po_key)
        eps_mem = sp_mem[2] if sp_mem is not None else _cached_surface_memory_ler(cur_dh, cur_dh, _frac_str(p_val), dec_noise, eff_nr_key, po_key)
        hot_alu_err = Fraction(cliff_wins) * eps_surg + Fraction(mem_wins) * eps_mem
        if hot_alu_err >= target_eps:
            return hot_alu_err
        _rm, lg1_res = _choose_r_maj(cur_do, cur_dh, sp_pp)
        n_xfer_total = use_calls * dag["N_min_xfer"]
        xfer_err = Fraction(n_xfer_total) * lg1_res["transfer_error_exact"]
        return hot_alu_err + xfer_err

    def _build_cand(cur_do: int, cur_dh: int, cur_mag: tuple[int, int, int]) -> dict[str, Any]:
        n_outer = k_outer + 2 * (cur_do - 1)
        rkind, fac_cfg, fac_res, n_magic_needed = _get_fac(cur_mag)
        sp_pp = _lookup_sp("patch_pair", cur_dh)
        sp_mem = _lookup_sp("surface_memory", cur_dh)
        use_r_maj, _lg1_pre = _choose_r_maj(cur_do, cur_dh, sp_pp)

        q_cold = n_outer * phys_q_per_bb
        q_hot_phys = _patch_qubits(cur_dh, q_hot)
        bank_ticks = max(20, use_r_maj * 20)
        bank_q = phys_q_per_bb
        q_bridge = b_batch * phys_q_per_bb + bank_q + _patch_qubits(cur_dh, b_batch)
        q_non_fac = q_cold + q_hot_phys + q_bridge
        fac_unit_q = int(fac_res["unit_qubits"])
        fac_unit_t = int(fac_res["unit_ticks"])
        p_acc_fac = Fraction(fac_res["accept_prob_lower_exact"])
        if 0 < p_acc_fac < 1 and p_acc_fac.denominator > 1_000_000:
            p_acc_fac = Fraction((p_acc_fac.numerator * 1_000_000) // p_acc_fac.denominator, 1_000_000)
        fac_retry_cap = 1
        if Fraction(1, 1) - p_acc_fac > 0:
            while Fraction(n_magic_needed) * ((Fraction(1, 1) - p_acc_fac) ** fac_retry_cap) >= target_eps / 16:
                fac_retry_cap += 1
                if fac_retry_cap > 50:
                    break
        n_xfer_total = use_calls * dag["N_min_xfer"]
        xfer_t = max(20, use_r_maj * 20)
        alu_steps = max(1, dag["D_logical"] * max(1, cur_dh + react_lat))
        n_parallel_fac = 1 if (n_magic_needed * fac_retry_cap * fac_unit_t <= max(alu_steps, n_xfer_total * xfer_t)) else max(1, min(n_magic_needed, 4))
        fac_batches = (n_magic_needed + n_parallel_fac - 1) // n_parallel_fac
        n_parallel_fac = (n_magic_needed + fac_batches - 1) // fac_batches
        fac_strip_q = fac_unit_q
        q_fac = n_parallel_fac * fac_strip_q
        q_peak = q_non_fac + q_fac
        t_magic_ready = fac_batches * fac_retry_cap * fac_unit_t
        d_ticks = max(t_magic_ready + max(alu_steps, n_xfer_total * xfer_t), 40)

        boxes: list[dict[str, Any]] = []
        for f_i in range(n_parallel_fac):
            q0 = q_non_fac + f_i * fac_strip_q
            q1 = q0 + fac_strip_q
            delivs_here = min(fac_batches, n_magic_needed - (f_i * fac_batches))
            boxes.append({
                "name": f"surf_fac_{f_i}",
                "kind": "factory",
                "q_start": q0,
                "q_end": q1,
                "t_start": 0,
                "t_end": t_magic_ready,
                "locations": fac_strip_q * t_magic_ready,
                "produces": {
                    "kind": rkind,
                    "deliveries": delivs_here,
                    "outputs_per_delivery": 1,
                    "accept_prob_lower": _frac_str(p_acc_fac),
                    "retry_cap": fac_retry_cap,
                    "retry_mode": "sequential",
                    "unit_qubits": fac_unit_q,
                    "unit_ticks": fac_unit_t,
                },
                "factory": {
                    "name": f"surf_fac_{f_i}",
                    "resource": rkind,
                    "accept_prob_lower": _frac_str(p_acc_fac),
                    "unit_qubits": fac_unit_q,
                    "unit_ticks": fac_unit_t,
                    "batch_correlated": False,
                    "account_rejection": True,
                },
            })
        if t_magic_ready < d_ticks:
            boxes.append({
                "name": "fac_idle",
                "kind": "idle",
                "q_start": q_non_fac,
                "q_end": q_peak,
                "t_start": t_magic_ready,
                "t_end": d_ticks,
                "locations": q_fac * (d_ticks - t_magic_ready),
            })

        if t_magic_ready > 0:
            boxes.append({
                "name": "cold_alu_wait_fac",
                "kind": "idle",
                "q_start": 0,
                "q_end": q_non_fac,
                "t_start": 0,
                "t_end": t_magic_ready,
                "locations": q_non_fac * t_magic_ready,
            })
        boxes.append({
            "name": "path1_fetch_alu_exec",
            "kind": "active",
            "q_start": 0,
            "q_end": q_non_fac,
            "t_start": t_magic_ready,
            "t_end": d_ticks,
            "locations": q_non_fac * (d_ticks - t_magic_ready),
            "consumes": [{"kind": rkind, "count": n_magic_needed}],
        })

        n_win_blk = max(1, (d_ticks + 19) // 20)
        cold_cnt = n_outer * n_win_blk
        cert_terms = [
            {"registry_id": reg_x, "registry_sha256": vx["sha256"], "count": cold_cnt, "role": "data_window"},
            {"registry_id": reg_z, "registry_sha256": vz["sha256"], "count": cold_cnt, "role": "data_window"},
        ]

        cliff_wins = max(1, use_calls * (dag["n_cx_total"] + dag["n_h_total"] + max(1, n_ccz_per_call)))
        mem_wins = max(q_hot, use_calls * q_hot * max(1, dag["D_logical"]))
        p_br_acc_lo = "999/1000" if p_val > 0 else "1/1"
        cand: dict[str, Any] = {
            "kind": "algorithm-cert",
            "cert_schema": "ftqc_algo_cert-3",
            "strict_competition": True,
            "algorithm": str(problem.get("algorithm", problem.get("problem_id", "arith_problem"))),
            "interface": str(problem.get("interface", "Track-II-S")),
            "calls": use_calls,
            "closed_box": True,
            "noise_model": noise_model,
            "p": p_str,
            "hardware": str(problem.get("hardware", "Clifford+T")),
            "connectivity": str(problem.get("connectivity", "All-to-All")),
            "target_eps": str(problem["target_eps"]),
            "strict_less": strict_less,
            "intrinsic": dict(problem.get("intrinsic_spec", {"mode": "exact-zero"})),
            "logical_checks": logical_checks,
            "schedule": {
                "mode": "macro-boxes",
                "Q_peak": q_peak,
                "D_ticks": d_ticks,
                "live_intervals": [[0, q_non_fac, 0, d_ticks, f"path1_rs_bb_{bb_code}"]],
                "boxes": boxes,
            },
            "lowering_map": {
                "lowering_path": "path1_fetch_alu",
                "reaction_latency_ticks": react_lat,
                "min_logical_depth_ticks": max(1, dag["D_logical"] * max(1, react_lat)),
                "conditional_dependencies": [],
                "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                "resource_to_magic_units": {rkind: 1},
                "min_cluster_windows": 2 * cold_cnt,
                "block_packing": {
                    "required_logical_qubits": q_alg,
                    "k_block": s_data,
                    "n_blocks": n_outer,
                    "min_bridge_qubits": q_bridge,
                },
            },
            "ft_bound": {
                "engine": "concat-rs-bb",
                "mode": "path1_fetch_alu",
                "peierls_options": dict(use_po),
                "num_ec_cycles": n_win_blk,
                "surgery_bridge_qubits": q_bridge,
                "unconditional": True,
                "use_all_orders": True,
                "use_sampled_f_factor": False,
                "mixing_tier": 1,
                "calls": use_calls,
                "magic_per_call": max(1, n_ccz_per_call if n_ccz_per_call > 0 else n_t_per_call),
                "decoder": dec_cfg,
                "outer_code": {"s_data": s_data, "n_outer": n_outer, "d_outer": cur_do},
                "certified_cluster_terms": cert_terms,
                "consumed_resources": {rkind: n_magic_needed},
                "qldpc_factories": {rkind: fac_cfg},
                "logical_gate_lowering": {
                    "path": "path1_fetch_alu",
                    "n_transfers": n_xfer_total,
                    "n_min_xfer_per_call": dag["N_min_xfer"],
                    "lg1_transfer": {
                        "d_hot": cur_dh,
                        "w_blk": n_outer,
                        "r_maj": use_r_maj,
                        "b": b_batch,
                        "phys_q_per_bb": phys_q_per_bb,
                        "bridge_qubits": q_bridge,
                        "unit_ticks": xfer_t,
                        **({"bridge_registry_id": sp_pp[0], "bridge_registry_sha256": sp_pp[1]} if sp_pp is not None else {}),
                        "bridge_bank": {
                            "retry_cap": 6,
                            "slots_per_bank": 1,
                            "accept_prob_lower": p_br_acc_lo,
                            "cond_error_upper": "0" if p_val == 0 else "1/1000000000",
                            "bank_qubits": bank_q,
                            "bank_ticks": bank_ticks,
                        },
                    },
                    "hot_alu": {
                        "d_hot": cur_dh,
                        "q_hot": q_hot,
                        "clifford_windows": cliff_wins,
                        "memory_windows": mem_wins,
                        **({"surgery_registry_id": sp_pp[0], "surgery_registry_sha256": sp_pp[1]} if sp_pp is not None else {}),
                        **({"memory_registry_id": sp_mem[0], "memory_registry_sha256": sp_mem[1]} if sp_mem is not None else {}),
                    },
                },
            },
            "provenance": {
                "origin": "ftqc-arithmetic-competition-2026-rs-over-bb-lg1",
                "problem_id": str(problem.get("problem_id", "")),
                "division_id": str(problem.get("division_id", "")),
                "code_family": f"{bb_code}_rs_path1",
            },
        }
        if rates_str is not None:
            cand["noise_rates"] = dict(problem["noise_rates"])
        return cand

    best_spec: dict[str, Any] | None = None
    best_vol: int | None = None
    fallback_spec: dict[str, Any] | None = None
    for cur_do in do_cands:
        for cur_dh in d_hot_cands:
            nm_err = _non_magic_err(cur_do, cur_dh)
            if (nm_err >= target_eps) if strict_less else (nm_err > target_eps):
                if cur_do == do_cands[-1] and cur_dh == d_hot_cands[-1] and fallback_spec is None:
                    try:
                        fallback_spec = _build_cand(cur_do, cur_dh, mag_cands[0])
                    except ValueError:
                        pass
                continue
            for cur_mag in mag_cands:
                try:
                    _rk_pre, _fc_pre, _fr_pre, _nm_pre = _get_fac(cur_mag)
                except ValueError:
                    continue
                _m_unit_pre = Fraction(0, 1) if p_val == 0 else _nonneg_rat(
                    _fr_pre.get("output_error_exact", _fr_pre.get("output_error_upper", "0")),
                    "fac.output_error",
                )
                _lb_pre = nm_err + Fraction(_nm_pre) * _m_unit_pre
                if (best_spec is not None or (cur_do < do_cands[-1] or cur_dh < d_hot_cands[-1])) and (
                    (_lb_pre >= target_eps) if strict_less else (_lb_pre > target_eps)
                ):
                    continue
                try:
                    cand = _build_cand(cur_do, cur_dh, cur_mag)
                except ValueError:
                    continue
                fallback_spec = cand
                from .algorithm_cert import _validate_macro_boxes
                from .rs_over_bb import _verify_magic_factories_for_rsbb

                s_info = _validate_macro_boxes(
                    cand["schedule"], cand["interface"], cand["hardware"], cand["connectivity"], True, strict=True
                )

                try:
                    tot_ft, _ = verify_path1_fetch_alu(
                        cand["ft_bound"],
                        p_val,
                        noise_model,
                        s_info,
                        True,
                        strict=True,
                        eff_rates=eff_rates_ver,
                        verify_magic_fn=_verify_magic_factories_for_rsbb,
                    )
                except ValueError:
                    continue
                ok = (tot_ft < target_eps) if strict_less else (tot_ft <= target_eps)
                if ok:
                    vol = cand["schedule"]["Q_peak"] * cand["schedule"]["D_ticks"]
                    if best_vol is None or vol < best_vol:
                        best_vol = vol
                        best_spec = cand
                    break
            if best_spec is not None and d_hot is None:
                break
        if best_spec is not None:
            break
    return best_spec if best_spec is not None else fallback_spec  # type: ignore[return-value]


def design_path2_rs_over_bb_spec(
    problem: dict[str, Any],
    *,
    qasm3: str | None = None,
    cert_root: Any = None,
    bb_code: str = "bb72",
    d_outer: int = 3,
    detector_range: int = 2,
    cluster_w: str = "w4",
    tcx_reg_ids: tuple[str, str] | None = None,
    fold_h_reg_ids: tuple[str, str] | None = None,
    idle_reg_ids: tuple[str, str] | None = None,
    outer_stages: int | None = None,
    d0_inblock: int = 3,
    inner_stages: int = 2,
    t_tcx: int = 21,
    calls: int | None = None,
) -> dict[str, Any]:
    """Design a valid strict-mode Path 2 (`path2_transversal_rs`) competition spec for Track W1 or Track W2 SIMD."""
    from ftqc.registry import verify_registry_cluster_term
    from .algorithm_cert import _run_logical_checks
    from .inblock_factory import certify_inblock_distillation_factory
    from .lowering_audit import extract_required_logical_counts
    from .rs_over_bb import _resolve_problem_qasm3

    p_str = str(problem["p"])
    p_val = Fraction(p_str)
    target_eps = Fraction(str(problem["target_eps"]))
    strict_less = bool(problem.get("strict_less", False))
    noise_model = str(problem.get("noise_model", "IID-Dep"))
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    react_lat = int(problem.get("latency_ticks", problem.get("reaction_latency_ticks", 0)))
    program_qasm = _resolve_problem_qasm3(problem, qasm3=qasm3, cert_root=cert_root)
    prob_spec = dict(problem.get("problem_spec", {}))
    logical_checks = [{"kind": "qasm3-arith", "problem_spec": prob_spec, "qasm3": program_qasm}]
    lout = _run_logical_checks(logical_checks, None)
    extract_required_logical_counts(lout)

    dag = analyze_circuit_gates_and_cuts(program_qasm, s_data=12)
    q_alg = dag["q_alg"]
    s_data = 12
    is_w1 = calls is not None and int(calls) == 1
    if is_w1:
        k_outer = 1
    elif p_val <= Fraction(1, 50000):
        k_outer = max(2, (q_alg + s_data - 1) // s_data)
    else:
        k_outer = min(4, max(2, (q_alg + s_data - 1) // s_data))
    phys_q_per_bb = 144 if bb_code == "bb72" else 288
    rates = {k: Fraction(str(v)) for k, v in problem["noise_rates"].items()} if "noise_rates" in problem else None
    eff_rates_ver = rates if rates is not None else {k: p_val for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    max_rate = max([p_val] + (list(rates.values()) if rates else []))
    dec_cfg = {"algorithm": "equivariant_localized", "detector_range": detector_range}

    id_x, id_z = idle_reg_ids or (f"{bb_code}_bbp_r2_x_{cluster_w}", f"{bb_code}_bbp_r2_z_{cluster_w}")
    if tcx_reg_ids is not None:
        tx_x, tx_z = tcx_reg_ids
    elif bb_code == "bb72":
        tx_x, tx_z = ("bb72_tcx_r1_r2_x_w3", "bb72_tcx_r1_r2_z_w3")
    else:
        tx_r = "r2" if p_val <= Fraction(1, 20000) else "r1"
        tx_x, tx_z = (f"bb144_tcx_r1_{tx_r}_x_w3", f"bb144_tcx_r1_{tx_r}_z_w3")
    if fold_h_reg_ids is not None:
        fh_x, fh_z = fold_h_reg_ids
    else:
        fh_x, fh_z = (f"{bb_code}_fold_h_r2_x_w3", f"{bb_code}_fold_h_r2_z_w3")

    vx_id = verify_registry_cluster_term({"registry_id": id_x}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
    vz_id = verify_registry_cluster_term({"registry_id": id_z}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
    vx_tx = verify_registry_cluster_term({"registry_id": tx_x}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
    vz_tx = verify_registry_cluster_term({"registry_id": tx_z}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)

    d_ccz = dag["D_CCZ"]
    d_cx = dag["D_CX"]
    d_h = dag["D_H"]
    t_meas = 1
    t_tele = 4 * t_tcx + 4 * t_meas
    t_fold_h = 21

    vx_fh = vz_fh = None
    if d_h > 0:
        vx_fh = verify_registry_cluster_term({"registry_id": fh_x}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
        vz_fh = verify_registry_cluster_term({"registry_id": fh_z}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)

    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

    c_obj = load_uhr_css_code(bb_code)
    blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
    inner_bler = Fraction(vx_id["ler_exact"]) + Fraction(vz_id["ler_exact"])
    tcx_bler = Fraction(vx_tx["ler_exact"]) + Fraction(vz_tx["ler_exact"])
    inner_res_cache: dict[int, dict[str, Any]] = {}

    do_cands = [d_outer] if p_val == 0 else [d_outer, d_outer + 2, d_outer + 4, d_outer + 6, d_outer + 8, d_outer + 10]
    st_cands = [outer_stages] if outer_stages is not None else ([0] if p_val == 0 else [1, 2, 3, 4, 5])
    d0_cands = [d0_inblock] if p_val == 0 else [d0_inblock]
    max_simd = s_data * k_outer
    use_calls = max_simd if calls is None else int(calls)

    def _build_p2(cur_do: int, cur_st: int, cur_d0: int) -> dict[str, Any]:
        n_outer = k_outer + 2 * (cur_do - 1)
        if p_val > 0 and qrs.rs_tier1_space_failure(n_outer, cur_do, tcx_bler, noise_model=noise_model) >= target_eps:
            raise ValueError("outer distance too small for target_eps")
        d_ticks_logic = max(20, d_ccz * (t_tele + react_lat) + d_cx * t_tcx + d_h * t_fold_h)
        spec_blks = (
            d_ccz * (max(0, q_alg - 3) * n_outer * (t_tele + react_lat) + min(3, q_alg) * n_outer * (react_lat + t_tcx + t_meas))
            + d_cx * max(0, q_alg - 2) * n_outer * t_tcx
            + d_h * max(0, q_alg - 1) * n_outer * t_fold_h
        )
        idle_wins_half = max(1, (spec_blks + 39) // 40)
        tcx_wins_half = max(1, (dag["n_cx_total"] + 3 * dag["n_ccz_total"]) * n_outer)
        cert_terms = [
            {"registry_id": id_x, "registry_sha256": vx_id["sha256"], "count": idle_wins_half, "role": "spectator_idle"},
            {"registry_id": id_z, "registry_sha256": vz_id["sha256"], "count": idle_wins_half, "role": "spectator_idle"},
            {"registry_id": tx_x, "registry_sha256": vx_tx["sha256"], "count": tcx_wins_half, "role": "tcx_gate"},
            {"registry_id": tx_z, "registry_sha256": vz_tx["sha256"], "count": tcx_wins_half, "role": "tcx_gate"},
        ]
        if d_h > 0 and vx_fh is not None and vz_fh is not None:
            fh_cnt = max(1, dag["n_h_total"] * n_outer)
            cert_terms.extend([
                {"registry_id": fh_x, "registry_sha256": vx_fh["sha256"], "count": fh_cnt, "role": "fold_h_gate"},
                {"registry_id": fh_z, "registry_sha256": vz_fh["sha256"], "count": fh_cnt, "role": "fold_h_gate"},
            ])
        if n_outer <= 64:
            fold_h_cfg: dict[str, Any] = {"mode": "self_dual_f64"}
            anc_fold_q = 0
        else:
            psi_cz_err = qrs.rs_tier1_space_failure(
                n_outer,
                cur_do,
                Fraction(vx_tx["ler_exact"]) + Fraction(vz_tx["ler_exact"]),
                noise_model=noise_model,
            )
            fold_h_cfg = {
                "mode": "psi_cz_teleport",
                "ancilla_blocks": n_outer,
                "cat_verify_rounds": cur_do,
                "psi_cz_error_upper": "0" if p_val == 0 else _frac_str(psi_cz_err),
            }
            anc_fold_q = n_outer * phys_q_per_bb

        if cur_d0 not in inner_res_cache:
            inner_res_cache[cur_d0] = certify_inblock_distillation_factory(
                {
                    "scheme": "oratomic-5block-ccz",
                    "code": bb_code,
                    "physical_p": _frac_str(max_rate),
                    "noise": dec_noise,
                    "d0": cur_d0,
                    "stages": inner_stages,
                    "distillation_protocol": "ccz_batch_8t",
                    "batch_correlated": True,
                    "magic_source": "certified_distillation",
                },
                block_cluster_ler_exact=inner_bler,
                block_n=phys_q_per_bb,
                block_k=blk_k,
                block_ticks_per_round=20,
                strict=True,
            )
        inner_res = inner_res_cache[cur_d0]
        inner_err_str = str(inner_res["output_error_exact"])
        inner_unit_q = int(inner_res["unit_qubits"])
        inner_unit_t = int(inner_res["unit_ticks"])
        k_reg = 12 * k_outer
        p_in_conc = 1 if cur_st == 0 else min(64, 8 ** cur_st)

        n_ccz_total = max(1, use_calls * max(1, dag["n_ccz_total"]))
        out_per_batch = 1 if use_calls == 1 else (12 * k_outer)
        n_batches = max(1, (n_ccz_total + out_per_batch - 1) // out_per_batch)
        p_in_fac = Fraction(0, 1) if p_val == 0 else Fraction(inner_err_str)
        pre_probe = certify_two_tier_rs_ccz_factory(
            {
                "scheme": "two-tier-rs-ccz",
                "cross_factory_interleaved": True,
                "K_reg": k_reg,
                "outer_stages": cur_st,
                "tier1_injection_weight": cur_do,
                "clifford_twirl": True,
                "phys_q_per_bb": phys_q_per_bb,
                "inner_parallel_factories": p_in_conc,
                "inner_factory_unit_qubits": inner_unit_q,
                "inner_factory_unit_ticks": inner_unit_t,
                "t_tcx": t_tcx,
                "inner_ccz_error_upper": "0" if p_val == 0 else inner_err_str,
                "ancilla_bank_error_upper": "0",
                "bank_retry_cap": 1,
                "bank_accept_prob_lower": "1/10000" if p_val > 0 else "1/1",
            },
            p_in_fac,
            Fraction(0, 1) if p_val == 0 else tcx_bler,
            outer_code={"n_outer": n_outer, "d_outer": cur_do},
            p_mem_blk=Fraction(0, 1) if p_val == 0 else inner_bler,
            strict=False,
        )
        p_acc_exact = pre_probe["p_acc_joint_exact"]
        if p_acc_exact <= 0:
            raise ValueError("C79-RS8-PACC-ZERO: p_acc_joint <= 0")
        p_acc_p2 = Fraction(1, 1) if p_val == 0 else _floor_frac(p_acc_exact, 10000)
        if p_acc_p2 <= 0:
            p_acc_p2 = Fraction(int(p_acc_exact * (10 ** 8)), 10 ** 8)
            if p_acc_p2 <= 0:
                raise ValueError("C79-RS8-PACC-ZERO: floored bank_accept_prob_lower <= 0")

        n_banks = 0 if cur_st == 0 else (8 ** cur_st - 1) // 7
        p2_retry = 1
        if Fraction(1, 1) - p_acc_p2 > 0:
            retry_mult = max(1, n_batches * max(1, n_banks))
            while Fraction(retry_mult) * ((Fraction(1, 1) - p_acc_p2) ** p2_retry) >= target_eps / 32:
                p2_retry += 1
                if p2_retry > 40:
                    break
        bank_rc = p2_retry if cur_st >= 1 else 1
        min_outer_triples = 1 if cur_st == 0 else (7 * cur_st + 1) + bank_rc
        fac_unit_q = 3 * min_outer_triples * n_outer * phys_q_per_bb + p_in_conc * inner_unit_q
        raw_triples = (8 ** cur_st) * k_outer
        raw_inner_cycles = (raw_triples + p_in_conc - 1) // p_in_conc
        fac_unit_t = max(
            20,
            raw_inner_cycles * inner_unit_t
            + ((raw_triples * cur_do * t_tcx + p_in_conc - 1) // p_in_conc)
            + n_banks * 2 * t_tcx,
        )
        t_fac_end = n_batches * p2_retry * fac_unit_t
        d_ticks = max(d_ticks_logic, t_fac_end + d_ccz * (t_tele + react_lat) + d_cx * t_tcx + d_h * t_fold_h)

        q_data = q_alg * n_outer * phys_q_per_bb + anc_fold_q
        q_fac = fac_unit_q
        q_peak = q_data + q_fac
        rkind = "ccz_two_tier"
        fac_cfg = {
            "scheme": "two-tier-rs-ccz",
            "cross_factory_interleaved": True,
            "K_reg": k_reg,
            "outer_stages": cur_st,
            "tier1_injection_weight": cur_do,
            "clifford_twirl": True,
            "phys_q_per_bb": phys_q_per_bb,
            "inner_parallel_factories": p_in_conc,
            "inner_ccz_error_upper": "0" if p_val == 0 else inner_err_str,
            "inner_factory_unit_qubits": inner_unit_q,
            "inner_factory_unit_ticks": inner_unit_t,
            "t_tcx": t_tcx,
            "ancilla_bank_error_upper": "0",
            "bank_retry_cap": bank_rc,
            "bank_accept_prob_lower": _frac_str(p_acc_p2),
            "unit_qubits": fac_unit_q,
            "unit_ticks": fac_unit_t,
        }
        if p_val > 0:
            pre_fac = certify_two_tier_rs_ccz_factory(
                fac_cfg,
                p_in_fac,
                tcx_bler,
                outer_code={"n_outer": n_outer, "d_outer": cur_do},
                p_mem_blk=inner_bler,
                strict=True,
            )
            if Fraction(n_batches) * pre_fac["output_error_exact"] >= target_eps:
                raise ValueError("factory magic error >= target_eps")
        boxes = [
            {
                "name": "two_tier_rs_ccz_fac",
                "kind": "factory",
                "q_start": q_data,
                "q_end": q_peak,
                "t_start": 0,
                "t_end": t_fac_end,
                "locations": fac_unit_q * t_fac_end,
                "produces": {
                    "kind": rkind,
                    "deliveries": n_batches,
                    "outputs_per_delivery": out_per_batch,
                    "accept_prob_lower": _frac_str(p_acc_p2),
                    "retry_cap": p2_retry,
                    "retry_mode": "sequential",
                    "unit_qubits": fac_unit_q,
                    "unit_ticks": fac_unit_t,
                },
                "factory": {
                    "name": "two_tier_rs_ccz_fac",
                    "resource": rkind,
                    "accept_prob_lower": _frac_str(p_acc_p2),
                    "unit_qubits": fac_unit_q,
                    "unit_ticks": fac_unit_t,
                    "batch_correlated": False,
                    "account_rejection": True,
                },
            },
            {
                "name": "rs_bb_transversal_wait",
                "kind": "idle",
                "q_start": 0,
                "q_end": q_data,
                "t_start": 0,
                "t_end": t_fac_end,
                "locations": q_data * t_fac_end,
            },
            {
                "name": "rs_bb_transversal_exec",
                "kind": "active",
                "q_start": 0,
                "q_end": q_data,
                "t_start": t_fac_end,
                "t_end": d_ticks,
                "locations": q_data * (d_ticks - t_fac_end),
                "consumes": [{"kind": rkind, "count": n_ccz_total}],
            },
        ]
        if t_fac_end < d_ticks:
            boxes.append({
                "name": "fac_tail_idle",
                "kind": "idle",
                "q_start": q_data,
                "q_end": q_peak,
                "t_start": t_fac_end,
                "t_end": d_ticks,
                "locations": fac_unit_q * (d_ticks - t_fac_end),
            })

        cand: dict[str, Any] = {
            "kind": "algorithm-cert",
            "cert_schema": "ftqc_algo_cert-3",
            "strict_competition": True,
            "algorithm": str(problem.get("algorithm", problem.get("problem_id", "arith_problem"))),
            "interface": str(problem.get("interface", "Track-II-S")),
            "calls": use_calls,
            "closed_box": True,
            "noise_model": noise_model,
            "p": p_str,
            "hardware": str(problem.get("hardware", "Clifford+T")),
            "connectivity": str(problem.get("connectivity", "All-to-All")),
            "target_eps": str(problem["target_eps"]),
            "strict_less": strict_less,
            "intrinsic": dict(problem.get("intrinsic_spec", {"mode": "exact-zero"})),
            "logical_checks": logical_checks,
            "schedule": {
                "mode": "macro-boxes",
                "Q_peak": q_peak,
                "D_ticks": d_ticks,
                "live_intervals": [[0, q_data, 0, d_ticks, f"path2_rs_bb_{bb_code}"]],
                "boxes": boxes,
            },
            "lowering_map": {
                "lowering_path": "path2_transversal_rs",
                "reaction_latency_ticks": react_lat,
                "min_logical_depth_ticks": max(1, dag["D_logical"] * max(1, react_lat)),
                "conditional_dependencies": [],
                "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                "resource_to_magic_units": {rkind: 1},
                "min_cluster_windows": sum(int(c["count"]) for c in cert_terms),
                "block_packing": {
                    "required_logical_qubits": q_alg,
                    "k_block": s_data,
                    "n_blocks": q_alg * n_outer,
                    "min_bridge_qubits": 0,
                },
            },
            "ft_bound": {
                "engine": "concat-rs-bb",
                "mode": "path2_transversal_rs",
                "num_ec_cycles": max(1, d_ccz + d_cx + d_h),
                "surgery_bridge_qubits": 0,
                "unconditional": True,
                "use_all_orders": True,
                "use_sampled_f_factor": False,
                "mixing_tier": 1,
                "calls": use_calls,
                "magic_per_call": max(1, dag["n_ccz_total"]),
                "decoder": dec_cfg,
                "outer_code": {"s_data": s_data, "n_outer": n_outer, "d_outer": cur_do},
                "certified_cluster_terms": cert_terms,
                "consumed_resources": {rkind: n_ccz_total},
                "qldpc_factories": {rkind: fac_cfg},
                "logical_gate_lowering": {
                    "path": "path2_transversal_rs",
                    "w1_option": "2b_qalg_codewords",
                    "bb_code": bb_code,
                    "q_alg": q_alg,
                    "n_ccz_per_call": dag["n_ccz_total"],
                    "n_cx_per_call": dag["n_cx_total"],
                    "n_h_per_call": dag["n_h_total"],
                    "D_CCZ": d_ccz,
                    "D_CX": d_cx,
                    "D_H": d_h,
                    "T_tcx": t_tcx,
                    "T_meas": t_meas,
                    "T_tele": t_tele,
                    "T_fold_h": t_fold_h,
                    "Delta_lat": react_lat,
                    "fold_h": fold_h_cfg,
                },
            },
            "provenance": {
                "origin": "ftqc-arithmetic-competition-2026-rs-over-bb-lg2",
                "problem_id": str(problem.get("problem_id", "")),
                "division_id": str(problem.get("division_id", "")),
                "code_family": f"{bb_code}_rs_path2",
            },
        }
        if "noise_rates" in problem:
            cand["noise_rates"] = dict(problem["noise_rates"])
        return cand

    best_spec: dict[str, Any] | None = None
    best_vol: int | None = None
    fallback_spec: dict[str, Any] | None = None
    for cur_do in do_cands:
        for cur_d0 in d0_cands:
            for cur_st in st_cands:
                try:
                    cand = _build_p2(cur_do, cur_st, cur_d0)
                except ValueError:
                    continue
                fallback_spec = cand
                from .algorithm_cert import _validate_macro_boxes

                s_info = _validate_macro_boxes(
                    cand["schedule"], cand["interface"], cand["hardware"], cand["connectivity"], True, strict=True
                )

                try:
                    tot_ft, _ = verify_path2_transversal_rs(
                        cand["ft_bound"],
                        p_val,
                        noise_model,
                        s_info,
                        True,
                        strict=True,
                        eff_rates=eff_rates_ver,
                    )
                except ValueError:
                    continue
                ok = (tot_ft < target_eps) if strict_less else (tot_ft <= target_eps)
                if ok:
                    vol = cand["schedule"]["Q_peak"] * cand["schedule"]["D_ticks"]
                    if best_vol is None or vol < best_vol:
                        best_vol = vol
                        best_spec = cand
        if best_spec is not None:
            break
    return best_spec if best_spec is not None else fallback_spec  # type: ignore[return-value]
