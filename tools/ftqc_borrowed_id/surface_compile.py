"""Closed-box 2D rotated surface-code compiler & matching_peierls certifier for SGJ factories.

Zero IEEE-754 floats, zero ast.Div (`/`), zero heuristic surface-code formulas.
Every memory, lattice-surgery, and injection-growth window is priced directly via
`ftqc_compose.surface_magic_factory` and `ftqc_decoders.matching_peierls`.
"""

from __future__ import annotations

import base64
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from typing import Any

from .borrowed_id import BorrowedIdentityFactory, compute_active_qubits, get_sgj_catalog_factory
from .catalytic import certify_catalytic_10_2_2, certify_catalytic_11_1_2
from .cyclotomic import frac_div, parse_exact_fraction, round_down_str, round_up_str

# scheme -> (factory_key, target_kind, outputs_per_delivery, output_patches_per_delivery)
_SGJ_SINGLE_SCHEMES: dict[str, tuple[str, str, int, int]] = {
    "surface-sgj10-2t": ("catalytic_10_2_2", "2t", 2, 2),
    "surface-sgj11-t": ("catalytic_11_1_2", "t", 1, 1),
    "surface-sgj12-cs": ("sgj_12_2_2_cs", "cs", 1, 2),
    "surface-sgj12-cs2-ccz": ("sgj_12_3_2_cs2_ccz", "ccz", 1, 3),
    "surface-sgj20-4t": ("sgj_20_4_2_t4", "4t", 4, 4),
    "surface-sgj26-6t": ("sgj_26_6_2_t6", "6t", 6, 6),
    "surface-sgj84-ccz": ("sgj_8_4_2_ccz_padded", "ccz", 1, 3),
    "surface-sgj14-2ccz": ("sgj_14_6_2_2ccz", "2ccz", 2, 6),
    "surface-sgj18-2cs": ("sgj_18_4_2_2cs", "2cs", 2, 4),
    "surface-sgj18-cs-ccz": ("sgj_18_5_2_cs_ccz", "cs_ccz", 2, 5),
}

# scheme -> (s1_scheme, s2_catalog_key, k1_outputs_per_s1, s2_outputs_per_block, s2_target_kind)
_SGJ_TWO_STAGE_SCHEMES: dict[str, tuple[str, str, int, int, str]] = {
    "surface-sgj11-to-cube8-ccz": ("surface-sgj11-t", "cube_8_3_2_ccz", 1, 1, "ccz"),
    "surface-sgj10-to-cube8-ccz": ("surface-sgj10-2t", "cube_8_3_2_ccz", 2, 1, "ccz"),
    "surface-sgj20-to-cube8-ccz": ("surface-sgj20-4t", "cube_8_3_2_ccz", 4, 1, "ccz"),
    "surface-sgj11-to-sgj14-2ccz": ("surface-sgj11-t", "sgj_14_6_2_2ccz", 1, 2, "2ccz"),
    "surface-sgj10-to-sgj14-2ccz": ("surface-sgj10-2t", "sgj_14_6_2_2ccz", 2, 2, "2ccz"),
    "surface-rm15-to-sgj14-2ccz": ("surface-recycled-rm15-t", "sgj_14_6_2_2ccz", 1, 2, "2ccz"),
    "surface-bh14-to-sgj14-2ccz": ("surface-bh14-t", "sgj_14_6_2_2ccz", 2, 2, "2ccz"),
    "surface-sgj11-to-bgm36-ccz": ("surface-sgj11-t", "bgm_36_3_3_cs2_ccz", 1, 1, "ccz"),
    "surface-sgj10-to-bgm36-ccz": ("surface-sgj10-2t", "bgm_36_3_3_cs2_ccz", 2, 1, "ccz"),
}

SGJ_ALL_SURFACE_SCHEMES = frozenset(_SGJ_SINGLE_SCHEMES.keys()) | frozenset(_SGJ_TWO_STAGE_SCHEMES.keys())


def _ceil_div(num: int, den: int) -> int:
    return (num + den - 1) // den


def _quantize_rel_up(r_in: Fraction, sig_bits: int = 64) -> Fraction:
    """Keep exact Fraction unless denominator exceeds 128 bits, then ceil with >= sig_bits precision."""
    if r_in <= 0:
        return r_in
    if r_in > Fraction(1, 2):
        raise ValueError(f"QUANTIZE-PROB-OVERFLOW: r_in={r_in} > 1/2 cannot be safely quantized")
    p_bits = max(r_in.numerator.bit_length(), r_in.denominator.bit_length())
    if p_bits <= 128:
        return r_in
    shift = max(sig_bits, sig_bits + r_in.denominator.bit_length() - r_in.numerator.bit_length())
    den_q = 1 << shift
    num_q = (r_in.numerator * den_q + r_in.denominator - 1) // r_in.denominator
    return min(Fraction(1, 1), Fraction(num_q, den_q))


_PATCHES_PER_OUTPUT_KIND: dict[str, int] = {
    "t": 1,
    "2t": 2,
    "4t": 4,
    "6t": 6,
    "cs": 2,
    "2cs": 4,
    "ccz": 3,
    "2ccz": 6,
    "cs_ccz": 5,
}


def _derive_separable_output_count(alg: dict[str, Any], k: int) -> int:
    """Count separable connected output components across non-Clifford target monomials."""
    monos = alg["clean_target"].non_clifford_monomials()
    if not monos:
        monos = alg["target"].non_clifford_monomials()
    if not monos:
        return 1
    adj: dict[int, set[int]] = {}
    for mask in monos:
        bits = [q for q in range(k) if (mask >> q) & 1]
        for q in bits:
            adj.setdefault(q, set()).update(bits)
    if not adj:
        return 1
    seen: set[int] = set()
    comps = 0
    for q in sorted(adj):
        if q in seen:
            continue
        comps += 1
        stack = [q]
        seen.add(q)
        while stack:
            cur = stack.pop()
            for nb in adj[cur]:
                if nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
    return max(1, comps)


_MAX_LRAT_PROOF_BYTES = 16_000_000


def _decode_and_verify_lrat_for_factory(
    fac: BorrowedIdentityFactory,
    target_d: int,
    lrat_proof: Any,
) -> dict[str, Any]:
    """Check an UNSAT weight <= target_d - 1 LRAT proof against `fac` via `ftqc_codes.lrat.check`."""
    from ftqc_codes import cnf as codes_cnf
    from ftqc_codes import lrat as codes_lrat

    if target_d < 3:
        raise ValueError(f"LRAT-TARGET-INVALID: expected target_d >= 3, got {target_d}")
    want_sha: str | None = None
    proof_bytes: bytes
    if isinstance(lrat_proof, (bytes, bytearray)):
        proof_bytes = bytes(lrat_proof)
    elif isinstance(lrat_proof, str):
        if lrat_proof.startswith("b64gz:"):
            raw_gz = base64.b64decode(lrat_proof[6:].encode("ascii"), validate=True)
            proof_bytes = gzip.decompress(raw_gz)
        elif lrat_proof.startswith("base64:"):
            proof_bytes = base64.b64decode(lrat_proof[7:].encode("ascii"), validate=True)
        else:
            proof_bytes = lrat_proof.encode("ascii")
    elif isinstance(lrat_proof, dict):
        if "sha256" in lrat_proof and lrat_proof["sha256"] is not None:
            want_sha = str(lrat_proof["sha256"]).strip().lower()
            if len(want_sha) != 64 or any(c not in "0123456789abcdef" for c in want_sha):
                raise ValueError("LRAT-DIGEST-MISMATCH: invalid 64-hex lrat_proof.sha256")
        if "b64gz" in lrat_proof and lrat_proof["b64gz"] is not None:
            raw_gz = base64.b64decode(str(lrat_proof["b64gz"]).encode("ascii"), validate=True)
            proof_bytes = gzip.decompress(raw_gz)
        elif "text" in lrat_proof and lrat_proof["text"] is not None:
            proof_bytes = str(lrat_proof["text"]).encode("ascii")
        else:
            raise ValueError("LRAT-PROOF-INVALID: lrat_proof dict must contain 'b64gz' or 'text'")
    else:
        raise ValueError("LRAT-PROOF-INVALID: unsupported lrat_proof payload type")

    if len(proof_bytes) > _MAX_LRAT_PROOF_BYTES:
        raise ValueError(f"LRAT-PROOF-TOO-LARGE: {len(proof_bytes)} > {_MAX_LRAT_PROOF_BYTES}")
    actual_sha = hashlib.sha256(proof_bytes).hexdigest()
    if want_sha is not None and actual_sha != want_sha:
        raise ValueError(f"LRAT-DIGEST-MISMATCH: LRAT sha256 {actual_sha!r} != expected {want_sha!r}")

    faults = fac.fault_pairs()
    n_in = len(faults)
    chk_rows = [0] * fac.r
    out_rows = [0] * fac.k
    for m, (pm, sm) in enumerate(faults):
        for a in range(fac.k):
            if (pm >> a) & 1:
                out_rows[a] |= 1 << m
        for b in range(fac.r):
            if (sm >> b) & 1:
                chk_rows[b] |= 1 << m
    formula = codes_cnf.Formula(n_in, chk_rows, out_rows, target_d - 1)
    try:
        stats = codes_lrat.check(formula.dimacs(), proof_bytes)
    except (codes_lrat.ProofError, ValueError, UnicodeDecodeError) as exc:
        raise ValueError(f"LRAT-PROOF-INVALID: {exc}") from exc
    return {
        "verified": True,
        "target_d": int(target_d),
        "weight_cap": int(target_d - 1),
        "lrat_sha256": actual_sha,
        "steps": int(stats["steps"]),
        "hints": int(stats["hints"]),
    }


def _audit_ppr_layout_for_factory(
    fac: BorrowedIdentityFactory,
    *,
    catalog_name: str = "",
    alg: dict[str, Any] | None = None,
    distance_cert: Any = None,
    use_recycle: bool = True,
) -> dict[str, Any]:
    """Compute exact recycled (or unrecycled) 3 x C_tiles surface layout for any `BorrowedIdentityFactory`."""
    if alg is None:
        alg = fac.verify_algebraic_structure(require_non_clifford=True)
    dcert = distance_cert if distance_cert is not None else fac.certify_distance(use_sat_if_available=False)
    rec = compute_active_qubits(fac, max_bnb_nodes=80_000) if use_recycle else {"events": None, "active_qubits": fac.n_wires}

    a_cnt = int(rec["active_qubits"])
    c_tiles = _ceil_div(a_cnt + 4, 2)
    non_bus_slots = [(r, col) for col in range(c_tiles) for r in (0, 2)]

    events = rec.get("events")
    ppr_ops: list[tuple[int, int]] = []
    chk_windows_info: list[tuple[int, int, tuple[int, ...]]] = []

    if events:
        wire_close: dict[int, int] = {}
        for ev_idx, ev in enumerate(events):
            if ev[0] == "MX_CHECK":
                wire_close[fac.k + ev[2]] = ev_idx
        chk_cz_by_ev: dict[int, list[int]] = {}
        for u, chk_idx in alg["check_cz_corrections"]:
            chk_w = fac.k + chk_idx
            tu = wire_close.get(u, 10 ** 9)
            tc = wire_close.get(chk_w, 10 ** 9)
            first_ev = tu if tu <= tc else tc
            other_w = chk_w if tu <= tc else u
            chk_cz_by_ev.setdefault(first_ev, []).append(other_w)
        wire_to_pq: dict[int, int] = {}
        for ev_idx, ev in enumerate(events):
            kind = ev[0]
            if kind == "INIT_PLUS":
                _, pq, wid = ev
                wire_to_pq[wid] = pq
            elif kind == "PPR":
                _, pm, g, _ = ev
                ppr_ops.append((pm, g))
            elif kind == "MX_CHECK":
                _, pq, chk_id = ev
                wj = fac.k + chk_id
                s_pow = alg["check_s_corrections"].get(chk_id, 0)
                partner_pqs = tuple(wire_to_pq[w] for w in chk_cz_by_ev.get(ev_idx, []))
                chk_windows_info.append((pq, s_pow, partner_pqs))
                del wire_to_pq[wj]
        out_pqs = tuple(rec["output_physical_qubits"])
    else:
        # Unrecycled layout: physical qubits 0..n_wires-1
        a_cnt = fac.n_wires
        c_tiles = _ceil_div(a_cnt + 4, 2)
        non_bus_slots = [(r, col) for col in range(c_tiles) for r in (0, 2)]
        ppr_ops = list(zip(fac.columns, fac.coeffs))
        for b in range(fac.r):
            chk_pq = fac.k + b
            s_pow = alg["check_s_corrections"].get(b, 0)
            partners = [u for (u, cb) in alg["check_cz_corrections"] if cb == b]
            partners += [a for (a, cb) in alg["output_check_cz_corrections"] if cb == b]
            chk_windows_info.append((chk_pq, s_pow, tuple(partners)))
        out_pqs = tuple(range(fac.k))

    ordered_pqs = list(out_pqs) + [pq for pq in range(a_cnt) if pq not in out_pqs]
    pq_coord: dict[int, tuple[int, int]] = {}
    for idx_pq, pq in enumerate(ordered_pqs):
        pq_coord[pq] = non_bus_slots[idx_pq]
    cat_y_0 = non_bus_slots[a_cnt]
    cat_y_1 = non_bus_slots[a_cnt + 1]
    inj_0 = non_bus_slots[a_cnt + 2]
    inj_1 = non_bus_slots[a_cnt + 3]

    mu_total = 0
    for c_idx, (pm, _g) in enumerate(ppr_ops):
        part_cols = [pq_coord[pq][1] for pq in range(a_cnt) if (pm >> pq) & 1]
        inj_c = inj_0 if c_idx % 2 == 0 else inj_1
        cat_c = cat_y_0 if c_idx % 2 == 0 else cat_y_1
        all_cols = part_cols + [inj_c[1], cat_c[1]]
        w_c = pm.bit_count()
        s_c = max(all_cols) - min(all_cols) + 1
        mu_total += 1 + 2 * (w_c + s_c)

    chk_surg_wins = 0
    chk_rounds = 0
    for pq, s_pow, partner_pqs in chk_windows_info:
        if s_pow in (1, 3):
            chk_surg_wins += 1
            chk_rounds += 1
        if partner_pqs:
            cols = [pq_coord[pq][1]] + [pq_coord[upq][1] for upq in partner_pqs]
            s_chk = max(cols) - min(cols) + 1
            chk_surg_wins += 1 + len(partner_pqs) + s_chk
        chk_rounds += 1

    out_cliff = alg["output_clifford_corrections"]
    out_s_nonpauli = sum(1 for s in out_cliff.get("s_powers", {}).values() if s in (1, 3))
    out_cz_corr = out_cliff.get("cz_pairs", [])
    out_cz_wins = 0
    for qa, qb in out_cz_corr:
        s_ab = abs(pq_coord[out_pqs[qa]][1] - pq_coord[out_pqs[qb]][1]) + 1
        out_cz_wins += 2 * (2 + s_ab)
    out_rounds = out_s_nonpauli + 2 * len(out_cz_corr)

    conv_wins = 0
    conv_rounds = 0
    if catalog_name == "sgj_12_3_2_cs2_ccz":
        s_12 = abs(pq_coord[out_pqs[1]][1] - pq_coord[out_pqs[2]][1]) + 1
        s_y = max(abs(pq_coord[out_pqs[0]][1] - cat_y_0[1]), abs(pq_coord[out_pqs[1]][1] - cat_y_0[1])) + 1
        conv_wins = 2 * (2 + s_12) + 2 * (1 + s_y)
        conv_rounds = 4
    elif catalog_name == "sgj_8_4_2_ccz_padded":
        # 3 CNOTs disentangle output qubit 3 -> |+> leaving 3 CCZ output patches
        cols4 = [pq_coord[out_pqs[i]][1] for i in range(4)]
        s_4 = max(cols4) - min(cols4) + 1
        conv_wins = 3 * 2 * (2 + s_4)
        conv_rounds = 6

    return {
        "factory": fac,
        "alg": alg,
        "distance_cert": dcert,
        "active_qubits": a_cnt,
        "c_tiles": c_tiles,
        "total_tiles": 3 * c_tiles,
        "n_ppr": len(ppr_ops),
        "mu_total": mu_total,
        "chk_surg_wins": chk_surg_wins,
        "chk_rounds": chk_rounds,
        "out_s_nonpauli": out_s_nonpauli,
        "out_cz_wins": out_cz_wins,
        "out_rounds": out_rounds,
        "conv_wins": conv_wins,
        "conv_rounds": conv_rounds,
    }


@lru_cache(maxsize=32)
def _audit_sgj_ppr_layout(catalog_name: str, target_kind: str) -> dict[str, Any]:
    """Compute exact recycled layout & surgery/memory window counts on a 3 x C_tiles surface grid."""
    fac = get_sgj_catalog_factory(catalog_name)
    return _audit_ppr_layout_for_factory(fac, catalog_name=catalog_name)


def _derive_borrowed_id_magic_kind(alg: dict[str, Any]) -> str:
    """Derive certified magic family ('ccz' vs 't') strictly from target polynomial degree."""
    monos = alg["clean_target"].non_clifford_monomials() or alg["target"].non_clifford_monomials()
    if any(mask.bit_count() >= 3 for mask in monos):
        return "ccz"
    return "t"


def _audit_borrowed_id_ppr_layout(
    fac: BorrowedIdentityFactory,
    *,
    lrat_proof: Any = None,
    claimed_distance: int | None = None,
    use_recycle: bool = True,
) -> dict[str, Any]:
    """Audit arbitrary BYO `BorrowedIdentityFactory` (d >= 2, mandatory LRAT proof when d >= 3)."""
    alg = fac.verify_algebraic_structure(require_non_clifford=True)
    dcert = fac.certify_distance(use_sat_if_available=False)
    if dcert.distance < 2:
        raise ValueError(f"DISTANCE-1-UNCHECKED-INPUT: factory {fac.name!r} distance {dcert.distance} < 2")
    if claimed_distance is not None:
        if type(claimed_distance) is not int or claimed_distance < 2:
            raise ValueError(f"INVALID-DISTANCE-CLAIM: claimed_distance must be int >= 2, got {claimed_distance!r}")
        if dcert.distance < claimed_distance:
            raise ValueError(
                f"DISTANCE-CLAIM-MISMATCH: factory {fac.name!r} certified distance {dcert.distance} < claimed {claimed_distance}"
            )
    lrat_info: dict[str, Any] | None = None
    if dcert.distance >= 3 or (claimed_distance is not None and claimed_distance >= 3):
        if lrat_proof is None:
            raise ValueError(
                f"LRAT-PROOF-REQUIRED: borrowed_id_factory {fac.name!r} (d={dcert.distance}) requires ftqc_codes.lrat proof"
            )
        lrat_info = _decode_and_verify_lrat_for_factory(fac, dcert.distance, lrat_proof)
    lay = _audit_ppr_layout_for_factory(
        fac,
        alg=alg,
        distance_cert=dcert,
        use_recycle=use_recycle,
    )
    lay["lrat_info"] = lrat_info
    lay["outputs_per_delivery"] = _derive_separable_output_count(alg, fac.k)
    lay["output_patches_per_delivery"] = fac.k
    lay["magic_kind"] = _derive_borrowed_id_magic_kind(alg)
    return lay


def _audit_catalytic_layout(cat_key: str) -> dict[str, Any]:
    """Conservative 3 x 4 surface-grid layout & Clifford window census for [[10,2,2]] and [[11,1,2]]."""
    a_cnt = 4
    c_tiles = 4  # 3 x 4 = 12 tiles (4 data + 2 cat + 2 inj + 4 bus)
    # 4 active qubits placed on columns 0, 0, 1, 1 (rows 0, 2), worst-case bus span <= 4
    n_t = 10 if cat_key == "catalytic_10_2_2" else 11
    # L0 has 7 multi-qubit rotations (weights 4,3,3,3,2,2,2; max span 4) + (T_0 if 10) + T^\dag_1 + T_1 (+ T_2, T_3 if 11)
    l0_weights = (3, 3, 2, 4, 3, 2, 2)
    mu_l0 = sum(1 + 2 * (w + 4) for w in l0_weights)
    mu_single = (n_t - 7) * (1 + 2 * (1 + 4))
    # Intermediate Cliffords:
    # - sqrt(X)_1 (1 win, 1 rd)
    # - C_1(X_2 X_3) (2*(3+4)=14 wins, 2 rds)
    # - 2 * C^-_1(Z_2 Z_3) (2 * 2 * (3+4) = 28 wins, 4 rds)
    # - S^\dag gates: 1 for 10_2_2 (1 win, 1 rd); 3 for 11_1_2 (3 wins, 3 rds)
    # - X measurements: 2 for 10_2_2 (2 rds); 3 for 11_1_2 (3 rds)
    s_dag_cnt = 1 if cat_key == "catalytic_10_2_2" else 3
    meas_cnt = 2 if cat_key == "catalytic_10_2_2" else 3
    cliff_surg_wins = 1 + 14 + 28 + s_dag_cnt
    cliff_rounds = 1 + 2 + 4 + s_dag_cnt + meas_cnt
    return {
        "cat_key": cat_key,
        "active_qubits": a_cnt,
        "c_tiles": c_tiles,
        "total_tiles": 3 * c_tiles,
        "n_ppr": n_t,
        "mu_total": mu_l0 + mu_single,
        "cliff_surg_wins": cliff_surg_wins,
        "cliff_rounds": cliff_rounds,
    }


def certify_surface_sgj_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify any single-stage or two-stage closed-box 2D surface-code SGJ factory."""
    from ftqc_compose.surface_magic_factory import (
        _build_patch_expansion_circuit,
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
        _peierls_tuple_to_kwargs,
        _pos_int,
        _rates_tuple_to_dict,
        _reject_floats,
        certify_surface_ppr_factory,
        certify_surface_t_injection_and_growth,
    )
    from ftqc_decoders.dem import parse_exact_probability
    from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

    _reject_floats(spec, "spec")
    scheme = str(spec["scheme"])
    if scheme in _SGJ_TWO_STAGE_SCHEMES:
        return certify_surface_sgj_two_stage_factory(spec)
    if scheme not in _SGJ_SINGLE_SCHEMES:
        raise ValueError(f"Unknown SGJ surface factory scheme {scheme!r}")

    cat_key, target_kind, k_out, n_patches = _SGJ_SINGLE_SCHEMES[scheme]
    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    if noise not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")
    d0 = _pos_int(spec.get("d0", 7), "d0")
    d_fac = _pos_int(spec.get("d_fac", spec.get("d2", spec.get("d1", 15))), "d_fac")
    r_inj = _pos_int(spec.get("r_inj", 6), "r_inj")
    out_kind = str(spec.get("output_kind", f"{target_kind}_d{d_fac}"))
    if d0 % 2 == 0 or d_fac % 2 == 0 or d0 > d_fac:
        raise ValueError(f"Require odd d0 <= d_fac, got ({d0}, {d_fac})")

    noise_rates = spec.get("noise_rates")
    peierls_options = spec.get("peierls_options")
    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)

    inj_growth = certify_surface_t_injection_and_growth(
        d0,
        d_fac,
        p,
        noise=noise,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
        r_inj=r_inj,
    )
    r_in = Fraction(inj_growth["r_in_exact"])
    inj_exh_unit = Fraction(inj_growth["inj_exhaustion_per_t_exact"])
    t_ps = int(inj_growth["t_ps_rounds"])

    if cat_key in ("catalytic_10_2_2", "catalytic_11_1_2"):
        lay = _audit_catalytic_layout(cat_key)
        r_eval = _quantize_rel_up(r_in)
        if cat_key == "catalytic_10_2_2":
            cres = certify_catalytic_10_2_2(r_eval)
            p_acc_dist = Fraction(cres["acceptance_lower_exact"])
            eps_dist = Fraction(cres["conditional_joint_infidelity_upper_exact"])
        else:
            cres = certify_catalytic_11_1_2(r_eval)
            p_acc_dist = Fraction(cres["acceptance_lower_exact"])
            eps_dist = Fraction(cres["conditional_infidelity_upper_exact"])
        n_ppr = lay["n_ppr"]
        a_cnt = lay["active_qubits"]
        total_tiles = lay["total_tiles"]
        c_tiles = lay["c_tiles"]
        n_surg = lay["mu_total"] + lay["cliff_surg_wins"]
        t_unit = r_inj * t_ps + d0 + 2 * d_fac + 2 * n_ppr * d_fac + lay["cliff_rounds"] * d_fac
        n_mem = (a_cnt + 2) * _ceil_div(t_unit, d_fac) + n_ppr
    else:
        lay = _audit_sgj_ppr_layout(cat_key, target_kind)
        fac: BorrowedIdentityFactory = lay["factory"]
        r_eval = _quantize_rel_up(r_in) if (fac.r + fac.k) > 10 else r_in
        fres = fac.evaluate_at_p(r_eval, distance_cert=lay["distance_cert"])
        p_acc_dist = Fraction(fres["acceptance_lower_exact"])
        eps_dist = Fraction(fres["conditional_infidelity_upper_exact"])
        n_ppr = lay["n_ppr"]
        a_cnt = lay["active_qubits"]
        total_tiles = lay["total_tiles"]
        c_tiles = lay["c_tiles"]
        n_surg = (
            lay["mu_total"]
            + lay["chk_surg_wins"]
            + lay["out_s_nonpauli"]
            + lay["out_cz_wins"]
            + lay["conv_wins"]
        )
        t_unit = (
            r_inj * t_ps
            + d0
            + 2 * d_fac
            + 2 * n_ppr * d_fac
            + (lay["chk_rounds"] + lay["out_rounds"] + lay["conv_rounds"]) * d_fac
        )
        n_mem = (a_cnt + 2) * _ceil_div(t_unit, d_fac) + n_ppr

    eps_mem = _cached_surface_memory_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)
    eps_surg = _cached_surface_surgery_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)
    eps_cliff = min(Fraction(1, 1), n_surg * eps_surg + n_mem * eps_mem + n_ppr * inj_exh_unit)

    one = Fraction(1, 1)
    p_acc = max(Fraction(0, 1), (one - eps_cliff) * p_acc_dist)
    bayes_num = (one - eps_cliff) * p_acc_dist * eps_dist + eps_cliff
    bayes_den = (one - eps_cliff) * p_acc_dist + eps_cliff
    eps_out = one if bayes_den <= 0 else min(one, frac_div(bayes_num, bayes_den))
    if p_acc <= 0:
        raise ValueError(f"{scheme} acceptance probability dropped to <= 0")

    unit_q = total_tiles * (2 * d_fac * d_fac)
    batch_corr = k_out > 1

    return {
        "mode": "surface-sgj-factory",
        "scheme": scheme,
        "catalog_name": cat_key,
        "status": "proved",
        "heuristic_used": False,
        "physical_p": str(p),
        "noise_model": noise,
        "distances": {"d0": d0, "d_fac": d_fac},
        "r_inj": r_inj,
        "grid_tiles": {"rows": 3, "cols": c_tiles, "total_tiles": total_tiles},
        "active_qubits": a_cnt,
        "injection_growth": inj_growth,
        "distill_error_upper": round_up_str(eps_dist),
        "clifford_windows": {"surgery": n_surg, "memory": n_mem},
        "clifford_error_upper": round_up_str(eps_cliff),
        "output_error_upper": round_up_str(eps_out),
        "output_error_exact": f"{eps_out.numerator}/{eps_out.denominator}",
        "accept_prob_lower": round_down_str(p_acc),
        "accept_prob_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        "unit_qubits": unit_q,
        "unit_rounds": t_unit,
        "unit_ticks": 6 * t_unit,
        "outputs_per_delivery": k_out,
        "output_patches_per_delivery": n_patches,
        "batch_correlated": batch_corr,
        "produces": {
            "kind": out_kind,
            "outputs_per_delivery": k_out,
            "output_patches_per_delivery": n_patches,
            "accept_prob_lower": round_down_str(p_acc),
            "unit_qubits": unit_q,
            "unit_rounds": t_unit,
            "unit_ticks": 6 * t_unit,
            "batch_correlated": batch_corr,
            "account_rejection": True,
        },
    }


@lru_cache(maxsize=256)
def _cached_patch_expansion_ler(
    d_small: int,
    d_large: int,
    p_str: str,
    noise: str,
    nr_key: Any,
    po_key: Any,
) -> Fraction:
    """Cache exact matching_peierls (X+Z) failure upper bound for patch expansion d_small -> d_large."""
    if d_small >= d_large:
        return Fraction(0, 1)
    from ftqc_compose.surface_magic_factory import (
        _build_patch_expansion_circuit,
        _peierls_tuple_to_kwargs,
        _rates_tuple_to_dict,
    )
    from ftqc_decoders.dem import parse_exact_probability
    from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

    p = parse_exact_probability(p_str, allow_zero=True, allow_one=False, max_half=True)
    rates_dict = _rates_tuple_to_dict(nr_key)
    peierls_kw = _peierls_tuple_to_kwargs(po_key)
    eps = Fraction(0, 1)
    for sec in ("X", "Z"):
        c_exp = _build_patch_expansion_circuit(d_small, d_large, sec, d_small)
        mg_exp = extract_matching_graph_from_circuit(c_exp, p, sector=sec, noise=noise, noise_rates=rates_dict)
        res_exp = certify_matching_peierls(mg_exp, **peierls_kw)
        eps += Fraction(res_exp["ler_hi_exact"])
    return min(Fraction(1, 1), eps)


def certify_surface_sgj_two_stage_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify Theorem BI-4 two-stage interleaved pipelines with SGJ Stage-1 or Stage-2."""
    from ftqc_compose.surface_magic_factory import (
        _PPR_CATALOG_SCHEMES,
        _audit_recycled_ppr_algebra,
        _build_patch_expansion_circuit,
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
        _eval_factory_contract,
        _peierls_tuple_to_kwargs,
        _pos_int,
        _rates_tuple_to_dict,
        _reject_floats,
        certify_surface_ppr_factory,
    )
    from ftqc_decoders.dem import parse_exact_probability
    from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

    _reject_floats(spec, "spec")
    scheme = str(spec["scheme"])
    if scheme not in _SGJ_TWO_STAGE_SCHEMES:
        raise ValueError(f"Unknown two-stage SGJ scheme {scheme!r}")
    s1_scheme, s2_cat, k1, s2_k_out, s2_kind = _SGJ_TWO_STAGE_SCHEMES[scheme]

    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    if noise not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")
    d0 = _pos_int(spec.get("d0", 7), "d0")
    d1 = _pos_int(spec.get("d1", 11), "d1")
    d2 = _pos_int(spec.get("d2", 15), "d2")
    if d0 % 2 == 0 or d1 % 2 == 0 or d2 % 2 == 0 or d0 > d1 or d1 > d2:
        raise ValueError(f"Two-stage factory requires odd d0 <= d1 <= d2, got ({d0}, {d1}, {d2})")
    r_inj = _pos_int(spec.get("r_inj", 6), "r_inj")
    out_kind = str(spec.get("output_kind", f"{s2_kind}_d{d2}"))

    noise_rates = spec.get("noise_rates")
    peierls_options = spec.get("peierls_options")
    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)
    rates_dict = _rates_tuple_to_dict(nr_key)
    peierls_kw = _peierls_tuple_to_kwargs(po_key)

    s1_spec: dict[str, Any] = {
        "scheme": s1_scheme,
        "physical_p": str(p),
        "noise": noise,
        "d0": d0,
        "d_fac": d1,
        "r_inj": r_inj,
        "output_kind": f"t_d{d1}",
    }
    if noise_rates is not None:
        s1_spec["noise_rates"] = noise_rates
    if peierls_options is not None:
        s1_spec["peierls_options"] = peierls_options

    if s1_scheme in _SGJ_SINGLE_SCHEMES:
        s1 = certify_surface_sgj_factory(s1_spec)
    elif s1_scheme in _PPR_CATALOG_SCHEMES:
        s1 = certify_surface_ppr_factory(s1_spec)
    else:
        raise ValueError(f"Unsupported Stage-1 scheme {s1_scheme!r}")

    r1 = Fraction(s1["output_error_exact"])
    p_acc1 = Fraction(s1["accept_prob_lower_exact"])

    eps_grow_12 = _cached_patch_expansion_ler(d1, d2, str(p), noise, nr_key, po_key)
    r2_in = min(Fraction(1, 1), r1 + eps_grow_12)

    if s2_cat.startswith("sgj_"):
        alg2 = _audit_sgj_ppr_layout(s2_cat, s2_kind)
        fac2: BorrowedIdentityFactory = alg2["factory"]
        r2_eval = _quantize_rel_up(r2_in) if (fac2.r + fac2.k) > 10 else r2_in
        fres2 = fac2.evaluate_at_p(r2_eval, distance_cert=alg2["distance_cert"])
        p_acc2_dist = Fraction(fres2["acceptance_lower_exact"])
        eps2_dist = Fraction(fres2["conditional_infidelity_upper_exact"])
    else:
        alg2 = _audit_recycled_ppr_algebra(s2_cat, s2_kind)
        p_acc2_dist, eps2_dist = _eval_factory_contract(alg2["factory"], r2_in, distance_cert=alg2["distance_cert"])

    eps_mem2 = _cached_surface_memory_ler(d2, d2, str(p), noise, nr_key, po_key)
    eps_surg2 = _cached_surface_surgery_ler(d2, d2, str(p), noise, nr_key, po_key)
    n2 = alg2["n_ppr"]
    extra_handoff_ticks = 2 * d2 if k1 > 1 else 0
    extra_handoff_mem = n2 if k1 > 1 else 0
    n2_surg = (
        alg2["mu_total"]
        + alg2["chk_surg_wins"]
        + alg2["out_s_nonpauli"]
        + alg2["out_cz_wins"]
        + alg2["conv_wins"]
        + n2
    )
    t2_unit = (
        extra_handoff_ticks
        + d2
        + 2 * n2 * d2
        + (alg2["chk_rounds"] + alg2["out_rounds"] + alg2["conv_rounds"]) * d2
    )
    n2_mem = (alg2["active_qubits"] + 2) * _ceil_div(t2_unit, d2) + n2 + extra_handoff_mem
    cliff2 = min(Fraction(1, 1), n2_surg * eps_surg2 + n2_mem * eps_mem2)

    one = Fraction(1, 1)
    if k1 == 1:
        p_acc_total = max(Fraction(0, 1), (p_acc1 ** n2) * (one - cliff2) * p_acc2_dist)
        bayes_num = (one - cliff2) * p_acc2_dist * eps2_dist + cliff2
        bayes_den = (one - cliff2) * p_acc2_dist + cliff2
        eps_out = one if bayes_den <= 0 else min(one, frac_div(bayes_num, bayes_den))
    else:
        p_acc2_one = (one - cliff2) * p_acc2_dist
        p_acc2_joint = max(Fraction(0, 1), one - k1 * (one - p_acc2_one))
        p_acc_total = max(Fraction(0, 1), (p_acc1 ** n2) * p_acc2_joint)
        bayes_num = k1 * ((one - cliff2) * p_acc2_dist * eps2_dist + cliff2)
        eps_out = one if p_acc2_joint <= 0 else min(one, frac_div(bayes_num, p_acc2_joint))
    if p_acc_total <= 0:
        raise ValueError(f"{scheme} acceptance probability dropped to <= 0")

    s2_core_q = alg2["total_tiles"] * (2 * d2 * d2)
    unit_q = n2 * int(s1["unit_qubits"]) + k1 * s2_core_q
    unit_r = int(s1.get("unit_rounds", s1["unit_ticks"])) + (d2 if d1 < d2 else 0) + t2_unit
    unit_t = 6 * unit_r
    total_out = k1 * s2_k_out
    total_patches = k1 * _PATCHES_PER_OUTPUT_KIND.get(s2_kind, 3 * s2_k_out)
    batch_corr = total_out > 1

    return {
        "mode": "surface-sgj-two-stage-factory",
        "scheme": scheme,
        "stage1_scheme": s1_scheme,
        "stage2_catalog": s2_cat,
        "status": "proved",
        "heuristic_used": False,
        "physical_p": str(p),
        "noise_model": noise,
        "distances": {"d0": d0, "d1": d1, "d2": d2},
        "stage1": s1,
        "growth_1_to_2_error_upper": round_up_str(eps_grow_12),
        "stage2_distill_error_upper": round_up_str(eps2_dist),
        "stage2_clifford_error_upper": round_up_str(cliff2),
        "output_error_upper": round_up_str(eps_out),
        "output_error_exact": f"{eps_out.numerator}/{eps_out.denominator}",
        "accept_prob_lower": round_down_str(p_acc_total),
        "accept_prob_lower_exact": f"{p_acc_total.numerator}/{p_acc_total.denominator}",
        "unit_qubits": unit_q,
        "unit_rounds": unit_r,
        "unit_ticks": unit_t,
        "outputs_per_delivery": total_out,
        "output_patches_per_delivery": total_patches,
        "batch_correlated": batch_corr,
        "produces": {
            "kind": out_kind,
            "outputs_per_delivery": total_out,
            "output_patches_per_delivery": total_patches,
            "accept_prob_lower": round_down_str(p_acc_total),
            "unit_qubits": unit_q,
            "unit_rounds": unit_r,
            "unit_ticks": unit_t,
            "batch_correlated": batch_corr,
            "account_rejection": True,
        },
    }


@lru_cache(maxsize=64)
def _audit_fixed_grid_cut(fac: BorrowedIdentityFactory, a_cnt: int, c_tiles: int) -> dict[str, Any]:
    """Audit a fixed unrecycled 3 x c_tiles layout for a malleable parent cut `fac`."""
    alg = fac.verify_algebraic_structure()
    dcert = fac.certify_distance(use_sat_if_available=False)
    non_bus_slots = [(r, col) for col in range(c_tiles) for r in (0, 2)]
    out_pqs = tuple(range(fac.k))
    pq_coord: dict[int, tuple[int, int]] = {pq: non_bus_slots[pq] for pq in range(fac.n_wires)}
    cat_y_0 = non_bus_slots[a_cnt]
    cat_y_1 = non_bus_slots[a_cnt + 1]
    inj_0 = non_bus_slots[a_cnt + 2]
    inj_1 = non_bus_slots[a_cnt + 3]

    ppr_ops = list(zip(fac.columns, fac.coeffs))
    mu_total = 0
    for c_idx, (pm, _g) in enumerate(ppr_ops):
        part_cols = [pq_coord[pq][1] for pq in range(fac.n_wires) if (pm >> pq) & 1]
        inj_c = inj_0 if c_idx % 2 == 0 else inj_1
        cat_c = cat_y_0 if c_idx % 2 == 0 else cat_y_1
        all_cols = part_cols + [inj_c[1], cat_c[1]]
        w_c = pm.bit_count()
        s_c = max(all_cols) - min(all_cols) + 1
        mu_total += 1 + 2 * (w_c + s_c)

    chk_surg_wins = 0
    chk_rounds = 0
    for b in range(fac.r):
        chk_pq = fac.k + b
        s_pow = alg["check_s_corrections"].get(b, 0)
        partners = [u for (u, cb) in alg["check_cz_corrections"] if cb == b]
        partners += [a for (a, cb) in alg["output_check_cz_corrections"] if cb == b]
        if s_pow in (1, 3):
            chk_surg_wins += 1
            chk_rounds += 1
        if partners:
            cols = [pq_coord[chk_pq][1]] + [pq_coord[upq][1] for upq in partners]
            s_chk = max(cols) - min(cols) + 1
            chk_surg_wins += 1 + len(partners) + s_chk
        chk_rounds += 1

    out_cliff = alg["output_clifford_corrections"]
    out_s_nonpauli = sum(1 for s in out_cliff.get("s_powers", {}).values() if s in (1, 3))
    out_cz_corr = out_cliff.get("cz_pairs", [])
    out_cz_wins = 0
    for qa, qb in out_cz_corr:
        s_ab = abs(pq_coord[out_pqs[qa]][1] - pq_coord[out_pqs[qb]][1]) + 1
        out_cz_wins += 2 * (2 + s_ab)
    out_rounds = out_s_nonpauli + 2 * len(out_cz_corr)

    return {
        "alg": alg,
        "distance_cert": dcert,
        "n_ppr": len(ppr_ops),
        "mu_total": mu_total,
        "chk_surg_wins": chk_surg_wins,
        "chk_rounds": chk_rounds,
        "out_s_nonpauli": out_s_nonpauli,
        "out_cz_wins": out_cz_wins,
        "out_rounds": out_rounds,
    }


def certify_malleable_parent_surface(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify a reconfigurable SGJ Prop. 6 malleable parent on a fixed 3 x C_tiles surface grid."""
    from .borrowed_id import build_malleable_parent_cuts
    from ftqc_compose.surface_magic_factory import (
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
        _pos_int,
        _reject_floats,
        certify_surface_t_injection_and_growth,
    )
    from ftqc_decoders.dem import parse_exact_probability

    _reject_floats(spec, "spec")
    l = _pos_int(spec.get("l", 2), "l")
    n_wires = _pos_int(spec.get("n_wires", 4), "n_wires")
    s = _pos_int(spec.get("s", 1), "s")
    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    if noise not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")
    d0 = _pos_int(spec.get("d0", 7), "d0")
    d_fac = _pos_int(spec.get("d_fac", spec.get("d2", spec.get("d1", 15))), "d_fac")
    r_inj = _pos_int(spec.get("r_inj", 6), "r_inj")
    if d0 % 2 == 0 or d_fac % 2 == 0 or d0 > d_fac:
        raise ValueError(f"Require odd d0 <= d_fac, got ({d0}, {d_fac})")

    noise_rates = spec.get("noise_rates")
    peierls_options = spec.get("peierls_options")
    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)

    inj_growth = certify_surface_t_injection_and_growth(
        d0,
        d_fac,
        p,
        noise=noise,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
        r_inj=r_inj,
    )
    r_in = Fraction(inj_growth["r_in_exact"])
    inj_exh_unit = Fraction(inj_growth["inj_exhaustion_per_t_exact"])
    t_ps = int(inj_growth["t_ps_rounds"])

    eps_mem = _cached_surface_memory_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)
    eps_surg = _cached_surface_surgery_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)

    a_cnt = n_wires
    c_tiles = _ceil_div(a_cnt + 4, 2)
    total_tiles = 3 * c_tiles
    unit_q = total_tiles * (2 * d_fac * d_fac)
    one = Fraction(1, 1)

    cuts = build_malleable_parent_cuts(l, n_wires, s)
    cut_results: list[dict[str, Any]] = []
    for cfac in cuts:
        lay = _audit_fixed_grid_cut(cfac, a_cnt, c_tiles)
        r_eval = _quantize_rel_up(r_in) if (cfac.r + cfac.k) > 10 else r_in
        fres = cfac.evaluate_at_p(r_eval, distance_cert=lay["distance_cert"])
        p_acc_dist = Fraction(fres["acceptance_lower_exact"])
        eps_dist = Fraction(fres["conditional_infidelity_upper_exact"])

        n_ppr = lay["n_ppr"]
        n_surg = lay["mu_total"] + lay["chk_surg_wins"] + lay["out_s_nonpauli"] + lay["out_cz_wins"]
        t_unit = r_inj * t_ps + d0 + 2 * d_fac + 2 * n_ppr * d_fac + (lay["chk_rounds"] + lay["out_rounds"]) * d_fac
        n_mem = (a_cnt + 2) * _ceil_div(t_unit, d_fac) + n_ppr
        eps_cliff = min(one, n_surg * eps_surg + n_mem * eps_mem + n_ppr * inj_exh_unit)

        p_acc = max(Fraction(0, 1), (one - eps_cliff) * p_acc_dist)
        bayes_num = (one - eps_cliff) * p_acc_dist * eps_dist + eps_cliff
        bayes_den = (one - eps_cliff) * p_acc_dist + eps_cliff
        eps_out = one if bayes_den <= 0 else min(one, frac_div(bayes_num, bayes_den))
        cut_results.append({
            "name": cfac.name,
            "k": cfac.k,
            "r": cfac.r,
            "distance": lay["distance_cert"].distance,
            "n_inputs": cfac.n_inputs,
            "target_label": lay["alg"]["target"].label,
            "target_monomials": {str(mask): val for mask, val in sorted(lay["alg"]["target"].non_clifford_monomials().items())},
            "unit_qubits": unit_q,
            "unit_rounds": t_unit,
            "unit_ticks": 6 * t_unit,
            "outputs_per_delivery": cfac.k,
            "batch_correlated": cfac.k > 1,
            "clifford_windows": {"surgery": n_surg, "memory": n_mem},
            "distill_error_upper": round_up_str(eps_dist),
            "clifford_error_upper": round_up_str(eps_cliff),
            "output_error_upper": round_up_str(eps_out),
            "output_error_exact": f"{eps_out.numerator}/{eps_out.denominator}",
            "accept_prob_lower": round_down_str(p_acc),
            "accept_prob_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        })

    return {
        "mode": "malleable-parent-surface",
        "status": "proved",
        "heuristic_used": False,
        "l": l,
        "n_wires": n_wires,
        "s": s,
        "physical_p": str(p),
        "noise_model": noise,
        "distances": {"d0": d0, "d_fac": d_fac},
        "r_inj": r_inj,
        "grid_tiles": {"rows": 3, "cols": c_tiles, "total_tiles": total_tiles},
        "unit_qubits": unit_q,
        "n_cuts": len(cut_results),
        "cuts": cut_results,
    }



def certify_surface_borrowed_id_factory(spec: dict[str, Any]) -> dict[str, Any]:
    """E1 BYO certifier: evaluate arbitrary (k, r, l, columns, coeffs) on a derived 3 x C_tiles surface grid."""
    from ftqc_compose.surface_magic_factory import (
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
        _pos_int,
        _reject_floats,
        certify_surface_t_injection_and_growth,
    )
    from ftqc_decoders.dem import parse_exact_probability

    _reject_floats(spec, "spec")
    k = _pos_int(spec["k"], "k")
    r = _pos_int(spec["r"], "r")
    l = _pos_int(spec.get("l", 3), "l")
    if l < 2:
        raise ValueError(f"INVALID-FACTORY: borrowed_id_factory requires l >= 2, got {l}")
    raw_cols = spec.get("columns")
    raw_coeffs = spec.get("coeffs")
    if not isinstance(raw_cols, (list, tuple)) or not raw_cols:
        raise ValueError("INVALID-FACTORY: borrowed_id_factory requires non-empty columns list")
    if not isinstance(raw_coeffs, (list, tuple)) or len(raw_coeffs) != len(raw_cols):
        raise ValueError("INVALID-FACTORY: borrowed_id_factory coeffs must match columns length")
    cols = []
    coeffs = []
    for idx_c, (cv, cf) in enumerate(zip(raw_cols, raw_coeffs)):
        if type(cv) is not int or cv < 0:
            raise ValueError(f"INVALID-FACTORY: columns[{idx_c}] must be non-negative int")
        if type(cf) is not int:
            raise ValueError(f"INVALID-FACTORY: coeffs[{idx_c}] must be int")
        cols.append(cv)
        coeffs.append(cf)

    name = str(spec.get("name") or f"borrowed_id_{k}_{r}_l{l}")
    fac = BorrowedIdentityFactory(k=k, r=r, l=l, columns=tuple(cols), coeffs=tuple(coeffs), name=name)

    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing")).lower()
    if noise not in ("depolarizing", "local-stochastic"):
        raise ValueError(f"Unsupported noise {noise!r}")
    d0 = _pos_int(spec.get("d0", 7), "d0")
    d_fac = _pos_int(spec.get("d_fac", spec.get("d2", spec.get("d1", 15))), "d_fac")
    r_inj = _pos_int(spec.get("r_inj", 6), "r_inj")
    if d0 % 2 == 0 or d_fac % 2 == 0 or d0 > d_fac:
        raise ValueError(f"Require odd d0 <= d_fac, got ({d0}, {d_fac})")

    claimed_d = spec.get("claimed_distance")
    lrat_proof = spec.get("lrat_proof")
    use_recycle = bool(spec.get("use_recycle", True))
    lay = _audit_borrowed_id_ppr_layout(
        fac,
        lrat_proof=lrat_proof,
        claimed_distance=claimed_d,
        use_recycle=use_recycle,
    )
    dcert = lay["distance_cert"]
    k_out = int(lay["outputs_per_delivery"])
    n_patches = int(lay["output_patches_per_delivery"])
    if spec.get("outputs_per_delivery") is not None:
        dec_out = _pos_int(spec["outputs_per_delivery"], "outputs_per_delivery")
        if dec_out > k_out:
            raise ValueError(
                f"FACTORY-OUTPUTS-OVERSTATED: outputs_per_delivery={dec_out} > derived {k_out}"
            )

    noise_rates = spec.get("noise_rates")
    peierls_options = spec.get("peierls_options")
    nr_key = _canonical_rates_tuple(noise_rates)
    po_key = _canonical_peierls_tuple(peierls_options)

    inj_growth = certify_surface_t_injection_and_growth(
        d0,
        d_fac,
        p,
        noise=noise,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
        r_inj=r_inj,
    )
    r_in = Fraction(inj_growth["r_in_exact"])
    inj_exh_unit = Fraction(inj_growth["inj_exhaustion_per_t_exact"])
    t_ps = int(inj_growth["t_ps_rounds"])

    r_eval = _quantize_rel_up(r_in) if ((fac.r + fac.k) > 10 or fac.n_inputs > 15) else r_in
    fres = fac.evaluate_at_p(r_eval, distance_cert=dcert)
    p_acc_dist = Fraction(fres["acceptance_lower_exact"])
    eps_dist = Fraction(fres["conditional_infidelity_upper_exact"])

    n_ppr = lay["n_ppr"]
    a_cnt = lay["active_qubits"]
    total_tiles = lay["total_tiles"]
    c_tiles = lay["c_tiles"]
    n_surg = (
        lay["mu_total"]
        + lay["chk_surg_wins"]
        + lay["out_s_nonpauli"]
        + lay["out_cz_wins"]
        + lay["conv_wins"]
    )
    t_unit = (
        r_inj * t_ps
        + d0
        + 2 * d_fac
        + 2 * n_ppr * d_fac
        + (lay["chk_rounds"] + lay["out_rounds"] + lay["conv_rounds"]) * d_fac
    )
    n_mem = (a_cnt + 2) * _ceil_div(t_unit, d_fac) + n_ppr

    eps_mem = _cached_surface_memory_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)
    eps_surg = _cached_surface_surgery_ler(d_fac, d_fac, str(p), noise, nr_key, po_key)
    eps_cliff = min(Fraction(1, 1), n_surg * eps_surg + n_mem * eps_mem + max(n_ppr, fac.n_inputs) * inj_exh_unit)

    one = Fraction(1, 1)
    p_acc = max(Fraction(0, 1), (one - eps_cliff) * p_acc_dist)
    bayes_num = (one - eps_cliff) * p_acc_dist * eps_dist + eps_cliff
    bayes_den = (one - eps_cliff) * p_acc_dist + eps_cliff
    eps_out = one if bayes_den <= 0 else min(one, frac_div(bayes_num, bayes_den))
    if p_acc <= 0:
        raise ValueError(f"{name} acceptance probability dropped to <= 0")

    unit_q = total_tiles * (2 * d_fac * d_fac)
    batch_corr = k_out > 1
    out_kind = str(spec.get("output_kind", f"borrowed_id_{k}out_d{d_fac}"))
    scheme_lbl = str(spec.get("scheme") or f"borrowed-id-{k}-{r}-l{l}")

    return {
        "mode": "surface-borrowed-id-factory",
        "scheme": scheme_lbl,
        "magic_kind": str(lay["magic_kind"]),
        "name": name,
        "status": "proved",
        "heuristic_used": False,
        "physical_p": str(p),
        "noise_model": noise,
        "k": k,
        "r": r,
        "l": l,
        "n_inputs": fac.n_inputs,
        "distance": int(dcert.distance),
        "distance_method": str(dcert.method),
        "lrat_verified": lay["lrat_info"] is not None,
        "lrat_info": lay["lrat_info"],
        "distances": {"d0": d0, "d_fac": d_fac},
        "r_inj": r_inj,
        "grid_tiles": {"rows": 3, "cols": c_tiles, "total_tiles": total_tiles},
        "active_qubits": a_cnt,
        "injection_growth": inj_growth,
        "distill_error_upper": round_up_str(eps_dist),
        "distill_error_exact": f"{eps_dist.numerator}/{eps_dist.denominator}",
        "clifford_windows": {"surgery": n_surg, "memory": n_mem},
        "clifford_error_upper": round_up_str(eps_cliff),
        "clifford_error_exact": f"{eps_cliff.numerator}/{eps_cliff.denominator}",
        "output_error_upper": round_up_str(eps_out),
        "output_error_exact": f"{eps_out.numerator}/{eps_out.denominator}",
        "accept_prob_lower": round_down_str(p_acc),
        "accept_prob_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        "unit_qubits": unit_q,
        "unit_rounds": t_unit,
        "unit_ticks": 6 * t_unit,
        "outputs_per_delivery": k_out,
        "output_patches_per_delivery": n_patches,
        "batch_correlated": batch_corr,
        "produces": {
            "kind": out_kind,
            "outputs_per_delivery": k_out,
            "output_patches_per_delivery": n_patches,
            "accept_prob_lower": round_down_str(p_acc),
            "unit_qubits": unit_q,
            "unit_rounds": t_unit,
            "unit_ticks": 6 * t_unit,
            "batch_correlated": batch_corr,
            "account_rejection": True,
        },
    }
