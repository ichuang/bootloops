"""Named noise profiles (item 8) and authors-artifact P1 builder for cyclic HGP codes.

Profiles:
  - paper_2606_03507: gate/prep/meas depolarizing p, idle p/10, noiseless prep/readout boundaries.
  - contract_v2:      gate/prep/meas depolarizing p, idle p on all live qubits, noiseless boundaries.

Notes:
  - Wraps `season0_hgp1_rebuild_and_reproduce_2026_12_20.circuit_builder` without changing frozen HGP1 semantics.
  - `build_authors_artifact_p1_circuit` reuses base check ancillas (BX/BZ) for the trailing 1-round base
    syndrome measurement (eliminating the +882 extra ancillas present in HGP1), yielding n_tot = 3,011
    for hgp882 when paired with 20 Bell splits.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
from pathlib import Path
from typing import Any

from .hgp_spec import load_hgp_extractor_spec, load_measurement_schedule

NOISE_PROFILES: dict[str, dict[str, Any]] = {
    "paper_2606_03507": {
        "idle_ratio": Fraction(1, 10),
        "noiseless_prep": True,
        "noiseless_readout": True,
        "legacy_idle_mode": "paper",
        "description": "arXiv:2606.03507v2 App. G noise model: gates/prep/meas p, idle p/10",
    },
    "contract_v2": {
        "idle_ratio": Fraction(1, 1),
        "noiseless_prep": True,
        "noiseless_readout": True,
        "legacy_idle_mode": "contract",
        "description": "Season 0 contract v2 noise model: gates/prep/meas p, idle p on all live qubits",
    },
}


def get_noise_profile(name: str) -> dict[str, Any]:
    if name not in NOISE_PROFILES:
        raise ValueError(f"Unknown noise profile {name!r}; expected one of {sorted(NOISE_PROFILES)}")
    return dict(NOISE_PROFILES[name])


def profile_p_and_idle(profile_name: str, p: Fraction) -> tuple[Fraction, Fraction]:
    prof = get_noise_profile(profile_name)
    if not isinstance(p, Fraction):
        p = Fraction(str(p))
    return p, p * prof["idle_ratio"]


def build_hgp_memory_circuit_profile(
    code_key: str,
    profile_name: str,
    *,
    n_rounds: int = 16,
    basis: str = "Z",
    p: Fraction = Fraction(1, 1000),
    verify_dem: bool = True,
) -> Any:
    """Build cyclic HGP memory circuit under a named noise profile."""
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.circuit_builder import build_memory_circuit
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.codes import build_cyclic_hgp

    prof = get_noise_profile(profile_name)
    p_frac, _p_idle = profile_p_and_idle(profile_name, p)
    code = build_cyclic_hgp(code_key)
    return build_memory_circuit(
        code,
        n_rounds=n_rounds,
        basis=basis,
        p=float(p_frac),
        idle_mode=prof["legacy_idle_mode"],
        verify_dem=verify_dem,
    )


def build_authors_artifact_p1_circuit(
    ext: Any,
    terms: dict[int, str],
    profile_name: str,
    *,
    n_rounds: int = 15,
    p: Fraction = Fraction(1, 1000),
    use_bell_checks: bool = True,
    merged_sched_json: str | Path | None = None,
    use_schedule_bell_splits: bool = False,
    drop_one_cz: bool = False,
    verify_dem: bool = True,
) -> tuple[Any, dict[str, Any]]:
    """Build HGP P1 surgery circuit reusing base check ancillas (3,011 qubits for hgp882).

    Reuses the existing BX/BZ merged-check ancilla qubits for the trailing 1-round base
    syndrome measurement instead of allocating 882 extra qubits.
    """
    import stim
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.circuit_builder import (
        _append_idle_noise,
        _build_hgp_9tick_layers,
        _build_merged_parallel_layers,
        _emit_pauli_mpp,
        _emit_scheduled_phase,
    )
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.codes import (
        bits,
        full_symplectic_basis_for_p,
        logical_pauli_masks,
    )
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.extractor_builder import (
        MergedCheck,
        build_merged_checks_for_pauli,
        dress_surviving_logical,
    )

    prof = get_noise_profile(profile_name)
    p_frac, p_idle_frac = profile_p_and_idle(profile_name, p)
    pf = float(p_frac)
    p_idle = float(p_idle_frac)

    sched_meta: dict[str, Any] | None = None
    sched_bx_bell_set: set[int] | None = None
    if merged_sched_json is not None:
        ms = load_measurement_schedule(merged_sched_json)
        bell_idxs = [i for i, dt_row in enumerate(ms["data_times"]) if len(dt_row) == 2]
        sched_meta = {
            "file_name": ms["file_name"],
            "cnot_ticks": ms["cnot_ticks"],
            "n_checks": ms["n_checks"],
            "bell_split_count": ms["bell_split_count"],
            "bell_split_bx_indices": bell_idxs,
            "schedule_file_sha256": ms["schedule_file_sha256"],
        }
        if use_schedule_bell_splits:
            sched_bx_bell_set = set(bell_idxs)

    code = ext.code
    n_data = code.n_data
    n_ext = ext.n_ext_data
    n_tot_data = n_data + n_ext

    p_x, p_z = logical_pauli_masks(code, terms)
    symp_ps = full_symplectic_basis_for_p(code, terms)
    checks, vertex_indices, ext_qubits = build_merged_checks_for_pauli(ext, p_x, p_z, verify=True)
    dressed_surviving = [
        dress_surviving_logical(ext, checks, vertex_indices, p_x, p_z, lx, lz)
        for lx, lz in symp_ps[1:]
    ]

    next_q = n_tot_data
    check_anc: list[tuple[int, int | None]] = []
    bell_pairs: list[tuple[int, int]] = []
    all_anc_a: list[int] = []
    all_anc_b: list[int] = []
    p1_dynamic_bell_count = sum(1 for ch in checks if ch.bell_split)
    bx_pos = 0
    for ch in checks:
        a = next_q
        next_q += 1
        all_anc_a.append(a)
        if sched_bx_bell_set is not None:
            if ch.kind == "BX":
                want_split = (bx_pos in sched_bx_bell_set)
                bx_pos += 1
            else:
                want_split = False
        else:
            want_split = bool(ch.bell_split)
        if use_bell_checks and want_split:
            b = next_q
            next_q += 1
            bell_pairs.append((a, b))
            all_anc_b.append(b)
            check_anc.append((a, b))
        else:
            check_anc.append((a, None))

    mx, mz = len(code.hx), len(code.hz)
    bx_idx_list = [i for i, ch in enumerate(checks) if ch.kind == "BX"]
    bz_idx_list = [i for i, ch in enumerate(checks) if ch.kind == "BZ"]
    cyc_idx_list = [i for i, ch in enumerate(checks) if ch.kind not in ("VZ", "VX", "BX", "BZ")]

    # REUSE base BX/BZ check primary ancillas (saves +882 qubits on hgp882!)
    assert len(bx_idx_list) == mx and len(bz_idx_list) == mz
    bx_anc = [check_anc[ci][0] for ci in bx_idx_list]
    bz_anc = [check_anc[ci][0] for ci in bz_idx_list]
    assert len(set(bx_anc) | set(bz_anc)) == mx + mz

    merged_live = list(range(n_tot_data)) + all_anc_a + all_anc_b
    base_live = list(range(n_data)) + bx_anc + bz_anc

    grp_v = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind in ("VZ", "VX")]
    grp_bx = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind == "BX"]
    grp_bz = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind == "BZ"]
    grp_cyc = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind not in ("VZ", "VX", "BX", "BZ")]

    merged_layers = _build_merged_parallel_layers(
        code, grp_v, grp_bx, grp_cyc, grp_bz, n_tot_data, bell_pairs=bell_pairs
    )
    if drop_one_cz:
        # Planted defect for Gate GA: drop the first CZ gate from every round!
        dropped = False
        new_layers = []
        for lay in merged_layers:
            nl = []
            for g in lay:
                if not dropped and g[0] == "Z":
                    dropped = True
                    continue
                nl.append(g)
            new_layers.append(nl)
        if not dropped:
            raise RuntimeError("drop_one_cz found no CZ gate to drop")
        merged_layers = new_layers

    base_x_items = [(i, MergedCheck(f"FX_{i}", "BX", r, 0), bx_anc[i], None) for i, r in enumerate(code.hx)]
    base_z_items = [(i, MergedCheck(f"FZ_{i}", "BZ", 0, r), bz_anc[i], None) for i, r in enumerate(code.hz)]
    base_layers = _build_hgp_9tick_layers(code, base_x_items, base_z_items, n_data)

    circ = stim.Circuit()
    rec_idx = 0

    for r in code.hx:
        _emit_pauli_mpp(circ, r, 0)
        rec_idx += 1
    for r in code.hz:
        _emit_pauli_mpp(circ, 0, r)
        rec_idx += 1
    for lx, lz in symp_ps:
        _emit_pauli_mpp(circ, lx, lz)
        rec_idx += 1
    init_hx_rec = list(range(0, mx))
    init_hz_rec = list(range(mx, mx + mz))
    init_p_rec = list(range(mx + mz, mx + mz + len(symp_ps)))
    circ.append("TICK")

    circ.append("RX", ext_qubits)
    if pf > 0.0:
        circ.append("Z_ERROR", ext_qubits, pf)
    _append_idle_noise(circ, list(range(n_tot_data)), set(ext_qubits), p_idle)
    circ.append("TICK")

    m_checks = len(checks)
    bell_a_qs = [a for a, _ in bell_pairs]
    bell_b_qs = [b for _, b in bell_pairs]
    non_bell_a = [a for a, b in check_anc if b is None]
    all_check_anc = all_anc_a + all_anc_b

    prev_round_rec: list[int] | None = None
    round0_v_recs: list[int] = []

    for r_i in range(n_rounds):
        if non_bell_a:
            circ.append("RX", non_bell_a)
            if pf > 0.0:
                circ.append("Z_ERROR", non_bell_a, pf)
        if bell_a_qs:
            circ.append("RX", bell_a_qs)
            circ.append("R", bell_b_qs)
            if pf > 0.0:
                circ.append("Z_ERROR", bell_a_qs, pf)
                circ.append("X_ERROR", bell_b_qs, pf)
        _append_idle_noise(circ, merged_live, set(all_check_anc), p_idle)
        circ.append("TICK")

        _emit_scheduled_phase(circ, merged_layers, merged_live, pf, p_idle)

        if pf > 0.0:
            circ.append("Z_ERROR", all_anc_a, pf)
            if bell_b_qs:
                circ.append("X_ERROR", bell_b_qs, pf)
        circ.append("MX", all_anc_a)
        cur_round_rec = list(range(rec_idx, rec_idx + m_checks))
        rec_idx += m_checks
        cur_bell_rec: list[int] = []
        if bell_b_qs:
            circ.append("M", bell_b_qs)
            cur_bell_rec = list(range(rec_idx, rec_idx + len(bell_b_qs)))
            rec_idx += len(bell_b_qs)
        _append_idle_noise(circ, merged_live, set(all_check_anc), p_idle)
        circ.append("TICK")

        for bi, brec in enumerate(cur_bell_rec):
            circ.append("DETECTOR", [stim.target_rec(brec - rec_idx)], [bi, 9, r_i])

        if r_i == 0:
            round0_v_recs = [cur_round_rec[vi] for vi in vertex_indices]
            for ci in cyc_idx_list:
                circ.append("DETECTOR", [stim.target_rec(cur_round_rec[ci] - rec_idx)], [ci, 2, 0])
            for pos_b, ci in enumerate(bx_idx_list):
                circ.append(
                    "DETECTOR",
                    [
                        stim.target_rec(cur_round_rec[ci] - rec_idx),
                        stim.target_rec(init_hx_rec[pos_b] - rec_idx),
                    ],
                    [ci, 1, 0],
                )
            for pos_b, ci in enumerate(bz_idx_list):
                circ.append(
                    "DETECTOR",
                    [
                        stim.target_rec(cur_round_rec[ci] - rec_idx),
                        stim.target_rec(init_hz_rec[pos_b] - rec_idx),
                    ],
                    [ci, 0, 0],
                )
        else:
            assert prev_round_rec is not None
            for ci in range(m_checks):
                circ.append(
                    "DETECTOR",
                    [
                        stim.target_rec(cur_round_rec[ci] - rec_idx),
                        stim.target_rec(prev_round_rec[ci] - rec_idx),
                    ],
                    [ci, 3, r_i],
                )
        prev_round_rec = cur_round_rec

    assert prev_round_rec is not None

    if pf > 0.0:
        circ.append("Z_ERROR", ext_qubits, pf)
    circ.append("MX", ext_qubits)
    ext_mx_rec = {ext_qubits[i]: rec_idx + i for i in range(n_ext)}
    rec_idx += n_ext
    _append_idle_noise(circ, list(range(n_tot_data)), set(ext_qubits), p_idle)
    circ.append("TICK")

    for ci in cyc_idx_list:
        ch = checks[ci]
        tgts = [stim.target_rec(prev_round_rec[ci] - rec_idx)]
        for q in bits(ch.x_mask):
            tgts.append(stim.target_rec(ext_mx_rec[q] - rec_idx))
        circ.append("DETECTOR", tgts, [ci, 2, n_rounds])

    base_anc = bx_anc + bz_anc
    circ.append("RX", base_anc)
    if pf > 0.0:
        circ.append("Z_ERROR", base_anc, pf)
    _append_idle_noise(circ, base_live, set(base_anc), p_idle)
    circ.append("TICK")

    _emit_scheduled_phase(circ, base_layers, base_live, pf, p_idle)

    if pf > 0.0:
        circ.append("Z_ERROR", base_anc, pf)
    circ.append("MX", base_anc)
    noisy_bx_rec = list(range(rec_idx, rec_idx + mx))
    rec_idx += mx
    noisy_bz_rec = list(range(rec_idx, rec_idx + mz))
    rec_idx += mz
    circ.append("TICK")

    for pos_b, ci in enumerate(bx_idx_list):
        ch = checks[ci]
        ext_supp = bits(ch.x_mask >> n_data)
        tgts = [
            stim.target_rec(noisy_bx_rec[pos_b] - rec_idx),
            stim.target_rec(prev_round_rec[ci] - rec_idx),
        ] + [stim.target_rec(ext_mx_rec[n_data + e] - rec_idx) for e in ext_supp]
        circ.append("DETECTOR", tgts, [pos_b, 1, n_rounds])
    for pos_b, ci in enumerate(bz_idx_list):
        ch = checks[ci]
        ext_supp = bits(ch.x_mask >> n_data)
        tgts = [
            stim.target_rec(noisy_bz_rec[pos_b] - rec_idx),
            stim.target_rec(prev_round_rec[ci] - rec_idx),
        ] + [stim.target_rec(ext_mx_rec[n_data + e] - rec_idx) for e in ext_supp]
        circ.append("DETECTOR", tgts, [pos_b, 0, n_rounds])

    final_hx_rec: list[int] = []
    for r in code.hx:
        _emit_pauli_mpp(circ, r, 0)
        final_hx_rec.append(rec_idx)
        rec_idx += 1
    final_hz_rec: list[int] = []
    for r in code.hz:
        _emit_pauli_mpp(circ, 0, r)
        final_hz_rec.append(rec_idx)
        rec_idx += 1
    for i in range(mx):
        circ.append(
            "DETECTOR",
            [
                stim.target_rec(final_hx_rec[i] - rec_idx),
                stim.target_rec(noisy_bx_rec[i] - rec_idx),
            ],
            [i, 1, n_rounds + 1],
        )
    for i in range(mz):
        circ.append(
            "DETECTOR",
            [
                stim.target_rec(final_hz_rec[i] - rec_idx),
                stim.target_rec(noisy_bz_rec[i] - rec_idx),
            ],
            [i, 0, n_rounds + 1],
        )

    final_surv_rec: list[int] = []
    for lx, lz in symp_ps[1:]:
        _emit_pauli_mpp(circ, lx, lz)
        final_surv_rec.append(rec_idx)
        rec_idx += 1

    obs0_tgts = [stim.target_rec(rr - rec_idx) for rr in round0_v_recs]
    obs0_tgts.append(stim.target_rec(init_p_rec[0] - rec_idx))
    circ.append("OBSERVABLE_INCLUDE", obs0_tgts, 0)

    for idx_s, (dl_x, _dl_z) in enumerate(dressed_surviving):
        ext_supp = bits(dl_x >> n_data)
        tgts = [
            stim.target_rec(final_surv_rec[idx_s] - rec_idx),
            stim.target_rec(init_p_rec[1 + idx_s] - rec_idx),
        ] + [stim.target_rec(ext_mx_rec[n_data + e] - rec_idx) for e in ext_supp]
        circ.append("OBSERVABLE_INCLUDE", tgts, 1 + idx_s)

    if verify_dem:
        _ = circ.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)

    meta = {
        "key": code.key,
        "profile_name": profile_name,
        "n_data": n_data,
        "n_ext_data": n_ext,
        "n_merged_checks": m_checks,
        "n_bell_pairs": len(bell_pairs),
        "p1_bell_splits_from_deg_gt_10": p1_dynamic_bell_count,
        "use_schedule_bell_splits": bool(sched_bx_bell_set is not None),
        "reuses_base_ancillas": True,
        "extra_base_ancillas": 0,
        "n_rounds": n_rounds,
        "num_qubits": circ.num_qubits,
        "num_detectors": circ.num_detectors,
        "num_observables": circ.num_observables,
        "merged_cnot_ticks": len(merged_layers),
        "base_cnot_ticks": len(base_layers),
        "drop_one_cz": bool(drop_one_cz),
        "role_ranges": {
            "base_data": [0, n_data],
            "ext_data": [n_data, n_tot_data],
            "check_and_bell_anc": [n_tot_data, next_q],
        },
        "authors_merged_sched_meta": sched_meta,
        "p_str": str(p_frac),
        "p_idle_str": str(p_idle_frac),
    }
    return circ, meta
