"""Generalized 2-block diagonal automorphism lifting onto spacetime DEMs (`Theorem T1.1`).

Extends two-block transversal-CNOT automorphism lifting beyond Bivariate Bicycle codes
to arbitrary symmetric CSS codes (CPM-PP, 2BGA non-abelian, APM-CRT, or caller-supplied
data automorphisms), checking Burnside orbit finiteness, non-abelian group compatibility,
and exact stabilizer/observable preservation via `generate_check_automorphism_group`.
Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from typing import Any, Sequence


def _permute_bitmask(mask: int, perm: Sequence[int]) -> int:
    out = 0
    cur = int(mask)
    while cur:
        lsb = cur & -cur
        bit = lsb.bit_length() - 1
        out |= 1 << perm[bit]
        cur ^= lsb
    return out


def _lift_bb_diagonal_perms(
    circuit: Any,
    problem: Any,
    code: Any,
    sector: str,
    *,
    max_group_size: int,
) -> list[list[int]]:
    from ftqc_decoders.cluster_cert import RefusalError
    from ftqc_decoders.local_cluster_decoders import generate_check_automorphism_group

    meta = getattr(code, "meta", {}) or {}
    l_dim = int(meta["l"])
    m_dim = int(meta["m"])
    half_n = l_dim * m_dim
    stride = circuit.n // 2
    sec = str(sector).upper()

    if len(problem.check_rows) == len(circuit.detectors):
        sel_dets = list(range(len(circuit.detectors)))
    else:
        sel_dets = [i for i, det in enumerate(circuit.detectors) if det and all(circuit.meas[j][3] == sec for j in det)]

    if len(sel_dets) != problem.num_checks:
        raise RefusalError(
            "AUTOMORPHISM-SYM-BROKEN",
            f"Expected {len(sel_dets)} selected detectors, got {problem.num_checks}",
        )

    meas_by_tq = {(int(t), int(q)): idx for idx, (t, _op, q, _basis) in enumerate(circuit.meas)}

    def shift_q(q: int, dx: int, dy: int) -> int:
        blk = q // stride
        loc = q % stride
        s_idx = loc // half_n
        idx = loc % half_n
        ix, iy = divmod(idx, m_dim)
        return blk * stride + s_idx * half_n + ((ix + dx) % l_dim) * m_dim + ((iy + dy) % m_dim)

    det_only: dict[int, list[int]] = {}
    for u in range(problem.num_mechanisms):
        det_only.setdefault(problem.mech_detectors[u], []).append(u)

    dmap = {frozenset(circuit.detectors[d]): i for i, d in enumerate(sel_dets)}
    perms: list[list[int]] = []
    for dx, dy in ((1, 0), (0, 1)):
        sp: list[int] = []
        for od in sel_dets:
            mapped = frozenset(
                meas_by_tq[(int(circuit.meas[mm][0]), shift_q(int(circuit.meas[mm][2]), dx, dy))]
                for mm in circuit.detectors[od]
            )
            tgt = dmap.get(mapped)
            if tgt is None:
                raise RefusalError("AUTOMORPHISM-SYM-BROKEN", f"Missing detector image at dx={dx}, dy={dy}")
            sp.append(tgt)
        perm: list[int] = []
        for u in range(problem.num_mechanisms):
            ndm = _permute_bitmask(problem.mech_detectors[u], sp)
            matches = det_only.get(ndm, [])
            if len(matches) != 1:
                raise RefusalError("AUTOMORPHISM-SYM-BROKEN", f"Non-unique shift image at dx={dx}, dy={dy}")
            perm.append(matches[0])
        perms.append(perm)

    generate_check_automorphism_group(problem, perms, max_group_size=max_group_size)
    return perms


def two_block_automorphism_perms(
    circuit: Any,
    problem: Any,
    code_spec: Any,
    sector: str,
    *,
    max_group_size: int = 512,
    code_generators: Sequence[Sequence[int]] | None = None,
) -> list[list[int]]:
    """Lift diagonal CSS code automorphisms onto a 2-block transversal-CNOT circuit DEM.

    Supports Bivariate Bicycle (`bb`), CPM-PP (`cpm_pp`), Two-Block Group Algebra
    (`two_block_ga`, non-abelian included), APM-CRT (`apm`), Lifted Product, or explicit
    `code_generators` acting on the `code.n` data qubits. Verifies every lifted
    generator (plus the joint Burnside group size bound `<= max_group_size` and exact
    stabilizer/observable preservation) via `generate_check_automorphism_group`.
    """
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2 as fc_gf2, orbit_minweight, symmetry
    from ftqc_decoders.cluster_cert import RefusalError
    from ftqc_decoders.local_cluster_decoders import generate_check_automorphism_group

    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    meta = getattr(code, "meta", {}) or {}

    if meta.get("family") == "bb" and code_generators is None:
        return _lift_bb_diagonal_perms(
            circuit, problem, code, sector, max_group_size=max_group_size
        )

    n = int(code.n)
    nx = len(code.hx)
    nz = len(code.hz)
    expected_stride = n + nx + nz
    if circuit.n != 2 * expected_stride:
        raise RefusalError(
            "INVALID-TWO-BLOCK-CIRCUIT",
            f"Expected 2*({n}+{nx}+{nz})={2 * expected_stride} qubits, got circuit.n={circuit.n}",
        )
    stride = expected_stride

    if code_generators is None:
        raw_gens = orbit_minweight.infer_default_automorphisms(code)
    else:
        raw_gens = [list(int(x) for x in g) for g in code_generators]
    if not raw_gens:
        raise RefusalError(
            "NO-AUTOMORPHISMS",
            f"No spatial code automorphism generators found for {getattr(code, 'name', code_spec)!r}",
        )

    sec = str(sector).upper()
    if len(problem.check_rows) == len(circuit.detectors):
        sel_dets = list(range(len(circuit.detectors)))
    else:
        sel_dets = [
            i
            for i, det in enumerate(circuit.detectors)
            if det and all(circuit.meas[j][3] == sec for j in det)
        ]
    if len(sel_dets) != problem.num_checks:
        raise RefusalError(
            "AUTOMORPHISM-SYM-BROKEN",
            f"Expected {len(sel_dets)} selected detectors for sector={sec!r}, got problem.num_checks={problem.num_checks}",
        )

    meas_lookup: dict[tuple[int, int, str], int] = {}
    for m_idx, m_rec in enumerate(circuit.meas):
        t_idx, _slot, q, m_basis = m_rec
        meas_lookup[(int(t_idx), int(q), str(m_basis))] = m_idx

    det_sig_to_sel: dict[tuple[int, ...], int] = {}
    for sel_i, det_i in enumerate(sel_dets):
        det_sig_to_sel[tuple(sorted(circuit.detectors[det_i]))] = sel_i

    num_m = problem.num_mechanisms
    s_meta = getattr(problem, "source_meta", {}) or {}
    dep_m = s_meta.get("dep_multiplicities")
    loc_m = s_meta.get("location_multiplicities")
    has_dep = isinstance(dep_m, list) and len(dep_m) == num_m
    has_loc = isinstance(loc_m, list) and len(loc_m) == num_m

    by_det_meta: dict[tuple[Any, ...], list[int]] = {}
    for u in range(num_m):
        key = (
            int(problem.mech_detectors[u]),
            int(problem.priors[u].numerator),
            int(problem.priors[u].denominator),
            int(problem.weights[u]),
            str(dep_m[u]) if has_dep else "",
            int(loc_m[u]) if has_loc else 0,
        )
        by_det_meta.setdefault(key, []).append(u)

    ex = fc_gf2.Echelon(code.hx)
    ez = fc_gf2.Echelon(code.hz)
    raw_lx = [v for v in fc_gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in fc_gf2.nullspace(code.hx, n) if ez.add(v)]
    lx_base, lz_base = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    k_code = len(lx_base)
    can_map_obs = k_code > 0 and problem.num_observables in (k_code, 2 * k_code)
    obs_prim = lx_base if sec == "Z" else lz_base
    obs_dual = lz_base if sec == "Z" else lx_base

    hx_buckets: dict[int, list[int]] = {}
    for i, row in enumerate(code.hx):
        hx_buckets.setdefault(int(row), []).append(i)
    hz_buckets: dict[int, list[int]] = {}
    for j, row in enumerate(code.hz):
        hz_buckets.setdefault(int(row), []).append(j)

    def _build_chk_perm(rows: Sequence[int], buckets: dict[int, list[int]], d_perm: Sequence[int]) -> list[int] | None:
        used: set[int] = set()
        out: list[int] = []
        for r in rows:
            img = _permute_bitmask(int(r), d_perm)
            cands = buckets.get(img)
            if not cands:
                return None
            chosen = next((c for c in cands if c not in used), None)
            if chosen is None:
                return None
            used.add(chosen)
            out.append(chosen)
        return out

    x_anc0 = n
    z_anc0 = n + nx
    lifted: list[list[int]] = []

    for d_perm in raw_gens:
        if len(d_perm) != n or set(d_perm) != set(range(n)):
            raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Spatial generator is not a bijection on 0..{n - 1}")
        try:
            symmetry.verify_code_automorphism(code, d_perm)
        except Exception as exc:
            raise RefusalError("FORGED-ORBIT-PERMUTATION", str(exc)) from exc

        x_chk_perm = _build_chk_perm(code.hx, hx_buckets, d_perm)
        z_chk_perm = _build_chk_perm(code.hz, hz_buckets, d_perm)
        if x_chk_perm is None or z_chk_perm is None:
            continue

        def _map_q(q: int, _dp: Sequence[int] = d_perm, _xp: list[int] = x_chk_perm, _zp: list[int] = z_chk_perm) -> int:
            blk = q // stride
            loc = q % stride
            if loc < n:
                return blk * stride + int(_dp[loc])
            if loc < x_anc0 + nx:
                return blk * stride + x_anc0 + _xp[loc - x_anc0]
            return blk * stride + z_anc0 + _zp[loc - z_anc0]

        det_perm = [0] * len(sel_dets)
        valid_det = True
        for sel_i, det_i in enumerate(sel_dets):
            mapped_ms: list[int] = []
            for m_idx in circuit.detectors[det_i]:
                t_idx, _slot, q, m_basis = circuit.meas[m_idx]
                tgt = meas_lookup.get((int(t_idx), _map_q(int(q)), str(m_basis)))
                if tgt is None:
                    valid_det = False
                    break
                mapped_ms.append(tgt)
            if not valid_det:
                break
            tgt_sel = det_sig_to_sel.get(tuple(sorted(mapped_ms)))
            if tgt_sel is None:
                valid_det = False
                break
            det_perm[sel_i] = tgt_sel
        if not valid_det:
            continue

        # Compute induced GF(2) logical observable image matrix when basis dimension matches
        obs_col_imgs: list[int] | None = None
        if can_map_obs:
            single_cols: list[int] = []
            for p_vec in obs_prim:
                img_l = _permute_bitmask(int(p_vec), d_perm)
                col_mask = 0
                for j_obs, d_vec in enumerate(obs_dual):
                    if fc_gf2.dot(img_l, int(d_vec)):
                        col_mask |= 1 << j_obs
                single_cols.append(col_mask)
            if problem.num_observables == k_code:
                obs_col_imgs = single_cols
            else:
                obs_col_imgs = single_cols + [c << k_code for c in single_cols]

        mech_perm = [0] * num_m
        valid_mech = True
        used_targets: set[int] = set()
        for u in range(num_m):
            img_d = _permute_bitmask(int(problem.mech_detectors[u]), det_perm)
            key = (
                img_d,
                int(problem.priors[u].numerator),
                int(problem.priors[u].denominator),
                int(problem.weights[u]),
                str(dep_m[u]) if has_dep else "",
                int(loc_m[u]) if has_loc else 0,
            )
            cands = by_det_meta.get(key)
            if not cands:
                valid_mech = False
                break
            tgt_u: int | None = None
            if len(cands) > 1 and obs_col_imgs is not None:
                expected_obs = 0
                cur_o = int(problem.mech_observables[u])
                while cur_o:
                    lsb = cur_o & -cur_o
                    expected_obs ^= obs_col_imgs[lsb.bit_length() - 1]
                    cur_o ^= lsb
                tgt_u = next(
                    (c for c in cands if c not in used_targets and int(problem.mech_observables[c]) == expected_obs),
                    None,
                )
                if tgt_u is None:
                    valid_mech = False
                    break
            else:
                tgt_u = next((c for c in cands if c not in used_targets), None)
            if tgt_u is None:
                valid_mech = False
                break
            used_targets.add(tgt_u)
            mech_perm[u] = tgt_u

        if valid_mech:
            try:
                generate_check_automorphism_group(problem, [mech_perm], max_group_size=max_group_size)
                lifted.append(mech_perm)
            except RefusalError:
                continue

    if not lifted:
        raise RefusalError(
            "AUTOMORPHISM-SYM-BROKEN",
            f"Failed to lift any verified 2-block diagonal automorphism generator for {code.name!r}",
        )
    # Full joint group closure enforces group_size <= max_group_size (handles Burnside/non-free subgroups fail-closed).
    generate_check_automorphism_group(problem, lifted, max_group_size=max_group_size)
    return lifted
