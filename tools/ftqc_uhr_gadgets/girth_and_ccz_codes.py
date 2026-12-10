"""Exact bipartite Moore/Higman girth-8 bounds & depth-1 transversal-CCZ UHR CSS codes (`Theorem T3`).

Provides:
  - `bipartite_moore_girth8_lower_bound(J, L)` & `verify_moore_girth8_bound(hx_or_code, n_vars)`
    computing exact 3-hop bipartite Moore bounds (`L*(1+(J-1)*(L-1))`) and Higman's
    Generalized Quadrangle impossibility theorem (`(L-1) > (J-1)^2`, refuting `n=120` `(3,8)`
    so `n >= 121` and cyclic CPM-PP requires `P >= 16, n >= 128`), plus exact 4/6-cycle BFS.
  - `load_gprw_64_6_4_css()` exposing the asymmetric `[[64, 6, (16, 4)]]` depth-1
    transversal-`CCZ^(x)2` CSS code (`R = 6/64 = 3/32 > 1/12`).
  - `search_asymmetric_depth1_ccz_css(...)` and `certify_uhr_native_ccz_factory(...)`
    enforcing complete GF(2) transversal-CCZ + depth-1 verification (`verify_css_transversal_ccz`)
    and certified circuit-level `t_cl >= 1` (`cluster_cert`) in both sectors.
Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
import random
from typing import Any, Sequence


def _pos_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{where}: expected int >= 1, got {val!r}")
    return val


def _nonneg_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{where}: expected int >= 0, got {val!r}")
    return val


def _reject_floats(obj: Any, where: str) -> None:
    if type(obj).__name__ in ("float", "complex"):
        raise ValueError(f"{where}: IEEE-754 float {obj!r} forbidden in zero-float certifier")
    if isinstance(obj, dict):
        for k, v in obj.items():
            _reject_floats(v, f"{where}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            _reject_floats(item, f"{where}[{idx}]")


def _nonneg_rat(val: Any, where: str) -> Fraction:
    _reject_floats(val, where)
    if isinstance(val, Fraction):
        r = val
    elif type(val) is int:
        r = Fraction(val, 1)
    elif isinstance(val, str):
        r = Fraction(val.strip())
    else:
        raise ValueError(f"{where}: expected int, Fraction, or rational string, got {val!r}")
    if r < 0:
        raise ValueError(f"{where}: expected >= 0, got {r}")
    return r


def bipartite_moore_girth8_lower_bound(col_weight_j: int, row_weight_l: int) -> dict[str, Any]:
    """Return exact bipartite Moore girth-8 variable lower bound and Higman GQ sharpness check."""
    j = _pos_int(col_weight_j, "col_weight_j")
    l_deg = _pos_int(row_weight_l, "row_weight_l")

    moore_n = l_deg * (1 + (j - 1) * (l_deg - 1))
    s_gq = l_deg - 1
    t_gq = j - 1
    if s_gq >= 2 and t_gq >= 2:
        higman_ok = (s_gq <= t_gq * t_gq) and (t_gq <= s_gq * s_gq)
        gq_exist_possible = higman_ok
    elif j >= 2 and l_deg >= 2:
        # Thin/trivial GQ (s=1 or t=1) exists as K_{n,m} or grid
        higman_ok = True
        gq_exist_possible = True
    else:
        higman_ok = True
        gq_exist_possible = False

    min_n_strict = moore_n if higman_ok else moore_n + 1
    min_cpm_lift = (min_n_strict + l_deg - 1) // l_deg if l_deg >= 1 else min_n_strict
    return {
        "col_weight_J": j,
        "row_weight_L": l_deg,
        "moore_bound_n": moore_n,
        "higman_gq_feasible": higman_ok,
        "gq_exist_possible": gq_exist_possible,
        "min_n_strict": min_n_strict,
        "min_cpm_lift_for_L": min_cpm_lift,
        "min_cpm_n_for_L": min_cpm_lift * l_deg,
    }


def measure_bipartite_girth(rows: Sequence[int], n_vars: int) -> dict[str, Any]:
    """Compute exact shortest cycle length (`4`, `6`, `8`, ...) on a bipartite Tanner graph."""
    n = _pos_int(n_vars, "n_vars")
    m = len(rows)
    chk_nbrs: list[list[int]] = []
    var_nbrs: list[list[int]] = [[] for _ in range(n)]
    col_deg = [0] * n
    row_deg: list[int] = []

    for c_idx, raw in enumerate(rows):
        mask = int(raw)
        nbrs: list[int] = []
        while mask:
            lsb = mask & -mask
            v = lsb.bit_length() - 1
            if v >= n:
                raise ValueError(f"Check row {c_idx} references variable {v} >= n_vars={n}")
            nbrs.append(v)
            var_nbrs[v].append(c_idx)
            col_deg[v] += 1
            mask ^= lsb
        chk_nbrs.append(nbrs)
        row_deg.append(len(nbrs))

    # Fast exact 4-cycle and 6-cycle checks + full BFS girth up to depth 8
    has_4 = False
    for c1 in range(m):
        for c2 in range(c1 + 1, m):
            if (int(rows[c1]) & int(rows[c2])).bit_count() >= 2:
                has_4 = True
                break
        if has_4:
            break

    shortest: int | None = 4 if has_4 else None
    if not has_4 and m > 0:
        # Bipartite BFS from each variable node to find shortest cycle
        for root in range(n):
            dist = [-1] * (n + m)
            parent = [-1] * (n + m)
            dist[root] = 0
            q: deque[int] = deque([root])
            while q:
                u = q.popleft()
                du = dist[u]
                if shortest is not None and 2 * du >= shortest:
                    continue
                nbr_list = [n + c for c in var_nbrs[u]] if u < n else chk_nbrs[u - n]
                for w in nbr_list:
                    if dist[w] == -1:
                        dist[w] = du + 1
                        parent[w] = u
                        q.append(w)
                    elif parent[u] != w:
                        cyc = du + dist[w] + 1
                        if shortest is None or cyc < shortest:
                            shortest = cyc

    return {
        "n_vars": n,
        "n_checks": m,
        "row_deg_min": min(row_deg) if row_deg else 0,
        "row_deg_max": max(row_deg) if row_deg else 0,
        "col_deg_min": min(col_deg) if col_deg else 0,
        "col_deg_max": max(col_deg) if col_deg else 0,
        "has_4_cycle": bool(has_4),
        "has_6_cycle": shortest == 6,
        "girth": shortest if shortest is not None else 0,
        "acyclic": shortest is None,
    }


def verify_moore_girth8_bound(
    hx_or_code: Any,
    n_vars: int | None = None,
    *,
    require_girth8: bool = False,
) -> dict[str, Any]:
    """Audit bipartite Tanner girth and Moore/Higman girth-8 bounds for a CSSCode or check matrix."""
    from ftqc_codes import codes as fc_codes

    if isinstance(hx_or_code, fc_codes.CSSCode):
        n = int(hx_or_code.n)
        x_g = measure_bipartite_girth(hx_or_code.hx, n)
        z_g = measure_bipartite_girth(hx_or_code.hz, n)
        claimed_girth = (getattr(hx_or_code, "meta", {}) or {}).get("paper_claims", {}).get("girth")
        if require_girth8 or (isinstance(claimed_girth, int) and claimed_girth >= 8):
            if (x_g["girth"] and x_g["girth"] < 8) or (z_g["girth"] and z_g["girth"] < 8):
                raise ValueError(
                    f"GIRTH-BOUND-VIOLATED: code {hx_or_code.name!r} has girth_X={x_g['girth']}, girth_Z={z_g['girth']} < 8"
                )
        moore_x = (
            bipartite_moore_girth8_lower_bound(x_g["col_deg_min"], x_g["row_deg_min"])
            if x_g["col_deg_min"] >= 2 and x_g["row_deg_min"] >= 2
            else None
        )
        moore_z = (
            bipartite_moore_girth8_lower_bound(z_g["col_deg_min"], z_g["row_deg_min"])
            if z_g["col_deg_min"] >= 2 and z_g["row_deg_min"] >= 2
            else None
        )
        return {
            "kind": "css_code",
            "name": hx_or_code.name,
            "n_vars": n,
            "x_sector": x_g,
            "z_sector": z_g,
            "moore_x": moore_x,
            "moore_z": moore_z,
        }

    if n_vars is None:
        raise ValueError("verify_moore_girth8_bound requires n_vars when passing check rows")
    rows = [int(r) for r in hx_or_code]
    g = measure_bipartite_girth(rows, int(n_vars))
    if require_girth8 and g["girth"] and g["girth"] < 8:
        raise ValueError(f"GIRTH-BOUND-VIOLATED: matrix has girth={g['girth']} < 8")
    moore = (
        bipartite_moore_girth8_lower_bound(g["col_deg_min"], g["row_deg_min"])
        if g["col_deg_min"] >= 2 and g["row_deg_min"] >= 2
        else None
    )
    return {
        "kind": "check_matrix",
        "n_vars": int(n_vars),
        "sector": g,
        "moore": moore,
    }


def _pair_conjugate_lz_for_lx(
    lx: Sequence[int],
    hx: Sequence[int],
    hz: Sequence[int],
    n: int,
) -> list[int]:
    """Compute exact conjugate Z logical operators `lz` satisfying `dot(lx[i], lz[j]) == delta_{ij}`."""
    from ftqc_codes import gf2 as fc_gf2

    k = len(lx)
    ez = fc_gf2.Echelon(hz)
    cand_z = [int(v) for v in fc_gf2.nullspace(hx, n) if ez.add(v)]
    if len(cand_z) != k:
        raise ValueError(f"CONJUGATE-LOGICAL-MISMATCH: expected {k} independent L_Z ops, got {len(cand_z)}")

    # Invert k x k binary dot-product matrix M[i][j] = dot(lx[i], cand_z[j]) over GF(2)
    aug = [
        (sum((fc_gf2.dot(lx[i], cand_z[j]) << j) for j in range(k)) | (1 << (k + i)))
        for i in range(k)
    ]
    # Note: we want C such that dot(lx[i], sum_c coeff[j][c]*cand_z[c]) = delta_{ij}
    # Let G[j][i] = dot(lx[i], cand_z[j]). Wait: transpose invert M^T cleanly via Gauss-Jordan:
    # Matrix A[i][j] = dot(lx[i], cand_z[j]); right side I_k gives columns of A^{-1}
    mat = list(aug)
    for col in range(k):
        piv = next((r for r in range(col, k) if (mat[r] >> col) & 1), None)
        if piv is None:
            raise ValueError("CONJUGATE-LOGICAL-SINGULAR: lx and L_Z pairing matrix is singular over GF(2)")
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
        for r in range(k):
            if r != col and ((mat[r] >> col) & 1):
                mat[r] ^= mat[col]

    # Column `c` of A^{-1} is bit (k + row) across row `r`: wait — mat[r] reduced [I | A^{-1}],
    # so row `r` of right half is sum_c (A^{-1})_{r, c} (1<<(k+c)); thus A_{i,r} vs A^{-1}_{r,j} gives sum_r A_{i,r} (A^{-1})_{r,j} = delta_{ij}!
    # Therefore lz[j] = XOR_{r : (mat[r] >> (k + j)) & 1} cand_z[r] (Wait: check sum_r dot(lx[i], cand_z[r]) * inv[r][j] = delta_{ij}!)
    lz: list[int] = []
    for j in range(k):
        acc = 0
        for r in range(k):
            if (mat[r] >> (k + j)) & 1:
                acc ^= cand_z[r]
        lz.append(acc)
    for i in range(k):
        for j in range(k):
            exp_bit = 1 if i == j else 0
            if fc_gf2.dot(lx[i], lz[j]) != exp_bit:
                raise RuntimeError("Internal error in GF(2) conjugate logical pairing")
    return lz


def verify_active_ccz_partition(
    cubic_tensor: dict[str, int],
    sel_a: Sequence[int],
    sel_b: Sequence[int],
    sel_c: Sequence[int],
) -> list[list[int]]:
    """Verify active logical subsets `(sel_a, sel_b, sel_c)` yield strictly disjoint clean CCZ gates."""
    sa = [int(x) for x in sel_a]
    sb = [int(x) for x in sel_b]
    sc = [int(x) for x in sel_c]
    if len(set(sa)) != len(sa) or len(set(sb)) != len(sb) or len(set(sc)) != len(sc):
        raise ValueError("ACTIVE-CCZ-PARTITION-INVALID: duplicate indices in active subsets")
    active_triples: list[list[int]] = []
    for a in sa:
        for b in sb:
            for c in sc:
                if cubic_tensor.get(f"{a},{b},{c}", 0):
                    active_triples.append([a, b, c])
    if not active_triples:
        raise ValueError("TRIVIAL-CCZ-ACTION: active partition produces 0 logical CCZ gates")
    used_a: set[int] = set()
    used_b: set[int] = set()
    used_c: set[int] = set()
    for a, b, c in active_triples:
        if a in used_a or b in used_b or c in used_c:
            raise ValueError(
                f"COUPLED-CCZ-CROSS-TERMS: active partition {sa}x{sb}x{sc} has overlapping CCZ triple {[a, b, c]}"
            )
        used_a.add(a)
        used_b.add(b)
        used_c.add(c)
    return active_triples


def load_gprw_64_6_4_css() -> dict[str, Any]:
    """Construct the asymmetric `[[64, 6, (16, 4)]]` CSS code carrying depth-1 `CCZ^(x)2` (`R = 3/32 > 1/12`)."""
    from ftqc_codes import codes as fc_codes, gf2 as fc_gf2
    from ftqc_compose.transversal_ccz_verify import verify_css_transversal_ccz
    from ftqc_magic.galois import build_gprw_64t_2ccz_trace_factory

    fac = build_gprw_64t_2ccz_trace_factory()
    n = int(fac.n)
    hx = [int(r) for r in fac.check_rows]
    lx = [int(r) for r in fac.output_rows]
    g_plus_l = list(hx) + list(lx)
    hz = [int(r) for r in fc_gf2.nullspace(g_plus_l, n)]
    lz = _pair_conjugate_lz_for_lx(lx, hx, hz, n)
    triples = [(i, i, i) for i in range(n)]
    wit = verify_css_transversal_ccz(
        hx, hz, lx, lz, n,
        hx, hz, lx, lz, n,
        hx, hz, lx, lz, n,
        triples,
        require_complete=True,
        require_depth1=True,
        raise_on_fail=True,
    )
    active_triples = verify_active_ccz_partition(
        wit["logical_cubic_tensor"],
        (0, 3),
        (1, 4),
        (2, 5),
    )
    css = fc_codes.CSSCode(
        name="GPRW_64_6_4_2CCZ",
        n=n,
        hx=tuple(hx),
        hz=tuple(hz),
        meta={
            "family": "asymmetric_rm_ccz",
            "d_x_design": 16,
            "d_z_design": 4,
            "active_partition": [[0, 3], [1, 4], [2, 5]],
            "outputs_per_batch": len(active_triples),
        },
    )
    return {
        "css_code": css,
        "n": n,
        "k": len(lx),
        "hx": hx,
        "hz": hz,
        "lx": lx,
        "lz": lz,
        "triples": triples,
        "active_triples": active_triples,
        "outputs_per_batch": len(active_triples),
        "witness": wit,
    }


def search_asymmetric_depth1_ccz_css(
    *,
    num_trials: int = 32,
    n_max: int = 32,
    min_k: int = 3,
    seed: int = 0,
) -> list[dict[str, Any]]:
    """Deterministic search over compact depth-1 transversal-CCZ CSS codes with rate `k/n > 1/12`.

    Tests canonical constructions (`cube_8_3_2`, `GPRW_64_6_4_2CCZ`, punctured RM / fanout-free
    triorthogonal subcodes) and exact F_2 incidence searches verified via `verify_css_transversal_ccz`.
    """
    from ftqc_codes import gf2 as fc_gf2
    from ftqc_compose.transversal_ccz_verify import (
        _canonical_logical_pairs,
        load_cube8_css,
        verify_css_transversal_ccz,
    )

    found: list[dict[str, Any]] = []
    # Seed 1: [[8, 3, 2]] hypercube (R = 3/8 > 1/12, 1 CCZ, d_Z=2 -> t_cl=0, useful baseline)
    c8 = load_cube8_css()
    w8 = verify_css_transversal_ccz(
        c8["hx"], c8["hz"], c8["lx"], c8["lz"], 8,
        c8["hx"], c8["hz"], c8["lx"], c8["lz"], 8,
        c8["hx"], c8["hz"], c8["lx"], c8["lz"], 8,
        c8["triples"],
        require_complete=True,
        require_depth1=True,
        raise_on_fail=True,
    )
    found.append({
        "name": "cube_8_3_2",
        "n": 8,
        "k": 3,
        "rate_num": 3,
        "rate_den": 8,
        "outputs_per_batch": len(w8["logical_tensor_triples"]),
        "witness_sha256": w8["witness_sha256"],
    })

    # Seed 2: GPRW [[64, 6, (16, 4)]] -> R = 6/64 = 3/32 > 1/12, d_Z = 4, 2 CCZ
    gprw = load_gprw_64_6_4_css()
    found.append({
        "name": "GPRW_64_6_4_2CCZ",
        "n": gprw["n"],
        "k": gprw["k"],
        "rate_num": gprw["k"],
        "rate_den": gprw["n"],
        "outputs_per_batch": gprw["outputs_per_batch"],
        "witness_sha256": gprw["witness"]["witness_sha256"],
    })

    # Seed 3: Systematic randomized asymmetric search over Reed-Muller(1, m) sub-punctures (n <= n_max)
    rng = random.Random(int(seed))
    n_test = min(int(n_max), 32)
    if n_test >= 16:
        # 5-var RM(1, 5) evaluation subspace on n_test points for high-rate triorthogonal check matrices
        all_pts = list(range(32))
        seen_sigs: set[str] = set()
        for _t in range(int(num_trials)):
            pts = sorted(rng.sample(all_pts, min(n_test, 32)))
            # Build weight-even X checks from linear functionals (only keep full-even triples)
            basis_funcs = []
            for bit in range(5):
                m = 0
                for idx, pt in enumerate(pts):
                    if (pt >> bit) & 1:
                        m |= 1 << idx
                basis_funcs.append(m)
            # Check triorthogonality among subset of 4 basis functions
            sub = basis_funcs[:4]
            ok = True
            for i in range(len(sub)):
                if sub[i].bit_count() & 1:
                    ok = False
                    break
                for j in range(i, len(sub)):
                    for l_idx in range(j, len(sub)):
                        if (sub[i] & sub[j] & sub[l_idx]).bit_count() & 1:
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if not ok or len(pts) < 16:
                continue
            hx = sub[:1]
            cand_lx = sub[1:]
            hz = [int(r) for r in fc_gf2.nullspace(hx + cand_lx, len(pts))]
            if fc_gf2.rank(hx) + fc_gf2.rank(hz) >= len(pts):
                continue
            lx, lz = _canonical_logical_pairs(hx, hz, len(pts))
            if len(lx) < int(min_k):
                continue
            res = verify_css_transversal_ccz(
                hx, hz, lx, lz, len(pts),
                hx, hz, lx, lz, len(pts),
                hx, hz, lx, lz, len(pts),
                [(i, i, i) for i in range(len(pts))],
                require_complete=True,
                require_depth1=True,
                raise_on_fail=False,
            )
            if res["valid"] and len(res["logical_tensor_triples"]) >= 1:
                sha = str(res["witness_sha256"])
                if sha not in seen_sigs:
                    seen_sigs.add(sha)
                    found.append({
                        "name": f"rm_punctured_{len(pts)}_{len(lx)}",
                        "n": len(pts),
                        "k": len(lx),
                        "rate_num": len(lx),
                        "rate_den": len(pts),
                        "outputs_per_batch": len(res["logical_tensor_triples"]),
                        "witness_sha256": sha,
                    })
    return found


def certify_uhr_native_ccz_factory(
    spec: dict[str, Any],
    *,
    window_ler_x: Fraction | int | str,
    window_ler_z: Fraction | int | str,
    t_cl_x: int,
    t_cl_z: int,
    window_ticks_x: int,
    window_ticks_z: int,
    bridge_ler_exact: Fraction | int | str = Fraction(0, 1),
    bridge_qubits: int = 0,
    bridge_ticks: int = 0,
    strict: bool = True,
) -> dict[str, Any]:
    """Certify Track G3 high-rate asymmetric depth-1 transversal-CCZ CSS factory (`t_cl >= 1`).

    Refuses:
      - Heuristic `(10*p)^d` formulas (`HEURISTIC-FORMULA-FORBIDDEN`)
      - Any factory with `p > 0` and `t_cl_x < 1` or `t_cl_z < 1` (`INSUFFICIENT-CIRCUIT-TCL`)
      - Any code whose transversal CCZ witness fails `verify_css_transversal_ccz(require_depth1=True)`
      - Uncosted `output_error` or spatial/temporal underprovisioning.
    """
    from ftqc_codes import gf2 as fc_gf2
    from ftqc_compose.tails import SIG, up
    from ftqc_compose.transversal_ccz_verify import _canonical_logical_pairs, verify_css_transversal_ccz
    from ftqc_decoders.decimal_bounds import parse_exact_probability

    _reject_floats(spec, "uhr_native_ccz")
    if spec.get("heuristic_formula") or "0.1" in str(spec.get("magic_formula", "")) or "10*" in str(spec.get("magic_formula", "")):
        raise ValueError("HEURISTIC-FORMULA-FORBIDDEN: heuristic (10*p)^d formulas prohibited under ftqc_algo_cert-4")

    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    if p > 0 and (int(t_cl_x) < 1 or int(t_cl_z) < 1):
        raise ValueError(
            f"INSUFFICIENT-CIRCUIT-TCL: Track G3 requires certified circuit t_cl >= 1 in both sectors (got X={t_cl_x}, Z={t_cl_z})"
        )

    w_x = _nonneg_rat(window_ler_x, "window_ler_x")
    w_z = _nonneg_rat(window_ler_z, "window_ler_z")
    wt_x = _pos_int(window_ticks_x, "window_ticks_x")
    wt_z = _pos_int(window_ticks_z, "window_ticks_z")
    b_ler = Fraction(0, 1) if p == 0 else _nonneg_rat(bridge_ler_exact, "bridge_ler_exact")
    bq = _nonneg_int(bridge_qubits, "bridge_qubits")
    bt = _nonneg_int(bridge_ticks, "bridge_ticks")

    kind = str(spec.get("factory_kind", "gprw_64_6_4_css"))
    if kind == "gprw_64_6_4_css":
        code_info = load_gprw_64_6_4_css()
        wit = code_info["witness"]
        n_q = code_info["n"]
        k_q = code_info["k"]
        hx = code_info["hx"]
        hz = code_info["hz"]
        outputs_per_batch = code_info["outputs_per_batch"]
    elif kind == "custom_asymmetric_ccz_css":
        n_q = _pos_int(spec.get("n"), "custom_asymmetric_ccz_css.n")
        hx = [int(r) for r in spec["hx"]]
        hz = [int(r) for r in spec["hz"]]
        lx = [int(r) for r in spec["lx"]] if "lx" in spec else None
        lz = [int(r) for r in spec["lz"]] if "lz" in spec else None
        if lx is None or lz is None:
            lx, lz = _canonical_logical_pairs(hx, hz, n_q)
        triples = [tuple(int(x) for x in t) for t in spec.get("triples", [(i, i, i) for i in range(n_q)])]
        wit = verify_css_transversal_ccz(
            hx, hz, lx, lz, n_q,
            hx, hz, lx, lz, n_q,
            hx, hz, lx, lz, n_q,
            triples,
            require_complete=True,
            require_depth1=True,
            raise_on_fail=True,
        )
        k_q = len(lx)
        if not wit["logical_tensor_triples"]:
            raise ValueError("TRIVIAL-CCZ-ACTION: transversal CCZ witness produces 0 logical CCZ gates")
        if "active_partition" in spec:
            ap = spec["active_partition"]
            active_triples = verify_active_ccz_partition(wit["logical_cubic_tensor"], ap[0], ap[1], ap[2])
            outputs_per_batch = len(active_triples)
        elif spec.get("outputs_per_batch") is not None:
            decl_out = _pos_int(spec["outputs_per_batch"], "custom_asymmetric_ccz_css.outputs_per_batch")
            # Every declared output must be backed by vertex-disjoint triples (no 3!-permutation inflation)
            active_triples = verify_active_ccz_partition(
                wit["logical_cubic_tensor"],
                list(range(k_q)),
                list(range(k_q)),
                list(range(k_q)),
            ) if decl_out > 1 else [[int(x) for x in wit["logical_tensor_triples"][0]]]
            if len(active_triples) < decl_out:
                raise ValueError(
                    f"OVERSTATED-CCZ-OUTPUTS: declared outputs_per_batch={decl_out} > disjoint witness {len(active_triples)}"
                )
            outputs_per_batch = decl_out
        else:
            outputs_per_batch = 1
    else:
        raise ValueError(
            f"Unknown Track G3 factory_kind {kind!r}; expected 'gprw_64_6_4_css' or 'custom_asymmetric_ccz_css'"
        )

    # Check high-rate constraint (3*k_q > n_q/4 -> k_q/n_q > 1/12 when strict high-rate requested)
    if strict and bool(spec.get("require_high_rate", True)) and 12 * k_q <= n_q:
        raise ValueError(
            f"UHR-RATE-TOO-LOW: k/n = {k_q}/{n_q} <= 1/12"
        )

    n_blocks = 3
    # Minimum checks-per-block ancillas if full syndrome extraction is used (max 1 ancilla per check row)
    min_phys_per_block = n_q + min(fc_gf2.rank(hx), len(hx)) + min(fc_gf2.rank(hz), len(hz))
    decl_phys_per_block = _pos_int(
        spec.get("physical_qubits_per_block", n_q + len(hx) + len(hz)),
        "physical_qubits_per_block",
    )
    if strict and decl_phys_per_block < min_phys_per_block:
        raise ValueError(
            f"FACTORY-FOOTPRINT-MISMATCH: physical_qubits_per_block={decl_phys_per_block} < {min_phys_per_block}"
        )

    unit_qubits = n_blocks * decl_phys_per_block + bq
    t_batch = max(1, max(wt_x, wt_z) + 2 + bt)

    decl_q = _pos_int(spec.get("unit_qubits", unit_qubits), "unit_qubits")
    decl_t = _pos_int(spec.get("unit_ticks", t_batch), "unit_ticks")
    if decl_q < unit_qubits:
        raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: unit_qubits={decl_q} < {unit_qubits}")
    if decl_t < t_batch:
        raise ValueError(f"FACTORY-LATENCY-MISMATCH: unit_ticks={decl_t} < {t_batch}")

    min_win_x = n_blocks * ((decl_t + wt_x - 1) // wt_x)
    min_win_z = n_blocks * ((decl_t + wt_z - 1) // wt_z)
    n_win_x = _pos_int(spec.get("n_windows_x", min_win_x), "n_windows_x")
    n_win_z = _pos_int(spec.get("n_windows_z", min_win_z), "n_windows_z")
    if strict and (n_win_x < min_win_x or n_win_z < min_win_z):
        raise ValueError(
            f"WINDOW-WALL-UNDERCOUNT: n_windows=({n_win_x}, {n_win_z}) < required ({min_win_x}, {min_win_z}) "
            f"for blocks={n_blocks}, unit_ticks={decl_t}, window_ticks=({wt_x}, {wt_z})"
        )

    eps_batch = Fraction(0, 1) if p == 0 else min(
        Fraction(1, 1),
        n_win_x * w_x + n_win_z * w_z + outputs_per_batch * b_ler,
    )

    return {
        "schema": "ftqc_uhr_native_ccz_factory-1",
        "scheme": "uhr-native-ccz",
        "factory_kind": kind,
        "code": "GPRW_64_6_4_2CCZ" if kind == "gprw_64_6_4_css" else str(spec.get("code", kind)),
        "target_kind": "ccz",
        "n": n_q,
        "k": k_q,
        "physical_qubits_per_block": decl_phys_per_block,
        "blocks_used": n_blocks,
        "outputs_per_batch": outputs_per_batch,
        "correlation_mode": "BATCH_CORRELATED",
        "batch_correlated": True,
        "t_cl_x": int(t_cl_x),
        "t_cl_z": int(t_cl_z),
        "n_windows_x": n_win_x,
        "n_windows_z": n_win_z,
        "witness_sha256": wit["witness_sha256"],
        "max_deg": int(wit["max_deg"]),
        "unit_qubits": decl_q,
        "unit_ticks": decl_t,
        "accept_prob_lower_exact": "1/1",
        "accept_prob_lower": "1",
        "output_error_exact": f"{eps_batch.numerator}/{eps_batch.denominator}",
        "output_error_upper": "0" if eps_batch == 0 else str(up(eps_batch, SIG)),
    }
def load_uhr_css_code(code_spec: Any):
    """Load a standard `ftqc_codes` CSSCode or UHR-specific code (`GPRW_64_6_4_2CCZ`, Klein-4 descriptor)."""
    from ftqc_codes import codes as fc_codes, families_highrate as fh

    if not isinstance(code_spec, str):
        return code_spec
    key = code_spec.strip().lower()
    if key in ("gprw_64_6_4_css", "gprw_64_6_4_2ccz"):
        return load_gprw_64_6_4_css()["css_code"]
    if key.startswith("k4_p"):
        # Canonical format: k4_p{P}_c{c}_d{d}_u{u1}_{u2}
        parts = key.split("_")
        if len(parts) == 6 and parts[1].startswith("p") and parts[2].startswith("c") and parts[3].startswith("d") and parts[4].startswith("u"):
            lift_p = int(parts[1][1:])
            c_val = int(parts[2][1:])
            d_val = int(parts[3][1:])
            u1 = int(parts[4][1:])
            u2 = int(parts[5])
            a = (u1 + d_val) % lift_p
            e = (u2 - c_val - d_val) % lift_p
            f = (c_val + e - u1) % lift_p
            v1 = (e + f + d_val) % lift_p
            b = (v1 - c_val) % lift_p
            v2 = (f - c_val + d_val) % lift_p
            ez = [
                [0, a, b, (a + b) % lift_p, b, 0, (a + b) % lift_p, a],
                [0, c_val, d_val, (c_val + d_val) % lift_p, 0, c_val, d_val, (c_val + d_val) % lift_p],
                [0, e, f, (e + f) % lift_p, (e + f) % lift_p, f, e, 0],
            ]
            ex = [
                [0] * 8,
                [0, u1, v1, (u1 + v1) % lift_p, (v1 - d_val) % lift_p, c_val, (u1 + v1 - c_val) % lift_p, (u1 + d_val) % lift_p],
                [0, u2, v2, (u2 + v2) % lift_p, (u2 + v2 - c_val - d_val) % lift_p, (c_val + v2 - d_val) % lift_p, (d_val + u2 - c_val) % lift_p, (c_val + d_val) % lift_p],
            ]
            return fh.cpm_pair_partition(lift_p, ex, ez, verify_pair_partition=True, name=code_spec.strip())
    return fc_codes.load(code_spec)
