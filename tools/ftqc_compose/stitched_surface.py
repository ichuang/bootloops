"""Stitched Surface [[4t^2, 2, 2t]] circuit builder and Peierls certifier.

Constructs explicit 4-patch rotated surface blocks concatenated with the [[4, 2, 2]]
outer code along a verified flagged 4t-qubit GHZ corridor (Shalby et al. 2610.21357):
  - Enforces r_v >= 2*t - 3 corridor rounds (C63-STITCHED-LOW-RV; circuit distance
    d_circ = min(2*t, r_v + 3) saturating at 2*t).
  - Builds pure-Python `ftqc_faults.audit.circuit.Circuit` (zero external `stim`
    dependency inside certified kernel) and extracts Z/X DecodingProblems via
    `ftqc_decoders.cluster_cert.problem_from_circuit_for_cluster`.
  - Delegates Peierls certification strictly to `stitched_peierls.certify_stitched_peierls`
    (Pivot 1 + E6: forbidding edge splitting; explicitly separating `hybrid_mwpm` vs
    `hypergraph_mwd`).

Zero IEEE-754 float literals and zero ast.Div nodes.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Mapping

from ftqc_codes import gf2
from ftqc_codes.codes import load as load_code, rotated_plaquettes
from ftqc_decoders.cluster_cert import problem_from_circuit_for_cluster
from ftqc_decoders.decimal_bounds import fraction_to_outward_strs
from ftqc_decoders.dem import DecodingProblem
from ftqc_decoders.matching_peierls import _RATE_KEYS
from ftqc_decoders.stitched_peierls import certify_stitched_peierls
from ftqc_faults.audit.circuit import Circuit
from ftqc_faults.audit.library import with_idles


def _exact_frac(val: Fraction | int | str, label: str = "value") -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (Fraction, int, str)):
        raise ValueError(f"float/bool forbidden in stitched_surface ({label})")
    return Fraction(val)


def build_stitched_css_matrices(t: int) -> dict[str, Any]:
    """Build and GF(2)-verify CSS matrices for Stitched [[4t^2, 2, 2t]]."""
    if t < 2:
        raise ValueError(f"Stitched surface requires patch distance t >= 2, got {t}")
    c1 = load_code(f"rotated_surface:{t}")
    n1 = int(c1.n)
    row0 = gf2.from_supp(range(t))
    col0 = gf2.from_supp(r * t for r in range(t))
    row_is_lx = all(gf2.dot(row0, h) == 0 for h in c1.hz)
    lx1 = row0 if row_is_lx else col0
    lz1 = col0 if row_is_lx else row0

    def _shift(mask: int, p_idx: int) -> int:
        res = 0
        for q in gf2.supp(mask):
            res |= 1 << (p_idx * n1 + q)
        return res

    hx_in = [_shift(h, p_idx) for p_idx in range(4) for h in c1.hx]
    hz_in = [_shift(h, p_idx) for p_idx in range(4) for h in c1.hz]
    sx_out = 0
    sz_out = 0
    for p_idx in range(4):
        sx_out |= _shift(lx1, p_idx)
        sz_out |= _shift(lz1, p_idx)
    hx_all = hx_in + [sx_out]
    hz_all = hz_in + [sz_out]
    n_tot = 4 * n1

    for a in hx_all:
        for b in hz_all:
            if gf2.dot(a, b) != 0:
                raise AssertionError(f"Stitched [[{n_tot},2,{2*t}]] CSS orthogonality failed")

    rx = gf2.rank(hx_all)
    rz = gf2.rank(hz_all)
    k_o = n_tot - rx - rz
    if k_o != 2:
        raise AssertionError(f"unexpected Stitched logical count {k_o} != 2")

    lx_ops = (_shift(lx1, 0) | _shift(lx1, 1), _shift(lx1, 0) | _shift(lx1, 2))
    lz_ops = (_shift(lz1, 0) | _shift(lz1, 2), _shift(lz1, 0) | _shift(lz1, 1))
    for i in range(2):
        for j in range(2):
            if gf2.dot(lx_ops[i], lz_ops[j]) != (1 if i == j else 0):
                raise AssertionError("Stitched symplectic pairing failed")

    return {
        "t": t,
        "n_o": n_tot,
        "k_o": 2,
        "d_o": 2 * t,
        "code1": c1,
        "lx1_supp": sorted(gf2.supp(lx1)),
        "lz1_supp": sorted(gf2.supp(lz1)),
        "row_is_lx": row_is_lx,
        "hx_rows": hx_all,
        "hz_rows": hz_all,
        "lx_ops": lx_ops,
        "lz_ops": lz_ops,
    }


def _ghz_tree_edges(n: int) -> list[list[tuple[int, int]]]:
    """O(log n)-depth binary-tree CX schedule preparing a cat state from root index 0."""
    ticks: list[list[tuple[int, int]]] = []
    ready = [0]
    nxt = 1
    while nxt < n:
        tick_pairs: list[tuple[int, int]] = []
        new_ready = list(ready)
        for src in ready:
            if nxt >= n:
                break
            tick_pairs.append((src, nxt))
            new_ready.append(nxt)
            nxt += 1
        ticks.append(tick_pairs)
        ready = new_ready
    return ticks


def build_stitched_surface_circuit(
    t: int,
    r_v: int,
    *,
    basis: str = "z",
    r_cycle: int | None = None,
) -> Circuit:
    """Construct verified-GHZ corridor Stitched [[4t^2, 2, 2t]] memory Circuit."""
    b_low = basis.lower()
    if b_low not in ("x", "z"):
        raise ValueError(f"basis must be 'x' or 'z', got {basis!r}")
    if t < 2:
        raise ValueError(f"Stitched requires t >= 2, got {t}")
    min_rv = max(1, 2 * t - 3)
    if r_v < min_rv:
        raise ValueError(
            f"C63-STITCHED-LOW-RV: Stitched t={t} requires r_v={r_v} >= 2*t-3={min_rv} "
            "for circuit distance saturation d_circ=min(2t, r_v+3)"
        )

    spec = build_stitched_css_matrices(t)
    n_tot = int(spec["n_o"])
    n1 = int(spec["code1"].n)
    plaqs = list(rotated_plaquettes(t))
    c_cnt = len(plaqs)
    z_shape, n_shape = ("NW", "NE", "SW", "SE"), ("NW", "SW", "NE", "SE")
    x_order = n_shape if spec["row_is_lx"] else z_shape
    z_order = z_shape if spec["row_is_lx"] else n_shape

    base_anc = n_tot
    n_inner_anc = 4 * c_cnt
    base_corr = base_anc + n_inner_anc
    corr_anc = [base_corr + i for i in range(4 * t)]
    flags = [base_corr + 4 * t + i for i in range(4)]
    total_qubits = n_tot + n_inner_anc + 4 * t + 4

    r_total = int(r_cycle) if r_cycle is not None else max(r_v, 2 * t)
    if r_total < r_v:
        raise ValueError(f"r_cycle={r_total} must be >= r_v={r_v}")

    data_prep = "R" if b_low == "z" else "RX"
    data_meas = "M" if b_low == "z" else "MX"
    target_supp = spec["lz1_supp"] if b_low == "z" else spec["lx1_supp"]

    layers: list[list[tuple[Any, ...]]] = [[(data_prep, q) for q in range(n_tot)]]
    meas_idx = 0
    inner_recs: list[dict[int, int]] = []
    corr_recs: list[list[int]] = []
    dets: list[list[int]] = []
    det_axes: list[str] = []

    x_ancs = [base_anc + p * c_cnt + i for p in range(4) for i, (ax, _, _) in enumerate(plaqs) if ax == "X"]
    z_ancs = [base_anc + p * c_cnt + i for p in range(4) for i, (ax, _, _) in enumerate(plaqs) if ax == "Z"]

    for rnd in range(r_total):
        layers.append([("RX", aq) for aq in x_ancs] + [("R", aq) for aq in z_ancs])
        for step in range(4):
            tick: list[tuple[Any, ...]] = []
            for p_idx in range(4):
                off = p_idx * n1
                anc_off = base_anc + p_idx * c_cnt
                for i, (ax, _, cells) in enumerate(plaqs):
                    key = (x_order if ax == "X" else z_order)[step]
                    if key in cells:
                        dq = off + cells[key]
                        aq = anc_off + i
                        tick.append(("CX", aq, dq) if ax == "X" else ("CX", dq, aq))
            if tick:
                layers.append(tick)

        meas_tick = [("MX", aq) for aq in x_ancs] + [("M", aq) for aq in z_ancs]
        layers.append(meas_tick)
        rnd_map: dict[int, int] = {}
        for aq in x_ancs + z_ancs:
            rnd_map[aq] = meas_idx
            meas_idx += 1
        inner_recs.append(rnd_map)

        if rnd == 0:
            for aq in (z_ancs if b_low == "z" else x_ancs):
                dets.append([rnd_map[aq]])
                det_axes.append(b_low.upper())
        else:
            prev = inner_recs[rnd - 1]
            for aq in x_ancs:
                dets.append([prev[aq], rnd_map[aq]])
                det_axes.append("X")
            for aq in z_ancs:
                dets.append([prev[aq], rnd_map[aq]])
                det_axes.append("Z")

        if rnd < r_v:
            tree_edges = _ghz_tree_edges(4 * t)
            if b_low == "z":
                # Dual cat state (|++++> + |---->) via O(log t)-depth pure-CSS binary tree:
                layers.append([("R", corr_anc[0])] + [("RX", q) for q in corr_anc[1:] + flags])
                for tp in tree_edges:
                    layers.append([("CX", corr_anc[tgt], corr_anc[src]) for src, tgt in tp])
                flag_tick0 = []
                flag_tick1 = []
                for p_idx in range(4):
                    s0 = p_idx * t
                    s1 = s0 + t - 1
                    flag_tick0.append(("CX", flags[p_idx], corr_anc[s0]))
                    flag_tick1.append(("CX", flags[p_idx], corr_anc[s1]))
                layers.append(flag_tick0)
                layers.append(flag_tick1)
                layers.append([("MX", fq) for fq in flags])
                for _ in range(4):
                    dets.append([meas_idx])
                    det_axes.append("Z")
                    meas_idx += 1
                layers.append([
                    ("CX", p_idx * n1 + target_supp[g], corr_anc[p_idx * t + g])
                    for p_idx in range(4) for g in range(t)
                ])
                layers.append([("M", q) for q in corr_anc])
            else:
                layers.append([("RX", corr_anc[0])] + [("R", q) for q in corr_anc[1:] + flags])
                for tp in tree_edges:
                    layers.append([("CX", corr_anc[src], corr_anc[tgt]) for src, tgt in tp])
                flag_tick0 = []
                flag_tick1 = []
                for p_idx in range(4):
                    s0 = p_idx * t
                    s1 = s0 + t - 1
                    flag_tick0.append(("CX", corr_anc[s0], flags[p_idx]))
                    flag_tick1.append(("CX", corr_anc[s1], flags[p_idx]))
                layers.append(flag_tick0)
                layers.append(flag_tick1)
                layers.append([("M", fq) for fq in flags])
                for _ in range(4):
                    dets.append([meas_idx])
                    det_axes.append("X")
                    meas_idx += 1
                layers.append([
                    ("CX", corr_anc[p_idx * t + g], p_idx * n1 + target_supp[g])
                    for p_idx in range(4) for g in range(t)
                ])
                layers.append([("MX", q) for q in corr_anc])
            c_rec = list(range(meas_idx, meas_idx + 4 * t))
            meas_idx += 4 * t
            corr_recs.append(c_rec)
            if len(corr_recs) == 1:
                dets.append(list(corr_recs[-1]))
            else:
                dets.append(list(corr_recs[-2] + corr_recs[-1]))
            det_axes.append(b_low.upper())

    layers.append([(data_meas, q) for q in range(n_tot)])
    data_rec = {q: meas_idx + q for q in range(n_tot)}
    meas_idx += n_tot

    last_inner = inner_recs[-1]
    for p_idx in range(4):
        off = p_idx * n1
        anc_off = base_anc + p_idx * c_cnt
        for i, (ax, _, cells) in enumerate(plaqs):
            if ax == b_low.upper():
                dets.append([last_inner[anc_off + i]] + [data_rec[off + q] for q in cells.values()])
                det_axes.append(ax)

    outer_data = [data_rec[p_idx * n1 + q] for p_idx in range(4) for q in target_supp]
    dets.append(list(corr_recs[-1]) + outer_data)
    det_axes.append(b_low.upper())

    ops = spec["lz_ops"] if b_low == "z" else spec["lx_ops"]
    obs = [[data_rec[q] for q in gf2.supp(ops[oi])] for oi in range(2)]

    circ = Circuit(
        with_idles(layers, total_qubits),
        total_qubits,
        detectors=dets,
        observables=obs,
        outputs=[],
        name=f"stitched_t{t}_rv{r_v}_rc{r_total}_{b_low}",
    )
    # Attach sector detector tag for pure-circuit sector projection
    circ._sector_det_indices = {
        "X": [idx for idx, ax in enumerate(det_axes) if ax == "X"],
        "Z": [idx for idx, ax in enumerate(det_axes) if ax == "Z"],
    }
    return circ


def _project_sector_problem(circ: Circuit, *, prior: Fraction, sector: str) -> DecodingProblem:
    """Filter detectors to pure X or Z sector BEFORE RecordModel clustering so identical mechanisms merge."""
    sec_u = sector.upper()
    keep_dets = getattr(circ, "_sector_det_indices", {}).get(sec_u)
    if keep_dets is None:
        return problem_from_circuit_for_cluster(circ, prior=prior, sector=sec_u)
    sub_circ = Circuit(
        circ.ticks,
        circ.n,
        detectors=[circ.detectors[idx] for idx in keep_dets],
        observables=circ.observables,
        outputs=[],
        name=f"{circ.name}_{sec_u}",
    )
    return problem_from_circuit_for_cluster(sub_circ, prior=prior, sector="ALL")


def certify_stitched_surface_block(
    spec: Mapping[str, Any],
    *,
    digits: int = 30,
) -> dict[str, Any]:
    """Certify a Stitched Surface [[4t^2, 2, 2t]] block over M_ep cycles."""
    t = int(spec["t"])
    r_v = int(spec.get("r_v", max(1, 2 * t - 3)))
    r_cycle = int(spec.get("r_cycle", max(r_v, 2 * t)))
    M_ep = int(spec.get("M_ep", 1))
    if M_ep < 1:
        raise ValueError("M_ep must be >= 1")

    decoder = str(spec.get("decoder", "hypergraph_mwd"))
    noise = str(spec.get("noise", "depolarizing"))
    p_phys = _exact_frac(spec["physical_p"], "physical_p")
    nr_raw = spec.get("noise_rates")
    eff_p = p_phys
    if nr_raw is not None:
        rates = {k: _exact_frac(nr_raw[k], f"noise_rates.{k}") for k in _RATE_KEYS}
        eff_p = max(rates.values())

    split_flag = bool(spec.get("split_hyperedges", False))
    dup_flag = bool(spec.get("duplicate_hyperedge_probs", False))

    cz = build_stitched_surface_circuit(t, r_v, basis="z", r_cycle=r_cycle)
    cx = build_stitched_surface_circuit(t, r_v, basis="x", r_cycle=r_cycle)
    d_circ = min(2 * t, r_v + 3)

    if eff_p == 0:
        eps_cyc = Fraction(0, 1)
        sub_ok = True
        cert_info: dict[str, Any] = {"decoder": decoder, "ler_hi_exact": "0/1", "subthreshold_condition_met": True}
    else:
        nom_p = min(Fraction(1, 2), max(eff_p, Fraction(1, 10 ** 12)))
        pz = _project_sector_problem(cz, prior=nom_p, sector="Z")
        px = _project_sector_problem(cx, prior=nom_p, sector="X")
        cert_info = certify_stitched_peierls(
            {"Z": pz, "X": px},
            eff_p,
            decoder=decoder,
            d_circ=d_circ,
            noise=noise,
            obs_indices=(0, 1),
            check_distance=bool(spec.get("check_distance", False)),
            digits=digits,
            split_hyperedges=split_flag,
            duplicate_hyperedge_probs=dup_flag,
        )
        eps_cyc = Fraction(cert_info["ler_hi_exact"])
        sub_ok = bool(cert_info["subthreshold_condition_met"])

    one = Fraction(1, 1)
    eps_tot = one - ((one - eps_cyc) ** M_ep)
    _, hi_str = fraction_to_outward_strs(eps_tot, digits=digits)

    return {
        "mode": "stitched_surface",
        "status": "certified" if sub_ok else "above_threshold",
        "family": "stitched",
        "code_name": f"[[{4 * t * t},2,{2 * t}]]",
        "t": t,
        "n_o": 4 * t * t,
        "k_o": 2,
        "d_o": 2,
        "r_v": r_v,
        "r_cycle": r_cycle,
        "M_ep": M_ep,
        "d_circ": d_circ,
        "effective_distance": d_circ,
        "cycle_physical_ticks": 6 * r_cycle,
        "block_physical_qubits": int(cz.n),
        "decoder": decoder,
        "subthreshold_condition_met": sub_ok,
        "eps_cycle_exact": f"{eps_cyc.numerator}/{eps_cyc.denominator}",
        "ler_lo": "0",
        "ler_hi": hi_str,
        "ler_hi_exact": f"{eps_tot.numerator}/{eps_tot.denominator}",
        "peierls_details": cert_info,
    }


__all__ = [
    "build_stitched_css_matrices",
    "build_stitched_surface_circuit",
    "certify_stitched_surface_block",
]