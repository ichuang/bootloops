"""Zero-Monte-Carlo Factory Price Card (`uhr-ftqc-factory-card-v1`) builders and Claim 03-R wrappers."""
from __future__ import annotations

import copy
import shutil
import sys
from collections import deque
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

from ftqc_priced_cards.surface_card_builder import (
    build_surface_inj,
    build_surface_mem_or_io,
)

PREC = 80


def _frac_div(num: Fraction, den: Fraction) -> Fraction:
    """Exact rational quotient num / den without ast.Div."""
    if den == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(num.numerator * den.denominator, num.denominator * den.numerator)


def _frac_to_dec_up(val: Fraction) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC + 16
        ctx.rounding = ROUND_CEILING
        q = ctx.divide(Decimal(val.numerator), Decimal(val.denominator))
        ctx.prec = PREC
        return +q


def _frac_to_dec_down(val: Fraction) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC + 16
        ctx.rounding = ROUND_FLOOR
        q = ctx.divide(Decimal(val.numerator), Decimal(val.denominator))
        ctx.prec = PREC
        return +q


def _require_comp_verifier(comp_root: Optional[Path] = None) -> None:
    if comp_root is not None and str(comp_root) not in sys.path:
        sys.path.insert(0, str(comp_root))


def solve_peierls_cw_witness(
    mg: Dict[str, Any],
    *,
    sqrt_t_candidates: Sequence[str] = ("12", "16", "18", "20", "22", "24", "28"),
    l_exact: Optional[int] = None,
    mgf_mode: str = "bernoulli",
    comp_root: Optional[Path] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Solve a pure-rational Collatz-Wielandt Peierls witness via O(deg * m) sparse power iteration."""
    _require_comp_verifier(comp_root)
    from verifier.peierls_cert import verify_peierls_witness

    edge_probs: Dict[Tuple[int, int, int], Fraction] = mg["edge_probs"]
    nd = int(mg["num_detectors"])
    sorted_keys = sorted(edge_probs)
    dir_meta: List[Tuple[int, int, int, int, Tuple[int, int, int]]] = []
    for key in sorted_keys:
        u, v, obs = key
        if u >= 0:
            for par in (0, 1):
                dir_meta.append((2 * u + par, 2 * v + (par ^ obs), u, v, key))
                dir_meta.append((2 * v + par, 2 * u + (par ^ obs), v, u, key))

    # Determine exact shortest path length if needed
    d_probe = verify_peierls_witness(
        mg,
        {
            "mgf_mode": mgf_mode,
            "sqrt_t": "4",
            "l_exact": max(3, nd + 1),
            "rho_ub": "1/2" if dir_meta else "0",
            "u_vec": ["1"] * len(dir_meta),
        },
    ) if not dir_meta else None
    if d_probe is not None:
        return {
            "mgf_mode": mgf_mode,
            "sqrt_t": "4",
            "l_exact": max(3, int(d_probe["d_circ"] or 3)),
            "rho_ub": "0",
            "u_vec": [],
        }, d_probe

    # Exact shortest path length from matching_peierls BFS helpers
    from verifier.peierls_cert import _check_bulk_odd_cycle, _shortest_logical_path

    has_odd = _check_bulk_odd_cycle(nd, edge_probs)
    d_circ = _shortest_logical_path(nd, edge_probs, has_bulk_odd=has_odd)
    if d_circ is None:
        wit = {"mgf_mode": mgf_mode, "sqrt_t": "4", "l_exact": 0, "rho_ub": "0", "u_vec": []}
        return wit, verify_peierls_witness(mg, wit)

    eff_l = max(12, 2 * int(d_circ) + 6) if l_exact is None else max(3, int(d_circ), int(l_exact))
    m = len(dir_meta)
    out_of: List[List[int]] = [[] for _ in range(2 * nd)]
    for idx, (su, _dv, _bu, _bv, _ek) in enumerate(dir_meta):
        out_of[su].append(idx)
    pred_nb: List[List[int]] = [[] for _ in range(m)]
    for i, (_su1, dv1, _bu1, _bv1, ek1) in enumerate(dir_meta):
        for j in out_of[dv1]:
            if dir_meta[j][4] != ek1:
                pred_nb[j].append(i)

    best_wit: Optional[Dict[str, Any]] = None
    best_res: Optional[Dict[str, Any]] = None
    scale_int = 10 ** 9
    rho_pad = Fraction(1, 10 ** 5)

    for st_str in sqrt_t_candidates:
        sqrt_t = Fraction(st_str)
        t_rat = sqrt_t * sqrt_t
        inv_sqrt_t = _frac_div(Fraction(1, 1), sqrt_t)
        weights = [
            ((Fraction(1, 1) + (t_rat - Fraction(1, 1)) * edge_probs[ek]) * inv_sqrt_t)
            if mgf_mode == "bernoulli"
            else ((Fraction(1, 1) + t_rat * edge_probs[ek]) * inv_sqrt_t)
            for (_, _, _, _, ek) in dir_meta
        ]
        # Sparse integer power iteration on A_t matching peierls_cert.py pred_nb direction
        w_scaled = [-((-wt.numerator * scale_int) // wt.denominator) for wt in weights]
        u_int = [scale_int] * m
        for _ in range(48):
            nxt = [0] * m
            max_v = 1
            for j in range(m):
                ps = sum(u_int[i] for i in pred_nb[j])
                val = max(1, (w_scaled[j] * ps + scale_int - 1) // scale_int)
                nxt[j] = val
                if val > max_v:
                    max_v = val
            u_int = [max(1, (v * scale_int) // max_v) for v in nxt]

        u_vec = [Fraction(v, scale_int) for v in u_int]
        max_ratio = Fraction(0, 1)
        for j in range(m):
            ps_frac = sum((u_vec[i] for i in pred_nb[j]), Fraction(0, 1))
            wj_up = Fraction(w_scaled[j], scale_int)
            ratio = _frac_div(wj_up * ps_frac, u_vec[j])
            if ratio > max_ratio:
                max_ratio = ratio

        rho_ub = max_ratio + rho_pad
        if rho_ub >= Fraction(1, 1):
            continue
        cand_wit = {
            "mgf_mode": mgf_mode,
            "sqrt_t": st_str,
            "l_exact": eff_l,
            "rho_ub": f"{rho_ub.numerator}/{rho_ub.denominator}",
            "u_vec": [f"{v.numerator}/{v.denominator}" for v in u_vec],
        }
        try:
            res = verify_peierls_witness(mg, cand_wit)
        except ValueError:
            continue
        if best_res is None or res["ler_hi_exact"] < best_res["ler_hi_exact"]:
            best_wit, best_res = cand_wit, res

    if best_wit is None or best_res is None:
        raise ValueError("No convergent sub-threshold Collatz-Wielandt witness found across sqrt_t candidates")
    return best_wit, best_res


def build_surface_peierls_subcircuit(d: int, basis: str = "Z", *, n_rounds: Optional[int] = None, is_inj: bool = False) -> str:
    """Emit a compact n_rounds (default d) rotated surface code Peierls subcircuit on grid."""
    from ftqc_priced_cards.surface_card_builder import make_patch, patch_cnot_layers, rot_xy

    rounds = int(n_rounds) if n_rounds is not None else int(d)
    data, xm, zm, coords, q = make_patch(d, 0, 0, 0)
    rq = q
    seed_q = data[(1, 1)]
    d_list = sorted(data.values())
    zl = [data[(2 * x + 1, 1)] for x in range(d)]
    xl = [data[(1, 2 * y + 1)] for y in range(d)]

    lines = [f"#!REF_QUBITS {rq}"]
    if is_inj:
        lines.append(f"#!SEED_QUBIT {seed_q}")
    for qb, (gx, gy) in sorted(coords.items()):
        lines.append(f"QUBIT_COORDS({gx}, {gy}) {qb}")
    lines.append("ZONE_ENCODE")
    if is_inj:
        lines.append(f"R {seed_q} {rq}")
        lines.append(f"H {rq}")
        lines.append(f"CX {rq} {seed_q}")
    elif basis == "Z":
        lines.append("R " + " ".join(map(str, d_list)) + f" {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{rq} {v}" for v in xl))
    else:
        lines.append("RX " + " ".join(map(str, d_list)))
        lines.append(f"R {rq}")
        lines.append(f"H {rq}")
        lines.append("CX " + " ".join(f"{v} {rq}" for v in zl))
    lines.append("ZONE_BODY")

    xa = [aq for _, _, aq in xm]
    za = [aq for _, _, aq in zm]
    layers = patch_cnot_layers(data, xm, zm)
    nm = 0
    hist: List[Dict[int, int]] = []
    if is_inj:
        r_z = [data[(2 * x + 1, 2 * y + 1)] for x in range(d) for y in range(d) if not (x == 0 and y == 0) and y <= x]
        r_x = [data[(2 * x + 1, 2 * y + 1)] for x in range(d) for y in range(d) if y > x]
    lines.append("INSTANCE_START")
    for t in range(rounds):
        if is_inj and t == 0:
            if r_z:
                lines.append("R " + " ".join(map(str, r_z)))
            if r_x:
                lines.append("RX " + " ".join(map(str, r_x)))
            lines.append("TICK")
        lines.append("RX " + " ".join(map(str, xa)))
        lines.append("R " + " ".join(map(str, za)))
        lines.append("TICK")
        for cx in layers:
            if cx:
                lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("M " + " ".join(map(str, za)))
        lines.append("MX " + " ".join(map(str, xa)))
        lines.append("TICK")
        rmap: Dict[int, int] = {}
        for aq in za:
            rmap[aq] = nm
            nm += 1
        for aq in xa:
            rmap[aq] = nm
            nm += 1
        if t == 0:
            if is_inj:
                for lx, ly, aq in zm:
                    sup_qs = [(lx + ox_, ly + oy_) for ox_, oy_ in ((1, 1), (-1, 1), (1, -1), (-1, -1))]
                    if all(c in data and data[c] in set(r_z) for c in sup_qs):
                        lines.append(f"DETECTOR rec[{rmap[aq] - nm}]")
                for lx, ly, aq in xm:
                    sup_qs = [(lx + ox_, ly + oy_) for ox_, oy_ in ((1, 1), (-1, 1), (1, -1), (-1, -1))]
                    if all(c in data and data[c] in set(r_x) for c in sup_qs):
                        lines.append(f"DETECTOR rec[{rmap[aq] - nm}]")
            else:
                first_anc = zm if basis == "Z" else xm
                for _, _, aq in first_anc:
                    lines.append(f"DETECTOR rec[{rmap[aq] - nm}]")
        else:
            for aq in za + xa:
                lines.append(f"DETECTOR rec[{rmap[aq] - nm}] rec[{hist[-1][aq] - nm}]")
        hist.append(rmap)
    lines.append("INSTANCE_END")
    lines.append("ZONE_READOUT")
    if is_inj or basis == "Z":
        lines.append("M " + " ".join(map(str, d_list)) + f" {rq}")
    else:
        lines.append("MX " + " ".join(map(str, d_list)) + f" {rq}")
    fin = {qb: nm + idx for idx, qb in enumerate(d_list)}
    ref_fin = nm + len(d_list)
    nm += len(d_list) + 1
    first_anc = zm if (is_inj or basis == "Z") else xm
    for lx, ly, aq in first_anc:
        sup = [fin[data[(lx + ox_, ly + oy_)]] for ox_, oy_ in ((1, 1), (-1, 1), (1, -1), (-1, -1)) if (lx + ox_, ly + oy_) in data]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in [hist[-1][aq]] + sup))
    obs_qs = zl if (is_inj or basis == "Z") else xl
    lines.append("OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[{fin[v] - nm}]" for v in obs_qs) + f" rec[{ref_fin - nm}]")
    return "\n".join(lines) + "\n"


def build_surface_seam_text(output_card_dir: Path) -> str:
    """Reuse the verified MEM Z-basis circuit from `output_card_dir` as terminal-stabilizer seam."""
    from verifier.io_utils import load_json_strict, safe_resolve_inside

    comp_card = load_json_strict(safe_resolve_inside(output_card_dir, "card.json"), allow_floats=False)
    mem_prim = next((p for p in comp_card["primitives"] if p["primitive"] == "MEM"), None)
    if mem_prim is None:
        raise ValueError(f"Output card {comp_card.get('card_id')!r} has no MEM primitive")
    z_ctx = next((c for c in mem_prim["contexts"] if c.get("basis") == "Z"), mem_prim["contexts"][0])
    return safe_resolve_inside(output_card_dir, str(z_ctx["circuit_path"])).read_text(encoding="utf-8")


def audit_soft_surface_contract(
    *,
    p_acc_cult: Fraction | str | Decimal,
    d0_err: Fraction | str | Decimal,
    d_grow_err: Fraction | str | Decimal,
    p_escape_transfer: Fraction | str | Decimal,
    delta_clif: Fraction | str | Decimal = Fraction(0, 1),
) -> Dict[str, Any]:
    """Form B Claim 03-R envelope for soft-surface / cultivation transfers (Erratum-001 C2)."""
    p_c = Fraction(p_acc_cult) if isinstance(p_acc_cult, (Fraction, Decimal)) else Fraction(str(p_acc_cult))
    e0 = Fraction(d0_err) if isinstance(d0_err, (Fraction, Decimal)) else Fraction(str(d0_err))
    eg = Fraction(d_grow_err) if isinstance(d_grow_err, (Fraction, Decimal)) else Fraction(str(d_grow_err))
    pe = Fraction(p_escape_transfer) if isinstance(p_escape_transfer, (Fraction, Decimal)) else Fraction(str(p_escape_transfer))
    dc = Fraction(delta_clif) if isinstance(delta_clif, (Fraction, Decimal)) else Fraction(str(delta_clif))
    if not (Fraction(0, 1) < p_c <= Fraction(1, 1)):
        raise ValueError("p_acc_cult out of (0, 1]")
    p_acc_tot = max(Fraction(0, 1), p_c - dc)
    if p_acc_tot <= 0:
        raise ValueError("Soft-surface Form B p_acc_total <= 0")
    eps_distill = min(Fraction(1, 1), e0 + eg + pe)
    eps_out = min(Fraction(1, 1), eps_distill + _frac_div(dc, p_c))
    return {
        "p_acc_lo": str(_frac_to_dec_down(p_acc_tot)),
        "eps_out_upper": str(_frac_to_dec_up(eps_out)),
        "p_acc_exact": p_acc_tot,
        "eps_out_exact": eps_out,
    }


def _finalize_factory_card(
    out_dir: Path,
    card: Dict[str, Any],
    output_card_dir: Path,
    *,
    referenced_card_dirs: Optional[Dict[str, Path]] = None,
    comp_root: Optional[Path] = None,
) -> Path:
    """Verify via referee, stamp tight certified_error & card_digest, and re-verify cleanly."""
    _require_comp_verifier(comp_root)
    from verifier.factory_card import compute_factory_card_digest, verify_factory_card
    from verifier.io_utils import dump_json_strict
    from verify_card import load_contract

    contract = load_contract(str(card["contract"]))
    # First pass with loose bounds so verify_factory_card computes exact Claim 03-R values
    probe_card = copy.deepcopy(card)
    probe_card["certified_error"] = {
        "p_acc_lo": "0." + "0" * 59 + "1",
        "eps_out_upper": "1",
        "alpha": str(card["certified_error"]["alpha"]),
    }
    probe_card["card_digest"] = compute_factory_card_digest(out_dir, probe_card)
    dump_json_strict(probe_card, out_dir / "card.json")
    rep = verify_factory_card(
        out_dir, contract, output_card_dir=output_card_dir, referenced_card_dirs=referenced_card_dirs
    )
    if not rep["passed"]:
        raise ValueError(f"Factory card {card['card_id']!r} failed probe verification: {rep['errors']}")

    final_card = copy.deepcopy(card)
    final_card["certified_error"] = {
        "p_acc_lo": str(rep["p_acc_lo"]),
        "eps_out_upper": str(rep["eps_out_upper"]),
        "alpha": str(rep["alpha"]),
    }
    final_card["card_digest"] = compute_factory_card_digest(out_dir, final_card)
    dump_json_strict(final_card, out_dir / "card.json")
    rep2 = verify_factory_card(
        out_dir, contract, output_card_dir=output_card_dir, referenced_card_dirs=referenced_card_dirs
    )
    if not rep2["passed"]:
        raise ValueError(f"Factory card {card['card_id']!r} failed final verification: {rep2['errors']}")
    return out_dir


def export_peierls_factory_card(
    out_dir: Path,
    output_card_dir: Path,
    *,
    card_id: str,
    contract_name: str = "grid",
    method: str = "rm15_exact",
    d0: int = 5,
    d_body: int = 9,
    r_inj: int = 2,
    board_elig: Sequence[str] = ("measured", "anchored"),
    clif_windows_stage1: Optional[int] = None,
    stage2_method: Optional[str] = None,
    stage2_clif_windows: Optional[int] = None,
    comp_root: Optional[Path] = None,
) -> Path:
    """Export an `analytical_peierls` Factory Price Card (zero MC, alpha='0')."""
    _require_comp_verifier(comp_root)
    from verifier.card_parser import build_noisy_and_noiseless_ops, parse_card_circuit
    from verifier.io_utils import dump_json_strict, load_json_strict, safe_resolve_inside
    from verifier.peierls_cert import extract_location_grouped_graph
    from verify_card import load_contract

    out_dir = Path(out_dir)
    (out_dir / "circuits").mkdir(parents=True, exist_ok=True)
    (out_dir / "witnesses").mkdir(parents=True, exist_ok=True)

    contract = load_contract(contract_name)
    p_c = Fraction(str(contract["p"]))
    out_card = load_json_strict(safe_resolve_inside(output_card_dir, "card.json"), allow_floats=False)

    seam_txt = build_surface_seam_text(output_card_dir)
    (out_dir / "circuits" / "seam.stim").write_text(seam_txt, encoding="utf-8")

    inj_txt = build_surface_peierls_subcircuit(d0, "Z", n_rounds=min(2, d0), is_inj=True)
    mem_txt = build_surface_peierls_subcircuit(d_body, "Z", n_rounds=max(1, d_body // 2), is_inj=False)
    (out_dir / "circuits" / "inj0.stim").write_text(inj_txt, encoding="utf-8")
    (out_dir / "circuits" / "mem1.stim").write_text(mem_txt, encoding="utf-8")

    p_inj = parse_card_circuit(inj_txt, contract, is_inj=True)
    _, noisy_inj = build_noisy_and_noiseless_ops(p_inj, p_c, is_inj=True)
    mg_inj = extract_location_grouped_graph(noisy_inj, p_inj.nq, p_inj.dets, p_inj.obs, sector="Z")
    w_inj, _ = solve_peierls_cw_witness(mg_inj, comp_root=comp_root)
    dump_json_strict(w_inj, out_dir / "witnesses" / "inj0_z.json")

    p_mem = parse_card_circuit(mem_txt, contract)
    _, noisy_mem = build_noisy_and_noiseless_ops(p_mem, p_c)
    mg_mem = extract_location_grouped_graph(noisy_mem, p_mem.nq, p_mem.dets, p_mem.obs, sector="Z")
    w_mem, _ = solve_peierls_cw_witness(mg_mem, comp_root=comp_root)
    dump_json_strict(w_mem, out_dir / "witnesses" / "mem1_z.json")

    # Footprint & duration specs strictly computed from subcircuit footprints & durations
    n_s1_patches = 16 if method == "rm15_exact" else 9
    clif1 = clif_windows_stage1 if clif_windows_stage1 is not None else (6 if method == "rm15_exact" else 4)
    s1_fp = n_s1_patches * len(p_mem.body_qubits)
    dur_terms = [{"subcircuit": "inj0", "count": 1}, {"subcircuit": "mem1", "count": 1}]
    tot_dur = int(p_inj.instance_ticks) + int(p_mem.instance_ticks)

    stages: List[Dict[str, Any]] = [{
        "id": "S1",
        "input_stage": "INJ",
        "distillation": {"method": method},
        "clifford_terms": [
            {"subcircuit": "mem1", "count": clif1},
            {"kind": "inj_exhaustion", "count": 15 if method == "rm15_exact" else 8},
        ],
    }]
    final_method = method
    fp_groups = [[{"subcircuit": "mem1", "count": n_s1_patches}]]
    if stage2_method:
        in_copies = 8 if stage2_method == "ccz8_exact" else 15
        clif2 = stage2_clif_windows if stage2_clif_windows is not None else 4
        s2_patches = 9 if stage2_method == "ccz8_exact" else 16
        stages.append({
            "id": "S2",
            "input_stage": "S1",
            "input_copies": in_copies,
            "distillation": {"method": stage2_method},
            "clifford_terms": [{"subcircuit": "mem1", "count": clif2}],
        })
        fp_groups.append([{"subcircuit": "mem1", "count": s2_patches}])
        dur_terms.append({"subcircuit": "mem1", "count": 1})
        tot_dur += int(p_mem.instance_ticks)
        final_method = stage2_method

    peak_fp = max(
        sum((len(p_mem.body_qubits) * g["count"] for g in grp))
        for grp in fp_groups
    ) + r_inj * len(p_inj.body_qubits)
    fp_groups_with_inj = [grp + [{"subcircuit": "inj0", "count": r_inj}] for grp in fp_groups]

    state_type = "CCZ" if final_method == "ccz8_exact" else "T"
    width = 3 if state_type == "CCZ" else 1
    card: Dict[str, Any] = {
        "schema_version": "uhr-ftqc-factory-card-v1",
        "card_id": card_id,
        "family": "surface",
        "contract": contract_name,
        "evidence_tier": "analytical_peierls",
        "board_eligibility": list(board_elig),
        "footprint_qubits": peak_fp,
        "duration_ticks": tot_dur,
        "output_card": {
            "card_id": out_card["card_id"],
            "card_digest": out_card["card_digest"],
            "output_slots": [0] if int(out_card["block"]["k"]) == 1 else list(range(min(width, int(out_card["block"]["k"])))),
            "seam_circuits": ["circuits/seam.stim"],
        },
        "output_state": {
            "state_type": state_type,
            "width": width,
            "m_F": 1,
            "output_patches_per_state": width,
            "twirl": "M_T=S*X",
            "correlation_mode": "INDEPENDENT_SINGLE",
        },
        "certified_error": {"p_acc_lo": "0.5", "eps_out_upper": "0.1", "alpha": "0"},
        "certificate": {
            "peierls_subcircuits": {
                "inj0": {
                    "circuit_path": "circuits/inj0.stim",
                    "witness_path": "witnesses/inj0_z.json",
                    "is_inj": True,
                    "sector": "Z",
                },
                "mem1": {
                    "circuit_path": "circuits/mem1.stim",
                    "witness_path": "witnesses/mem1_z.json",
                    "sector": "Z",
                },
            },
            "injection": {"id": "INJ", "subcircuit": "inj0", "r_inj": r_inj},
            "stages": stages,
            "footprint_spec": {"groups": fp_groups_with_inj},
            "duration_spec": {"terms": dur_terms},
        },
    }
    return _finalize_factory_card(out_dir, card, output_card_dir, comp_root=comp_root)


def export_exact_dm_factory_card(
    out_dir: Path,
    output_card_dir: Path,
    *,
    card_id: str,
    dm_circuit_text: str,
    target_state: str = "T",
    output_qubits: Sequence[int] = (0,),
    postselect_outcomes: Optional[Dict[int, int]] = None,
    contract_name: str = "grid",
    family: str = "surface",
    board_elig: Sequence[str] = ("measured", "anchored"),
    peierls_subcircuits: Optional[Dict[str, Tuple[str, Dict[str, Any], bool, str]]] = None,
    seam_peierls_terms: Optional[Sequence[Dict[str, Any]]] = None,
    comp_root: Optional[Path] = None,
) -> Path:
    """Export an `analytical_exact_dm` Factory Price Card (zero MC, exact Q(omega_8) DM, alpha='0')."""
    _require_comp_verifier(comp_root)
    from verifier.factory_card import _parse_dm_circuit
    from verifier.io_utils import dump_json_strict, load_json_strict, safe_resolve_inside
    from verify_card import load_contract

    out_dir = Path(out_dir)
    (out_dir / "circuits").mkdir(parents=True, exist_ok=True)
    (out_dir / "witnesses").mkdir(parents=True, exist_ok=True)

    contract = load_contract(contract_name)
    out_card = load_json_strict(safe_resolve_inside(output_card_dir, "card.json"), allow_floats=False)

    (out_dir / "circuits" / "seam.stim").write_text(build_surface_seam_text(output_card_dir), encoding="utf-8")
    (out_dir / "circuits" / "dm_prep.stim").write_text(dm_circuit_text, encoding="utf-8")
    body_qs, _coords, dm_ticks, dm_errs = _parse_dm_circuit(dm_circuit_text, contract)
    if dm_errs:
        raise ValueError(f"DM circuit invalid for contract {contract_name!r}: {dm_errs}")

    dm_wit: Dict[str, Any] = {
        "target_state": target_state,
        "output_qubits": [int(q) for q in output_qubits],
    }
    if postselect_outcomes:
        dm_wit["postselect_outcomes"] = {str(int(k)): int(v) for k, v in postselect_outcomes.items()}
    dump_json_strict(dm_wit, out_dir / "witnesses" / "dm.json")

    cert: Dict[str, Any] = {
        "dm_circuit_path": "circuits/dm_prep.stim",
        "dm_witness_path": "witnesses/dm.json",
    }
    if peierls_subcircuits:
        ps_dict: Dict[str, Any] = {}
        for sid, (ctext, wobj, is_inj, sec) in peierls_subcircuits.items():
            c_rel = f"circuits/{sid}.stim"
            w_rel = f"witnesses/{sid}.json"
            (out_dir / c_rel).write_text(ctext, encoding="utf-8")
            dump_json_strict(wobj, out_dir / w_rel)
            ps_dict[sid] = {"circuit_path": c_rel, "witness_path": w_rel, "is_inj": bool(is_inj), "sector": sec}
        cert["peierls_subcircuits"] = ps_dict
    if seam_peierls_terms:
        cert["seam_peierls_terms"] = list(seam_peierls_terms)

    w = len(output_qubits)
    card: Dict[str, Any] = {
        "schema_version": "uhr-ftqc-factory-card-v1",
        "card_id": card_id,
        "family": family,
        "contract": contract_name,
        "evidence_tier": "analytical_exact_dm",
        "board_eligibility": list(board_elig),
        "footprint_qubits": len(body_qs),
        "duration_ticks": len(dm_ticks),
        "output_card": {
            "card_id": out_card["card_id"],
            "card_digest": out_card["card_digest"],
            "output_slots": [0] if int(out_card["block"]["k"]) == 1 else list(range(min(w, int(out_card["block"]["k"])))),
            "seam_circuits": ["circuits/seam.stim"],
        },
        "output_state": {
            "state_type": target_state,
            "width": w,
            "m_F": 1,
            "output_patches_per_state": w,
            "twirl": "M_T=S*X",
            "correlation_mode": "INDEPENDENT_SINGLE",
        },
        "certified_error": {"p_acc_lo": "0.5", "eps_out_upper": "0.1", "alpha": "0"},
        "certificate": cert,
    }
    return _finalize_factory_card(out_dir, card, output_card_dir, comp_root=comp_root)


def export_composed_factory_card(
    out_dir: Path,
    output_card_dir: Path,
    ref_card_dirs: Dict[str, Path],
    *,
    card_id: str,
    contract_name: str,
    family: str,
    board_elig: Sequence[str],
    stages: Sequence[Dict[str, Any]],
    footprint_spec: Dict[str, Any],
    duration_spec: Dict[str, Any],
    injection_card: Optional[str] = None,
    r_inj: Optional[int] = None,
    peierls_subcircuits: Optional[Dict[str, Tuple[str, Dict[str, Any], bool, str]]] = None,
    injection_cfg: Optional[Dict[str, Any]] = None,
    state_type: str = "T",
    width: int = 1,
    m_F: int = 1,
    correlation_mode: str = "INDEPENDENT_SINGLE",
    comp_root: Optional[Path] = None,
) -> Path:
    """Export a `composed_cards` Factory Price Card over already-certified Price Cards."""
    _require_comp_verifier(comp_root)
    from verifier.io_utils import dump_json_strict, load_json_strict, safe_resolve_inside

    out_dir = Path(out_dir)
    (out_dir / "circuits").mkdir(parents=True, exist_ok=True)
    out_card = load_json_strict(safe_resolve_inside(output_card_dir, "card.json"), allow_floats=False)
    (out_dir / "circuits" / "seam.stim").write_text(build_surface_seam_text(output_card_dir), encoding="utf-8")

    ref_spec: Dict[str, Dict[str, str]] = {}
    prim_tables: Dict[str, Dict[str, Any]] = {}
    stat_digests: set[str] = set()
    for lbl, rdir in ref_card_dirs.items():
        rc = load_json_strict(safe_resolve_inside(rdir, "card.json"), allow_floats=False)
        ref_spec[lbl] = {"card_id": rc["card_id"], "card_digest": rc["card_digest"]}
        prim_tables[lbl] = {p["primitive"]: p for p in rc["primitives"]}
        stat_digests.add(str(rc["card_digest"]))

    cert: Dict[str, Any] = {"referenced_cards": ref_spec, "stages": list(stages)}
    if injection_card is not None:
        cert["injection_card"] = injection_card
    if r_inj is not None:
        cert["r_inj"] = int(r_inj)
    if injection_cfg is not None:
        cert["injection"] = dict(injection_cfg)
    if peierls_subcircuits:
        (out_dir / "witnesses").mkdir(parents=True, exist_ok=True)
        ps_dict: Dict[str, Any] = {}
        peierls_fps: Dict[str, int] = {}
        for sid, (ctext, wobj, is_inj, sec) in peierls_subcircuits.items():
            c_rel = f"circuits/{sid}.stim"
            w_rel = f"witnesses/{sid}.json"
            (out_dir / c_rel).write_text(ctext, encoding="utf-8")
            dump_json_strict(wobj, out_dir / w_rel)
            ps_dict[sid] = {"circuit_path": c_rel, "witness_path": w_rel, "is_inj": bool(is_inj), "sector": sec}
        cert["peierls_subcircuits"] = ps_dict
    cert["footprint_spec"] = footprint_spec
    cert["duration_spec"] = duration_spec

    def _eval_fp_terms(terms: Sequence[Dict[str, Any]]) -> int:
        tot = 0
        for ft in terms:
            if "card" in ft:
                tot += int(ft["count"]) * int(prim_tables[str(ft["card"])][str(ft.get("primitive", "MEM"))]["footprint_qubits"])
            else:
                tot += int(ft["qubits"])
        return tot

    if "groups" in footprint_spec:
        fp_qubits = max((_eval_fp_terms(g) for g in footprint_spec["groups"]), default=0)
    else:
        fp_qubits = _eval_fp_terms(footprint_spec.get("terms") or [])

    dur_ticks = 0
    for dt in duration_spec.get("terms") or []:
        if "card" in dt:
            dur_ticks += int(dt["count"]) * int(prim_tables[str(dt["card"])][str(dt.get("primitive", "MEM"))]["duration_ticks"])
        else:
            dur_ticks += int(dt["ticks"])

    alpha_str = str(Decimal(len(stat_digests)) * Decimal("0.001"))
    card: Dict[str, Any] = {
        "schema_version": "uhr-ftqc-factory-card-v1",
        "card_id": card_id,
        "family": family,
        "contract": contract_name,
        "evidence_tier": "composed_cards",
        "board_eligibility": list(board_elig),
        "footprint_qubits": fp_qubits,
        "duration_ticks": dur_ticks,
        "output_card": {
            "card_id": out_card["card_id"],
            "card_digest": out_card["card_digest"],
            "output_slots": [0] if int(out_card["block"]["k"]) == 1 else list(range(min(width, int(out_card["block"]["k"])))),
            "seam_circuits": ["circuits/seam.stim"],
        },
        "output_state": {
            "state_type": state_type,
            "width": width,
            "m_F": m_F,
            "output_patches_per_state": width,
            "twirl": "M_T=S*X",
            "correlation_mode": correlation_mode,
        },
        "certified_error": {"p_acc_lo": "0.5", "eps_out_upper": "0.1", "alpha": alpha_str},
        "certificate": cert,
    }
    return _finalize_factory_card(
        out_dir, card, output_card_dir, referenced_card_dirs=ref_card_dirs, comp_root=comp_root
    )
