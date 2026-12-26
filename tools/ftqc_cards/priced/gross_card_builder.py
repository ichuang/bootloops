"""[[144,12,12]] bivariate bicycle gross code Price Card builder (seq & interleaved on free)."""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

L_ = 12
M_ = 6
NH = L_ * M_
A_MONOMIALS = ((3, 0), (0, 1), (0, 2))
B_MONOMIALS = ((0, 3), (1, 0), (2, 0))


def _cell(i: int, j: int) -> int:
    return (i % L_) * M_ + (j % M_)


def _mono(a: int, b: int) -> List[int]:
    return [_cell(i + a, j + b) for i in range(L_) for j in range(M_)]


def _bits(v: int) -> List[int]:
    return [i for i in range(v.bit_length()) if (v >> i) & 1]


def _gf2_rank(rows: Sequence[int]) -> int:
    piv: Dict[int, int] = {}
    for v in rows:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return len(piv)


def _gf2_kernel(rows: Sequence[int], n: int) -> List[int]:
    b = [1 << i for i in range(n)]
    for row in rows:
        odd = [x for x in b if (x & row).bit_count() & 1]
        even = [x for x in b if not ((x & row).bit_count() & 1)]
        if odd:
            f = odd[0]
            b = even + [f ^ g for g in odd[1:]]
    return b


def _symplectic_logical_pairs() -> Tuple[List[int], List[int], List[int], List[int]]:
    a_terms = [_mono(*t) for t in A_MONOMIALS]
    b_terms = [_mono(*t) for t in B_MONOMIALS]
    inv = lambda pm: {v: k for k, v in enumerate(pm)}
    hx, hz = [], []
    for i in range(NH):
        rx = 0
        for pm in a_terms:
            rx |= 1 << pm[i]
        for pm in b_terms:
            rx |= 1 << (NH + pm[i])
        hx.append(rx)
    for i in range(NH):
        rz = 0
        for pm in b_terms:
            rz |= 1 << inv(pm)[i]
        for pm in a_terms:
            rz |= 1 << (NH + inv(pm)[i])
        hz.append(rz)

    def _independent(h_comm: Sequence[int], h_stab: Sequence[int]) -> List[int]:
        ker = _gf2_kernel(h_comm, 144)
        out = []
        base = _gf2_rank(h_stab)
        cur = list(h_stab)
        for v in ker:
            if _gf2_rank(cur + [v]) > base + len(out):
                out.append(v)
                cur.append(v)
        return out

    lz = _independent(hx, hz)
    lx = _independent(hz, hx)
    pairs_x, pairs_z = [], []
    rem_x, rem_z = list(lx), list(lz)
    for _ in range(12):
        px = rem_x.pop(0)
        idx = next(i for i, z in enumerate(rem_z) if (px & z).bit_count() & 1)
        pz = rem_z.pop(idx)
        for j in range(len(rem_x)):
            if (rem_x[j] & pz).bit_count() & 1:
                rem_x[j] ^= px
        for j in range(len(rem_z)):
            if (px & rem_z[j]).bit_count() & 1:
                rem_z[j] ^= pz
        pairs_x.append(px)
        pairs_z.append(pz)
    return hx, hz, pairs_x, pairs_z


def build_gross_circuit(
    *,
    basis: str = "Z",
    schedule: str = "interleaved",
    is_io: bool = False,
    r_in: int = 12,
    d_win: int = 12,
    r_out: int = 12,
    slot_table: Optional[Dict[str, Sequence[int]]] = None,
) -> str:
    """Build [[144,12,12]] MEM or IO circuit with Bravyi 9-tick interleaved or 14-tick seq cycle."""
    hx, hz, pairs_x, pairs_z = _symplectic_logical_pairs()
    xa = list(range(144, 216))
    za = list(range(216, 288))
    refs = list(range(288, 300))

    lines = ["#!REF_QUBITS " + " ".join(map(str, refs)), "ZONE_ENCODE"]
    if basis == "Z":
        lines.append("R " + " ".join(map(str, range(144))) + " " + " ".join(map(str, refs)))
        lines.append("H " + " ".join(map(str, refs)))
        for k in range(12):
            lines.append("CX " + " ".join(f"{refs[k]} {q}" for q in _bits(pairs_x[k])))
    else:
        lines.append("RX " + " ".join(map(str, range(144))))
        lines.append("R " + " ".join(map(str, refs)))
        lines.append("H " + " ".join(map(str, refs)))
        for k in range(12):
            lines.append("CX " + " ".join(f"{q} {refs[k]}" for q in _bits(pairs_z[k])))
    lines.append("ZONE_BODY")

    if slot_table is not None:
        if schedule != "interleaved":
            raise ValueError("slot_table requires the interleaved schedule")
        from ftqc_cards.uhr.schedules import schedule_bb_9tick
        built = schedule_bb_9tick(L_, M_, ["x3", "y1", "y2"], ["y3", "x1", "x2"], slot_table=slot_table)
        # Match the published serialization: for each label emit X then Z.
        layers = []
        for layer in built["round_layers"]:
            def order(op):
                _, control, target = op
                return (control - 144, 0) if 144 <= control < 216 else (target - 216, 1)
            layers.append([q for _, c, t in sorted(layer, key=order) for q in (c, t)])
    elif schedule == "interleaved":
        x_order = [None, (0, A_MONOMIALS[1]), (1, B_MONOMIALS[1]), (1, B_MONOMIALS[0]), (1, B_MONOMIALS[2]), (0, A_MONOMIALS[0]), (0, A_MONOMIALS[2])]
        z_order = [(1, A_MONOMIALS[0]), (1, A_MONOMIALS[2]), (0, B_MONOMIALS[0]), (0, B_MONOMIALS[1]), (0, B_MONOMIALS[2]), (1, A_MONOMIALS[1]), None]
        layers = []
        for xt, zt in zip(x_order, z_order):
            cx: List[int] = []
            for lab in range(NH):
                i, k = divmod(lab, M_)
                if xt:
                    half, (u, v) = xt
                    cx.extend([xa[lab], NH * half + _cell(i + u, k + v)])
                if zt:
                    half, (u, v) = zt
                    cx.extend([NH * half + _cell(i - u, k - v), za[lab]])
            layers.append(cx)
    elif schedule == "seq":
        a_terms = [_mono(*t) for t in A_MONOMIALS]
        b_terms = [_mono(*t) for t in B_MONOMIALS]
        inv = lambda pm: {v: k for k, v in enumerate(pm)}
        xl = [[x for i in range(NH) for x in (xa[i], pm[i])] for pm in a_terms] + \
             [[x for i in range(NH) for x in (xa[i], NH + pm[i])] for pm in b_terms]
        zl = [[x for i in range(NH) for x in (inv(pm)[i], za[i])] for pm in b_terms] + \
             [[x for i in range(NH) for x in (NH + inv(pm)[i], za[i])] for pm in a_terms]
        layers = xl + zl
    else:
        raise ValueError(f"Unsupported schedule {schedule!r}")

    inst_rnds = 1 if is_io else d_win
    total_rounds = r_in + inst_rnds + r_out
    nm = 0
    hist = []
    for t in range(total_rounds):
        if t == r_in:
            lines.append("INSTANCE_START")
        lines.append("RX " + " ".join(map(str, xa)))
        lines.append("R " + " ".join(map(str, za)))
        lines.append("TICK")
        for cx in layers:
            lines.append("CX " + " ".join(map(str, cx)))
            lines.append("TICK")
        lines.append("MX " + " ".join(map(str, xa)))
        lines.append("M " + " ".join(map(str, za)))
        lines.append("TICK")
        if t == r_in + inst_rnds - 1:
            lines.append("INSTANCE_END")
        hx_idx = {xa[i]: nm + i for i in range(NH)}
        hz_idx = {za[i]: nm + NH + i for i in range(NH)}
        nm += 2 * NH
        hist.append((hx_idx, hz_idx))

    lines.append("ZONE_READOUT")
    if basis == "Z":
        lines.append("M " + " ".join(map(str, range(144))) + " " + " ".join(map(str, refs)))
    else:
        lines.append("MX " + " ".join(map(str, range(144))) + " " + " ".join(map(str, refs)))
    fin = {q: nm + q for q in range(144)}
    ref_fin = {k: nm + 144 + k for k in range(12)}
    nm += 156

    first_idx, sec_idx = (1, 0) if basis == "Z" else (0, 1)
    first_anc, sec_anc = (za, xa) if basis == "Z" else (xa, za)
    for t in range(total_rounds):
        for a in first_anc:
            if t == 0:
                lines.append(f"DETECTOR rec[{hist[t][first_idx][a] - nm}]")
            else:
                lines.append(f"DETECTOR rec[{hist[t][first_idx][a] - nm}] rec[{hist[t - 1][first_idx][a] - nm}]")
        if t > 0:
            for a in sec_anc:
                lines.append(f"DETECTOR rec[{hist[t][sec_idx][a] - nm}] rec[{hist[t - 1][sec_idx][a] - nm}]")
    hs = hz if basis == "Z" else hx
    for i, a in enumerate(first_anc):
        recs = [hist[-1][first_idx][a]] + [fin[q] for q in _bits(hs[i])]
        lines.append("DETECTOR " + " ".join(f"rec[{r - nm}]" for r in recs))
    lg = pairs_z if basis == "Z" else pairs_x
    for k in range(12):
        recs = [fin[q] for q in _bits(lg[k])] + [ref_fin[k]]
        lines.append(f"OBSERVABLE_INCLUDE({k}) " + " ".join(f"rec[{r - nm}]" for r in recs))
    return "\n".join(lines) + "\n"


def _competition_root(repo_root):
    """The competition checkout: the argument, else $UHR_COMPETITION_ROOT, else a sibling of this repository."""
    if repo_root is not None:
        return Path(repo_root)
    import os
    env = os.environ.get("UHR_COMPETITION_ROOT")
    cand = Path(env) if env else Path(__file__).resolve().parents[4] / "uhr_ftqc_arithmetic_competition"
    if not (cand / "verify_card.py").is_file():
        raise FileNotFoundError(
            f"competition checkout not found at {cand}: pass repo_root or set UHR_COMPETITION_ROOT")
    return cand


def export_gross_card(
    out_dir: Path,
    *,
    contract: str = "free",
    schedule: str = "interleaved",
    tier: str = "measured",
    repo_root: Optional[Path] = None,
    cpp_source: Optional[Path] = None,
    card_id: str | None = None,
    target_shots: int = 2_000,
    anchor_shots: int = 500,
    anchors: Sequence[str] | None = None,
    slot_table: Optional[Dict[str, Sequence[int]]] = None,
) -> Path:
    """Export Season-0 [[144,12,12]] gross-code memory benchmark card (free contract, MEM + IO)."""
    repo_root = _competition_root(repo_root)
    if cpp_source is None:
        cpp_source = repo_root / "cards" / "gross_144_12_12_seq_free_anchored" / "decoders" / "bposd_decoder.cpp"
    import sys
    if str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))
    from verifier.card_parser import parse_card_circuit
    from verifier.io_utils import dump_json_strict
    from verify_card import compute_card_digest, load_contract
    from .decoder_launcher import write_cpp_decoder_bundle

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    circ_dir = out_dir / "circuits"
    circ_dir.mkdir(parents=True, exist_ok=True)

    contract_obj = load_contract(contract)
    dec_cfg = write_cpp_decoder_bundle(out_dir, cpp_source, kind="bposd")
    anchors_list = [str(a) for a in anchors] if anchors else ["0.01", "0.005", "0.002"]

    def _ref_str(ch: str, k: int) -> str:
        return "".join(ch if j == k else "I" for j in range(12))

    ref_z = [_ref_str("Z", k) for k in range(12)]
    ref_x = [_ref_str("X", k) for k in range(12)]

    specs = {
        "mem_z": ("Z", build_gross_circuit(basis="Z", schedule=schedule, is_io=False, slot_table=slot_table), ref_z),
        "mem_x": ("X", build_gross_circuit(basis="X", schedule=schedule, is_io=False, slot_table=slot_table), ref_x),
        "io_z": ("Z", build_gross_circuit(basis="Z", schedule=schedule, is_io=True, slot_table=slot_table), ref_z),
        "io_x": ("X", build_gross_circuit(basis="X", schedule=schedule, is_io=True, slot_table=slot_table), ref_x),
    }
    parsed_meta = {}
    for cid, (basis, txt, ref_ps) in specs.items():
        (circ_dir / f"{cid}.stim").write_text(txt, encoding="utf-8")
        pc = parse_card_circuit(txt, contract_obj, is_inj=False)
        ctx = {
            "context_id": cid,
            "basis": basis,
            "circuit_path": f"circuits/{cid}.stim",
            "r_in_rounds": 12,
            "r_out_rounds": 12,
            "k_logical": 12,
            "n_data_out": 144,
            "expected_readout_stab_rank": 66,
            "expected_ref_paulis": ref_ps,
            "noiseless_obs_pred": [0] * 12,
            "target_shots": target_shots,
        }
        if tier == "anchored":
            ctx["anchor_shots"] = anchor_shots
        parsed_meta[cid] = (len(pc.body_qubits), pc.instance_ticks, ctx)

    def _mk_prim(pname: str, cids: Sequence[str]) -> Dict[str, object]:
        fps = {parsed_meta[c][0] for c in cids}
        durs = {parsed_meta[c][1] for c in cids}
        assert len(fps) == 1 and len(durs) == 1, (pname, fps, durs)
        ent: Dict[str, object] = {
            "primitive": pname,
            "n_inst": 1,
            "footprint_qubits": next(iter(fps)),
            "duration_ticks": next(iter(durs)),
            "evidence_tier": tier,
            "contexts": [parsed_meta[c][2] for c in cids],
        }
        if tier == "anchored":
            ent["anchors"] = list(anchors_list)
            ent["certified_error"] = {"anchored_upper": "0.5", "gamma_used": "1", "witness_weight": 12}
        else:
            ent["certified_error"] = {"measured_upper": "0.5"}
        return ent

    card = {
        "schema_version": "uhr-ftqc-card-v1",
        "card_id": card_id or f"gross_144_12_12_{schedule}_{contract}_{tier}",
        "contract": contract,
        "family": "bivariate_bicycle",
        "d_window": 12,
        "block": {
            "k": 12,
            "n_physical": 144,
            "module_permanently_attached": False,
            "module_footprint_qubits": 0,
        },
        "decoder": dec_cfg,
        "primitives": [
            _mk_prim("MEM", ["mem_z", "mem_x"]),
            _mk_prim("IO", ["io_z", "io_x"]),
        ],
    }
    card["card_digest"] = compute_card_digest(out_dir, card)
    dump_json_strict(card, out_dir / "card.json")
    return out_dir
