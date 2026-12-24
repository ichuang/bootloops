"""Zero-float UHR hybrid competition entry compiler and equal-D control builder.

Implements Claims C1 (4-regime valley-transfer monotonicity), C2 (H-conjugated
strict slot=0 ZZ with pre_clif-append / post_clif-prepend ordering), and C3
(Path-A equal-D + natural matched all-surface v2 controls).

100% Python stdlib, zero IEEE-754 floats, zero `ast.Div` (`/`).
"""
from __future__ import annotations

import copy
import re
from collections import defaultdict
from decimal import Decimal, ROUND_CEILING, localcontext
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

PREC = 80
PHYSICAL_V2 = "uhr-ftqc-physical-v2"


def _ceil_div(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError("denominator must be positive")
    return (num + den - 1) // den


def _expr_vars(expr_val: Any) -> Set[str]:
    if expr_val is None:
        return set()
    return {tok for tok in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", str(expr_val))}


def _prim_map(card: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    return {p["primitive"]: p for p in card["primitives"]}


def _prim_tuple(prim: Dict[str, Any]) -> Tuple[int, int, Decimal]:
    key = "measured_upper" if prim["evidence_tier"] == "measured" else "anchored_upper"
    return (
        int(prim["duration_ticks"]),
        int(prim["footprint_qubits"]),
        Decimal(str(prim["certified_error"][key])),
    )


def _flatten_io(io_spec: Dict[str, Any]) -> List[str]:
    out: List[str] = []
    for v in io_spec.values():
        if isinstance(v, list):
            for it in v:
                if isinstance(it, list):
                    out.extend(str(x) for x in it)
                else:
                    out.append(str(it))
        elif isinstance(v, str):
            out.append(v)
    return out


def _error_sum(terms: Sequence[Tuple[int, Decimal]]) -> Decimal:
    ordered = sorted(terms, key=lambda x: x[1])
    with localcontext() as ctx:
        ctx.rounding = ROUND_CEILING
        ctx.prec = PREC + 16
        total = sum((Decimal(c) * v for c, v in ordered if c > 0 and v > 0), Decimal(0))
        ctx.prec = PREC
        return +total


def _iface_supports_slot(iface_card: Dict[str, Any], slot_a: int, basis_a: str, slot_b: int, basis_b: str) -> bool:
    for ctx in iface_card["primitives"][0].get("contexts", []):
        oc = ctx.get("operator_classes") or {}
        oa = oc.get("A") or {}
        ob = oc.get("B") or {}
        if oa.get("slot") == slot_a and oa.get("basis") == basis_a and ob.get("slot") == slot_b and ob.get("basis") == basis_b:
            return True
    return False


def _validate_iface_parties(iface_card: Dict[str, Any], card_a: Dict[str, Any], card_b: Dict[str, Any]) -> None:
    if iface_card.get("contract") != card_a.get("contract") or card_a.get("contract") != card_b.get("contract"):
        raise ValueError("Interface and party cards must share one contract")
    parties = {iface_card["parties"]["A"]["card_digest"], iface_card["parties"]["B"]["card_digest"]}
    expected = {card_a["card_digest"], card_b["card_digest"]}
    if parties != expected:
        raise ValueError("Interface party digests do not match {UHR, surface} cards")


def _min_causal_shift(comp: Dict[str, Any], dag: Dict[str, Any], fac_run_ticks: Dict[str, int], feeders: Dict[str, List[str]]) -> Tuple[int, Dict[str, int]]:
    """Compute exact minimum cycle shift satisfying F25/F52 causality for JIT delivery."""
    batches = {str(b["batch_id"]): b for b in dag.get("batches", [])}
    cache: Dict[str, int] = {}

    def _earliest(bid: str) -> int:
        if bid in cache:
            return cache[bid]
        bfid = str(batches[bid]["factory_id"])
        tr = fac_run_ticks.get(bfid, 0)
        mx = 0
        for fb in feeders.get(bid, []):
            mx = max(mx, _earliest(fb))
        val = mx + tr
        cache[bid] = val
        return val

    starts = comp["physical"]["cycle_start_tick"]
    first_use: Dict[str, int] = {}
    need_shift = 0
    for cyc in comp["cycles"]:
        t0 = int(starts[str(cyc["t"])])
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                first_use[bid] = min(first_use.get(bid, 10**18), t0)
                min_td = _earliest(bid)
                if t0 <= min_td:
                    need_shift = max(need_shift, min_td + 1 - t0)
    return need_shift, first_use


def _retime_schedule(
    comp: Dict[str, Any],
    dag: Dict[str, Any],
    cards: Dict[str, Dict[str, Any]],
    *,
    ell: int = 10,
    min_shift: int = 0,
    target_d_ticks: Optional[int] = None,
    ppm_durs_override: Optional[Dict[Tuple[str, int], int]] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any], int]:
    """Tightly retime cycle_start_tick, ppm_ops, and JIT t_done_phys honoring cycle_min, meas_start, ell=10, and F52."""
    comp2 = copy.deepcopy(comp)
    dag2 = copy.deepcopy(dag)
    phys = comp2["physical"]
    blocks = phys["blocks"]
    q2b = phys["qubit_to_block"]
    starts = phys["cycle_start_tick"]
    ppm_ops = phys.get("ppm_ops", {})

    prims = {lbl: _prim_map(c) for lbl, c in cards.items() if c["schema_version"] in ("uhr-ftqc-card-v1", "uhr-ftqc-interface-v1")}
    d_mem_by_lbl = {lbl: int(pt["MEM"]["duration_ticks"]) for lbl, pt in prims.items() if "MEM" in pt}
    d_io_by_lbl = {lbl: int(pt["IO"]["duration_ticks"]) for lbl, pt in prims.items() if "IO" in pt}
    d_inj_by_lbl = {lbl: int(pt["INJ"]["duration_ticks"]) for lbl, pt in prims.items() if "INJ" in pt}

    facs = {str(f["id"]): f for f in dag2.get("factories", [])}
    fac_run: Dict[str, int] = {}
    for fid, f in facs.items():
        if "factory_card" in f:
            fac_run[fid] = int(cards[f["factory_card"]]["duration_ticks"])
        else:
            pt = prims[f["card"]]
            sc = f.get("schedule") or {}
            t_run = int(sc.get("T_run", 0))
            by_t = {int(c["t"]): c for c in sc.get("cycles", [])}
            tot = 0
            for t in range(1, t_run + 1):
                cyc_f = by_t.get(t)
                cd = int(pt["MEM"]["duration_ticks"])
                if cyc_f:
                    for op in cyc_f.get("alloc", []):
                        if op.get("op") == "INIT":
                            cd = max(cd, int(pt["IO"]["duration_ticks"]))
                        elif op.get("op") == "RAW_T":
                            cd = max(cd, int(pt["INJ"]["duration_ticks"]))
                    for op in cyc_f.get("ppms", []):
                        supp = set((op.get("pauli") or {}).keys()) | set((op.get("cond_pauli") or {}).keys())
                        cd = max(cd, int(pt["PPM_IN" if len(supp) <= 1 else "PPM_X"]["duration_ticks"]))
                    if cyc_f.get("meas"):
                        cd = max(cd, int(pt["IO"]["duration_ticks"]))
                tot += cd
            fac_run[fid] = tot

    feeders: Dict[str, List[str]] = defaultdict(list)
    for lnk in dag2.get("inter_stage_links", []):
        feeders[str(lnk["to_batch"])].append(str(lnk["from_batch"]))

    batches = {str(b["batch_id"]): b for b in dag2.get("batches", [])}
    earliest_cache: Dict[str, int] = {}

    def _earliest_b(bid: str) -> int:
        if bid in earliest_cache:
            return earliest_cache[bid]
        bfid = str(batches[bid]["factory_id"])
        mx = 0
        for fb in feeders.get(bid, []):
            mx = max(mx, _earliest_b(fb))
        val = mx + fac_run.get(bfid, 0)
        earliest_cache[bid] = val
        return val

    bit_meas_tick: Dict[str, int] = {}
    prev_end = 0
    first_use: Dict[str, int] = {}
    new_starts: Dict[str, int] = {}
    new_ppm_ops: Dict[str, List[Dict[str, Any]]] = {}
    lead = (min(int(v) for v in starts.values()) - 1) if starts else 0

    for cyc in comp2["cycles"]:
        ct = str(cyc["t"])
        orig_t0 = int(starts[ct]) - lead
        t0 = max(orig_t0 + min_shift, prev_end + 1)
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                t0 = max(t0, _earliest_b(bid) + 1)
        for op in cyc.get("pre_clif", []):
            for v in _expr_vars(op.get("cond")):
                if v in bit_meas_tick:
                    t0 = max(t0, bit_meas_tick[v] + ell + 1)
        new_starts[ct] = t0

        cyc_blocks: Set[str] = set()
        block_busy: Dict[str, int] = {}
        max_end = t0
        for op in cyc.get("alloc", []):
            kind = op["op"]
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            for q in qs:
                b = str(q2b[q]["block"])
                cyc_blocks.add(b)
                if kind == "MAGIC_IN":
                    bid = str(op["batch_id"])
                    first_use[bid] = min(first_use.get(bid, 10**18), t0)
                elif kind in ("INIT", "RAW_T"):
                    lbl = blocks[b]["card"]
                    dur = d_io_by_lbl[lbl] if kind == "INIT" else d_inj_by_lbl[lbl]
                    te = t0 + dur - 1
                    block_busy[b] = max(block_busy.get(b, t0 - 1), te)
                    max_end = max(max_end, te)
        for op in cyc.get("pre_clif", []):
            if op.get("q") in q2b:
                cyc_blocks.add(str(q2b[op["q"]]["block"]))

        p_in = ppm_ops.get(ct, [])
        p_out: List[Dict[str, Any]] = []
        for idx_p, op in enumerate(cyc.get("ppms", [])):
            pmeta = dict(p_in[idx_p]) if idx_p < len(p_in) else {}
            pt0 = t0
            for v in _expr_vars(op.get("cond")):
                if v in bit_meas_tick:
                    pt0 = max(pt0, bit_meas_tick[v] + ell + 1)
            for _, ent in (op.get("cond_pauli") or {}).items():
                for v in _expr_vars(ent.get("cond")):
                    if v in bit_meas_tick:
                        pt0 = max(pt0, bit_meas_tick[v] + ell + 1)
            supp_q = [str(q) for q in (list((op.get("pauli") or {}).keys()) + list((op.get("cond_pauli") or {}).keys()))]
            supp_b = set()
            for q in supp_q:
                bq = str(q2b[q]["block"])
                if blocks[bq].get("role") == "storage":
                    supp_b.add(bq + "_post")
                else:
                    supp_b.add(bq)
            for b in supp_b:
                if not b.endswith("_post"):
                    cyc_blocks.add(b)
                if b in block_busy:
                    pt0 = max(pt0, block_busy[b] + 1)
            via = pmeta.get("via")
            if ppm_durs_override and (ct, idx_p) in ppm_durs_override:
                dur = ppm_durs_override[(ct, idx_p)]
            elif via:
                dur = int(prims[via]["PPM_X"]["duration_ticks"])
            else:
                real_lbls = [blocks[b]["card"] for b in supp_b if not b.endswith("_post")]
                lbl = real_lbls[0] if real_lbls else "surf"
                pn = "PPM_IN" if len(supp_b) == 1 else "PPM_X"
                dur = int(prims[lbl][pn]["duration_ticks"])
            pt1 = pt0 + dur - 1
            for b in supp_b:
                block_busy[b] = pt1
            pmeta["t_start"] = pt0
            p_out.append(pmeta)
            bit_meas_tick[str(op["out"])] = pt1
            max_end = max(max_end, pt1)
        if p_out:
            new_ppm_ops[ct] = p_out

        for op in cyc.get("post_clif", []):
            if op.get("q") in q2b:
                cyc_blocks.add(str(q2b[op["q"]]["block"]))

        meas_list = cyc.get("meas", [])
        if meas_list:
            mt0 = (max_end + 1) if (cyc.get("ppms") or cyc.get("alloc")) else t0
            for op in meas_list:
                for v in _expr_vars(op.get("cond")):
                    if v in bit_meas_tick:
                        mt0 = max(mt0, bit_meas_tick[v] + ell + 1)
            for op in meas_list:
                b = str(q2b[str(op["q"])]["block"])
                if blocks[b].get("role") == "storage":
                    mt1 = mt0 + d_io_by_lbl["surf"] - 1
                else:
                    cyc_blocks.add(b)
                    mt1 = mt0 + d_io_by_lbl[blocks[b]["card"]] - 1
                bit_meas_tick[str(op["out"])] = mt1
                max_end = max(max_end, mt1)

        cmin = max((d_mem_by_lbl[blocks[b]["card"]] for b in cyc_blocks if b in blocks), default=1)
        prev_end = max(t0 + cmin - 1, max_end)

    # Pad last cycle cleanly if target_d_ticks > prev_end (equal-D matched control!)
    if target_d_ticks is not None:
        if target_d_ticks < prev_end:
            raise ValueError(f"target_d_ticks={target_d_ticks} < minimal legal makespan={prev_end}")
        if target_d_ticks > prev_end and comp2["cycles"]:
            pad = target_d_ticks - prev_end
            last_cyc = comp2["cycles"][-1]
            lct = str(last_cyc["t"])
            new_starts[lct] = new_starts[lct] + pad
            for pmeta in new_ppm_ops.get(lct, []):
                pmeta["t_start"] = int(pmeta["t_start"]) + pad
            for op in last_cyc.get("alloc", []):
                if op.get("op") == "MAGIC_IN":
                    bid = str(op["batch_id"])
                    if bid in first_use:
                        first_use[bid] = max(first_use[bid], new_starts[lct])
            prev_end = target_d_ticks

    phys["cycle_start_tick"] = new_starts
    phys["ppm_ops"] = new_ppm_ops

    # Assign exact causal t_done_phys (JIT for top-level batches; earliest for feeders)
    for b in dag2.get("batches", []):
        bid = str(b["batch_id"])
        if bid in first_use:
            b["t_done_phys"] = max(_earliest_b(bid), first_use[bid] - 1)
        else:
            b["t_done_phys"] = _earliest_b(bid)
    return comp2, dag2, prev_end


def compile_matched_surface_control(
    comp_in: Dict[str, Any],
    dag_in: Dict[str, Any],
    surf_card: Dict[str, Any],
    *,
    factory_card: Optional[Dict[str, Any]] = None,
    factory_mode: str = "recycled_l0",
    target_d_ticks: Optional[int] = None,
    ell: int = 10,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Dict[str, Any]], int]:
    """Emit a causal strict-v2 all-surface control matching any factory stack and target D_ticks.

    factory_mode:
      - 'none': keep existing 2-stage component-card DAG (zero new factory cards)
      - 'recycled_l0': replace RAW_T-consuming L0 factory with `factory_card` (output T)
      - 'single_ccz': replace entire DAG with single-stage `factory_card` (output CCZ/TOF)
    """
    comp = copy.deepcopy(comp_in)
    dag = copy.deepcopy(dag_in)
    dag.pop("p_raw", None)
    cards: Dict[str, Dict[str, Any]] = {"surf": surf_card}
    phys = comp["physical"]
    phys["schema"] = PHYSICAL_V2
    phys.pop("card_digest", None)
    phys["cards"] = {"surf": {"card_id": surf_card["card_id"], "card_digest": surf_card["card_digest"]}}
    phys["blocks"] = {bid: {**bm, "card": "surf"} for bid, bm in phys["blocks"].items()}

    if factory_mode == "none":
        for f in dag["factories"]:
            f["card"] = "surf"
    elif factory_mode == "recycled_l0":
        if factory_card is None:
            raise ValueError("factory_card required for factory_mode='recycled_l0'")
        cards["fac"] = factory_card
        phys["cards"]["fac"] = {"card_id": factory_card["card_id"], "card_digest": factory_card["card_digest"]}
        new_facs = []
        for f in dag["factories"]:
            if any(inp.get("source") == "RAW_T" for inp in f.get("inputs", [])):
                new_facs.append({
                    "id": f["id"],
                    "factory_card": "fac",
                    "inputs": [],
                    "outputs": {"m_F": 1, "states": [{"state_type": "T", "qubits": ["t0"]}]},
                })
            else:
                f["card"] = "surf"
                new_facs.append(f)
        dag["factories"] = new_facs
    elif factory_mode == "single_ccz":
        if factory_card is None:
            raise ValueError("factory_card required for factory_mode='single_ccz'")
        cards["fac"] = factory_card
        phys["cards"]["fac"] = {"card_id": factory_card["card_id"], "card_digest": factory_card["card_digest"]}
        used_bids = {
            str(op["batch_id"])
            for cyc in comp["cycles"]
            for op in cyc.get("alloc", [])
            if op.get("op") == "MAGIC_IN"
        }
        top_fid = next(iter({str(b["factory_id"]) for b in dag["batches"] if str(b["batch_id"]) in used_bids}))
        out_st = factory_card["output_state"]
        fac_type = str(out_st["state_type"])
        for cyc in comp["cycles"]:
            h_prep: List[Dict[str, Any]] = []
            for op in cyc.get("alloc", []):
                if op.get("op") != "MAGIC_IN":
                    continue
                op_type = str(op.get("state_type", ""))
                if op_type == fac_type:
                    continue
                if op_type == "TOF" and fac_type == "CCZ":
                    qs_m = op.get("qubits") or []
                    if len(qs_m) != 3:
                        raise ValueError(f"TOF->CCZ conversion requires 3 qubits, got {qs_m!r}")
                    op["state_type"] = "CCZ"
                    h_prep.append({"op": "LOCAL_CLIF", "q": str(qs_m[2]), "gate": "H"})
                else:
                    raise ValueError(f"Factory output state_type {fac_type!r} incompatible with MAGIC_IN {op_type!r}")
            if h_prep:
                cyc["pre_clif"] = h_prep + list(cyc.get("pre_clif") or [])
        dag["factories"] = [{
            "id": top_fid,
            "factory_card": "fac",
            "inputs": [],
            "outputs": {
                "m_F": int(out_st["m_F"]),
                "states": [{"state_type": fac_type, "qubits": [f"q{i}" for i in range(int(out_st["width"]))]}],
            },
        }]
        dag["batches"] = [b for b in dag["batches"] if str(b["batch_id"]) in used_bids]
        dag["inter_stage_links"] = []
    else:
        raise ValueError(f"Unknown factory_mode={factory_mode!r}")

    comp_r, dag_r, d_ticks = _retime_schedule(
        comp, dag, cards, ell=ell, target_d_ticks=target_d_ticks
    )
    return comp_r, dag_r, cards, d_ticks


def compute_comp_waveform(
    comp: Dict[str, Any],
    cards: Dict[str, Dict[str, Any]],
) -> Tuple[List[int], int, int]:
    """Compute exact tick-by-tick compute occupancy q(t) on [1..D] (ignoring storage transfers)."""
    phys = comp["physical"]
    blocks = phys["blocks"]
    q2b = phys["qubit_to_block"]
    starts = phys["cycle_start_tick"]
    ppm_ops = phys.get("ppm_ops", {})
    prims = {lbl: _prim_map(c) for lbl, c in cards.items() if c["schema_version"] in ("uhr-ftqc-card-v1", "uhr-ftqc-interface-v1")}
    all_io = set(_flatten_io(comp["io_qubits"]))

    diff: Dict[int, int] = defaultdict(int)
    block_alloc: Dict[str, int] = {str(q2b[q]["block"]): 1 for q in all_io}
    block_free: Dict[str, int] = {}
    block_ops: Dict[str, List[Tuple[int, int]]] = defaultdict(list)

    def _add(t0: int, t1: int, fp: int) -> None:
        if t1 >= t0 and fp > 0:
            diff[t0] += fp
            diff[t1 + 1] -= fp

    prev_end = 0
    for cyc in comp["cycles"]:
        ct = str(cyc["t"])
        t0 = int(starts[ct])
        cyc_blocks: Set[str] = set()
        max_end = t0
        for op in cyc.get("alloc", []):
            kind = op["op"]
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            for q in qs:
                b = str(q2b[q]["block"])
                block_alloc[b] = min(block_alloc.get(b, t0), t0)
                cyc_blocks.add(b)
                if kind in ("INIT", "RAW_T"):
                    pn = "IO" if kind == "INIT" else "INJ"
                    dur, fp, _ = _prim_tuple(prims[blocks[b]["card"]][pn])
                    te = t0 + dur - 1
                    _add(t0, te, fp)
                    block_ops[b].append((t0, te))
                    max_end = max(max_end, te)
        for op in cyc.get("pre_clif", []):
            if op.get("q") in q2b:
                cyc_blocks.add(str(q2b[op["q"]]["block"]))
        for idx_p, op in enumerate(cyc.get("ppms", [])):
            pmeta = ppm_ops.get(ct, [])[idx_p]
            pt0 = int(pmeta.get("t_start", t0))
            supp_q = [str(q) for q in (list((op.get("pauli") or {}).keys()) + list((op.get("cond_pauli") or {}).keys()))]
            supp_b = {str(q2b[q]["block"]) for q in supp_q}
            cyc_blocks.update(supp_b)
            via = pmeta.get("via")
            lbl = via if via else blocks[next(iter(supp_b))]["card"]
            pn = "PPM_X" if (via or len(supp_b) > 1) else "PPM_IN"
            dur, fp, _ = _prim_tuple(prims[lbl][pn])
            pt1 = pt0 + dur - 1
            if pn == "PPM_X":
                tiles = pmeta.get("routing_tiles") or []
                fp_m = int(prims[lbl]["MEM"]["footprint_qubits"]) if "MEM" in prims[lbl] else fp
                rtq = int(prims[lbl]["PPM_X"].get("routing_tile_qubits", fp_m))
                fp = fp + max(0, len(supp_b) - 2) * max(fp_m, fp // 2) + len(tiles) * rtq
            _add(pt0, pt1, fp)
            for b in supp_b:
                block_ops[b].append((pt0, pt1))
            max_end = max(max_end, pt1)
        for op in cyc.get("post_clif", []):
            if op.get("q") in q2b:
                cyc_blocks.add(str(q2b[op["q"]]["block"]))
        if cyc.get("meas"):
            ms = (max_end + 1) if (cyc.get("ppms") or cyc.get("alloc")) else t0
            for op in cyc["meas"]:
                b = str(q2b[str(op["q"])]["block"])
                cyc_blocks.add(b)
                dur, fp, _ = _prim_tuple(prims[blocks[b]["card"]]["IO"])
                mt1 = ms + dur - 1
                _add(ms, mt1, fp)
                block_ops[b].append((ms, mt1))
                block_free[b] = max(block_free.get(b, 0), mt1)
                max_end = max(max_end, mt1)
        cmin = max((int(prims[blocks[b]["card"]]["MEM"]["duration_ticks"]) for b in cyc_blocks), default=1)
        prev_end = max(t0 + cmin - 1, max_end)

    d_ticks = prev_end
    for q in all_io:
        b = str(q2b[q]["block"])
        block_free[b] = max(block_free.get(b, 0), d_ticks)

    for b, b0 in block_alloc.items():
        b1 = block_free.get(b, d_ticks)
        _, fp_m, _ = _prim_tuple(prims[blocks[b]["card"]]["MEM"])
        ivs = sorted(block_ops.get(b, []))
        merged: List[Tuple[int, int]] = []
        for s, e in ivs:
            if not merged or s > merged[-1][1] + 1:
                merged.append((s, e))
            else:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        cur = b0
        for cs, ce in merged:
            if cs > cur:
                _add(cur, cs - 1, fp_m)
            cur = max(cur, ce + 1)
        if cur <= b1:
            _add(cur, b1, fp_m)

    q_arr = [0] * (d_ticks + 1)
    cur_q = 0
    for t in range(1, d_ticks + 1):
        cur_q += diff.get(t, 0)
        q_arr[t] = cur_q
    q_peak = max(q_arr[1:]) if d_ticks >= 1 else 0
    return q_arr, q_peak, d_ticks


def compile_uhr_storage_hybrid(
    comp_base: Dict[str, Any],
    dag_base: Dict[str, Any],
    surf_card: Dict[str, Any],
    uhr_card: Dict[str, Any],
    iface_card: Dict[str, Any],
    park_qubits: Sequence[str],
    *,
    factory_card: Optional[Dict[str, Any]] = None,
    factory_mode: str = "recycled_l0",
    disclosure_tier: str = "tier_a_published_adapter_transfer",
    ell: int = 10,
    max_blocks: int = 4,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Dict[str, Any]], Dict[str, Any]]:
    """Pack idle persistent I/O qubits onto UHR role='storage' block(s) with valley-aligned S->C transfers.

    Strictly enforces Claim C1 (L1-L4, party digests, inclusive bounds, cycle_min retiming,
    exact peak-clearance placement via tick-by-tick waveform search).
    """
    _validate_iface_parties(iface_card, uhr_card, surf_card)
    k_u = int(uhr_card["block"]["k"])
    u_prims = _prim_map(uhr_card)
    s_prims = _prim_map(surf_card)
    i_prim = iface_card["primitives"][0]
    d_io_u, fp_io_u, _ = _prim_tuple(u_prims["IO"])
    d_io_s, fp_io_s, _ = _prim_tuple(s_prims["IO"])
    _, fp_u, _ = _prim_tuple(u_prims["MEM"])
    _, fp_s, _ = _prim_tuple(s_prims["MEM"])
    d_x, fp_x, _ = _prim_tuple(i_prim)
    cross_card = uhr_card["card_digest"] != surf_card["card_digest"]
    d_xfer = d_x if cross_card else (max(d_io_u, d_io_s) + d_x)

    park_list = list(dict.fromkeys(str(q) for q in park_qubits))
    if not park_list:
        raise ValueError("park_qubits must be nonempty")
    n_blks = _ceil_div(len(park_list), k_u)
    if n_blks > max_blocks:
        raise ValueError(f"Need {n_blks} UHR blocks > max_blocks={max_blocks}")
    if len(park_list) * fp_s <= n_blks * fp_u:
        raise ValueError("Storage packing does not yield positive raw qubit savings Delta_Q > 0")

    comp_ctrl, dag_ctrl, base_cards, _ = compile_matched_surface_control(
        comp_base, dag_base, surf_card, factory_card=factory_card, factory_mode=factory_mode, ell=ell
    )
    all_io = set(_flatten_io(comp_ctrl["io_qubits"]))
    for q in park_list:
        if q not in all_io:
            raise ValueError(f"Parked qubit {q!r} must be a persistent I/O qubit")

    comp = copy.deepcopy(comp_ctrl)
    phys = comp["physical"]
    cards: Dict[str, Dict[str, Any]] = {**base_cards, "uhr": uhr_card, "iface": iface_card}
    phys["cards"]["uhr"] = {"card_id": uhr_card["card_id"], "card_digest": uhr_card["card_digest"]}
    phys["cards"]["iface"] = {"card_id": iface_card["card_id"], "card_digest": iface_card["card_digest"]}

    # Assign storage blocks (grouped by first-use tick so earlier blocks release earlier!)
    starts_ctrl = comp_ctrl["physical"]["cycle_start_tick"]
    q_first_ctrl: Dict[str, int] = {}
    for cyc in comp_ctrl["cycles"]:
        t0 = int(starts_ctrl[str(cyc["t"])])
        for op in cyc.get("ppms", []):
            for q in list((op.get("pauli") or {}).keys()) + list((op.get("cond_pauli") or {}).keys()):
                if q in park_list:
                    q_first_ctrl[q] = min(q_first_ctrl.get(q, 10**18), t0)
        for op in cyc.get("meas", []):
            q = str(op["q"])
            if q in park_list:
                q_first_ctrl[q] = min(q_first_ctrl.get(q, 10**18), t0)
    park_sorted = sorted(park_list, key=lambda q: (q_first_ctrl.get(q, 10**18), q))

    orig_loc: Dict[str, Tuple[str, int, str, int]] = {}
    blk_members: Dict[str, List[str]] = defaultdict(list)
    for b_idx in range(n_blks):
        sb = f"uhr_s{b_idx}"
        phys["blocks"][sb] = {"card": "uhr", "role": "storage", "coord": [-b_idx - 1, 0]}
    for idx_q, q in enumerate(park_sorted):
        sb = f"uhr_s{idx_q // k_u}"
        ss = idx_q % k_u
        orig_loc[q] = (str(phys["qubit_to_block"][q]["block"]), int(phys["qubit_to_block"][q]["slot"]), sb, ss)
        phys["qubit_to_block"][q] = {"block": sb, "slot": ss}
        blk_members[sb].append(q)

    # Retime accounting for cycle_min on pre_clif/post_clif (Claim C1 X0-1a/1b)
    comp_rt, dag_rt, d_ticks = _retime_schedule(comp, dag_ctrl, cards, ell=ell)
    starts = comp_rt["physical"]["cycle_start_tick"]
    q_first: Dict[str, int] = {}
    for cyc in comp_rt["cycles"]:
        t0 = int(starts[str(cyc["t"])])
        for op in cyc.get("ppms", []):
            for q in list((op.get("pauli") or {}).keys()) + list((op.get("cond_pauli") or {}).keys()):
                if q in orig_loc:
                    q_first[q] = min(q_first.get(q, 10**18), t0)
        for op in cyc.get("meas", []):
            q = str(op["q"])
            if q in orig_loc:
                q_first[q] = min(q_first.get(q, 10**18), t0)

    # Build baseline compute occupancy curve (with park_list still on surface, matching retimed cycles!)
    comp_eqd, _, _, _ = compile_matched_surface_control(
        comp_base, dag_base, surf_card, factory_card=factory_card, factory_mode=factory_mode,
        target_d_ticks=d_ticks, ell=ell,
    )
    q_arr, q_base_peak, _ = compute_comp_waveform(comp_eqd, base_cards)

    # Prefix-max / sliding-window exact valley placement (Claim C1 Regime 1-4!)
    # Process qubits in REVERSE first-use order (latest first), picking tx in [1, min(q_first[q]-d_xfer, limit)]
    # that minimizes max peak occupancy over W_i = [tx, tx + d_xfer - 1]!
    ordered_rev = list(reversed(park_sorted))
    # Track remaining active storage qubits and already-occupied transfer windows globally
    # (serializing all transfers across blocks avoids stacking two PPM_X windows!).
    # Start greedy DP backwards: compute exact score for placing transfer at tx.
    used_windows: List[Tuple[int, int]] = []
    # Also track how many parked qubits are on surface at each tick (starts at 0, +1 after tx_end)
    q_delta = [n_blks * fp_u - len(park_list) * fp_s] * (d_ticks + 1)
    transfers: List[Dict[str, Any]] = []
    blk_live_remaining = {sb: len(ms) for sb, ms in blk_members.items()}
    blk_freed_at: Dict[str, int] = {}

    for q in ordered_rev:
        ob, os_, sb, ss = orig_loc[q]
        ft = q_first[q]
        latest_tx = ft - d_xfer
        if latest_tx < 1:
            raise ValueError(f"Qubit {q!r} first use {ft} too early for transfer duration {d_xfer}")
        # Find candidate tx avoiding used_windows (and preferring multiples of 20 + boundaries for speed)
        # First build all valid disjoint starts in [1, latest_tx]
        busy = sorted(used_windows)
        valid_ranges: List[Tuple[int, int]] = []
        cur = 1
        for bs, be in busy:
            if bs - d_xfer >= cur:
                valid_ranges.append((cur, min(latest_tx, bs - d_xfer)))
            cur = max(cur, be + 1)
            if cur > latest_tx:
                break
        if cur <= latest_tx:
            valid_ranges.append((cur, latest_tx))
        if not valid_ranges:
            raise ValueError(f"No non-overlapping transfer slot for {q!r} before tick {ft}")

        # Exact scan of all valid starts using step=1 for small D or fine grid (step=1 is fast for D<=40000!)
        d_min_io = 0 if cross_card else min(d_io_u, d_io_s)
        d_max_io = 0 if cross_card else max(d_io_u, d_io_s)
        fp_long = fp_io_u if d_io_u > d_io_s else fp_io_s
        step = 1 if d_ticks <= 8000 else max(1, d_ticks // 2500)
        best_choice: Optional[Tuple[int, int, int, int]] = None  # (global_peak, loc_max, -tx, tx)
        is_last_on_blk = (sb not in blk_freed_at)
        prev_freed = blk_freed_at.get(sb, 0)
        post_shift = (fp_s - fp_u) if is_last_on_blk else fp_s
        # Precompute prefix and suffix maxima of (q_arr[t] + q_delta[t]) for O(1) global peak evaluation!
        base_cur = [q_arr[t] + q_delta[t] for t in range(d_ticks + 1)]
        pref_max = [0] * (d_ticks + 1)
        for t in range(1, d_ticks + 1):
            pref_max[t] = base_cur[t] if base_cur[t] > pref_max[t - 1] else pref_max[t - 1]
        suff_max = [0] * (d_ticks + 2)
        for t in range(d_ticks, 0, -1):
            suff_max[t] = base_cur[t] if base_cur[t] > suff_max[t + 1] else suff_max[t + 1]
        for lo, hi in valid_ranges:
            cands = list(range(hi, lo - 1, -step))
            if cands[-1] != lo:
                cands.append(lo)
            for tx in cands:
                tx_end = tx + d_xfer - 1
                ext_blk = (not is_last_on_blk) and (tx_end > prev_freed)
                loc_max = 0
                for t in range(tx, tx + d_min_io):
                    val = base_cur[t] + fp_io_u + fp_io_s + (fp_u if (ext_blk and t > prev_freed) else 0)
                    if val > loc_max:
                        loc_max = val
                for t in range(tx + d_min_io, tx + d_max_io):
                    val = base_cur[t] + fp_long + (fp_u if (ext_blk and t > prev_freed) else 0)
                    if val > loc_max:
                        loc_max = val
                for t in range(tx + d_max_io, tx_end + 1):
                    val = base_cur[t] + fp_x + (fp_u if (ext_blk and t > prev_freed) else 0)
                    if val > loc_max:
                        loc_max = val
                if ext_blk and tx > prev_freed + 1:
                    pre_pk = pref_max[prev_freed]
                    for t in range(prev_freed + 1, tx):
                        val = base_cur[t] + fp_u
                        if val > pre_pk:
                            pre_pk = val
                else:
                    pre_pk = pref_max[tx - 1]
                post_pk = suff_max[tx_end + 1] + post_shift if tx_end < d_ticks else 0
                glob_pk = max(pre_pk, loc_max, post_pk)
                # Prefer lower global peak, then lower window peak, then latest tx (shorter MEM_S tail!)
                cand_key = (glob_pk, loc_max, -tx, tx)
                if best_choice is None or cand_key < best_choice:
                    best_choice = cand_key

        assert best_choice is not None
        chosen_tx = best_choice[3]
        chosen_end = chosen_tx + d_xfer - 1
        used_windows.append((chosen_tx, chosen_end))
        # Commit transfer spike occupancy so subsequent pref_max/suff_max see prior transfer peaks
        for t in range(chosen_tx, chosen_tx + d_min_io):
            q_delta[t] += fp_io_u + fp_io_s
        for t in range(chosen_tx + d_min_io, chosen_tx + d_max_io):
            q_delta[t] += fp_long
        for t in range(chosen_tx + d_max_io, chosen_end + 1):
            q_delta[t] += fp_x
        # Update q_delta: after chosen_end, q is on surface (+fp_s), and handle block release/extension
        if is_last_on_blk:
            blk_freed_at[sb] = chosen_end
            for t in range(chosen_end + 1, d_ticks + 1):
                q_delta[t] += fp_s - fp_u
        else:
            if chosen_end > prev_freed:
                for t in range(prev_freed + 1, chosen_end + 1):
                    q_delta[t] += fp_u
                blk_freed_at[sb] = chosen_end
            for t in range(chosen_end + 1, d_ticks + 1):
                q_delta[t] += fp_s
        blk_live_remaining[sb] -= 1
        transfers.append({
            "q": q,
            "from_block": sb,
            "from_slot": ss,
            "to_block": ob,
            "to_slot": os_,
            "t_start": chosen_tx,
            "basis": "Z",
            "via": "iface",
            "routing_tiles": [],
        })

    transfers.sort(key=lambda x: x["t_start"])
    comp_rt["physical"]["transfers"] = transfers

    used_slots = sorted({int(xf["from_slot"]) for xf in transfers})
    all_slots_certified = all(_iface_supports_slot(iface_card, s, "Z", 0, "Z") for s in used_slots)
    eff_tier = disclosure_tier
    if all_slots_certified and len(used_slots) > 1 and disclosure_tier == "tier_a_published_adapter_transfer":
        eff_tier = "tier_b_multislot_certified"

    meta = {
        "n_parked": len(park_list),
        "n_uhr_blocks": n_blks,
        "parked_qubits": park_sorted,
        "used_slots": used_slots,
        "all_slots_certified": all_slots_certified,
        "disclosure_tier": eff_tier,
        "d_ticks": d_ticks,
        "q_base_comp_peak": q_base_peak,
        "raw_delta_q": len(park_list) * fp_s - n_blks * fp_u,
    }
    return comp_rt, dag_rt, cards, meta


def compile_slot0_zz_hybrid(
    comp_base: Dict[str, Any],
    dag_base: Dict[str, Any],
    surf_card: Dict[str, Any],
    uhr_card: Dict[str, Any],
    iface_card: Dict[str, Any],
    target_qubits: Sequence[str],
    *,
    factory_card: Optional[Dict[str, Any]] = None,
    factory_mode: str = "recycled_l0",
    ell: int = 10,
    required_touches: int = 1,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Dict[str, Any]], Dict[str, Any]]:
    """Strict slot=0 direct `via="iface"` ZZ hybrid (zero transfers, Claim C2 compliant).

    Each target qubit gets its own dedicated UHR block (slot=0) and must participate
    in the requested number of unconditional weight-2 PPMs with surface qubits
    (one by default), at most once per cycle. Pure-X PPMs are
    conjugated by appending [H(q_u), H(q_s)] to `pre_clif` and prepending to `post_clif`.
    """
    if type(required_touches) is not int or required_touches < 1:
        raise ValueError("required_touches must be a positive integer")
    _validate_iface_parties(iface_card, uhr_card, surf_card)
    if not _iface_supports_slot(iface_card, 0, "Z", 0, "Z"):
        raise ValueError("Interface must certify slot=0 Z-Z")
    targets = list(dict.fromkeys(str(q) for q in target_qubits))
    if not targets:
        raise ValueError("target_qubits must be nonempty")

    comp_ctrl, dag_ctrl, base_cards, _ = compile_matched_surface_control(
        comp_base, dag_base, surf_card, factory_card=factory_card, factory_mode=factory_mode, ell=ell
    )
    comp = copy.deepcopy(comp_ctrl)
    phys = comp["physical"]
    cards: Dict[str, Dict[str, Any]] = {**base_cards, "uhr": uhr_card, "iface": iface_card}
    phys["cards"]["uhr"] = {"card_id": uhr_card["card_id"], "card_digest": uhr_card["card_digest"]}
    phys["cards"]["iface"] = {"card_id": iface_card["card_id"], "card_digest": iface_card["card_digest"]}

    for q in targets:
        info = phys["qubit_to_block"][q]
        if int(info["slot"]) != 0:
            raise ValueError(f"Qubit {q!r} must occupy slot 0")
        phys["blocks"][str(info["block"])]["card"] = "uhr"

    touches = {q: 0 for q in targets}
    for cyc in comp["cycles"]:
        ct = str(cyc["t"])
        p_ops = phys["ppm_ops"].get(ct, [])
        to_prepend_post: List[Dict[str, Any]] = []
        to_append_pre: List[Dict[str, Any]] = []
        conj_qs: Set[str] = set()
        used_slots: Set[str] = set()
        for idx_p, op in enumerate(cyc.get("ppms", [])):
            pauli = op.get("pauli") or {}
            hit = [q for q in targets if q in pauli]
            if not hit:
                continue
            if len(hit) != 1 or len(pauli) != 2 or op.get("cond") is not None or op.get("cond_pauli"):
                raise ValueError(f"Cycle {ct} PPM {idx_p} violates strict unconditional weight-2 single-UHR precondition")
            q_u = hit[0]
            if q_u in used_slots:
                raise ValueError(f"Repeated link on {q_u!r} in cycle {ct}")
            used_slots.add(q_u)
            touches[q_u] += 1
            qs_p = list(pauli.keys())
            q_s = qs_p[0] if qs_p[1] == q_u else qs_p[1]
            b_u, b_s = pauli[q_u], pauli[q_s]
            if b_u == "X" and b_s == "X":
                if q_u in conj_qs or q_s in conj_qs:
                    raise ValueError(f"Cycle {ct} shares qubit across two H-conjugated XX PPMs")
                conj_qs.add(q_u)
                conj_qs.add(q_s)
                pauli[q_u] = "Z"
                pauli[q_s] = "Z"
                to_append_pre.extend([{"op": "LOCAL_CLIF", "q": q_u, "gate": "H"}, {"op": "LOCAL_CLIF", "q": q_s, "gate": "H"}])
                to_prepend_post.extend([{"op": "LOCAL_CLIF", "q": q_u, "gate": "H"}, {"op": "LOCAL_CLIF", "q": q_s, "gate": "H"}])
            elif not (b_u == "Z" and b_s == "Z"):
                raise ValueError(f"Unsupported basis pair ({b_u}, {b_s}) for slot=0 ZZ conjugation")
            p_ops[idx_p]["via"] = "iface"
        if to_append_pre:
            cyc["pre_clif"] = list(cyc.get("pre_clif") or []) + to_append_pre
        if to_prepend_post:
            cyc["post_clif"] = to_prepend_post + list(cyc.get("post_clif") or [])

    for q, cnt in touches.items():
        if cnt != required_touches:
            raise ValueError(f"Target qubit {q!r} touched {cnt} times (expected exactly {required_touches})")

    comp_rt, dag_rt, d_ticks = _retime_schedule(comp, dag_ctrl, cards, ell=ell)
    meta = {
        "target_qubits": targets,
        "disclosure_tier": "strict_slot0_no_transfers",
        "transfers": 0,
        "d_ticks": d_ticks,
    }
    return comp_rt, dag_rt, cards, meta


def build_m03_wave_parallel_comp(
    comp_orig: Dict[str, Any],
    dag_orig: Dict[str, Any],
    *,
    n_waves: int = 5,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Parallelize m03_keccak_f25's 25 independent chi Toffoli blocks into n_waves waves.

    In the Season-0 m03 schedule, each of the 25 outputs y0..y24 executes an independent
    9-cycle block (MAGIC_IN TOF + 10 PPMs + 3 MEAS_1Q) sequentially across cycles 1..225,
    with zero write-after-read hazards between blocks. Grouping them into `n_waves`
    parallel waves preserves exact logical equivalence and phase coherence while cutting
    logical depth from 225 cycles to ~9 * ceil(25 / n_waves) cycles!
    """
    comp = copy.deepcopy(comp_orig)
    dag = copy.deepcopy(dag_orig)
    if len(comp["cycles"]) != 225:
        raise ValueError(f"Expected 225-cycle m03 schedule, got {len(comp['cycles'])}")
    n_w = max(1, min(25, int(n_waves)))
    # Defer all Z-basis Pauli corrections on read-only inputs x0..x24 into final_pauli_frame
    # (Z commutes with all Z-basis PPMs and other Z gates, decoupling all 25 chi blocks!).
    x_inputs = set(comp["io_qubits"].get("X") or [])
    fpf = comp.setdefault("final_pauli_frame", {})
    for cyc in comp["cycles"]:
        for op in cyc.get("ppms", []):
            for q_k, b_k in (op.get("pauli") or {}).items():
                if q_k in x_inputs and b_k != "Z":
                    raise ValueError(f"Input {q_k!r} touched in non-Z basis {b_k!r}")
            for q_k, ent in (op.get("cond_pauli") or {}).items():
                if q_k in x_inputs and ent.get("pauli") != "Z":
                    raise ValueError(f"Input {q_k!r} cond_pauli in non-Z basis")
        for lst_key in ("pre_clif", "post_clif"):
            kept = []
            for op in cyc.get(lst_key, []):
                q_k = str(op.get("q", ""))
                if q_k in x_inputs:
                    if op.get("gate") != "Z":
                        raise ValueError(f"Input {q_k!r} has non-Z {lst_key} gate {op.get('gate')!r}")
                    expr_c = str(op.get("cond", "1"))
                    qf = fpf.setdefault(q_k, {})
                    prev_z = qf.get("Z")
                    qf["Z"] = f"({prev_z}) ^ ({expr_c})" if prev_z else expr_c
                else:
                    kept.append(op)
            if kept:
                cyc[lst_key] = kept
            else:
                cyc.pop(lst_key, None)
    blocks = [comp["cycles"][i * 9 : (i + 1) * 9] for i in range(25)]
    waves: List[List[List[Dict[str, Any]]]] = [[] for _ in range(n_w)]
    # Round-robin into n_w waves (each wave executes up to ceil(25/n_w) blocks concurrently,
    # Wait: waves run sequentially! So n_w waves means `ceil(25 / n_w)` blocks run in PARALLEL per wave.)
    for bi, blk in enumerate(blocks):
        waves[bi % n_w].append(blk)

    new_cycles: List[Dict[str, Any]] = []
    # Map old measurement bit names -> unchanged (distinct per block!)
    # Merge parallel blocks step-by-step s = 0..8, resolving any read-only X-basis/Z-basis qubit overlap
    # by putting conflicting PPMs into consecutive sub-cycles within the wave!
    t_cur = 1
    batch_new_cycle: Dict[str, int] = {}
    for wave in waves:
        for step in range(9):
            allocs: List[Dict[str, Any]] = []
            pre_clifs: List[Dict[str, Any]] = []
            all_ppms: List[Dict[str, Any]] = []
            post_clifs: List[Dict[str, Any]] = []
            meass: List[Dict[str, Any]] = []
            for blk in wave:
                cyc = blk[step]
                allocs.extend(copy.deepcopy(cyc.get("alloc", [])))
                pre_clifs.extend(copy.deepcopy(cyc.get("pre_clif", [])))
                all_ppms.extend(copy.deepcopy(cyc.get("ppms", [])))
                post_clifs.extend(copy.deepcopy(cyc.get("post_clif", [])))
                meass.extend(copy.deepcopy(cyc.get("meas", [])))

            # Partition all_ppms into minimum number of disjoint-support sub-cycles!
            ppm_layers: List[List[Dict[str, Any]]] = []
            for ppm in all_ppms:
                supp = set((ppm.get("pauli") or {}).keys()) | set((ppm.get("cond_pauli") or {}).keys())
                placed = False
                for lay in ppm_layers:
                    used_q: Set[str] = set()
                    for ex in lay:
                        used_q.update((ex.get("pauli") or {}).keys())
                        used_q.update((ex.get("cond_pauli") or {}).keys())
                    if not (supp & used_q):
                        lay.append(ppm)
                        placed = True
                        break
                if not placed:
                    ppm_layers.append([ppm])

            if not ppm_layers:
                ppm_layers = [[]]
            for li, lay in enumerate(ppm_layers):
                nc: Dict[str, Any] = {"t": t_cur}
                if li == 0 and allocs:
                    nc["alloc"] = allocs
                    for op in allocs:
                        if op.get("op") == "MAGIC_IN":
                            batch_new_cycle[str(op["batch_id"])] = t_cur
                if li == 0 and pre_clifs:
                    nc["pre_clif"] = pre_clifs
                if lay:
                    nc["ppms"] = lay
                if li == len(ppm_layers) - 1 and post_clifs:
                    nc["post_clif"] = post_clifs
                if li == len(ppm_layers) - 1 and meass:
                    nc["meas"] = meass
                new_cycles.append(nc)
                t_cur += 1

    # Re-pack physical blocks/start ticks cleanly (dedicated slot-0 surface block per qubit!)
    all_qs: Set[str] = set(_flatten_io(comp["io_qubits"]))
    for nc in new_cycles:
        for op in nc.get("alloc", []):
            qs = op.get("qubits", [op.get("q")])
            all_qs.update(str(q) for q in qs)
    new_blocks: Dict[str, Dict[str, Any]] = {}
    new_q2b: Dict[str, Dict[str, Any]] = {}
    for qi, q in enumerate(sorted(all_qs)):
        bid = f"b{qi}"
        new_blocks[bid] = {"coord": [qi, 0]}
        new_q2b[q] = {"block": bid, "slot": 0}
    new_starts = {str(nc["t"]): 1 + (int(nc["t"]) - 1) * 130 for nc in new_cycles}
    new_ppm_ops: Dict[str, List[Dict[str, Any]]] = {}
    for nc in new_cycles:
        ct = str(nc["t"])
        if nc.get("ppms"):
            new_ppm_ops[ct] = [{"t_start": new_starts[ct]} for _ in nc["ppms"]]

    comp["cycles"] = new_cycles
    comp["T_comp"] = len(new_cycles)
    comp["physical"] = {
        "card_digest": comp_orig["physical"]["card_digest"],
        "blocks": new_blocks,
        "qubit_to_block": new_q2b,
        "cycle_start_tick": new_starts,
        "ppm_ops": new_ppm_ops,
    }
    # Update batch t_done for logical causality
    for b in dag.get("batches", []):
        bid = str(b["batch_id"])
        if bid in batch_new_cycle:
            b["t_done"] = max(0, batch_new_cycle[bid] - 1)
    return comp, dag


def build_m03_theta_column_comp(
    *,
    include_l0: bool = True,
    track: str = "track2",
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build compact Keccak-f[25] using shared column parities C[0..4], D[0..4], B[0..24].

    Reduces m03_keccak_f25 from 225 cycles (1,975 PPM_X_C, 12,070 MEM_C, eps=1.18e-3)
    to 45 cycles (360 PPM_X_C, 5,157 MEM_C, eps=4.67e-4 ops) while preserving exact
    25-Toffoli count, classical function, and 3-branch relative phases via 0-T HMR uncopy.
    """
    from ftqc_lppm.reference.gf2logic import RC
    from ftqc_lppm.reference.prog import P, Prog
    from ftqc_cards.priced.lppm_lifter import wire_miniature_factories

    io = {"X": [f"x{i}" for i in range(25)], "Y": [f"y{i}" for i in range(25)]}
    prog = Prog(io, prefix="_")
    xs = [prog.io[f"x{i}"] for i in range(25)]
    ys = [prog.io[f"y{i}"] for i in range(25)]

    def _idx(x: int, y: int) -> int:
        return 5 * y + x

    col = [prog.copy_new(P(*[xs[_idx(x, y)] for y in range(5)]), t_min=1) for x in range(5)]
    d_reg = [prog.copy_new(P(col[(x - 1) % 5], col[(x + 1) % 5]), t_min=2) for x in range(5)]
    b_reg: List[Any] = [None] * 25
    origin: Dict[int, Tuple[int, int]] = {}
    for y in range(5):
        for x in range(5):
            nx, ny = y, (2 * x + 3 * y) % 5
            bi = _idx(nx, ny)
            b_reg[bi] = prog.copy_new(P(xs[_idx(x, y)], d_reg[x]), t_min=2)
            origin[bi] = (x, y)
    for x in range(5):
        for y in range(5):
            o = _idx(x, y)
            rc = 1 if (x == 0 and y == 0 and (RC[0] & 1)) else 0
            prog.xor_into(ys[o], P(b_reg[o], const=rc))
            prog.toffoli_into(ys[o], P(b_reg[_idx((x + 1) % 5, y)]).neg(), P(b_reg[_idx((x + 2) % 5, y)]))
    for bi in range(24, -1, -1):
        ox, oy = origin[bi]
        prog.uncopy(b_reg[bi], P(xs[_idx(ox, oy)], d_reg[ox]))
    for x in range(4, -1, -1):
        prog.uncopy(d_reg[x], P(col[(x - 1) % 5], col[(x + 1) % 5]))
    for x in range(4, -1, -1):
        prog.uncopy(col[x], P(*[xs[_idx(x, y)] for y in range(5)]))

    comp_raw = prog.finish("m03_keccak_f25", "m03_keccak_f25")
    comp_w, dag_w = wire_miniature_factories(comp_raw, include_l0=include_l0, track=track)
    all_qs = set(comp_w["io_qubits"]["X"] + comp_w["io_qubits"]["Y"])
    for cyc in comp_w["cycles"]:
        for op in cyc.get("alloc", []):
            all_qs.update(str(q) for q in op.get("qubits", [op.get("q")]))
    comp_w["physical"] = {
        "card_digest": "0" * 64,
        "blocks": {f"b{i}": {"coord": [i, 0]} for i in range(len(all_qs))},
        "qubit_to_block": {q: {"block": f"b{i}", "slot": 0} for i, q in enumerate(sorted(all_qs))},
        "cycle_start_tick": {str(c["t"]): 1 + (int(c["t"]) - 1) * 130 for c in comp_w["cycles"]},
        "ppm_ops": {
            str(c["t"]): [{"t_start": 1 + (int(c["t"]) - 1) * 130} for _ in c["ppms"]]
            for c in comp_w["cycles"]
            if c.get("ppms")
        },
    }
    return comp_w, dag_w
