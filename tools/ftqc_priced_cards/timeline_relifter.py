"""Factory-occupancy timeline re-lifter for Season 0 FTQC competition entries (zero IEEE-754 floats).

Compiles an existing valid v1 or v2 `(compute, dag)` pair onto explicit per-factory instance caps
`K_f`, preserving logical correctness, slot uniqueness, reaction latency, routing disjointness,
and link validity (Claim C2v2) while minimizing standing-factory spacetime volume `V_phys_timeline`.

Zero IEEE-754 floats in certified code: uses exact `int`, `Decimal` (80-digit), and `Fraction` only.
"""
from __future__ import annotations

from collections import defaultdict
import copy
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
import heapq
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

PREC = 80
COMPONENT_V1 = "uhr-ftqc-card-v1"
FACTORY_V1 = "uhr-ftqc-factory-card-v1"
LINK_SCHEMAS = frozenset({"uhr-ftqc-link-v1", "uhr-ftqc-interface-v1"})
PHYSICAL_V2 = "uhr-ftqc-physical-v2"


def _ceil_div(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError(f"Nonpositive denominator {den}")
    if num <= 0:
        return 0
    return (num + den - 1) // den


def _ceil_frac(fr: Fraction) -> int:
    if fr <= 0:
        return 0
    return (fr.numerator + fr.denominator - 1) // fr.denominator


def _expr_vars(expr: Any) -> Set[str]:
    if expr is None:
        return set()
    return set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", str(expr))) - {"and", "or", "not", "True", "False"}


def _flatten_io(io_qubits: Dict[str, Any]) -> Set[str]:
    out: Set[str] = set()
    for val in io_qubits.values():
        if isinstance(val, list):
            for item in val:
                if isinstance(item, list):
                    out.update(str(x) for x in item)
                else:
                    out.add(str(item))
        elif isinstance(val, str):
            out.add(val)
    return out


def _prim_price(prim: Dict[str, Any], board: str, hybrid: bool) -> Tuple[int, int, Decimal, Dict[str, Any]]:
    ce = prim["certified_error"]
    if hybrid:
        key = "measured_upper" if prim["evidence_tier"] == "measured" else "anchored_upper"
        err = Decimal(str(ce[key]))
    elif board == "measured":
        err = Decimal(str(ce["measured_upper"]))
    else:
        err = Decimal(str(ce.get("anchored_upper") or ce["measured_upper"]))
    return int(prim["duration_ticks"]), int(prim["footprint_qubits"]), err, prim


def _prim_table(card: Dict[str, Any], board: str, hybrid: bool) -> Dict[str, Tuple[int, int, Decimal, Dict[str, Any]]]:
    return {str(p["primitive"]): _prim_price(p, board, hybrid) for p in card.get("primitives", [])}


def _recompute_factory_costs(fac: Dict[str, Any], card: Dict[str, Any], board: str, hybrid: bool) -> Dict[str, Any]:
    """Exact recomputation of factory primitive counts, t_run_phys, w_peak_phys, and delta_clif."""
    ptab = _prim_table(card, board, hybrid)
    d_mem = ptab["MEM"][0]
    d_io = ptab["IO"][0]
    d_pin = ptab["PPM_IN"][0]
    d_px = ptab["PPM_X"][0]
    d_inj = ptab["INJ"][0] if "INJ" in ptab else d_mem
    fp_mem = ptab["MEM"][1]

    sched = fac.get("schedule") or {}
    t_run = int(sched.get("T_run", 0))
    by_t = {int(c["t"]): c for c in sched.get("cycles", [])}
    counts: Dict[str, int] = {"IO": 0, "PPM_IN": 0, "PPM_X": 0, "MEM": 0}
    alive: Set[str] = set()
    obs_w = 0
    t_run_phys = 0

    for t in range(1, t_run + 1):
        cyc = by_t.get(t)
        cyc_dur = d_mem
        if cyc:
            busy: Set[str] = set()
            for op in cyc.get("alloc", []):
                kind = op.get("op")
                if kind == "INIT":
                    counts["IO"] += 1
                    q = str(op["q"])
                    alive.add(q)
                    busy.add(q)
                    cyc_dur = max(cyc_dur, d_io)
                elif kind == "MAGIC_IN":
                    qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
                    alive.update(qs)
                elif kind == "RAW_T":
                    alive.add(str(op["q"]))
                    cyc_dur = max(cyc_dur, d_inj)
            obs_w = max(obs_w, len(alive))
            for op in cyc.get("ppms", []):
                supp = set((op.get("pauli") or {}).keys()) | set((op.get("cond_pauli") or {}).keys())
                busy.update(str(q) for q in supp)
                if len(supp) <= 1:
                    counts["PPM_IN"] += 1
                    cyc_dur = max(cyc_dur, d_pin)
                else:
                    counts["PPM_X"] += 1
                    cyc_dur = max(cyc_dur, d_px)
            for op in cyc.get("meas", []):
                counts["IO"] += 1
                q = str(op["q"])
                busy.add(q)
                alive.discard(q)
                cyc_dur = max(cyc_dur, d_io)
            mem_mult = max(1, cyc_dur // max(1, d_mem))
            counts["MEM"] += len(alive - busy) * mem_mult
        else:
            mem_mult = max(1, cyc_dur // max(1, d_mem))
            counts["MEM"] += len(alive) * mem_mult
        t_run_phys += cyc_dur

    recomp_counts = {k: v for k, v in counts.items() if v > 0}
    eff_w = max(int(sched.get("W_peak") or 0), obs_w, 1)
    recomp_wp = eff_w * fp_mem
    return {
        "counts": recomp_counts,
        "w_peak_logical": eff_w,
        "w_peak_phys": recomp_wp,
        "t_run_phys": t_run_phys,
    }


def _compute_cycle_shifts_for_cards(
    comp: Dict[str, Any],
    dag: Dict[str, Any],
    cards: Dict[str, Dict[str, Any]],
    contract_ell: int,
    *,
    board: str,
    hybrid: bool,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Tuple[int, int]]]:
    """Re-time compute cycle starts, ppm_ops, and factory physical metadata onto `cards`."""
    comp_new = copy.deepcopy(comp)
    dag_new = copy.deepcopy(dag)
    phys = comp_new["physical"]

    comp_cards = {l: c for l, c in cards.items() if c.get("schema_version") == COMPONENT_V1} if hybrid else {"_": cards["_"]}
    comp_by_dig = {c["card_digest"]: l for l, c in comp_cards.items()}
    link_cards = {l: c for l, c in cards.items() if c.get("schema_version") in LINK_SCHEMAS} if hybrid else {}
    fac_cards = {l: c for l, c in cards.items() if c.get("schema_version") == FACTORY_V1} if hybrid else {}
    priceable = {**comp_cards, **link_cards}
    ptabs = {l: _prim_table(c, board, hybrid) for l, c in priceable.items()}

    if not hybrid:
        phys["card_digest"] = comp_cards["_"]["card_digest"]
        inj_err = ptabs["_"]["INJ"][2]
        dag_new["p_raw"] = str(inj_err)
    else:
        for lbl, c in cards.items():
            phys["cards"][lbl] = {"card_id": c["card_id"], "card_digest": c["card_digest"]}

    block_card: Dict[str, str] = {
        str(bid): (str(bobj["card"]) if hybrid else "_")
        for bid, bobj in phys["blocks"].items()
    }
    q2b = phys["qubit_to_block"]

    fac_phys: Dict[str, Tuple[int, int]] = {}
    for f in dag_new.get("factories", []):
        fid = str(f["id"])
        if hybrid and "factory_card" in f:
            fc = fac_cards[str(f["factory_card"])]
            fac_phys[fid] = (int(fc["duration_ticks"]), int(fc["footprint_qubits"]))
        else:
            cl = str(f["card"]) if hybrid else "_"
            rc = _recompute_factory_costs(f, comp_cards[cl], board, hybrid)
            if isinstance(f.get("schedule"), dict) and "T_run" in f["schedule"]:
                f["physical_primitive_counts"] = rc["counts"]
                f["physical_w_peak"] = rc["w_peak_phys"]
            fac_phys[fid] = (rc["t_run_phys"], rc["w_peak_phys"])

    # Re-time cycles sequentially respecting latency, alloc, ppm_ops, and meas
    old_ppm_ops = phys.get("ppm_ops") or {}
    new_cstarts: Dict[str, int] = {}
    new_ppm_ops: Dict[str, List[Dict[str, Any]]] = {}
    bit_meas_tick: Dict[str, int] = {}
    prev_end = 0

    def _cond_ready(expr: Any) -> int:
        req = 1
        for v in _expr_vars(expr):
            if v in bit_meas_tick:
                req = max(req, bit_meas_tick[v] + contract_ell + 1)
        return req

    for cyc in comp_new["cycles"]:
        ct = int(cyc["t"])
        t0 = prev_end + 1
        for op in cyc.get("pre_clif", []):
            t0 = max(t0, _cond_ready(op.get("cond")))
        for op in cyc.get("post_clif", []):
            t0 = max(t0, _cond_ready(op.get("cond")))
        if hybrid:
            for op in cyc.get("meas", []):
                t0 = max(t0, _cond_ready(op.get("cond")))

        cyc_blocks: Set[str] = set()
        block_busy: Dict[str, int] = {}
        max_end = t0

        for op in cyc.get("alloc", []):
            kind = op["op"]
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            for q in qs:
                b = str(q2b[q]["block"])
                cyc_blocks.add(b)
                if kind in ("RAW_T", "INIT"):
                    lbl = block_card[b]
                    pname = "INJ" if kind == "RAW_T" else "IO"
                    a_end = t0 + ptabs[lbl][pname][0] - 1
                    block_busy[b] = max(block_busy.get(b, t0 - 1), a_end)
                    max_end = max(max_end, a_end)

        ppms = cyc.get("ppms", [])
        old_pmetas = old_ppm_ops.get(str(ct), [])
        new_pmetas: List[Dict[str, Any]] = []
        for idx_p, op in enumerate(ppms):
            om = copy.deepcopy(old_pmetas[idx_p]) if idx_p < len(old_pmetas) else {}
            paulis = op.get("pauli") or {}
            cond_paulis = op.get("cond_pauli") or {}
            supp_q = [str(q) for q in list(paulis.keys()) + list(cond_paulis.keys())]
            supp_b = {str(q2b[q]["block"]) for q in supp_q if q in q2b}
            cyc_blocks.update(supp_b)

            pt0 = max(t0, _cond_ready(op.get("cond")))
            for _, ent in cond_paulis.items():
                pt0 = max(pt0, _cond_ready(ent.get("cond")))
            for b in supp_b:
                if b in block_busy:
                    pt0 = max(pt0, block_busy[b] + 1)

            via = om.get("via")
            if via is not None:
                lbl = str(via)
                pname = "PPM_X"
            elif not supp_b:
                om["t_start"] = pt0
                new_pmetas.append(om)
                bit_meas_tick[str(op["out"])] = pt0
                max_end = max(max_end, pt0)
                continue
            else:
                lbl = block_card[next(iter(supp_b))]
                pname = "PPM_IN" if len(supp_b) == 1 else "PPM_X"
            pt1 = pt0 + ptabs[lbl][pname][0] - 1
            om["t_start"] = pt0
            new_pmetas.append(om)
            for b in supp_b:
                block_busy[b] = pt1
            bit_meas_tick[str(op["out"])] = pt1
            max_end = max(max_end, pt1)

        if ppms:
            new_ppm_ops[str(ct)] = new_pmetas

        # Re-check post_clif latency after PPMs finish
        for op in cyc.get("post_clif", []):
            max_end = max(max_end, _cond_ready(op.get("cond")))

        meas_list = cyc.get("meas", [])
        if meas_list:
            mt0 = (max_end + 1) if (ppms or cyc.get("alloc")) else t0
            for op in meas_list:
                mt0 = max(mt0, _cond_ready(op.get("cond")))
            for op in meas_list:
                b = str(q2b[str(op["q"])]["block"])
                cyc_blocks.add(b)
                mt1 = mt0 + ptabs[block_card[b]]["IO"][0] - 1
                bit_meas_tick[str(op["out"])] = mt1
                max_end = max(max_end, mt1)

        cmin = max((ptabs[block_card[b]]["MEM"][0] for b in cyc_blocks), default=1) if hybrid else ptabs["_"]["MEM"][0]
        new_cstarts[str(ct)] = t0
        prev_end = max(t0 + cmin - 1, max_end)

    phys["cycle_start_tick"] = new_cstarts
    phys["ppm_ops"] = new_ppm_ops

    # Re-stamp causal `t_done_phys` for batches on the upgraded card and shift any consuming cycles forward
    batches_map = {str(b["batch_id"]): b for b in dag_new.get("batches", [])}
    feeders_by_to: Dict[str, List[str]] = defaultdict(list)
    for lnk in dag_new.get("inter_stage_links", []):
        feeders_by_to[str(lnk["to_batch"])].append(str(lnk["from_batch"]))
    td_cache: Dict[str, int] = {}

    def _earliest_td(bid: str) -> int:
        if bid in td_cache:
            return td_cache[bid]
        bobj = batches_map[bid]
        tr = fac_phys[str(bobj["factory_id"])][0]
        mx = max((_earliest_td(fb) for fb in feeders_by_to.get(bid, []) if fb in batches_map), default=0)
        val = mx + tr
        td_cache[bid] = val
        return val

    for bid, bobj in batches_map.items():
        bobj["t_done_phys"] = _earliest_td(bid)

    # Shift compute cycles monotonically so every MAGIC_IN satisfies t0 > t_done_phys
    shift = 0
    for cyc in comp_new["cycles"]:
        ct = int(cyc["t"])
        sct = str(ct)
        old_t0 = new_cstarts[sct]
        req_t0 = old_t0 + shift
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                if bid in td_cache and td_cache[bid] + 1 > req_t0:
                    req_t0 = td_cache[bid] + 1
        delta = req_t0 - old_t0
        shift = delta
        if delta > 0:
            new_cstarts[sct] = req_t0
            if sct in new_ppm_ops:
                for pm in new_ppm_ops[sct]:
                    pm["t_start"] = int(pm["t_start"]) + delta

    return comp_new, dag_new, fac_phys


class FastTimelineModel:
    """Exact pre-extracted integer model for rapid C2v2 screening of factory instance caps.

    Evaluates exact `(Q_peak_present, V_phys_present, Q_peak_timeline, V_phys_timeline, D_ticks, eps_total)`
    for any non-decreasing cycle shift and factory batch interval assignment in milliseconds.
    """

    def __init__(
        self,
        comp: Dict[str, Any],
        dag: Dict[str, Any],
        cards: Dict[str, Dict[str, Any]],
        *,
        board: str,
        hybrid: bool,
        e_a_by_factory: Dict[str, str],
        e_inj_attempts: str,
        e_inj_attempts_by_factory: Dict[str, str],
        eps_fac_base: Decimal,
        target_eps: Decimal,
        fac_phys: Dict[str, Tuple[int, int]],
    ) -> None:
        self.comp = comp
        self.dag = dag
        self.cards = cards
        self.board = board
        self.hybrid = hybrid
        self.e_a_by_factory = {str(k): Fraction(Decimal(str(v))) for k, v in e_a_by_factory.items()}
        self.e_inj_attempts = Fraction(Decimal(str(e_inj_attempts)))
        self.e_inj_attempts_by_factory = {str(k): Fraction(Decimal(str(v))) for k, v in e_inj_attempts_by_factory.items()}
        self.eps_fac_base = eps_fac_base
        self.target_eps = target_eps
        self.fac_phys = dict(fac_phys)

        phys = comp["physical"]
        self.comp_cards = {l: c for l, c in cards.items() if c.get("schema_version") == COMPONENT_V1} if hybrid else {"_": cards["_"]}
        self.comp_by_dig = {c["card_digest"]: l for l, c in self.comp_cards.items()}
        self.link_cards = {l: c for l, c in cards.items() if c.get("schema_version") in LINK_SCHEMAS} if hybrid else {}
        self.fac_cards = {l: c for l, c in cards.items() if c.get("schema_version") == FACTORY_V1} if hybrid else {}
        priceable = {**self.comp_cards, **self.link_cards}
        self.ptabs = {l: _prim_table(c, board, hybrid) for l, c in priceable.items()}

        self.q2b = phys["qubit_to_block"]
        self.block_card: Dict[str, str] = {
            str(bid): (str(bobj["card"]) if hybrid else "_")
            for bid, bobj in phys["blocks"].items()
        }
        self.all_io = _flatten_io(comp["io_qubits"])

        self.fac_card_lbl: Dict[str, str] = {}
        self.fac_out_lbl: Dict[str, str] = {}
        for f in dag.get("factories", []):
            fid = str(f["id"])
            if hybrid and "factory_card" in f:
                fl = str(f["factory_card"])
                self.fac_card_lbl[fid] = fl
                out_dig = str(self.fac_cards[fl]["output_card"]["card_digest"])
                self.fac_out_lbl[fid] = self.comp_by_dig[out_dig]
            else:
                cl = str(f["card"]) if hybrid else "_"
                self.fac_card_lbl[fid] = cl
                self.fac_out_lbl[fid] = cl

        # Precompute per-cycle base start, duration, offsets of all ops relative to t0
        cstarts = phys["cycle_start_tick"]
        ppm_ops_map = phys.get("ppm_ops") or {}
        self.cycles_ct: List[int] = []
        self.base_t0: Dict[int, int] = {}
        self.base_dur: Dict[int, int] = {}
        self.cyc_magic_batches: Dict[int, List[str]] = {}
        self.magic_uses: List[Tuple[str, int, Any, int, str]] = []  # (bid, si, slot_key, ct, out_lbl)
        self.batch_first_ct: Dict[str, int] = {}

        # Per-block fixed active intervals expressed as (ct, rel_s, rel_e, fp)
        self.block_rel_ops: Dict[str, List[Tuple[int, int, int, int]]] = defaultdict(list)
        # Non-block transient intervals (routing tiles & extra PPM_X footprint) as (ct, rel_s, rel_e, extra_fp)
        self.extra_rel_occ: List[Tuple[int, int, int, int]] = []
        self.block_alloc_ct: Dict[str, Optional[int]] = {}  # None means IO (starts at tick 1)
        self.block_free_ct: Dict[str, Optional[int]] = {}   # None means IO (ends at D)
        self.non_mem_eps_terms: List[Tuple[int, Decimal]] = []
        self.direct_inj: Dict[str, int] = defaultdict(int)

        for q in self.all_io:
            b = str(self.q2b[q]["block"])
            self.block_alloc_ct[b] = None
            self.block_free_ct[b] = None

        whole_io_seen: Set[Tuple[str, int, int, int, str]] = set()
        def _charge_io(b: str, s: int, e: int, ct: int, kind: str) -> bool:
            if int(self.comp_cards[self.block_card[b]]["block"]["k"]) == 1:
                return True
            key = (b, s, e, ct, kind)
            if key in whole_io_seen:
                return False
            whole_io_seen.add(key)
            return True

        self.batches: Dict[str, Dict[str, Any]] = {str(b["batch_id"]): b for b in dag.get("batches", [])}
        self.feeders_by_to: Dict[str, List[str]] = defaultdict(list)
        self.consumers_by_from: Dict[str, List[str]] = defaultdict(list)
        for lnk in dag.get("inter_stage_links", []):
            fb, tb = str(lnk["from_batch"]), str(lnk["to_batch"])
            self.feeders_by_to[tb].append(fb)
            self.consumers_by_from[fb].append(tb)

        for cyc in comp["cycles"]:
            ct = int(cyc["t"])
            self.cycles_ct.append(ct)
            t0 = int(cstarts[str(ct)] if str(ct) in cstarts else cstarts[ct])
            self.base_t0[ct] = t0
            cyc_blocks: Set[str] = set()
            mb_set: Set[str] = set()
            max_end = t0

            for op in cyc.get("alloc", []):
                kind = op["op"]
                if kind == "MAGIC_IN":
                    bid = str(op["batch_id"])
                    si = int(op.get("state_idx", 0))
                    mb_set.add(bid)
                    prev = self.batch_first_ct.get(bid)
                    if prev is None or ct < prev:
                        self.batch_first_ct[bid] = ct
                    bobj = self.batches.get(bid)
                    if bobj is not None:
                        bfid = str(bobj["factory_id"])
                        out_lbl = self.fac_out_lbl[bfid]
                        if self.hybrid:
                            targets = op.get("qubits", [op.get("q")])
                            buf_slots = {str(self.q2b[str(q)]["block"]) for q in targets if str(q) in self.q2b}
                        else:
                            buf_slots = {int(op.get("state_qubit_idx", 0)) if "qubits" not in op else 0}
                        for sl in buf_slots:
                            self.magic_uses.append((bid, si, sl, ct, out_lbl))
                qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
                for q in qs:
                    b = str(self.q2b[q]["block"])
                    cyc_blocks.add(b)
                    if b not in self.block_alloc_ct:
                        self.block_alloc_ct[b] = ct
                    elif self.block_alloc_ct[b] is not None:
                        self.block_alloc_ct[b] = min(self.block_alloc_ct[b], ct)
                    if kind in ("RAW_T", "INIT"):
                        lbl = self.block_card[b]
                        pname = "INJ" if kind == "RAW_T" else "IO"
                        dur, fp, err, _ = self.ptabs[lbl][pname]
                        if kind == "RAW_T":
                            self.direct_inj[lbl] += 1
                        t1 = t0 + dur - 1
                        max_end = max(max_end, t1)
                        if kind == "INIT" and not _charge_io(b, t0, t1, ct, kind):
                            continue
                        self.block_rel_ops[b].append((ct, 0, dur - 1, fp))
                        self.non_mem_eps_terms.append((1, err))

            ppms = cyc.get("ppms", [])
            phys_ppms = ppm_ops_map.get(str(ct), [])
            for idx_p, op in enumerate(ppms):
                pmeta = phys_ppms[idx_p] if idx_p < len(phys_ppms) else {}
                pt0 = int(pmeta.get("t_start", t0))
                paulis = op.get("pauli") or {}
                cond_paulis = op.get("cond_pauli") or {}
                supp_q = [str(q) for q in list(paulis.keys()) + list(cond_paulis.keys())]
                supp_b = {str(self.q2b[q]["block"]) for q in supp_q if q in self.q2b}
                cyc_blocks.update(supp_b)
                via = pmeta.get("via")
                if via is not None:
                    lbl = str(via)
                    pname = "PPM_X"
                elif not supp_b:
                    max_end = max(max_end, pt0)
                    continue
                else:
                    lbl = self.block_card[next(iter(supp_b))]
                    pname = "PPM_IN" if len(supp_b) == 1 else "PPM_X"
                dur, fp, err, pobj = self.ptabs[lbl][pname]
                pt1 = pt0 + dur - 1
                rel_s = pt0 - t0
                rel_e = pt1 - t0
                if pname == "PPM_X":
                    tiles = {str(x) for x in (pmeta.get("routing_tiles") or [])}
                    fp_mem_lbl = self.ptabs[lbl]["MEM"][1] if "MEM" in self.ptabs[lbl] else fp
                    tile_q = int(pobj.get("routing_tile_qubits", fp_mem_lbl))
                    extra = max(0, len(supp_b) - 2) * max(fp_mem_lbl, fp // 2)
                    tot_fp = fp + extra + len(tiles) * tile_q
                    self.non_mem_eps_terms.append((len(supp_b) - 1, err))
                else:
                    tot_fp = fp
                    self.non_mem_eps_terms.append((1, err))
                # Record full footprint directly as extra_rel_occ (exact match with program_timeline _add_occ)
                self.extra_rel_occ.append((ct, rel_s, rel_e, tot_fp))
                for b in supp_b:
                    # Use fp=0 placeholder so gap tracker marks the block busy during PPM without double-counting
                    self.block_rel_ops[b].append((ct, rel_s, rel_e, 0))
                max_end = max(max_end, pt1)

            meas_start = (max_end + 1) if (ppms or cyc.get("alloc")) else t0
            for op in cyc.get("meas", []):
                q = str(op["q"])
                b = str(self.q2b[q]["block"])
                cyc_blocks.add(b)
                lbl = self.block_card[b]
                dur, fp, err, _ = self.ptabs[lbl]["IO"]
                mt1 = meas_start + dur - 1
                rel_s = meas_start - t0
                rel_e = mt1 - t0
                if _charge_io(b, meas_start, mt1, ct, "MEAS_1Q"):
                    self.block_rel_ops[b].append((ct, rel_s, rel_e, fp))
                    self.non_mem_eps_terms.append((1, err))
                if b not in self.block_free_ct or self.block_free_ct[b] is not None:
                    self.block_free_ct[b] = ct
                max_end = max(max_end, mt1)

            cmin = max((self.ptabs[self.block_card[b]]["MEM"][0] for b in cyc_blocks), default=1) if hybrid else self.ptabs["_"]["MEM"][0]
            self.base_dur[ct] = max(t0 + cmin - 1, max_end) - t0 + 1
            self.cyc_magic_batches[ct] = sorted(mb_set)

        # Precompute block gap structure as tuples (ct_start, rel_s, ct_end, rel_e) where ct_start=None means tick 1, ct_end=None means D
        self.block_mem_info: Dict[str, Tuple[int, int, Decimal]] = {
            b: (self.ptabs[lbl]["MEM"][0], self.ptabs[lbl]["MEM"][1], self.ptabs[lbl]["MEM"][2])
            for b, lbl in self.block_card.items()
        }
        # Precompute base non-mem error sum
        self.base_non_mem_eps = self._error_sum(self.non_mem_eps_terms)

        # Precompute batch need_ct (propagated backward from consumers so feeders are prioritized accurately)
        self.batch_need_ct: Dict[str, int] = {}
        # Memoized min cycle index where any descendant batch is consumed
        ct_order = {ct: i for i, ct in enumerate(self.cycles_ct)}
        self.ct_order = ct_order

        def _need(bid: str) -> int:
            if bid in self.batch_need_ct:
                return self.batch_need_ct[bid]
            best = self.batch_first_ct.get(bid, self.cycles_ct[-1] if self.cycles_ct else 1)
            for cb in self.consumers_by_from.get(bid, []):
                nc = _need(cb)
                if ct_order.get(nc, 10**9) < ct_order.get(best, 10**9):
                    best = nc
            self.batch_need_ct[bid] = best
            return best

        for bid in self.batches:
            _need(bid)

        # Precompute topological order of batches sorted by (need_ct, batch_id)
        indeg: Dict[str, int] = {bid: len(self.feeders_by_to.get(bid, [])) for bid in self.batches}
        heap: List[Tuple[int, str]] = [(ct_order.get(self.batch_need_ct[bid], 10**9), bid) for bid, d in indeg.items() if d == 0]
        heapq.heapify(heap)
        self.topo_batches: List[str] = []
        while heap:
            _, bid = heapq.heappop(heap)
            self.topo_batches.append(bid)
            for cb in self.consumers_by_from.get(bid, []):
                indeg[cb] -= 1
                if indeg[cb] == 0:
                    heapq.heappush(heap, (ct_order.get(self.batch_need_ct[cb], 10**9), cb))

        # Precompute retry numerator (independent of D)
        self.retry_terms: List[Tuple[Fraction, int, int]] = []
        if hybrid:
            att_by_dig: Dict[str, Fraction] = defaultdict(Fraction)
            for fid, att in self.e_inj_attempts_by_factory.items():
                dig = self.cards[self.fac_card_lbl[fid]]["card_digest"]
                att_by_dig[dig] += att
            for lbl, cnt in self.direct_inj.items():
                inj_p = self.ptabs[lbl]["INJ"][3]
                p_acc = Decimal(str(inj_p["certified_error"].get("p_acc_lo", "1")))
                att_by_dig[self.cards[lbl]["card_digest"]] += Fraction(cnt) / Fraction(p_acc)
            for dig, att in att_by_dig.items():
                if att > 0:
                    d_inj, fp_inj, _, _ = self.ptabs[self.comp_by_dig[dig]]["INJ"]
                    self.retry_terms.append((att, d_inj, fp_inj))
        else:
            d_inj, fp_inj, _, _ = self.ptabs["_"]["INJ"]
            if self.e_inj_attempts > 0:
                self.retry_terms.append((self.e_inj_attempts, d_inj, fp_inj))

        # Precompute peak base compute occupancy and exact fixed-gap MEM count when shift is 0
        self.block_first_op_is_alloc: Dict[str, bool] = {}

        # Extract per-block sorted (ct, rel_s, rel_e) list once for fast gap sweep
        self.block_op_refs: Dict[str, List[Tuple[int, int, int]]] = {}
        for b, ops in self.block_rel_ops.items():
            self.block_op_refs[b] = sorted(
                ((ct, rs, re_) for ct, rs, re_, _ in ops),
                key=lambda x: (ct_order[x[0]], x[1], x[2]),
            )

    @staticmethod
    def _error_sum(terms: Sequence[Tuple[int, Decimal]]) -> Decimal:
        ordered = sorted(terms, key=lambda x: x[1])
        with localcontext() as ctx:
            ctx.rounding = ROUND_CEILING
            ctx.prec = PREC + 16
            tot = sum((Decimal(c) * v for c, v in ordered if c > 0 and v > 0), Decimal(0))
            ctx.prec = PREC
            return +tot

    def schedule(
        self,
        cap_by_factory: Dict[str, int],
        *,
        right_shift_buffers: bool = True,
    ) -> Tuple[Dict[int, int], Dict[str, Tuple[int, int, int]]]:
        """Coupled forward EDF list scheduler + optional backward right-shift buffer minimization.

        Returns `(new_cstarts, batch_assign)` where `batch_assign[bid] = (inst_idx, t_start_phys, t_done_phys)`.
        """
        free_at: Dict[str, List[Tuple[int, int]]] = {}
        for fid in self.fac_phys:
            k = max(1, int(cap_by_factory.get(fid, 1)))
            free_at[fid] = [(0, i) for i in range(k)]
            heapq.heapify(free_at[fid])

        scheduled: Dict[str, Tuple[int, int, int]] = {}  # bid -> (inst_idx, ts, td)
        inst_batches: Dict[Tuple[str, int], List[Tuple[int, int, str]]] = defaultdict(list)

        def _schedule_batch(bid: str, target_ready: int) -> Tuple[int, int, int]:
            if bid in scheduled:
                return scheduled[bid]
            # Recursively ensure all feeders are scheduled first
            feeders = self.feeders_by_to.get(bid, [])
            # Order feeders by their factory duration descending (longest pole first)
            feeder_list = sorted(feeders, key=lambda fb: (-self.fac_phys[str(self.batches[fb]["factory_id"])][0], fb))
            max_feed = 0
            for fb in feeder_list:
                _, _, ftd = _schedule_batch(fb, target_ready - self.fac_phys[str(self.batches[bid]["factory_id"])][0])
                if ftd > max_feed:
                    max_feed = ftd

            fid = str(self.batches[bid]["factory_id"])
            tr = self.fac_phys[fid][0]
            earliest_free, inst_idx = heapq.heappop(free_at[fid])
            ts = max(earliest_free, max_feed)
            td = ts + tr
            heapq.heappush(free_at[fid], (td, inst_idx))
            scheduled[bid] = (inst_idx, ts, td)
            inst_batches[(fid, inst_idx)].append((ts, td, bid))
            return scheduled[bid]

        new_cstarts: Dict[int, int] = {}
        shift = 0
        for ct in self.cycles_ct:
            req_t0 = self.base_t0[ct] + shift
            mbs = self.cyc_magic_batches[ct]
            if mbs:
                # Schedule unscheduled batches needed by this cycle
                mbs_sorted = sorted(mbs, key=lambda b: (-self.fac_phys[str(self.batches[b]["factory_id"])][0], b))
                for bid in mbs_sorted:
                    _, _, td = _schedule_batch(bid, req_t0 - 1)
                    if td + 1 > req_t0:
                        req_t0 = td + 1
            shift = req_t0 - self.base_t0[ct]
            new_cstarts[ct] = req_t0

        # Schedule any remaining batches not directly referenced by MAGIC_IN (should be none in valid DAG)
        for bid in self.topo_batches:
            if bid not in scheduled:
                _schedule_batch(bid, 1)

        if right_shift_buffers and scheduled:
            # Sort batches on each instance by t_start ascending
            next_on_inst: Dict[str, int] = {}
            for (fid, inst_idx), segs in inst_batches.items():
                segs.sort()
                for idx_s in range(len(segs) - 1):
                    next_on_inst[segs[idx_s][2]] = segs[idx_s + 1][0]

            # Reverse topological order for backward right-shift pass (2 passes propagate instance slack)
            for _ in range(2):
                moved = False
                for bid in reversed(self.topo_batches):
                    inst_idx, ts, td = scheduled[bid]
                    fid = str(self.batches[bid]["factory_id"])
                    tr = self.fac_phys[fid][0]
                    upper = None
                    if bid in self.batch_first_ct:
                        upper = new_cstarts[self.batch_first_ct[bid]] - 1
                    for cb in self.consumers_by_from.get(bid, []):
                        cts = scheduled[cb][1]
                        upper = cts if upper is None else min(upper, cts)
                    if bid in next_on_inst:
                        ni = next_on_inst[bid]
                        upper = ni if upper is None else min(upper, ni)
                    if upper is not None and upper > td:
                        new_td = upper
                        new_ts = new_td - tr
                        max_feed = max((scheduled[fb][2] for fb in self.feeders_by_to.get(bid, [])), default=0)
                        if new_ts < max_feed:
                            new_ts = max_feed
                            new_td = new_ts + tr
                        if new_td > td:
                            scheduled[bid] = (inst_idx, new_ts, new_td)
                            moved = True
                            segs = inst_batches[(fid, inst_idx)]
                            for idx_s, (_, _, sb) in enumerate(segs):
                                if sb == bid:
                                    segs[idx_s] = (new_ts, new_td, bid)
                                    if idx_s > 0:
                                        next_on_inst[segs[idx_s - 1][2]] = new_ts
                                    break
                if not moved:
                    break

        return new_cstarts, scheduled

    def evaluate_fast(
        self,
        cap_by_factory: Dict[str, int],
        *,
        right_shift_buffers: bool = True,
    ) -> Dict[str, Any]:
        """Exact fast evaluation of a cap vector (zero full witness copy)."""
        new_cstarts, scheduled = self.schedule(cap_by_factory, right_shift_buffers=right_shift_buffers)
        last_ct = self.cycles_ct[-1]
        D = new_cstarts[last_ct] + self.base_dur[last_ct] - 1

        occ_events: Dict[int, int] = defaultdict(int)
        fac_events: Dict[int, int] = defaultdict(int)
        copy_events: Dict[int, int] = defaultdict(int)
        mem_eps_terms: List[Tuple[int, Decimal]] = []

        # Fixed ops on blocks
        for b, ops in self.block_rel_ops.items():
            for ct, rs, re_, fp in ops:
                if fp > 0:
                    s = new_cstarts[ct] + rs
                    e = new_cstarts[ct] + re_
                    occ_events[s] += fp
                    occ_events[e + 1] -= fp
        for ct, rs, re_, fp in self.extra_rel_occ:
            if fp > 0:
                s = new_cstarts[ct] + rs
                e = new_cstarts[ct] + re_
                occ_events[s] += fp
                occ_events[e + 1] -= fp

        # Idle MEM gaps across every block's lifetime
        for b, b0_ct in self.block_alloc_ct.items():
            d_mem, fp_mem, err_mem = self.block_mem_info[b]
            b0 = 1 if b0_ct is None else new_cstarts[b0_ct]
            b1_ct = self.block_free_ct.get(b)
            b1 = D if b1_ct is None else new_cstarts[b1_ct] + self.base_dur[b1_ct] - 1
            # For block_free_ct != None, exact free tick is max end of IO_MEAS on b (already covered by op end!)
            op_refs = self.block_op_refs.get(b)
            if op_refs:
                cur = b0
                if b1_ct is not None:
                    last_end = max(new_cstarts[ct] + re_ for ct, _, re_ in op_refs)
                    b1 = max(b1, last_end)
                    # Actually for non-IO blocks, block_free is max(mt1) which is <= t_end_cyc; match program_timeline:
                    b1 = last_end
                prev_s = -1
                prev_e = -1
                for ct, rs, re_ in op_refs:
                    s = new_cstarts[ct] + rs
                    e = new_cstarts[ct] + re_
                    if prev_s < 0:
                        prev_s, prev_e = s, e
                    elif s > prev_e + 1:
                        if prev_s > cur:
                            gl = prev_s - cur
                            occ_events[cur] += fp_mem
                            occ_events[prev_s] -= fp_mem
                            mem_eps_terms.append((_ceil_div(gl, d_mem), err_mem))
                        cur = max(cur, prev_e + 1)
                        prev_s, prev_e = s, e
                    else:
                        if e > prev_e:
                            prev_e = e
                if prev_s > cur:
                    gl = prev_s - cur
                    occ_events[cur] += fp_mem
                    occ_events[prev_s] -= fp_mem
                    mem_eps_terms.append((_ceil_div(gl, d_mem), err_mem))
                cur = max(cur, prev_e + 1)
                if cur <= b1:
                    gl = b1 - cur + 1
                    occ_events[cur] += fp_mem
                    occ_events[b1 + 1] -= fp_mem
                    mem_eps_terms.append((_ceil_div(gl, d_mem), err_mem))
            elif b1 >= b0:
                gl = b1 - b0 + 1
                occ_events[b0] += fp_mem
                occ_events[b1 + 1] -= fp_mem
                mem_eps_terms.append((_ceil_div(gl, d_mem), err_mem))

        # Buffer MEM waits
        seen_buf: Set[Tuple[str, int, Any]] = set()
        buf_wait_ticks = 0
        for bid, si, sl, ct, out_lbl in self.magic_uses:
            t_use = new_cstarts[ct]
            _, _, td = scheduled[bid]
            if t_use > td + 1:
                if (bid, si, sl) in seen_buf:
                    continue
                seen_buf.add((bid, si, sl))
                wt = t_use - (td + 1)
                buf_wait_ticks += wt
                d_m, fp_m, e_m = self.ptabs[out_lbl]["MEM"][:3]
                occ_events[td + 1] += fp_m
                occ_events[t_use] -= fp_m
                mem_eps_terms.append((_ceil_div(wt, d_m), e_m))

        # Standing factory intervals
        for bid, (_, ts, td) in scheduled.items():
            fid = str(self.batches[bid]["factory_id"])
            wp = self.fac_phys[fid][1]
            if td > ts:
                fac_events[ts + 1] += wp
                fac_events[td + 1] -= wp
                copy_events[ts + 1] += 1
                copy_events[td + 1] -= 1

        # retry reserve
        inj_retry_q = 0
        for att, d_inj, fp_inj in self.retry_terms:
            inj_retry_q += _ceil_frac(att * d_inj / D) * fp_inj

        # Present factory charge
        q_fac_present = 0
        for fid, (tr, wp) in self.fac_phys.items():
            ea = self.e_a_by_factory.get(fid, Fraction(0))
            if ea > 0:
                q_fac_present += _ceil_frac(ea * tr / D) * wp

        # Compute peaks
        all_t = sorted(set(occ_events) | set(fac_events))
        cur_c = 0
        cur_f = 0
        q_comp = 0
        q_comb = 0
        peak_tick = 1
        for tk in all_t:
            if 1 <= tk <= D:
                cur_c += occ_events.get(tk, 0)
                cur_f += fac_events.get(tk, 0)
                if cur_c > q_comp:
                    q_comp = cur_c
                if cur_c + cur_f > q_comb:
                    q_comb = cur_c + cur_f
                    peak_tick = tk

        cur_cp = 0
        peak_cp = 0
        for tk in sorted(copy_events):
            if 1 <= tk <= D:
                cur_cp += copy_events[tk]
                if cur_cp > peak_cp:
                    peak_cp = cur_cp

        cur_fq = 0
        peak_fq = 0
        for tk in sorted(fac_events):
            if 1 <= tk <= D:
                cur_fq += fac_events[tk]
                if cur_fq > peak_fq:
                    peak_fq = cur_fq

        eps_prog = self._error_sum(self.non_mem_eps_terms + mem_eps_terms)
        eps_total = self._error_sum([(1, eps_prog), (1, self.eps_fac_base)])
        q_present = q_comp + q_fac_present + inj_retry_q
        q_timeline = q_comb + inj_retry_q
        return {
            "cap_by_factory": {k: int(cap_by_factory[k]) for k in sorted(cap_by_factory)},
            "right_shift_buffers": right_shift_buffers,
            "D_ticks": D,
            "Q_comp_peak": q_comp,
            "Q_fac_present": q_fac_present,
            "Q_inj_retry_peak": inj_retry_q,
            "Q_peak_present": q_present,
            "V_phys_present": q_present * D,
            "Q_peak_timeline": q_timeline,
            "V_phys_timeline": q_timeline * D,
            "peak_tick": peak_tick,
            "peak_concurrent_copies": peak_cp,
            "peak_factory_qubits": peak_fq,
            "buffer_wait_ticks": buf_wait_ticks,
            "eps_total": str(eps_total),
            "feasible": eps_total <= self.target_eps,
        }


def materialize_relifted(
    comp: Dict[str, Any],
    dag: Dict[str, Any],
    model: FastTimelineModel,
    cap_by_factory: Dict[str, int],
    *,
    right_shift_buffers: bool = True,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Materialize a valid `(compute, dag)` pair with explicit `instances`, `t_start_phys`, `t_done_phys`."""
    new_cstarts, scheduled = model.schedule(cap_by_factory, right_shift_buffers=right_shift_buffers)
    comp_out = copy.deepcopy(comp)
    dag_out = copy.deepcopy(dag)
    phys = comp_out["physical"]
    old_cstarts = phys["cycle_start_tick"]
    old_ppm_ops = phys.get("ppm_ops") or {}

    out_cstarts: Dict[str, int] = {}
    out_ppm_ops: Dict[str, List[Dict[str, Any]]] = {}
    for ct in model.cycles_ct:
        sct = str(ct)
        old_t0 = int(old_cstarts[sct] if sct in old_cstarts else old_cstarts[ct])
        new_t0 = new_cstarts[ct]
        delta = new_t0 - old_t0
        out_cstarts[sct] = new_t0
        if sct in old_ppm_ops:
            plist = []
            for pmeta in old_ppm_ops[sct]:
                pm = copy.deepcopy(pmeta)
                if "t_start" in pm:
                    pm["t_start"] = int(pm["t_start"]) + delta
                else:
                    pm["t_start"] = new_t0
                plist.append(pm)
            out_ppm_ops[sct] = plist

    phys["cycle_start_tick"] = out_cstarts
    phys["ppm_ops"] = out_ppm_ops

    # Build explicit instances list containing only actually used instances (compact!)
    used_insts: Dict[str, Set[int]] = defaultdict(set)
    for bid, (inst_idx, _, _) in scheduled.items():
        fid = str(model.batches[bid]["factory_id"])
        used_insts[fid].add(inst_idx)

    inst_list: List[Dict[str, str]] = []
    inst_name_map: Dict[Tuple[str, int], str] = {}
    for fid in sorted(used_insts):
        for new_idx, old_idx in enumerate(sorted(used_insts[fid])):
            iid = f"{fid}__i{new_idx}"
            inst_name_map[(fid, old_idx)] = iid
            inst_list.append({"instance_id": iid, "factory_id": fid})

    dag_out["instances"] = inst_list
    for b in dag_out.get("batches", []):
        bid = str(b["batch_id"])
        fid = str(b["factory_id"])
        inst_idx, ts, td = scheduled[bid]
        b["instance"] = inst_name_map[(fid, inst_idx)]
        b["t_start_phys"] = ts
        b["t_done_phys"] = td
        # Preserve original logical `t_done` (dag_cost_audit checks logical `t_use >= t_done + 1`).

    # For FastTimelineModel we also support upgrading a v1 or v2 card set cleanly via _compute_cycle_shifts_for_cards
    # (zero duplicate logic in callers).
    return comp_out, dag_out


def generate_cap_candidates(
    batches_by_fac: Dict[str, int],
    peak_by_fac: Dict[str, int],
    charged_by_fac: Dict[str, int],
    t_run_by_fac: Dict[str, int],
    d0: int,
) -> List[Dict[str, int]]:
    """Generate a rich, deterministic set of factory-cap vectors from 1 up to present peak concurrency."""
    fids = sorted(k for k, b in batches_by_fac.items() if b > 0)
    if not fids:
        return [{}]
    max_cap = {f: max(1, int(peak_by_fac.get(f, batches_by_fac[f]))) for f in fids}
    seen: Set[Tuple[Tuple[str, int], ...]] = set()
    cands: List[Dict[str, int]] = []

    def _add(cap: Dict[str, int]) -> None:
        norm = {f: max(1, min(max_cap[f], int(cap.get(f, 1)))) for f in fids}
        key = tuple((f, norm[f]) for f in fids)
        if key not in seen:
            seen.add(key)
            cands.append(norm)

    # Always include all-1 and all-peak
    _add({f: 1 for f in fids})
    _add(dict(max_cap))
    _add({f: max(1, int(charged_by_fac.get(f, 1))) for f in fids})

    # Uniform cap grid (1..24 + log steps)
    uni_vals: Set[int] = set(range(1, min(25, max(max_cap.values()) + 1)))
    m_hi = max(max_cap.values())
    v = 1
    while v < m_hi:
        uni_vals.add(v)
        for mult in (12, 15, 18):
            nxt = (v * mult + 9) // 10
            if nxt <= m_hi:
                uni_vals.add(nxt)
        v = max(v + 1, v * 2)
    uni_vals.add(m_hi)
    for k in sorted(uni_vals):
        _add({f: k for f in fids})

    # Throughput-matched caps across target durations D_target = gamma * D0 (gamma from 0.5 to 20)
    if len(fids) > 1:
        num_dens = [(5, 10), (7, 10), (8, 10), (9, 10), (1, 1), (11, 10), (12, 10), (13, 10), (15, 10),
                    (17, 10), (2, 1), (25, 10), (3, 1), (35, 10), (4, 1), (5, 1), (6, 1), (8, 1), (10, 1),
                    (12, 1), (16, 1), (20, 1), (30, 1), (50, 1)]
        for num, den in num_dens:
            dt = max(1, (d0 * num + den - 1) // den)
            _add({f: _ceil_div(batches_by_fac[f] * t_run_by_fac[f], dt) for f in fids})
        # Also scale around charged_copies
        for num, den in [(2, 10), (3, 10), (5, 10), (7, 10), (8, 10), (9, 10), (1, 1), (12, 10), (15, 10), (2, 1), (3, 1)]:
            _add({f: max(1, (max(1, charged_by_fac.get(f, 1)) * num + den - 1) // den) for f in fids})
        # Proportional to peak_copies
        for num, den in [(1, 20), (1, 10), (15, 100), (2, 10), (3, 10), (5, 10), (7, 10)]:
            _add({f: max(1, (max_cap[f] * num + den - 1) // den) for f in fids})

    return cands


def optimize_factory_caps(
    model: FastTimelineModel,
    peak_by_fac: Dict[str, int],
    charged_by_fac: Dict[str, int],
    *,
    max_coord_rounds: int = 3,
) -> Tuple[Optional[Dict[str, Any]], Dict[str, Any], int]:
    """Find the lowest-`V_phys_timeline` feasible cap vector (and best overall even if infeasible).

    Returns `(best_feasible_or_none, best_any, n_evaluated)`.
    """
    batches_by_fac: Dict[str, int] = defaultdict(int)
    for b in model.batches.values():
        batches_by_fac[str(b["factory_id"])] += 1
    t_run_by_fac = {fid: tr for fid, (tr, _) in model.fac_phys.items()}
    d0 = model.base_t0[model.cycles_ct[-1]] + model.base_dur[model.cycles_ct[-1]] - 1
    cands = generate_cap_candidates(batches_by_fac, peak_by_fac, charged_by_fac, t_run_by_fac, d0)

    cache: Dict[Tuple[Tuple[Tuple[str, int], ...], bool], Dict[str, Any]] = {}

    def _eval(cap: Dict[str, int], rshift: bool = True) -> Dict[str, Any]:
        key = (tuple((f, int(cap[f])) for f in sorted(cap)), rshift)
        if key not in cache:
            cache[key] = model.evaluate_fast(cap, right_shift_buffers=rshift)
        return cache[key]

    best_feas: Optional[Dict[str, Any]] = None
    best_any: Optional[Dict[str, Any]] = None

    def _consider(res: Dict[str, Any]) -> None:
        nonlocal best_feas, best_any
        rk = (res["V_phys_timeline"], res["D_ticks"], res["Q_peak_timeline"])
        if best_any is None or rk < (best_any["V_phys_timeline"], best_any["D_ticks"], best_any["Q_peak_timeline"]):
            best_any = res
        if res["feasible"]:
            if best_feas is None or rk < (best_feas["V_phys_timeline"], best_feas["D_ticks"], best_feas["Q_peak_timeline"]):
                best_feas = res

    for cap in cands:
        _consider(_eval(cap, True))

    # Local integer refinement / coordinate descent around the best feasible (or best any) vector
    fids = sorted(k for k, b in batches_by_fac.items() if b > 0)
    max_cap = {f: max(1, int(peak_by_fac.get(f, batches_by_fac[f]))) for f in fids}
    anchor = best_feas if best_feas is not None else best_any
    if anchor is not None and fids:
        cur_cap = dict(anchor["cap_by_factory"])
        for _ in range(max_coord_rounds):
            improved = False
            for f in fids:
                k0 = cur_cap[f]
                trials: Set[int] = set()
                # Check small integer neighbors + geometric neighbors
                for delta in (-4, -3, -2, -1, 1, 2, 3, 4):
                    kn = k0 + delta
                    if 1 <= kn <= max_cap[f]:
                        trials.add(kn)
                for num, den in [(1, 2), (2, 3), (4, 5), (9, 10), (11, 10), (5, 4), (3, 2), (2, 1)]:
                    kn = max(1, min(max_cap[f], (k0 * num + den - 1) // den))
                    trials.add(kn)
                for kn in sorted(trials):
                    if kn == k0:
                        continue
                    tc = dict(cur_cap)
                    tc[f] = kn
                    res = _eval(tc, True)
                    prev_best = best_feas if best_feas is not None else best_any
                    _consider(res)
                    now_best = best_feas if best_feas is not None else best_any
                    if now_best is not prev_best and now_best is res:
                        cur_cap = dict(res["cap_by_factory"])
                        k0 = cur_cap[f]
                        improved = True
            if not improved:
                break

        # Also check right_shift_buffers=False on the winning vector just in case
        _consider(_eval(cur_cap, False))

    assert best_any is not None
    return best_feas, best_any, len(cache)
