#!/usr/bin/env python3
"""Unit and P0-P6 acceptance tests for `ftqc_cards.priced.uhr_hybrid_compiler`."""
from __future__ import annotations

import ast
import sys
import unittest
from pathlib import Path
from typing import Any, Dict, List, Tuple

HERE = Path(__file__).resolve().parent
TOOLS_DIR = HERE.parents[1]
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from ftqc_cards.priced import uhr_hybrid_compiler as uhc


def _make_surf_card(card_id: str = "surf_test", digest: str = "a" * 64, fp: int = 721) -> Dict[str, Any]:
    return {
        "schema_version": "uhr-ftqc-card-v1",
        "card_id": card_id,
        "card_digest": digest,
        "contract": "free/sd/p=1e-3/latency=10",
        "family": "surface",
        "board_eligibility": ["measured"],
        "block": {"k": 1},
        "primitives": [
            {"primitive": "MEM", "evidence_tier": "measured", "duration_ticks": 114, "footprint_qubits": fp, "certified_error": {"measured_upper": "0.00000007"}},
            {"primitive": "IO", "evidence_tier": "measured", "duration_ticks": 120, "footprint_qubits": fp, "certified_error": {"measured_upper": "0.0000001"}},
            {"primitive": "PPM_IN", "evidence_tier": "measured", "duration_ticks": 120, "footprint_qubits": fp, "certified_error": {"measured_upper": "0.0000001"}},
            {"primitive": "PPM_X", "evidence_tier": "measured", "duration_ticks": 120, "footprint_qubits": 2 * fp, "routing_tile_qubits": fp, "certified_error": {"measured_upper": "0.0000002"}},
            {"primitive": "INJ", "evidence_tier": "measured", "duration_ticks": 100, "footprint_qubits": fp, "certified_error": {"measured_upper": "0.001"}},
        ],
    }


def _make_uhr_card(card_id: str = "uhr_test", digest: str = "b" * 64, k: int = 4, fp: int = 576) -> Dict[str, Any]:
    return {
        "schema_version": "uhr-ftqc-card-v1",
        "card_id": card_id,
        "card_digest": digest,
        "contract": "free/sd/p=1e-3/latency=10",
        "family": "bb",
        "board_eligibility": ["measured"],
        "block": {"k": k},
        "primitives": [
            {"primitive": "MEM", "evidence_tier": "measured", "duration_ticks": 162, "footprint_qubits": fp, "certified_error": {"measured_upper": "0.000002"}},
            {"primitive": "IO", "evidence_tier": "measured", "duration_ticks": 162, "footprint_qubits": fp, "certified_error": {"measured_upper": "0.000004"}},
        ],
    }


def _make_iface_card(uhr_card: Dict[str, Any], surf_card: Dict[str, Any], *, slots_a: tuple[int, ...] = (0,), dur: int = 254, fp: int = 1640) -> Dict[str, Any]:
    ctxs = [
        {
            "context_id": f"s{s}_zz_z",
            "basis": "Z",
            "check": "outcome",
            "operator_classes": {"A": {"slot": s, "basis": "Z"}, "B": {"slot": 0, "basis": "Z"}},
        }
        for s in slots_a
    ]
    return {
        "schema_version": "uhr-ftqc-interface-v1",
        "card_id": "iface_test",
        "card_digest": "c" * 64,
        "contract": "free/sd/p=1e-3/latency=10",
        "parties": {
            "A": {"card_id": uhr_card["card_id"], "card_digest": uhr_card["card_digest"]},
            "B": {"card_id": surf_card["card_id"], "card_digest": surf_card["card_digest"]},
        },
        "primitives": [
            {
                "primitive": "PPM_X",
                "evidence_tier": "measured",
                "duration_ticks": dur,
                "footprint_qubits": fp,
                "routing_tile_qubits": fp - 576 - 721,
                "certified_error": {"measured_upper": "0.0001"},
                "contexts": ctxs,
            }
        ],
    }


def _attach_surf_physical(comp: Dict[str, Any], surf: Dict[str, Any], all_qs: List[str]) -> Dict[str, Any]:
    blocks = {f"b_{q}": {"card": "surf", "role": "compute", "coord": [i, 0]} for i, q in enumerate(all_qs)}
    q2b = {q: {"block": f"b_{q}", "slot": 0} for q in all_qs}
    starts: Dict[str, int] = {}
    ppm_ops: Dict[str, List[Dict[str, Any]]] = {}
    t_cur = 1
    for cyc in comp["cycles"]:
        ct = str(cyc["t"])
        starts[ct] = t_cur
        ppm_ops[ct] = [{"routing_tiles": []} for _ in cyc.get("ppms", [])]
        t_cur += 120
    comp["physical"] = {
        "schema": "uhr-ftqc-physical-v2",
        "cards": {"surf": {"card_id": surf["card_id"], "card_digest": surf["card_digest"]}},
        "blocks": blocks,
        "qubit_to_block": q2b,
        "cycle_start_tick": starts,
        "ppm_ops": ppm_ops,
        "transfers": [],
    }
    return comp


def _dense_peak_with_transfers(comp: Dict[str, Any], cards: Dict[str, Dict[str, Any]]) -> Tuple[int, int]:
    """Independent dense peak occupancy check including storage blocks and transfers."""
    import copy as _copy
    comp_s = _copy.deepcopy(comp)
    phys = comp_s["physical"]
    blocks = phys["blocks"]
    prims = {lbl: uhc._prim_map(c) for lbl, c in cards.items() if "primitives" in c}
    blk_alloc: Dict[str, int] = {}
    blk_free: Dict[str, int] = {}
    for q in uhc._flatten_io(comp_s["io_qubits"]):
        b = str(phys["qubit_to_block"][q]["block"])
        if blocks[b].get("role") == "storage":
            blk_alloc[b] = 1
    for xf in phys.get("transfers", []):
        phys["qubit_to_block"][str(xf["q"])] = {"block": str(xf["to_block"]), "slot": int(xf["to_slot"])}
    q_comp, _, d_ticks = uhc.compute_comp_waveform(comp_s, cards)
    q_tot = list(q_comp)
    for xf in phys.get("transfers", []):
        sb = str(xf["from_block"])
        cb = str(xf["to_block"])
        tx = int(xf["t_start"])
        d_io_u, fp_io_u, _ = uhc._prim_tuple(prims[blocks[sb]["card"]]["IO"])
        d_io_s, fp_io_s, _ = uhc._prim_tuple(prims[blocks[cb]["card"]]["IO"])
        _, fp_s, _ = uhc._prim_tuple(prims[blocks[cb]["card"]]["MEM"])
        d_x, fp_x, _ = uhc._prim_tuple(prims[xf["via"]]["PPM_X"])
        cross_card = cards[blocks[sb]["card"]]["card_digest"] != cards[blocks[cb]["card"]]["card_digest"]
        d_max = 0 if cross_card else max(d_io_u, d_io_s)
        tx_end = tx + d_max + d_x - 1
        blk_alloc[sb] = min(blk_alloc.get(sb, tx), tx)
        blk_free[sb] = max(blk_free.get(sb, 0), tx_end)
        # Subtract surface idle MEM before q arrives on surface at tx_end + 1
        for t in range(1, min(d_ticks, tx_end) + 1):
            q_tot[t] -= fp_s
        if not cross_card:
            for t in range(tx, min(d_ticks, tx + d_io_u - 1) + 1):
                q_tot[t] += fp_io_u
            for t in range(tx, min(d_ticks, tx + d_io_s - 1) + 1):
                q_tot[t] += fp_io_s
        for t in range(tx + d_max, min(d_ticks, tx_end) + 1):
            q_tot[t] += fp_x
    for b, bm in blocks.items():
        if bm.get("role") == "storage" and b in blk_alloc:
            _, fp_u, _ = uhc._prim_tuple(prims[bm["card"]]["MEM"])
            b1 = blk_free.get(b, d_ticks)
            for t in range(blk_alloc[b], min(d_ticks, b1) + 1):
                q_tot[t] += fp_u
    return max(q_tot[1:d_ticks + 1], default=0), d_ticks


def _planted_valley_program(surf: Dict[str, Any]) -> tuple[Dict[str, Any], Dict[str, Any]]:
    """Construct a synthetic program with a clear valley before a high-footprint peak."""
    io_x = [f"p{i}" for i in range(4)]
    io_y = [f"y{i}" for i in range(4)]
    cycles = [
        {"t": 1, "alloc": [{"op": "INIT", "q": f"a{i}"} for i in range(2)]},
        {"t": 2, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m1"}]},
        {"t": 3, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m2"}]},
        {"t": 4, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m3"}]},
        {"t": 5, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m4"}]},
        {"t": 6, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m5"}]},
        {"t": 7, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m6"}]},
        {"t": 8, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m7"}]},
        {"t": 9, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m8"}]},
        {"t": 10, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m9"}]},
        {"t": 11, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m10"}]},
        {"t": 12, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m11"}]},
        {"t": 13, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m12"}]},
        {"t": 14, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m13"}]},
        {"t": 15, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m14"}]},
        {"t": 16, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m15"}]},
        {"t": 17, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m16"}]},
        {"t": 18, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": "m17"}]},
        {"t": 19, "alloc": [{"op": "INIT", "q": f"b{i}"} for i in range(6)]},
        {"t": 20, "ppms": [{"op": "PPM", "pauli": {f"p{i}": "Z", f"b{i}": "Z"}, "out": f"q{i}"} for i in range(4)]},
        {"t": 21, "meas": [{"op": "MEAS_1Q", "q": f"a{i}", "basis": "X", "out": f"ma{i}"} for i in range(2)]
         + [{"op": "MEAS_1Q", "q": f"b{i}", "basis": "X", "out": f"mb{i}"} for i in range(6)]},
    ]
    all_qs = io_x + io_y + [f"a{i}" for i in range(2)] + [f"b{i}" for i in range(6)]
    comp = {
        "benchmark_id": "planted_valley",
        "io_qubits": {"X": io_x, "Y": io_y},
        "T_comp": len(cycles),
        "cycles": cycles,
    }
    return _attach_surf_physical(comp, surf, all_qs), {"factories": [], "batches": [], "inter_stage_links": []}


def _slot0_program(surf: Dict[str, Any], basis: str = "X", *, second_touch: bool = False, share_qs: bool = False) -> tuple[Dict[str, Any], Dict[str, Any]]:
    ppms = [{"op": "PPM", "pauli": {"u0": basis, "s0": basis}, "out": "z0"}]
    if share_qs:
        ppms.append({"op": "PPM", "pauli": {"u1": basis, "s0": basis}, "out": "z1"})
    cycles = [
        {"t": 1, "pre_clif": [{"op": "LOCAL_CLIF", "q": "u0", "gate": "S"}], "ppms": ppms, "post_clif": [{"op": "LOCAL_CLIF", "q": "u0", "gate": "S"}]},
    ]
    if second_touch:
        cycles.append({"t": 2, "ppms": [{"op": "PPM", "pauli": {"u0": "Z", "s0": "Z"}, "out": "z2"}]})
    io_x = ["u0", "s0"] + (["u1"] if share_qs else [])
    comp = {"benchmark_id": "slot0_synth", "io_qubits": {"X": io_x}, "T_comp": len(cycles), "cycles": cycles}
    return _attach_surf_physical(comp, surf, io_x), {"factories": [], "batches": [], "inter_stage_links": []}


def _check_ast_node_clean(test: unittest.TestCase, node: ast.AST, label: str) -> None:
    for sub in ast.walk(node):
        if isinstance(sub, ast.Constant) and isinstance(sub.value, (float, complex)):
            test.fail(f"{label}: forbidden float/complex literal at line {sub.lineno}: {sub.value!r}")
        if isinstance(sub, ast.Div):
            test.fail(f"{label}: forbidden ast.Div at line {sub.lineno}")
        if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Name) and sub.func.id == "float":
            test.fail(f"{label}: forbidden float() call at line {sub.lineno}")


class TestUhrHybridCompiler(unittest.TestCase):
    def test_p0_zero_float_zero_div(self) -> None:
        src = (HERE / "uhr_hybrid_compiler.py").read_text(encoding="utf-8")
        _check_ast_node_clean(self, ast.parse(src), "uhr_hybrid_compiler.py")
        ce_path = TOOLS_DIR / "ftqc_cards" / "uhr" / "competition_export.py"
        if ce_path.is_file():
            ce_tree = ast.parse(ce_path.read_text(encoding="utf-8"))
            target_fns = {"_reduce_coset_weight_multistart", "export_uhr_surface_multislot_interface_card"}
            found = set()
            for node in ce_tree.body:
                if isinstance(node, ast.FunctionDef) and node.name in target_fns:
                    found.add(node.name)
                    _check_ast_node_clean(self, node, f"competition_export.py:{node.name}")
            self.assertEqual(found, target_fns)

    def test_p1_planted_valley_win_and_p3_equal_d(self) -> None:
        surf = _make_surf_card(fp=721)
        uhr = _make_uhr_card(k=4, fp=576)
        iface = _make_iface_card(uhr, surf, slots_a=(0, 1, 2, 3), dur=254, fp=1640)
        comp, dag = _planted_valley_program(surf)
        c_hyb, _, cards_h, m_hyb = uhc.compile_uhr_storage_hybrid(
            comp, dag, surf, uhr, iface, ["p0", "p1", "p2", "p3"], factory_mode="none"
        )
        c_ctrl, _, base_cards, d_ctrl = uhc.compile_matched_surface_control(
            comp, dag, surf, factory_mode="none", target_d_ticks=m_hyb["d_ticks"]
        )
        _, q_pk_ctrl, d_ctrl_wf = uhc.compute_comp_waveform(c_ctrl, base_cards)
        q_pk_hyb, d_hyb = _dense_peak_with_transfers(c_hyb, cards_h)
        self.assertEqual(m_hyb["disclosure_tier"], "tier_b_multislot_certified")
        self.assertTrue(m_hyb["all_slots_certified"])
        self.assertEqual(len(c_hyb["physical"]["transfers"]), 4)
        self.assertEqual(d_hyb, d_ctrl)
        self.assertEqual(d_hyb, d_ctrl_wf)
        self.assertEqual(m_hyb["d_ticks"], d_ctrl)
        # Transfers clear peak in planted valley; all 4 surface patches sit on 1 UHR block during peak!
        # Verify exact peak delta equals 4*721 - 576? Wait: all 4 qubits must transfer BEFORE cycle 20 peak,
        # so during cycle 19..20 peak they are already on surface! Check exact valley saving vs peak!
        self.assertEqual(c_hyb["physical"]["schema"], "uhr-ftqc-physical-v2")
        # In this synthetic program, y0..y3 stay on surface and p0..p3 leave UHR before cycle 20;
        # verify exact dense peak equality with no extra spikes above cycle 20 baseline!
        self.assertEqual(q_pk_hyb, q_pk_ctrl)
        # Now park y0..y3 instead (never touched until D) -> pure analytical 4*721 - 576 saving at peak!
        # Add a final cycle touching y0..y3 at end? They remain parked on uhr_s0 across the peak!
        comp_y, dag_y = _planted_valley_program(surf)
        comp_y["cycles"].append({"t": 22, "ppms": [{"op": "PPM", "pauli": {f"y{i}": "Z", "a0": "Z"}, "out": f"yy{i}"} for i in range(4)]})
        # Use a late peak at cycle 20 by adding extra scratch b6..b11 only at cycle 20
        comp_y["cycles"][18]["alloc"].extend({"op": "INIT", "q": f"b{i}"} for i in range(6, 12))
        comp_y["cycles"][20]["meas"].extend({"op": "MEAS_1Q", "q": f"b{i}", "basis": "X", "out": f"mb{i}"} for i in range(6, 12))
        all_y = [f"p{i}" for i in range(4)] + [f"y{i}" for i in range(4)] + [f"a{i}" for i in range(2)] + [f"b{i}" for i in range(12)]
        _attach_surf_physical(comp_y, surf, all_y)
        # Give y0..y3 transfers after cycle 20? Add 20 idle cycles between 21 and 22 so transfer fits after peak!
        c22 = comp_y["cycles"].pop()
        for idx in range(22, 42):
            comp_y["cycles"].append({"t": idx, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": f"pad{idx}"}]})
        c22["t"] = 42
        comp_y["cycles"].append(c22)
        comp_y["T_comp"] = len(comp_y["cycles"])
        _attach_surf_physical(comp_y, surf, all_y)
        ch_y, _, ch_cards, my = uhc.compile_uhr_storage_hybrid(
            comp_y, dag_y, surf, uhr, iface, [f"y{i}" for i in range(4)], factory_mode="none"
        )
        cc_y, _, bc_y, _ = uhc.compile_matched_surface_control(
            comp_y, dag_y, surf, factory_mode="none", target_d_ticks=my["d_ticks"]
        )
        _, pk_cy, dc_y = uhc.compute_comp_waveform(cc_y, bc_y)
        pk_hy, dh_y = _dense_peak_with_transfers(ch_y, ch_cards)
        self.assertEqual(dh_y, dc_y)
        # Exact analytical P1 recovery at fixed D_ticks: 4 * 721 - 576 = 2308 qubits saved!
        self.assertEqual(pk_cy - pk_hy, 4 * 721 - 576)
        self.assertEqual(my["raw_delta_q"], 4 * 721 - 576)

    def test_p2_deliberate_corruptions(self) -> None:
        surf = _make_surf_card()
        uhr = _make_uhr_card(k=4, fp=576)
        bad_uhr = _make_uhr_card(digest="9" * 64)
        iface = _make_iface_card(uhr, surf, slots_a=(0,))
        comp, dag = _planted_valley_program(surf)
        with self.assertRaisesRegex(ValueError, "digest"):
            uhc.compile_uhr_storage_hybrid(comp, dag, surf, bad_uhr, iface, ["p0", "p1", "p2", "p3"], factory_mode="none")
        bad_surf = dict(surf, contract="grid/sd/p=1e-3/latency=10")
        with self.assertRaisesRegex(ValueError, "contract"):
            uhc.compile_uhr_storage_hybrid(comp, dag, bad_surf, uhr, iface, ["p0", "p1", "p2", "p3"], factory_mode="none")
        with self.assertRaisesRegex(ValueError, "persistent I/O"):
            uhc.compile_uhr_storage_hybrid(comp, dag, surf, uhr, iface, ["a0", "p0", "p1", "p2"], factory_mode="none")
        big_uhr = _make_uhr_card(k=4, fp=900)
        iface_big = _make_iface_card(big_uhr, surf, slots_a=(0,))
        with self.assertRaisesRegex(ValueError, "positive raw qubit savings"):
            uhc.compile_uhr_storage_hybrid(comp, dag, surf, big_uhr, iface_big, ["p0"], factory_mode="none")
        cxz, dxz = _slot0_program(surf, basis="X")
        cxz["cycles"][0]["ppms"][0]["pauli"]["s0"] = "Z"
        with self.assertRaisesRegex(ValueError, "Unsupported basis pair"):
            uhc.compile_slot0_zz_hybrid(cxz, dxz, surf, uhr, iface, ["u0"], factory_mode="none")
        c2, d2 = _slot0_program(surf, basis="Z", second_touch=True)
        with self.assertRaisesRegex(ValueError, "touched 2 times"):
            uhc.compile_slot0_zz_hybrid(c2, d2, surf, uhr, iface, ["u0"], factory_mode="none")
        cs, ds = _slot0_program(surf, basis="X", share_qs=True)
        with self.assertRaisesRegex(ValueError, "shares qubit"):
            uhc.compile_slot0_zz_hybrid(cs, ds, surf, uhr, iface, ["u0", "u1"], factory_mode="none")
        iface_s1 = _make_iface_card(uhr, surf, slots_a=(1,))
        c1, d1 = _slot0_program(surf, basis="Z")
        with self.assertRaisesRegex(ValueError, "slot=0 Z-Z"):
            uhc.compile_slot0_zz_hybrid(c1, d1, surf, uhr, iface_s1, ["u0"], factory_mode="none")

    def test_slot0_touch_contract(self) -> None:
        surf = _make_surf_card()
        uhr = _make_uhr_card(k=4, fp=576)
        iface = _make_iface_card(uhr, surf, slots_a=(0,))
        comp, dag = _slot0_program(surf, basis="Z", second_touch=True)

        def compile_with(count):
            return uhc.compile_slot0_zz_hybrid(
                comp, dag, surf, uhr, iface, ["u0"], factory_mode="none", required_touches=count
            )

        compiled, _, _, meta = compile_with(2)
        self.assertEqual(meta["transfers"], 0)
        self.assertEqual([compiled["physical"]["ppm_ops"][t][0]["via"] for t in ("1", "2")], ["iface", "iface"])
        for invalid in (0, -1, True, "2"):
            with self.assertRaisesRegex(ValueError, "positive integer"):
                compile_with(invalid)
        with self.assertRaisesRegex(ValueError, "expected exactly 3"):
            compile_with(3)
        comp["cycles"][0]["ppms"].append(comp["cycles"][1]["ppms"].pop())
        with self.assertRaisesRegex(ValueError, "Repeated link"):
            compile_with(2)

    def test_c2_h_conjugation_order(self) -> None:
        surf = _make_surf_card()
        uhr = _make_uhr_card(k=4, fp=576)
        iface = _make_iface_card(uhr, surf, slots_a=(0,))
        comp, dag = _slot0_program(surf, basis="X")
        c_h, _, _, meta = uhc.compile_slot0_zz_hybrid(comp, dag, surf, uhr, iface, ["u0"], factory_mode="none")
        self.assertEqual(meta["disclosure_tier"], "strict_slot0_no_transfers")
        self.assertEqual(meta["transfers"], 0)
        cyc = c_h["cycles"][0]
        self.assertEqual([(g["q"], g["gate"]) for g in cyc["pre_clif"]], [("u0", "S"), ("u0", "H"), ("s0", "H")])
        self.assertEqual([(g["q"], g["gate"]) for g in cyc["post_clif"]], [("u0", "H"), ("s0", "H"), ("u0", "S")])
        self.assertEqual(cyc["ppms"][0]["pauli"], {"u0": "Z", "s0": "Z"})
        self.assertEqual(c_h["physical"]["ppm_ops"]["1"][0]["via"], "iface")

    def test_blk_freed_at_late_transfer_extension(self) -> None:
        """Earlier-first-use qubit pushed later than later-first-use qubit extends blk_freed_at cleanly."""
        surf = _make_surf_card(fp=721)
        uhr = _make_uhr_card(k=4, fp=576)
        iface = _make_iface_card(uhr, surf, slots_a=(0, 1), dur=254, fp=1640)
        # p0 used early (after early peak at cycle 10), p1 used very late (cycle 25).
        # Wait: p0 must transfer before cycle 10? No, if p0 is used at cycle 24 and p1 at cycle 25,
        # and there is a spike right at cycle 20, p1 might pick t~1..10 while p0 picks t~15 (later than p1).
        cycles = [{"t": i, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": f"m{i}"}]} for i in range(1, 25)]
        cycles[0]["alloc"] = [{"op": "INIT", "q": "a0"}, {"op": "INIT", "q": "a1"}]
        # Spike at cycles 1..8 and 14..18 leaving valley at 9..13 and 19..23
        cycles[1]["alloc"] = [{"op": "INIT", "q": f"s{i}"} for i in range(5)]
        cycles[8]["meas"] = [{"op": "MEAS_1Q", "q": f"s{i}", "basis": "X", "out": f"ms{i}"} for i in range(5)]
        cycles[13]["alloc"] = [{"op": "INIT", "q": f"r{i}"} for i in range(8)]
        cycles[18]["meas"] = [{"op": "MEAS_1Q", "q": f"r{i}", "basis": "X", "out": f"mr{i}"} for i in range(8)]
        cycles.append({"t": 25, "ppms": [{"op": "PPM", "pauli": {"p0": "Z", "a0": "Z"}, "out": "u0"}]})
        cycles.append({"t": 26, "ppms": [{"op": "PPM", "pauli": {"p1": "Z", "a1": "Z"}, "out": "u1"}]})
        all_qs = ["p0", "p1", "a0", "a1"] + [f"s{i}" for i in range(5)] + [f"r{i}" for i in range(8)]
        comp = _attach_surf_physical({"benchmark_id": "blk_ext", "io_qubits": {"X": ["p0", "p1"]}, "T_comp": len(cycles), "cycles": cycles}, surf, all_qs)
        dag = {"factories": [], "batches": [], "inter_stage_links": []}
        ch, _, cards, _ = uhc.compile_uhr_storage_hybrid(comp, dag, surf, uhr, iface, ["p0", "p1"], factory_mode="none")
        pk, d_t = _dense_peak_with_transfers(ch, cards)
        xfs = ch["physical"]["transfers"]
        self.assertEqual(len(xfs), 2)
        self.assertGreater(d_t, 0)
        self.assertGreater(pk, 0)
        # Ensure transfer windows are strictly disjoint (PR #30 cross-card d_xfer = d_x = 254)
        w0 = (xfs[0]["t_start"], xfs[0]["t_start"] + 254 - 1)
        w1 = (xfs[1]["t_start"], xfs[1]["t_start"] + 254 - 1)
        self.assertLess(w0[1], w1[0])
        self.assertEqual(xfs[0].get("basis"), "Z")
        self.assertEqual(xfs[1].get("basis"), "Z")

    def test_m09_tight_adjacent_transfer_windows(self) -> None:
        """Exact inclusive boundary test (PR #30 cross-card d_xfer = d_x): dur=480 passes back-to-back, dur=481 fails."""
        surf = _make_surf_card(fp=721)
        uhr = _make_uhr_card(k=4, fp=576)
        cycles = [{"t": i, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": f"m{i}"}]} for i in range(1, 13)]
        cycles[0]["alloc"] = [{"op": "INIT", "q": "a0"}, {"op": "INIT", "q": "a1"}]
        cycles[4]["alloc"] = [{"op": "INIT", "q": f"k{i}"} for i in range(6)]
        cycles[11]["meas"] = [{"op": "MEAS_1Q", "q": f"k{i}", "basis": "X", "out": f"mk{i}"} for i in range(6)]
        cycles[8]["ppms"].append({"op": "PPM", "pauli": {"p0": "Z", "a0": "Z"}, "out": "u0"})
        cycles[11]["ppms"].append({"op": "PPM", "pauli": {"p1": "Z", "a1": "Z"}, "out": "u1"})
        all_qs = ["p0", "p1", "a0", "a1"] + [f"k{i}" for i in range(6)]
        comp = _attach_surf_physical(
            {"benchmark_id": "m09_boundary", "io_qubits": {"X": ["p0", "p1"]}, "T_comp": len(cycles), "cycles": cycles},
            surf, all_qs,
        )
        iface_480 = _make_iface_card(uhr, surf, slots_a=(0, 1), dur=480, fp=1640)
        ch, _, cards, _ = uhc.compile_uhr_storage_hybrid(
            comp, {"factories": [], "batches": [], "inter_stage_links": []},
            surf, uhr, iface_480, ["p0", "p1"], factory_mode="none",
        )
        xfs = [(x["q"], x["t_start"]) for x in ch["physical"]["transfers"]]
        self.assertEqual(xfs, [("p1", 121), ("p0", 601)])
        self.assertEqual(xfs[1][1] - xfs[0][1], 480)
        self.assertEqual([x.get("basis") for x in ch["physical"]["transfers"]], ["Z", "Z"])
        self.assertGreater(_dense_peak_with_transfers(ch, cards)[0], 0)
        iface_481 = _make_iface_card(uhr, surf, slots_a=(0, 1), dur=481, fp=1640)
        with self.assertRaisesRegex(ValueError, "No non-overlapping transfer slot"):
            uhc.compile_uhr_storage_hybrid(
                comp, {"factories": [], "batches": [], "inter_stage_links": []},
                surf, uhr, iface_481, ["p0", "p1"], factory_mode="none",
            )

    def test_m08b_post_shift_no_free(self) -> None:
        """Verify last-on-block transfer credits freeing the UHR block (post_shift = fp_s - fp_u, kills M08b)."""
        surf = _make_surf_card(fp=721)
        uhr = _make_uhr_card(k=4, fp=576)
        # PR #30 cross-card d_xfer = d_x; use dur=416 (same total duration as legacy 162+254) so V1 holds 1 transfer and V2 holds 1
        iface = _make_iface_card(uhr, surf, slots_a=(0, 1), dur=416, fp=1640)
        # V1 [1..4]: 0 extra; S [5..9]: 4 extra (+2884); V2 [10..13]: 2 extra (+1442); use [14]: p0, p1
        cy = [{"t": i, "ppms": [{"op": "PPM", "pauli": {"a0": "Z", "a1": "Z"}, "out": f"m{i}"}]} for i in range(1, 15)]
        cy[0]["alloc"] = [{"op": "INIT", "q": "a0"}, {"op": "INIT", "q": "a1"}]
        cy[4]["alloc"] = [{"op": "INIT", "q": f"s{i}"} for i in range(4)]
        cy[8]["meas"] = [
            {"op": "MEAS_1Q", "q": "s2", "basis": "X", "out": "ms2"},
            {"op": "MEAS_1Q", "q": "s3", "basis": "X", "out": "ms3"},
        ]
        cy[13]["meas"] = [
            {"op": "MEAS_1Q", "q": "s0", "basis": "X", "out": "ms0"},
            {"op": "MEAS_1Q", "q": "s1", "basis": "X", "out": "ms1"},
        ]
        cy[13]["ppms"].extend([
            {"op": "PPM", "pauli": {"p0": "Z", "a0": "Z"}, "out": "u0"},
            {"op": "PPM", "pauli": {"p1": "Z", "a1": "Z"}, "out": "u1"},
        ])
        all_q = ["p0", "p1", "a0", "a1", "s0", "s1", "s2", "s3"]
        comp = _attach_surf_physical(
            {"benchmark_id": "m08b_kill", "io_qubits": {"X": ["p0", "p1"]}, "T_comp": len(cy), "cycles": cy},
            surf, all_q,
        )
        ch, _, cards, _ = uhc.compile_uhr_storage_hybrid(
            comp, {"factories": [], "batches": [], "inter_stage_links": []},
            surf, uhr, iface, ["p0", "p1"], factory_mode="none",
        )
        xfs = [(x["q"], x["t_start"]) for x in ch["physical"]["transfers"]]
        self.assertEqual(xfs, [("p1", 185), ("p0", 1385)])
        self.assertEqual(_dense_peak_with_transfers(ch, cards)[0], 5821)

    def test_p5_causal_shift_guard(self) -> None:
        comp = {
            "cycles": [{"t": 1, "alloc": [{"op": "MAGIC_IN", "batch_id": "b1"}]}],
            "physical": {"cycle_start_tick": {"1": 100}},
        }
        dag = {"batches": [{"batch_id": "b1", "factory_id": "f1"}]}
        shift, first_use = uhc._min_causal_shift(comp, dag, {"f1": 240}, {})
        self.assertEqual(shift, 141)
        self.assertEqual(first_use["b1"], 100)

    def test_m03_theta_column_structure(self) -> None:
        comp, dag = uhc.build_m03_theta_column_comp(include_l0=True, track="track2")
        self.assertEqual(comp["benchmark_id"], "m03_keccak_f25")
        self.assertLessEqual(len(comp["cycles"]), 50)
        magic_bids = {str(op["batch_id"]) for c in comp["cycles"] for op in c.get("alloc", []) if op.get("op") == "MAGIC_IN"}
        self.assertEqual(len(magic_bids), 25)
        self.assertEqual(len(dag["batches"]), 225)
        tof_batches = [b for b in dag["batches"] if str(b["batch_id"]) in magic_bids]
        self.assertEqual(len(tof_batches), 25)
        # Verify RC[0] & 1 == 1 flips y0 via a constant-1 conditional X in pre_clif (kills RC drop)
        y0_rc_flips = [
            op for c in comp["cycles"] for op in c.get("pre_clif", [])
            if op.get("q") == "y0" and op.get("gate") == "X" and str(op.get("cond", "")).startswith("1 ^ ")
        ]
        self.assertEqual(len(y0_rc_flips), 1)


    def test_single_ccz_tof_conversion_and_mismatch_guard(self) -> None:
        surf = _make_surf_card()
        ccz_fac = {
            "schema_version": "uhr-ftqc-factory-card-v1",
            "card_id": "ccz_fac_test",
            "card_digest": "d" * 64,
            "contract": "free/sd/p=1e-3/latency=10",
            "output_state": {"state_type": "CCZ", "width": 3, "m_F": 1},
            "duration_ticks": 468,
            "footprint_qubits": 14420,
            "output_card": {"card_id": surf["card_id"], "card_digest": surf["card_digest"]},
        }
        t_fac = dict(ccz_fac, output_state={"state_type": "T", "width": 1, "m_F": 1})
        comp = {
            "benchmark_id": "tof_conv_synth",
            "io_qubits": {"X": ["a", "b", "c"]},
            "T_comp": 1,
            "cycles": [{
                "t": 1,
                "alloc": [{"op": "MAGIC_IN", "state_type": "TOF", "batch_id": "b0", "state_idx": 0, "qubits": ["a", "b", "c"]}],
                "pre_clif": [{"op": "LOCAL_CLIF", "q": "a", "gate": "S"}],
                "ppms": [{"op": "PPM", "pauli": {"a": "Z"}, "out": "m0"}],
            }],
        }
        _attach_surf_physical(comp, surf, ["a", "b", "c"])
        dag = {"factories": [{"id": "f0"}], "batches": [{"batch_id": "b0", "factory_id": "f0", "t_done": 0, "t_done_phys": 0}], "inter_stage_links": []}
        cc, dc, _, _ = uhc.compile_matched_surface_control(comp, dag, surf, factory_card=ccz_fac, factory_mode="single_ccz")
        self.assertEqual(cc["cycles"][0]["alloc"][0]["state_type"], "CCZ")
        self.assertEqual([(g["q"], g["gate"]) for g in cc["cycles"][0]["pre_clif"]], [("c", "H"), ("a", "S")])
        self.assertEqual(dc["factories"][0]["outputs"]["states"][0]["state_type"], "CCZ")
        with self.assertRaisesRegex(ValueError, "incompatible"):
            uhc.compile_matched_surface_control(comp, dag, surf, factory_card=t_fac, factory_mode="single_ccz")

    def test_retime_reclaims_faster_factory_lead(self) -> None:
        """Verify _retime_schedule reclaims stale factory-lead ticks (kills M11_lead_reclaim_drop)."""
        surf = _make_surf_card()
        ccz_fac = {
            "schema_version": "uhr-ftqc-factory-card-v1",
            "card_id": "ccz_fac_lead",
            "card_digest": "e" * 64,
            "contract": "free/sd/p=1e-3/latency=10",
            "output_state": {"state_type": "CCZ", "width": 3, "m_F": 1},
            "duration_ticks": 240,
            "footprint_qubits": 7931,
            "output_card": {"card_id": surf["card_id"], "card_digest": surf["card_digest"]},
        }
        comp = {
            "benchmark_id": "lead_reclaim_synth",
            "io_qubits": {"X": ["a", "b", "c"]},
            "T_comp": 2,
            "cycles": [
                {
                    "t": 1,
                    "alloc": [{"op": "MAGIC_IN", "state_type": "CCZ", "batch_id": "b0", "state_idx": 0, "qubits": ["a", "b", "c"]}],
                    "ppms": [{"op": "PPM", "pauli": {"a": "Z"}, "out": "m0"}],
                },
                {
                    "t": 2,
                    "ppms": [{"op": "PPM", "pauli": {"a": "Z"}, "out": "m1"}],
                },
            ],
        }
        _attach_surf_physical(comp, surf, ["a", "b", "c"])
        # Inject stale 1150-tick factory lead (e.g., from unrecycled L0 factory prior to swap)
        comp["physical"]["cycle_start_tick"] = {"1": 1151, "2": 1271}
        dag = {"factories": [{"id": "f0"}], "batches": [{"batch_id": "b0", "factory_id": "f0", "t_done": 0, "t_done_phys": 0}], "inter_stage_links": []}
        cc, _, _, _ = uhc.compile_matched_surface_control(comp, dag, surf, factory_card=ccz_fac, factory_mode="single_ccz")
        self.assertEqual(cc["physical"]["cycle_start_tick"]["1"], 241)
        self.assertEqual(cc["physical"]["cycle_start_tick"]["2"], 361)


if __name__ == "__main__":
    unittest.main()
