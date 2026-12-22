"""Unit tests for Track 1A IBM LPU builder (gross & two-gross)."""

import ast
import json
import os
import unittest
from pathlib import Path

from .algebra import echelon
from .lpu import (
    CORE_INSTRUCTIONS,
    HALF_LPU_L_INSTRUCTIONS,
    HALF_LPU_R_INSTRUCTIONS,
    LPU,
    DeformedLPU,
    _symp_commutes,
    perm_card_to_yoder,
)
from .lpu_cycle import build_cycle, expand_to_circuit_ops, export_stim_text, validate_cycle
from .lpu_probes import phenom_ip_spec, probe_experiment, verify_phenom_witness, write_lp_file

ALL_OPS = list(
    dict.fromkeys(
        list(CORE_INSTRUCTIONS)
        + list(HALF_LPU_L_INSTRUCTIONS)
        + list(HALF_LPU_R_INSTRUCTIONS)
    )
)


def _circuit_to_stim(circ):
    """Convert ftqc_faults.audit.circuit.Circuit to stim.Circuit for determinism check."""
    import stim

    sc = stim.Circuit()
    rec_count = 0
    for tick in circ.ticks:
        for op in tick:
            nm = op.name
            if nm == "I":
                continue
            stim_nm = "S_DAG" if nm == "SDG" else nm
            sc.append(stim_nm, list(op.qs))
            if nm in ("M", "MX"):
                rec_count += 1
        sc.append("TICK")
    for det in circ.detectors:
        sc.append("DETECTOR", [stim.target_rec(idx - rec_count) for idx in det])
    for oi, obs in enumerate(circ.observables):
        sc.append("OBSERVABLE_INCLUDE", [stim.target_rec(idx - rec_count) for idx in obs], oi)
    return sc


class LPUControlC2Tests(unittest.TestCase):
    def test_gross_c2_and_counts(self):
        lpu = LPU("gross")
        c = lpu.verify_c2()
        self.assertEqual(c["total_qubits"], 90)
        self.assertEqual(c["num_vertices"], 23)
        self.assertEqual(c["num_edges"], 47)
        self.assertEqual(c["num_cycles"], 19)
        self.assertEqual(c["num_v_l"], 12)
        self.assertEqual(c["num_e_l"], 18)
        self.assertEqual(c["num_u_l"], 5)
        self.assertEqual(c["num_e_l"] - c["num_v_l"] + 1, 7)
        self.assertEqual(c["num_v_r"], 12)
        self.assertEqual(c["num_e_r"], 18)
        self.assertEqual(c["num_u_r"], 3)
        self.assertEqual(c["num_b"], 11)
        self.assertEqual(c["num_u_b"], 11)
        self.assertEqual(c["v_bell_total_data"], 8)
        self.assertEqual(c["v_bell_each_deg"], 5)

    def test_two_gross_c2_and_counts(self):
        lpu = LPU("two_gross")
        c = lpu.verify_c2()
        self.assertEqual(c["total_qubits"], 158)
        self.assertEqual(c["num_vertices"], 39)
        self.assertEqual(c["num_edges"], 81)
        self.assertEqual(c["num_cycles"], 37)
        self.assertEqual(c["num_v_l"], 20)
        self.assertEqual(c["num_e_l"], 32)
        self.assertEqual(c["num_u_l"], 11)
        self.assertEqual(c["num_e_l"] - c["num_v_l"] + 1, 13)
        self.assertEqual(c["num_v_r"], 20)
        self.assertEqual(c["num_e_r"], 32)
        self.assertEqual(c["num_u_r"], 9)
        self.assertEqual(c["num_b"], 17)
        self.assertEqual(c["num_u_b"], 17)
        self.assertEqual(c["v_bell_total_data"], 8)
        self.assertEqual(c["v_bell_each_deg"], 5)

    def test_perm_card_to_yoder_matches_g0(self):
        g0_path = Path("/Users/ike/work/ibg1/g0_code_identity.json")
        if not g0_path.exists():
            self.skipTest("g0_code_identity.json not found")
        g0 = json.loads(g0_path.read_text())
        self.assertEqual(perm_card_to_yoder("gross"), g0["bb144"]["perm_card_to_yoder"])
        self.assertEqual(perm_card_to_yoder("two_gross"), g0["bb288"]["perm_card_to_yoder"])


class DeformedCodeTests(unittest.TestCase):
    def test_all_instructions_gross(self):
        lpu = LPU("gross")
        for op in ALL_OPS:
            dl = DeformedLPU(lpu, op)
            info = dl.verify()
            self.assertEqual(info["k_prime"], 11)
            self.assertEqual(info["target_weight"], 12 if op in ("X1", "Z1", "X7", "Z7") else info["target_weight"])
            if op in ("Z1", "Z7", "Z1Z7"):
                self.assertEqual(info["basis_pairing"], "def2")
                self.assertEqual((info["init"], info["split"]), ("RX", "MX"))
            else:
                self.assertEqual(info["basis_pairing"], "rem3")
                self.assertEqual((info["init"], info["split"]), ("R", "M"))

    def test_all_instructions_two_gross(self):
        lpu = LPU("two_gross")
        for op in ALL_OPS:
            dl = DeformedLPU(lpu, op)
            info = dl.verify()
            self.assertEqual(info["k_prime"], 11)
            if op in ("Z1", "Z7", "Z1Z7"):
                self.assertEqual(info["basis_pairing"], "def2")
                self.assertEqual((info["init"], info["split"]), ("RX", "MX"))
            else:
                self.assertEqual(info["basis_pairing"], "rem3")
                self.assertEqual((info["init"], info["split"]), ("R", "M"))

    def test_negative_drop_cycle_check(self):
        lpu = LPU("gross")
        # On Y1Y7 (full LPU), bridge cycle checks in U_B are non-redundant:
        # dropping one leaves an unmeasured gauge logical qubit (k' jumps 11 -> 12).
        dl_full = DeformedLPU(lpu, "Y1Y7")
        ub_idx = next(i for i, (_, lbl) in enumerate(dl_full.active_cycles) if lbl == "U_B")
        dl_bad = DeformedLPU(lpu, "Y1Y7", drop_cycle_indices=(ub_idx,))
        with self.assertRaisesRegex(ValueError, "expected k'=11"):
            dl_bad.verify()

    def test_negative_break_bridge_edge(self):
        lpu = LPU("gross")
        # Breaking a bridge edge on Y1Y7 causes cycle/split-frame verification failure
        bridge_eid = lpu.bridge_edge_ids[0]
        dl_bad = DeformedLPU(lpu, "Y1Y7", drop_edge_indices=(bridge_eid,))
        with self.assertRaises(ValueError):
            dl_bad.verify()


class CycleTests(unittest.TestCase):
    def test_gross_both_schedules_all_ops(self):
        lpu = LPU("gross")
        for op in ALL_OPS:
            dl = DeformedLPU(lpu, op)
            for mode in ("graph_coloring", "embedded_9tick"):
                res = build_cycle(dl, mode=mode)
                self.assertGreater(res["num_ticks"], 9)
                self.assertTrue(validate_cycle(res["layers"], res["layout"]))

    def test_two_gross_both_schedules_core_ops(self):
        lpu = LPU("two_gross")
        for op in CORE_INSTRUCTIONS:
            dl = DeformedLPU(lpu, op)
            for mode in ("graph_coloring", "embedded_9tick"):
                res = build_cycle(dl, mode=mode)
                self.assertGreater(res["num_ticks"], 9)
                self.assertTrue(validate_cycle(res["layers"], res["layout"]))

    def test_negative_dropped_cnot_fails_validate_cycle(self):
        lpu = LPU("gross")
        dl = DeformedLPU(lpu, "X1")
        res = build_cycle(dl, mode="graph_coloring")
        layers = [list(lyr) for lyr in res["layers"]]
        # Drop the first CX gate
        for t, lyr in enumerate(layers):
            for i, op in enumerate(lyr):
                if op[0] == "CX":
                    del lyr[i]
                    break
            else:
                continue
            break
        with self.assertRaises(ValueError):
            validate_cycle(layers, res["layout"])

    def test_negative_tick_collision_fails_validate_cycle(self):
        lpu = LPU("gross")
        dl = DeformedLPU(lpu, "X1")
        res = build_cycle(dl, mode="graph_coloring")
        layers = [list(lyr) for lyr in res["layers"]]
        # Duplicate a CX gate on the same tick to force a collision
        for lyr in layers:
            for op in lyr:
                if op[0] == "CX":
                    lyr.append(op)
                    break
            else:
                continue
            break
        with self.assertRaisesRegex(ValueError, "tick collision"):
            validate_cycle(layers, res["layout"])

    def test_stim_export_parses(self):
        import stim

        lpu_g = LPU("gross")
        for use_card in (False, True):
            txt = export_stim_text(DeformedLPU(lpu_g, "Y1Y7"), use_card_indices=use_card)
            sc = stim.Circuit(txt)
            self.assertIn("REPEAT 10", txt)
            self.assertGreater(sc.num_measurements, 0)

        lpu_t = LPU("two_gross")
        txt_t = export_stim_text(DeformedLPU(lpu_t, "X1"), use_card_indices=True)
        sc_t = stim.Circuit(txt_t)
        self.assertIn("REPEAT 18", txt_t)
        self.assertGreater(sc_t.num_measurements, 0)


class ProbeAndPhenomTests(unittest.TestCase):
    def test_gross_probes_deterministic_in_stim(self):
        lpu = LPU("gross")
        for op in CORE_INSTRUCTIONS:
            dl = DeformedLPU(lpu, op)
            for basis in ("X", "Z"):
                circ = probe_experiment(dl, rounds=2, basis=basis, mode="graph_coloring")
                sc = _circuit_to_stim(circ)
                # Fails loudly if ANY detector or observable is non-deterministic!
                sc.detector_error_model()

    def test_two_gross_probes_deterministic_in_stim(self):
        lpu = LPU("two_gross")
        for op in ("X1", "Z1", "Y1", "Y1Y7"):
            dl = DeformedLPU(lpu, op)
            for basis in ("X", "Z"):
                circ = probe_experiment(dl, rounds=2, basis=basis, mode="embedded_9tick")
                sc = _circuit_to_stim(circ)
                sc.detector_error_model()

    def test_phenom_ip_and_lp_export(self):
        lpu = LPU("gross")
        dl = DeformedLPU(lpu, "X1")
        spec = phenom_ip_spec(dl)
        self.assertEqual(len(spec["space_like"]["q_list"]), 22)
        self.assertEqual(len(spec["time_like"]["q_list"]), 1)
        self.assertEqual(
            len(spec["space_like"]["M"]) - len(spec["time_like"]["M"]),
            len(dl.vertex_checks),
        )
        # Known weight-12 logical Z1 anticommutes with X1 and commutes with center checks
        z1 = (0, lpu.code.z_log[0])
        w = verify_phenom_witness(spec["time_like"]["M"], spec["time_like"]["q_list"][0], z1)
        self.assertEqual(w, 12)
        # An X stabilizer commutes with X1 and must fail verification
        with self.assertRaisesRegex(ValueError, "commutes with target"):
            verify_phenom_witness(
                spec["time_like"]["M"], spec["time_like"]["q_list"][0], (lpu.code.hx[0], 0)
            )
        # Export LP file into remote tmp dir (never /tmp)
        tmp_dir = Path("/Users/ike/work/ibg1/tmp")
        tmp_dir.mkdir(parents=True, exist_ok=True)
        lp_path = tmp_dir / "test_gross_x1_t.lp"
        write_lp_file(spec["n"], spec["time_like"]["M"], spec["time_like"]["q_list"][0], lp_path)
        text = lp_path.read_text()
        self.assertIn("Minimize", text)
        self.assertIn("q_anti:", text)
        self.assertIn("End", text)


class ZeroFloatASTTests(unittest.TestCase):
    def test_no_ieee754_floats_in_modules(self):
        here = Path(__file__).parent
        for fname in ("lpu.py", "lpu_cycle.py", "lpu_probes.py"):
            src = (here / fname).read_text()
            tree = ast.parse(src, filename=fname)
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, float):
                    self.fail(f"{fname}:{node.lineno} contains float literal {node.value!r}")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
                    self.fail(f"{fname}:{node.lineno} calls float()")
                if isinstance(node, ast.Div):
                    self.fail(f"{fname}:{node.lineno} uses true division '/' (ast.Div)")
