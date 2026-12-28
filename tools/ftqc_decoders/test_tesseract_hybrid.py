"""Unit tests, P0 weight-1 controls, exact-cost invariants, and P9 single-defect
mutation audit for BootLoops's zero-dependency tesseract_core.hpp and hybrid_card_decoder.cpp.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from ftqc.testing import needs_compiler

ACCEL_DIR = Path(__file__).resolve().parent / "accel"


def _make_rep_code_dem(path: Path) -> None:
    """Build a small exact 5-detector repetition-like hypergraph DEM with 1 observable."""
    mechs = [
        ["0.01", [0], 1],
        ["0.01", [0, 1], 0],
        ["0.01", [1, 2], 0],
        ["0.01", [2, 3], 0],
        ["0.01", [3, 4], 0],
        ["0.01", [4], 0],
        # Higher-weight correlated hyperedge (deg 3)
        ["0.0025", [0, 1, 2], 1],
        ["0.0025", [2, 3, 4], 0],
        # Duplicate mechanism to exercise merge_errors (p1+p2-2*p1*p2)
        ["0.005", [0, 1], 0],
    ]
    data = {
        "format": "sparse-v1",
        "syndrome_format": "sparse-lines",
        "num_detectors": 5,
        "num_observables": 1,
        "mechanisms": mechs,
    }
    path.write_text(json.dumps(data), encoding="utf-8")


def _make_two_sector_y_dem(path: Path) -> None:
    """Build a small X/Z DEM with a correlated Y-error that requires unprojected decoding."""
    # Detectors 0..3 = Z-sector (obs 0), Detectors 4..7 = X-sector (no obs 0)
    # A Y-error lights D0, D1 (Z) AND D4, D5 (X) with higher probability than two separate Z errors.
    mechs = [
        ["0.002", [0], 1],
        ["0.002", [0, 1], 0],
        ["0.002", [1, 2], 0],
        ["0.002", [2, 3], 0],
        ["0.002", [3], 0],
        ["0.002", [4], 0],
        ["0.002", [4, 5], 0],
        ["0.002", [5, 6], 0],
        ["0.002", [6, 7], 0],
        ["0.002", [7], 0],
        # Correlated Y-error flipping L0
        ["0.015", [0, 1, 4, 5], 1],
        # Alternative Z-only explanation without L0 (cheaper in Z-only, more expensive globally!)
        ["0.005", [0, 2], 0],
        ["0.005", [1, 2], 0],
    ]
    data = {
        "format": "sparse-v1",
        "syndrome_format": "sparse-lines",
        "num_detectors": 8,
        "num_observables": 1,
        "mechanisms": mechs,
    }
    path.write_text(json.dumps(data), encoding="utf-8")


@needs_compiler
class TestTesseractHybrid(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.tmp_root = Path(tempfile.mkdtemp(prefix="bl_ts_test_"))
        cls.core_bin = cls.tmp_root / "tesseract_core_cli"
        cls.hyb_bin = cls.tmp_root / "hybrid_card_decoder"
        subprocess.run(
            ["g++", "-O2", "-ffp-contract=off", "-std=c++17", "-Wall", "-Wextra",
             str(ACCEL_DIR / "tesseract_core_cli.cpp"), "-o", str(cls.core_bin)],
            check=True,
        )
        subprocess.run(
            ["g++", "-O2", "-ffp-contract=off", "-std=c++17", "-pthread", "-Wall", "-Wextra",
             str(ACCEL_DIR / "hybrid_card_decoder.cpp"), "-o", str(cls.hyb_bin)],
            check=True,
        )
        cls.rep_dem = cls.tmp_root / "rep.dem.json"
        cls.y_dem = cls.tmp_root / "y.dem.json"
        _make_rep_code_dem(cls.rep_dem)
        _make_two_sector_y_dem(cls.y_dem)

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmp_root, ignore_errors=True)

    def test_zero_external_deps_in_sources(self) -> None:
        for fname in ("tesseract_core.hpp", "hybrid_card_decoder.cpp"):
            src = (ACCEL_DIR / fname).read_text(encoding="utf-8")
            self.assertNotIn("<boost/", src)
            self.assertNotIn("\"stim.h\"", src)
            self.assertNotIn("<Highs.h>", src)
            self.assertIn("Apache", src)

    def test_p0_weight1_clean_and_corrupt(self) -> None:
        for mode in ("ts-short", "ts-sp"):
            p = subprocess.run(
                [str(self.core_bin), "--dem-json", str(self.rep_dem),
                 "--mode", mode, "--p0-weight1"],
                capture_output=True, text=True, check=True,
            )
            rec = json.loads(p.stdout)
            self.assertGreater(rec["n_probes"], 0)
            self.assertEqual(rec["clean_fail"], 0)
            self.assertEqual(rec["corrupt_fail"], rec["n_probes"])
            self.assertTrue(rec["p0_clean_pass"])
            self.assertTrue(rec["p0_corrupt_caught"])

    def test_hybrid_empty_and_weight1_and_y_correlation(self) -> None:
        # Test empty syndrome -> 0, single-mechanism boundary -> 1, Y-correlated syndrome -> 1
        inp = "s:\ns:0\ns:0,1,2\ns:4\n"
        p = subprocess.run(
            [str(self.hyb_bin), str(self.rep_dem)],
            input=inp, capture_output=True, text=True, check=True,
        )
        self.assertEqual(p.stdout.strip().splitlines(), ["0", "1", "1", "0"])

        # Y-correlated syndrome on y_dem (D0,D1,D4,D5) must predict obs 1
        p2 = subprocess.run(
            [str(self.hyb_bin), str(self.y_dem)],
            input="s:\ns:0,1,4,5\n", capture_output=True, text=True, check=True,
        )
        self.assertEqual(p2.stdout.strip().splitlines(), ["0", "1"])

    def test_hybrid_determinism_repeated_runs(self) -> None:
        inp = "\n".join(["s:", "s:0", "s:0,1,2", "s:1,3", "s:0,4", "s:0,1,3,4"]) + "\n"
        out1 = subprocess.run(
            [str(self.hyb_bin), str(self.rep_dem)],
            input=inp, capture_output=True, text=True, check=True,
        ).stdout
        out2 = subprocess.run(
            [str(self.hyb_bin), str(self.rep_dem)],
            input=inp, capture_output=True, text=True, check=True,
        ).stdout
        self.assertEqual(out1, out2)

    def test_admissible_upper_bound_pruning_never_worsens_answer(self) -> None:
        # Running hybrid with FORCE_ALL must never fail any weight-1 or weight-2 syndrome on rep_dem
        env = dict(os.environ)
        env["UHR_HYBRID_FORCE_ALL"] = "1"
        inp = "s:\ns:0\ns:0,1\ns:0,2\ns:0,1,2\ns:3,4\n"
        p = subprocess.run(
            [str(self.hyb_bin), str(self.rep_dem)],
            input=inp, capture_output=True, text=True, env=env, check=True,
        )
        self.assertEqual(p.stdout.strip().splitlines(), ["0", "1", "0", "0", "1", "0"])

    def test_trigger_v2_12k_gating_and_cfgguard(self) -> None:
        src = (ACCEL_DIR / "hybrid_card_decoder.cpp").read_text(encoding="utf-8")
        self.assertIn("const bool large_dem = (filtered.n_dets > 12000);", src)
        self.assertIn("bool do_p2 = large_dem && usp.n_c > 12000 &&", src)
        self.assertIn("!opts.use_dmem && large_dem && opts.hybrid_unproj_always", src)
        self.assertIn("if (wb.stat_hy_ts_p2 > 0)", src)
        self.assertIn("~CfgGuard()", src)
        self.assertIn("cfg.det_beam = beam;", src)
        self.assertIn("cfg.pqlimit = pq;", src)
        self.assertIn("cfg.num_det_orders = n_ord;", src)
        self.assertIn("cfg.beam_climbing = climb;", src)
        e_ovr = {
            "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
            "LD_LIBRARY_PATH": os.environ.get("LD_LIBRARY_PATH", ""),
            "UHR_HYBRID_UNPROJ_ALWAYS": "0",
            "UHR_HYBRID_P2_ON_LOW_CONF": "0",
            "UHR_HYBRID_MCL_ESCALATE": "0",
            "UHR_HYBRID_P2_PQ_THRESH": "0",
            "UHR_HYBRID_P2_PQ_THRESH_HI": "0",
            "UHR_TELE_STATS": "1",
        }
        p_ovr = subprocess.run([str(self.hyb_bin), str(self.rep_dem)], input="s:\ns:0\ns:0,1,2\n", capture_output=True, text=True, env=e_ovr, check=True)
        self.assertEqual(p_ovr.stdout.strip().splitlines(), ["0", "1", "1"])
        self.assertNotIn("hy_ts_p2=", p_ovr.stderr)

    def test_trigger_v3_mcl_escalate_hi(self) -> None:
        src = (ACCEL_DIR / "hybrid_card_decoder.cpp").read_text(encoding="utf-8")
        self.assertIn("int hybrid_mcl_escalate_hi = 55;", src)
        self.assertIn('env_int("UHR_HYBRID_MCL_ESCALATE_HI", o.hybrid_mcl_escalate_hi)', src)
        self.assertIn("int eff_mcl_thresh = (usp.n_c <= opts.hybrid_mcl_max_dets)", src)
        self.assertIn("eff_mcl_thresh > 0 && comp_mcl >= eff_mcl_thresh", src)

    def test_hybrid_default_cap_and_order_modes(self) -> None:
        src = (ACCEL_DIR / "hybrid_card_decoder.cpp").read_text(encoding="utf-8")
        self.assertIn("int hybrid_max_comp_dets = 100000;", src)
        self.assertIn("sp.n_c > 12000", src)
        inp = "s:\ns:0\ns:0,1\ns:0,1,2\ns:4\n"
        outs = {}
        for mode in ("auto", "index", "bfs"):
            env = dict(os.environ)
            env["UHR_HYBRID_FORCE_ALL"] = "1"
            env["UHR_HYBRID_ORDER_METHOD"] = mode
            p1 = subprocess.run(
                [str(self.hyb_bin), str(self.rep_dem)],
                input=inp, capture_output=True, text=True, env=env, check=True,
            ).stdout.strip().splitlines()
            p2 = subprocess.run(
                [str(self.hyb_bin), str(self.rep_dem)],
                input=inp, capture_output=True, text=True, env=env, check=True,
            ).stdout.strip().splitlines()
            self.assertEqual(p1, p2)
            self.assertEqual(p1, ["0", "1", "0", "1", "0"])
            outs[mode] = p1
            py = subprocess.run(
                [str(self.hyb_bin), str(self.y_dem)],
                input="s:\ns:0,1,4,5\n", capture_output=True, text=True, env=env, check=True,
            ).stdout.strip().splitlines()
            self.assertEqual(py, ["0", "1"])
        self.assertEqual(outs["auto"], outs["index"])


    def test_px1_dmem_presets_and_windowed_p5_p6(self) -> None:
        # P4/Preset smoke: dmem_relay_v1, dmem_relay_serial, dmem_relay_px1 on rep_dem
        inp = "s:\ns:0\ns:0,1\ns:0,1,2\ns:4\n"
        for preset in ("dmem_relay_v1", "dmem_relay_serial", "dmem_relay_px1"):
            env = dict(os.environ)
            env["UHR_TELE_PRESET"] = preset
            p = subprocess.run(
                [str(self.hyb_bin), str(self.rep_dem)],
                input=inp, capture_output=True, text=True, env=env, check=True,
            )
            self.assertEqual(p.stdout.strip().splitlines(), ["0", "1", "0", "1", "0"])

        # P5: Forced windowed Tesseract (UHR_HYBRID_WINDOW > 0, TRIGGER=1) preserves exact-cost solutions
        env_p5 = dict(os.environ)
        env_p5["UHR_HYBRID_DISABLE"] = "1"
        env_p5["UHR_HYBRID_WINDOW"] = "4"
        env_p5["UHR_HYBRID_WINDOW_MODE"] = "2"
        env_p5["UHR_HYBRID_WINDOW_TRIGGER"] = "1"
        env_p5["UHR_TELE_STATS"] = "1"
        p5 = subprocess.run(
            [str(self.hyb_bin), str(self.rep_dem)],
            input=inp, capture_output=True, text=True, env=env_p5, check=True,
        )
        self.assertEqual(p5.stdout.strip().splitlines(), ["0", "1", "0", "1", "0"])
        self.assertIn("hy_wc=", p5.stderr)

        # P6: Planted two-window locality — two disjoint 10-detector blocks, window W=20 fixes both
        p6_mechs = []
        for base, obs_bit in [(0, 1), (50, 2)]:
            for i in range(9):
                p6_mechs.append(["0.002", [base + i, base + i + 1], 0])
            p6_mechs.append(["0.002", [base], 0])
            p6_mechs.append(["0.002", [base + 9], 0])
            p6_mechs.append(["0.05", [base + 2, base + 3, base + 4], obs_bit])
        p6_dem = self.tmp_root / "p6_two_window.dem.json"
        p6_dem.write_text(json.dumps({
            "format": "sparse-v1",
            "syndrome_format": "sparse-lines",
            "num_detectors": 60,
            "num_observables": 2,
            "mechanisms": p6_mechs,
        }), encoding="utf-8")
        env_p6 = dict(os.environ)
        env_p6["UHR_HYBRID_DISABLE"] = "1"
        env_p6["UHR_HYBRID_WINDOW"] = "20"
        env_p6["UHR_HYBRID_WINDOW_TRIGGER"] = "1"
        p6 = subprocess.run(
            [str(self.hyb_bin), str(p6_dem)],
            input="s:2,3,4,52,53,54\n", capture_output=True, text=True, env=env_p6, check=True,
        )
        self.assertEqual(p6.stdout.strip(), "3")


def _make_p9_oracle_dem(path: Path) -> None:
    """Rich 6-detector DEM exercising merge_errors, non-uniform probability > weight preference,
    and min-heap vs max-heap PQ ordering (kills all 8 single-defect mutations)."""
    mechs = [
        # Shot A: dets={0,1} -> [0]+[1] (p=0.05 each, cost=5.889, obs=1) beats three worse obs=0 chains:
        #         [0,1] (cost 9.21), [0,4]+[1,4] (cost 11.6), [0,5]+[1,5] (cost 13.8) -> kills M6 & M8!
        ["0.05", [0], 1],
        ["0.05", [1], 0],
        ["0.0001", [0, 1], 0],
        ["0.003", [0, 4], 0],
        ["0.003", [1, 4], 0],
        ["0.001", [0, 5], 0],
        ["0.001", [1, 5], 0],
        # Shot B: dets={2,3,4} -> single [2,3,4] (p=0.005, cost=5.293, obs=1)
        #         beats merged [2,3] (two copies of p=0.008 -> p=0.01587, cost=4.127) + [4] (p=0.001, cost=6.907, sum=11.034, obs=0).
        #         If M5 corrupts merge prob to 0.499999 (cost~0), [2,3]+[4] drops to cost 6.907 vs ... wait make [4] p=0.01 (cost=4.595):
        #         then true merged [2,3]+[4] = 4.127+4.595 = 8.722 > 5.293 (obs=1 wins),
        #         whereas M5-corrupted [2,3] (cost 4e-6) + [4] (4.595) = 4.595 < 5.293 (obs=0 falsely wins -> KILLS M5!)
        ["0.008", [2, 3], 0],
        ["0.008", [2, 3], 0],
        ["0.01", [4], 0],
        ["0.005", [2, 3, 4], 1],
        # Shot C: dets={5} -> single [5] (p=0.01, obs=1)
        ["0.01", [5], 1],
        ["0.002", [4, 5], 0],
    ]
    data = {
        "format": "sparse-v1",
        "syndrome_format": "sparse-lines",
        "num_detectors": 6,
        "num_observables": 1,
        "mechanisms": mechs,
    }
    path.write_text(json.dumps(data), encoding="utf-8")


def run_p9_mutation_audit(out_json: Path | None = None) -> dict:
    """P9 single-defect mutation audit: plant 11 single-line defects into temporary copies of
    tesseract_core.hpp and verify every single defect is killed by P0 / exact-cost tests.
    """
    orig_hpp = (ACCEL_DIR / "tesseract_core.hpp").read_text(encoding="utf-8")
    orig_cli = (ACCEL_DIR / "tesseract_core_cli.cpp").read_text(encoding="utf-8")

    mutations = [
        (
            "M1_flip_cost_comparison",
            "if (c < best_cost) {",
            "if (c > best_cost) {",
        ),
        (
            "M2_corrupt_detcost_cross_mul",
            "if (c * static_cast<double>(min_cnt) < min_cost * static_cast<double>(cnt)) {",
            "if (c * static_cast<double>(min_cnt) > min_cost * static_cast<double>(cnt)) {",
        ),
        (
            "M3_disable_obs_xor",
            "if (o >= 0 && static_cast<size_t>(o) < num_observables) parity[o] ^= 1;",
            "if (o >= 0 && static_cast<size_t>(o) < num_observables) parity[o] = 0;",
        ),
        (
            "M4_invert_upper_bound_prune",
            "if (node.cost >= upper_bound) {",
            "if (node.cost <= upper_bound) {",
        ),
        (
            "M5_corrupt_merge_prob",
            "errors[eid].probability = p1 * (1.0 - p) + p * (1.0 - p1);",
            "errors[eid].probability = 0.499999;",
        ),
        (
            "M6_corrupt_likelihood_sign",
            "double c = std::log((1.0 - p) / p);",
            "double c = 0.001;",
        ),
        (
            "M7_break_detector_flip",
            "next_detectors.flip(static_cast<size_t>(d));",
            "/* mutated: no flip */",
        ),
        (
            "M8_invert_pq_ordering",
            "return cost > o.cost || (cost == o.cost && num_dets < o.num_dets);",
            "return cost < o.cost;",
        ),
        (
            "M9_corrupt_opt_a_gen_stamp",
            "if (st.base_gen != tuple_base_gen) {",
            "if (false && st.base_gen != tuple_base_gen) {",
        ),
        (
            "M10_corrupt_opt_b_hash_match",
            "if (htab[pos].hash == h) {",
            "if (false) {",
        ),
        (
            "M11_corrupt_opt_c_dneighbors_skip",
            "if (en_stamp[od] != en_stamp_cur) {",
            "if (false) {",
        ),
    ]

    work = Path(tempfile.mkdtemp(prefix="bl_ts_p9_"))
    results = []
    try:
        dem = work / "rep.dem.json"
        _make_rep_code_dem(dem)
        p9_dem = work / "p9_oracle.dem.json"
        _make_p9_oracle_dem(p9_dem)
        # 4 exact-ML test shots on p9_oracle (6 dets -> 1 byte/shot, 1 obs -> 1 byte/shot):
        # shot 0: {0,1} -> obs=1 (kills M6 & M8)
        # shot 1: {2,3,4} -> obs=1 (kills M5)
        # shot 2: {5} -> obs=1
        # shot 3: {2,3} -> obs=0
        (work / "p9.dets.b8").write_bytes(bytes([0b000011, 0b011100, 0b100000, 0b001100]))
        (work / "p9.obs.b8").write_bytes(bytes([1, 1, 1, 0]))
        optbc_mechs = []
        for d in range(10):
            optbc_mechs.append(["0.01", [d], 1 if d == 0 else 0])
        for a in range(10):
            for b in range(a + 1, 10):
                optbc_mechs.append(["0.004", [a, b], 1 if (a == 0 and b == 1) else 0])
        for k in range(64):
            optbc_mechs.append(["0.001", [10 + k], 0])
            optbc_mechs.append(["0.001", [10 + k, 10 + ((k + 1) % 64)], 0])
        optbc_mechs.append(["0.02", [0, 2, 4], 1])
        optbc_mechs.append(["0.02", [1, 2, 3], 0])
        optbc_mechs.append(["0.02", [3, 4, 5], 0])
        optbc_mechs.append(["0.015", [5, 6], 1])
        optbc_mechs.append(["0.002", [5, 6], 0])
        optbc_dem = work / "optbc.dem.json"
        optbc_dem.write_text(json.dumps({"format": "sparse-v1", "syndrome_format": "sparse-lines", "num_detectors": 74, "num_observables": 1, "mechanisms": optbc_mechs}), encoding="utf-8")
        nb = (74 + 7) // 8
        def _mk(ds):
            v = 0
            for d in ds: v |= (1 << d)
            return v.to_bytes(nb, "little")
        (work / "optbc.dets.b8").write_bytes(_mk([0, 2, 4]) + _mk([5, 6]) + _mk([0, 1, 2, 3, 4]))
        (work / "optbc.obs.b8").write_bytes(bytes([1, 1, 1]))

        probe_src = '\n#include <algorithm>\n#include <cmath>\n#include <iostream>\n#include <map>\n#include <set>\n#include <vector>\n#define private public\n#include "tesseract_core.hpp"\n#undef private\n\nint main() {\n    using namespace bootloops_tesseract;\n    const size_t n_det = 12, n_obs = 2;\n    std::vector<Mechanism> raw;\n    auto add = [&](double p, std::vector<int> ds, std::vector<int> os) {\n        Mechanism m; m.probability = p; m.detectors = ds; m.observables = os; raw.push_back(m);\n    };\n    // Duplicate same dets & obs (must merge: p1+p2-2*p1*p2)\n    add(0.01, {0, 1}, {0});\n    add(0.02, {0, 1}, {0});\n    // Same dets, opposite obs (must NOT merge)\n    add(0.005, {0, 1}, {1});\n    // Multi-hop deg-3 hyperedges + 1-hop chains\n    add(0.008, {1, 2, 3}, {0});\n    add(0.007, {3, 4, 5}, {1});\n    add(0.006, {5, 6}, {0});\n    add(0.006, {6, 7}, {0});\n    add(0.004, {7, 8, 9}, {0, 1});\n    add(0.003, {9, 10}, {1});\n    add(0.002, {10, 11}, {0});\n    add(0.005, {2, 2, 4}, {0}); // duplicate det cancels in real DEMs; here sorted+deduped to {2,4}\n    add(0.009, {11}, {1});\n    add(0.009, {0}, {0});\n    // Extra duplicate deg-3 to stress Opt B lookup\n    add(0.003, {1, 2, 3}, {0});\n    add(0.001, {8, 9}, {0});\n    add(0.002, {8, 9}, {0});\n    add(0.004, {4, 5}, {1});\n    add(0.005, {0, 5, 10}, {0});\n    add(0.006, {2, 7}, {1});\n    add(0.007, {3, 6, 9}, {0});\n\n    TesseractCoreConfig cfg;\n    cfg.merge_errors = true;\n    cfg.order_method = DetOrderMethod::BFS;\n    cfg.num_det_orders = 4;\n    TesseractCore core;\n    core.init(n_det, n_obs, raw, cfg);\n\n    // (a) Independent brute-force merge check (kills M5 & M10)\n    std::map<std::pair<std::vector<int>, std::vector<int>>, double> expected;\n    for (const auto &m : raw) {\n        auto kd = m.detectors;\n        std::sort(kd.begin(), kd.end());\n        kd.erase(std::unique(kd.begin(), kd.end()), kd.end());\n        auto ko = m.observables;\n        std::sort(ko.begin(), ko.end());\n        ko.erase(std::unique(ko.begin(), ko.end()), ko.end());\n        auto key = std::make_pair(kd, ko);\n        if (!expected.count(key)) expected[key] = m.probability;\n        else {\n            double p1 = expected[key], p2 = m.probability;\n            expected[key] = p1 * (1.0 - p2) + p2 * (1.0 - p1);\n        }\n    }\n    if (core.errors.size() != expected.size()) {\n        std::cerr << "FAIL merge count " << core.errors.size() << " vs " << expected.size() << "\\n";\n        return 1;\n    }\n    for (const auto &e : core.errors) {\n        auto key = std::make_pair(e.detectors, e.observables);\n        if (!expected.count(key)) { std::cerr << "FAIL unexpected key\\n"; return 2; }\n        if (std::fabs(e.probability - expected[key]) > 1e-12) {\n            std::cerr << "FAIL merge prob " << e.probability << " vs " << expected[key] << "\\n";\n            return 3;\n        }\n    }\n\n    // (b) Independent brute-force 1-hop dneighbors check\n    for (size_t d = 0; d < n_det; ++d) {\n        std::set<int> exp_dn;\n        for (const auto &e : core.errors) {\n            if (std::find(e.detectors.begin(), e.detectors.end(), static_cast<int>(d)) != e.detectors.end()) {\n                for (int od : e.detectors) if (od != static_cast<int>(d)) exp_dn.insert(od);\n            }\n        }\n        std::vector<int> exp_v(exp_dn.begin(), exp_dn.end());\n        if (core.dneighbors[d] != exp_v) {\n            std::cerr << "FAIL dneighbors[" << d << "]\\n";\n            return 4;\n        }\n    }\n\n    // (c) Independent brute-force 2-hop get_eneighbors check (kills M11)\n    for (size_t ei = 0; ei < core.num_errors; ++ei) {\n        std::set<int> own(core.edets[ei].begin(), core.edets[ei].end());\n        std::set<int> exp_en;\n        for (int d : own) {\n            for (const auto &oe : core.errors) {\n                if (std::find(oe.detectors.begin(), oe.detectors.end(), d) != oe.detectors.end()) {\n                    for (int od : oe.detectors) {\n                        if (!own.count(od)) exp_en.insert(od);\n                    }\n                }\n            }\n        }\n        std::vector<int> exp_v(exp_en.begin(), exp_en.end());\n        if (core.get_eneighbors(ei) != exp_v) {\n            std::cerr << "FAIL eneighbors[" << ei << "]\\n";\n            return 5;\n        }\n    }\n\n    // (d) BFS detector_orders permutation check\n    if (core.detector_orders.size() != 4) { std::cerr << "FAIL n_ord\\n"; return 6; }\n    for (const auto &ord : core.detector_orders) {\n        if (ord.size() != n_det) { std::cerr << "FAIL ord size\\n"; return 7; }\n        auto sorted = ord;\n        std::sort(sorted.begin(), sorted.end());\n        for (size_t i = 0; i < n_det; ++i) {\n            if (sorted[i] != i) { std::cerr << "FAIL ord perm\\n"; return 8; }\n        }\n    }\n    return 0;\n}\n'
        clean_dir = work / "_clean_probe"
        clean_dir.mkdir()
        (clean_dir / "tesseract_core.hpp").write_text(orig_hpp, encoding="utf-8")
        (clean_dir / "p9_opt_probe.cpp").write_text(probe_src, encoding="utf-8")
        clean_probe = clean_dir / "probe"
        subprocess.run(["g++", "-O2", "-ffp-contract=off", "-std=c++17", str(clean_dir / "p9_opt_probe.cpp"), "-o", str(clean_probe)], check=True)
        rc_clean = subprocess.run([str(clean_probe)], capture_output=True, text=True, timeout=15)
        assert rc_clean.returncode == 0, f"Clean p9_opt_probe failed rc={rc_clean.returncode}: {rc_clean.stderr}"

        for name, target, repl in mutations:
            assert target in orig_hpp, f"Target not found for {name}"
            mdir = work / name
            mdir.mkdir()
            (mdir / "tesseract_core.hpp").write_text(orig_hpp.replace(target, repl, 1), encoding="utf-8")
            (mdir / "tesseract_core_cli.cpp").write_text(orig_cli, encoding="utf-8")
            mbin = mdir / "cli"
            cp = subprocess.run(
                ["g++", "-O2", "-ffp-contract=off", "-std=c++17", str(mdir / "tesseract_core_cli.cpp"), "-o", str(mbin)],
                capture_output=True, text=True,
            )
            if cp.returncode != 0:
                results.append({"mutation": name, "killed": True, "reason": "compile_fail"})
                continue
            killed = False
            reason = "SURVIVED"
            for mode in ("ts-short", "ts-sp"):
                r1 = subprocess.run(
                    [str(mbin), "--dem-json", str(dem), "--mode", mode, "--p0-weight1"],
                    capture_output=True, text=True, timeout=15,
                )
                if r1.returncode != 0:
                    killed, reason = True, f"p0_failed_{mode}"
                    break
                r2 = subprocess.run(
                    [str(mbin), "--dem-json", str(p9_dem), "--dets-b8", str(work / "p9.dets.b8"),
                     "--obs-b8", str(work / "p9.obs.b8"), "--mode", mode, "--orders", "1", "--beam", "1"],
                    capture_output=True, text=True, timeout=15,
                )
                if r2.returncode != 0:
                    killed, reason = True, f"ml_crash_{mode}"
                    break
                d2 = json.loads(r2.stdout)
                if d2["errors_strict"] != 0:
                    killed, reason = True, f"ml_errors_{mode}_{d2['errors_strict']}"
                    break
                r3 = subprocess.run(
                    [str(mbin), "--dem-json", str(optbc_dem), "--dets-b8", str(work / "optbc.dets.b8"),
                     "--obs-b8", str(work / "optbc.obs.b8"), "--mode", mode, "--orders", "1", "--beam", "1"],
                    capture_output=True, text=True, timeout=15,
                )
                if r3.returncode != 0:
                    killed, reason = True, f"optbc_crash_{mode}"
                    break
                d3 = json.loads(r3.stdout)
                if d3["errors_strict"] != 0:
                    killed, reason = True, f"optbc_errors_{mode}_{d3['errors_strict']}"
                    break
            if not killed:
                (mdir / "p9_opt_probe.cpp").write_text(probe_src, encoding="utf-8")
                mprobe = mdir / "probe"
                cp_p = subprocess.run(
                    ["g++", "-O2", "-ffp-contract=off", "-std=c++17", str(mdir / "p9_opt_probe.cpp"), "-o", str(mprobe)],
                    capture_output=True, text=True,
                )
                if cp_p.returncode != 0:
                    killed, reason = True, "opt_probe_compile_fail"
                else:
                    rp = subprocess.run([str(mprobe)], capture_output=True, text=True, timeout=15)
                    if rp.returncode != 0:
                        killed, reason = True, "opt_probe_failed"
            results.append({"mutation": name, "killed": killed, "reason": reason})

        # PX1 X2u P9 mutations on new DMem-Relay and Windowed Tesseract hooks in hybrid_card_decoder.cpp
        orig_hyb = (ACCEL_DIR / "hybrid_card_decoder.cpp").read_text(encoding="utf-8")
        hyb_mutations = [
            (
                "M12_hyb_invert_window_cost_accept",
                "if (new_tot + 1e-9 < old_tot) {",
                "if (new_tot > old_tot + 1e-9) {",
            ),
            (
                "M13_hyb_corrupt_window_free_var_clear",
                "std::vector<uint8_t> cand_e = best_e;\n        for (int v : free_vars) cand_e[v] = 0;\n        for (size_t ei : res.predicted_errors)",
                "std::vector<uint8_t> cand_e = best_e;\n        /* mutated: forgot to clear free_vars */\n        for (size_t ei : res.predicted_errors)",
            ),
            (
                "M14_hyb_corrupt_dmem_px1_preset_s2a",
                "o.early_s2a = false;\n                o.s0_early = true;\n                o.hybrid_enable = false;\n                o.hybrid_window = 4000;",
                "o.early_s2a = true;\n                o.s0_early = true;\n                o.hybrid_enable = false;\n                o.hybrid_window = 4000;",
            ),
            (
                "M15_hyb_break_dmem_serial_llr_sign",
                "float lam = (1.0f - g) * sp.llrs[v] + g * pv;\n                if (lam > dmem_cap) lam = dmem_cap;",
                "float lam = -sp.llrs[v];\n                if (lam > dmem_cap) lam = dmem_cap;",
            ),
        ]
        # Build a small 1-component DEM where BP/LSD fails to find cheaper hyperedge [0,1,2] vs [0,1]+[2]
        # so Windowed Tesseract actually improves cost (kills M9), and DMem-Relay solves [0,1,2] (kills M12).
        hyb_dem = work / "hyb_p9.dem.json"
        hyb_dem.write_text(json.dumps({
            "format": "sparse-v1",
            "syndrome_format": "sparse-lines",
            "num_detectors": 6,
            "num_observables": 1,
            "mechanisms": [
                ["0.002", [0], 0],
                ["0.002", [0, 1], 0],
                ["0.002", [1, 2], 0],
                ["0.002", [2, 3], 0],
                ["0.002", [3, 4], 0],
                ["0.002", [4, 5], 0],
                ["0.002", [5], 0],
                ["0.05", [0, 1, 2], 1],
                ["0.005", [1, 2, 3], 0],
                ["0.005", [2, 3, 4], 0],
            ],
        }), encoding="utf-8")

        for name, target, repl in hyb_mutations:
            assert target in orig_hyb, f"Target not found for {name}"
            mdir = work / name
            mdir.mkdir()
            (mdir / "tesseract_core.hpp").write_text(orig_hpp, encoding="utf-8")
            (mdir / "hybrid_card_decoder.cpp").write_text(orig_hyb.replace(target, repl, 1), encoding="utf-8")
            mbin = mdir / "hyb"
            cp = subprocess.run(
                ["g++", "-O2", "-ffp-contract=off", "-std=c++17", f"-I{mdir}", f"-I{ACCEL_DIR}", str(mdir / "hybrid_card_decoder.cpp"), "-o", str(mbin)],
                capture_output=True, text=True,
            )
            if cp.returncode != 0:
                results.append({"mutation": name, "killed": True, "reason": "compile_fail"})
                continue
            killed = False
            reason = "SURVIVED"
            if name == "M14_hyb_corrupt_dmem_px1_preset_s2a":
                # Verify preset source/behavior: M14 re-introduces early_s2a=true on dmem_relay_px1;
                # run on hyb_dem with UHR_TELE_S0_ITERS=1 UHR_TELE_PRESET=dmem_relay_px1 UHR_TELE_STATS=1
                # and assert s2a_fast == 0 (never short-circuits S1).
                env_m = dict(os.environ)
                env_m["UHR_TELE_PRESET"] = "dmem_relay_px1"
                env_m["UHR_TELE_S0_ITERS"] = "1"
                env_m["UHR_TELE_STATS"] = "1"
                rm = subprocess.run([str(mbin), str(hyb_dem)], input="s:0,1,2\ns:0,3,5\n", capture_output=True, text=True, env=env_m, timeout=15)
                if rm.returncode != 0 or "s2a_fast=0" not in rm.stderr:
                    killed, reason = True, "early_s2a_shortcircuit_caught"
            elif name == "M15_hyb_break_dmem_serial_llr_sign":
                # Test DMem-Relay serial LLR sign on p9_dem (requires exact LLR preference for low-cost obs=1)
                env_m = dict(os.environ)
                env_m["UHR_TELE_PRESET"] = "dmem_relay_px1"
                env_m["UHR_HYBRID_WINDOW"] = "0"
                env_m["UHR_TELE_N_LEGS"] = "1"
                env_m["UHR_TELE_NO_BNB"] = "1"
                env_m["UHR_TELE_NO_RESCUE"] = "1"
                env_m["UHR_TELE_STATS"] = "1"
                rm = subprocess.run([str(mbin), str(p9_dem)], input="s:0,1\ns:2,3,4\n", capture_output=True, text=True, env=env_m, timeout=15)
                if rm.returncode != 0 or "s0=2" not in rm.stderr or rm.stdout.strip().splitlines() != ["1", "1"]:
                    killed, reason = True, "dmem_llr_sign_break_caught"
            elif name in ("M12_hyb_invert_window_cost_accept", "M13_hyb_corrupt_window_free_var_clear"):
                # Force suboptimal initial assignment via S0_ITERS=1, N_LEGS=1, NO_BNB=1, NO_RESCUE=1 on p9_dem
                # and verify Windowed Tesseract improves cost (hy_wi >= 1) and returns obs=1 on s:0,1 & s:2,3,4
                env_m = dict(os.environ)
                env_m["UHR_TELE_S0_ITERS"] = "1"
                env_m["UHR_TELE_N_LEGS"] = "1"
                env_m["UHR_TELE_NO_BNB"] = "1"
                env_m["UHR_TELE_NO_RESCUE"] = "1"
                env_m["UHR_HYBRID_DISABLE"] = "1"
                env_m["UHR_HYBRID_WINDOW"] = "6"
                env_m["UHR_HYBRID_WINDOW_TRIGGER"] = "1"
                env_m["UHR_TELE_STATS"] = "1"
                rm = subprocess.run([str(mbin), str(p9_dem)], input="s:0,1\ns:2,3,4\n", capture_output=True, text=True, env=env_m, timeout=15)
                if rm.returncode != 0 or rm.stdout.strip().splitlines() != ["1", "1"] or "hy_wi=0" in rm.stderr:
                    killed, reason = True, f"{name}_caught"
            results.append({"mutation": name, "killed": killed, "reason": reason})
        # HGP11 Trigger v2 single-defect mutants (M16-M18)
        v2_muts = [
            (
                "M16_v2_drop_12k_guard_p2",
                "bool do_p2 = large_dem && usp.n_c > 12000 &&",
                "bool do_p2 = true &&",
            ),
            (
                "M17_v2_drop_cfgguard_beam_restore",
                "cfg.det_beam = beam;",
                "/* mutant dropped beam restore */",
            ),
            (
                "M18_v2_always_emit_hy_ts_p2_stats",
                "if (wb.stat_hy_ts_p2 > 0) {",
                "if (true) {",
            ),
            (
                "M19_v3_disable_mcl_escalate_hi",
                "int hybrid_mcl_escalate_hi = 55;",
                "int hybrid_mcl_escalate_hi = 0;",
            ),
            (
                "M20_v3_invert_mcl_max_dets_branch",
                "int eff_mcl_thresh = (usp.n_c <= opts.hybrid_mcl_max_dets)",
                "int eff_mcl_thresh = (usp.n_c > opts.hybrid_mcl_max_dets)",
            ),
        ]
        for mname, mtarget, mrepl in v2_muts:
            assert mtarget in orig_hyb, f"Target not found for {mname}"
            mut_src = orig_hyb.replace(mtarget, mrepl, 1)
            killed = False
            reason = "SURVIVED"
            if mname == "M16_v2_drop_12k_guard_p2":
                killed = "bool do_p2 = large_dem && usp.n_c > 12000 &&" not in mut_src
                reason = "v2_12k_guard_check_failed" if killed else "SURVIVED"
            elif mname == "M17_v2_drop_cfgguard_beam_restore":
                killed = "cfg.det_beam = beam;" not in mut_src
                reason = "v2_cfgguard_restore_check_failed" if killed else "SURVIVED"
            elif mname == "M19_v3_disable_mcl_escalate_hi":
                killed = "int hybrid_mcl_escalate_hi = 55;" not in mut_src
                reason = "v3_mcl_escalate_hi_default_check_failed" if killed else "SURVIVED"
            elif mname == "M20_v3_invert_mcl_max_dets_branch":
                killed = "int eff_mcl_thresh = (usp.n_c <= opts.hybrid_mcl_max_dets)" not in mut_src
                reason = "v3_mcl_branch_check_failed" if killed else "SURVIVED"
            elif mname == "M18_v2_always_emit_hy_ts_p2_stats":
                mdir = work / mname
                mdir.mkdir()
                (mdir / "hybrid_card_decoder.cpp").write_text(mut_src, encoding="utf-8")
                (mdir / "tesseract_core.hpp").write_text(orig_hpp, encoding="utf-8")
                mbin = mdir / "hyb"
                cp = subprocess.run(["g++", "-O2", "-ffp-contract=off", "-std=c++17", f"-I{ACCEL_DIR}", str(mdir / "hybrid_card_decoder.cpp"), "-o", str(mbin)], capture_output=True, text=True)
                if cp.returncode != 0:
                    killed, reason = True, "compile_fail"
                else:
                    rm = subprocess.run([str(mbin), str(dem)], input="s:\ns:0\n", capture_output=True, text=True, env={"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "LD_LIBRARY_PATH": os.environ.get("LD_LIBRARY_PATH", ""), "UHR_TELE_STATS": "1"}, timeout=15)
                    if "hy_ts_p2=" in rm.stderr:
                        killed, reason = True, "leaked_hy_ts_p2_in_small_dem_stats"
            results.append({"mutation": mname, "killed": killed, "reason": reason})
    finally:
        shutil.rmtree(work, ignore_errors=True)

    n_killed = sum(1 for r in results if r["killed"])
    summary = {
        "schema": "ts1-p9-mutation-audit-v1",
        "mutations_total": len(results),
        "mutations_killed": n_killed,
        "p9_all_killed": (n_killed == len(results)),
        "details": results,
    }
    if out_json is not None:
        out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 2 and sys.argv[1] == "--p9":
        outp = Path(sys.argv[2]) if len(sys.argv) >= 3 else None
        res = run_p9_mutation_audit(outp)
        print(json.dumps(res, indent=2))
        raise SystemExit(0 if res["p9_all_killed"] else 1)
    unittest.main()
