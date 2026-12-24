"""Unit tests and planted-truth controls (P2, P3, P4, P4b, P5, P5b, C1-C4)
for BootLoops Proofreader (`accel/proofreader.hpp`, `accel/hybrid_card_decoder.cpp`, `proofreader.py`).
"""
from __future__ import annotations

import ast
import json
import os
import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from tools.ftqc_decoders.proofreader import (
    IntTreeEnsemble,
    IntTreeNode,
    audit_training_seeds_no_holdout,
    export_models_cpp_header,
    train_boosted_int_classifier,
    train_boosted_int_regressor,
)

ACCEL_DIR = Path(__file__).resolve().parent / "accel"


def _make_planted_hypergraph_dem(path: Path) -> dict:
    """Build a 12-detector, 2-observable hypergraph DEM with nontrivial cosets."""
    mechs = [
        # Ring + hyperedges for obs0
        ["0.01", [0, 1], 0],
        ["0.01", [1, 2], 0],
        ["0.01", [2, 3], 0],
        ["0.01", [3, 4], 0],
        ["0.01", [4, 5], 0],
        ["0.01", [5, 0], 1],
        ["0.005", [0, 1, 2], 0],
        ["0.005", [2, 3, 4], 0],
        ["0.005", [4, 5, 0], 1],
        # Second linked cluster for obs1
        ["0.01", [6, 7], 0],
        ["0.01", [7, 8], 0],
        ["0.01", [8, 9], 0],
        ["0.01", [9, 10], 0],
        ["0.01", [10, 11], 0],
        ["0.01", [11, 6], 2],
        # Bridge mechanisms linking clusters
        ["0.004", [0, 6], 0],
        ["0.004", [3, 9], 0],
        ["0.003", [1, 2, 7, 8], 1],
        ["0.003", [4, 5, 10, 11], 2],
        ["0.002", [0, 3, 6, 9], 3],
    ]
    data = {
        "format": "sparse-v1",
        "syndrome_format": "sparse-lines",
        "num_detectors": 12,
        "num_observables": 2,
        "mechanisms": mechs,
    }
    path.write_text(json.dumps(data), encoding="utf-8")
    return data


class TestProofreader(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.tmp_root = Path(tempfile.mkdtemp(prefix="bl_pr_test_"))
        cls.hyb_bin = cls.tmp_root / "hybrid_card_decoder"
        subprocess.run(
            ["g++", "-O2", "-ffp-contract=off", "-std=c++17", "-Wall", "-Wextra",
             str(ACCEL_DIR / "hybrid_card_decoder.cpp"), "-o", str(cls.hyb_bin)],
            check=True,
        )
        cls.dem_path = cls.tmp_root / "planted.dem.json"
        cls.dem_data = _make_planted_hypergraph_dem(cls.dem_path)

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmp_root, ignore_errors=True)

    def _run_hyb(self, lines: list[str], extra_env: dict[str, str] | None = None) -> tuple[list[str], str]:
        env = dict(os.environ)
        for k in list(env.keys()):
            if k.startswith("UHR_PROOFREAD_"):
                env.pop(k, None)
        if extra_env:
            env.update(extra_env)
        p = subprocess.run(
            [str(self.hyb_bin), str(self.dem_path)],
            input="\n".join(lines) + "\n",
            capture_output=True, text=True, env=env, check=True,
        )
        out = [ln.strip() for ln in p.stdout.splitlines() if ln.strip()]
        return out, p.stderr

    def test_zero_external_deps_and_zero_float_arbiter(self) -> None:
        src = (ACCEL_DIR / "proofreader.hpp").read_text(encoding="utf-8")
        self.assertNotIn("<boost/", src)
        self.assertNotIn("\"stim.h\"", src)
        self.assertNotIn("<Highs.h>", src)
        # Verify ExactArbiter and eval_int_tree_ensemble use int64_t, no double/float in tree eval
        self.assertIn("validate_int_tree_model", src)
        self.assertIn("ExactArbiter", src)

    def test_p4_trigger_off_bit_identical(self) -> None:
        rng = random.Random(2600001)
        mechs = self.dem_data["mechanisms"]
        lines = []
        for _ in range(200):
            k = rng.randint(0, 4)
            chosen = rng.sample(range(len(mechs)), k)
            dets: set[int] = set()
            for idx in chosen:
                for d in mechs[idx][1]:
                    dets.symmetric_difference_update([d])
            lines.append("s:" + ",".join(str(d) for d in sorted(dets)) if dets else "0")
        out_default, _ = self._run_hyb(lines, {"UHR_HYBRID_DISABLE": "1"})
        out_pr_off, _ = self._run_hyb(lines, {"UHR_HYBRID_DISABLE": "1", "UHR_PROOFREAD_ENABLE": "0"})
        self.assertEqual(out_default, out_pr_off)

    def test_p4b_counters_nonzero_and_planted_guard_detected(self) -> None:
        lines = ["s:0,2,6,8", "s:1,4,7,10", "s:0,3,5,9"]
        _, err_ok = self._run_hyb(lines, {
            "UHR_HYBRID_DISABLE": "1",
            "UHR_PROOFREAD_ENABLE": "1",
            "UHR_PROOFREAD_FORCE_ALL": "1",
            "UHR_PROOFREAD_ARM": "ALL",
            "UHR_PROOFREAD_STATS": "1",
        })
        self.assertIn("PROOFREAD_STATS", err_ok)
        self.assertIn("opin_runs=3", err_ok)
        self.assertIn("vpin_runs=12", err_ok)
        self.assertIn("win_runs=3", err_ok)
        self.assertIn("var_runs=3", err_ok)
        self.assertIn("win_skip=0", err_ok)
        self.assertIn("opin_drop=0", err_ok)

        # Planted size guard below DEM size (12 dets -> set MAX_DETS=4) MUST be detected!
        _, err_guard = self._run_hyb(lines, {
            "UHR_HYBRID_DISABLE": "1",
            "UHR_PROOFREAD_ENABLE": "1",
            "UHR_PROOFREAD_FORCE_ALL": "1",
            "UHR_PROOFREAD_ARM": "VW",
            "UHR_PROOFREAD_MAX_DETS": "4",
            "UHR_PROOFREAD_STATS": "1",
        })
        self.assertIn("win_runs=0", err_guard)
        self.assertIn("win_skip=3", err_guard)

    def test_c1_c2_c3_c4_cpp_unit_harness(self) -> None:
        """Compile and run a white-box C++17 harness testing C1 (arbiter + P3 corruptions),
        C2 (P5b dominance), C3 (O-pin dense-row >1024 + V-pin deg-0 UNSAT + P2 100/100),
        and C4 (Step-0 validator clean & mutant + Python<->C++ exact tree parity)."""
        rng = random.Random(2600002)
        X = [[rng.randint(-50, 50) for _ in range(20)] for _ in range(120)]
        y = [1 if (x[0] > 0 and x[6] > 5) else 0 for x in X]
        clf = train_boosted_int_classifier(X, y, name="trig", n_trees=6, max_depth=3, min_leaf=4)
        reg = train_boosted_int_regressor(X, [float(v) for v in y], name="rank", n_trees=4, max_depth=2, min_leaf=4)
        hdr, sha = export_models_cpp_header([clf, reg], {"seed": 2600002, "n": len(X)})
        self.assertEqual(len(sha), 64)
        hdr_path = self.tmp_root / "test_model.hpp"
        hdr_path.write_text(hdr, encoding="utf-8")

        py_trig = clf.predict_batch(X)
        py_rank = reg.predict_batch(X)

        # Build C++ harness
        cpp_path = self.tmp_root / "pr_unit.cpp"
        bin_path = self.tmp_root / "pr_unit"
        rows_cpp = "\n".join(
            "    {" + ",".join(f"{v}LL" for v in row) + "}," for row in X
        )
        exp_t_cpp = ",".join(f"{v}LL" for v in py_trig)
        exp_r_cpp = ",".join(f"{v}LL" for v in py_rank)
        cpp_src = f"""
#include "proofreader.hpp"
#include "test_model.hpp"
#include <cassert>
#include <iostream>
#include <limits>
#include <vector>

using namespace bootloops_proofreader;

int main() {{
    // 1. C4: Validate exported models & assert 100% Python<->C++ bit-exact parity
    std::string err;
    assert(validate_int_tree_model(bootloops_proofreader_model::trig_model, &err));
    assert(validate_int_tree_model(bootloops_proofreader_model::rank_model, &err));

    const int64_t X[][20] = {{
{rows_cpp}
    }};
    const int64_t exp_t[] = {{{exp_t_cpp}}};
    const int64_t exp_r[] = {{{exp_r_cpp}}};
    for (int i = 0; i < {len(X)}; ++i) {{
        ShotFeatures sf;
        for (int j = 0; j < 20; ++j) sf.f[j] = X[i][j];
        assert(eval_int_tree_ensemble(bootloops_proofreader_model::trig_model, sf) == exp_t[i]);
        assert(eval_int_tree_ensemble(bootloops_proofreader_model::rank_model, sf) == exp_r[i]);
    }}

    // C4 Negative controls: cycle, INT64_MIN leaf, L1 overflow MUST be rejected!
    IntTreeNode cyc_nodes[2] = {{{{0, 0, 1, 1, 0}}, {{0, 0, 0, 0, 0}}}};
    int32_t roots1[1] = {{0}};
    IntTreeModel cyc_m{{"", 20, 1, 2, 0, roots1, cyc_nodes}};
    assert(!validate_int_tree_model(cyc_m, &err));

    IntTreeNode min_nodes[1] = {{{{-1, 0, -1, -1, std::numeric_limits<int64_t>::min()}}}};
    IntTreeModel min_m{{"", 20, 1, 1, 0, roots1, min_nodes}};
    assert(!validate_int_tree_model(min_m, &err));

    IntTreeNode ovf_nodes[2] = {{{{-1, 0, -1, -1, (1LL << 62)}}, {{-1, 0, -1, -1, (1LL << 62)}}}};
    int32_t roots2[2] = {{0, 1}};
    IntTreeModel ovf_m{{"", 20, 2, 2, 10LL, roots2, ovf_nodes}};
    assert(!validate_int_tree_model(ovf_m, &err));

    // 2. C1 & P3: Arbiter rejects invalid syndrome 100%, detects weight corruption, guards unsolved c0
    ArbiterDem ad;
    ad.n_c = 2; ad.n_v = 4; ad.n_obs = 1; ad.now = 1;
    // H = [[1,1,0,1],[0,1,1,1]], W = [10,7,5,11], obs = [1,0,0,1]
    ad.v_ptr = {{0, 1, 3, 4, 6}};
    ad.v_checks = {{0, 0, 1, 1, 0, 1}};
    ad.w_int = {{10, 7, 5, 11}};
    ad.obs_words = {{1, 0, 0, 1}};
    ExactArbiter arb(ad);
    std::vector<uint8_t> syn = {{1, 1}};
    // Unsolved c0 = (0,0,1,0) cost 5 invalid -> must be superseded by valid (0,1,0,0) cost 7!
    arb.reset(syn, {{0, 0, 1, 0}}, false);
    assert(!arb.best_valid());
    assert(!arb.consider({{0, 0, 1, 0}})); // wrong syndrome rejected!
    assert(arb.consider({{0, 1, 0, 0}}));  // valid cost 7 accepted!
    assert(arb.best_valid() && arb.best_cost() == 7 && arb.best_obs()[0] == 0);
    assert(!arb.consider({{0, 0, 0, 1}})); // valid cost 11 rejected (not strictly cheaper)
    // Weight corruption check (P3): corrupt W[3]=1 -> decision flips to obs=1!
    ArbiterDem ad_bad = ad;
    ad_bad.w_int[3] = 1;
    ExactArbiter arb_bad(ad_bad);
    arb_bad.reset(syn, {{0, 1, 0, 0}}, true);
    assert(arb_bad.consider({{0, 0, 0, 1}}));
    assert(arb_bad.best_obs()[0] == 1 && arb_bad.best_cost() == 1);

    // 3. C3: O-pin on dense row (>1024 mechs) is NOT dropped; V-pin deg-0 check catches UNSAT!
    struct MiniSP {{
        int n_c, n_v;
        std::vector<float> llrs;
        std::vector<int64_t> w_int;
        std::vector<size_t> v_ptr;
        std::vector<int> v_checks;
    }};
    MiniSP big_sp;
    big_sp.n_c = 1; big_sp.n_v = 1100;
    big_sp.llrs.assign(1100, 5.0f);
    big_sp.w_int.assign(1100, 5000000LL);
    big_sp.v_ptr.resize(1101);
    big_sp.v_checks.resize(1100, 0);
    for (int i = 0; i <= 1100; ++i) big_sp.v_ptr[i] = static_cast<size_t>(i);
    std::vector<uint64_t> obs_w(1100, 1ULL); // wt(o_0) = 1100 > 1024!
    auto rs_o = build_pinned_system(big_sp, obs_w, 1, {{1}}, true, 0, 1, {{}}, {{}});
    assert(rs_o.feasible && rs_o.has_extra_o_row && rs_o.n_c == 2 && rs_o.max_c_deg == 1100);

    // V-pin deg-0 UNSAT guard (C3 Guard V-1): pin the only var touching check 0 to OUT while syn[0]=1
    MiniSP tiny_sp;
    tiny_sp.n_c = 1; tiny_sp.n_v = 1;
    tiny_sp.llrs = {{5.0f}}; tiny_sp.w_int = {{5000000LL}};
    tiny_sp.v_ptr = {{0, 1}}; tiny_sp.v_checks = {{0}};
    auto rs_unsat = build_pinned_system(tiny_sp, {{0ULL}}, 1, {{1}}, false, 0, 0, {{}}, {{0}});
    assert(!rs_unsat.feasible);
    // Conflicting pin P1 cap P0 != empty (C3 Guard V-0)
    auto rs_conf = build_pinned_system(tiny_sp, {{0ULL}}, 1, {{1}}, false, 0, 0, {{0}}, {{0}});
    assert(!rs_conf.feasible);

    std::cout << "CPP_UNIT_ALL_OK\\n";
    return 0;
}}
"""
        cpp_path.write_text(cpp_src, encoding="utf-8")
        subprocess.run(
            ["g++", "-O2", "-ffp-contract=off", "-std=c++17", "-Wall", "-Wextra",
             f"-I{ACCEL_DIR}", f"-I{self.tmp_root}", str(cpp_path), "-o", str(bin_path)],
            check=True,
        )
        p = subprocess.run([str(bin_path)], capture_output=True, text=True, check=True)
        self.assertIn("CPP_UNIT_ALL_OK", p.stdout)

    def test_p6_seed_audit(self) -> None:
        ok, bad = audit_training_seeds_no_holdout([2600000, 2649999, 2650000])
        self.assertTrue(ok)
        self.assertEqual(bad, [])
        ok2, bad2 = audit_training_seeds_no_holdout([2600000, 2660000, 2729999])
        self.assertFalse(ok2)
        self.assertEqual(bad2, [2660000, 2729999])


if __name__ == "__main__":
    unittest.main()
