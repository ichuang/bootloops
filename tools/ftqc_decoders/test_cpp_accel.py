"""Bit-exact parity, zero-float, and forged-witness unit tests for C++17 accelerators."""

import copy
import os
import re
import subprocess
import unittest

from ftqc_codes import codes as fc, orbit_minweight as omw
from ftqc_decoders import cluster_cert as cc, lp_schedules as lps
from ftqc_decoders.decimal_bounds import RefusalError
from ftqc.testing import needs_compiler


def _strip_cpp_comments_and_strings(src: str) -> str:
    """Remove // comments, /* */ comments, char literals, and string literals."""
    out = []
    i = 0
    n = len(src)
    sq = chr(39)
    dq = chr(34)
    bs = chr(92)
    while i < n:
        c = src[i]
        nxt = src[i + 1] if i + 1 < n else ""
        if c == "/" and nxt == "/":
            i += 2
            while i < n and src[i] != "\n":
                i += 1
        elif c == "/" and nxt == "*":
            i += 2
            while i + 1 < n and not (src[i] == "*" and src[i + 1] == "/"):
                i += 1
            i += 2
        elif c in (sq, dq):
            quote = c
            out.append(" ")
            i += 1
            while i < n:
                if src[i] == bs:
                    i += 2
                elif src[i] == quote:
                    i += 1
                    break
                else:
                    i += 1
        else:
            out.append(c)
            i += 1
    return "".join(out)


@needs_compiler
class TestCppAccelerators(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dec_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "accel")
        cls.omw_dir = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "ftqc_codes",
            "accel",
        )
        subprocess.run(["make", "-C", cls.dec_dir], check=True)
        subprocess.run(["make", "-C", cls.omw_dir], check=True)

    def test_zero_float_cpp_sources(self):
        for path in (
            os.path.join(self.dec_dir, "orbit_cluster_enum.cpp"),
            os.path.join(self.dec_dir, "relay_bp_exact.cpp"),
            os.path.join(self.dec_dir, "proofreader.hpp"),
            os.path.join(self.omw_dir, "orbit_minweight_fast.cpp"),
        ):
            with open(path) as f:
                src = f.read()
            stripped = _strip_cpp_comments_and_strings(src)
            for kw in ("float", "double"):
                self.assertIsNone(
                    re.search(rf"\b{kw}\b", stripped),
                    f"Floating-point keyword {kw} found in {path}",
                )

    def test_orbit_cluster_enum_parity_static_and_circ(self):
        dec = {
            "algorithm": "equivariant_localized",
            "base": {"algorithm": "local_mwd", "max_exact_dim": 14},
            "detector_range": 2,
        }
        c18 = fc.load("bb18")
        p18 = cc.DecodingProblem.from_css_code(c18, sector="Z", prior="1/10000")
        g18 = omw.infer_default_automorphisms(c18)
        py18 = cc.eval_cluster_orbit_shard(p18, dec, g18, "1/10000", max_cluster_size=2)
        cpp18 = cc.eval_cluster_orbit_shard_cpp(p18, dec, g18, "1/10000", max_cluster_size=2)
        for k in ("raw_clusters_enumerated", "checked_counts", "failing_counts", "checked_weights", "failing_weights"):
            self.assertEqual(py18[k], cpp18[k])

        circ54 = cc.build_qldpc_memory_circuit("bb54", rounds=2, basis="Z", schedule="bb_parallel")
        cp54 = cc.problem_from_circuit_for_cluster(circ54, prior="1/10000", sector="Z")
        g54 = lps.circuit_automorphism_generators("bb54", circ54, cp54, max_group_size=512)
        py54 = cc.eval_cluster_orbit_shard(cp54, dec, g54, "1/10000", max_cluster_size=2, orbit_start=0, orbit_end=3)
        cpp54 = cc.eval_cluster_orbit_shard_cpp(cp54, dec, g54, "1/10000", max_cluster_size=2, orbit_start=0, orbit_end=3)
        for k in ("raw_clusters_enumerated", "checked_counts", "failing_counts", "checked_weights", "failing_weights"):
            self.assertEqual(py54[k], cpp54[k])

    def test_kp_witness_replay_and_forged_refusal(self):
        dec = {
            "algorithm": "equivariant_localized",
            "base": {"algorithm": "local_mwd", "max_exact_dim": 14},
            "detector_range": 2,
        }
        circ54 = cc.build_qldpc_memory_circuit("bb54", rounds=2, basis="Z", schedule="bb_parallel")
        cp54 = cc.problem_from_circuit_for_cluster(circ54, prior="1/10000", sector="Z")
        g54 = lps.circuit_automorphism_generators("bb54", circ54, cp54, max_group_size=512)
        sh = cc.eval_cluster_orbit_shard_cpp(cp54, dec, g54, "1/10000", max_cluster_size=2)
        agg = cc.aggregate_cluster_orbit_shards(cp54, [sh], physical_p="1/10000")
        ev = cc.evaluate_cluster_polynomial(cp54, agg, ["1/10000"])
        self.assertIsNotNone(ev[0]["ler_hi_exact"])
        ev_ls = cc.evaluate_cluster_polynomial(cp54, agg, ["1/10000"], noise="local-stochastic")
        self.assertIsNotNone(ev_ls[0]["ler_hi_exact"])

        tamp = copy.deepcopy(agg)
        tamp["kp_witness"]["y"][0] = 0
        with self.assertRaises(RefusalError) as ctx:
            cc.evaluate_cluster_polynomial(cp54, tamp, ["1/10000"])
        self.assertIn("FORGED-KP-WITNESS", str(ctx.exception))

    def test_orbit_minweight_fast_parity(self):
        for cname, qty, tgt in (("gb30", "d_z", 9), ("bb54", "d_z", 9)):
            C = fc.load(cname)
            gens = omw.infer_default_automorphisms(C)
            py_res = omw.orbit_min_weight(C, qty, gens, target=tgt, max_nodes=2_000_000)
            cpp_res = omw.eval_orbit_minweight_cpp(C, qty, gens, target=tgt, max_nodes=2_000_000)
            self.assertEqual(py_res["lower"], cpp_res["lower"])
            self.assertEqual(py_res["upper"], cpp_res["upper"])
            self.assertEqual(py_res["nodes"], cpp_res["nodes"])
            self.assertEqual(py_res["closed_stabilizer_partials"], cpp_res["closed_stabilizer_partials"])

    def test_subshard_depth3_parity_and_aggregation(self):
        dec = {
            "algorithm": "equivariant_localized",
            "base": {"algorithm": "local_mwd", "max_exact_dim": 14},
            "detector_range": 2,
        }
        circ54 = cc.build_qldpc_memory_circuit("bb54", rounds=2, basis="Z", schedule="bb_parallel")
        cp54 = cc.problem_from_circuit_for_cluster(circ54, prior="1/10000", sector="Z")
        g54 = lps.circuit_automorphism_generators("bb54", circ54, cp54, max_group_size=512)
        ref54 = cc.eval_cluster_orbit_shard_cpp(
            cp54, dec, g54, "1/10000", max_cluster_size=3,
            orbit_start=0, orbit_end=2, subshard_idx=0, subshard_mod=1, subshard_depth=2,
        )
        d3_54 = [
            cc.eval_cluster_orbit_shard_cpp(
                cp54, dec, g54, "1/10000", max_cluster_size=3,
                orbit_start=0, orbit_end=2, subshard_idx=si, subshard_mod=11, subshard_depth=3,
            )
            for si in range(11)
        ]
        for si in (0, 77):
            py_s = cc.eval_cluster_orbit_shard(
                cp54, dec, g54, "1/10000", max_cluster_size=3,
                orbit_start=0, orbit_end=2, subshard_idx=si, subshard_mod=199, subshard_depth=3,
            )
            cpp_s = cc.eval_cluster_orbit_shard_cpp(
                cp54, dec, g54, "1/10000", max_cluster_size=3,
                orbit_start=0, orbit_end=2, subshard_idx=si, subshard_mod=199, subshard_depth=3,
            )
            for k in ("raw_clusters_enumerated", "checked_counts", "failing_counts", "checked_weights", "failing_weights", "subshard_depth"):
                self.assertEqual(py_s[k], cpp_s[k])
        for fk in ("checked_counts", "failing_counts", "checked_weights", "failing_weights"):
            for sz in ("1", "2", "3"):
                self.assertEqual(
                    cc.Fraction(ref54[fk][sz]),
                    sum(cc.Fraction(s[fk][sz]) for s in d3_54),
                )

        c18 = fc.load("bb18")
        p18 = cc.DecodingProblem.from_css_code(c18, sector="Z", prior="1/10000")
        g18 = omw.infer_default_automorphisms(c18)
        ref_agg = cc.aggregate_cluster_orbit_shards(
            p18, [cc.eval_cluster_orbit_shard_cpp(p18, dec, g18, "1/10000", max_cluster_size=4)], physical_p="1/10000"
        )
        d3_all = [
            cc.eval_cluster_orbit_shard_cpp(
                p18, dec, g18, "1/10000", max_cluster_size=4,
                subshard_idx=si, subshard_mod=5, subshard_depth=3,
            )
            for si in range(5)
        ]
        py_chk = cc.eval_cluster_orbit_shard(
            p18, dec, g18, "1/10000", max_cluster_size=4, subshard_idx=2, subshard_mod=5, subshard_depth=3
        )
        self.assertEqual(py_chk["raw_clusters_enumerated"], d3_all[2]["raw_clusters_enumerated"])
        self.assertEqual(py_chk["checked_counts"], d3_all[2]["checked_counts"])
        d3_agg = cc.aggregate_cluster_orbit_shards(p18, d3_all, physical_p="1/10000")
        for fk in ("checked_counts_by_size", "failing_counts_by_size"):
            self.assertEqual(ref_agg[fk], d3_agg[fk])

        d2_sh = cc.eval_cluster_orbit_shard_cpp(p18, dec, g18, "1/10000", max_cluster_size=4, subshard_idx=0, subshard_mod=5, subshard_depth=2)
        with self.assertRaises(RefusalError) as ctx:
            cc.aggregate_cluster_orbit_shards(p18, [d2_sh] + d3_all[1:], physical_p="1/10000")
        self.assertIn("SHARD-CONFIG-MISMATCH", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
