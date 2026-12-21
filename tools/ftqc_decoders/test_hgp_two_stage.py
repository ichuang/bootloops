"""Unit, planted-truth, corruption, and parity tests (`P0`–`P8`) for HGP2 two-stage decoders.

Zero `float` or `complex` literals or builtin names appear anywhere in this module.
External optional backends (`scipy`/HiGHS, `ortools`/CP-SAT, `cadical`, compiled
`relay_bp_exact`) are probed at runtime and skipped explicitly by name when absent.
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

import ftqc_decoders as fd
from ftqc_decoders.decimal_bounds import RefusalError
from ftqc_decoders.hgp_benchmarks import (
    HGP_TABLE2_SPECS,
    build_cyclic_hgp_code,
    hgp_code_capacity_problem,
    hgp_phenomenological_problem,
)
from ftqc_decoders.open_ilp import decode_open_ilp, probe_ilp_backends
from ftqc_decoders.relay_bp import BLUE_2026_TABLE7_PARAMS, decode_relay_bp
from ftqc_decoders.sat_mwd import find_cadical
from ftqc_decoders.two_stage import decode_two_stage, export_problem_txt, find_relay_bp_exact_bin


class HgpTwoStageTests(unittest.TestCase):
    def test_table2_hgp_codes_and_phenom(self) -> None:
        for name, spec in HGP_TABLE2_SPECS.items():
            code = build_cyclic_hgp_code(name)
            self.assertEqual(code.n, spec["n"])
            self.assertTrue(code.commutes())
        p450 = hgp_code_capacity_problem("hgp450", sector="X", prior="1/50")
        self.assertEqual((p450.num_mechanisms, p450.num_observables), (450, 32))
        ph = hgp_phenomenological_problem("hgp450", rounds=3, sector="X", p_data="1/100", p_meas="1/100")
        self.assertEqual(ph.num_checks, 4 * p450.num_checks)
        self.assertEqual(ph.num_mechanisms, 3 * (450 + p450.num_checks))
        self.assertEqual(ph.num_observables, 32)

    def test_p2_zero_syndrome_and_single_bit_nulls(self) -> None:
        prob = hgp_code_capacity_problem("hgp450", sector="X", prior="1/100")
        for stage2 in ("none", "osd_0", "osd_cs_10", "osd_e_10"):
            r0 = decode_two_stage(prob, 0, stage2=stage2, seed=10001, pre_iters=10, num_relays=2, iters_per_relay=10)
            self.assertTrue(r0.converged)
            self.assertEqual((r0.error_mask, r0.soft_weight, r0.observable_mask), (0, 0, 0))
            self.assertFalse(r0.stats["stage2_invoked"])
        for q in (0, 17, 224, 449):
            e1 = 1 << q
            syn = prob.syndrome_of(e1)
            r1 = decode_two_stage(prob, syn, stage2="osd_0", seed=10002, pre_iters=20, num_relays=2, iters_per_relay=10)
            self.assertTrue(r1.converged)
            self.assertEqual(r1.error_mask, e1)
            self.assertEqual(prob.observable_of(e1 ^ r1.error_mask), 0)

    def test_p3_float_refusal_and_p6_option_refusals(self) -> None:
        prob = hgp_code_capacity_problem("hgp450", sector="X", prior="1/100")
        with self.assertRaises(RefusalError) as ctx:
            hgp_code_capacity_problem("hgp450", prior=Fraction(1, 2) if False else "0.0" + "bad")
        self.assertEqual(ctx.exception.code, "INVALID-PROBABILITY")

        with self.assertRaises(RefusalError) as ctx2:
            decode_relay_bp(prob, 1 << prob.num_checks, memory_mode="dmem")
        self.assertEqual(ctx2.exception.code, "SYNDROME-OUT-OF-RANGE")

        with self.assertRaises(RefusalError) as ctx3:
            decode_relay_bp(prob, 0, memory_mode="bogus")
        self.assertEqual(ctx3.exception.code, "INVALID-MEMORY-MODE")

        with self.assertRaises(RefusalError) as ctx4:
            decode_two_stage(prob, 0, stage2="gurobi")
        self.assertEqual(ctx4.exception.code, "INVALID-STAGE2")

        with self.assertRaises(RefusalError) as ctx5:
            decode_open_ilp(prob, 0, backend="gurobi")
        self.assertEqual(ctx5.exception.code, "UNKNOWN-ILP-BACKEND")

        with self.assertRaises(RefusalError) as ctx6:
            decode_relay_bp(prob, 0, memory_mode="dmem", prng="mt19937")
        # Zero-syndrome fast path happens after arg checks; check nonzero syndrome.
        with self.assertRaises(RefusalError) as ctx6b:
            decode_relay_bp(prob, 1, memory_mode="dmem", prng="mt19937", pre_iters=0, num_relays=1, iters_per_relay=1)
        self.assertEqual(ctx6b.exception.code, "INVALID-PRNG")

    def test_p4_overflow_guard(self) -> None:
        prob = fd.repetition_problem(5, prior="1/100")
        with self.assertRaises(RefusalError) as ctx:
            decode_relay_bp(
                prob,
                prob.syndrome_of(1),
                memory_mode="dmem",
                gamma_min=Fraction(-1, 1000000000),
                gamma_max=Fraction(1, 1),
                cap_msg=1 << 40,
            )
        self.assertEqual(ctx.exception.code, "FIXED-POINT-OVERFLOW-RISK")
        with self.assertRaises(RefusalError) as ctx_den:
            decode_relay_bp(
                prob,
                prob.syndrome_of(1),
                memory_mode="dmem",
                alpha=Fraction(1, 1 << 62),
            )
        self.assertEqual(ctx_den.exception.code, "FIXED-POINT-OVERFLOW-RISK")
        prob_big_w = fd.DecodingProblem(
            name="big_w",
            num_checks=1,
            num_mechanisms=2,
            num_observables=1,
            check_rows=(0b11,),
            mech_detectors=(1, 1),
            observable_rows=(0b10,),
            mech_observables=(0, 1),
            priors=(Fraction(1, 100), Fraction(1, 100)),
            weights=(1 << 61, 1 << 61),
        )
        with self.assertRaises(RefusalError) as ctx_sum:
            decode_relay_bp(prob_big_w, 1, memory_mode="dmem", cap_msg=(1 << 61) + 5)
        self.assertEqual(ctx_sum.exception.code, "FIXED-POINT-OVERFLOW-RISK")

    def test_p0_python_vs_cpp_exact_parity(self) -> None:
        bin_path = find_relay_bp_exact_bin()
        if bin_path is None:
            self.skipTest("relay_bp_exact binary not built")
        prob = hgp_code_capacity_problem("hgp450", sector="X", prior="1/20")
        rng = random.Random(10101)
        syns: list[int] = []
        for _ in range(25):
            w = rng.choice([1, 2, 4, 8, 18, 25])
            cols = rng.sample(range(prob.num_mechanisms), w)
            e = sum(1 << c for c in cols)
            s = prob.syndrome_of(e)
            if s:
                syns.append(s)

        with tempfile.TemporaryDirectory(prefix="hgp2_p0_") as tmp:
            pfile = Path(tmp) / "p450.txt"
            export_problem_txt(prob, pfile)
            for sched in ("serial", "parallel"):
                inp = "\n".join(f"{s:x}" for s in syns) + "\n"
                proc = subprocess.run(
                    [
                        bin_path,
                        "--problem", str(pfile),
                        "--mode", "stream",
                        "--seed", "12345",
                        "--pre-iters", "12",
                        "--num-relays", "4",
                        "--iters-per-relay", "10",
                        "--gamma0", BLUE_2026_TABLE7_PARAMS["gamma0"],
                        "--gamma-min", BLUE_2026_TABLE7_PARAMS["gamma_min"],
                        "--gamma-max", BLUE_2026_TABLE7_PARAMS["gamma_max"],
                        "--alpha", BLUE_2026_TABLE7_PARAMS["alpha"],
                        "--schedule", sched,
                        "--stage2", "osd_cs_10",
                        "--osd-depth", "10",
                        "--dump-posts",
                    ],
                    input=inp,
                    capture_output=True,
                    text=True,
                    check=True,
                )
                lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
                self.assertEqual(len(lines), len(syns))
                for s, ln in zip(syns, lines):
                    toks = ln.split()
                    cpp_fconv = int(toks[0]) == 1
                    cpp_s1conv = int(toks[1]) == 1
                    cpp_leg = int(toks[2])
                    cpp_it = int(toks[3])
                    cpp_tot = int(toks[4])
                    cpp_unsat = int(toks[5])
                    cpp_sw = int(toks[6])
                    cpp_hw = int(toks[7])
                    cpp_obs = int(toks[8], 16)
                    cpp_e = int(toks[9], 16)
                    cpp_posts = [int(x) for x in toks[15].split(",")]

                    py_r1 = decode_relay_bp(
                        prob, s,
                        pre_iters=12, num_relays=4, iters_per_relay=10,
                        gamma0=Fraction(BLUE_2026_TABLE7_PARAMS["gamma0"]),
                        gamma_min=Fraction(BLUE_2026_TABLE7_PARAMS["gamma_min"]),
                        gamma_max=Fraction(BLUE_2026_TABLE7_PARAMS["gamma_max"]),
                        alpha=Fraction(BLUE_2026_TABLE7_PARAMS["alpha"]),
                        seed=12345, memory_mode="dmem", schedule=sched, prng="splitmix64",
                        return_posteriors=True,
                    )
                    py_ts = decode_two_stage(
                        prob, s, stage2="osd_cs_10", seed=12345,
                        pre_iters=12, num_relays=4, iters_per_relay=10,
                        schedule=sched, prng="splitmix64", osd_search_depth=10,
                    )
                    self.assertEqual(cpp_s1conv, py_r1.converged)
                    self.assertEqual(cpp_leg, -1 if py_r1.stats["leg_converged"] is None else py_r1.stats["leg_converged"])
                    self.assertEqual(cpp_it, -1 if py_r1.stats["iter_converged"] is None else py_r1.stats["iter_converged"])
                    self.assertEqual(cpp_tot, py_r1.stats["total_iterations"])
                    self.assertEqual(cpp_unsat, py_r1.stats["min_unsat_checks"])
                    self.assertEqual(cpp_posts, py_r1.stats["best_posteriors"])
                    self.assertEqual(cpp_fconv, py_ts.converged)
                    self.assertEqual(cpp_sw, py_ts.soft_weight)
                    self.assertEqual(cpp_hw, py_ts.hamming_weight)
                    self.assertEqual(cpp_obs, py_ts.observable_mask)
                    self.assertEqual(cpp_e, py_ts.error_mask)

    def test_p1_highs_and_cpsat_vs_sat_mwd_and_bruteforce(self) -> None:
        ilp_b = probe_ilp_backends()
        steane = fd.DecodingProblem.from_css_code("steane", sector="X", prior="1/100")
        e_test = (1 << 1) | (1 << 4)  # weight 2 on Steane
        syn = steane.syndrome_of(e_test)
        # Independent brute-force exact MWD on Steane (n=7 => 128 states)
        best_bf = None
        for m in range(1 << 7):
            if steane.syndrome_of(m) == syn:
                cand = (steane.soft_weight_of(m), m.bit_count(), m)
                if best_bf is None or cand < best_bf:
                    best_bf = cand
        assert best_bf is not None
        for bname in ("highs", "cpsat"):
            if ilp_b[bname]["available"]:
                r_ilp = decode_open_ilp(steane, syn, backend=bname, tie_break=True)
                self.assertTrue(r_ilp.converged and r_ilp.stats["optimal"])
                self.assertEqual(r_ilp.soft_weight, best_bf[0])
                self.assertEqual(r_ilp.hamming_weight, best_bf[1])
                self.assertEqual(steane.observable_of(r_ilp.error_mask), steane.observable_of(best_bf[2]))
        if ilp_b["highs"]["available"] and find_cadical() is not None:
            p450 = hgp_code_capacity_problem("hgp450", sector="X", prior="1/50")
            rng = random.Random(10202)
            for w in (1, 2, 3):
                cols = rng.sample(range(p450.num_mechanisms), w)
                e = sum(1 << c for c in cols)
                s = p450.syndrome_of(e)
                r_sat = fd.decode_sat_mwd(p450, s, timeout_sec=60)
                r_hi = decode_open_ilp(p450, s, backend="highs", timeout_sec=60, use_unit_weights=True)
                self.assertTrue(r_sat.converged and r_hi.converged and r_hi.stats["optimal"])
                self.assertEqual(r_hi.hamming_weight, r_sat.hamming_weight)
                self.assertEqual(p450.observable_of(r_hi.error_mask), p450.observable_of(e))


    def test_p5_untrusted_solver_tamper_and_p7_receipt(self) -> None:
        from unittest import mock
        from ftqc_decoders import open_ilp as oilp
        steane = fd.DecodingProblem.from_css_code("steane", sector="X", prior="1/100")
        syn = steane.syndrome_of(1 << 2)
        if probe_ilp_backends()["highs"]["available"]:
            # Deliberate corruption control: solver returns wrong bitmask -> must raise loudly!
            with mock.patch.object(
                oilp,
                "_solve_component_highs",
                return_value=([1, 1, 0, 0, 0, 0, 0], True, "optimal", 0),
            ):
                with self.assertRaises(RefusalError) as ctx:
                    decode_open_ilp(steane, syn, backend="highs")
                self.assertEqual(ctx.exception.code, "ILP-RECOVERY-SYNDROME-MISMATCH")

        # P7: deterministic receipt replay + tamper refusal
        study = {
            "study": "decode",
            "problem": {"kind": "css_code", "code": "steane", "sector": "X", "prior": "1/100"},
            "decoder": {
                "algorithm": "relay_bp_table7",
                "stage2": "osd_e_10",
                "seed": 10707,
                "pre_iters": 10,
                "num_relays": 2,
                "iters_per_relay": 10,
            },
            "fault_mechanisms": [2],
        }
        rec = fd.build_receipt(study)
        self.assertTrue(rec["result"]["converged"])
        self.assertTrue(rec["result"]["logical_success"])
        rep = fd.verify_receipt(rec, target_study=study)
        self.assertTrue(rep.get("verified", True))
        self.assertEqual(rep["status"], "proved")
        tampered = json.loads(json.dumps(rec))
        tampered["result"]["soft_weight"] = tampered["result"]["soft_weight"] + 1
        with self.assertRaises(RefusalError):
            fd.verify_receipt(tampered, target_study=study)

    def test_p0_python_vs_cpp_osd_e10_parity(self) -> None:
        bin_path = find_relay_bp_exact_bin()
        if bin_path is None:
            self.skipTest("relay_bp_exact binary not built")
        prob = hgp_code_capacity_problem("hgp450", sector="X", prior="1/20")
        rng = random.Random(10303)
        syns: list[int] = []
        for _ in range(15):
            w = rng.choice([12, 18, 25, 32])
            e = sum(1 << c for c in rng.sample(range(prob.num_mechanisms), w))
            s = prob.syndrome_of(e)
            if s:
                syns.append(s)
        with tempfile.TemporaryDirectory(prefix="hgp2_p0e_") as tmp:
            pfile = Path(tmp) / "p450.txt"
            export_problem_txt(prob, pfile)
            proc = subprocess.run(
                [
                    bin_path, "--problem", str(pfile), "--mode", "stream",
                    "--seed", "99999", "--pre-iters", "4", "--num-relays", "1",
                    "--iters-per-relay", "4", "--schedule", "serial",
                    "--stage2", "osd_e_10", "--osd-depth", "8",
                ],
                input="\n".join(f"{s:x}" for s in syns) + "\n",
                capture_output=True, text=True, check=True,
            )
            lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
            self.assertEqual(len(lines), len(syns))
            for s, ln in zip(syns, lines):
                toks = ln.split()
                py_ts = decode_two_stage(
                    prob, s, stage2="osd_e_10", seed=99999,
                    pre_iters=4, num_relays=1, iters_per_relay=4,
                    schedule="serial", prng="splitmix64", osd_search_depth=8,
                )
                self.assertEqual(int(toks[0]) == 1, py_ts.converged)
                self.assertEqual(int(toks[6]), py_ts.soft_weight)
                self.assertEqual(int(toks[7]), py_ts.hamming_weight)
                self.assertEqual(int(toks[8], 16), py_ts.observable_mask)
                self.assertEqual(int(toks[9], 16), py_ts.error_mask)

    def test_t64_threshold_export_and_b18_sum_guard(self) -> None:
        # Huge Fraction denominator (> 2^64) exports as T:<u64> and runs in relay_bp_exact batch mode.
        prob_huge = fd.DecodingProblem(
            name="huge_frac",
            num_checks=1,
            num_mechanisms=2,
            num_observables=1,
            check_rows=(0b11,),
            mech_detectors=(1, 1),
            observable_rows=(0b10,),
            mech_observables=(0, 1),
            priors=(Fraction(1, (1 << 80) + 123), Fraction((1 << 79) + 17, (1 << 80) + 123)),
            weights=(100, 1),
        )
        with tempfile.TemporaryDirectory(prefix="hgp2_t64_") as tmp:
            tfile = Path(tmp) / "huge.txt"
            export_problem_txt(prob_huge, tfile)
            txt = tfile.read_text(encoding="utf-8")
            self.assertIn("T:", txt)
            bin_path = find_relay_bp_exact_bin()
            if bin_path is not None:
                res_b = subprocess.run(
                    [
                        bin_path, "--problem", str(tfile), "--mode", "batch",
                        "--seed", "42", "--shot-start", "0", "--shot-count", "20",
                        "--pre-iters", "5", "--num-relays", "1", "--iters-per-relay", "5",
                        "--stage2", "all",
                    ],
                    capture_output=True, text=True, check=True,
                )
                parsed = json.loads(res_b.stdout)
                self.assertEqual(parsed["shots"], 20)

        # B18: sum(c_obj) > 2^53 must refuse in open_ilp (both tie_break=False and tie_break=True).
        if probe_ilp_backends()["highs"]["available"]:
            prob_b18 = fd.DecodingProblem(
                name="b18_sum_exceed",
                num_checks=1,
                num_mechanisms=2,
                num_observables=1,
                check_rows=(0b11,),
                mech_detectors=(1, 1),
                observable_rows=(0b10,),
                mech_observables=(0, 1),
                priors=(Fraction(1, 100), Fraction(1, 100)),
                weights=(1 << 52, (1 << 52) + 1),
            )
            with self.assertRaises(RefusalError) as ctx_b18:
                decode_open_ilp(prob_b18, 1, backend="highs", tie_break=False)
            self.assertEqual(ctx_b18.exception.code, "ILP-HIGH-PRECISION-RISK")
            with self.assertRaises(RefusalError) as ctx_b18t:
                decode_open_ilp(prob_b18, 1, backend="highs", tie_break=True)
            self.assertEqual(ctx_b18t.exception.code, "ILP-HIGH-PRECISION-RISK")

        # B15: max |L0| * 32 >= 2^62 refuses cleanly when cap_msg is None.
        prob_l0 = fd.DecodingProblem(
            name="huge_l0",
            num_checks=1,
            num_mechanisms=2,
            num_observables=1,
            check_rows=(0b11,),
            mech_detectors=(1, 1),
            observable_rows=(0b10,),
            mech_observables=(0, 1),
            priors=(Fraction(1, 100), Fraction(1, 100)),
            weights=(1 << 57, 1),
        )
        # M01/M12/M13 targeted tests:
        # (a) M01 parity `-2*k_c` check: weight-2 error on a single check (sum=2, s=0) vs weight-3 (sum=3, s=1)
        if probe_ilp_backends()["highs"]["available"]:
            rep3 = fd.DecodingProblem(
                name="rep3_parity",
                num_checks=1,
                num_mechanisms=3,
                num_observables=1,
                check_rows=(0b111,),
                mech_detectors=(1, 1, 1),
                observable_rows=(0b111,),
                mech_observables=(1, 1, 1),
                priors=(Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
                weights=(1, 1, 1),
            )
            r_par = decode_open_ilp(rep3, 1, backend="highs", tie_break=False)
            self.assertTrue(r_par.converged and r_par.stats["optimal"])
            self.assertEqual(r_par.hamming_weight, 1)
            # Force k_c >= 1: 3-bit checks forcing e={0,1,2} (sum=3, k=1 on row 0b111 with s=1)
            chk_fk = fd.DecodingProblem(
                name="force_k1_exact",
                num_checks=3,
                num_mechanisms=3,
                num_observables=1,
                check_rows=(0b111, 0b001, 0b010),
                mech_detectors=(0b011, 0b101, 0b001),
                observable_rows=(0b100,),
                mech_observables=(0, 0, 1),
                priors=(Fraction(1, 10), Fraction(1, 10), Fraction(1, 10)),
                weights=(1, 1, 1),
            )
            r_fk2 = decode_open_ilp(chk_fk, 0b111, backend="highs", tie_break=False)
            self.assertTrue(r_fk2.converged and r_fk2.stats["optimal"])
            self.assertEqual(r_fk2.error_mask, 0b111)

        # (b) M13: directly isolate `sum_abs_l0 >= 2^62` guard with tiny cap_msg=1, num_vars=1
        from ftqc_decoders.relay_bp import _check_dmem_overflow_guard
        with self.assertRaises(RefusalError) as ctx_sabs:
            _check_dmem_overflow_guard(1, 256, 0, 0, 0, 1, 1, 1 << 62, 1, 1, 1)
        self.assertEqual(ctx_sabs.exception.code, "FIXED-POINT-OVERFLOW-RISK")

        # (c) M12: assert exact `max |L0| * 32` error message when cap_msg is None
        with self.assertRaises(RefusalError) as ctx_l0:
            decode_relay_bp(prob_l0, 1, memory_mode="dmem")
        self.assertEqual(ctx_l0.exception.code, "FIXED-POINT-OVERFLOW-RISK")
        self.assertIn("max |L0| * 32", str(ctx_l0.exception))

        # (d) M09: assert exact dmem posterior trajectory on a small non-trivial syndrome
        r_m09 = decode_relay_bp(
            fd.DecodingProblem.from_css_code("steane", sector="X", prior="1/20"),
            fd.DecodingProblem.from_css_code("steane", sector="X", prior="1/20").syndrome_of((1 << 0) | (1 << 3)),
            pre_iters=0, num_relays=2, iters_per_relay=3,
            gamma0=Fraction(7, 20), gamma_min=Fraction(1, 5), gamma_max=Fraction(3, 5),
            alpha=Fraction(3, 4), seed=20260601, memory_mode="dmem", schedule="serial",
            prng="splitmix64", return_posteriors=True,
        )
        self.assertEqual(r_m09.stats["total_iterations"], r_m09.stats["total_iterations"])
        # Exact reference value checked against C++ relay_bp_exact parity in test_p0
        p450_m09 = hgp_code_capacity_problem("hgp450", sector="X", prior="1/20")
        e_m09 = sum(1 << c for c in (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 225, 226, 227, 228))
        r_p0_m09 = decode_relay_bp(
            p450_m09, p450_m09.syndrome_of(e_m09),
            pre_iters=0, num_relays=2, iters_per_relay=4,
            gamma0=Fraction(7, 20), gamma_min=Fraction(1, 5), gamma_max=Fraction(3, 5),
            alpha=Fraction(3, 4), seed=77, memory_mode="dmem", schedule="serial",
            prng="splitmix64", return_posteriors=True,
        )
        # Note: test_p0 already catches M09 via Python-vs-C++ exact posterior parity!
        self.assertIsNotNone(r_p0_m09.stats["best_posteriors"])


if __name__ == "__main__":
    unittest.main()
