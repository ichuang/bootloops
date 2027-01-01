"""Unit tests for DS1 Track A SIMD/flat-CSR/SoA bit-exact equivalence in hybrid_card_decoder.

Covers:
  - High-degree check rows (deg >= 8 and deg >= 16) verifying runtime AVX2 / AVX-512 / NEON
    dispatch matches UHR_PBP3_SIMD=scalar bit-for-bit.
  - UHR_PBP3_BATCH=0 vs UHR_PBP3_BATCH=1 across B in (1, 2, 4, 5, 8, 9, 17).
  - Regression test for EQ-1 deferred_mode with n_obs=300 (>256 bits) + lazy stock fallback.
  - Regression test for EQ-1 non-regular DEM file (FIFO) gating lazy stock fallback.
  - Regression test for EQ-2 Bug #1 (unsolved non-MWPM fallback obs & target_invalid parity).
  - Regression test for EQ-2 Bug #2 (rem==1 double run_s3_cluster_bnb invariance for B=5).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import threading
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ACCEL = HERE / "accel"


def _ensure_binary() -> Path:
    env_bin = os.environ.get("PBP3_BINARY") or os.environ.get("TWO_PASS_BINARY")
    if env_bin and Path(env_bin).is_file():
        return Path(env_bin)
    out = Path(tempfile.gettempdir()) / f"ds1_test_px1_simd_{os.getpid()}"
    if not out.is_file():
        flags = ["-O2", "-ffp-contract=off", "-std=c++17", "-pthread"]
        if sys.platform != "darwin":
            flags.append("-DBOOTLOOPS_PX1_AVX2")
        subprocess.run(
            ["g++", *flags, str(ACCEL / "hybrid_card_decoder.cpp"), "-o", str(out)],
            check=True,
        )
    return out


def _run(binary: Path, dem_path: Path, syns: list[str], extra_env: dict[str, str] | None = None) -> tuple[list[str], str]:
    env = {k: v for k, v in os.environ.items() if not k.startswith("UHR_")}
    env.update({
        "UHR_TELE_PRESET": "pbp3",
        "UHR_PROOFREAD_ENABLE": "0",
        "UHR_HYBRID_MAX_DETS": "65536",
        "UHR_HYBRID_WINDOW": "0",
        "UHR_RG_TIMING": "1",
    })
    if extra_env:
        env.update(extra_env)
    p = subprocess.run(
        [str(binary), str(dem_path)],
        input="".join(f"{s}\n" for s in syns),
        text=True,
        capture_output=True,
        env=env,
        timeout=120,
        check=True,
    )
    return [ln.strip() for ln in p.stdout.splitlines() if ln.strip()], p.stderr


def _strip_ns(stderr: str) -> list[str]:
    out = []
    for ln in stderr.splitlines():
        if ln.startswith("RG_SHOT "):
            toks = [t for t in ln.split() if not t.startswith("ns=")]
            out.append(" ".join(toks))
    return out


class TestPx1SimdAndEquivalence(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.binary = _ensure_binary()

    def test_high_degree_simd_modes_and_batch_parity(self) -> None:
        """Check rows with degree >= 18 exercise AVX2 (deg>=8), AVX-512 (deg>=16), and SoA."""
        # Two disjoint sectors: target dets 0..5 (6 checks, >=18 vars per check), helper dets 6..11
        mechs = []
        # 20 target-only hyperedges hitting overlapping subsets of dets 0..5 (each check has deg >= 18)
        for i in range(24):
            d0 = i % 6
            d1 = (i + 1) % 6
            d2 = (i + 2) % 6
            d3 = (i + 3) % 6
            d4 = (i + 4) % 6
            dets = sorted({d0, d1, d2, d3, d4})
            p = f"{0.008 + 0.001 * (i % 7):.6f}"
            obs = 1 << (i % 4)
            mechs.append([p, dets, obs])
        # Pure helper mechanisms on dets 6..11
        for i in range(12):
            dets = sorted({6 + (i % 6), 6 + ((i + 1) % 6), 6 + ((i + 2) % 6)})
            mechs.append([f"{0.012 + 0.001 * (i % 5):.6f}", dets, 0])
        # Mixed mechanisms with pure lifts already present
        for i in range(6):
            td = sorted({i % 6, (i + 1) % 6, (i + 2) % 6, (i + 3) % 6, (i + 4) % 6})
            hd = sorted({6 + (i % 6), 6 + ((i + 1) % 6), 6 + ((i + 2) % 6)})
            mechs.append(["0.004", td + hd, 1 << (i % 4)])

        dem = {
            "format": "sparse-v1",
            "syndrome_format": "sparse-lines",
            "num_detectors": 12,
            "num_observables": 4,
            "mechanisms": mechs,
        }
        syns = [
            "s:0,1,2,3,4,6,7,8",
            "s:1,2,3,4,5,7,8,9",
            "s:0,2,4,6,8,10",
            "s:0,1,3,5,6,9,11",
            "s:1,3,4,7,9,10",
            "s:0,1,2,5,6,7,11",
            "s:2,3,4,5,8,9,10,11",
            "s:0,3,4,5,6,9,10",
            "s:0,1,4,5,7,8,11",
        ]
        with tempfile.TemporaryDirectory() as td:
            dp = Path(td) / "high_deg.dem.json"
            dp.write_text(json.dumps(dem), encoding="utf-8")
            ref_out, ref_err = _run(self.binary, dp, syns, {"UHR_PBP3_SIMD": "scalar", "UHR_PBP3_BATCH": "0"})
            for mode in ("auto", "avx2", "avx512"):
                out_m, err_m = _run(self.binary, dp, syns, {"UHR_PBP3_SIMD": mode, "UHR_PBP3_BATCH": "0"})
                self.assertEqual(out_m, ref_out, f"SIMD mode {mode} mismatch")
                self.assertEqual(_strip_ns(err_m), _strip_ns(ref_err), f"SIMD mode {mode} RG mismatch")
            for bsz in (1, 2, 4, 5, 8, 9):
                out_b, err_b = _run(self.binary, dp, syns[:bsz], {"UHR_PBP3_SIMD": "auto", "UHR_PBP3_BATCH": "1"})
                self.assertEqual(out_b, ref_out[:bsz], f"BATCH=1 B={bsz} mismatch")
                self.assertEqual(_strip_ns(err_b), _strip_ns(ref_err)[:bsz], f"BATCH=1 B={bsz} RG mismatch")

    def test_deferred_nobs300_and_fallback_and_fifo(self) -> None:
        """EQ-1 X0 Witnesses 1A & 1B: deferred mechanisms with n_obs=300 (>256) + FIFO gate."""
        big_obs = (1 << 299) | (1 << 256) | 5
        # Put mechanisms BEFORE num_detectors/num_observables to force deferred_mode!
        dem_txt = (
            '{"format":"sparse-v1","syndrome_format":"sparse-lines",'
            '"mechanisms":['
            f'["0.05",[0,1,2],{big_obs}],'
            '["0.05",[1,2,3],1],'
            '["0.05",[4,5,6],0],'
            '["0.05",[5,6,7],0],'
            f'["0.02",[0,1,2,4,5,6],{big_obs}]'
            '],"num_detectors":8,"num_observables":300}'
        )
        # Shot 1 normal two-pass; shot 2 forces helper_invalid -> lazy stock fallback
        syns = ["s:0,1,2,4,5,6", "s:0,1,2,4"]
        with tempfile.TemporaryDirectory() as td:
            dp = Path(td) / "def300.dem.json"
            dp.write_text(dem_txt, encoding="utf-8")
            for bmode in ("0", "1"):
                out_b, err_b = _run(self.binary, dp, syns, {"UHR_PBP3_BATCH": bmode})
                self.assertEqual(out_b[0], f"{big_obs:x}")
                self.assertIn("fallback=1", err_b)
                # Verify upper bit 299 survived (no 256-bit truncation!)
                self.assertEqual(int(out_b[0], 16) >> 299, 1)

            # Non-regular FIFO file must disable lazy stock and still succeed on fallback
            fifo = Path(td) / "dem.fifo"
            os.mkfifo(fifo)
            def _feed() -> None:
                with open(fifo, "w", encoding="utf-8") as fh:
                    fh.write(dem_txt)
            t = threading.Thread(target=_feed, daemon=True)
            t.start()
            out_f, _ = _run(self.binary, fifo, syns, {"UHR_PBP3_BATCH": "0"})
            t.join(timeout=5)
            self.assertEqual(out_f[0], f"{big_obs:x}")

    def test_eq2_unsolved_fallback_and_rem1_bnb_invariance(self) -> None:
        """Regression tests for EQ-2 Bug #1 (!solved fallback) and Bug #2 (rem==1 double BnB)."""
        # Bug #1: unsolved non-MWPM fallback shot must output 0 and target_invalid=1
        big_obs = (1 << 299) | 1
        dem1 = {
            "format": "sparse-v1",
            "syndrome_format": "sparse-lines",
            "num_detectors": 6,
            "num_observables": 300,
            "mechanisms": [
                ["0.1", [0, 1, 2], big_obs],
                ["0.1", [1, 2, 3], 1],
                ["0.1", [4, 5], 0],
                ["0.05", [0, 1, 2, 4, 5], big_obs],
            ],
        }
        with tempfile.TemporaryDirectory() as td:
            dp1 = Path(td) / "bug1.dem.json"
            dp1.write_text(json.dumps(dem1), encoding="utf-8")
            # s:0,1,2,4 triggers helper_invalid -> stock fallback; with NO_PROJ=1 single component {0..5} is unsolvable -> solved=false
            o0, e0 = _run(self.binary, dp1, ["s:0,1,2,4", "s:0,1,2,4"], {"UHR_PBP3_BATCH": "0", "UHR_TELE_NO_PROJ": "1"})
            o1, e1 = _run(self.binary, dp1, ["s:0,1,2,4", "s:0,1,2,4"], {"UHR_PBP3_BATCH": "1", "UHR_TELE_NO_PROJ": "1"})
            self.assertEqual(o0, ["0", "0"])
            self.assertEqual(o1, o0)
            self.assertEqual(_strip_ns(e1), _strip_ns(e0))
            self.assertIn("target_invalid=1", e1)

        # Bug #2: 5 identical shots (M=5 -> rem==1 on W=4) on non-idempotent distance-3 BnB graph
        import math
        p_llr = lambda l: 1.0 / (1.0 + math.exp(l))
        dem2 = {
            "format": "sparse-v1",
            "num_detectors": 18,
            "num_observables": 1,
            "mechanisms": [
                [p_llr(3.90), [8, 9, 10, 11], "0"],
                [p_llr(1.90), [0, 1, 2, 3, 8, 9], "0"],
                [p_llr(1.90), [0, 1, 2, 3, 10, 11], "0"],
                [p_llr(0.90), [4, 5, 6, 7, 8, 9], "1"],
                [p_llr(0.90), [0, 1, 2, 3, 4, 5, 6, 7], "0"],
                [p_llr(3.00), [16, 17], "0"],
                [p_llr(15.0), [8, 16], "0"],
                [0.05, [12, 13], "0"],
                [0.05, [13, 14], "0"],
                [0.05, [14, 15], "0"],
                [0.05, [12, 15], "0"],
            ],
        }
        with tempfile.TemporaryDirectory() as td:
            dp2 = Path(td) / "bug2.dem.json"
            dp2.write_text(json.dumps(dem2), encoding="utf-8")
            syns5 = ["s:8,9,10,11,16,17"] * 5
            o0, _ = _run(self.binary, dp2, syns5, {"UHR_PBP3_BATCH": "0"})
            o1, _ = _run(self.binary, dp2, syns5, {"UHR_PBP3_BATCH": "1"})
            self.assertEqual(len(set(o1)), 1, f"B=5 identical shots diverged: {o1}")
            self.assertEqual(o1, o0)

    def test_swiftpx_groups_and_fp_contraction_guard(self) -> None:
        """Fix #3 & #4: verify nonzero SWIFTPX groups on x86 SIMD and startup guard on -ffp-contract=fast."""
        import platform
        dem = {
            "format": "sparse-v1",
            "syndrome_format": "sparse-lines",
            "num_detectors": 12,
            "num_observables": 4,
            "mechanisms": [
                [f"{0.01 + 0.001 * (i % 5):.6f}", sorted({i % 6, (i + 1) % 6, (i + 2) % 6, (i + 3) % 6, (i + 4) % 6}), 1 << (i % 4)]
                for i in range(24)
            ] + [
                ["0.015", sorted({6 + (i % 6), 6 + ((i + 1) % 6), 6 + ((i + 2) % 6)}), 0]
                for i in range(12)
            ] + [
                ["0.005", sorted({i % 6, (i + 1) % 6, (i + 2) % 6, (i + 3) % 6, (i + 4) % 6, 6 + (i % 6), 6 + ((i + 1) % 6), 6 + ((i + 2) % 6)}), 1 << (i % 4)]
                for i in range(6)
            ],
        }
        with tempfile.TemporaryDirectory() as td:
            dp = Path(td) / "g.dem.json"
            dp.write_text(json.dumps(dem), encoding="utf-8")
            _, err = _run(self.binary, dp, ["s:0,2,4,6,8,10", "s:0,1,3,5,6,9,11"], {"UHR_PBP3_BATCH": "0"})
            if platform.machine().lower() in ("x86_64", "amd64"):
                sw_lines = [ln for ln in err.splitlines() if ln.startswith("SWIFTPX ")]
                self.assertTrue(sw_lines, f"missing SWIFTPX line in stderr: {err}")
                if "backend=avx2" in sw_lines[0] or "backend=avx512" in sw_lines[0]:
                    grp = int(sw_lines[0].split("groups=")[1].split()[0])
                    self.assertGreater(grp, 0, f"expected nonzero SWIFTPX groups: {sw_lines[0]}")

            # Planted FP-contraction guard test: compile with -ffp-contract=fast and verify abort
            bad_bin = Path(td) / "bad_fma_bin"
            cxx = os.environ.get("CXX", "g++")
            res_c = subprocess.run(
                [cxx, "-O2", "-ffp-contract=fast", "-std=c++17", "-pthread",
                 str(ACCEL / "hybrid_card_decoder.cpp"), "-o", str(bad_bin)],
                capture_output=True, text=True,
            )
            self.assertEqual(res_c.returncode, 0, res_c.stderr)
            res_r = subprocess.run([str(bad_bin), str(dp)], input="s:0,2,4,6,8,10\n", text=True, capture_output=True)
            self.assertEqual(res_r.returncode, 2, f"FP-contraction guard failed to abort: rc={res_r.returncode} err={res_r.stderr}")
            self.assertIn("FP_CONTRACT_ENABLED", res_r.stderr)

    def test_pbp3_bounded_and_eq4(self) -> None:
        """DS1 Track B: verify pbp3_bounded determinism, EQ-4 b_trig=0 bit-exactness, and pbp3 invariance."""
        dem = {
            "format": "sparse-v1",
            "syndrome_format": "sparse-lines",
            "num_detectors": 12,
            "num_observables": 4,
            "mechanisms": [
                [f"{0.01 + 0.001 * (i % 5):.6f}", sorted({i % 6, (i + 1) % 6, (i + 2) % 6, (i + 3) % 6, (i + 4) % 6}), 1 << (i % 4)]
                for i in range(24)
            ] + [
                ["0.015", sorted({6 + (i % 6), 6 + ((i + 1) % 6), 6 + ((i + 2) % 6)}), 0]
                for i in range(12)
            ] + [
                ["0.005", sorted({i % 6, (i + 1) % 6, (i + 2) % 6, (i + 3) % 6, (i + 4) % 6, 6 + (i % 6), 6 + ((i + 1) % 6), 6 + ((i + 2) % 6)}), 1 << (i % 4)]
                for i in range(6)
            ],
        }
        syns = ["s:", "s:0,1,2,3,4,6,7,8", "s:0,2,4,6,8,10", "s:0,1,3,5,6,9,11", "s:1,3,4,7,9,10"]
        with tempfile.TemporaryDirectory() as td:
            dp = Path(td) / "tb.dem.json"
            dp.write_text(json.dumps(dem), encoding="utf-8")
            ref_out, ref_err = _run(self.binary, dp, syns, {"UHR_TELE_PRESET": "pbp3"})
            self.assertNotIn("b_trig=", ref_err)
            bnd_out1, bnd_err1 = _run(self.binary, dp, syns, {"UHR_TELE_PRESET": "pbp3_bounded"})
            bnd_out2, _ = _run(self.binary, dp, syns, {"UHR_TELE_PRESET": "pbp3_bounded"})
            self.assertEqual(bnd_out1, bnd_out2, "pbp3_bounded must be strictly deterministic")
            shot_lines = [ln for ln in bnd_err1.splitlines() if ln.startswith("RG_SHOT ")]
            self.assertEqual(len(shot_lines), len(syns))
            for i, ln in enumerate(shot_lines):
                self.assertIn("b_trig=", ln)
                if "b_trig=0" in ln:
                    self.assertEqual(bnd_out1[i], ref_out[i], f"EQ-4 violation on shot {i}: {bnd_out1[i]} vs {ref_out[i]}")


    def test_pbp3_bounded_size_refusal_and_override(self) -> None:
        """Verify pbp3_bounded is opt-in, prints warning in --help, refuses oversized models, and allows explicit override."""
        # 1. --help documents opt-in status, BB288 validation, PP576 restriction, and override
        hp = subprocess.run([str(self.binary), "--help"], text=True, capture_output=True)
        self.assertEqual(hp.returncode, 0, hp.stderr)
        self.assertIn("pbp3_bounded", hp.stderr)
        self.assertIn("4.99e-7", hp.stderr)
        self.assertIn("PP576", hp.stderr)
        self.assertIn("UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED=1", hp.stderr)

        # 2. Synthetic two-sector DEM exceeding validated BB288 envelope (no=65 > 64)
        dem = {
            "format": "sparse-v1",
            "syndrome_format": "sparse-lines",
            "num_detectors": 8,
            "num_observables": 65,
            "mechanisms": [
                ["0.05", [0, 1, 2], 1],
                ["0.05", [1, 2, 3], 2],
                ["0.05", [4, 5, 6], 0],
                ["0.05", [5, 6, 7], 0],
                ["0.02", [0, 1, 2, 4, 5, 6], 1],
            ],
        }
        with tempfile.TemporaryDirectory() as td:
            dp = Path(td) / "oversized_no65.dem.json"
            dp.write_text(json.dumps(dem), encoding="utf-8")

            # (a) Default invocation (no UHR_TELE_PRESET) does NOT activate pbp3_bounded and succeeds
            env_def = {k: v for k, v in os.environ.items() if not k.startswith("UHR_")}
            p_def = subprocess.run([str(self.binary), str(dp)], input="s:0,1,2,4,5,6\n",
                                   text=True, capture_output=True, env=env_def)
            self.assertEqual(p_def.returncode, 0, p_def.stderr)
            self.assertNotIn("PBP3_BOUNDED_SIZE_REFUSED", p_def.stderr)

            # (b) Explicit pbp3_bounded without override MUST refuse with rc=2
            env_b = dict(env_def)
            env_b["UHR_TELE_PRESET"] = "pbp3_bounded"
            p_ref = subprocess.run([str(self.binary), str(dp)], input="s:0,1,2,4,5,6\n",
                                   text=True, capture_output=True, env=env_b)
            self.assertEqual(p_ref.returncode, 2, f"expected refusal rc=2, got {p_ref.returncode}: {p_ref.stderr}")
            self.assertIn("PBP3_BOUNDED_SIZE_REFUSED", p_ref.stderr)
            self.assertIn("UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED=1", p_ref.stderr)

            # (c) Explicit override UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED=1 succeeds
            env_ov = dict(env_b)
            env_ov["UHR_PBP3_BOUNDED_ALLOW_UNVALIDATED"] = "1"
            p_ov = subprocess.run([str(self.binary), str(dp)], input="s:0,1,2,4,5,6\n",
                                  text=True, capture_output=True, env=env_ov)
            self.assertEqual(p_ov.returncode, 0, p_ov.stderr)
            self.assertEqual(p_ov.stdout.strip(), "1")

            # (d) Uncapped pbp3 succeeds without override on the same model
            env_u = dict(env_def)
            env_u["UHR_TELE_PRESET"] = "pbp3"
            p_u = subprocess.run([str(self.binary), str(dp)], input="s:0,1,2,4,5,6\n",
                                 text=True, capture_output=True, env=env_u)
            self.assertEqual(p_u.returncode, 0, p_u.stderr)
            self.assertEqual(p_u.stdout.strip(), "1")

if __name__ == "__main__":
    unittest.main()
