"""Planted-truth and cross-version compatibility regression battery for `ftqc`."""

from __future__ import annotations

import ast
import copy
import hashlib
import json
import subprocess
import sys
import unittest
from fractions import Fraction
from pathlib import Path

from ftqc import (
    audit_rendered_output,
    bootloops_provenance,
    canonical,
    digest,
    migrate_spec,
    render_compare,
    render_receipt,
    replay_at_commit,
    verify_receipt,
)
from ftqc_compose.__main__ import receipt as compose_receipt
from ftqc_compose.test_algorithm_cert import _valid_grover2_macro_spec
from ftqc_compose.test_surface_magic_factory import _surface_pilot_spec

GOLDEN = Path(__file__).resolve().parent / "golden_receipts"
TOOLS_ROOT = Path(__file__).resolve().parent.parent


class TestFTQCProvenanceAndZeroFloat(unittest.TestCase):
    def test_zero_float_literals_in_ftqc_package(self):
        pkg_dir = Path(__file__).resolve().parent
        for pyf in sorted(pkg_dir.glob("*.py")):
            if pyf.name.startswith("test_"):
                continue
            tree = ast.parse(pyf.read_text(encoding="utf-8"), filename=str(pyf))
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, float):
                    self.fail(f"Forbidden float literal {node.value!r} in {pyf.name}:{node.lineno}")

    def test_provenance_deterministic_and_path_free(self):
        p1 = bootloops_provenance("ftqc_compose", dependencies=("ftqc_codes",))
        p2 = bootloops_provenance("ftqc_compose", dependencies=("ftqc_codes",))
        self.assertEqual(p1, p2)
        self.assertIn("version", p1)
        self.assertIn("package_source_sha256", p1)
        self.assertEqual(len(p1["package_source_sha256"]), 64)
        self.assertIn("ftqc_codes", p1["dependency_source_sha256"])
        self.assertIn("ftqc", p1["dependency_source_sha256"])  # ftqc.exact does the rounding
        txt = json.dumps(p1)
        self.assertNotIn("/Users/", txt)
        self.assertNotIn("/home/", txt)


class TestFTQCTieredVerification(unittest.TestCase):
    def setUp(self):
        self.spec = _valid_grover2_macro_spec()
        self.v2_rec = compose_receipt(self.spec)

    def test_v2_exact_and_claim_hash(self):
        self.assertEqual(self.v2_rec["schema"], "ftqc_compose-2")
        self.assertEqual(self.v2_rec["result"]["cert_schema"], "ftqc_algo_cert-2")
        self.assertIn("bootloops", self.v2_rec)
        self.assertIn("schedule_layout", self.v2_rec["result"]["schedule_summary"])
        self.assertIn("ft_engine_version", self.v2_rec["result"]["ft_bound_summary"])

        rep = verify_receipt(self.v2_rec, spec_obj_or_path=self.spec, mode="exact")
        self.assertTrue(rep["verified"])
        self.assertEqual(rep["verdict"], "EXACT")

    def test_legacy_v1_claim_equivalent_and_exact_refusal(self):
        sp = GOLDEN / "legacy_v1_cone_tail.spec.json"
        rp = GOLDEN / "legacy_v1_cone_tail.receipt.json"
        rep_claim = verify_receipt(rp, spec_obj_or_path=sp, mode="claim")
        self.assertTrue(rep_claim["verified"])
        self.assertEqual(rep_claim["verdict"], "CLAIM-EQUIVALENT")
        self.assertEqual(rep_claim["claim_diffs"], [])
        self.assertGreater(len(rep_claim["diagnostics_diffs"]), 0)

        rep_exact = verify_receipt(rp, spec_obj_or_path=sp, mode="exact")
        self.assertFalse(rep_exact["verified"])
        self.assertEqual(rep_exact["verdict"], "REFUSED")
        self.assertEqual(rep_exact["refusal_category"], "EXACT-MISMATCH")

    def test_planted_sound_stronger_and_weakened_refusal(self):
        # Plant a stored receipt with 2x looser bound -> recomputed is SOUND-STRONGER
        looser = copy.deepcopy(self.v2_rec)
        orig_ft = Fraction(looser["claim"]["eps_ft_upper"])
        looser_ft = str(orig_ft * 2)
        looser["claim"]["eps_ft_upper"] = looser_ft
        looser["claim"]["eps_total_upper"] = str(Fraction(looser["claim"]["eps_alg"]) + orig_ft * 2)
        looser["claim_sha256"] = digest(looser["claim"])
        looser["result"]["eps_ft_upper"] = looser_ft
        looser["result"]["eps_total_upper"] = looser["claim"]["eps_total_upper"]

        rep_claim = verify_receipt(looser, spec_obj_or_path=self.spec, mode="claim")
        self.assertFalse(rep_claim["verified"])
        self.assertEqual(rep_claim["refusal_category"], "BOUND-TIGHTENED")

        rep_sound = verify_receipt(looser, spec_obj_or_path=self.spec, mode="sound")
        self.assertTrue(rep_sound["verified"])
        self.assertEqual(rep_sound["verdict"], "SOUND-STRONGER")

        # Plant a weakened stored bound (stored claims 2x smaller error than recomputed) -> REFUSED even in sound mode
        weaker = copy.deepcopy(self.v2_rec)
        weaker_ft = str(orig_ft / 2)
        weaker["claim"]["eps_ft_upper"] = weaker_ft
        weaker["claim"]["eps_total_upper"] = str(Fraction(weaker["claim"]["eps_alg"]) + orig_ft / 2)
        weaker["claim_sha256"] = digest(weaker["claim"])
        rep_weak = verify_receipt(weaker, spec_obj_or_path=self.spec, mode="sound")
        self.assertFalse(rep_weak["verified"])
        self.assertEqual(rep_weak["verdict"], "REFUSED")
        self.assertEqual(rep_weak["refusal_category"], "CLAIM-MISMATCH")

    def test_planted_negative_controls(self):
        # 1. Tampered Q_peak (+1)
        bad_q = copy.deepcopy(self.v2_rec)
        bad_q["claim"]["Q_peak"] += 1
        bad_q["claim_sha256"] = digest(bad_q["claim"])
        rep_q = verify_receipt(bad_q, spec_obj_or_path=self.spec)
        self.assertFalse(rep_q["verified"])
        self.assertEqual(rep_q["refusal_category"], "CLAIM-MISMATCH")

        # 2. Tampered input_sha256
        bad_in = copy.deepcopy(self.v2_rec)
        bad_in["input_sha256"] = "0" * 64
        rep_in = verify_receipt(bad_in, spec_obj_or_path=self.spec)
        self.assertFalse(rep_in["verified"])
        self.assertEqual(rep_in["refusal_category"], "INPUT-DIGEST-MISMATCH")

        # 3. Tampered claim_sha256
        bad_ch = copy.deepcopy(self.v2_rec)
        bad_ch["claim_sha256"] = "f" * 64
        rep_ch = verify_receipt(bad_ch, spec_obj_or_path=self.spec)
        self.assertFalse(rep_ch["verified"])
        self.assertEqual(rep_ch["refusal_category"], "CLAIM-DIGEST-MISMATCH")

        # 4. Injected IEEE-754 float literal in receipt text
        work = TOOLS_ROOT.parent / "tmp" / "test_ftqc_float"
        work.mkdir(parents=True, exist_ok=True)
        try:
            fp = work / "float_rec.json"
            fp.write_text('{"schema":"ftqc_compose-2","bad":0.5}', encoding="utf-8")
            rep_fl = verify_receipt(fp, spec_obj_or_path=self.spec)
            self.assertFalse(rep_fl["verified"])
            self.assertEqual(rep_fl["refusal_category"], "FLOAT-LITERAL")
        finally:
            for p in work.iterdir():
                p.unlink()
            work.rmdir()

        # 5. Unpinned cache path -> SECURITY-UPGRADE
        rep_sec = verify_receipt(
            GOLDEN / "legacy_v1_unbound_cache.receipt.json",
            spec_obj_or_path=GOLDEN / "legacy_v1_unbound_cache.spec.json",
        )
        self.assertFalse(rep_sec["verified"])
        self.assertEqual(rep_sec["refusal_category"], "SECURITY-UPGRADE")
        self.assertIn("UNBOUND-CACHE-RECEIPT", rep_sec["reason"])

        # 6. Dirty tree refusal under strict_clean
        dirty_rec = copy.deepcopy(self.v2_rec)
        dirty_rec["bootloops"] = dict(dirty_rec["bootloops"], git_dirty=True)
        rep_dirty = verify_receipt(dirty_rec, spec_obj_or_path=self.spec, strict_clean=True)
        self.assertFalse(rep_dirty["verified"])
        self.assertEqual(rep_dirty["refusal_category"], "DIRTY-PROVENANCE")

    def test_migrate_spec_and_dep_dir_resolution(self):
        work = TOOLS_ROOT.parent / "tmp" / "test_ftqc_mig"
        dep_dir = work / "deps"
        dep_dir.mkdir(parents=True, exist_ok=True)
        try:
            row = {"distance": 3, "physical_p": "1/10000", "noise": "depolarizing", "ler_hi": "1/1000000"}
            dep_file = dep_dir / "phase3_sample.json"
            dep_file.write_text(
                json.dumps({"schema": "phase3_windowed_surgery_certification-1", "patch_pair_sweep": [row]}),
                encoding="utf-8",
            )
            out_sp = work / "migrated.spec.json"
            out_rc = work / "migrated.receipt.json"
            res = migrate_spec(
                GOLDEN / "legacy_v1_unbound_cache.spec.json",
                dep_dir=dep_dir,
                out_spec=out_sp,
                recertify_out=out_rc,
                old_receipt=GOLDEN / "legacy_v1_unbound_cache.receipt.json",
            )
            self.assertEqual(res["recertified_schema"], "ftqc_compose-2")
            self.assertTrue(len(res["changes"]) == 1)
            rep = verify_receipt(out_rc, spec_obj_or_path=out_sp, dep_dir=dep_dir, mode="exact")
            self.assertTrue(rep["verified"])
            self.assertEqual(rep["verdict"], "EXACT")
        finally:
            for p in list(dep_dir.glob("*")) + list(work.glob("*")):
                if p.is_file():
                    p.unlink()
            dep_dir.rmdir()
            work.rmdir()


class TestFTQCVizAndAllTools(unittest.TestCase):
    def test_render_formats_and_round_trip_audit(self):
        spec = _valid_grover2_macro_spec()
        rec = compose_receipt(spec)
        rep = verify_receipt(rec, spec_obj_or_path=spec)

        svg = render_receipt(rec, spec=spec, fmt="svg", verify_report=rep)
        html_out = render_receipt(rec, spec=spec, fmt="html", verify_report=rep)
        md_out = render_receipt(rec, spec=spec, fmt="md", verify_report=rep)
        txt_out = render_receipt(rec, spec=spec, fmt="text", verify_report=rep)

        self.assertTrue(audit_rendered_output(svg, rec)["ok"])
        self.assertTrue(audit_rendered_output(html_out, rec)["ok"])
        self.assertIn("Space-Time Realization", svg)
        self.assertIn("Error Budget Waterfall", svg)
        self.assertIn("541,696", md_out)
        self.assertIn("Anti-Loophole Invariants", txt_out)

        # Negative control for round-trip audit: corrupt Q_peak in SVG
        bad_svg = svg.replace('data-cert-q-peak="541696"', 'data-cert-q-peak="999999"')
        with self.assertRaisesRegex(ValueError, "RENDER-AUDIT-MISMATCH"):
            audit_rendered_output(bad_svg, rec)

        # Compare view across two receipts
        s2 = _surface_pilot_spec()
        r2 = compose_receipt(s2)
        cmp_html = render_compare([("Golay2", rec), ("SurfacePilot", r2)], fmt="html")
        self.assertIn("Space-Time Tradeoff Comparison", cmp_html)
        self.assertIn("Golay2", cmp_html)
        self.assertIn("SurfacePilot", cmp_html)

    def test_cross_tool_provenance_and_verification(self):
        # Verify provenance & ftqc.verify across the other 7 ftqc_* tools
        from ftqc_codes.codes import steane
        from ftqc_codes.certify import build as codes_build
        from ftqc_decoders.certify import build_receipt as dec_build
        from ftqc_faults.audit.library import surface as build_surface
        from ftqc_faults.audit.certify import build as faults_build
        from ftqc_extractors.__main__ import receipt as ext_receipt
        from ftqc_gadgets.cones import Program, build as cones_build
        from ftqc_magic.certify import build_receipt as magic_build
        from ftqc_uncompute.blocks import receipt as blocks_receipt

        c_rec = codes_build(steane(), legs=("A",))
        self.assertIn("bootloops", c_rec)
        self.assertTrue(verify_receipt(c_rec)["verified"])
        self.assertTrue(audit_rendered_output(render_receipt(c_rec, fmt="svg"), c_rec)["ok"])

        d_study = {"study": "certify_radius", "problem": {"kind": "css_code", "code": "steane", "sector": "Z", "p": "1/1000"}, "decoder": {"algorithm": "bp_osd", "osd_order": 0}, "max_weight": 1}
        d_rec = dec_build(d_study)
        self.assertIn("bootloops", d_rec)
        self.assertTrue(verify_receipt(d_rec)["verified"])
        self.assertTrue(audit_rendered_output(render_receipt(d_rec, fmt="svg"), d_rec)["ok"])

        circ = build_surface(3, 1, "z", False)
        f_rec, _ = faults_build(circ, max_weight=2, want=("circuit_distance",))
        self.assertIn("bootloops", f_rec)
        self.assertTrue(verify_receipt(f_rec)["verified"])

        ext_spec = json.loads((TOOLS_ROOT / "ftqc_extractors/examples/edge-extractor.json").read_text())
        e_rec = ext_receipt(ext_spec)
        self.assertIn("bootloops", e_rec)
        self.assertTrue(verify_receipt(e_rec, spec_obj_or_path=ext_spec)["verified"])

        prog = Program.from_json({"name": "p", "inputs": ["A"], "outputs": ["A"], "layers": [[["ECa", "A"]], [["ECb", "A"]]]})
        g_rec = cones_build(prog, samples=2, events=False)
        self.assertIn("bootloops", g_rec)
        self.assertTrue(verify_receipt(g_rec)["verified"])

        m_spec = {"kind": "factory", "catalog": "bk_15_1_3_t", "p_phys": "1/1000"}
        m_rec = magic_build(m_spec)
        self.assertIn("source_sha256", m_rec)
        self.assertTrue(verify_receipt(m_rec, spec_obj_or_path=m_spec)["verified"])

        u_spec = {
            "kind": "block-program",
            "program": {"inputs": ["a", "b"], "outputs": ["a", "b"], "ops": []},
            "spec": {"relation": [[1, [{"at": "in", "xor": ["a"]}]], [-1, [{"at": "out", "xor": ["a"]}]]]},
        }
        u_rec = blocks_receipt(u_spec)
        self.assertIn("bootloops", u_rec)
        self.assertTrue(verify_receipt(u_rec, spec_obj_or_path=u_spec)["verified"])

    def test_replay_at_head_worktree_cleanup(self):
        # Replay golden v1 receipt at HEAD commit if .git exists; check worktree cleans up
        repo = TOOLS_ROOT.parent
        if not (repo / ".git").exists():
            self.skipTest("not a git checkout")
        proc = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True, check=True)
        head = proc.stdout.strip()
        work = repo / "tmp" / "test_replay_wt"
        work.mkdir(parents=True, exist_ok=True)
        try:
            sp = work / "spec.json"
            rp = work / "rec.json"
            spec = _valid_grover2_macro_spec()
            rec = compose_receipt(spec)
            sp.write_text(json.dumps(spec), encoding="utf-8")
            rp.write_text(json.dumps(rec), encoding="utf-8")
            rep = replay_at_commit(sp, rp, repo_path=repo, commit=head, worktree_base=work)
            self.assertTrue(rep["verified"])
            self.assertIn(rep["verdict"], ("EXACT", "CLAIM-EQUIVALENT"))
            leftover = [p for p in work.iterdir() if p.name.startswith("replay_")]
            self.assertEqual(leftover, [])
        finally:
            for p in work.glob("*"):
                if p.is_file():
                    p.unlink()
            if work.exists():
                work.rmdir()


    def test_non_css_receipt_verification_and_tamper_refusal(self):
        from ftqc_non_css.contraction import StageIConfig
        from ftqc_non_css.percolation_kp import solve_orbit_bipartite_kp
        from ftqc_non_css.roster import get_code, get_cyclic_symmetry
        from ftqc_non_css.schedules import build_knill_ec_schedule
        from ftqc_non_css.symplectic import _apply_local_clifford
        from ftqc_non_css.certify import derive_equitable_orbits

        pp52, aux52 = get_code("halved_pp52")
        sched = build_knill_ec_schedule(
            pp52, p_1q="1/100000", p_2q="1/10000", p_prep="1/10000", p_meas="1/10000", p_idle="1/100000",
            d_lb=7, d_ver=7, rho_rej="1/20", r_max=30, include_observables=False,
        )
        gens52, _ = get_cyclic_symmetry(pp52, aux52)
        chk_idx = {c: i for i, c in enumerate(pp52.checks)}
        vlp, vdp = [], []
        for p, cl_raw in gens52:
            cl = cl_raw if cl_raw is not None else ["I"] * pp52.n
            vlp.append([2 * p[i // 2] + (i & 1) for i in range(2 * pp52.n)])
            vdp.append([chk_idx[_apply_local_clifford(ax, az, p, cl, pp52.n)] for ax, az in pp52.checks])
        lo52, dt52 = derive_equitable_orbits(2 * pp52.n, len(pp52.checks), vlp, vdp)
        cfg = StageIConfig(d_lb=int(sched["d_circ"]), t_core=2, r_trap=2, r_ball=1)
        rec = solve_orbit_bipartite_kp(
            sched["dem"], cfg, noise_model="local-stochastic", form="gint_quotient",
            loc_orbits=lo52, det_orbits=dt52, sub_order=2, solver_denom=10**25,
        )
        spec_info = {"code": "halved_pp52", "scope": "knill_ec", "prior_p": "1/10000", "d_lb": 7}
        rep = verify_receipt(rec, spec_obj_or_path=spec_info)
        self.assertTrue(rep["verified"])
        self.assertEqual(rep["schema"], "ftqc_non_css-percolation-1")

        bad = copy.deepcopy(rec)
        bad["claim"]["ler_hi_exact"] = "0/1"
        rep_bad = verify_receipt(bad, spec_obj_or_path=spec_info)
        self.assertFalse(rep_bad["verified"])
        self.assertEqual(rep_bad["refusal_category"], "SECURITY-UPGRADE")
        self.assertIn("FORGED-BIPARTITE-KP-WITNESS", rep_bad["reason"])

    def test_non_css_zlib_distance_and_v2_binding_controls(self):
        import base64
        import tempfile
        import zlib
        from ftqc.provenance import parse_strict_json
        from ftqc_non_css.certify import certify_code_percolation
        from ftqc_non_css.distance_lrat import build_and_verify_distance_binding, serialize_receipt_bytes
        from ftqc_non_css.percolation_kp import SCHEMA_PERCOLATION_V2, solve_orbit_bipartite_kp
        from ftqc_non_css.reconstruct import reconstruct_non_css_model
        from ftqc_non_css.contraction import StageIConfig

        fix_dir = TOOLS_ROOT / "ftqc_non_css" / "fixtures"
        fix_c5 = fix_dir / "dist_five_qubit_5_1_3_d3.json"
        fix_st_full = fix_dir / "dist_steane_7_1_3_full_d3.json"

        # D2: gzip & zlib-compressed distance receipts both verify through ftqc.verify_receipt
        rep_gz = verify_receipt(fix_c5)
        self.assertTrue(rep_gz["verified"])
        self.assertEqual(rep_gz["verdict"], "CLAIM-EQUIVALENT")

        zlib_rec = parse_strict_json(fix_c5.read_text(encoding="utf-8"))
        import gzip
        sp_map = zlib_rec["diagnostics"]["shard_proofs_b64_gz"]
        zlib_rec["diagnostics"]["shard_proofs_b64_gz"] = {
            k: base64.b64encode(zlib.compress(gzip.decompress(base64.b64decode(v)), 6)).decode("ascii")
            for k, v in sp_map.items()
        }
        rep_zl = verify_receipt(zlib_rec)
        self.assertTrue(rep_zl["verified"])
        self.assertEqual(rep_zl["verdict"], "CLAIM-EQUIVALENT")

        # Dual conflicting proof blobs refused
        dual = copy.deepcopy(zlib_rec)
        dual["diagnostics"]["lrat_b64_gz"] = next(iter(sp_map.values()))
        rep_dual = verify_receipt(dual)
        self.assertFalse(rep_dual["verified"])
        self.assertIn("CODE-RECEIPT-UNVERIFIED", rep_dual["reason"])

        # D-C CLI text output: CONDITIONAL line in claim mode, DISTANCE-UNBOUND refusal in sound mode
        r_cond = certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, prior_p="1/10000", trust_d_lb=True)
        with tempfile.TemporaryDirectory() as td:
            p_r1 = Path(td) / "steane_v1.json"
            p_r1.write_bytes(serialize_receipt_bytes(r_cond))
            c_claim = subprocess.run(
                [sys.executable, "-m", "ftqc", "verify", str(p_r1)],
                cwd=str(TOOLS_ROOT.parent),
                env={"PYTHONPATH": str(TOOLS_ROOT), "PATH": "/usr/bin:/bin:/usr/local/bin:/opt/homebrew/bin"},
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(c_claim.returncode, 0, c_claim.stderr)
            self.assertIn("CLAIM-EQUIVALENT", c_claim.stdout)
            self.assertIn("CONDITIONAL: d_lb unproved", c_claim.stdout)

            c_sound = subprocess.run(
                [sys.executable, "-m", "ftqc", "verify", str(p_r1), "--mode", "sound"],
                cwd=str(TOOLS_ROOT.parent),
                env={"PYTHONPATH": str(TOOLS_ROOT), "PATH": "/usr/bin:/bin:/usr/local/bin:/opt/homebrew/bin"},
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(c_sound.returncode, 1)
            self.assertIn("DISTANCE-UNBOUND", c_sound.stdout)

            # Duplicate JSON key in ftqc_non_css receipt path refused
            p_dup = Path(td) / "dup.json"
            p_dup.write_text('{"schema": "ftqc_non_css-distance-1", "schema": "ftqc_non_css-distance-1"}', encoding="utf-8")
            rep_dup = verify_receipt(p_dup)
            self.assertFalse(rep_dup["verified"])
            self.assertIn("DUPLICATE-KEY", rep_dup["reason"])

        # Circuit-scope two_flag_12: d_lb_input=7 reduces to d_eff=3 (t_core=1 valid),
        # so binding a d_lb=3 distance receipt must be REFUSED because d_lb_proved=3 < d_lb_input=7.
        code_st, model_2f, d_eff_2f, _ = reconstruct_non_css_model("steane_7_1_3", "two_flag_12", "1/10000", 7)
        self.assertEqual(d_eff_2f, 3)
        cfg_2f = StageIConfig(d_lb=d_eff_2f, t_core=1, r_trap=1, r_ball=1)
        rec_2f = solve_orbit_bipartite_kp(
            model_2f,
            cfg_2f,
            noise_model="local-stochastic",
            form="gint_quotient",
            loc_orbits=[[i] for i in range(code_st.n)],
            det_orbits=[[i] for i in range(len(code_st.checks))],
            sub_order=1,
            solver_denom=10**25,
        )
        raw_st3 = fix_st_full.read_bytes()
        sha_st3 = hashlib.sha256(raw_st3).hexdigest()
        obj_st3 = parse_strict_json(raw_st3.decode("utf-8"))
        b_st3 = build_and_verify_distance_binding(code_st, 3, [(sha_st3, obj_st3)])
        rec_2f["schema"] = SCHEMA_PERCOLATION_V2
        rec_2f["claim"]["code_sha256"] = code_st.canonical_sha256()
        rec_2f["claim"]["distance_binding"] = b_st3
        rec_2f["diagnostics"] = {
            "code": "steane_7_1_3",
            "n": code_st.n,
            "k": code_st.k,
            "prior_p": "1/10000",
            "scope_meta": {"scope": "two_flag_12", "d_lb_input": 7},
        }
        rep_2f = verify_receipt(rec_2f, dep_dir=fix_dir, mode="sound")
        self.assertFalse(rep_2f["verified"])
        self.assertEqual(rep_2f["refusal_category"], "SECURITY-UPGRADE")
        self.assertIn("DISTANCE-BUDGET-EXCEEDED", rep_2f["reason"])

    def test_ancilla_factory_receipt_verification_and_tamper(self):
        from ftqc_non_css.ancilla_factory import compile_steane_ancilla_factory
        from ftqc_non_css.roster import get_code

        st, _ = get_code("steane_7_1_3")
        af_rec = compile_steane_ancilla_factory(st, p_phys="1/10000", d_lb=3, r_max=30)
        rep = verify_receipt(af_rec)
        self.assertTrue(rep["verified"])
        self.assertEqual(rep["schema"], "ftqc_non_css-ancilla-factory-1")

        bad_af = copy.deepcopy(af_rec)
        bad_af["claim"]["unit_qubits"] = 1
        rep_bad = verify_receipt(bad_af)
        self.assertFalse(rep_bad["verified"])
        self.assertIn("FACTORY-FOOTPRINT-MISMATCH", rep_bad["reason"])

        from fractions import Fraction
        from ftqc_non_css.roster import get_code as _get_nc_code
        from ftqc_non_css.schedules import build_knill_ec_schedule

        c5, _ = _get_nc_code("five_qubit_5_1_3")
        kn_ec = build_knill_ec_schedule(
            c5,
            p_1q="1/10000", p_2q="1/10000", p_prep="1/10000", p_meas="1/10000", p_idle="3/10000",
            d_lb=3, d_ver=3, rho_rej="1/20", r_max=30, include_observables=True,
        )
        expected_wire_b = (Fraction(1, 10000) + Fraction(1, 10000) + 2 * Fraction(3, 10000)) * Fraction(20, 19)
        for q_idx in range(c5.n):
            self.assertEqual(kn_ec["dem"].probs[2 * q_idx + 1], expected_wire_b)


if __name__ == "__main__":
    unittest.main()
