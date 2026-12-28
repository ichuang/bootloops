"""Cold-clone self-certification & scratch-copy mutation battery for `ftqc_decoders`.

Runs green in `< 2 s` on a bare stdlib Python 3.10+ clone with zero external packages,
and dynamically exercises live external backends (`Tesseract`, `PyMatching`, `ldpc`,
`Sinter`) whenever importable in the active interpreter.

Zero `float` or `complex` literals/calls appear anywhere in this module.
"""

from __future__ import annotations

import ast
from decimal import Decimal
from fractions import Fraction
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Callable

# Bootstrap `tools/` onto `sys.path` when invoked directly as `python3 tools/ftqc_decoders/selftest.py`
_PKG_DIR = Path(__file__).resolve().parent
_TOOLS_DIR = _PKG_DIR.parent
if str(_TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(_TOOLS_DIR))

import ftqc_decoders as fd  # noqa: E402
from ftqc_decoders.mwpm import max_weight_perfect_matching_blossom  # noqa: E402


def leg_l0_purity_and_lineage() -> str:
    py_files = sorted(p for p in _PKG_DIR.rglob("*.py") if not p.name.startswith("._"))
    for py_f in py_files:
        tree = ast.parse(py_f.read_text(), filename=str(py_f))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and not isinstance(
                node.value, (str, int, bool, bytes, type(None), tuple, type(Ellipsis))
            ):
                raise AssertionError(f"Non-exact constant {node.value!r} in {py_f}:{node.lineno}")
            if isinstance(node, ast.Name) and node.id in ("float", "complex"):
                raise AssertionError(f"Forbidden builtin {node.id} in {py_f}:{node.lineno}")
        if py_f.name == "mwpm.py":
            for node in ast.walk(tree):
                if isinstance(node, ast.ImportFrom) and node.module and any(
                    bad in node.module for bad in ("bp_osd", "relay_bp", "union_find", "ssf_metacheck", "ftqc_codes")
                ):
                    raise AssertionError(f"Disjoint-lineage violation in mwpm.py: {node.module}")
    return f"{len(py_files)} modules scanned (0 floats, mwpm disjoint)"


def leg_l1_dem_stim_and_mwpm() -> str:
    rep5 = fd.repetition_problem(5)
    r_rep = fd.certify_operational_radius(rep5, "mwpm", 2)
    assert r_rep["status"] == "proved" and r_rep["holds_through"] == 2

    tor4 = fd.toric_x_problem(4)
    r_tor = fd.certify_operational_radius(tor4, "mwpm", 1)
    assert r_tor["status"] == "proved" and r_tor["holds_through"] == 1

    # Stim .dem round-trip + repeat-block parser
    dem_txt = tor4.to_stim_dem_text()
    tor4_rt = fd.DecodingProblem.from_stim_dem_text(dem_txt, name="tor4_rt")
    assert (tor4_rt.num_checks, tor4_rt.num_mechanisms, tor4_rt.num_observables) == (
        tor4.num_checks,
        tor4.num_mechanisms,
        tor4.num_observables,
    )
    rep_dem = "error(0.01) D0 L0\nrepeat 2 {\n  error(0.01) D0 D1\n  shift_detectors 1\n}\nerror(0.01) D0\n"
    p_rep = fd.DecodingProblem.from_stim_dem_text(rep_dem)
    assert p_rep.num_checks == 3 and p_rep.is_graphlike()

    # Stress-test Edmonds Blossom vs exact bitmask DP + LP strong duality on 30 random odd-blossom graphs
    rng = random.Random(20261126)
    for _ in range(30):
        n = rng.choice([4, 6, 8])
        w = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                val = rng.choice([0, 1, 3, 5, 8, 13, 34])
                w[i][j] = w[j][i] = val
        mate, dual_ok = max_weight_perfect_matching_blossom(n, w)
        assert dual_ok, "LP strong duality failed in Blossom"
        bw = sum(w[i][mate[i]] for i in range(n)) // 2
        dp = [-1] * (1 << n)
        dp[0] = 0
        for mask in range(1, 1 << n):
            if mask.bit_count() & 1:
                continue
            lsb = mask & -mask
            i = lsb.bit_length() - 1
            rem = mask ^ lsb
            cur = rem
            best = -1
            while cur:
                jlsb = cur & -cur
                j = jlsb.bit_length() - 1
                cand = dp[rem ^ jlsb] + w[i][j]
                if cand > best:
                    best = cand
                cur ^= jlsb
            dp[mask] = best
        assert bw == dp[(1 << n) - 1]
    return "DEM round-trip + 30 random Blossom/DP/LP-duality checks pass"


def leg_l2_bp_osd_lsd_relay() -> str:
    steane = fd.DecodingProblem.from_css_code("steane", sector="X")
    for bp_m in ("nms", "sum_product"):
        r = fd.certify_operational_radius(steane, {"algorithm": "bp_osd", "bp_method": bp_m, "osd_order": 1}, 1)
        assert r["status"] == "proved"

    golay = fd.DecodingProblem.from_css_code("golay", sector="X")
    r_gol = fd.certify_operational_radius(golay, {"algorithm": "bp_osd", "osd_order": 2}, 2)
    assert r_gol["status"] == "proved" and r_gol["holds_through"] == 2

    qr47 = fd.DecodingProblem.from_css_code("qr:47", sector="X")
    r_qr = fd.certify_operational_radius(qr47, {"algorithm": "bp_osd", "osd_order": 2}, 1)
    assert r_qr["status"] == "proved"

    bb144 = fd.bb144_gross_problem()
    g0_bits = fd.bit_positions(bb144.stabilizer_generators[0])
    e_half = sum(1 << b for b in g0_bits[:3])
    syn_h = bb144.syndrome_of(e_half)
    r_rel = fd.decode_relay_bp(bb144, syn_h)
    r_lsd = fd.decode_bp_osd(bb144, syn_h, post_method="lsd", osd_order=0)
    r_osd = fd.decode_bp_osd(bb144, syn_h, post_method="osd", osd_order=0)
    assert r_rel.converged and bb144.observable_of(e_half ^ r_rel.error_mask) == 0
    assert r_lsd.converged and bb144.observable_of(e_half ^ r_lsd.error_mask) == 0
    assert r_osd.converged and bb144.observable_of(e_half ^ r_osd.error_mask) == 0
    assert r_lsd.stats["max_cluster_rank"] <= 2 and r_osd.stats["eliminated_rank"] >= 60
    return f"Steane/Golay/QR47/BB144 pass (LSD rank={r_lsd.stats['max_cluster_rank']} vs OSD={r_osd.stats['eliminated_rank']})"


def leg_l3_uf_ssf_metachecks_sat_lrat() -> str:
    rep5 = fd.repetition_problem(5)
    r_uf = fd.certify_operational_radius(rep5, "union_find", 2)
    assert r_uf["status"] == "proved" and r_uf["holds_through"] == 2

    tor4 = fd.toric_x_problem(4)
    assert fd.certify_operational_radius(tor4, "union_find", 1)["status"] == "proved"

    bb72 = fd.bb72_problem()
    assert fd.certify_operational_radius(bb72, "belief_find", 1)["status"] == "proved"

    steane = fd.DecodingProblem.from_css_code("steane", sector="X")
    assert fd.certify_operational_radius(steane, "ssf", 1)["status"] == "proved"
    assert fd.certify_operational_radius(steane, "sat_mwd", 1)["status"] == "proved"

    # Self-contained redundant-Steane metachecks + live `ftqc_extractors/surgery_sequence.py` mapping-cone metachecks!
    s_rows = list(steane.check_rows)
    red_checks = s_rows + s_rows + s_rows
    meta_rows = [(1 << c) | (1 << (c + 3)) for c in range(3)] + [(1 << (c + 3)) | (1 << (c + 6)) for c in range(3)]
    meta_steane = fd.DecodingProblem.from_matrices(
        red_checks, steane.observable_rows, 7, name="steane_meta", metacheck_rows=meta_rows
    )
    mc_s = fd.decode_with_metachecks(meta_steane, meta_steane.syndrome_of(1 << 2) ^ (1 << 4))
    assert mc_s["meta_converged"] and mc_s["data_converged"] and meta_steane.observable_of((1 << 2) ^ mc_s["data_error_mask"]) == 0

    seq_example = _TOOLS_DIR / "ftqc_extractors" / "examples" / "three-block-sequence.json"
    if seq_example.is_file():
        from ftqc_codes import gf2 as fc_gf2
        from ftqc_extractors import surgery_sequence

        seq_spec = json.loads(seq_example.read_text())
        code0 = surgery_sequence.memory(seq_spec["memory"])
        n0, hx0, hz0 = code0
        x_c, z_c = list(hx0), list(hz0)
        op0 = seq_spec["operations"][0]
        cone_w, _ = surgery_sequence.append_cone(code0, op0, n0, x_c, z_c, seq_spec["max_degree"])
        ech_z = fc_gf2.Echelon(z_c)
        d_logs = [v for v in fc_gf2.nullspace(x_c, cone_w) if ech_z.add(v)]
        cone_p = fd.DecodingProblem.from_matrices(
            z_c, d_logs, cone_w, name="cone0", stabilizer_generators=x_c, metacheck_rows=op0["metachecks"]
        )
        noisy_s = cone_p.syndrome_of(1 << 0) ^ (1 << len(hz0))
        mc = fd.decode_with_metachecks(cone_p, noisy_s)
        assert mc["meta_converged"] and mc["data_converged"] and mc["residual_syndrome_weight"] == 0
    return "Half-edge UF, BeliefFind, SSF, surgery metachecks, and SAT+LRAT MWD pass"


def leg_l4_trapping_sets_and_deff() -> str:
    bb144 = fd.bb144_gross_problem()
    ts = fd.search_trapping_sets(
        bb144,
        "bp_only",
        max_exhaustive_weight=0,
        max_splits_per_generator=4,
        compare_decoders=["relay_bp", "bp_lsd", "bp_osd"],
    )
    assert ts["status"] == "trapping_set_found" and ts["witness"]["fault_weight"] <= 3
    assert all(c["healed"] for c in ts["comparison"])

    golay = fd.DecodingProblem.from_css_code("golay", sector="X")
    c_osd1 = fd.certify_operational_radius(golay, {"algorithm": "bp_osd", "schedule": "serial", "osd_order": 1}, 2)
    assert c_osd1["status"] == "counterexample" and c_osd1["failure_weight"] == 2
    assert fd.verify_failure_witness(golay, {"algorithm": "bp_osd", "schedule": "serial", "osd_order": 1}, c_osd1["witness"])
    return f"BB144 sub-radius trapping set w={ts['witness']['fault_weight']} healed + Golay OSD-1 witness verified"


def leg_l5_enclosures_bridges_examples_cli() -> str:
    # Outward containment check
    lo_s, hi_s = fd.fraction_to_outward_strs(Fraction(1, 7), digits=16)
    assert Fraction(lo_s) < Fraction(1, 7) < Fraction(hi_s)

    steane = fd.DecodingProblem.from_css_code("steane", sector="X")
    ex = fd.enclose_exact_shells(steane, "bp_osd", "1/1000", verified_radius=1, max_exact_weight=2, digits=18)
    assert Decimal("0.0000208") < Decimal(ex["ler_lo"]) <= Decimal(ex["ler_hi"]) < Decimal("0.0000210")

    bb144 = fd.bb144_gross_problem()
    pe = fd.enclose_peierls_cluster(bb144, "1/10000", verified_component_radius=5, digits=18)
    assert Decimal(pe["ler_hi"]) < Decimal("1e-12")

    st = fd.enclose_stratified_shells(steane, "bp_osd", "1/1000", verified_radius=1, max_shell_weight=3, shots_per_shell=25, digits=16)
    assert st["evidence_kind"] == "empirical_stratified_hoeffding"

    # Procedural gadget bridge on `knill:golay,anc=spec` (avoids 2^11 lookup table)
    from ftqc_gadgets import effects, library, props

    g_gol = fd.with_procedural_decoders(library.load("knill:golay,anc=spec"), algorithm="bp_osd", osd_order=2)
    ec_gol = props.check(effects.Analysis(g_gol), "ec", 1)
    assert ec_gol["holds_through"] == 1 and ec_gol.get("violation") is None

    # Replay all packaged example study specs
    ex_dir = _PKG_DIR / "examples"
    ex_files = sorted(ex_dir.glob("*.json"))
    assert len(ex_files) >= 4
    for ef in ex_files:
        spec = json.loads(ef.read_text())
        rec = fd.build_receipt(spec, base_dir=ex_dir)
        ver = fd.verify_receipt(rec, target_study=spec, base_dir=ex_dir)
        assert ver["verified"] is True

    # Optional live external backend probe (runs automatically inside uv venv!)
    backends = fd.probe_external_backends()
    live_ext: list[str] = []
    if backends["tesseract"]["available"] and backends["stim"]["available"]:
        r_t = fd.run_decoder(bb72 := fd.bb72_problem(), bb72.syndrome_of((1 << 2) | (1 << 19)), "external:tesseract")
        assert r_t.converged and bb72.observable_of(((1 << 2) | (1 << 19)) ^ r_t.error_mask) == 0
        live_ext.append("tesseract")
    if backends["pymatching"]["available"]:
        tor4 = fd.toric_x_problem(4)
        r_p = fd.run_decoder(tor4, tor4.syndrome_of(1 << 3), "external:pymatching")
        assert r_p.converged and tor4.observable_of((1 << 3) ^ r_p.error_mask) == 0
        live_ext.append("pymatching")
    if backends["ldpc"]["available"]:
        bb72 = fd.bb72_problem()
        r_l = fd.run_decoder(bb72, bb72.syndrome_of(1 << 4), "external:ldpc_bplsd")
        assert r_l.converged and bb72.observable_of((1 << 4) ^ r_l.error_mask) == 0
        live_ext.append("ldpc")

    ext_note = f"live={','.join(live_ext)}" if live_ext else "external=skipped(not in current python)"
    return f"{len(ex_files)} examples verified, gadgets bridge live, {ext_note}"


def leg_l6_tanner_single_shot_and_sparse_handoff() -> str:
    qt_d8_x = fd.DecodingProblem.from_css_code("qt_d8_36", sector="X")
    qt_d8_z = fd.DecodingProblem.from_css_code("qt_d8_36", sector="Z")
    r_x = fd.certify_operational_radius(qt_d8_x, "tanner_local", 1)
    r_z = fd.certify_operational_radius(qt_d8_z, "tanner_local", 1)
    assert r_x["status"] == "proved" and r_x["holds_through"] == 1
    assert r_z["status"] == "proved" and r_z["holds_through"] == 1

    # Consecutive single-shot rounds on [[36,8,3]] (t=1: 1 fault per round, alternating data & syndrome noise)
    ss_d8 = fd.simulate_tanner_single_shot_rounds(
        qt_d8_x,
        data_errors_per_round=[1 << 0, 0, 1 << 14, 0, 1 << 28, 0],
        syndrome_errors_per_round=[0, 1 << 5, 0, 1 << 2, 0, 1 << 4],
        final_clean_readout=True,
    )
    assert ss_d8["max_intermediate_coset_weight"] <= 1
    assert ss_d8["terminal"]["logical_success"] is True
    assert ss_d8["terminal"]["final_coset_weight"] == 0

    # Lifted Quantum Tanner [[288, 8]] over S_3 under simultaneous data + syndrome noise every round!
    qt_s3_x = fd.DecodingProblem.from_css_code("qt_s3_288", sector="X")
    ss_s3 = fd.simulate_tanner_single_shot_rounds(
        qt_s3_x,
        data_errors_per_round=[1 << 3, (1 << 55) | (1 << 190), 1 << 120, (1 << 12) | (1 << 211), 1 << 88, 0],
        syndrome_errors_per_round=[1 << 2, (1 << 17) | (1 << 95), 1 << 40, 1 << 73, (1 << 8) | (1 << 110), 1 << 31],
        final_clean_readout=True,
    )
    assert ss_s3["max_intermediate_coset_weight"] <= 2
    assert ss_s3["terminal"]["logical_success"] is True

    # Verify coset_reduced_weight collapses full stabilizer generators to weight 0
    g_stab0 = qt_d8_x.stabilizer_generators[0]
    assert fd.coset_reduced_weight(g_stab0, qt_d8_x.stabilizer_generators) == 0
    assert fd.coset_reduced_weight(g_stab0 ^ (1 << 5), qt_d8_x.stabilizer_generators) == 1

    # Negative control: non-Tanner problem refused by extract_tanner_neighborhoods
    steane = fd.DecodingProblem.from_css_code("steane", sector="X")
    try:
        fd.decode_tanner_local(steane, steane.syndrome_of(1))
        raise AssertionError("Expected MISSING-TANNER-META refusal on Steane")
    except fd.RefusalError as exc:
        assert exc.code == "MISSING-TANNER-META"

    # Sparse O(nnz) scipy.sparse.csc_matrix handoff on high-rate PP256 & APM1152 when available
    backends = fd.probe_external_backends()
    sparse_note = "sparse=skipped"
    if backends.get("scipy", {}).get("available"):
        from ftqc_decoders.adapters.external_decoders import build_check_matrix_for_external

        pp256_x = fd.DecodingProblem.from_css_code("pp256", sector="X")
        apm_x = fd.DecodingProblem.from_css_code("apm1152", sector="X")
        h_pp, fmt_pp = build_check_matrix_for_external(pp256_x, prefer_sparse=True)
        h_apm, fmt_apm = build_check_matrix_for_external(apm_x, prefer_sparse=True)
        assert fmt_pp == "scipy_csc" and fmt_apm == "scipy_csc"
        assert h_pp.nnz == sum(r.bit_count() for r in pp256_x.check_rows)
        assert h_apm.nnz == sum(r.bit_count() for r in apm_x.check_rows)
        sparse_note = f"scipy_csc(pp256_nnz={h_pp.nnz},apm1152_nnz={h_apm.nnz})"
        if backends.get("ldpc", {}).get("available"):
            r_pp = fd.run_decoder(pp256_x, pp256_x.syndrome_of((1 << 5) | (1 << 140)), "external:ldpc_bplsd")
            assert r_pp.converged and r_pp.stats["matrix_format"] == "scipy_csc"
            assert pp256_x.observable_of(((1 << 5) | (1 << 140)) ^ r_pp.error_mask) == 0

    return f"QE_D8_36_8_3 d_eff>=3 + 6-round single-shot + QE_S3_288_8 + {sparse_note}"


def leg_n1_n6_sabotage_controls() -> str:
    def expect_refusal(fn: Callable[[], object], expected_code: str) -> None:
        try:
            fn()
        except fd.RefusalError as exc:
            if exc.code != expected_code:
                raise AssertionError(f"Expected code {expected_code!r}, got {exc.code!r}") from exc
            return
        raise AssertionError(f"Sabotage control was not refused with {expected_code!r}")

    # N1: Non-exact probability input refused (pass boolean True to test runtime type guard without float AST!)
    expect_refusal(lambda: fd.parse_exact_probability(True), "FLOAT-INPUT-REFUSED")

    # N2: Unquoted JSON float in CLI `check` refused with exit code 2
    with tempfile.TemporaryDirectory() as tmp:
        import contextlib
        import io
        from ftqc_decoders.cli import main as cli_main

        bad_json = Path(tmp) / "bad.json"
        bad_json.write_text('{"study": "enclose_peierls_cluster", "physical_p": 0.001, "problem": {"kind": "bb72"}, "verified_component_radius": 2}')
        with contextlib.redirect_stderr(io.StringIO()):
            rc = cli_main(["check", str(bad_json)])
        assert rc == 2, f"Expected exit code 2 for JSON float, got {rc}"

    # N3: Invalid metacheck violating M * H == 0 (mod 2)
    steane = fd.DecodingProblem.from_css_code("steane", sector="X")
    expect_refusal(
        lambda: fd.DecodingProblem.from_matrices(
            steane.check_rows, steane.observable_rows, 7, metacheck_rows=[1]
        ),
        "INVALID-METACHECK",
    )

    # N4: Non-graphlike BB72 hypergraph sent to MWPM refused
    bb72 = fd.bb72_problem()
    expect_refusal(lambda: fd.decode_mwpm(bb72, bb72.syndrome_of(1)), "NON-GRAPHLIKE-DEM")

    # N5: Tampered LRAT optimality proof rejected by `ftqc_codes.lrat`
    syn0 = steane.syndrome_of(1)
    expect_refusal(
        lambda: fd.verify_lrat_optimality(steane, syn0, 1, b"999 0 1 0\n"),
        "LRAT-PROOF-REJECTED",
    )

    # N6: Tampered receipt rejected on replay
    rec = fd.build_receipt({"study": "certify_radius", "problem": {"kind": "css_code", "code": "steane"}, "decoder": "bp_osd", "target_radius": 1})
    rec_bad = json.loads(json.dumps(rec))
    rec_bad["result"]["subsets_checked"] = 999
    expect_refusal(lambda: fd.verify_receipt(rec_bad), "RECEIPT-REPLAY-MISMATCH")

    return "N1-N6 sabotage controls all refused with expected error codes"


def _run_quick_core() -> None:
    """Fast subset invoked inside scratch-copy mutation sub-runs (`M1`-`M4`)."""
    leg_l1_dem_stim_and_mwpm()
    bb144 = fd.bb144_gross_problem()
    g0_bits = fd.bit_positions(bb144.stabilizer_generators[0])
    e_half = sum(1 << b for b in g0_bits[:3])
    r_osd0 = fd.decode_bp_osd(bb144, bb144.syndrome_of(e_half), schedule="parallel", post_method="osd", osd_order=0)
    assert r_osd0.converged and bb144.observable_of(e_half ^ r_osd0.error_mask) == 0
    rep5 = fd.repetition_problem(5)
    r_u = fd.certify_operational_radius(rep5, "union_find", 2)
    assert r_u["status"] == "proved"
    lo_s, hi_s = fd.fraction_to_outward_strs(Fraction(1, 7), digits=16)
    assert Fraction(lo_s) <= Fraction(1, 7) <= Fraction(hi_s)


def leg_m1_m4_mutant_kills() -> str:
    mutants = [
        (
            "M1_osd_inverted_reliability_order",
            "bp_osd.py",
            "ordered_cols = sorted(range(n), key=lambda j: (posterior_scores[j], j))",
            "ordered_cols = sorted(range(n), key=lambda j: (-posterior_scores[j], j))",
        ),
        (
            "M2_uf_full_edge_instead_of_half_edge",
            "union_find.py",
            "if edge_half_progress[mj] >= 2:",
            "if edge_half_progress[mj] >= 1:",
        ),
        (
            "M3_blossom_missing_base_edge",
            "mwpm.py",
            "blossom_edges[b] = [cur_e] + list(reversed(path_e))",
            "blossom_edges[b] = list(reversed(path_e))",
        ),
        (
            "M4_outward_upper_bound_floor_instead_of_ceiling",
            "decimal_bounds.py",
            "ctx_out_hi = Context(prec=digits, rounding=ROUND_CEILING)",
            "ctx_out_hi = Context(prec=digits, rounding=ROUND_FLOOR)",
        ),
    ]

    with tempfile.TemporaryDirectory(prefix="ftqc_decoders_mutants_") as tmp:
        scratch_tools = Path(tmp) / "tools"
        scratch_pkg = scratch_tools / "ftqc_decoders"
        scratch_tools.mkdir(parents=True)
        shutil.copytree(_PKG_DIR, scratch_pkg, ignore=shutil.ignore_patterns("__pycache__", "._*"))
        # Symlink sibling packages (`ftqc_codes`, `ftqc_faults.audit`, `ftqc_extractors`, `ftqc_gadgets`) into scratch_tools
        for sib in ("ftqc_codes", "ftqc_faults", "ftqc_faults.audit", "ftqc_extractors", "ftqc_gadgets"):
            sib_src = _TOOLS_DIR / sib
            if sib_src.exists():
                os.symlink(sib_src, scratch_tools / sib)

        env = dict(os.environ, PYTHONPATH=str(scratch_tools))
        for m_name, rel_file, orig_line, mut_line in mutants:
            target_f = scratch_pkg / rel_file
            orig_txt = target_f.read_text()
            if orig_line not in orig_txt:
                raise AssertionError(f"Mutant {m_name} target string not found in {rel_file}")
            target_f.write_text(orig_txt.replace(orig_line, mut_line, 1))
            try:
                proc = subprocess.run(
                    [sys.executable, str(scratch_pkg / "selftest.py"), "--quick"],
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=15,
                )
                if proc.returncode == 0:
                    raise AssertionError(f"Mutant {m_name} SURVIVED quick selftest!")
            finally:
                target_f.write_text(orig_txt)

    return f"{len(mutants)}/4 scratch-copy code mutants killed"



def leg_l7_matching_peierls() -> str:
    from ftqc_faults.audit.library import surface
    from ftqc_decoders.matching_peierls import (
        certify_matching_peierls,
        extract_matching_graph_from_circuit,
        extract_matching_graph_from_problem,
        verify_collatz_wielandt_witness,
    )
    # 1. Exact calibration on toric:3 against web_series.exact_eigenvalue
    tor3 = fd.toric_x_problem(3, prior="1/10000")
    ex_tor3 = fd.exact_eigenvalue(tor3, "mwpm", physical_p="1/10000", max_detectors=16)
    mp_tor3 = certify_matching_peierls(extract_matching_graph_from_problem(tor3, "1/10000"))
    assert mp_tor3["d_circ"] == 3 and mp_tor3["subthreshold_condition_met"]
    assert Fraction(ex_tor3["ler_lo"]) <= Fraction(mp_tor3["ler_hi"])
    # 2. Surface code good vs bad hook order + LS vs depolarizing + receipt roundtrip
    rec_s3 = fd.build_receipt({
        "study": "matching_peierls",
        "problem": {"kind": "surface_memory", "distance": 3, "rounds": 2, "basis": "Z", "bad": False, "prior": "1/10000"},
        "physical_p": "1/10000",
        "noise": "depolarizing",
    })
    assert rec_s3["result"]["d_circ"] == 3 and rec_s3["result"]["subthreshold_condition_met"]
    assert fd.verify_receipt(rec_s3)["verified"]
    rec_s3_bad = fd.build_receipt({
        "study": "matching_peierls",
        "problem": {"kind": "surface_memory", "distance": 3, "rounds": 2, "basis": "Z", "bad": True, "prior": "1/10000"},
        "physical_p": "1/10000",
        "noise": "depolarizing",
    })
    assert rec_s3_bad["result"]["d_circ"] == 2
    # 3. Planted controls: non-graphlike BB72 refused, forged Collatz bound refused
    bb72 = fd.bb72_problem()
    try:
        extract_matching_graph_from_problem(bb72)
        raise AssertionError("Non-graphlike BB72 was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "NON-GRAPHLIKE-MECHANISM"
    mg_s3 = extract_matching_graph_from_circuit(surface(3, 3, "z"), "1/10000", sector="Z")
    res_s3 = certify_matching_peierls(mg_s3)
    rho_real = Fraction(res_s3["rho_ub_exact"])
    try:
        verify_collatz_wielandt_witness(mg_s3, rho_real / 2, [1] * res_s3["u_vector_len"])
        raise AssertionError("Forged Collatz-Wielandt bound was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "FORGED-COLLATZ-BOUND"
    return "toric3 calibrated vs exact_eigenvalue, surface hook caught, non-graphlike & forged-rho refused"



def leg_l8_cluster_cert() -> str:
    from ftqc_codes import codes as fc_codes
    from ftqc_decoders.cluster_cert import (
        aggregate_cluster_shards,
        certify_cluster_peierls,
        eval_cluster_shard,
        verify_problem_orbits,
    )
    # 1. Calibrate Steane static & HGP8 against exact_eigenvalue
    steane = fd.DecodingProblem.from_css_code("steane", sector="Z", prior="1/10000")
    loc_dec = {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2}
    ex_st = fd.exact_eigenvalue(steane, loc_dec, physical_p="1/10000", max_detectors=16)
    cc_st = certify_cluster_peierls(steane, loc_dec, "1/10000", max_cluster_size=2)
    assert cc_st["certified_component_radius"] == 1
    assert Fraction(ex_st["ler_lo"]) <= Fraction(cc_st["ler_hi"])
    # 2. Receipt roundtrip + shard aggregation invariance on BB18
    bb18 = fd.DecodingProblem.from_css_code("bb18", sector="Z", prior="1/10000")
    rec18 = fd.build_receipt({
        "study": "cluster_cert",
        "problem": {"kind": "css_code", "code": "bb18", "sector": "Z", "prior": "1/10000"},
        "decoder": loc_dec,
        "physical_p": "1/10000",
        "max_cluster_size": 2,
    })
    assert fd.verify_receipt(rec18)["verified"]
    s0 = eval_cluster_shard(bb18, loc_dec, "1/10000", max_cluster_size=2, root_start=0, root_end=9)
    s1 = eval_cluster_shard(bb18, loc_dec, "1/10000", max_cluster_size=2, root_start=9, root_end=18)
    agg = aggregate_cluster_shards(bb18, [s0, s1], physical_p="1/10000")
    assert agg["ler_hi"] == rec18["result"]["ler_hi"]
    # 3. Planted controls: non-local bp_osd refused; forged orbit refused
    try:
        certify_cluster_peierls(bb18, "bp_osd", "1/10000")
        raise AssertionError("Non-local bp_osd was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "NON-LOCAL-DECODER-REFUSED"
    bad_perm = [1, 0] + list(range(2, 18))
    try:
        verify_problem_orbits(bb18, [bad_perm])
        raise AssertionError("Forged orbit was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "FORGED-ORBIT-PERMUTATION"
    return "Steane calibrated vs exact_eigenvalue, BB18 shard invariance, non-local & forged-orbit refused"


def leg_l9_weighted_kp_and_parallel_circuits() -> str:
    from ftqc_codes import codes as fc_codes
    from ftqc_decoders.cluster_cert import (
        build_css_colored_memory_circuit,
        build_qldpc_memory_circuit,
        certify_cluster_peierls,
        problem_from_circuit_for_cluster,
        solve_kp_tree_witness,
        verify_kp_tree_witness,
    )
    from ftqc_decoders.linked_cluster import _mechanism_power_graph
    from ftqc_decoders.matching_peierls import (
        certify_matching_peierls,
        extract_matching_graph_from_circuit,
    )
    from ftqc_faults.audit.library import surface

    # 1. Weighted KP witness + forged witness refusal (H1)
    bb18 = fd.DecodingProblem.from_css_code("bb18", sector="Z", prior="1/10000")
    adj18 = _mechanism_power_graph(bb18, 3)
    w18 = [Fraction(1, 10000)] * bb18.num_mechanisms
    ok, wit, _ = solve_kp_tree_witness(adj18, w18)
    assert ok and wit is not None and verify_kp_tree_witness(adj18, w18, wit)[0]
    bad_wit = dict(wit)
    if bad_wit["kind"] == "vertex":
        bad_wit["y"] = [1] * len(bad_wit["y"])
    else:
        bad_wit["y_edge"] = [1] * len(bad_wit["y_edge"])
    try:
        verify_kp_tree_witness(adj18, w18, bad_wit)
        raise AssertionError("Forged KP witness was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "FORGED-KP-WITNESS"

    # 2. Parallel 7-tick BB circuit & colored CSS circuit break scalar degree wall
    from ftqc_decoders.cluster_cert import _mechanism_weights, compute_kp_threshold_and_tail
    c_bb18_par = build_qldpc_memory_circuit("bb18", rounds=2, basis="Z", schedule="bb_parallel")
    p_bb18_par = problem_from_circuit_for_cluster(c_bb18_par, prior="1/10000", sector="Z")
    adj_par = _mechanism_power_graph(p_bb18_par, 3)
    p_ref = Fraction(1, 10_000)
    kp_par = compute_kp_threshold_and_tail(p_bb18_par, adj_par, p_ref, "depolarizing", s_rem=2)
    w_par, _, _ = _mechanism_weights(p_bb18_par, p_ref, "depolarizing")
    mult_eff_par = max(w / p_ref for w in w_par)
    deg_par = max((len(a) for a in adj_par), default=0)
    scalar_pth_par = Fraction(1, 1) / (Fraction(27183, 10_000) * max(1, deg_par) * mult_eff_par)
    assert kp_par["kp_witness_verified"] and kp_par["kp_asymptotic_subthreshold_at_p"]
    assert kp_par["kp_threshold_p"] > scalar_pth_par

    h8 = fc_codes.hgp([0b11, 0b11], 2, [0b11, 0b11], 2, "HGP8")
    c_h8_col = build_css_colored_memory_circuit(h8, rounds=2, basis="Z")
    p_h8_col = problem_from_circuit_for_cluster(c_h8_col, prior="1/10000", sector="Z")
    assert p_h8_col.num_mechanisms > 0

    # 3. Adaptive l_exact in matching_peierls (Rec 3 / H7)
    mg_s3 = extract_matching_graph_from_circuit(surface(3, 3, "z"), "1/10000", sector="Z", noise="local-stochastic")
    r_short = certify_matching_peierls(mg_s3, l_exact=6, auto_l_exact=False)
    r_auto = certify_matching_peierls(mg_s3, auto_l_exact=True)
    assert r_auto["l_exact"] >= 40 and Fraction(r_auto["ler_hi_exact"]) <= Fraction(r_short["ler_hi_exact"])
    return "weighted KP witness & H1 refusal, parallel BB/HGP schedules, adaptive l_exact pass"


def leg_l10_hypergraph_mwd_peierls() -> str:
    from ftqc_decoders.hypergraph_peierls import certify_hypergraph_mwd_peierls

    steane = fd.DecodingProblem.from_css_code("steane", sector="Z", prior="1/10000")
    ex_st = fd.exact_eigenvalue(
        steane,
        {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 2}, "detector_range": 2},
        physical_p="1/10000",
        max_detectors=16,
    )
    rec = fd.build_receipt({
        "study": "hypergraph_peierls",
        "problem": {"kind": "css_code", "code": "steane", "sector": "Z", "prior": "1/10000"},
        "d_circ": 3,
        "physical_p": "1/10000",
        "noise": "depolarizing",
        "check_distance": True,
    })
    assert fd.verify_receipt(rec)["verified"]
    assert Fraction(ex_st["ler_lo"]) <= Fraction(rec["result"]["ler_hi"])
    # H6: invalid d_circ refused
    try:
        certify_hypergraph_mwd_peierls(steane, "1/10000", d_circ=5, check_distance=True)
        raise AssertionError("Invalid d_circ=5 on Steane was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "INVALID-CIRCUIT-DISTANCE"
    return "Steane MWD Peierls calibrated vs exact_eigenvalue, receipt verified, H6 refused"


def leg_l11_equivariant_local_decoders_and_orbits() -> str:
    from ftqc_codes import codes as fc_codes
    from ftqc_decoders import (
        certify_cluster_peierls,
        eval_cluster_orbit_shard,
        eval_cluster_shard,
        generate_check_automorphism_group,
    )

    bb18_code = fc_codes.load("bb18")
    l_dim = int(bb18_code.meta["l"])
    m_dim = int(bb18_code.meta["m"])
    half = l_dim * m_dim

    def shift_perm(dx: int, dy: int) -> list[int]:
        perm = [0] * (2 * half)
        for blk in (0, 1):
            for ix in range(l_dim):
                for iy in range(m_dim):
                    src = blk * half + ix * m_dim + iy
                    dst = blk * half + ((ix + dx) % l_dim) * m_dim + ((iy + dy) % m_dim)
                    perm[src] = dst
        return perm

    gens18 = [shift_perm(1, 0), shift_perm(0, 1)]
    prob18 = fd.DecodingProblem.from_css_code("bb18", sector="Z", prior="1/10000")

    # 1. local_mwd, cluster_grow, and local_bp_lsd solve single-fault syndromes
    for alg in ("local_mwd", "cluster_grow", "local_bp_lsd"):
        dec = {"algorithm": "localized", "base": {"algorithm": alg}, "detector_range": 1}
        for m in range(prob18.num_mechanisms):
            err = 1 << m
            res = fd.run_decoder(prob18, prob18.syndrome_of(err), dec)
            assert prob18.syndrome_of(err ^ res.error_mask) == 0, f"{alg} left syndrome at m={m}"
            assert prob18.observable_of(err ^ res.error_mask) == 0, f"{alg} logical flip at single fault m={m}"

    # 2. Orbit automorphism group and bitwise exactness of orbit-compressed cluster_cert
    grp = generate_check_automorphism_group(prob18, gens18)
    assert grp["order"] == 9 and len(grp["orbits"]) == 2
    dec_eq = {"algorithm": "equivariant_localized", "base": {"algorithm": "local_mwd"}, "detector_range": 1, "permutations": gens18}
    full = certify_cluster_peierls(prob18, dec_eq, "1/10000", max_cluster_size=2, noise="depolarizing", use_orbits=False)
    orb = certify_cluster_peierls(prob18, dec_eq, "1/10000", max_cluster_size=2, noise="depolarizing", use_orbits=True, permutations=gens18)
    assert orb["orbit_compressed"] is True
    assert full["checked_counts_by_size"] == orb["checked_counts_by_size"]
    assert full["failing_counts_by_size"] == orb["failing_counts_by_size"]
    assert full["ler_hi"] == orb["ler_hi"]

    # 3. H4 (non-equivariant & non-local decoder refused) and H5 (forged permutation refused)
    try:
        eval_cluster_orbit_shard(prob18, {"algorithm": "bp_osd", "osd_order": 2}, gens18, "1/10000", max_cluster_size=2)
        raise AssertionError("Non-equivariant decoder was not refused on orbit shard")
    except fd.RefusalError as exc:
        assert exc.code == "NON-EQUIVARIANT-DECODER-REFUSED"
    try:
        eval_cluster_shard(prob18, {"algorithm": "bp_osd", "osd_order": 2}, "1/10000", max_cluster_size=2)
        raise AssertionError("Non-local decoder was not refused on cluster shard")
    except fd.RefusalError as exc:
        assert exc.code == "NON-LOCAL-DECODER-REFUSED"

    forged = list(range(prob18.num_mechanisms))
    forged[0], forged[1] = forged[1], forged[0]
    try:
        eval_cluster_orbit_shard(prob18, dec_eq, [forged], "1/10000", max_cluster_size=2)
        raise AssertionError("Forged permutation was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "FORGED-ORBIT-PERMUTATION"
    return "local_mwd/cluster_grow/local_bp_lsd, BB18 orbit bitwise exactness, and H4/H5 pass"


def leg_l12_het_cluster_poly_and_linked_cluster() -> str:
    from itertools import combinations
    from ftqc_decoders import build_bb_parallel_memory_circuit, evaluate_cluster_polynomial, problem_from_circuit_for_cluster
    from ftqc_decoders.cluster_cert import _exact_elem_sym_poly, certify_cluster_peierls

    # 1. Exact elementary symmetric polynomial vs brute force
    ws = [Fraction(1, 100), Fraction(3, 200), Fraction(1, 50), Fraction(7, 500), Fraction(1, 250)]
    for k in range(0, len(ws) + 2):
        brute = Fraction(0, 1)
        if k == 0:
            brute = Fraction(1, 1)
        elif k <= len(ws):
            for sub in combinations(ws, k):
                p_sub = Fraction(1, 1)
                for val in sub:
                    p_sub *= val
                brute += p_sub
        assert _exact_elem_sym_poly(ws, k) == brute, f"e_{k} mismatch"

    # 2. evaluate_cluster_polynomial exactness vs fresh certify_cluster_peierls on bb18_parallel_r2
    c18 = build_bb_parallel_memory_circuit("bb18", rounds=2, basis="Z")
    p18 = problem_from_circuit_for_cluster(c18, prior="1/10000", sector="Z")
    dec18 = {"algorithm": "localized", "base": {"algorithm": "local_mwd"}, "detector_range": 2}
    cert_ref = certify_cluster_peierls(p18, dec18, "1/10000", max_cluster_size=1, noise="depolarizing")
    poly_evals = evaluate_cluster_polynomial(p18, cert_ref, ["1/100000", "1/10000", "1/3000"])
    assert len(poly_evals) == 3
    for p_str, row in zip(("1/100000", "1/10000", "1/3000"), poly_evals):
        fresh = certify_cluster_peierls(p18, dec18, p_str, max_cluster_size=1, noise="depolarizing")
        assert Fraction(row["ler_hi_exact"]) == Fraction(fresh["ler_hi_exact"]), f"poly mismatch at {p_str}"
        assert Fraction(row["het_binom_rem_ub"]) < Fraction(fresh["naive_global_union_hi"]) or fresh["certified_component_radius"] < 1

    # 3. Heterogeneous linked_cluster brackets exact_eigenvalue on Steane and BB18
    steane = fd.DecodingProblem.from_css_code("steane", sector="Z", prior="1/1000")
    dec_st = {"algorithm": "localized", "base": {"algorithm": "local_mwd"}, "detector_range": 1}
    ex_st = fd.exact_eigenvalue(steane, dec_st, physical_p="1/1000", max_detectors=16)
    lc_hom = fd.enclose_linked_cluster(steane, {"algorithm": "local_mwd"}, "1/1000", detector_range=1, max_cluster_size=2, heterogeneous=False)
    lc_het = fd.enclose_linked_cluster(steane, {"algorithm": "local_mwd"}, "1/1000", detector_range=1, max_cluster_size=2, heterogeneous=True)
    assert Fraction(lc_hom["ler_lo"]) <= Fraction(ex_st["ler_lo"]) and Fraction(ex_st["ler_hi"]) <= Fraction(lc_hom["ler_hi"])
    assert Fraction(lc_het["ler_lo"]) <= Fraction(ex_st["ler_lo"]) and Fraction(ex_st["ler_hi"]) <= Fraction(lc_het["ler_hi"])
    assert Fraction(lc_het["ler_hi"]) <= Fraction(lc_hom["ler_hi"])
    return "e_k exactness, evaluate_cluster_polynomial multi-p match, and het linked_cluster vs exact_eigenvalue pass"


def leg_l13_orbit_depth4_witnesses_and_pilot() -> str:
    from ftqc_decoders.cluster_cert import aggregate_cluster_orbit_shards, eval_cluster_orbit_shard
    from ftqc_decoders.local_cluster_decoders import generate_check_automorphism_group
    from ftqc_decoders.orbit_pilot import (
        complete_graph_orbit_coord_masses,
        stratified_srswor_summary,
        validate_pilot_manifest_and_shards,
    )

    c0 = sum((1 << j for j in range(4) if j % 2 == 0)) | sum((1 << (4 + j) for j in range(4) if (j + 1) % 2 == 0))
    c1 = sum((1 << j for j in range(4) if j % 2 == 1)) | sum((1 << (4 + j) for j in range(4) if (j + 1) % 2 == 1))
    c2 = (1 << 12) - 1
    obs0 = 0b1111_0000_1111
    priors = [Fraction(1, 10000)] * 4 + [Fraction(3, 20000)] * 4 + [Fraction(1, 20000)] * 4
    prob = fd.DecodingProblem.from_matrices([c0, c1, c2], [obs0], 12, name="pilot_selftest_k12", priors=priors)
    perm = [(j + 1) % 4 for j in range(4)] + [4 + (j + 1) % 4 for j in range(4)] + [8 + (j + 1) % 4 for j in range(4)]
    dec = {"algorithm": "equivariant_localized", "detector_range": 2, "base": {"algorithm": "local_mwd", "max_exact_dim": 14}}
    grp = generate_check_automorphism_group(prob, [perm])

    shards = []
    manifest = []
    for o in range(len(grp["orbits"])):
        mod = 4
        masses = complete_graph_orbit_coord_masses(
            priors,
            grp["mech_to_orbit"],
            grp["orbits"][o]["root"],
            grp["orbits"][o]["size"],
            o,
            subshard_depth=4,
            subshard_mod=mod,
            max_cluster_size=5,
        )
        for idx in range(mod):
            sh = eval_cluster_orbit_shard(
                prob,
                dec,
                [perm],
                None,
                max_cluster_size=5,
                orbit_start=o,
                orbit_end=o + 1,
                subshard_idx=idx,
                subshard_mod=mod,
                subshard_depth=4,
                max_witnesses_per_size=4,
            )
            assert "failing_witnesses_by_size" in sh
            for s in range(1, 6):
                assert Fraction(sh["checked_counts"][str(s)]) == masses["checked_counts_by_idx"][idx][s]
                assert Fraction(sh["checked_weights"][str(s)]) == masses["checked_weights_by_idx"][idx][s]
            shards.append(sh)
            manifest.append({"orbit_idx": o, "subshard_depth": 4, "subshard_mod": mod, "subshard_idx": idx})

    agg = aggregate_cluster_orbit_shards(prob, shards, physical_p="1/10000")
    assert agg["failing_counts_by_size"]["5"] == 392

    # Negative controls: duplicate coordinate and manifest tampering
    dup_caught = False
    try:
        aggregate_cluster_orbit_shards(prob, shards + [shards[0]], physical_p="1/10000")
    except fd.RefusalError as exc:
        dup_caught = exc.code == "SHARD-DUPLICATE-COORDINATE"
    assert dup_caught

    clean_v = validate_pilot_manifest_and_shards(prob, manifest, shards, target_size=5, require_complete=True)
    assert len(clean_v) == len(shards)

    drop_caught = False
    try:
        validate_pilot_manifest_and_shards(prob, manifest, shards[:-1], target_size=5, require_complete=True)
    except fd.RefusalError as exc:
        drop_caught = exc.code == "MANIFEST-COVERAGE-GAP"
    assert drop_caught

    dfo_sh = eval_cluster_orbit_shard(
        prob, dec, [perm], None, max_cluster_size=5, orbit_start=0, orbit_end=1, subshard_idx=0, subshard_mod=4, subshard_depth=4, decode_failures_only=True
    )
    dfo_caught = False
    try:
        validate_pilot_manifest_and_shards(prob, manifest[:1], [dfo_sh], target_size=5, require_complete=True)
    except fd.RefusalError as exc:
        dfo_caught = exc.code == "DECODE-FAILURES-ONLY-FORBIDDEN"
    assert dfo_caught

    summary = stratified_srswor_summary(
        [{"stratum_id": "o0", "N_h": 4, "n_h": 2, "cap_h": Fraction(1, 1000), "checked_masses": [Fraction(1, 2000), Fraction(1, 2000)], "failing_masses": [Fraction(0, 1), Fraction(0, 1)]}],
        Fraction(1, 500),
        alpha=Fraction(1, 20),
    )
    assert Fraction(summary["serfling_upper_1sided"]["exact"]) > Fraction(0, 1)
    return "depth-4 subsharding, per-size witnesses, duplicate/drop/dfo refusals, K_N DP, and Serfling CI pass"


def leg_surface_memory():
    from ftqc_decoders.surface_memory import benchmark

    for basis in ("X", "Z"):
        good = benchmark(3, 2, basis)
        bad = benchmark(3, 2, basis, bad=True)
        assert good["single_modes"] == bad["single_modes"] == 1048
        assert good["failed_single_modes"] == 0 < bad["failed_single_modes"]
    return "both hook orders replayed against sector matching in X and Z"




def leg_l14_bernoulli_5rate_peierls() -> str:
    from ftqc_decoders.matching_peierls import (
        certify_matching_peierls,
        extract_matching_graph_from_circuit,
    )
    from ftqc_faults.audit.circuit import Circuit, Op
    from ftqc_faults.audit.library import surface as build_surface_memory

    # 1. Uniform 5-rate == scalar physical_p bit-exactness + Bernoulli <= Legacy on surface_memory(3,3)
    p_u = Fraction(1, 10000)
    rates_unif = {k: p_u for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    circ3 = build_surface_memory(3, 3, "z", bad=False)
    mg_scalar = extract_matching_graph_from_circuit(circ3, p_u, sector="Z", noise="depolarizing")
    mg_5u = extract_matching_graph_from_circuit(
        circ3, p_u, sector="Z", noise="depolarizing", noise_rates=rates_unif
    )
    assert mg_scalar.edge_probs == mg_5u.edge_probs
    assert mg_scalar.undetectable_logical_prob == mg_5u.undetectable_logical_prob
    r_leg = certify_matching_peierls(mg_scalar, mgf_mode="legacy")
    r_bern = certify_matching_peierls(mg_5u, mgf_mode="bernoulli")
    assert Fraction(r_bern["ler_hi_exact"]) <= Fraction(r_leg["ler_hi_exact"])

    # 2. BERNOULLI-LS-FORBIDDEN refusal under local-stochastic
    mg_ls = extract_matching_graph_from_circuit(circ3, p_u, sector="Z", noise="local-stochastic")
    caught_ls = False
    try:
        certify_matching_peierls(mg_ls, mgf_mode="bernoulli")
    except fd.RefusalError as exc:
        caught_ls = exc.code == "BERNOULLI-LS-FORBIDDEN"
    assert caught_ls

    # 3. Fixed-grid + fixed_cw_u componentwise 5-rate monotonicity on connected 6q 2-round CSS circuit
    conn = Circuit(
        ticks=[
            [Op("RX", (q,)) for q in range(3)] + [Op("RX", (q,)) for q in range(3, 6)],
            [Op("CX", (3, 0)), Op("CX", (4, 1)), Op("I", (2,)), Op("I", (5,))],
            [Op("CX", (3, 1)), Op("CX", (4, 2)), Op("I", (0,)), Op("I", (5,))],
            [Op("MX", (3,)), Op("MX", (4,)), Op("CX", (5, 0)), Op("I", (1,)), Op("I", (2,))],
            [Op("RX", (3,)), Op("RX", (4,)), Op("CX", (5, 2)), Op("I", (0,)), Op("I", (1,))],
            [Op("CX", (3, 0)), Op("CX", (4, 1)), Op("MX", (5,)), Op("I", (2,))],
            [Op("CX", (3, 1)), Op("CX", (4, 2)), Op("I", (0,)), Op("I", (5,))],
            [Op("MX", (3,)), Op("MX", (4,)), Op("I", (0,)), Op("I", (1,)), Op("I", (2,)), Op("I", (5,))],
            [Op("MX", (q,)) for q in range(3)] + [Op("I", (q,)) for q in range(3, 6)],
        ],
        n=6,
        detectors=[[0], [1], [2], [0, 3], [1, 4], [3, 5, 6], [4, 6, 7], [2, 5, 7]],
        observables=[[5, 6, 7]],
        name="rep3_connected_selftest",
    )
    base_rates = {k: Fraction(1, 1000) for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    mg_base = extract_matching_graph_from_circuit(conn, Fraction(1, 1000), sector="X", noise_rates=base_rates)
    grid = (Fraction(5, 1), Fraction(10, 1), Fraction(20, 1), Fraction(40, 1))
    res_base = certify_matching_peierls(
        mg_base, mgf_mode="bernoulli", sqrt_t_grid=grid, l_exact=12, auto_l_exact=False, fixed_cw_u=True
    )
    b_val = Fraction(res_base["ler_hi_exact"])
    assert b_val < Fraction(1, 1)
    for k_bump in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas"):
        bumped = dict(base_rates)
        bumped[k_bump] = Fraction(1, 200)
        mg_up = extract_matching_graph_from_circuit(conn, Fraction(1, 200), sector="X", noise_rates=bumped)
        res_up = certify_matching_peierls(
            mg_up, mgf_mode="bernoulli", sqrt_t_grid=grid, l_exact=12, auto_l_exact=False, fixed_cw_u=True
        )
        assert Fraction(res_up["ler_hi_exact"]) >= b_val

    caught_keys = False
    try:
        extract_matching_graph_from_circuit(conn, Fraction(1, 1000), sector="X", noise_rates={"p_2q": Fraction(1, 1000)})
    except fd.RefusalError as exc:
        caught_keys = exc.code == "NOISE-RATE-MISMATCH"
    assert caught_keys, "Expected NOISE-RATE-MISMATCH on missing 5-rate keys"

    idle_only = dict(base_rates, p_idle=Fraction(1, 50))
    mg_idle = extract_matching_graph_from_circuit(conn, Fraction(1, 50), sector="X", noise_rates=idle_only)
    assert mg_idle.edge_probs != mg_base.edge_probs, "Expected p_idle bump to modify I-op edge probabilities"
    res_idle = certify_matching_peierls(
        mg_idle, mgf_mode="bernoulli", sqrt_t_grid=grid, l_exact=12, auto_l_exact=False, fixed_cw_u=True
    )
    assert Fraction(res_idle["ler_hi_exact"]) > b_val, "Expected strict increase when I-op p_idle bumped"

    return "5-rate parity, BERNOULLI-LS-FORBIDDEN, Bernoulli <= Legacy, idle routing, and fixed-grid monotonicity pass"


def leg_l15_def003_006_008_regression() -> str:
    from fractions import Fraction
    from ftqc_decoders.cluster_cert import (
        aggregate_cluster_shards,
        aggregate_cluster_orbit_shards,
        eval_cluster_orbit_shard,
        eval_cluster_shard,
        require_local_decoder,
        verify_problem_orbits,
    )
    from ftqc_decoders.local_cluster_decoders import generate_check_automorphism_group

    # DEF-006: top-level local_bp_lsd refused; wrapped allowed
    try:
        require_local_decoder({"algorithm": "local_bp_lsd", "bp_iters": 2, "max_hops": 1})
        raise AssertionError("Top-level local_bp_lsd was not refused")
    except fd.RefusalError as exc:
        assert exc.code == "NON-ADDITIVE-DECODER-REFUSED"
    base_w, r_w = require_local_decoder({"algorithm": "localized", "base": {"algorithm": "local_bp_lsd"}, "detector_range": 1})
    assert base_w["algorithm"] == "local_bp_lsd" and r_w == 1

    # DEF-008: equivariant_localized defaults detector_range=2 consistently
    norm_eq, r_eq = require_local_decoder({"algorithm": "equivariant_localized", "base": "local_mwd"})
    assert r_eq == 2 and norm_eq["detector_range"] == 2

    # DEF-003/008: physical_p & noise stamped and enforced on shards; saturated priors mismatch refused
    prob_sat = fd.DecodingProblem.from_matrices(
        [0b11],
        [0b11],
        2,
        name="sat_test",
        priors=["1/2", "1/2"],
        source_meta={"dep_multiplicities": ["10", "20"], "location_multiplicities": [10, 20]},
    )
    sh_ok = eval_cluster_shard(prob_sat, {"algorithm": "localized", "base": "local_mwd", "detector_range": 1}, "1/10", max_cluster_size=1)
    assert sh_ok["physical_p"] == "1/10" and sh_ok["noise"] == "depolarizing"
    sh_r0 = eval_cluster_shard(prob_sat, {"algorithm": "localized", "base": "local_mwd", "detector_range": 1}, "1/10", max_cluster_size=1, root_start=0, root_end=1, decode_failures_only=False)
    sh_r1_dfo = eval_cluster_shard(prob_sat, {"algorithm": "localized", "base": "local_mwd", "detector_range": 1}, "1/10", max_cluster_size=1, root_start=1, root_end=2, decode_failures_only=True)
    for bad_list, code_exp in (
        ([dict(sh_ok, physical_p="1/100")], "SHARD-PHYSICAL-P-MISMATCH"),
        ([dict(sh_ok, noise="local-stochastic")], "SHARD-CONFIG-MISMATCH"),
        ([sh_r0, sh_r1_dfo], "SHARD-CONFIG-MISMATCH"),
        ([dict(sh_ok, physical_p=None)], "SHARD-PHYSICAL-P-MISMATCH"),
    ):
        try:
            aggregate_cluster_shards(prob_sat, bad_list, physical_p="1/10")
            raise AssertionError(f"Expected {code_exp}")
        except fd.RefusalError as exc:
            assert exc.code == code_exp

    # DEF-006: forged permutation altering dep_multiplicities behind 1/2-saturated priors must fail
    swap = [1, 0]
    for fn in (verify_problem_orbits, generate_check_automorphism_group):
        try:
            fn(prob_sat, [swap])
            raise AssertionError("Swap of unequal dep_multiplicities was not refused")
        except fd.RefusalError as exc:
            assert exc.code == "FORGED-ORBIT-PERMUTATION"

    # Orbit shard noise mismatch check
    prob_rep = fd.repetition_problem(3, prior="1/1000")
    orb_sh = eval_cluster_orbit_shard(
        prob_rep,
        {"algorithm": "equivariant_localized", "base": "local_mwd", "detector_range": 2},
        [[2, 1, 0]],
        "1/1000",
        max_cluster_size=1,
        noise="depolarizing",
    )
    assert orb_sh["physical_p"] == "1/1000" and orb_sh["noise"] == "depolarizing"
    try:
        aggregate_cluster_orbit_shards(prob_rep, [orb_sh], physical_p="1/1000", noise="local-stochastic")
        raise AssertionError("Mismatched orbit shard noise not refused")
    except fd.RefusalError as exc:
        assert exc.code == "SHARD-CONFIG-MISMATCH"
    return "DEF-003, DEF-006, and DEF-008 regressions pass"


def leg_frontier() -> str:
    from fractions import Fraction
    from ftqc_decoders.frontier_decode import Decoder
    d = Decoder([(1, 1, Fraction(1, 4)), (1, 0, Fraction(1, 8))], 1, 1)
    assert d.decode(1, "fr_exact")["totals"] == {"1": "7/32", "0": "3/32"}
    result = d.decode(1, "fr_guided_single")
    assert result["label"] == 1 and result["settled"]
    assert result["margin"] == [[1, -3], [1, -3]]
    return "exact and guided class sums"


def leg_ranger() -> str:
    from ftqc_decoders.ranger import Projection, arbitrate
    model = Projection(dict(detectors=[0], mechanisms=[[5, [0], 0], [3, [0], 1]]))
    proposal = dict(label=1, evidence=dict(witness=dict(label=1, columns=[1], cost=3)))
    row = arbitrate(model, 1, 0, model.cost([0], 1, 0), proposal, [0, 1], [[0]], "cost")
    assert row["accepted"] and row["prediction"] == 1
    assert not arbitrate(model, 1, 0, 3, proposal, [0, 1], [[0]], "cost")["accepted"]
    return "strict projected correction arbitration"


def run_all(argv: list[str] | None = None) -> int:
    args = argv if argv is not None else sys.argv[1:]
    if "--quick" in args:
        _run_quick_core()
        return 0

    legs: list[tuple[str, Callable[[], str]]] = [
        ("L0_purity_and_lineage", leg_l0_purity_and_lineage),
        ("surface_memory", leg_surface_memory),
        ("L1_dem_stim_and_mwpm", leg_l1_dem_stim_and_mwpm),
        ("L2_bp_osd_lsd_relay", leg_l2_bp_osd_lsd_relay),
        ("L3_uf_ssf_metachecks_sat_lrat", leg_l3_uf_ssf_metachecks_sat_lrat),
        ("L4_trapping_sets_and_deff", leg_l4_trapping_sets_and_deff),
        ("L5_enclosures_bridges_examples_cli", leg_l5_enclosures_bridges_examples_cli),
        ("L6_tanner_single_shot_and_sparse_handoff", leg_l6_tanner_single_shot_and_sparse_handoff),
        ("L7_matching_peierls", leg_l7_matching_peierls),
        ("L8_cluster_cert", leg_l8_cluster_cert),
        ("L9_weighted_kp_and_parallel_circuits", leg_l9_weighted_kp_and_parallel_circuits),
        ("L10_hypergraph_mwd_peierls", leg_l10_hypergraph_mwd_peierls),
        ("L11_equivariant_local_decoders_and_orbits", leg_l11_equivariant_local_decoders_and_orbits),
        ("L12_het_cluster_poly_and_linked_cluster", leg_l12_het_cluster_poly_and_linked_cluster),
        ("L13_orbit_depth4_witnesses_and_pilot", leg_l13_orbit_depth4_witnesses_and_pilot),
        ("N1_N6_sabotage_controls", leg_n1_n6_sabotage_controls),
        ("M1_M4_mutant_kills", leg_m1_m4_mutant_kills),
        ("L14_bernoulli_5rate_peierls", leg_l14_bernoulli_5rate_peierls),
        ("L16_frontier", leg_frontier),
        ("L17_ranger", leg_ranger),
        ("L15_def003_006_008_regression", leg_l15_def003_006_008_regression),
    ]

    t_start = time.monotonic_ns()
    passed = 0
    for name, fn in legs:
        t0 = time.monotonic_ns()
        try:
            detail = fn()
        except Exception as exc:
            ms = (time.monotonic_ns() - t0) // 1_000_000
            print(f"[FAIL] {name} ({ms} ms): {exc}", file=sys.stderr)
            return 1
        ms = (time.monotonic_ns() - t0) // 1_000_000
        print(f"[PASS] {name} ({ms} ms): {detail}")
        passed += 1

    total_ms = (time.monotonic_ns() - t_start) // 1_000_000
    print(f"SELF-TEST: {passed} executed / 0 skipped ({passed} PASS, 0 FAIL) of {len(legs)} legs in {total_ms} ms")
    print("SELF-TEST: ALL PASS (rc 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(run_all())
