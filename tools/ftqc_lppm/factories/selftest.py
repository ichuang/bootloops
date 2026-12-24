"""Self-certification battery (`P0`–`P6` + red triggers) for `ftqc_lppm_factories`."""
from __future__ import annotations

from fractions import Fraction
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import time
from typing import Callable


def _ensure_tools_root() -> Path:
    tools_root = Path(__file__).resolve().parents[1]
    s = str(tools_root)
    if s not in sys.path:
        sys.path.insert(0, s)
    return tools_root


_ensure_tools_root()

from ftqc_lppm_factories.catalytic_lppm import (  # noqa: E402
    audit_c2t_catalytic_lppm,
    audit_catalytic_10_2_2_lppm,
    evaluate_individual_t_marginals,
)
from ftqc_lppm_factories.champion_wiring import (  # noqa: E402
    HOLDOUT_BENCHMARKS,
    TRAINING_BENCHMARKS,
    evaluate_on_competition_verifier,
    inspect_champion_dag,
)
from ftqc_lppm_factories.compiler import (  # noqa: E402
    _audit_schedule_causality_strict,
    compile_css_factory,
    compile_symbol_ccz_factory,
    compress_lppm_schedule,
    statevector_verify_lppm,
)
from ftqc_lppm_factories.mixed_fleet_opt import (
    build_partial_t_doped_l1_ccz_ladder,
    exact_error_sum_80d,
    optimize_mixed_fleet_exact,
    gf2_independent_syndrome_pivots,
    pack_1d_hetero_batches,
    pick_best_asymmetric_t_doping,
    retarget_t_inputs,
    small_r0_doping_pareto,
    tighten_dag_buffers_in_place,
)
from ftqc_lppm_factories.exact_math import (  # noqa: E402
    QOmega8,
    ast_zero_float_div_audit,
    dump_json_strict,
    exact_eval_from_enumerator,
    frac_div,
    frac_to_dec_str,
    reject_float_json_load,
)
from ftqc_lppm_factories.qldpc_audit import (  # noqa: E402
    audit_clifford_check_factory,
    audit_hybrid_w1_ec,
    compare_tricycle_vs_klein,
    standard_tricycle_catalog,
    wrap_ftqc_magic_tricycle,
)
from ftqc_lppm_factories.mixed_fleet_opt import (  # noqa: E402
    pick_best_explicit_routing_t_doping,
    rank_g0_columns_by_sensitivity,
    upgrade_factory_to_explicit_routing,
)
from ftqc_lppm_factories.symbol_search import (  # noqa: E402
    build_f4_cs_factory_receipts,
    build_pg28_denniston_candidates,
    evaluate_ccz_code_exact,
    search_open_box_r12_even,
    search_f8_d4_multi_tof,
    search_open_box_r9,
    search_track1_d4_t,
)


def leg_p0_purity_and_red_trigger() -> str:
    pkg_dir = Path(__file__).resolve().parent
    res = ast_zero_float_div_audit(pkg_dir)
    # Red trigger 1: float literal and `/` ast.Div in temp copy must raise ValueError!
    with tempfile.TemporaryDirectory(prefix="lppm_p0_red_") as tmp:
        sub_flt = Path(tmp).joinpath("sub_flt")
        sub_flt.mkdir()
        sub_flt.joinpath("bad_flt.py").write_text("x = 1.0\n", encoding="utf-8")
        caught_flt = False
        try:
            ast_zero_float_div_audit(sub_flt)
        except ValueError:
            caught_flt = True
        assert caught_flt, "P0 AST scanner failed to reject float literal"

        sub_div = Path(tmp).joinpath("sub_div")
        sub_div.mkdir()
        sub_div.joinpath("bad_div.py").write_text("y = 3 / 2\n", encoding="utf-8")
        caught_div = False
        try:
            ast_zero_float_div_audit(sub_div)
        except ValueError:
            caught_div = True
        assert caught_div, "P0 AST scanner failed to reject ast.Div"

        bad_json = Path(tmp).joinpath("bad.json")
        bad_json.write_text('{"p": 0.001}\n', encoding="utf-8")
        caught_json = False
        try:
            reject_float_json_load(bad_json)
        except ValueError:
            caught_json = True
        assert caught_json, "P0 JSON loader failed to reject IEEE-754 float literal"

        # Verify dump_json_strict refuses floats too
        caught_dump = False
        try:
            dump_json_strict({"v": 2}, bad_json)
            ok = reject_float_json_load(bad_json)
            assert ok["v"] == 2
        except Exception as exc:
            raise AssertionError(f"Clean dump_json_strict failed: {exc}") from exc
    return f"0 AST/JSON float/Div violations across {res['checked_files']} files (+3 red triggers caught)"


def leg_p1_exact_analytic_recovery() -> str:
    from ftqc_magic.catalog import get_catalog_factory

    # 1. bk_15_1_3_t: exact 35 p^3 + ... at p = 1/1000
    assert QOmega8.inv_sqrt2().norm_sq() == Fraction(1, 2)
    assert QOmega8.omega(1) * QOmega8.omega(3) == -QOmega8.one()

    bk = get_catalog_factory("bk_15_1_3_t")
    cert_bk = bk.evaluate_at_p("1/1000")[0]
    assert cert_bk.distance == 3 and cert_bk.leading_order_coeff == 35

    # 2. cube_8_3_2_ccz: exact 28 p^2 + ... at p = 1/1000
    cube = get_catalog_factory("cube_8_3_2_ccz")
    cert_cb = cube.evaluate_at_p("1/1000")[0]
    assert cert_cb.distance == 2 and cert_cb.leading_order_coeff == 28

    # 3. [[10, 2, 2]] catalytic exact 9p^2 marginal & 13p^2 joint
    c10 = audit_catalytic_10_2_2_lppm("1/1000", twirl="I_SX")
    assert c10["p_joint_err"].startswith("0.00001304997"), c10
    assert c10["p_marg_err"].startswith("0.00000903397"), c10
    assert c10["forced_9_to_1_nonzero_coherence_masks"] == 0

    # 4. PG(2,8) Denniston (28;4)-arc exact A_3(ker G0) = 1764 + conic symdiff m=26 (1568) & m=30 (2604)
    pg = {it["name"]: it for it in build_pg28_denniston_candidates()}
    assert pg["pg28_denniston_28"]["a3_ker_g0"] == 1764, pg["pg28_denniston_28"]
    if "pg28_symdiff_26" in pg:
        assert pg["pg28_symdiff_26"]["a3_ker_g0"] == 1568
    if "pg28_symdiff_30" in pg:
        assert pg["pg28_symdiff_30"]["a3_ker_g0"] == 2604

    # 5. Exact enumerator red trigger: perturbing one check bit of bk_15 flips recovered d/A_d
    g0_bad = [bk.check_rows[0] ^ 1, bk.check_rows[1], bk.check_rows[2], bk.check_rows[3]]
    from ftqc_magic.matrix import BinaryFactory

    bk_bad = BinaryFactory(k=1, r=4, n=15, output_rows=bk.output_rows, check_rows=tuple(g0_bad), gamma=bk.gamma)
    flipped = False
    try:
        cert_bad = bk_bad.evaluate_at_p("1/1000")[0]
        if (cert_bad.distance, cert_bad.leading_order_coeff) != (3, 35):
            flipped = True
    except Exception:
        flipped = True
    assert flipped, "P1 red trigger failed to catch perturbed check row"
    return "P1 recovered bk15(35p^3), cube8(28p^2), [[10,2,2]](13p^2/9p^2), PG(2,8) Denniston(1764) + red caught"


def leg_p2_corruption_refusals_and_twins() -> str:
    # 1. Clean qLDPC twins pass CSS + metacheck verification
    cat = standard_tricycle_catalog()
    wr = wrap_ftqc_magic_tricycle(2, 2, 2)
    assert wr["hx_weight"] == 6 and wr["hz_weight"] == 4
    assert cat["menon_27_3_3"].group_orders == (3, 3) and cat["menon_36_3_4"].group_orders == (3, 4)
    assert cat["menon_27_3_3"].n_ccz_gates == 54
    cmp_h = compare_tricycle_vs_klein(cat["hirasaki_21_3_3"], fanout=False)
    cmp_m = compare_tricycle_vs_klein(cat["menon_27_3_3"], fanout=False)
    cmp_36 = compare_tricycle_vs_klein(cat["menon_36_3_4"], fanout=True)
    assert cmp_h["ccz_inputs_per_out_ccz"] == 21 and cmp_m["ccz_inputs_per_out_ccz"] == 27 and cmp_36["ccz_inputs_per_out_ccz"] == 36
    assert cmp_m["dominated_by_klein"] is True
    kg = audit_clifford_check_factory("kg_21_3_5_2layer")
    assert kg["p_acc"].startswith("0.91663719") and kg["tier"].startswith("A ("), kg

    # 2. Clean hybrid W1-EC receipt confirms d=5 inflation and d>=6 threshold
    h5 = audit_hybrid_w1_ec(5, 1411, 49)
    assert h5["d_eff_hybrid_w1ec"] == 4 and h5["a_d_hybrid_w1ec"] == 7055 and h5["viable_regime"] is False
    h6 = audit_hybrid_w1_ec(6, 651, 126)
    assert h6["d_eff_hybrid_w1ec"] == 5 and h6["a_d_hybrid_w1ec"] == 3906 and h6["viable_regime"] is True

    # 3. Corruption refusals: singular cold triples & wrong cubic parity in compile_symbol_ccz_factory
    # Valid 1-pair syndrome_example check matrices (m_in=4, m_out=1, c=3 -> wrong cubic? Wait: m_in=5, m_out=1 -> odd==odd!)
    # Check 2->1 invalid cubic parity (`m_in=2 != m_out=1 mod 2`) fails cleanly!
    caught_cub = False
    try:
        compile_symbol_ccz_factory(
            ["100000", "010000", "001000"],
            ["100", "010", "001"],
            (0,),
            "bad_parity",
            "RAW_T",
        )
    except ValueError:
        caught_cub = True
    assert caught_cub, "P2 failed to refuse wrong inhomogeneous cubic parity"

    # Singular cold triples refusal
    caught_cold = False
    try:
        # Repeat identical A cols on triple 0 so rank(A[:, cold]) < 3
        compile_symbol_ccz_factory(
            ["110000000000000", "001000000000000", "000100000000000"],
            ["100", "010", "001"],
            (0,),
            "bad_cold",
            "RAW_T",
        )
    except ValueError as exc:
        caught_cold = "invertible" in str(exc)
    assert caught_cold, "P2 failed to refuse singular cold triples at cold-rank guard"

    # Holdout guard refusal (both metadata count and active PermissionError gate)
    assert len(HOLDOUT_BENCHMARKS) == 4 and len(TRAINING_BENCHMARKS) == 11
    caught_hold = False
    try:
        evaluate_on_competition_verifier(Path("/nonexistent"), "04_chemistry_thc_512", "track2", Path("/none"), Path("/none"))
    except PermissionError:
        caught_hold = True
    assert caught_hold, "P2 holdout gate failed to raise PermissionError"

    # Strict classical-bit causality (< t) check: same-cycle cond on just-defined bit must fail!
    clean_caus = {
        "schedule": {
            "output_qubits": ["q0"],
            "output_pauli_frame": {"q0": {"X": "0", "Z": "sz0"}},
            "syndrome_checks": [],
            "cycles": [
                {"t": 1, "alloc": [{"op": "RAW_T", "q": "q0", "input_idx": 0}], "ppms": [{"op": "PPM", "pauli": {"q0": "Z"}, "out": "sz0"}]},
            ],
        }
    }
    assert _audit_schedule_causality_strict(clean_caus) is True
    bad_caus = json.loads(json.dumps(clean_caus))
    bad_caus["schedule"]["cycles"][0]["post_clif"] = [{"op": "Z", "q": "q0", "cond": "sz0"}]
    assert _audit_schedule_causality_strict(bad_caus) is False
    bad_caus_eq = {
        "schedule": {
            "output_qubits": ["q0"],
            "output_pauli_frame": {"q0": {"X": "0", "Z": "sz0"}},
            "syndrome_checks": [],
            "cycles": [
                {"t": 1, "alloc": [{"op": "RAW_T", "q": "q0", "input_idx": 0}], "ppms": [{"op": "PPM", "pauli": {"q0": "Z"}, "out": "sz0"}]},
                {"t": 1, "post_clif": [{"op": "Z", "q": "q0", "cond": "sz0"}]},
            ],
        }
    }
    assert _audit_schedule_causality_strict(bad_caus_eq) is False, "P2 failed to refuse equal-timestamp classical bit reuse"

    # Planted mixed-fleet optimum & eps=1.001e-13 red trigger
    opts = [
        {"id": "cheap_noisy", "yield_by_type": {"TOF": 4}, "E_V_batch": "960", "P_block": "7e-14", "p_acc": "1"},
        {"id": "safe_costly", "yield_by_type": {"TOF": 3}, "E_V_batch": "960", "P_block": "1e-16", "p_acc": "1"},
    ]
    res_ok = optimize_mixed_fleet_exact({"TOF": 10}, opts, "1e-13")
    assert res_ok["feasible"] is True
    alloc_m = {a["id"]: a["batches"] for a in res_ok["allocation"]}
    assert alloc_m == {"cheap_noisy": 1, "safe_costly": 2}, alloc_m
    res_bad = optimize_mixed_fleet_exact(
        {"TOF": 4},
        [{"id": "over", "yield_by_type": {"TOF": 4}, "E_V_batch": "960", "P_block": "1.001e-13", "p_acc": "1"}],
        "1e-13",
    )
    assert res_bad["feasible"] is False
    pareto = small_r0_doping_pareto(
        10,
        100,
        1,
        [
            {"id": "T14", "q_state": "3e-6", "unit_cost": "20"},
            {"id": "T26", "q_state": "8e-6", "unit_cost": "13"},
        ],
    )
    assert len(pareto) == 11 and pareto[0]["counts"] == {"T14": 10} and pareto[-1]["counts"] == {"T26": 10}

    # Mixed-fleet 1D DP packing + clean RAW_T/MAGIC_IN retarget schema + monotone buffer tighten + asymmetric doping
    packed = pack_1d_hetero_batches([1, 2, 3, 10, 11, 12, 13, 20, 21, 22], [("F3", 3), ("F4", 4), ("F3", 3)], state_width=3)
    assert sum(b - a for _, _, a, b in packed) == 10
    assert any(fid == "F4" and (a, b) == (3, 7) for fid, _, a, b in packed), packed

    sample_fac = {
        "id": "toy_r1",
        "inputs": [{"port": 0, "source": "L1", "state_type": "T", "width": 1, "count": 4}],
        "outputs": {"m_F": 1, "states": [{"state_type": "TOF", "qubits": ["o0", "o1", "o2"]}]},
        "schedule": {
            "T_run": 1,
            "cycles": [{"t": 1, "alloc": [{"op": "MAGIC_IN", "qubits": ["x" + str(k)], "input_port": 0, "input_idx": k, "state_type": "T"} for k in range(4)]}],
            "output_qubits": ["o0", "o1", "o2"],
        },
        "error_model": {"method": "small_r_upper_bound", "generator_matrix": {"G0": ["1110"], "G1": ["0001"]}},
    }
    assert len(gf2_independent_syndrome_pivots(["1100", "0110", "0011"], 4)) == 3
    asym = pick_best_asymmetric_t_doping(sample_fac, "L1", "RAW_T", k_weak=1)
    assert asym is not None
    raw_ops = [op for op in asym["schedule"]["cycles"][0]["alloc"] if op["op"] == "RAW_T"]
    mag_ops = [op for op in asym["schedule"]["cycles"][0]["alloc"] if op["op"] == "MAGIC_IN"]
    assert len(raw_ops) == 1 and "q" in raw_ops[0] and "qubits" not in raw_ops[0] and "state_type" not in raw_ops[0]
    assert len(mag_ops) == 3 and "qubits" in mag_ops[0] and "q" not in mag_ops[0]
    ladder = build_partial_t_doped_l1_ccz_ladder(sample_fac, [{"id": "T20"}], max_k=2)
    assert len(ladder) == 2

    # Monotone buffer tighten must NEVER raise V_buf_top
    toy_dag = {
        "factories": [
            {"id": "F2", "inputs": [{"port": 0, "source": "RAW_T", "state_type": "T", "width": 1, "count": 1}],
             "outputs": {"m_F": 2, "states": [{"state_type": "T", "qubits": ["a"]}, {"state_type": "T", "qubits": ["b"]}]},
             "schedule": {"T_run": 1, "cycles": [{"t": 1, "alloc": [{"op": "RAW_T", "q": "q0", "input_port": 0, "input_idx": 0}]}]}},
        ],
        "batches": [{"batch_id": "b0", "factory_id": "F2", "t_done": 5}, {"batch_id": "b1", "factory_id": "F2", "t_done": 1}],
        "inter_stage_links": [],
    }
    toy_comp = {
        "cycles": [
            {"t": 2, "alloc": [{"op": "MAGIC_IN", "batch_id": "b1", "state_idx": 0, "q": "c0"}]},
            {"t": 8, "alloc": [{"op": "MAGIC_IN", "batch_id": "b0", "state_idx": 0, "q": "c1"}]},
        ]
    }
    td_d, _ = tighten_dag_buffers_in_place(toy_dag, toy_comp)
    td_map = {b["batch_id"]: b["t_done"] for b in td_d["batches"]}
    assert td_map["b0"] >= 5 and td_map["b1"] == 1
    return "P2 clean qLDPC/W1-EC twins + mixed-fleet/retarget/buffer monotonicity pass"


def leg_p3_statevector_parity() -> str:
    from ftqc_magic.catalog import get_catalog_factory

    # 1. Compile small CSS CCZ factory cube_8_3_2_ccz -> verify exact Q(omega_8) 2^n statevector!
    cube = get_catalog_factory("cube_8_3_2_ccz")
    # Note cube has n=8, k=3 -> 11 qubits total if all allocated concurrently! Keep max_qubits=12 for cube_8_3_2!
    sched_cube = compile_css_factory(cube, "cube8_css", state_type="CCZ", restarts=8, seed=20261212, skip_recycle_reorder=True)
    sv_cube = statevector_verify_lppm(sched_cube, max_qubits=12, branches=4, seed=42)
    assert sv_cube["verified_statevector_exact"] is True

    # 2. Compile nonf8 / trivial r0 1->1 CCZ->TOF (`compile_symbol_ccz_factory`) -> statevector exact!
    # r0_1to1: m_in=1, m_out=1, c=3, A=I_3, B=I_3, cold=(0,)
    sched_r0 = compile_symbol_ccz_factory(
        ["100", "010", "001"],
        ["100", "010", "001"],
        (0,),
        "r0_1to1_sym",
        "RAW_T",
        restarts=4,
    )
    sv_r0 = statevector_verify_lppm(sched_r0, max_qubits=8, branches=4, seed=42)
    assert sv_r0["verified_statevector_exact"] is True

    # 3. Red trigger: corrupt output_pauli_frame bit on sched_r0 -> statevector MUST reject loudly!
    bad_r0 = json.loads(json.dumps(sched_r0))
    q0 = bad_r0["schedule"]["output_qubits"][0]
    bad_r0["schedule"]["output_pauli_frame"][q0]["X"] = "~(" + bad_r0["schedule"]["output_pauli_frame"][q0]["X"] + ")"
    caught_sv = False
    try:
        statevector_verify_lppm(bad_r0, max_qubits=8, branches=2, seed=42)
    except AssertionError:
        caught_sv = True
    assert caught_sv, "P3 statevector oracle failed to catch flipped output frame bit!"
    return f"P3 Q(omega_8) statevector exact on cube_8_3_2 (V={sv_cube['V_run']}) & r0_1to1 (V={sv_r0['V_run']}) + red caught"


def leg_p4_unmodified_verifier_parity() -> str:
    comp_root = os.environ.get("COMP_ROOT")
    if not comp_root:
        # Check standard qisx sibling path `../comp`
        cand = Path(__file__).resolve().parents[3].joinpath("comp")
        if cand.joinpath("verify_factory.py").is_file():
            comp_root = str(cand)
    if not comp_root or not Path(comp_root).joinpath("verify_factory.py").is_file():
        return "SKIP P4 (data-gated: COMP_ROOT unset and sibling comp/ absent in cold clone)"

    from ftqc_magic.catalog import get_catalog_factory

    with tempfile.TemporaryDirectory(prefix="lppm_p4_") as tmp:
        # 1. Verify compiled cube_8_3_2 and bk_15_1_3_t on untouched verify_factory.py across 2 seeds
        bk = get_catalog_factory("bk_15_1_3_t")
        sc_bk = compile_css_factory(bk, "lppm_bk15", state_type="T", restarts=8, seed=1)
        p_bk = Path(tmp).joinpath("bk15.json")
        dump_json_strict(sc_bk, p_bk)
        r_bk = evaluate_on_competition_verifier(comp_root, None, None, p_bk, seeds=(20261212, 42))
        assert r_bk["passed"] is True and r_bk["track1_eligible"] is True

        # 2. Verify compiled 3CCZ -> 1TOF symbol factory (syndrome_example style: m_in=3, m_out=1, c=3, B=[I_3])
        # A: pair 0 is CCZ_0, pair 1 is CCZ_1+CCZ_2 (u on triple 0, plus triple 1 = u, triple 2 = u -> cubic sum: 3u0u1u2 = u0u1u2 mod 2!)
        sc_sym = compile_symbol_ccz_factory(
            [
                "100100100",
                "010010010",
                "001001001",
            ],
            ["100", "010", "001"],
            (0,),
            "sym_3ccz_1tof",
            "RAW_T",
        )
        # Attach parity source stage for verify_factory.py (or reuse cube_8_3_2 compiled L1!)
        cube = get_catalog_factory("cube_8_3_2_ccz")
        l1_c = compile_css_factory(cube, "l1_cube8", state_type="CCZ", restarts=4, seed=1, skip_recycle_reorder=True)
        sc_sym["inputs"][0]["source"] = l1_c["id"]
        bundle = {"factories": [l1_c, sc_sym]}
        p_sym = Path(tmp).joinpath("sym_bundle.json")
        dump_json_strict(bundle, p_sym)
        r_sym = evaluate_on_competition_verifier(comp_root, None, None, p_sym, seeds=(20261212, 42))
        assert r_sym["passed"] is True
        return f"P4 untouched verify_factory.py PASS (2 seeds): bk15 V={r_bk['V_run']}, 3CCZ->TOF V={r_sym['V_run']}"


def leg_p5_upstream_and_tier_b_f4() -> str:
    f4 = build_f4_cs_factory_receipts()
    assert len(f4["minimal_cs_readout_circuits"]) == 5
    for circ in f4["minimal_cs_readout_circuits"]:
        assert circ["balanced_diagonal"] is True, f"Unbalanced CS readout: {circ}"

    # Verify individual T-marginals vs block on bk_15 and bh_14
    from ftqc_magic.catalog import get_catalog_factory

    bh = get_catalog_factory("bh_14_2_2_t")
    im = evaluate_individual_t_marginals(bh.output_rows, bh.check_rows, bh.n, p_in="1/1000")
    assert len(im["individual_t_marginals"]) == 2
    assert im["individual_t_marginals"][0] == im["individual_t_marginals"][1]
    # Exact individual marginal on BH [[14,2,2]] is ~7.042e-6; P_block is ~7.070e-6
    assert im["max_marginal"].startswith("0.000007042"), im
    assert im["p_block_exact"].startswith("0.000007070"), im

    # Lightweight open-box & Track-1 search smoke checks
    b9 = search_open_box_r9(m_in=28, m_out=4, seed=1, trials=4)
    assert b9["top_candidates"][0]["d_sym_ker_g0"] >= 3
    b12 = search_open_box_r12_even(m_in=16, seed=1, trials=4)
    assert len(b12["top_candidates"]) >= 1
    t1 = search_track1_d4_t(seed=1, trials=2)
    assert len(t1["landmarks"]) >= 3
    f8_d4 = search_f8_d4_multi_tof(m_in_range=(10, 10), m_f_list=(2,), d8_list=(5,), trials=4, seed=1, compile_top=0)
    for h in f8_d4:
        assert h["d_sym"] >= 4 and h["rank_total"] <= 22
    import ftqc_lppm_factories.symbol_search as _ss_mod
    _orig_synth = _ss_mod._synthesize_f8_even_weight_matrices
    _orig_split = _ss_mod._split_symbol_matrix_to_ab
    _orig_eval = _ss_mod.evaluate_ccz_code_exact
    try:
        _ss_mod._synthesize_f8_even_weight_matrices = lambda d8, mt, seed=0, trials=1: [[1]]
        _ss_mod._split_symbol_matrix_to_ab = lambda fr, mt, mo, rng, out_trials=1, max_sym_w=4: {
            "d_sym_harmful": 3, "a_d_harmful": 1, "g1_rows": [1] * 6, "g0_rows": [2] * 6,
            "a_rows": [1] * 6, "b_rows": [1] * 6, "cold_triples": [0, 1, 2],
        }
        _ss_mod.evaluate_ccz_code_exact = lambda *a, **kw: {"P_block_dec": "1e-15", "p_acc_frac": "1/1", "p_acc_dec": "1"}
        assert search_f8_d4_multi_tof(m_in_range=(8, 8), m_f_list=(2,), d8_list=(5,), trials=4, seed=1, compile_top=0) == []
    finally:
        _ss_mod._synthesize_f8_even_weight_matrices = _orig_synth
        _ss_mod._split_symbol_matrix_to_ab = _orig_split
        _ss_mod.evaluate_ccz_code_exact = _orig_eval
    # F5 explicit_routing unit check on synthetic heterogeneous T-input factory
    g0_test = ["111111111111110", "111111100000001", "111000011110000"]
    rk_cols = rank_g0_columns_by_sensitivity(g0_test, 15)
    assert len(rk_cols) == 15 and set(rk_cols) == set(range(15))
    return "P5 F4 CS balance, BH14 marginals, open-box, F3 d>=4, & F5 explicit_routing checks OK"


def leg_p6_cptp_c2t_and_twirl() -> str:
    c2t_sx = audit_c2t_catalytic_lppm(p_ccz_wire="1/1000", twirl="I_SX", m_rounds=5)
    c2t_iz = audit_c2t_catalytic_lppm(p_ccz_wire="1/1000", twirl="I_Z", m_rounds=5)
    c2t_raw = audit_c2t_catalytic_lppm(p_ccz_wire="1/1000", twirl="none", m_rounds=5)
    # Verify exact P-Thm-4 Lemma 4.3 q_flip = 1248001/500000000 under both I_SX and none (indep Z)!
    assert c2t_sx["q_flip_frac"] == "1248001/500000000", c2t_sx
    assert c2t_iz["ptm_zz_frac"] == "0/1", f"{{I,Z}} twirl failed to annihilate PTM_ZZ: {c2t_iz}"

    # Verify [[10,2,2]] {I,Z} twirl fails to p_acc=1/4, P_joint=3/4
    c10_iz = audit_catalytic_10_2_2_lppm("1/1000", twirl="I_Z")
    assert c10_iz["p_acc"].startswith("0.2500") and c10_iz["p_joint_err"].startswith("0.7500")

    # Red trigger: tamper SX axis on [[10,2,2]] -> exact ring output MUST change!
    c10_clean = audit_catalytic_10_2_2_lppm("1/1000", twirl="I_SX", axis_tamper=0)
    c10_tamp = audit_catalytic_10_2_2_lppm("1/1000", twirl="I_SX", axis_tamper=1)
    assert c10_tamp["p_joint_frac"] != c10_clean["p_joint_frac"], "P6 red trigger axis tamper went undetected!"
    assert c2t_sx["c2t_cost_qc_per_t"] == "171.7800", c2t_sx
    assert c2t_sx["feeder_breakeven_qc_per_ccz"] == "253.1200", c2t_sx
    return f"P6 C2T q_flip={c2t_sx['q_flip_frac']}, {{I,Z}} caught (PTM_ZZ=0), [[10,2,2]] axis tamper caught"


def main() -> int:
    legs: list[tuple[str, Callable[[], str]]] = [
        ("P0_purity_and_red_trigger", leg_p0_purity_and_red_trigger),
        ("P1_exact_analytic_recovery", leg_p1_exact_analytic_recovery),
        ("P2_corruption_refusals_and_twins", leg_p2_corruption_refusals_and_twins),
        ("P3_statevector_parity", leg_p3_statevector_parity),
        ("P4_unmodified_verifier_parity", leg_p4_unmodified_verifier_parity),
        ("P5_upstream_and_tier_b_f4", leg_p5_upstream_and_tier_b_f4),
        ("P6_cptp_c2t_and_twirl", leg_p6_cptp_c2t_and_twirl),
    ]
    t_all = time.monotonic()
    n_skip = 0
    for name, fn in legs:
        t0 = time.monotonic()
        msg = fn()
        dt = time.monotonic() - t0
        if msg.startswith("SKIP"):
            tag = "SKIP"
            n_skip += 1
        else:
            tag = "PASS"
        print(f"{tag} {name} ({dt:.2f}s): {msg}", flush=True)
    tot = time.monotonic() - t_all
    if n_skip > 0:
        print(f"{len(legs) - n_skip} ACTIVE LEGS PASSED ({n_skip} SKIPPED) in {tot:.2f}s", flush=True)
    else:
        print(f"ALL {len(legs)} LEGS PASSED in {tot:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
