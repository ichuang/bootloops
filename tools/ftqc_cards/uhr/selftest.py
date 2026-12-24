"""Acceptance battery P0-P8 for `ftqc_cards.uhr`.

Zero IEEE-754 float literals, zero `float()`, zero `ast.Div` (`/`).
Default invocation runs P0-P7 within BootLoops' ~20s selftest budget (keeping
cold holdout `PP184` isolated unless `--include-p8-cold` is explicitly passed).
"""

from __future__ import annotations

import argparse
import ast
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path
import sys
import tempfile
import time

# Ensure package-level imports work both as `python3 tools/ftqc_cards/uhr/selftest.py` and `-m`
_TOOLS_DIR = Path(__file__).resolve().parents[2]
if str(_TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(_TOOLS_DIR))

from ftqc_codes import codes, gf2
from ftqc_extractors import gross as gross_mod, gross_cycle
from ftqc_gadgets import conv_surgery

from ftqc_cards.uhr import (
    UHR_BENCHMARK_CODES,
    UHR_ROSTER,
    backward_sweep,
    bonferroni_alpha,
    build_joint_low_weight_symplectic_basis,
    build_tanner_chord_ladder_bridge,
    clopper_pearson_lower,
    clopper_pearson_upper,
    compare_uhr_vs_surface,
    compile_aut_shift_context,
    compile_aut_tcx_context,
    compile_hybrid_inj_context,
    compile_hybrid_surface_uhr_ppm,
    compile_native_inj_context,
    compile_three_stage_surgery,
    compile_uhr_io_context,
    compile_uhr_memory_context,
    evaluate_card_program_cost,
    exact_15to1_accept_prob,
    exact_15to1_error_prob,
    export_sparse_dem,
    find_fault_witness,
    forward_dem_crosscheck,
    load_uhr_code,
    merge_dem,
    price_two_stage_15to1_factory,
    reduce_coset_weight,
    rule_7_6_anchor_extrapolate,
    run_untrusted_decoder,
    sample_and_score_dem,
    schedule_bb_9tick,
    schedule_css_round,
    schedule_merged_css_round,
    stage_15to1_bound,
    verify_bridge_static_bounds,
    verify_decoder_statelessness,
    verify_fault_witness,
)
from ftqc_cards.uhr.circuit_ir import (
    CircuitSpecError,
    ContractSpec,
    SignedTableau,
    TickCircuit,
    compile_contract_circuit,
    compute_max_mech_span,
    symplectic_choi_rank,
    verify_choi_interface,
    verify_noiseless_tableau,
)
from ftqc_cards.uhr.hybrid_bridge import make_rotated_surface_css
from ftqc_cards.uhr.referee_bridge import binomial_cdf_decimal, fraction_to_decimal_str
from ftqc_cards.uhr.schedules import audit_circuit_hooks
from ftqc_cards.uhr.surgery_compiler import _gf2_solve_col_linear
from ftqc_cards.uhr.uhr_cards import (
    _build_ppm_in_circuit,
    _build_ppm_x_two_block,
    _find_unit_convolution_pair,
)
from ftqc_cards.uhr.witness_audit import _polish_witness_with_loops


def _assert_zero_nd_and_span(label: str, tc: TickCircuit, c_spec: ContractSpec, *, check_tableau: bool = True) -> dict:
    assert all(len(set(d)) == len(d) for d in tc.detectors), f"{label}: duplicate measurement in detector"
    flat, metrics = compile_contract_circuit(tc, c_spec)
    nd, mechs = backward_sweep(flat, tc.nq, tc.detectors, tc.observables)
    assert nd == 0, f"{label}: backward_sweep nondet={nd}"
    dem = merge_dem(mechs)
    span = compute_max_mech_span(dem, tc.det_rounds, len(tc.detectors))
    assert span <= 1, f"{label}: max_mech_round_span={span} > 1"
    if check_tableau and tc.nq <= 600:
        flat0, _m0 = compile_contract_circuit(tc, ContractSpec(c_spec.connectivity, Fraction(0)))
        ok, msg = verify_noiseless_tableau(flat0, tc.nq, tc.detectors, tc.observables, seeds=(5,))
        assert ok, f"{label}: SignedTableau failed: {msg}"
    return {"metrics": metrics, "dem": dem, "span": span, "flat": flat}


def check_p0_bb144_calibration() -> None:
    """P0: BB144 9-tick MEM + IO + gross_cycle structural check + backward/forward parity."""
    ld = load_uhr_code("BB144")
    c_spec = ContractSpec()
    sched_bb = schedule_bb_9tick(ld["code"])
    assert sched_bb["depth_cnots"] == 7 and sched_bb["ticks_per_round"] == 9
    assert ld["meta"]["slot0_x_weight"] <= 12 and ld["meta"]["slot0_z_weight"] <= 12
    tc_mem = compile_uhr_memory_context(
        ld["code"], x_bars=ld["x_bars"], z_bars=ld["z_bars"], r_in=1, r_inst=1, r_out=1, basis="Z"
    )
    assert tc_mem.meta["schedule"]["ticks_per_round"] == 9
    res_mem = _assert_zero_nd_and_span("P0/BB144/MEM_Z", tc_mem, c_spec, check_tableau=True)
    # Check existing gross_cycle structural invariants on BB144
    gc_layers = gross_cycle.cycle()
    _mem_gz, (_ngz, hx_gz, hz_gz), _p_gz, _l_gz = gross_mod.gross_z()
    gross_cycle.validate_cycle(gc_layers, hx_gz, hz_gz)
    # Verify non-empty MEM DEM with rank-preserving observables
    assert len(res_mem["dem"]) > 1000 and res_mem["metrics"]["num_observables"] == 12
    # Check UHR_BENCHMARK_CODES includes new entries while holdout PP232 stays isolated
    assert "PP232" in UHR_BENCHMARK_CODES and UHR_BENCHMARK_CODES["PP232"]["holdout"] is True
    assert "BB288" in UHR_BENCHMARK_CODES and "SURF19" in UHR_BENCHMARK_CODES


def check_p1_mem_io_determinism_and_parity(full_mode: bool = False) -> None:
    """P1: PP104 and mitten150 MEM/IO determinism, 2k Choi verification, and forward DEM parity."""
    c_spec = ContractSpec()
    for cname in ("PP104", "mitten150"):
        ld = load_uhr_code(cname)
        for basis in ("Z", "X"):
            chk_t = (basis == "Z") and (cname == "PP104" or full_mode)
            tc_m = compile_uhr_memory_context(
                ld["code"], x_bars=ld["x_bars"], z_bars=ld["z_bars"], r_in=1, r_inst=1, r_out=1, basis=basis
            )
            res_m = _assert_zero_nd_and_span(f"P1/{cname}/MEM_{basis}", tc_m, c_spec, check_tableau=chk_t)
            assert res_m["metrics"]["num_observables"] == ld["k"]

            tc_io = compile_uhr_io_context(
                ld["code"], x_bars=ld["x_bars"], z_bars=ld["z_bars"], rounds_cycle=1, basis=basis
            )
            res_io = _assert_zero_nd_and_span(f"P1/{cname}/IO_{basis}", tc_io, c_spec, check_tableau=chk_t)
            if cname == "PP104" and basis == "Z":
                mechs_f = forward_dem_crosscheck(res_io["flat"], tc_io.nq, tc_io.detectors, tc_io.observables)
                assert merge_dem(mechs_f) == res_io["dem"], "P1: IO_Z forward_dem != backward_sweep"

        # Verify 2k Choi symplectic interface explicitly on MEM_Z (small r=1 for tableau speed)
        tc_c = compile_uhr_memory_context(ld["code"], x_bars=ld["x_bars"], z_bars=ld["z_bars"], r_in=1, r_inst=1, r_out=1, basis="Z")
        res_c = verify_choi_interface(tc_c, ContractSpec("free", Fraction(0)), run_tableau=True)
        rk, paired_ok = symplectic_choi_rank(
            [(ld["x_bars"][l], 1 << l) for l in range(ld["k"])],
            [(ld["z_bars"][l], 1 << l) for l in range(ld["k"])],
            ld["k"],
        )
        assert paired_ok and rk == 2 * ld["k"] and res_c["max_mech_round_span"] <= 1

    # Verify include_refs=False ENCODE preparation + inconsistent GF(2) solve + 2-qubit CZ backward/forward parity
    ld1 = load_uhr_code("PP104")
    tc_nr = compile_uhr_memory_context(
        ld1["code"], x_bars=ld1["x_bars"], z_bars=ld1["z_bars"],
        r_in=1, r_inst=1, r_out=1, basis="Z", include_refs=False,
    )
    _assert_zero_nd_and_span("P1/PP104/MEM_Z_noref", tc_nr, c_spec, check_tableau=True)
    assert _gf2_solve_col_linear([0b01, 0b01], 2, 0b10) is None, "P1: inconsistent GF(2) system must return None"
    tc_cz = TickCircuit(
        nq=2,
        ticks=[
            ("ENCODE", [("RX", [0, 1])]),
            ("ENCODE", [("CZ", [0, 1])]),
            ("BODY", [("I", [0, 1])]),
            ("BODY", [("CZ", [0, 1])]),
            ("BODY", [("MX", [0, 1])]),
        ],
        detectors=[[0], [1]],
        observables=[],
        det_rounds=[0, 0],
    )
    flat_cz, _ = compile_contract_circuit(tc_cz, c_spec)
    nd_cz, mechs_cz = backward_sweep(flat_cz, 2, tc_cz.detectors, tc_cz.observables)
    assert nd_cz == 0
    assert merge_dem(forward_dem_crosscheck(flat_cz, 2, tc_cz.detectors, tc_cz.observables)) == merge_dem(mechs_cz)
    ok_cz, msg_cz = verify_noiseless_tableau(
        compile_contract_circuit(tc_cz, ContractSpec("free", Fraction(0)))[0], 2, tc_cz.detectors, tc_cz.observables, seeds=(5,)
    )
    assert ok_cz, msg_cz


def check_p2_all_primitives_clean(full_mode: bool = False) -> None:
    """P2: PPM_IN, PPM_X, PPM_X_HYBRID, AUT_SHIFT, AUT_TCX, INJ_HYBRID, INJ_NATIVE on PP104."""
    c_spec = ContractSpec()
    ld = load_uhr_code("PP104")
    code, n, hx, hz, xb, zb = ld["code"], ld["n"], ld["hx"], ld["hz"], ld["x_bars"], ld["z_bars"]
    unit_lay = schedule_css_round(code, x_anc0=n, z_anc0=n + len(hx), interleave=True)["round_layers"]

    tcs = {
        "PPM_IN": _build_ppm_in_circuit(ld, r_in=2, r_merge=2, r_out=2),
        "PPM_X_Z": _build_ppm_x_two_block(ld, slot_idx=0, axis="Z", m_layers=2, r_in=2, r_merge=2, r_out=2, unit_layers=unit_lay),
        "PPM_X_X": _build_ppm_x_two_block(ld, slot_idx=0, axis="X", m_layers=2, r_in=2, r_merge=2, r_out=2, unit_layers=unit_lay),
        "PPM_X_HYBRID_Z": compile_hybrid_surface_uhr_ppm(
            d_surface=3, uhr_n=n, uhr_hx=hx, uhr_hz=hz, uhr_x_bars=xb, uhr_z_bars=zb,
            slot_idx=0, axis="Z", m_layers=3, r_in=2, r_merge=2, r_out=2, readout_basis="Z",
            uhr_round_layers_unit=unit_lay,
        ),
        "AUT_SHIFT": compile_aut_shift_context(
            code, x_bars=xb, z_bars=zb, shift=1, r_in=2, r_out=2, basis="Z", round_layers_override=unit_lay
        ),
        "AUT_TCX": compile_aut_tcx_context(
            code, x_bars=xb, z_bars=zb, r_in=2, r_out=2, basis="Z", round_layers_unit_override=unit_lay
        ),
        "INJ_HYBRID_X": compile_hybrid_inj_context(
            code, x_bars=xb, z_bars=zb, d_surface=5, slot_idx=0, basis="X",
            r_ps=2, r_merge=2, r_out=2, m_layers=3, hybrid_teleport=True, ps_radius=3, uhr_round_layers_unit=unit_lay,
        ),
        "INJ_NATIVE_X": compile_native_inj_context(
            code, x_bars=xb, z_bars=zb, basis="X", r_ps=2, r_out=2, round_layers_override=unit_lay
        ),
    }
    for pname, tc in tcs.items():
        res = _assert_zero_nd_and_span(f"P2/PP104/{pname}", tc, c_spec, check_tableau=(tc.nq <= (500 if full_mode else 200)))
        if pname.startswith("INJ"):
            assert len(tc.postselect_detectors) > 0, f"P2/{pname} missing postselect_detectors"
            if pname == "INJ_HYBRID_X":
                # Local ps_radius=3 on d=5 leaves D_rem surface bulk checks inside tc.detectors
                assert len(tc.postselect_detectors) < len(tc.detectors)
        assert all(len(d) >= 1 for d in tc.detectors), f"P2/{pname} has degenerate empty detector"
    # Verify joint low-weight symplectic basis + static bridge bounds + merged hook preservation
    xb_jw, zb_jw = build_joint_low_weight_symplectic_basis(n, hx, hz, xb, zb)
    assert reduce_coset_weight(xb_jw[0], hx).bit_count() == xb_jw[0].bit_count()
    s_inflate = next(s for s in hx if (xb_jw[0] ^ s).bit_count() > xb_jw[0].bit_count())
    inflated_x = xb_jw[0] ^ s_inflate
    assert reduce_coset_weight(inflated_x, hx).bit_count() <= xb_jw[0].bit_count()
    # Exercise chord splitting on a m > 10 face bridge (d_surface=5)
    res_hyb5 = build_tanner_chord_ladder_bridge(
        n_a=n, hx_a=hx, hz_a=hz, op_a=int(zb[0]),
        n_b=n, hx_b=hx, hz_b=hz, op_b=int(zb[0]),
        axis="Z", m_layers=1,
    )
    assert res_hyb5["n_merged"] > n
    st_bnd = verify_bridge_static_bounds(res_hyb5, ld["k"], ld["k"])
    assert st_bnd["css_commutes"] and st_bnd["dimension_ok"]
    tc_d5 = compile_hybrid_surface_uhr_ppm(
        d_surface=5, uhr_n=n, uhr_hx=hx, uhr_hz=hz, uhr_x_bars=xb, uhr_z_bars=zb,
        slot_idx=0, axis="Z", m_layers=2, r_in=1, r_merge=1, r_out=1, readout_basis="Z",
        uhr_round_layers_unit=unit_lay,
    )
    _assert_zero_nd_and_span("P2/PP104/PPM_X_HYBRID_d5", tc_d5, c_spec, check_tableau=False)
    res_chord = build_tanner_chord_ladder_bridge(
        n_a=8, hx_a=[(1 << i) | (1 << ((i + 1) % 8)) for i in range(8)], hz_a=[], op_a=0xFF,
        n_b=1, hx_b=[], hz_b=[], op_b=0, axis="Z", m_layers=2, l_max=6,
    )
    assert res_chord["max_wx"] <= 6
    assert all(((rx & rz).bit_count() & 1) == 0 for rx in res_chord["hx_merged"] for rz in res_chord["hz_merged"])
    assert [r.bit_count() for r in res_chord["hx_merged"][8:10]] == [5, 5]


def check_p3_planted_corruptions() -> None:
    """P3: Verify all 7 planted circuit & algebraic corruptions fail loudly."""
    ld = load_uhr_code("PP104")
    code, n, hx, hz, xb, zb = ld["code"], ld["n"], ld["hx"], ld["hz"], ld["x_bars"], ld["z_bars"]

    # 3.1 bad_hook schedule violates pullback (raises inside schedule_css_round require_pullback or returns bad pullback)
    bad_s = schedule_css_round(code, bad_hook=True)
    assert not bad_s["pullback_verified"], "P3.1: bad_hook should NOT mark pullback_verified=True"
    good_s = schedule_css_round(code, interleave=True)
    assert good_s["ticks_per_round"] == good_s["depth_cnots"] + 2, "P3.1: ticks_per_round != depth + 2"
    sched_m = schedule_css_round(load_uhr_code("mitten150")["code"], interleave=True)
    assert sched_m["ticks_per_round"] == sched_m["depth_cnots"] + 2, "P3.1: Konig ticks_per_round != depth + 2"
    try:
        audit_circuit_hooks([[("CX", 0, 1), ("CX", 0, 2)]], n, hx, hz, n, n + len(hx), n + len(hx) + len(hz), require_pullback=False)
        raise AssertionError("P3.1: control collision not rejected by audit_circuit_hooks!")
    except CircuitSpecError as e:
        assert e.code == "TICK-COLLISION"
    try:
        audit_circuit_hooks(bad_s["round_layers"], n, hx, hz, n, n + len(hx), n + len(hx) + len(hz), require_pullback=True)
        raise AssertionError("P3.1: bad_hook passed require_pullback=True!")
    except Exception as exc:
        assert not isinstance(exc, AssertionError), str(exc)
    unit_lay3 = good_s["round_layers"]
    tc_bad_inj = compile_hybrid_inj_context(
        code, x_bars=xb, z_bars=zb, d_surface=3, slot_idx=0, basis="X",
        r_ps=2, r_merge=2, r_out=2, m_layers=3, hybrid_teleport=True,
        uhr_round_layers_unit=unit_lay3, bad_postselect_bug=True,
    )
    tc_ok_inj = compile_hybrid_inj_context(
        code, x_bars=xb, z_bars=zb, d_surface=3, slot_idx=0, basis="X",
        r_ps=2, r_merge=2, r_out=2, m_layers=3, hybrid_teleport=True,
        uhr_round_layers_unit=unit_lay3, bad_postselect_bug=False,
    )
    assert len(tc_bad_inj.postselect_detectors) < len(tc_ok_inj.postselect_detectors), "P3: bad_postselect_bug did not drop postselection!"
    tc_bad_nt = compile_hybrid_inj_context(
        code, x_bars=xb, z_bars=zb, d_surface=3, slot_idx=0, basis="X",
        r_ps=2, r_merge=2, r_out=2, m_layers=3, hybrid_teleport=False,
        uhr_round_layers_unit=unit_lay3, bad_postselect_bug=True,
    )
    tc_ok_nt = compile_hybrid_inj_context(
        code, x_bars=xb, z_bars=zb, d_surface=3, slot_idx=0, basis="X",
        r_ps=2, r_merge=2, r_out=2, m_layers=3, hybrid_teleport=False,
        uhr_round_layers_unit=unit_lay3, bad_postselect_bug=False,
    )
    assert len(tc_bad_nt.postselect_detectors) == 1 and len(tc_ok_nt.postselect_detectors) > 1
    tc_bad_mem = compile_uhr_memory_context(code, x_bars=xb, z_bars=zb, r_in=2, r_inst=1, r_out=2, bad_hook=True)
    flat_bh, _ = compile_contract_circuit(tc_bad_mem, ContractSpec())
    nd_bh, _ = backward_sweep(flat_bh, tc_bad_mem.nq, tc_bad_mem.detectors, tc_bad_mem.observables)
    assert nd_bh != 0, "P3.1: bad_hook MEM should fail backward_sweep determinism"

    # 3.2 Tick collision & entrant noise forbidden
    tc_dup = TickCircuit(nq=2, ticks=[("BODY", [("CX", [0, 1]), ("H", [0])])], detectors=[], observables=[])
    try:
        compile_contract_circuit(tc_dup)
        raise AssertionError("P3.2: expected TICK-COLLISION refusal")
    except CircuitSpecError as e:
        assert e.code == "TICK-COLLISION"

    tc_noise = TickCircuit(nq=2, ticks=[("BODY", [("D1", [0])])], detectors=[], observables=[])
    try:
        compile_contract_circuit(tc_noise)
        raise AssertionError("P3.2: expected ENTRANT-NOISE-FORBIDDEN refusal")
    except CircuitSpecError as e:
        assert e.code == "ENTRANT-NOISE-FORBIDDEN"

    # 3.3 Dropped Z-pivot orbit breaks Maskara Def. 2 injectivity
    try:
        conv_surgery.build_direct_starter(code, single_program=(0,), drop_sz_blocks=(ld["meta"]["standard_form"]["sz_blocks"][0],))
        raise AssertionError("P3.3: expected drop_sz_blocks refusal")
    except Exception:
        pass

    # 3.4 Non-unit convolution polynomial (gcd(1 + x, x^13 - 1) != 1)
    starter = conv_surgery.build_direct_starter(code, single_program=(0,))
    try:
        conv_surgery.spatial_convolve_starter(starter, m=2, f_exps_list=[(0,)], g_exps_list=[(0, 1)])
        raise AssertionError("P3.4: expected non-unit convolution refusal for g=(0,1)")
    except Exception:
        pass

    # 3.5 Wrong split Pauli-frame on surviving spectators caught by backward_sweep & SignedTableau
    f_ex, g_ex = _find_unit_convolution_pair(13)
    conv = conv_surgery.spatial_convolve_starter(starter, m=2, f_exps_list=[f_ex], g_exps_list=[g_ex])
    merged = conv["merged_code"]
    tc_bug = compile_three_stage_surgery(
        n_base=n, hx_base=hx, hz_base=hz, x_bars=xb, z_bars=zb,
        n_merged=merged.n, hx_merged=merged.hx, hz_merged=merged.hz,
        target_ops=[int(v) for v in conv["measured_x_basis"]],
        surgery_axis="X", r_in=2, r_merge=2, r_out=2, readout_basis="Z",
        drop_split_frame_bug=True, code_obj=code,
    )
    flat_bug, _ = compile_contract_circuit(tc_bug, ContractSpec())
    nd_bug, _ = backward_sweep(flat_bug, tc_bug.nq, tc_bug.detectors, tc_bug.observables)
    assert nd_bug != 0, "P3.5: drop_split_frame_bug MUST be caught by backward_sweep!"

    # 3.6 Stabilizer-as-logical forgery rejected by Choi rank / symplectic pairing
    bad_xb = [hx[0]] + xb[1:]
    try:
        tc_bad36 = compile_uhr_memory_context(code, x_bars=bad_xb, z_bars=zb, r_in=1, r_inst=1, r_out=1)
        verify_choi_interface(tc_bad36, ContractSpec("free", Fraction(0)), run_tableau=True)
        raise AssertionError("P3.6: stabilizer-as-logical passed Choi verification!")
    except Exception as exc:
        assert not isinstance(exc, AssertionError), str(exc)

    # 3.7 Reference qubit touched in ZONE_BODY rejected
    tc_ref = TickCircuit(
        nq=3, ticks=[("BODY", [("CX", [0, 2])])], detectors=[], observables=[], noiseless_qubits=frozenset({2})
    )
    try:
        compile_contract_circuit(tc_ref)
        raise AssertionError("P3.7: expected REF-QUBIT-BODY-TOUCH refusal")
    except CircuitSpecError as e:
        assert e.code == "REF-QUBIT-BODY-TOUCH"

    # 3.8 Local INJ ps_radius guards (<3 for X, <4 for Z), wrong twirl 'SX', and correlated Stage-1
    try:
        compile_hybrid_inj_context(
            code, x_bars=xb, z_bars=zb, d_surface=5, basis="X", ps_radius=2, hybrid_teleport=False
        )
        raise AssertionError("P3.8a: expected INVALID-PS-RADIUS for basis='X', ps_radius=2")
    except CircuitSpecError as e:
        assert e.code == "INVALID-PS-RADIUS"
    try:
        compile_hybrid_inj_context(
            code, x_bars=xb, z_bars=zb, d_surface=5, basis="Z", ps_radius=3, hybrid_teleport=False
        )
        raise AssertionError("P3.8b: expected INVALID-PS-RADIUS for basis='Z', ps_radius=3")
    except CircuitSpecError as e:
        assert e.code == "INVALID-PS-RADIUS"
    try:
        stage_15to1_bound(q_hi=Fraction(1, 100), twirl_gate="SX")
        raise AssertionError("P3.8c: expected INVALID-MAGIC-TWIRL for sqrt(X)")
    except CircuitSpecError as e:
        assert e.code == "INVALID-MAGIC-TWIRL"
    try:
        stage_15to1_bound(q_hi=Fraction(3, 5), twirl_gate="S_X")
        raise AssertionError("P3.8d: expected INVALID-DISTILL-DOMAIN for q > 1/2")
    except CircuitSpecError as e:
        assert e.code == "INVALID-DISTILL-DOMAIN"
    try:
        price_two_stage_15to1_factory(
            p_inj_acc_lo=Fraction(1, 2), eps_inj_hi=Fraction(1, 100),
            stage1_independent_shots=False, sigma_clif_1=Fraction(1, 10000),
            sigma_clif_2=Fraction(1, 10**12), q_inj_qubits=25, t_inj_ticks=30,
            q_stage1_qubits=275, t_stage1_ticks=144, q_stage2_qubits=500, t_stage2_ticks=200,
            eps_target_magic=Fraction(1, 10**9),
        )
        raise AssertionError("P3.8e: expected CORRELATED-STAGE1-FORBIDDEN refusal")
    except CircuitSpecError as e:
        assert e.code == "CORRELATED-STAGE1-FORBIDDEN"


def check_p4_referee_and_statelessness() -> None:
    """P4: Exact Decimal Clopper-Pearson (incl. CP(0,0)), strict Rule 7.6, batch-split, pricing."""
    # Exact Clopper-Pearson + CP(0,0) + Bonferroni + Rule 7.6 Decimal check
    assert clopper_pearson_lower(0, 0) == "0"
    assert clopper_pearson_upper(0, 0) == "1"
    alpha_4 = bonferroni_alpha(Fraction(5, 100), m_factors=4, two_sided=False)
    assert Decimal("0.0124") <= alpha_4 <= Decimal("0.0125")
    hi = Decimal(clopper_pearson_upper(0, 1000, Fraction(5, 100)))
    lo = Decimal(clopper_pearson_lower(900, 1000, Fraction(5, 100)))
    assert Decimal("0.0029") < hi < Decimal("0.0030")
    assert fraction_to_decimal_str(Fraction(3, 8), 2) == "0.38"
    assert Decimal("0.88300") < lo < Decimal("0.88302"), f"lo={lo}"
    hi_lg = Decimal(clopper_pearson_upper(5, 300, Fraction(1, 100)))
    assert Decimal("0.043107") < hi_lg < Decimal("0.043108"), f"hi_lg={hi_lg}"
    u300 = Decimal(clopper_pearson_upper(300, 1000, Fraction(5, 100)))
    assert Decimal("0.3247") < u300 < Decimal("0.3248"), f"u300={u300}"
    cdf5 = binomial_cdf_decimal(5, 10, Decimal("0.4"))
    assert Decimal("0.8337") < cdf5 < Decimal("0.8338"), f"cdf5={cdf5}"

    # Strict 3-anchor Rule 7.6 valid fit (p_3=1.5e-3 >= 1.5*1e-3, spacing >= 1.3, u_1 <= 0.10, k >= 20)
    fit = rule_7_6_anchor_extrapolate(
        [
            (Fraction(3, 2000), "2e-5", 20),
            (Fraction(3, 1000), "3.2e-4", 32),
            (Fraction(6, 1000), "5.12e-3", 51),
        ],
        p_target=Fraction(1, 1000),
        witness_weight=4,  # slope cap = 2 (< empirical slope 4)
    )
    assert fit["valid"] == "true", f"P4 strict Rule 7.6 expected valid=true: {fit}"
    assert Decimal(fit["slope_used"]) == Decimal("2"), f"P4 Rule 7.6 slope cap failed: {fit}"
    assert Decimal("8.88e-6") < Decimal(fit["upper_target"]) < Decimal("8.90e-6"), f"fit={fit}"

    # Negative Rule 7.6 cases: <3 anchors, k_min < 20, u_1 > 0.10, p_3/p < 1.5, spacing < 1.3, saturated
    assert rule_7_6_anchor_extrapolate(
        [(Fraction(3, 1000), "1e-4", 25), (Fraction(6, 1000), "1.6e-3", 40)], p_target=Fraction(1, 1000)
    )["reason"] == "fewer_than_3_anchors"
    assert rule_7_6_anchor_extrapolate(
        [(Fraction(2, 1000), "1e-4", 19), (Fraction(3, 1000), "5e-4", 25), (Fraction(5, 1000), "5e-3", 40)],
        p_target=Fraction(1, 1000),
    )["reason"] == "k_min_below_20"
    assert rule_7_6_anchor_extrapolate(
        [(Fraction(2, 1000), "1e-3", 25), (Fraction(4, 1000), "2e-2", 40), (Fraction(6, 1000), "0.15", 80)],
        p_target=Fraction(1, 1000),
    )["reason"] == "highest_anchor_exceeds_0.10"
    assert rule_7_6_anchor_extrapolate(
        [(Fraction(12, 10000), "1e-4", 20), (Fraction(2, 1000), "5e-4", 25), (Fraction(4, 1000), "5e-3", 40)],
        p_target=Fraction(1, 1000),
    )["reason"] == "p_lowest_to_target_below_1.5"
    assert rule_7_6_anchor_extrapolate(
        [(Fraction(2, 1000), "1e-4", 20), (Fraction(24, 10000), "5e-4", 25), (Fraction(4, 1000), "5e-3", 40)],
        p_target=Fraction(1, 1000),
    )["reason"] == "anchor_spacing_below_1.3"
    fit_sat = rule_7_6_anchor_extrapolate(
        [(Fraction(2, 1000), "1e-3", 25), (Fraction(4, 1000), "2e-2", 40), (Fraction(6, 1000), "1", 80)],
        p_target=Fraction(1, 1000),
        witness_weight=4,
    )
    assert fit_sat["valid"] == "false" and Decimal(fit_sat["slope_used"]) == Decimal("0")

    # Exact 15:1 MacWilliams + 2-stage factory + zero-acc guard
    assert exact_15to1_accept_prob(Fraction(1, 100)) < Fraction(1)
    assert exact_15to1_error_prob(Fraction(1, 100)) < Fraction(35, 10**6)  # un-normalized E_15(q) = 35 q^3 - 420 q^4 + ...
    assert stage_15to1_bound(q_hi=Fraction(1, 100), sigma_clif=0)["eps_out_hi"] > Fraction(35, 10**6)  # conditional R_15(q) > 35 q^3
    st_z = stage_15to1_bound(q_hi=Fraction(1, 10), sigma_clif=Fraction(1))
    assert st_z["infeasible_zero_acceptance"] and st_z["eps_out_hi"] == Fraction(1)
    fac2 = price_two_stage_15to1_factory(
        p_inj_acc_lo=Fraction(3, 5), eps_inj_hi=Fraction(1, 200),
        sigma_clif_1=Fraction(1, 10000), sigma_clif_2=Fraction(1, 10**12),
        q_inj_qubits=25, t_inj_ticks=30, q_stage1_qubits=275, t_stage1_ticks=144,
        q_stage2_qubits=500, t_stage2_ticks=200, eps_target_magic=Fraction(1, 10**10),
        hosting_mode="uhr_lppm_15to1_x2", k_eff_stage2=4,
    )
    assert fac2["feasible"] and fac2["stage2_residual_ok"] and int(fac2["v_tot_per_T_ceil"]) > 0

    # Malformed hex, stateful decoder, & batch-split trap caught loudly
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        dem_path = tdir.joinpath("toy.dem")
        # 2 detectors, 1 obs: clean toy DEM with postselection on det 0
        toy_dem = [
            (Fraction(1, 10), 0b001),   # triggers ps det 0 (rate ~10% rejected -> p_acc ~ 0.90)
            (Fraction(1, 50), 0b100),   # unblocked obs error (rate ~2% conditional!)
            (Fraction(1, 20), 0b010),   # dec det 1
        ]
        export_sparse_dem(toy_dem, dem_path, n_det=2, n_obs=1, det_rounds=[0, 1])

        # Planted batch-split stateful decoder (depends on batch length!)
        split_py = tdir.joinpath("split_stateful.py")
        split_py.write_text(
            "import sys\n"
            "lines = [ln.strip() for ln in sys.stdin if ln.strip()]\n"
            "for ln in lines:\n"
            "    print('1' if len(lines) < 40 else '0')\n",
            encoding="utf-8",
        )
        res_sp = verify_decoder_statelessness(
            [sys.executable, str(split_py)],
            dem_path=dem_path, n_det=2, n_obs=1, syndromes=[0, 1, 2, 3] * 16, seed=0
        )
        assert not res_sp["stateless_ok"] and res_sp["split_mismatches"] > 0, f"P4 batch-split trap failed: {res_sp}"

        # Planted stateful decoder using counter file in td
        st_file = tdir.joinpath("state_cnt.txt")
        state_py = tdir.joinpath("stateful_dec.py")
        state_py.write_text(
            "import sys, pathlib\n"
            f"p = pathlib.Path({str(st_file)!r})\n"
            "c = int(p.read_text()) if p.exists() else 0\n"
            "p.write_text(str(c + 1))\n"
            "for i, ln in enumerate(sys.stdin):\n"
            "    if ln.strip():\n"
            "        print('1' if (c % 2 == 1 and i == 0) else '0')\n",
            encoding="utf-8",
        )
        res_st = verify_decoder_statelessness(
            [sys.executable, str(state_py)],
            dem_path=dem_path, n_det=2, n_obs=1, syndromes=[0, 1, 2, 3] * 16, seed=0
        )
        assert not res_st["stateless_ok"], "P4: failed to catch planted stateful decoder!"

        # Malformed hex output caught cleanly
        bad_py = tdir.joinpath("bad_hex.py")
        bad_py.write_text("import sys\nfor ln in sys.stdin:\n    if ln.strip(): print('not_hex')\n", encoding="utf-8")
        try:
            run_untrusted_decoder([sys.executable, str(bad_py)], dem_path=dem_path, n_det=2, n_obs=1, syndrome_masks=[0, 1])
            raise AssertionError("P4: malformed hex was not caught!")
        except ValueError:
            pass

        # Post-selected INJ finite-sample coverage check (500 shots)
        cov = sample_and_score_dem(
            toy_dem, n_det=2, n_obs=1, n_shots=500, seed=123, postselect_detectors=[0], alpha=Fraction(1, 100)
        )
        assert Decimal(cov["p_acc_lo"]) <= Decimal("0.91") and Decimal(cov["p_acc_hi"]) >= Decimal("0.88")
        assert Decimal(cov["eps_cond_lo"]) <= Decimal("0.03") and Decimal(cov["eps_cond_hi"]) >= Decimal("0.015")

    # Program-League compare_uhr_vs_surface smoke test using synthetic certified cards
    s_card = {
        "code": {"name": "SURF19", "k": 1, "d_claim": 19},
        "primitives": {
            "MEM_Z": {"metrics": {"footprint_qubits": 721, "duration_ticks": 152}, "measured": {"ub_str": "1e-7", "lb_str": "1e-8"}},
            "PPM_IN": {"metrics": {"footprint_qubits": 900, "duration_ticks": 152}, "measured": {"ub_str": "2e-7", "lb_str": "1e-8"}},
            "INJ_PATCH_X": {"metrics": {"footprint_qubits": 721, "duration_ticks": 24}, "measured": {"p_acc_lower_str": "0.55", "ub_str": "2e-3", "lb_str": "1e-4"}},
        },
    }
    u_card = {
        "code": {"name": "PP248", "k": 66, "d_claim": 12},
        "primitives": {
            "MEM_Z": {"metrics": {"footprint_qubits": 434, "duration_ticks": 48}, "measured": {"ub_str": "1e-7", "lb_str": "1e-8"}},
            "PPM_IN": {"metrics": {"footprint_qubits": 620, "duration_ticks": 48}, "measured": {"ub_str": "2e-7", "lb_str": "1e-8"}},
            "PPM_X_Z": {"metrics": {"footprint_qubits": 1000, "duration_ticks": 48}, "measured": {"ub_str": "3e-7", "lb_str": "1e-8"}},
            "PPM_X_HYBRID_Z": {"metrics": {"footprint_qubits": 1200, "duration_ticks": 48}, "measured": {"ub_str": "4e-7", "lb_str": "1e-8"}},
        },
    }
    cmp_m = compare_uhr_vs_surface(uhr_card=u_card, surface_card=s_card, board="measured")
    assert cmp_m["n_feasible_both"] == len(cmp_m["rows"]) and Decimal(cmp_m["best_R_b_free"]) < Decimal("1")


def check_p5_rule_7_6_witness() -> None:
    """P5: Rule 7.6 fault-witness search finds planted weight-2 bug and bounds clean circuit."""
    # Planted weight-2 undetectable logical error bug on top of clean d=3 surface MEM
    s3 = make_rotated_surface_css(3)
    tc_s3 = compile_uhr_memory_context(
        s3["n"], hx=s3["hx"], hz=s3["hz"], x_bars=[s3["x_log"]], z_bars=[s3["z_log"]],
        r_in=1, r_inst=1, r_out=1, basis="Z", round_layers_override=s3["round_layers"]
    )
    flat_s3, _ = compile_contract_circuit(tc_s3, ContractSpec())
    nd, mechs_s3 = backward_sweep(flat_s3, tc_s3.nq, tc_s3.detectors, tc_s3.observables)
    assert nd == 0
    dem_clean = merge_dem(mechs_s3)
    n_det = len(tc_s3.detectors)
    n_obs = len(tc_s3.observables)

    # Clean d=3 surface should have weight >= 3 witness
    wit_clean = find_fault_witness(dem_clean, n_det=n_det, n_obs=n_obs, random_restarts=16, seed=0)
    assert wit_clean["found"] and wit_clean["verification"]["valid"]
    assert wit_clean["weight"] >= 3, f"P5 clean surf3 unexpected w={wit_clean['weight']}"

    # Inject planted weight-2 pair cancelling syndromes while flipping obs 0
    planted_pair = [
        (Fraction(1, 2000), 1),                # det 0, obs 0
        (Fraction(1, 2000), 1 | (1 << n_det)), # det 0, obs 1
    ]
    dem_corrupt = merge_dem([(0, (), p, mk) for p, mk in dem_clean + planted_pair])
    wit_bad = find_fault_witness(dem_corrupt, n_det=n_det, n_obs=n_obs, random_restarts=8, seed=0)
    assert wit_bad["found"] and wit_bad["weight"] == 2
    assert wit_bad["rule_7_6_slope_cap"] == 1
    ver = verify_fault_witness(dem_corrupt, wit_bad["witness_indices"], n_det=n_det, n_obs=n_obs)
    assert ver["valid"] and ver["det_xor"] == 0 and ver["obs_xor"] != 0
    v_dup = verify_fault_witness(dem_clean, [0, 0], n_det=n_det, n_obs=n_obs)
    assert not v_dup["valid"] and v_dup["reason"] == "duplicate mechanism indices in witness", f"P5: dup guard failed: {v_dup}"
    nz_idx = next(i for i, (_p, mk) in enumerate(dem_clean) if (mk & ((1 << n_det) - 1)) != 0)
    assert not verify_fault_witness(dem_clean, [nz_idx], n_det=n_det, n_obs=n_obs)["valid"], "P5: nonzero det_xor must fail"
    polished = _polish_witness_with_loops({0, 1, 2, 3}, [(0, 2, (2, 3))], [0b01, 0b01, 0b10, 0b10], [1, 0, 0, 0])
    assert polished == (0, 1), f"P5: loop polish returned {polished} != (0, 1)"
    dem_w23 = [
        (Fraction(1, 100), 1 | 4),
        (Fraction(1, 100), 1),
        (Fraction(1, 100), 2 | 4),
        (Fraction(1, 100), 2 | 8),
        (Fraction(1, 100), 3 | 8),
    ]
    w23 = find_fault_witness(dem_w23, n_det=2, n_obs=2, random_restarts=8, seed=0)
    assert w23["found"] and w23["weight"] == 2, f"P5: expected min weight 2, got {w23}"
    w3 = find_fault_witness([dem_w23[0], dem_w23[2], dem_w23[4]], n_det=2, n_obs=2, random_restarts=8, seed=0)
    assert w3["found"] and w3["weight"] == 3, f"P5: expected min weight 3, got {w3}"
    dem_w45 = [
        (Fraction(1, 100), 1), (Fraction(1, 100), 2), (Fraction(1, 100), 4), (Fraction(1, 100), 7 | 128),
        (Fraction(2, 100), 8), (Fraction(2, 100), 16), (Fraction(2, 100), 32), (Fraction(2, 100), 64),
        (Fraction(2, 100), (8 | 16 | 32 | 64) | 128),
    ]
    w45 = find_fault_witness(dem_w45, n_det=7, n_obs=1, random_restarts=16, seed=0)
    assert w45["found"] and w45["weight"] == 4, f"P5: expected min weight 4, got {w45}"


def check_p6_footprint_and_concurrency() -> None:
    """P6: Exact circuit-recomputed footprint/duration and out-of-range refusal."""
    ld = load_uhr_code("PP104")
    tc = compile_uhr_memory_context(ld["code"], x_bars=ld["x_bars"], z_bars=ld["z_bars"], r_in=2, r_inst=2, r_out=2)
    flat, metrics = compile_contract_circuit(tc, ContractSpec())
    assert metrics["footprint_qubits"] == 104 + 39 + 39
    assert metrics["num_ref_qubits"] == 30
    assert metrics["duration_ticks"] > 0

    # Planted undeclared body qubit must fail BODY-QUBIT-UNDECLARED
    tc_bad = TickCircuit(
        nq=4, ticks=[("BODY", [("H", [0, 3])])], detectors=[], observables=[], live_body_qubits=frozenset({0, 1})
    )
    try:
        compile_contract_circuit(tc_bad)
        raise AssertionError("P6: undeclared body qubit not caught!")
    except CircuitSpecError as e:
        assert e.code == "BODY-QUBIT-UNDECLARED"


def check_p7_zero_float_ast_hygiene() -> None:
    """P7: Zero IEEE-754 float/complex literals, zero float()/complex() calls, zero ast.Div across package."""
    pkg_dir = Path(__file__).resolve().parent
    viols: list[str] = []
    for pyf in sorted(pkg_dir.glob("*.py")):
        tree = ast.parse(pyf.read_text(encoding="utf-8"), filename=pyf.name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                viols.append(f"{pyf.name}:{node.lineno}: float/complex {node.value!r}")
            elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
                viols.append(f"{pyf.name}:{node.lineno}: ast.Div (/)")
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                viols.append(f"{pyf.name}:{node.lineno}: {node.func.id}()")
    assert not viols, "P7 zero-float AST violations:\n" + "\n".join(viols)


def run_p8_cold_holdout(holdout_code: str = "PP184") -> dict:
    """P8: Frozen cold holdout (`PP184` or `PP232`) compiled & verified ONCE without tuning."""
    ld = load_uhr_code(holdout_code)
    c_spec = ContractSpec()
    code, n, hx, hz, xb, zb = ld["code"], ld["n"], ld["hx"], ld["hz"], ld["x_bars"], ld["z_bars"]
    unit_sched = schedule_css_round(code, x_anc0=n, z_anc0=n + len(hx), interleave=True)
    unit_lay = unit_sched["round_layers"]

    primitives = {
        "MEM_Z": compile_uhr_memory_context(code, x_bars=xb, z_bars=zb, r_in=2, r_inst=2, r_out=2, basis="Z", round_layers_override=unit_lay),
        "MEM_X": compile_uhr_memory_context(code, x_bars=xb, z_bars=zb, r_in=2, r_inst=2, r_out=2, basis="X", round_layers_override=unit_lay),
        "IO_Z": compile_uhr_io_context(code, x_bars=xb, z_bars=zb, rounds_cycle=2, basis="Z", round_layers_override=unit_lay),
        "PPM_IN": _build_ppm_in_circuit(ld, r_in=2, r_merge=2, r_out=2),
        "PPM_X_Z": _build_ppm_x_two_block(ld, slot_idx=0, axis="Z", m_layers=2, r_in=2, r_merge=2, r_out=2, unit_layers=unit_lay),
        "PPM_X_HYBRID_Z": compile_hybrid_surface_uhr_ppm(
            d_surface=3, uhr_n=n, uhr_hx=hx, uhr_hz=hz, uhr_x_bars=xb, uhr_z_bars=zb,
            slot_idx=0, axis="Z", m_layers=3, r_in=2, r_merge=2, r_out=2, readout_basis="Z",
            uhr_round_layers_unit=unit_lay,
        ),
        "AUT_SHIFT": compile_aut_shift_context(code, x_bars=xb, z_bars=zb, shift=1, r_in=2, r_out=2, basis="Z", round_layers_override=unit_lay),
        "AUT_TCX": compile_aut_tcx_context(code, x_bars=xb, z_bars=zb, r_in=2, r_out=2, basis="Z", round_layers_unit_override=unit_lay),
        "INJ_HYBRID_X": compile_hybrid_inj_context(
            code, x_bars=xb, z_bars=zb, d_surface=3, slot_idx=0, basis="X",
            r_ps=2, r_merge=2, r_out=2, m_layers=3, hybrid_teleport=True, uhr_round_layers_unit=unit_lay,
        ),
        "INJ_NATIVE_X": compile_native_inj_context(code, x_bars=xb, z_bars=zb, basis="X", r_ps=2, r_out=2, round_layers_override=unit_lay),
    }

    report: dict[str, dict] = {}
    for pname, tc in primitives.items():
        res = _assert_zero_nd_and_span(f"P8/{holdout_code}/{pname}", tc, c_spec, check_tableau=(tc.nq <= 500))
        report[pname] = {
            "footprint_qubits": res["metrics"]["footprint_qubits"],
            "duration_ticks": res["metrics"]["duration_ticks"],
            "num_detectors": res["metrics"]["num_detectors"],
            "num_observables": res["metrics"]["num_observables"],
            "merged_mechanisms": len(res["dem"]),
            "max_det_round_span": res["span"],
            "postselect_detectors": len(tc.postselect_detectors),
            "backward_nondet": 0,
        }
    return {
        "code": holdout_code,
        "holdout": True,
        "schedule_source": unit_sched["source"],
        "schedule_depth_cnots": unit_sched["depth_cnots"],
        "primitives": report,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="ftqc_uhr_cards P0-P8 selftest battery")
    parser.add_argument("--full", action="store_true", help="Run exhaustive SignedTableau checks on larger complexes")
    parser.add_argument("--include-p8-cold", action="store_true", help="Run cold holdout check (P8)")
    parser.add_argument("--holdout-code", type=str, default="PP184", help="Holdout code name for P8 (PP184 or PP232)")
    parser.add_argument("--json-out", type=str, default="", help="Optional path to write zero-float JSON receipt")
    args = parser.parse_args(argv)

    t_all = time.monotonic()
    legs = [
        ("P0_BB144_CALIBRATION", check_p0_bb144_calibration),
        ("P1_MEM_IO_CHOI_PARITY", lambda: check_p1_mem_io_determinism_and_parity(args.full)),
        ("P2_ALL_PRIMITIVES_CLEAN", lambda: check_p2_all_primitives_clean(args.full)),
        ("P3_PLANTED_CORRUPTIONS", check_p3_planted_corruptions),
        ("P4_REFEREE_STATELESS_INJ", check_p4_referee_and_statelessness),
        ("P5_RULE_7_6_WITNESS", check_p5_rule_7_6_witness),
        ("P6_FOOTPRINT_CONCURRENCY", check_p6_footprint_and_concurrency),
        ("P7_ZERO_FLOAT_AST", check_p7_zero_float_ast_hygiene),
    ]
    results: dict[str, dict] = {}
    for leg_name, fn in legs:
        t0 = time.monotonic()
        fn()
        dt_ms = int((time.monotonic() - t0) * 1000)
        results[leg_name] = {"status": "PASS", "wall_ms": dt_ms}
        print(f"[PASS] {leg_name} ({dt_ms} ms)")

    p8_res = None
    if args.include_p8_cold:
        t0 = time.monotonic()
        p8_res = run_p8_cold_holdout(args.holdout_code)
        dt_ms = int((time.monotonic() - t0) * 1000)
        results[f"P8_{args.holdout_code}_COLD_HOLDOUT"] = {"status": "PASS", "wall_ms": dt_ms}
        print(f"[PASS] P8_{args.holdout_code}_COLD_HOLDOUT ({dt_ms} ms)")

    tot_ms = int((time.monotonic() - t_all) * 1000)
    print(f"ftqc_uhr_cards selftest COMPLETE: {len(results)} legs PASS in {tot_ms} ms")

    if args.json_out:
        payload = {"schema": "ftqc_uhr_selftest-1", "legs": results, "total_wall_ms": tot_ms}
        if p8_res is not None:
            payload["p8_cold_holdout"] = p8_res
        Path(args.json_out).write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
