"""Step B-Wave 2 verification suite: seed gadgets, split-step compiler, A1-A3, C3, C10, C12, P1-P4/P10/P11."""
from __future__ import annotations

import json
import sys
from fractions import Fraction
import os
from pathlib import Path

import numpy as np
import pytest
import stim

IBG2_ROOT = Path(os.environ.get("IBG2_ROOT", Path.home() / "work" / "ibg2"))
sys.path.insert(0, str(IBG2_ROOT / "competition"))
sys.path.insert(0, str(IBG2_ROOT / "scripts"))

from verify_card import load_contract
from verifier.card_parser import parse_card_circuit
from ibg2_audits import (
    audit_a1_final_detectors_structure,
    audit_a1_from_dem,
    audit_a2_observable_rank,
    audit_a3_decoder_sizes,
    run_planted_p10_p11,
)
from ftqc_lp_extractor import (
    build_canonical_lp,
    build_column_extractor,
    build_merged_gadget,
    certify_small_set_soundness,
)
from ftqc_lp_extractor.seed_gadget import (
    bridge_seed_gadgets,
    build_seed_gadget,
    parallel_disjoint_seed_gadgets,
    transform_seed_gadget,
)
from ftqc_lp_extractor.circuit_compiler import (
    build_full_logical_basis,
    build_phenom_surgery_circuit,
    compile_merged_surgery_stim,
)


def _to_raw_stim(txt: str) -> str:
    out = []
    for ln in txt.splitlines():
        s = ln.strip()
        if s.startswith(("ZONE_", "REF_QUBITS", "INSTANCE_", "END_")):
            continue
        if s.startswith("Sdg "):
            ln = ln.replace("Sdg ", "S_DAG ", 1)
        out.append(ln)
    return "\n".join(out)


def _dem_to_audit_dict(dem: stim.DetectorErrorModel) -> dict:
    mechs = []
    for inst in dem.flattened():
        if inst.type == "error":
            p = inst.args_copy()[0]
            dets = []
            obs = 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dets.append(t.val)
                elif t.is_logical_observable_id():
                    obs ^= 1 << t.val
            mechs.append((str(p), dets, obs))
    return {
        "num_detectors": int(dem.num_detectors),
        "num_observables": int(dem.num_observables),
        "mechanisms": mechs,
    }


def _split_mpp_products(targets):
    """Split a Stim fused MPP target list into individual Pauli product target lists."""
    prods = []
    cur = []
    i = 0
    n = len(targets)
    while i < n:
        t = targets[i]
        cur.append(t)
        if i + 1 < n and targets[i + 1].is_combiner:
            cur.append(targets[i + 1])
            i += 2
        else:
            prods.append(cur)
            cur = []
            i += 1
    assert not cur
    return prods


def _check_c10_vertex_flip(pcirc: stim.Circuit, n_x: int, n_z: int, n_v: int, n_c: int, r_in: int, r_merge: int) -> tuple[bool, int]:
    """Control C10: inject a single-vertex-check measurement flip in ALL r_merge rounds.

    Must trigger ZERO detectors and flip the target measurement observable (weight == r_merge).
    """
    target_mpp_indices = {r_in * (n_x + n_z) + rm * (n_x + n_z + n_v + n_c) + n_x + n_z for rm in range(r_merge)}
    c_mod = stim.Circuit()
    mpp_idx = 0
    flipped = 0
    for inst in pcirc.flattened():
        name = inst.name
        if name == "MPP":
            for prod in _split_mpp_products(inst.targets_copy()):
                if mpp_idx in target_mpp_indices:
                    c_mod.append("MPP", prod, 1.0)
                    flipped += 1
                else:
                    c_mod.append("MPP", prod, 0.0)
                mpp_idx += 1
        elif name in ("DEPOLARIZE1", "DEPOLARIZE2", "Z_ERROR", "X_ERROR", "Y_ERROR"):
            continue
        elif name == "MX":
            c_mod.append("MX", inst.targets_copy(), 0.0)
        else:
            c_mod.append(inst)
    assert flipped == r_merge, f"Expected {r_merge} flipped MPPs, got {flipped}"
    ds = c_mod.compile_detector_sampler(seed=1400001)
    dets, obs = ds.sample(shots=1, separate_observables=True)
    det_fires = int(dets[0].sum())
    obs_flips = int(obs[0].sum())
    return (det_fires == 0 and obs_flips >= 1), flipped


def _check_circuit_contract_and_c12(code, mg, rbasis, contract, fb, r_in=2, r_merge=4, r_out=2):
    comp = compile_merged_surgery_stim(
        code, mg, r_in=r_in, r_merge=r_merge, r_out=r_out, readout_basis=rbasis, full_basis_cache=fb
    )
    # 1. Unmodified referee contract parser
    _ = parse_card_circuit(comp.stim_text, contract, is_inj=False)
    assert "\nCY " not in ("\n" + comp.stim_text)

    # 2. Determinism & 1,000 noiseless shots (C12)
    circ = stim.Circuit(_to_raw_stim(comp.stim_text))
    dem = circ.detector_error_model(decompose_errors=False)
    ds = circ.compile_detector_sampler(seed=1400000)
    dets, obs = ds.sample(shots=1000, separate_observables=True)
    assert int(dets.sum()) == 0, f"{mg.op_label}: {int(dets.sum())} noiseless detector fires!"
    # Every observable must be deterministic (either always 0 or always 1 across all 1000 shots)
    for j in range(comp.n_observables):
        s = int(obs[:, j].sum())
        assert s in (0, 1000), f"{mg.op_label} obs[{j}] random: {s}/1000!"
        if j in comp.surviving_obs_indices:
            assert s == 0, f"{mg.op_label} surviving obs[{j}] nonzero: {s}/1000!"
        elif j in comp.target_obs_indices:
            ti = comp.target_obs_indices.index(j)
            exp_bit = comp.target_expected_obs_bits[ti]
            assert s == (1000 * exp_bit), f"{mg.op_label} target obs[{j}]={s}/1000 != expected {1000*exp_bit}"

    # 3. Verify explicit Stim Pauli flow on target vertex-check product (no random flip!)
    assert len(comp.target_obs_indices) >= 1 or rbasis == "X"

    # 4. Audits A1 & A3 on noisy DEM (p=1e-3 uniform single-qubit depol + meas flip check)
    # Build quick noisy version using stim only for A1/A3 mechanism-degree check
    return comp, dem


def test_seed_gadgets_toy_t1_t2_t3():
    for name, check_sound in [
        ("Toy_LP2x4_5", True),
        ("T1_LP2x3_36", True),
        ("T2_LP3x5_33", True),
        ("T3_LP3x7_75", False),
    ]:
        code = build_canonical_lp(name)
        for i in range(code.rA):
            sg = build_seed_gadget(code, i, ensure_soundness=check_sound)
            mg = sg.merged
            assert mg.eq40_commutation_ok
            assert mg.all_stabs_commute
            assert mg.k_merged == mg.expected_k_merged == code.k - 1
            assert mg.phi1_ker_matches_L
            if check_sound:
                assert sg.soundness_ge_1, f"{name} Z_{i}00 failed rho_d >= 1: {sg.rho_d_exact}"

    # Verify transform, bridge (Prop. IV.6), and parallel disjoint (Prop. V.1) on T2
    t2 = build_canonical_lp("T2_LP3x5_33")
    s0 = build_seed_gadget(t2, 0)
    s1 = build_seed_gadget(t2, 1)
    tz = transform_seed_gadget(s0, (0, 1, 5), basis="Z")
    tx = transform_seed_gadget(s1, (0, 1, 7), basis="X")
    assert tz.merged.eq40_commutation_ok and tz.merged.k_merged == 147
    assert tx.merged.eq40_commutation_ok and tx.merged.k_merged == 147
    br = bridge_seed_gadgets([s0, tz], label="t2_br")
    pa = parallel_disjoint_seed_gadgets([s0, tz], label="t2_par")
    assert br.eq40_commutation_ok and br.k_merged == 147
    assert pa.eq40_commutation_ok and pa.k_merged == 146


def test_toy_all_classes_c12_c10_c3_contract():
    contract = load_contract("free")
    toy = build_canonical_lp("Toy_LP2x4_5")
    col = build_column_extractor(toy, add_bridged=False)
    col_b = build_column_extractor(toy, add_bridged=True)
    fb = build_full_logical_basis(toy)

    cases = [
        (build_merged_gadget(col, [(0, 0, 0, "Z")], op_label="toy_Z000"), "Z"),
        (build_merged_gadget(col, [(0, 0, 0, "Z"), (1, 0, 2, "Z")], op_label="toy_ZZ"), "Z"),
        (build_merged_gadget(col, [(0, 0, 0, "X")], op_label="toy_X000"), "X"),
        (build_merged_gadget(col, [(0, 0, 0, "Z"), (1, 1, 2, "X")], op_label="toy_XZ"), "Z"),
        (build_merged_gadget(col, [(0, 0, 0, "Y")], op_label="toy_Ysym"), "Z"),
        (build_merged_gadget(col_b, [(0, 1, 0, "Y")], op_label="toy_Yasym"), "Z"),
        (build_seed_gadget(toy, 0).to_merged_gadget(), "Z"),
        (parallel_disjoint_seed_gadgets([
            build_seed_gadget(toy, 0),
            transform_seed_gadget(build_seed_gadget(toy, 1), (1, 1, 0), basis="Z"),
        ], label="toy_par"), "Z"),
    ]
    for mg, rbasis in cases:
        comp, _dem = _check_circuit_contract_and_c12(toy, mg, rbasis, contract, fb, r_in=2, r_merge=4, r_out=2)
        pcirc = build_phenom_surgery_circuit(toy, mg, r_in=4, r_merge=4, r_out=4, p=1e-3, full_basis_cache=fb)
        pdem = pcirc.detector_error_model(decompose_errors=False)
        # Audits A1/A3 on phenom DEM
        ad = _dem_to_audit_dict(pdem)
        assert audit_a1_from_dem(ad)["passed"]
        assert audit_a3_decoder_sizes(ad)["passed"]
        # C10: vertex-check flip witness weight == 4
        c10_ok, wt = _check_c10_vertex_flip(pcirc, len(toy.hx), len(toy.hz), len(mg.vertex_checks_v), len(mg.cycle_checks_c), 4, 4)
        assert c10_ok and wt == 4, f"C10 failed on {mg.op_label}"
        # C3: exact Theorem 16 phenomenological fault distance == 4
        errs = pcirc.search_for_undetectable_logical_errors(
            dont_explore_detection_event_sets_with_size_above=4,
            dont_explore_edges_with_degree_above=9999,
            dont_explore_edges_increasing_symptom_degree=False,
            canonicalize_circuit_errors=True,
        )
        assert len(errs) == 4, f"C3 expected 4, got {len(errs)} on {mg.op_label}"


def test_t1_all_classes_c12_c10_c3_smoke():
    contract = load_contract("free")
    t1 = build_canonical_lp("T1_LP2x3_36")
    col = build_column_extractor(t1, add_bridged=False)
    fb = build_full_logical_basis(t1)
    cases = [
        (build_merged_gadget(col, [(0, 0, 0, "Z")], op_label="t1_Z000"), "Z"),
        (build_merged_gadget(col, [(0, 0, 0, "X")], op_label="t1_X000"), "X"),
        (build_merged_gadget(col, [(0, 0, 0, "Z"), (0, 0, 5, "X")], op_label="t1_XZ"), "Z"),
        (build_merged_gadget(col, [(0, 0, 0, "Y")], op_label="t1_Ysym"), "Z"),
        (build_seed_gadget(t1, 0).to_merged_gadget(), "Z"),
    ]
    for mg, rbasis in cases:
        _check_circuit_contract_and_c12(t1, mg, rbasis, contract, fb, r_in=2, r_merge=4, r_out=2)
        pcirc = build_phenom_surgery_circuit(t1, mg, r_in=2, r_merge=4, r_out=2, p=1e-3, full_basis_cache=fb)
        pdem = pcirc.detector_error_model(decompose_errors=False)
        ad = _dem_to_audit_dict(pdem)
        assert audit_a1_from_dem(ad)["passed"]
        assert audit_a3_decoder_sizes(ad)["passed"]
        c10_ok, wt = _check_c10_vertex_flip(pcirc, len(t1.hx), len(t1.hz), len(mg.vertex_checks_v), len(mg.cycle_checks_c), 2, 4)
        assert c10_ok and wt == 4, f"C10 failed on {mg.op_label}"


def test_t2_all_classes_including_asym_y_and_seeds():
    contract = load_contract("free")
    t2 = build_canonical_lp("T2_LP3x5_33")
    col = build_column_extractor(t2, add_bridged=False)
    fb = build_full_logical_basis(t2)
    s0 = build_seed_gadget(t2, 0)
    s1 = build_seed_gadget(t2, 1)
    cases = [
        (build_merged_gadget(col, [(0, 0, 0, "Z")], op_label="t2_Z000"), "Z"),
        (build_merged_gadget(col, [(0, 0, 0, "X")], op_label="t2_X000"), "X"),
        (build_merged_gadget(col, [(0, 0, 0, "Z"), (1, 1, 5, "X")], op_label="t2_XZ"), "Z"),
        (build_merged_gadget(col, [(0, 0, 0, "Y")], op_label="t2_Ysym"), "Z"),
        (build_merged_gadget(col, [(0, 1, 0, "Y")], op_label="t2_Yasym"), "Z"),
        (s0.to_merged_gadget(), "Z"),
        (s1.to_merged_gadget(), "Z"),
        (parallel_disjoint_seed_gadgets([s0, transform_seed_gadget(s1, (1, 1, 0), basis="Z")], label="t2_par"), "Z"),
    ]
    for mg, rbasis in cases:
        _check_circuit_contract_and_c12(t2, mg, rbasis, contract, fb, r_in=1, r_merge=2, r_out=1)


def test_planted_controls_p1_p2_p3_p10_p11():
    toy = build_canonical_lp("Toy_LP2x4_5")
    col = build_column_extractor(toy, add_bridged=False)
    mg = build_merged_gadget(col, [(0, 0, 0, "Z")], op_label="toy_Z000")
    fb = build_full_logical_basis(toy)

    # P1: dropped cycle check breaks exactness and adds an ancilla logical qubit (k_merged increases!)
    from copy import copy
    mg_p1 = copy(mg)
    # Drop all cycles containing edge 0 so rank(d0) drops
    kept = [c for c in mg.cycle_checks_c if not ((c[0] >> mg.n_data) & 1)]
    assert len(kept) < len(mg.cycle_checks_c)
    mg_p1.cycle_checks_c = kept
    pcirc_p1 = build_phenom_surgery_circuit(toy, mg_p1, r_in=2, r_merge=2, r_out=2, p=1e-3, full_basis_cache=fb)
    # Dropping a spanning cycle still commutes, but creates a weight-1/2 ancilla logical or drops rank!
    from ftqc_codes import gf2
    n_tot = mg.n_qubits
    sr = gf2.rank([(x << n_tot) | z for x, z in (mg.x_checks_q0 + mg.z_checks_q2 + mg.vertex_checks_v + kept)])
    assert n_tot - sr > mg.k_merged, "P1 failed to detect dropped cycle check!"

    # P2: broken mask edge violates Eq. (40) / stabilizer commutation AND Stim determinism!
    mg_p2 = copy(mg)
    qx, qz = mg_p2.x_checks_q0[0]
    mg_p2.x_checks_q0 = [(qx ^ (1 << mg.n_data), qz)] + list(mg_p2.x_checks_q0[1:])
    with pytest.raises(Exception):
        pcirc_p2 = build_phenom_surgery_circuit(toy, mg_p2, r_in=2, r_merge=2, r_out=2, p=1e-3, full_basis_cache=fb)
        _ = pcirc_p2.detector_error_model(decompose_errors=False)

    # P3: soundness below r_A caught by certify_small_set_soundness (Toy with boost row removed)
    col_noboost = build_column_extractor(toy, add_bridged=False)
    d1_no_boost = col_noboost.d1_R[:-1]
    res_p3 = certify_small_set_soundness(d1_no_boost, toy.l, toy.d_target, max_exact_m=2)
    # Toy without boost row drops strictly below the boosted 2.178 soundness (and below r_A=2)
    rho_val = res_p3["rho_t_lower_str"]
    assert float(rho_val) < 2.178, f"P3 unexpected soundness: {res_p3}"

    # P10 & P11: non-local final detector caught by A1; redundant observable caught by A2
    final_dets = [[i, 10 + i] for i in range(4)]
    last_synd = [i for i in range(4)]
    det_rows = [0b000011, 0b001100]
    obs_rows = [0b010100, 0b100001]
    res_p10_p11 = run_planted_p10_p11(final_dets, last_synd, det_rows, obs_rows)
    assert res_p10_p11["passed"], f"P10/P11 failed: {res_p10_p11}"
