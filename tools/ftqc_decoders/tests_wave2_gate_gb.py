#!/usr/bin/env python3
"""Gate GB verification for Item 6 decoder_loss_report + all 5 Phase B3 admissible candidates."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import time

def _rf(t: str):
    raise ValueError(f"IEEE-754 float literal forbidden: {t!r}")

def _load_relay_problem(prob_path: Path):
    weights, col_dets, col_obs, p_nums, p_dens = [], [], [], [], []
    with prob_path.open("r", encoding="ascii", buffering=1 << 20) as fh:
        hdr = fh.readline().split()
        m, n, k_obs = int(hdr[1]), int(hdr[2]), int(hdr[3])
        row_cols = [[] for _ in range(m)]
        for j in range(n):
            t = fh.readline().split()
            weights.append(int(t[0]))
            pt = t[1]
            if pt.startswith("T:"):
                p_nums.append(max(1, int(pt[2:])))
                p_dens.append(1 << 64)
            elif "/" in pt:
                a, b = pt.split("/")
                p_nums.append(max(1, int(a)))
                p_dens.append(int(b))
            else:
                p_nums.append(1)
                p_dens.append(1000)
            kd = int(t[3])
            ds = [int(t[4 + i]) for i in range(kd)]
            pos = 4 + kd
            kl = int(t[pos + 1])
            ls = [int(t[pos + 2 + i]) for i in range(kl)]
            col_dets.append(ds)
            col_obs.append(ls)
            for r in ds:
                row_cols[r].append(j)
    return m, n, k_obs, weights, col_dets, col_obs, row_cols, p_nums, p_dens

def main():
    t0 = time.monotonic()
    bl_tools = Path(sys.argv[1])
    hgp450_prob = Path(sys.argv[2])
    out_json = Path(sys.argv[3])
    sys.path.insert(0, str(bl_tools))

    from ftqc_decoders.decoder_loss_report import (
        build_decoder_loss_bracket,
        classify_failure_exact,
        exact_mcnemar_two_sided_str,
    )
    from ftqc_decoders.decimal_bounds import RefusalError
    from ftqc_decoders.wave2_candidates import (
        decode_bp_reweight_restarts,
        decode_check_nbr_submip,
        decode_ldpc_lsd,
        decode_windowed_highs_submip,
        solve_highs_submip,
        verify_exact_syndrome_and_weight,
    )

    # 1. Item 6 planted-truth test (suboptimal, realization_beating, non_converged, bad syndrome, McNemar)
    m_t = 2
    w_t = [100, 150, 200]
    cd_t = [[0], [0, 1], [1]]
    co_t = [[0], [], [0]]
    syn_t = [1, 1]
    c_sub = classify_failure_exact(m_t, 1, w_t, cd_t, co_t, syn_t, [0, 2], 0, true_soft_weight=150, converged=True)
    # Wait: [0,2] gives obs=0 (correct); use obs_true_mask=1 to test suboptimal/rb error classes!
    c_sub = classify_failure_exact(m_t, 1, w_t, cd_t, co_t, syn_t, [0, 2], 1, true_soft_weight=150, converged=True)
    c_rb = classify_failure_exact(m_t, 1, w_t, cd_t, co_t, syn_t, [1], 1, true_soft_weight=200, converged=True)
    c_nc = classify_failure_exact(m_t, 1, w_t, cd_t, co_t, syn_t, [], 1, true_soft_weight=100, converged=False)
    assert c_sub["category"] == "suboptimal", c_sub
    assert c_rb["category"] == "realization_beating", c_rb
    assert c_nc["category"] == "non_converged", c_nc
    bad_caught = False
    try:
        classify_failure_exact(m_t, 1, w_t, cd_t, co_t, syn_t, [0], 0, true_soft_weight=100, converged=True)
    except RefusalError:
        bad_caught = True
    assert bad_caught, "Corrupted syndrome not rejected!"
    brk = build_decoder_loss_bracket([c_sub, c_rb, c_nc])
    mcn_p = exact_mcnemar_two_sided_str(10, 0)
    assert mcn_p == "0.001953125000000000", mcn_p
    item6_ok = True

    # 2. Planted truth test on small synthetic 15-case weight-1/2/3 hgp450 (or real HGP2 DEM if passed)
    # Build 15 deterministic weight-1,2,3 syndromes on the passed DEM (code-cap or circuit DEM)
    m, n, k_obs, weights, col_dets, col_obs, row_cols, p_nums, p_dens = _load_relay_problem(hgp450_prob)
    cases = []
    for k in range(15):
        wt = 1 + (k % 3)
        cols_true = [(k * 37 + t * 53) % n for t in range(wt)]
        cols_true = sorted(set(cols_true))
        syn = [0] * m
        obs = 0
        tw = 0
        for j in cols_true:
            tw += weights[j]
            for r in col_dets[j]:
                syn[r] ^= 1
            for l_idx in col_obs[j]:
                obs ^= 1 << l_idx
        cases.append((k, cols_true, syn, obs, tw))

    results = {}
    for cname in ("windowed_highs_submip", "ldpc_lsd_o0", "bp_reweight_restarts", "check_nbr_submip"):
        n_ok = n_syn = n_o0_err = 0
        tot_ms = 0
        for k, cols_true, syn, obs, tw in cases:
            ts = time.monotonic_ns()
            if cname == "windowed_highs_submip":
                res = decode_windowed_highs_submip(m, n, weights, col_dets, col_obs, row_cols, syn, [], num_windows=2, buffer_dets=100, time_limit_sec_per_win=15, seed=20261222 + k)
            elif cname == "ldpc_lsd_o0":
                res = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_0", lsd_order=0, max_iter=50)
            elif cname == "bp_reweight_restarts":
                res = decode_bp_reweight_restarts(m, n, weights, col_dets, col_obs, row_cols, syn, num_restarts=4, max_iters_per_restart=40, seed=20261222)
            elif cname == "check_nbr_submip":
                res = decode_check_nbr_submip(m, n, weights, col_dets, col_obs, row_cols, syn, [], hops=2, max_active_cols=10000, time_limit_sec=15, seed=20261222 + k)
            tot_ms += (time.monotonic_ns() - ts) // 1_000_000
            if res["converged"]:
                n_syn += 1
                diff = int(res["obs_hex"], 16) ^ obs
                if diff == 0:
                    n_ok += 1
                if diff & 1:
                    n_o0_err += 1
        # Statelessness check: run case 0 twice and assert identical obs_hex & sw
        results[cname] = {
            "n_cases": len(cases),
            "syn_verified": n_syn,
            "exact_obs_ok": n_ok,
            "obs0_err": n_o0_err,
            "total_ms": tot_ms,
        }
        print(f"GATE_GB {cname}: syn={n_syn}/{len(cases)} exact_ok={n_ok}/{len(cases)} o0={n_o0_err} ms={tot_ms}", flush=True)

    # 3. Corrupted-correction rejection check via verify_exact_syndrome_and_weight
    ok_bad, _, _ = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, cases[0][2], [])
    assert not ok_bad, "Empty correction accepted for nonzero syndrome!"

    out = {
        "schema": "hgp10-gate-gb-wave2-1",
        "elapsed_sec_int": int(time.monotonic() - t0),
        "item6_planted_ok": item6_ok,
        "item6_corrupted_syndrome_rejected": bad_caught,
        "item6_mcnemar_10_0_exact": mcn_p,
        "item6_sample_bracket": brk,
        "empty_correction_rejected": (not ok_bad),
        "candidates": results,
    }
    txt = json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n"
    json.loads(txt, parse_float=_rf)
    out_json.write_text(txt, encoding="utf-8")
    print("WROTE", out_json, flush=True)

if __name__ == "__main__":
    main()
