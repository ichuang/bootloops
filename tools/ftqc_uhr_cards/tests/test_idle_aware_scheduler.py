#!/usr/bin/env python3
"""Gate C-PA-HOOK verification & Phase A3 idle-aware schedule comparison (hgp450, hgp882, planted)."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import time

def _rf(t: str):
    raise ValueError(f"IEEE-754 float literal forbidden: {t!r}")

def _rows_to_bitmasks(mat) -> list[int]:
    out = []
    for row in mat:
        m = 0
        for idx, v in enumerate(row):
            if int(v) & 1:
                m |= 1 << idx
        out.append(m)
    return out

def _layers_to_stim_mem(n_data, hx, hz, x_anc0, z_anc0, layers, n_rounds: int, basis: str, p_str: str):
    import stim
    p = float(p_str)
    circ = stim.Circuit()
    data_q = list(range(n_data))
    x_anc = list(range(x_anc0, x_anc0 + len(hx)))
    z_anc = list(range(z_anc0, z_anc0 + len(hz)))
    all_q = data_q + x_anc + z_anc
    all_set = set(all_q)

    # Noiseless prep (paper/contract boundary matching HGP1)
    if basis.upper() == "Z":
        circ.append("R", data_q)
    else:
        circ.append("RX", data_q)
    circ.append("TICK")

    for r in range(n_rounds):
        circ.append("RX", x_anc)
        circ.append("R", z_anc)
        circ.append("DEPOLARIZE1", data_q, p)
        circ.append("TICK")
        for lay in layers:
            flat = []
            busy = set()
            for _op, c_q, t_q in lay:
                flat.extend((c_q, t_q))
                busy.add(c_q)
                busy.add(t_q)
            if flat:
                circ.append("CX", flat)
                circ.append("DEPOLARIZE2", flat, p)
            idle = sorted(all_set - busy)
            if idle:
                circ.append("DEPOLARIZE1", idle, p)
            circ.append("TICK")
        circ.append("MX", x_anc)
        circ.append("M", z_anc)
        circ.append("X_ERROR", z_anc, p)
        circ.append("Z_ERROR", x_anc, p)
        circ.append("DEPOLARIZE1", data_q, p)
        circ.append("TICK")
        nx, nz = len(x_anc), len(z_anc)
        if r == 0:
            if basis.upper() == "Z":
                for j in range(nz):
                    circ.append("DETECTOR", [stim.target_rec(-(nz - j))], (j, 0, r))
            else:
                for i in range(nx):
                    circ.append("DETECTOR", [stim.target_rec(-(nx + nz - i))], (i, 0, r))
        else:
            stride = nx + nz
            for i in range(nx):
                circ.append("DETECTOR", [stim.target_rec(-(stride - i)), stim.target_rec(-(2 * stride - i))], (i, 0, r))
            for j in range(nz):
                circ.append("DETECTOR", [stim.target_rec(-(nz - j)), stim.target_rec(-(stride + nz - j))], (j, 1, r))
    if basis.upper() == "Z":
        circ.append("M", data_q)
        for j, row in enumerate(hz):
            tgts = [stim.target_rec(-(n_data + len(z_anc) - j))]
            q = row
            while q:
                lsb = q & -q
                tgts.append(stim.target_rec(-(n_data - (lsb.bit_length() - 1))))
                q ^= lsb
            circ.append("DETECTOR", tgts, (j, 2, n_rounds))
    else:
        circ.append("MX", data_q)
        for i, row in enumerate(hx):
            tgts = [stim.target_rec(-(n_data + len(x_anc) + len(z_anc) - i))]
            q = row
            while q:
                lsb = q & -q
                tgts.append(stim.target_rec(-(n_data - (lsb.bit_length() - 1))))
                q ^= lsb
            circ.append("DETECTOR", tgts, (i, 2, n_rounds))
    return circ

def main():
    t0 = time.monotonic()
    bl_tools = Path(sys.argv[1])
    out_json = Path(sys.argv[2])
    out_dir = Path(sys.argv[3])
    out_dir.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(bl_tools))

    from ftqc_uhr_cards.idle_aware_scheduler import (
        check_planted_commutation_defect,
        count_idle_locations_per_round,
        optimize_css_schedule_idle_aware,
    )
    from ftqc_uhr_cards.schedules import audit_circuit_hooks
    from season0_hgp1_rebuild_and_reproduce_2026_12_20.codes import build_cyclic_hgp

    # 1. Small planted Steane [[7,1,3]] test with exact HiGHS MILP pack
    steane_hx = [0b1111000, 0b0110110, 0b1010101]
    steane_hz = [0b1111000, 0b0110110, 0b1010101]
    st_res = optimize_css_schedule_idle_aware(7, steane_hx, steane_hz, 7, 10, use_milp_refinement=True, milp_time_limit_sec=15)
    st_mut_ok = check_planted_commutation_defect(st_res["selected_layers"], 7, steane_hx, steane_hz, 7, 10)
    assert st_mut_ok, "Planted commutation defect not caught on Steane!"

    # 2. HGP450 and HGP882 full schedule comparison + zero-noise Stim determinism
    reports = {}
    for code_key in ("hgp450", "hgp882"):
        c = build_cyclic_hgp(code_key)
        hx = [int(x) for x in c.hx]
        hz = [int(x) for x in c.hz]
        n_d = int(c.n_data)
        x0 = n_d
        z0 = n_d + len(hx)
        from ftqc_uhr_cards.idle_aware_scheduler import build_hgp_3phase_9tick_layers
        hgp_9t = build_hgp_3phase_9tick_layers(n_d, int(c.n_c) * int(c.n_c), hx, hz, x0, z0)
        res = optimize_css_schedule_idle_aware(
            n_d, hx, hz, x0, z0,
            baseline_layers=hgp_9t,
            use_milp_refinement=False,
            seed=20261222,
        )
        mut_ok = check_planted_commutation_defect(res["selected_layers"], n_d, hx, hz, x0, z0)
        assert mut_ok, f"Planted defect not caught on {code_key}!"

        # Zero-noise determinism via Stim (10 rounds, Z and X)
        det_ok = {}
        for bas in ("Z", "X"):
            c0 = _layers_to_stim_mem(n_d, hx, hz, x0, z0, res["selected_layers"], 10, bas, "0")
            d0, o0 = c0.compile_detector_sampler().sample(shots=16, separate_observables=True)
            det_ok[bas] = bool((not d0.any()) and (not o0.any()))
            assert det_ok[bas], f"Zero-noise determinism failed for {code_key} {bas}!"
            c_noisy = _layers_to_stim_mem(n_d, hx, hz, x0, z0, res["selected_layers"], 10, bas, "0.001")
            # Confirm DEM compiles without gauge detectors
            _ = c_noisy.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)
            if code_key == "hgp882":
                (out_dir / f"a3_hgp882_mem_{bas.lower()}_r10.stim").write_text(str(c_noisy), encoding="utf-8")

        # Also compare against HGP3 PR57's 14-tick/round interleaved baseline tick count
        hgp3_ticks = 11 if code_key == "hgp450" else 14
        n_live = n_d + len(hx) + len(hz)
        n_cnots = res["selected_idle"]["n_cnots"]
        hgp3_idle_est = hgp3_ticks * n_live - 2 * n_cnots
        # Also compare against HGP1's reported 9 CNOT ticks (11 total ticks/round)!
        sel_idle = res["selected_idle"]
        reports[code_key] = {
            "n_data": n_d, "nx": len(hx), "nz": len(hz), "n_live": n_live,
            "selected_name": res["selected_name"],
            "selected_idle": sel_idle,
            "selected_hooks": res["selected_hooks"],
            "planted_commutation_defect_caught": mut_ok,
            "zero_noise_determinism": det_ok,
            "vs_hgp3_interleaved_ref": {
                "hgp3_ticks_per_round": hgp3_ticks,
                "hgp3_idle_all_live_per_round": hgp3_idle_est,
                "a3_cnot_layers": sel_idle["n_cnot_layers"],
                "a3_total_ticks_per_round_incl_prep_meas": sel_idle["n_cnot_layers"] + 2,
                "a3_idle_all_live_per_round": sel_idle["total_idle_all_live_ticks"],
            },
            "candidates": res["candidates"],
        }
        print(f"A3 {code_key}: sel={res['selected_name']} cnot_layers={sel_idle['n_cnot_layers']} idle={sel_idle['total_idle_all_live_ticks']} (hgp3_ref_ticks={hgp3_ticks}) mut={mut_ok} det={det_ok}", flush=True)

    out = {
        "schema": "hgp10-a3-schedule-comparison-1",
        "elapsed_sec_int": int(time.monotonic() - t0),
        "steane_milp_planted": {
            "selected_name": st_res["selected_name"],
            "selected_idle": st_res["selected_idle"],
            "candidates": st_res["candidates"],
            "planted_defect_caught": st_mut_ok,
        },
        "hgp_codes": reports,
    }
    txt = json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n"
    json.loads(txt, parse_float=_rf)
    out_json.write_text(txt, encoding="utf-8")
    print("WROTE", out_json, flush=True)

if __name__ == "__main__":
    main()
