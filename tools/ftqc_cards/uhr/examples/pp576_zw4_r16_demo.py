"""Worked example (PP4 T10): build a single-product PP576 Z_w4 surgery gadget
using `ftqc_cards.uhr.css_surgery` and verify footprint, check weights, schedule
Heisenberg parity, and Stim determinism. Zero IEEE-754 floats, zero `ast.Div`.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from ftqc_cards.uhr.competition_export import load_export_code
from ftqc_cards.uhr.css_surgery import (
    build_interleaved_surgery_stim,
    solve_interleaved_css_schedule,
    synthesize_zheng_v3,
    verify_single_round_schedule,
)


def main() -> int:
    import stim

    loaded = load_export_code("PP576", joint_low_weight_basis=True)
    code = loaded["code"]
    n = int(code.n)
    hx = [int(r) for r in code.hx]
    hz = [int(r) for r in code.hz]
    op = min((int(z) for z in loaded["z_bars"]), key=lambda m: m.bit_count())

    res = synthesize_zheng_v3(
        n, hx, hz, "Z", op, deg_cap=12, m_thick=2, max_anc_qubits=500, n_alg2_trials=64, seed=0
    )
    n_m = int(res["n_merged"])
    q_tot = n_m + len(res["hx_merged"]) + len(res["hz_merged"])
    print(f"PP576 Z op_wt={op.bit_count()} n_m={n_m} q_tot={q_tot} maxX={res['max_x_wt']} maxZ={res['max_z_wt']}")
    if q_tot > 2600:
        raise AssertionError(f"Exceeded 2600q budget: {q_tot}")

    # Small Steane end-to-end round schedule + Stim emission check
    sn = 7
    sh = [0b1010101, 0b0110011, 0b0001111]
    sop = 0b1110000
    sres = synthesize_zheng_v3(sn, sh, sh, "Z", sop, deg_cap=8, m_thick=2, n_alg2_trials=32, seed=0)
    bl, _ = solve_interleaved_css_schedule(sh, sh, sn, timeout_per_t_s=5)
    ml, tag = solve_interleaved_css_schedule(
        sres["hx_merged"], sres["hz_merged"], sres["n_merged"], fixed_layers=bl, timeout_per_t_s=5
    )
    vr = verify_single_round_schedule(sres["hx_merged"], sres["hz_merged"], sres["n_merged"], ml)
    txt, meta = build_interleaved_surgery_stim(
        n_base=sn, hx_base=sh, hz_base=sh,
        n_merged=sres["n_merged"], hx_merged=sres["hx_merged"], hz_merged=sres["hz_merged"],
        measured_axis="Z", measured_op=sop, surv_log_same=[], surv_flips_other=[],
        meas_basis="Z", base_layers=bl, merged_layers=ml,
        r_in=2, r_merge=3, r_out=2, p_str="0.001", p_idle_str="0.0001",
    )
    dem = stim.Circuit(txt).detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    print(f"Steane Z sched={tag} verified={vr['verified']} dur={meta['duration_ticks']}t obs={dem.num_observables}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
