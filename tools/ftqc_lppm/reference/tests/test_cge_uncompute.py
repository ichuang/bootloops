"""Verification battery for Cubic Ghost Exorcism (P0-P4, P7, P8 + LPPM_COMP track2/track1)."""
from __future__ import annotations

import math
import os
import random
import sys
from decimal import Decimal
from pathlib import Path

from ftqc_lppm.reference import cge_uncompute as cge
from ftqc_lppm.reference.dag import load_json_exact
from ftqc_lppm.reference.sim import Sim, fidelity_up_to_phase


def _oracle_cmodadd(n: int, P: int, x: int) -> int:
    mask = (1 << n) - 1
    a = x & mask
    b = (x >> n) & mask
    c = (x >> (2 * n)) & 1
    if a >= P or b >= P:
        return x
    return a | (((b + c * a) % P) << n) | (c << (2 * n))


def _check_sim(
    n: int,
    P: int,
    *,
    ctrl_mode: str = "linshift",
    omit_ctrl_fixup: bool = False,
    corrupt_ccz: bool = False,
    ch2_mode: str = "legal_early_free",
    compress_ch1: bool = True,
    trials: int = 2,
) -> float:
    comp, io_spec, _ = cge.build_small_cmodadd_cge(
        n, P,
        ctrl_mode=ctrl_mode,
        omit_ctrl_fixup=omit_ctrl_fixup,
        corrupt_ccz=corrupt_ccz,
        ch2_mode=ch2_mode,
        compress_ch1=compress_ch1,
    )
    names = io_spec["A"] + io_spec["B"] + io_spec["CTRL"]
    rng = random.Random(1000 + 17 * n + P)
    valid = [a | (b << n) | (c << (2 * n)) for c in range(2) for a in range(P) for b in range(P)]
    min_fid = float(1)
    for tr in range(trials):
        chosen = valid if n == 4 else rng.sample(valid, min(16, len(valid)))
        if tr == 0:
            amp = float(1) / math.sqrt(len(chosen))
            psi0 = {idx: amp for idx in chosen}
        else:
            raw = {idx: complex(rng.gauss(0, 1), rng.gauss(0, 1)) for idx in chosen}
            norm = math.sqrt(sum(abs(z) ** 2 for z in raw.values()))
            psi0 = {idx: z / norm for idx, z in raw.items()}
        target = {_oracle_cmodadd(n, P, idx): val for idx, val in psi0.items()}
        sim = Sim(random.Random(tr + 42))
        sim.set_io_state(names, psi0)
        sim.run(comp)
        fid = fidelity_up_to_phase(sim.io_state(names), target)
        if fid < min_fid:
            min_fid = fid
    return min_fid


def _test_p0_algebra() -> None:
    assert cge.verify_carry_factorization(5) == {2: 32, 3: 128, 4: 512, 5: 2048}
    cr = cge.verify_constant_runs(5)
    want = {2: 8, 3: 16, 4: 32, 5: 64}
    assert cr["zero"] == want and cr["one"] == want
    assert cge.verify_linear_shift_carry() == 64


def _test_p1_p2_p7_positive_and_p3_p4_negative() -> None:
    tol = float(Decimal("1") - Decimal("1e-12"))
    neg_ceil = float(Decimal("0.9"))

    assert _check_sim(4, 9, ctrl_mode="linshift", ch2_mode="legal_early_free", trials=3) > tol
    assert _check_sim(4, 13, ctrl_mode="linshift", ch2_mode="none", trials=3) > tol
    assert _check_sim(4, 9, ctrl_mode="ctrl_in_maj", ch2_mode="legal_early_free", trials=3) > tol
    assert _check_sim(6, 45, ctrl_mode="linshift", ch2_mode="legal_early_free", trials=1) > tol
    assert _check_sim(6, 53, ctrl_mode="linshift", ch2_mode="legal_early_free", trials=1) > tol

    # n=8 structural build check (statevector too large for direct sim.py; verify_p0_p4 + qrom cover functional)
    comp8, io8, meta8 = cge.build_small_cmodadd_cge(8, 193, ctrl_mode="linshift", ch2_mode="legal_early_free")
    assert comp8["T_comp"] > 0 and len(io8["A"]) == 8 and meta8["carries_ch1"] > 0

    # Negative controls P3 & P4 must fail cleanly
    assert _check_sim(4, 9, ctrl_mode="linshift", corrupt_ccz=True, trials=1) < neg_ceil
    assert _check_sim(4, 9, ctrl_mode="ctrl_in_maj", omit_ctrl_fixup=True, trials=1) < neg_ceil
    assert _check_sim(4, 9, ctrl_mode="linshift", ch2_mode="illegal_before_writeback", trials=1) < neg_ceil


def _test_p8_synthetic_reconcile() -> None:
    # Minimal deterministic schedule + 1-batch DAG for offline zero-float P8 check
    comp = {
        "T_comp": 3,
        "final_pauli_frame": {"a0": {"Z": "0"}},
        "cycles": [
            {"t": 1, "alloc": [{"op": "MAGIC_IN", "qubits": ["t0", "t1", "t2"], "batch_id": "b0", "state_idx": 0}]},
            {"t": 2, "alloc": []},
            {"t": 3, "meas": [{"q": "t0"}, {"q": "t1"}, {"q": "t2"}]},
        ],
    }
    dag = {
        "p_raw": "0.001",
        "target_epsilon": "1e-13",
        "factories": [{
            "id": "F0",
            "inputs": [{"source": "RAW_T", "count": 4, "width": 1}],
            "outputs": {"m_F": 1, "states": [{"state_type": "TOF"}]},
            "error_model": {"d_Z": 2},
            "schedule": {
                "T_run": 2,
                "cycles": [
                    {"t": 1, "alloc": [{"op": "RAW_T", "q": "q0"}, {"op": "RAW_T", "q": "q1"}]},
                    {"t": 2, "alloc": [], "meas": [{"q": "q0"}]},
                ],
            },
        }],
        "batches": [{"batch_id": "b0", "factory_id": "F0", "t_done": 0}],
        "inter_stage_links": [],
    }
    rec = cge.reconcile_exact_cost(comp, dag)
    # a0 live 3 cycles (3) + t0..t2 live 3 cycles (9) = 12; V_buf_top = (1 - 0 - 1) * 3 = 0
    assert rec["V_compute_exact"] == "12", rec
    assert rec["V_buf_top_exact"] == "0", rec
    assert rec["V_buf_inter_exact"] == "0", rec
    assert rec["B_acc"] == {"F0": 1}, rec
    ext55 = cge.analytic_cge_extension_80d(
        {"T_comp": 453, "V_compute_exact": "334607", "V_buffer_exact": "1171", "V_factories_exact": "457007"},
        55,
    )
    assert ext55["extra_klein_batches"] == 7
    assert ext55["n_new_tof"] == 110
    assert ext55["V_compute_exact"] == str(334607 - 2550)


def _test_comp_gated_track2_and_track1() -> None:
    comp_env = os.environ.get("LPPM_COMP")
    if not comp_env:
        print("cge_uncompute SKIP LPPM_COMP legs (LPPM_COMP unset)")
        return
    comp_dir = Path(comp_env)
    sys.path.insert(0, str(comp_dir))
    sys.path.insert(0, str(comp_dir / "verifier"))
    sys.path.insert(0, str(comp_dir / "verifier/core"))
    from oracles import get_benchmark_oracle
    from schedule_audit import audit_compute_schedule
    from factory_audit import eval_dag_errors_80d
    from functional_audit import audit_functional_and_phase

    t2_dir = comp_dir / "champions/11_ecc_p256_cmodadd/track2"
    cb = load_json_exact(t2_dir / "compute.json.gz")
    db = load_json_exact(t2_dir / "dag.json.gz")
    orc = get_benchmark_oracle("11_ecc_p256_cmodadd")

    c45, d45, m45 = cge.transform_track2_cge(cb, db, str(comp_dir), K=45)
    assert m45["T_comp"] == 453 and m45["u_twins"] == 1 and m45["n_klein_new"] == 30 and m45["n_new_tof"] == 90
    sr = audit_compute_schedule(c45, orc.expected_io)
    assert not sr["errors"], sr["errors"]
    assert sr["T"] == 453 and sr["W_peak"] == 1407 and sr["volume"] == 334607

    fr = audit_functional_and_phase(c45, d45, orc, n_trials=2, phase_branches=1, phase_inputs=2, seed=20261212)
    assert not fr["errors"], fr["errors"]

    er = eval_dag_errors_80d(d45, "track2")
    assert not er["errors"], er["errors"]
    rec = cge.reconcile_exact_cost(c45, d45, err_res=er)
    assert rec["V_compute_exact"] == "334607", rec["V_compute_exact"]
    assert abs(Decimal(rec["V_buffer_exact"]) - Decimal("1171.27262797262159590099")) < Decimal("1e-18"), rec
    assert abs(Decimal(rec["V_factories_exact"]) - Decimal("457007.268651679716098280")) < Decimal("1e-16"), rec
    assert abs(Decimal(rec["V_total_exact"]) - Decimal("792785.541279652337694181")) < Decimal("1e-16"), rec

    t1 = cge.audit_track1_cge(str(comp_dir))
    assert t1["T_comp"] == 476 and t1["y_meas_count"] == 1623


def main() -> int:
    _test_p0_algebra()
    _test_p1_p2_p7_positive_and_p3_p4_negative()
    _test_p8_synthetic_reconcile()
    _test_comp_gated_track2_and_track1()
    print("test_cge_uncompute PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
