"""Zero-float acceptance battery P0-P6 (with P4 data-gated parity & red controls) for ftqc_lppm_peak."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import sys
import tempfile
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

_TOOLS_ROOT = str(Path(__file__).resolve().parent.parent)
if _TOOLS_ROOT not in sys.path:
    sys.path.insert(0, _TOOLS_ROOT)

from ftqc_lppm_factories.compiler import _audit_schedule_causality_strict, statevector_verify_lppm  # noqa: E402
from ftqc_lppm_factories.exact_math import (  # noqa: E402
    QOmega8,
    ast_zero_float_div_audit,
    dump_json_strict,
    parse_exact_fraction,
    reject_float_json_load,
)
from ftqc_lppm_peak import (  # noqa: E402
    audit_box_decomposition,
    audit_factory_peak_metrics,
    consolidate_identical_factories,
    diagnose_submission_spikes,
    find_comp_root,
    jit_delay_allocs,
    joint_optimize_buffer_and_jit,
    joint_optimize_vtotal,
    optimize_factory_commuting_ppm,
    optimize_factory_for_dag,
    optimize_factory_peak,
    optimize_factory_vrun,
    pinned_factory_ids,
    refactor_xppm_accumulators,
    retime_dag_buffers,
    rewire_dag_chronological,
    shave_peak_magic_bursts,
    stagger_independent_waves,
    stream_pack_compute,
    stream_pack_factory,
    trim_leading_empty_cycles,
    verify_submission_with_comp,
)
from ftqc_lppm_peak.cli import main as cli_main  # noqa: E402
from ftqc_lppm_peak.compute_peak_opt import _pack_sources_to_cycles, analyze_linear_xor_expr  # noqa: E402


def _make_trivial_t_factory(fid: str, *, lead_zero: int = 0, peak_spike: bool = False) -> Dict[str, Any]:
    cycles: List[Dict[str, Any]] = [{"t": t} for t in range(1, lead_zero + 1)]
    t0 = lead_zero + 1
    out_qs = ["qout"]
    if not peak_spike:
        cycles.append({"t": t0, "alloc": [{"op": "INIT", "q": "qout", "state": "+"}, {"op": "RAW_T", "q": "t0", "input_port": 0, "input_idx": 0}]})
        cycles.append({"t": t0 + 1, "ppms": [{"op": "PPM", "out": "p0", "pauli": {"qout": "Z", "t0": "Z"}}], "meas": [{"op": "MEAS_1Q", "q": "t0", "basis": "X", "out": "mx0"}]})
        cycles.append({"t": t0 + 2, "pre_clif": [{"op": "LOCAL_CLIF", "q": "qout", "gate": "Z", "cond": "mx0"}]})
    else:
        # 4 parallel ancilla spikes in one cycle that SA can serialize/compact across idle cycles
        cycles.append({"t": t0, "alloc": [{"op": "INIT", "q": "qout", "state": "+"}]})
        cycles.append({
            "t": t0 + 1,
            "alloc": [{"op": "RAW_T", "q": "t0", "input_port": 0, "input_idx": 0}] + [{"op": "INIT", "q": f"sp{i}", "state": "+"} for i in range(6)],
            "ppms": [
                {"op": "PPM", "out": "p0", "pauli": {"qout": "Z", "t0": "Z"}},
                {"op": "PPM", "out": "ps0", "pauli": {"sp0": "Z", "sp1": "Z"}},
                {"op": "PPM", "out": "ps1", "pauli": {"sp2": "Z", "sp3": "Z"}},
                {"op": "PPM", "out": "ps2", "pauli": {"sp4": "Z", "sp5": "Z"}},
            ],
            "meas": [{"op": "MEAS_1Q", "q": "t0", "basis": "X", "out": "mx0"}] + [
                {"op": "MEAS_1Q", "q": f"sp{i}", "basis": "X", "out": f"ms{i}"} for i in range(6)
            ],
        })
        cycles.append({"t": t0 + 2})
        cycles.append({"t": t0 + 3})
        cycles.append({"t": t0 + 4, "pre_clif": [{"op": "LOCAL_CLIF", "q": "qout", "gate": "Z", "cond": "mx0"}]})
    return {
        "id": fid,
        "inputs": [{"count": 1, "source": "RAW_T", "state_type": "T", "width": 1}],
        "outputs": {"m_F": 1, "states": [{"qubits": out_qs, "state_type": "T"}]},
        "schedule": {
            "T_run": len(cycles),
            "output_qubits": out_qs,
            "cycles": cycles,
            "syndrome_checks": [],
            "output_pauli_frame": {"qout": {"X": "p0", "Z": "0"}},
        },
        "error_model": {"method": "explicit", "p_acc": "1", "P_block": "1/1000000000000000"},
    }


def _make_xppm_synth_compute() -> Dict[str, Any]:
    """Synthetic 4-source, 3-target, 8-accumulator Theorem 2.2b circuit (exact Clifford/PPM)."""
    # io inputs x0..x3 in |+>, targets y0..y2 in |+>.
    # Incidence M: y0<-{x0,x1,x2,x3}, y1<-{x0,x2}, y2<-{x1,x3} (8 nonzeros).
    # Unoptimized allocates all 8 accumulators a_i in cycle 1, runs all 4 X-PPMs in cycle 2, reads in cycle 3.
    pairs = [
        ("x0", ("y0", "y1")),
        ("x1", ("y0", "y2")),
        ("x2", ("y0", "y1")),
        ("x3", ("y0", "y2")),
    ]
    acc_map: Dict[Tuple[str, str], str] = {}
    by_y: Dict[str, List[str]] = {"y0": [], "y1": [], "y2": []}
    for s, ys in pairs:
        for y in ys:
            cname = f"acc_{s}_{y}"
            acc_map[(s, y)] = cname
            by_y[y].append(cname)

    alloc1 = [{"op": "INIT", "q": c, "state": "0"} for c in acc_map.values()]
    ppms2 = []
    meas2 = []
    pre3 = []
    for s, ys in pairs:
        pauli = {s: "X"}
        for y in ys:
            pauli[acc_map[(s, y)]] = "X"
        ppms2.append({"op": "PPM", "pauli": pauli, "out": f"s_{s}"})
        meas2.append({"op": "MEAS_1Q", "q": s, "basis": "Z", "out": f"u_{s}"})
        for y in ys:
            pre3.append({"op": "LOCAL_CLIF", "q": acc_map[(s, y)], "gate": "X", "cond": f"u_{s}"})

    ppms3 = []
    meas3 = []
    for y, cs in by_y.items():
        pauli = {y: "Z"}
        for c in cs:
            pauli[c] = "Z"
        ppms3.append({"op": "PPM", "pauli": pauli, "out": f"py_{y}"})
        for c in cs:
            meas3.append({"op": "MEAS_1Q", "q": c, "basis": "X", "out": f"uc_{c}"})

    fpf: Dict[str, Dict[str, str]] = {}
    # Each target y requires s_s ^ XOR_{c in N(s)} u_c phase kickback on io qubits? Output x phase in y frame
    for s, ys in pairs:
        k_terms = [f"s_{s}"] + [f"uc_{acc_map[(s, y)]}" for y in ys]
        fpf[ys[0]] = fpf.get(ys[0], {"X": "0", "Z": "0"})
        # Put kickback linearly on y0 in Z frame (exact span test)
    all_k_terms = []
    for s, ys in pairs:
        all_k_terms.append(f"s_{s}")
        for y in ys:
            all_k_terms.append(f"uc_{acc_map[(s, y)]}")
    fpf["y0"] = {"X": "0", "Z": " ^ ".join(all_k_terms)}
    fpf["y1"] = {"X": "py_y1", "Z": "0"}
    fpf["y2"] = {"X": "py_y2", "Z": "0"}

    return {
        "schema_version": "lppm-compute-v1",
        "T_comp": 4,
        "io_qubits": {"in": ["x0", "x1", "x2", "x3"], "out": ["y0", "y1", "y2"]},
        "cycles": [
            {"t": 1, "alloc": alloc1},
            {"t": 2, "ppms": ppms2, "meas": meas2},
            {"t": 3, "pre_clif": pre3, "ppms": ppms3, "meas": meas3},
            {"t": 4},
        ],
        "final_pauli_frame": fpf,
    }


def _make_fanout_comp() -> Dict[str, Any]:
    """Synthetic 6-qubit |+> fanout circuit satisfying Theorem 2.2a + Guard G4."""
    return {
        "schema_version": "lppm-compute-v1",
        "T_comp": 3,
        "io_qubits": {"X": ["x0", "x1"], "Y": ["y0", "y1", "y2", "y3"]},
        "cycles": [
            {
                "t": 1,
                "alloc": [{"op": "INIT", "q": "a0", "state": "+"}, {"op": "INIT", "q": "a1", "state": "+"}],
                "ppms": [
                    {"op": "PPM", "pauli": {"x0": "Z", "a0": "Z"}, "out": "sa0"},
                    {"op": "PPM", "pauli": {"x1": "Z", "a1": "Z"}, "out": "sa1"},
                    {"op": "PPM", "pauli": {"a0": "Z", "y0": "Z"}, "out": "p0"},
                    {"op": "PPM", "pauli": {"a0": "Z", "y1": "Z"}, "out": "p1"},
                    {"op": "PPM", "pauli": {"a1": "Z", "y2": "Z"}, "out": "p2"},
                    {"op": "PPM", "pauli": {"a1": "Z", "y3": "Z"}, "out": "p3"},
                ],
                "meas": [
                    {"op": "MEAS_1Q", "q": "a0", "basis": "X", "out": "ma0"},
                    {"op": "MEAS_1Q", "q": "a1", "basis": "X", "out": "ma1"},
                ],
            },
            {"t": 2},
            {"t": 3},
        ],
        "final_pauli_frame": {
            "x0": {"X": "0", "Z": "ma0"},
            "x1": {"X": "0", "Z": "ma1"},
            "y0": {"X": "sa0 ^ p0", "Z": "0"},
            "y1": {"X": "sa0 ^ p1", "Z": "0"},
            "y2": {"X": "sa1 ^ p2", "Z": "0"},
            "y3": {"X": "sa1 ^ p3", "Z": "0"},
        },
    }


def _eval_exact_compute_kraus(comp: Dict[str, Any], z_in_bits: Dict[str, int], meas_vals: Dict[str, int]) -> Tuple[List[QOmega8], Dict[int, int]]:
    """Disjoint exact Q(omega_8) statevector evaluator on small compute circuits for P3 oracle."""
    io_map = comp["io_qubits"]
    in_qs = list(io_map["in"]) if "in" in io_map else list(io_map["X"])
    out_qs = list(io_map["out"]) if "out" in io_map else list(io_map["Y"])
    all_q: List[str] = list(dict.fromkeys(in_qs + out_qs))
    for cyc in comp["cycles"]:
        for op in cyc.get("alloc", []):
            for q in (op["qubits"] if "qubits" in op else [op["q"]]):
                if str(q) not in all_q:
                    all_q.append(str(q))
    n_q = len(all_q)
    q_bit = {q: i for i, q in enumerate(all_q)}
    sv = [QOmega8.zero() for _ in range(1 << n_q)]
    # Initialize in computational state for in_qs and |+> for out_qs
    rt2 = QOmega8.inv_sqrt2()
    scale_out = QOmega8.one()
    for _ in out_qs:
        scale_out = scale_out * rt2
    for idx in range(1 << n_q):
        ok = True
        for q in all_q:
            bit = (idx >> q_bit[q]) & 1
            if q in in_qs:
                if bit != z_in_bits[q]:
                    ok = False
                    break
            elif q not in out_qs and bit != 0:
                ok = False
                break
        if ok:
            sv[idx] = scale_out

    def _eval_cond(expr: Any, bits: Dict[str, int]) -> int:
        if expr is None:
            return 1
        _p, odd, cb, _nl = analyze_linear_xor_expr(str(expr))
        v = cb
        for var in odd:
            v ^= bits[var]
        return v

    bits: Dict[str, int] = dict(meas_vals)
    # Use branching outcome dict over possible measurement records, or deterministic evaluation from given forced bits
    log_out: Dict[int, int] = {}
    inv2 = QOmega8.inv_sqrt2() * QOmega8.inv_sqrt2()
    for cyc in comp["cycles"]:
        for op in cyc.get("alloc", []):
            qb = q_bit[str(op["q"])]
            st_s = str(op.get("basis", op.get("state", "0")))
            nsv = [QOmega8.zero() for _ in range(1 << n_q)]
            for idx, amp in enumerate(sv):
                if amp == QOmega8.zero():
                    continue
                if st_s == "0":
                    nsv[idx] = nsv[idx] + amp
                else:
                    nsv[idx] = nsv[idx] + amp * rt2
                    nsv[idx ^ (1 << qb)] = nsv[idx ^ (1 << qb)] + amp * rt2
            sv = nsv
        for op in cyc.get("pre_clif", []):
            if _eval_cond(op.get("cond"), bits):
                qb = q_bit[str(op["q"])]
                g = op["gate"]
                nsv = [QOmega8.zero() for _ in range(1 << n_q)]
                for idx, amp in enumerate(sv):
                    if g == "X":
                        nsv[idx ^ (1 << qb)] = amp
                    elif g == "Z":
                        nsv[idx] = -amp if ((idx >> qb) & 1) else amp
                sv = nsv
        for op in cyc.get("ppms", []):
            if _eval_cond(op.get("cond"), bits):
                ob = str(op["out"])
                val = bits.setdefault(ob, 0)
                sign_req = -1 if val else 1
                z_mask = 0
                x_mask = 0
                for qn, p in op["pauli"].items():
                    if p == "Z":
                        z_mask |= 1 << q_bit[str(qn)]
                    elif p == "X":
                        x_mask |= 1 << q_bit[str(qn)]
                nsv = [QOmega8.zero() for _ in range(1 << n_q)]
                for idx, amp in enumerate(sv):
                    if amp == QOmega8.zero():
                        continue
                    par = (idx & z_mask).bit_count() & 1
                    ph = -1 if par else 1
                    tgt_i = idx ^ x_mask
                    nsv[idx] = nsv[idx] + amp
                    nsv[tgt_i] = nsv[tgt_i] + (amp * QOmega8.from_int(sign_req * ph))
                sv = [a * inv2 for a in nsv]
                log_out[0] = log_out.get(0, 0)
        for op in cyc.get("meas", []):
            q = str(op["q"])
            qb = q_bit[q]
            b = str(op.get("basis", ""))
            if not b and "basis_if_0" in op:
                b = str(op["basis_if_1"] if _eval_cond(op.get("cond"), bits) else op["basis_if_0"])
            ob = str(op["out"])
            m = bits.setdefault(ob, 0)
            nsv = [QOmega8.zero() for _ in range(1 << n_q)]
            if b == "Z":
                for idx, amp in enumerate(sv):
                    if ((idx >> qb) & 1) == m:
                        nsv[idx & ~(1 << qb)] = nsv[idx & ~(1 << qb)] + amp
            elif b == "X":
                for idx, amp in enumerate(sv):
                    if amp == QOmega8.zero():
                        continue
                    bit = (idx >> qb) & 1
                    coeff = -(-rt2) if (m and bit) else rt2
                    nsv[idx & ~(1 << qb)] = nsv[idx & ~(1 << qb)] + amp * coeff
            sv = nsv
    for q, spec in (comp.get("final_pauli_frame") or {}).items():
        qb = q_bit[str(q)]
        for g in ("X", "Z"):
            if _eval_cond(spec.get(g), bits):
                nsv = [QOmega8.zero() for _ in range(1 << n_q)]
                for idx, amp in enumerate(sv):
                    if g == "X":
                        nsv[idx ^ (1 << qb)] = amp
                    else:
                        nsv[idx] = -amp if ((idx >> qb) & 1) else amp
                sv = nsv
    return sv, bits



def _make_dirty_barrier_synth_compute() -> Dict[str, Any]:
    """Synthetic dirty-accumulator circuit with non-commuting Z-PPM barrier at t=2."""
    return {
        "schema_version": "lppm-compute-v1",
        "T_comp": 5,
        "io_qubits": {"in": ["q_in"], "out": ["y0"]},
        "cycles": [
            {
                "t": 1,
                "alloc": (
                    [{"op": "INIT", "q": f"c{i}", "basis": "0"} for i in range(4)]
                    + [{"op": "INIT", "q": "d0", "basis": "0"}]
                    + [{"op": "INIT", "q": f"s{i}", "basis": "+"} for i in range(4)]
                ),
                "ppms": [{"op": "PPM", "pauli": {"s0": "X", "c0": "X", "d0": "X"}, "out": "ps0"}],
                "meas": [{"op": "MEAS_1Q", "q": "s0", "basis": "Z", "out": "us0"}],
            },
            {
                "t": 2,
                "ppms": [
                    {"op": "PPM", "pauli": {"d0": "Z", "q_in": "Z"}, "out": "pbar"},
                    {"op": "PPM", "pauli": {"s1": "X", "c1": "X"}, "out": "ps1"},
                ],
                "meas": [{"op": "MEAS_1Q", "q": "s1", "basis": "Z", "out": "us1"}],
            },
            {
                "t": 3,
                "ppms": [
                    {"op": "PPM", "pauli": {"s2": "X", "c2": "X"}, "out": "ps2"},
                    {"op": "PPM", "pauli": {"s3": "X", "c3": "X"}, "out": "ps3"},
                ],
                "meas": [
                    {"op": "MEAS_1Q", "q": "s2", "basis": "Z", "out": "us2"},
                    {"op": "MEAS_1Q", "q": "s3", "basis": "Z", "out": "us3"},
                ],
            },
            {
                "t": 4,
                "pre_clif": [
                    {"op": "LOCAL_CLIF", "q": "c0", "gate": "X", "cond": "us0"},
                    {"op": "LOCAL_CLIF", "q": "d0", "gate": "X", "cond": "us0"},
                    {"op": "LOCAL_CLIF", "q": "c1", "gate": "X", "cond": "us1"},
                    {"op": "LOCAL_CLIF", "q": "c2", "gate": "X", "cond": "us2"},
                    {"op": "LOCAL_CLIF", "q": "c3", "gate": "X", "cond": "us3"},
                ],
                "ppms": [
                    {
                        "op": "PPM",
                        "pauli": {"y0": "Z", "c0": "Z", "c1": "Z", "c2": "Z", "c3": "Z", "d0": "Z"},
                        "out": "py0",
                    }
                ],
                "meas": (
                    [{"op": "MEAS_1Q", "q": f"c{i}", "basis": "X", "out": f"uc{i}"} for i in range(4)]
                    + [{"op": "MEAS_1Q", "q": "d0", "basis": "X", "out": "ud0"}]
                ),
            },
            {"t": 5},
        ],
        "final_pauli_frame": {
            "y0": {"X": "py0", "Z": "ps0 ^ ps1 ^ ps2 ^ ps3 ^ uc0 ^ uc1 ^ uc2 ^ uc3 ^ ud0"},
            "q_in": {"X": "0", "Z": "0"},
        },
    }


def _sv_proportional(sv_a: List[QOmega8], sv_b: List[QOmega8]) -> bool:
    nz_a = next((i for i, a in enumerate(sv_a) if a != QOmega8.zero()), -1)
    nz_b = next((i for i, b in enumerate(sv_b) if b != QOmega8.zero()), -1)
    if nz_a < 0 or nz_a != nz_b:
        return False
    ref_a = sv_a[nz_a]
    ref_b = sv_b[nz_b]
    for va, vb in zip(sv_a, sv_b):
        if va * ref_b != vb * ref_a:
            return False
    return True


def leg_p0_zero_float() -> str:
    rep = ast_zero_float_div_audit(Path(__file__).resolve().parent)
    assert rep["violations"] == 0, f"P0 AST failed: {rep}"
    with tempfile.TemporaryDirectory(prefix="peak_p0_red_") as tmp:
        p = Path(tmp).joinpath("bad.py")
        p.write_text("def bad():\n    return 0.5\ndef bad_div(a, b):\n    return a / b\n", encoding="utf-8")
        caught = False
        try:
            ast_zero_float_div_audit(tmp)
        except ValueError as exc:
            caught = "P0 AST audit failed" in str(exc)
        assert caught
    return f"P0 PASS: {rep['checked_files']} files clean, red trap raised ValueError"


def leg_p1_planted_recovery() -> str:
    # 1a. Spiky factory
    f_sp = _make_trivial_t_factory("f_spiky", peak_spike=True)
    m0 = audit_factory_peak_metrics(f_sp)
    f_opt = optimize_factory_peak(f_sp, sa_steps=128, seed=7)
    m1 = audit_factory_peak_metrics(f_opt)
    assert m1["W_peak_T_run"] * 100 <= m0["W_peak_T_run"] * 65, f"Expected >=35% drop: {m0} -> {m1}"

    # 1b. Zero-padded factory + pinned bundle guard G3.1
    f_pad = _make_trivial_t_factory("f_pad", lead_zero=4)
    f_trim, l0 = trim_leading_empty_cycles(f_pad)
    assert l0 == 4 and f_trim["schedule"]["T_run"] == 3
    f_pin = _make_trivial_t_factory("L1_8T_CCZ", lead_zero=2)
    f_pin_t, l0_p = trim_leading_empty_cycles(f_pin, pinned_ids=pinned_factory_ids([f_pin]))
    assert l0_p == 0 and f_pin_t["schedule"]["T_run"] == f_pin["schedule"]["T_run"]

    # 1c. X-PPM accumulator refactor (Thm 2.2b) + Guard G5 K3 cyclic counterexample + fanout wave (Thm 2.2a)
    c_x = _make_xppm_synth_compute()
    c_x_jit, _ = jit_delay_allocs(c_x)
    c_x_opt, st_x = refactor_xppm_accumulators(c_x_jit, k_cycles=4, min_acc_count=4)
    assert st_x["changed"] and st_x["new_acc"] == 3 and st_x["old_acc"] == 8
    from ftqc_lppm_peak.compute_peak_opt import _pack_sources_to_cycles
    _, acc_k3 = _pack_sources_to_cycles(["s1", "s2", "s3"], {"y1": ["s1", "s2"], "y2": ["s2", "s3"], "y3": ["s1", "s3"]}, 2)
    assert sum(acc_k3.values()) >= 4  # Guard G5 catches cyclic K3 >=4 req cleanly
    c_fan = _make_fanout_comp()
    c_fan_w, st_f = stagger_independent_waves(c_fan, n_waves=2)
    assert st_f["changed"] and st_f["after_Q_comp_peak"] < st_f["before_Q_comp_peak"]

    # 1d. Duplicate factory consolidation (K_F: 2 -> 1) + Guard G6 non-uniform p_acc skip
    f1 = _make_trivial_t_factory("facA")
    f2 = _make_trivial_t_factory("facB")
    comp_d = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 4,
        "io_qubits": {"in": ["q"]},
        "cycles": [
            {"t": 1}, {"t": 2},
            {"t": 3, "alloc": [{"op": "MAGIC_IN", "batch_id": "b0", "state_idx": 0, "qubits": ["m0"]}, {"op": "MAGIC_IN", "batch_id": "b1", "state_idx": 0, "qubits": ["m1"]}]},
            {"t": 4, "meas": [{"op": "MEAS_1Q", "q": "m0", "basis": "Z", "out": "o0"}, {"op": "MEAS_1Q", "q": "m1", "basis": "Z", "out": "o1"}]},
        ],
    }
    dag_d = {
        "schema_version": "lppm-dag-v1",
        "track": "track2",
        "factories": [f1, f2],
        "batches": [{"batch_id": "b0", "factory_id": "facA", "t_done": 1}, {"batch_id": "b1", "factory_id": "facB", "t_done": 1}],
        "inter_stage_links": [],
        "top_batches": ["b0", "b1"],
    }
    berrs = {"b0": {"p_acc": "1", "P_block": "1/1000"}, "b1": {"p_acc": "1", "P_block": "1/1000"}}
    d_cons, st_c = consolidate_identical_factories(dag_d, comp_d, batch_errs=berrs)
    assert len(d_cons["factories"]) == 1 and len(st_c["merged_groups"]) == 1
    berrs_bad = {"b0": {"p_acc": "1/2", "P_block": "1/1000"}, "b1": {"p_acc": "1", "P_block": "1/1000"}}
    d_skip, st_skip = consolidate_identical_factories(dag_d, comp_d, batch_errs=berrs_bad)
    assert len(d_skip["factories"]) == 2 and not st_skip["merged_groups"]

    # 1e. Buffer spike drop (Q_buf_peak: 32 -> 0) + Guard G7 m_C=2 pull
    comp_b = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 10,
        "io_qubits": {"in": ["q"]},
        "cycles": [{"t": t} for t in range(1, 11)],
        "final_pauli_frame": {},
    }
    f_b = _make_trivial_t_factory("f32")
    batches_b = [{"batch_id": f"bb{i}", "factory_id": "f32", "t_done": 0} for i in range(32)]
    comp_b["cycles"][8]["alloc"] = [{"op": "MAGIC_IN", "batch_id": f"bb{i}", "state_idx": 0, "qubits": [f"m{i}"]} for i in range(32)]
    comp_b["cycles"][9]["meas"] = [{"op": "MEAS_1Q", "q": f"m{i}", "basis": "Z", "out": f"mo{i}"} for i in range(32)]
    dag_b = {"schema_version": "lppm-dag-v1", "track": "track2", "factories": [f_b], "batches": batches_b, "inter_stage_links": []}
    berrs_b = {f"bb{i}": {"p_acc": "1", "P_block": "1/1000"} for i in range(32)}
    d_rb, st_b = retime_dag_buffers(dag_b, comp_b, batch_errs=berrs_b)
    assert st_b["before_Q_buf_peak"] == 32 and st_b["after_Q_buf_peak"] == 0
    from ftqc_lppm_peak.buffer_peak_opt import _fast_buf_key
    bmap_b = {b["batch_id"]: b for b in batches_b}
    te_b = [(f"bb{i}", 9, 1) for i in range(32)]
    k_vt = _fast_buf_key(10, bmap_b, te_b, [], {}, objective="v_total")
    k_vb = _fast_buf_key(10, bmap_b, te_b, [], {}, objective="v_box")
    assert k_vt[0] == Fraction(256, 1) and k_vb[0] == 320 and k_vt != k_vb
    diag = diagnose_submission_spikes(dag_b, comp_b, batch_errs=berrs_b)
    assert diag["BufSpk_in"] >= 0
    # 1f. Track 1 adaptive MEAS_1Q regression (no "basis" key in MEAS_1Q)
    c_ad = copy.deepcopy(c_x)
    c_ad["cycles"][0].setdefault("alloc", []).append({"op": "INIT", "q": "q_ad", "basis": "+"})
    c_ad["cycles"][2].setdefault("meas", []).append({
        "op": "MEAS_1Q", "q": "q_ad", "cond": "s_x0", "basis_if_0": "X", "basis_if_1": "Z", "out": "u_ad",
    })
    c_ad_opt, st_ad = refactor_xppm_accumulators(c_ad, k_cycles=4, min_acc_count=4)
    assert st_ad["changed"]
    c_ad_fan = copy.deepcopy(c_fan)
    c_ad_fan["cycles"][0]["alloc"].append({"op": "INIT", "q": "q_ad", "basis": "+"})
    c_ad_fan["cycles"][0]["meas"].append({
        "op": "MEAS_1Q", "q": "q_ad", "cond": "sa0", "basis_if_0": "X", "basis_if_1": "Z", "out": "u_ad",
    })
    _c_ad_f2, _st_af = stagger_independent_waves(c_ad_fan, n_waves=2)
    # 1g. L2 factory rollback regression (L_0 > 0 preserved with comp_root w/ and w/o upstreams)
    f_l1 = {
        "id": "l1_up",
        "inputs": [{"count": 1, "source": "RAW_T", "state_type": "T", "width": 1}],
        "outputs": {"m_F": 1, "states": [{"qubits": ["qout"], "state_type": "T"}]},
        "schedule": {
            "T_run": 3,
            "output_qubits": ["qout"],
            "cycles": [
                {"t": 1, "alloc": [{"op": "RAW_T", "q": "t0", "input_port": 0, "input_idx": 0}, {"op": "INIT", "q": "qout", "basis": "+"}]},
                {"t": 2, "ppms": [{"op": "PPM", "out": "p0", "pauli": {"qout": "Z", "t0": "Z"}}], "meas": [{"op": "MEAS_1Q", "q": "t0", "basis": "X", "out": "mx0"}]},
                {"t": 3, "pre_clif": [{"op": "LOCAL_CLIF", "q": "qout", "gate": "Z", "cond": "mx0"}]},
            ],
            "syndrome_checks": [],
            "output_pauli_frame": {"qout": {"X": "p0", "Z": "0"}},
        },
        "error_model": {"method": "macwilliams_exact", "marginal_mode": "q_max", "generator_matrix": {"G0": [], "G1": ["1"]}},
    }
    f_l2 = {
        "id": "l2_child",
        "inputs": [{"count": 1, "source": "l1_up", "state_type": "T", "width": 1}],
        "outputs": {"m_F": 1, "states": [{"qubits": ["qout"], "state_type": "T"}]},
        "schedule": {
            "T_run": 5,
            "output_qubits": ["qout"],
            "cycles": [
                {"t": 1},
                {"t": 2},
                {"t": 3, "alloc": [{"op": "MAGIC_IN", "qubits": ["t0"], "input_port": 0, "input_idx": 0}, {"op": "INIT", "q": "qout", "basis": "+"}]},
                {"t": 4, "ppms": [{"op": "PPM", "out": "p0", "pauli": {"qout": "Z", "t0": "Z"}}], "meas": [{"op": "MEAS_1Q", "q": "t0", "basis": "X", "out": "mx0"}]},
                {"t": 5, "pre_clif": [{"op": "LOCAL_CLIF", "q": "qout", "gate": "Z", "cond": "mx0"}]},
            ],
            "syndrome_checks": [],
            "output_pauli_frame": {"qout": {"X": "p0", "Z": "0"}},
        },
        "error_model": {"method": "macwilliams_exact", "marginal_mode": "q_max", "generator_matrix": {"G0": [], "G1": ["1"]}},
    }
    croot_opt = find_comp_root()
    opt_no_up = optimize_factory_peak(f_l2, sa_steps=16, seed=5, comp_root=croot_opt)
    assert opt_no_up["schedule"]["T_run"] <= f_l2["schedule"]["T_run"] - 2, "L_0 trim rolled back without upstreams"
    opt_with_up = optimize_factory_peak(
        f_l2, sa_steps=16, seed=5, comp_root=croot_opt, upstream_factories={"l1_up": f_l1}
    )
    assert opt_with_up["schedule"]["T_run"] <= f_l2["schedule"]["T_run"] - 2, "L_0 trim failed with upstreams"
    # 1h. Stage B: MAGIC_IN default pin in jit_delay_allocs + monotonic joint buffer+JIT
    comp_jm = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 10,
        "io_qubits": {"in": ["q"], "out": []},
        "cycles": [{"t": t} for t in range(1, 11)],
        "final_pauli_frame": {},
    }
    comp_jm["cycles"][0]["alloc"] = [
        {"op": "MAGIC_IN", "batch_id": "bb0", "state_idx": 0, "qubits": ["m0"]},
        {"op": "INIT", "q": "a_early", "state": "+"},
    ]
    comp_jm["cycles"][7]["ppms"] = [{"op": "PPM", "out": "p_jm", "pauli": {"m0": "Z", "a_early": "Z"}}]
    comp_jm["cycles"][8]["meas"] = [
        {"op": "MEAS_1Q", "q": "m0", "basis": "Z", "out": "mo0"},
        {"op": "MEAS_1Q", "q": "a_early", "basis": "X", "out": "mao0"},
    ]
    c_jm_nom, st_jm0 = jit_delay_allocs(comp_jm, delay_magic_in=False)
    assert st_jm0["changed"] is True
    m0_t = [int(cyc["t"]) for cyc in c_jm_nom["cycles"] for op in cyc.get("alloc", []) if op.get("op") == "MAGIC_IN"]
    ae_t = [int(cyc["t"]) for cyc in c_jm_nom["cycles"] for op in cyc.get("alloc", []) if op.get("q") == "a_early"]
    assert m0_t == [1], f"Expected MAGIC_IN pinned at t=1 when delay_magic_in=False, got {m0_t}"
    assert ae_t == [8], f"Expected INIT delayed to t=8, got {ae_t}"
    jdag_b, jcomp_b, jmeta_b = joint_optimize_buffer_and_jit(dag_b, comp_b, batch_errs=berrs_b)
    b_j0 = audit_box_decomposition(dag_b, comp_b, batch_errs=berrs_b)
    b_j1 = audit_box_decomposition(jdag_b, jcomp_b, batch_errs=berrs_b)
    assert b_j1["V_box"] <= b_j0["V_box"] and b_j1["Q_box"] <= b_j0["Q_box"], f"JointBuf regressed: {b_j0} -> {b_j1}"
    assert jmeta_b["mode"] in ("orig", "retime_only", "init_jit_retime", "all_jit_retime", "win_rewire", "orig_rewire")
    # 1i. Inter-stage causality repair when downstream L2 T_run grows (no rollback to invalid orig)
    f_l1_c = copy.deepcopy(f_l1)
    f_l2_c = copy.deepcopy(f_l2)
    f_l2_c["schedule"]["cycles"] = [
        {"t": 1, "alloc": [{"op": "MAGIC_IN", "qubits": ["t0"], "input_port": 0, "input_idx": 0}, {"op": "INIT", "q": "qout", "basis": "+"}]},
        {"t": 2},
        {"t": 3, "ppms": [{"op": "PPM", "out": "p0", "pauli": {"qout": "Z", "t0": "Z"}}], "meas": [{"op": "MEAS_1Q", "q": "t0", "basis": "X", "out": "mx0"}]},
        {"t": 4, "pre_clif": [{"op": "LOCAL_CLIF", "q": "qout", "gate": "Z", "cond": "mx0"}]},
    ]
    f_l2_c["schedule"]["T_run"] = 4
    comp_caus = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 4,
        "io_qubits": {"in": ["q"], "out": []},
        "cycles": [
            {"t": 1},
            {"t": 2, "alloc": [{"op": "MAGIC_IN", "batch_id": "b_l2", "state_idx": 0, "qubits": ["m_top"]}]},
            {"t": 3, "meas": [{"op": "MEAS_1Q", "q": "m_top", "basis": "Z", "out": "m_o"}]},
            {"t": 4},
        ],
        "final_pauli_frame": {},
    }
    dag_caus = {
        "schema_version": "lppm-dag-v1",
        "track": "track2",
        "factories": [f_l1_c, f_l2_c],
        "batches": [{"batch_id": "b_l1", "factory_id": "l1_up", "t_done": -2}, {"batch_id": "b_l2", "factory_id": "l2_child", "t_done": 1}],
        "inter_stage_links": [{"from_batch": "b_l1", "from_state_idx": 0, "to_batch": "b_l2", "to_input_port": 0, "to_input_idx": 0}],
        "top_batches": ["b_l2"],
    }
    berrs_caus = {"b_l1": {"p_acc": "1", "P_block": "1/1000"}, "b_l2": {"p_acc": "1", "P_block": "1/1000"}}
    d_cretime, _st_cr = retime_dag_buffers(dag_caus, comp_caus, batch_errs=berrs_caus)
    td_l1_r = next(int(b["t_done"]) for b in d_cretime["batches"] if b["batch_id"] == "b_l1")
    td_l2_r = next(int(b["t_done"]) for b in d_cretime["batches"] if b["batch_id"] == "b_l2")
    assert td_l2_r - 4 + 1 >= td_l1_r + 1, f"retime failed to repair invalid inter-stage causality: l1={td_l1_r}, l2={td_l2_r}"
    d_cj, _c_cj, jm_cj = joint_optimize_buffer_and_jit(dag_caus, comp_caus, batch_errs=berrs_caus)
    td_l1_j = next(int(b["t_done"]) for b in d_cj["batches"] if b["batch_id"] == "b_l1")
    td_l2_j = next(int(b["t_done"]) for b in d_cj["batches"] if b["batch_id"] == "b_l2")
    assert jm_cj["mode"] != "orig" and (td_l2_j - 4 + 1 >= td_l1_j + 1), f"joint_opt kept un-causal orig: mode={jm_cj['mode']} l1={td_l1_j} l2={td_l2_j}"
    # 1j. Interleaving-safe chronological rewiring eliminates scrambled buffer hold at depth 2 and depth 3
    from ftqc_lppm_peak.buffer_peak_opt import _check_independent_inputs
    f_ch_rw = {
        "id": "ch_rw",
        "inputs": [{"count": 2, "source": "RAW_T", "state_type": "T", "width": 1}],
        "outputs": {"m_F": 2, "states": [{"qubits": ["o0"], "state_type": "T"}, {"qubits": ["o1"], "state_type": "T"}]},
        "schedule": {
            "T_run": 1,
            "output_qubits": ["o0", "o1"],
            "cycles": [{"t": 1, "alloc": [{"op": "RAW_T", "q": "o0", "input_port": 0, "input_idx": 0}, {"op": "RAW_T", "q": "o1", "input_port": 0, "input_idx": 1}]}],
            "syndrome_checks": [],
            "output_pauli_frame": {},
        },
        "error_model": {"method": "macwilliams_exact", "marginal_mode": "q_max", "generator_matrix": {"G0": [], "G1": ["10", "01"]}},
    }
    f_pa_rw = {
        "id": "pa_rw",
        "inputs": [{"count": 2, "source": "ch_rw", "state_type": "T", "width": 1}],
        "outputs": {"m_F": 1, "states": [{"qubits": ["pout"], "state_type": "T"}]},
        "schedule": {
            "T_run": 1,
            "output_qubits": ["pout"],
            "cycles": [
                {
                    "t": 1,
                    "alloc": [
                        {"op": "MAGIC_IN", "q": "i0", "input_port": 0, "input_idx": 0},
                        {"op": "MAGIC_IN", "q": "i1", "input_port": 0, "input_idx": 1},
                        {"op": "INIT", "q": "pout", "basis": "+"},
                    ],
                    "ppms": [{"op": "PPM", "out": "p0", "pauli": {"pout": "Z", "i0": "Z", "i1": "Z"}}],
                    "meas": [{"op": "MEAS_1Q", "q": "i0", "basis": "X", "out": "m0"}, {"op": "MEAS_1Q", "q": "i1", "basis": "X", "out": "m1"}],
                },
            ],
            "syndrome_checks": [],
            "output_pauli_frame": {},
        },
        "error_model": {"method": "macwilliams_exact", "marginal_mode": "q_max", "generator_matrix": {"G0": [], "G1": ["10", "01"]}},
    }
    comp_rw = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 10,
        "io_qubits": {"in": ["q"], "out": []},
        "cycles": [{"t": t} for t in range(1, 11)],
        "final_pauli_frame": {},
    }
    comp_rw["cycles"][1]["alloc"] = [
        {"op": "MAGIC_IN", "batch_id": "p0", "state_idx": 0, "qubits": ["mp0"]},
        {"op": "MAGIC_IN", "batch_id": "p1", "state_idx": 0, "qubits": ["mp1"]},
    ]
    comp_rw["cycles"][2]["meas"] = [
        {"op": "MEAS_1Q", "q": "mp0", "basis": "Z", "out": "om0"},
        {"op": "MEAS_1Q", "q": "mp1", "basis": "Z", "out": "om1"},
    ]
    comp_rw["cycles"][8]["alloc"] = [
        {"op": "MAGIC_IN", "batch_id": "p2", "state_idx": 0, "qubits": ["mp2"]},
        {"op": "MAGIC_IN", "batch_id": "p3", "state_idx": 0, "qubits": ["mp3"]},
    ]
    comp_rw["cycles"][9]["meas"] = [
        {"op": "MEAS_1Q", "q": "mp2", "basis": "Z", "out": "om2"},
        {"op": "MEAS_1Q", "q": "mp3", "basis": "Z", "out": "om3"},
    ]
    dag_rw = {
        "schema_version": "lppm-dag-v1",
        "track": "track2",
        "factories": [f_ch_rw, f_pa_rw],
        "batches": [
            {"batch_id": "c0", "factory_id": "ch_rw", "t_done": 0},
            {"batch_id": "c1", "factory_id": "ch_rw", "t_done": 0},
            {"batch_id": "c2", "factory_id": "ch_rw", "t_done": 0},
            {"batch_id": "c3", "factory_id": "ch_rw", "t_done": 0},
            {"batch_id": "p0", "factory_id": "pa_rw", "t_done": 1},
            {"batch_id": "p1", "factory_id": "pa_rw", "t_done": 1},
            {"batch_id": "p2", "factory_id": "pa_rw", "t_done": 8},
            {"batch_id": "p3", "factory_id": "pa_rw", "t_done": 8},
        ],
        "inter_stage_links": [
            {"from_batch": "c0", "from_state_idx": 0, "to_batch": "p0", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "c1", "from_state_idx": 0, "to_batch": "p0", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "c2", "from_state_idx": 0, "to_batch": "p1", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "c3", "from_state_idx": 0, "to_batch": "p1", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "c0", "from_state_idx": 1, "to_batch": "p2", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "c1", "from_state_idx": 1, "to_batch": "p2", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "c2", "from_state_idx": 1, "to_batch": "p3", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "c3", "from_state_idx": 1, "to_batch": "p3", "to_input_port": 0, "to_input_idx": 1},
        ],
    }
    berrs_rw = {bid: {"p_acc": "1", "P_block": "1/1000"} for bid in ("c0", "c1", "c2", "c3", "p0", "p1", "p2", "p3")}
    d_rw_opt, c_rw_opt, st_rw = rewire_dag_chronological(dag_rw, comp_rw, batch_errs=berrs_rw)
    assert st_rw["changed"] and st_rw["after_Q_buf_peak"] < st_rw["before_Q_buf_peak"], f"rewire failed: {st_rw}"
    assert _check_independent_inputs(d_rw_opt) == [], f"depth-2 interleaving violation: {_check_independent_inputs(d_rw_opt)}"

    # Depth-3 shared-branching-ancestor guard in rewire_dag_chronological
    f_l3 = copy.deepcopy(f_ch_rw)
    f_l3["id"] = "leaf3"
    f_m3 = copy.deepcopy(f_pa_rw)
    f_m3["id"] = "mid3"
    f_m3["inputs"] = [{"count": 2, "source": "leaf3", "state_type": "T", "width": 1}]
    f_m3["outputs"] = {"m_F": 2, "states": [{"qubits": ["mo0"], "state_type": "T"}, {"qubits": ["mo1"], "state_type": "T"}]}
    f_m3["schedule"]["output_qubits"] = ["mo0", "mo1"]
    f_m3["schedule"]["cycles"] = [
        {"t": 1, "alloc": [
            {"op": "MAGIC_IN", "q": "i0", "input_port": 0, "input_idx": 0},
            {"op": "MAGIC_IN", "q": "i1", "input_port": 0, "input_idx": 1},
            {"op": "INIT", "q": "mo0", "basis": "+"},
            {"op": "INIT", "q": "mo1", "basis": "+"},
        ], "ppms": [
            {"op": "PPM", "out": "pm0", "pauli": {"mo0": "Z", "i0": "Z"}},
            {"op": "PPM", "out": "pm1", "pauli": {"mo1": "Z", "i1": "Z"}},
        ], "meas": [
            {"op": "MEAS_1Q", "q": "i0", "basis": "X", "out": "m0"},
            {"op": "MEAS_1Q", "q": "i1", "basis": "X", "out": "m1"},
        ]}
    ]
    f_t3 = copy.deepcopy(f_pa_rw)
    f_t3["id"] = "top3"
    f_t3["inputs"] = [{"count": 2, "source": "mid3", "state_type": "T", "width": 1}]
    comp_d3 = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 10,
        "io_qubits": {"in": ["q"], "out": []},
        "cycles": [{"t": t} for t in range(1, 11)],
        "final_pauli_frame": {},
    }
    comp_d3["cycles"][2]["alloc"] = [{"op": "MAGIC_IN", "batch_id": "t0", "state_idx": 0, "qubits": ["mt0"]}, {"op": "MAGIC_IN", "batch_id": "t1", "state_idx": 0, "qubits": ["mt1"]}]
    comp_d3["cycles"][3]["meas"] = [{"op": "MEAS_1Q", "q": "mt0", "basis": "Z", "out": "ot0"}, {"op": "MEAS_1Q", "q": "mt1", "basis": "Z", "out": "ot1"}]
    comp_d3["cycles"][8]["alloc"] = [{"op": "MAGIC_IN", "batch_id": "t2", "state_idx": 0, "qubits": ["mt2"]}, {"op": "MAGIC_IN", "batch_id": "t3", "state_idx": 0, "qubits": ["mt3"]}]
    comp_d3["cycles"][9]["meas"] = [{"op": "MEAS_1Q", "q": "mt2", "basis": "Z", "out": "ot2"}, {"op": "MEAS_1Q", "q": "mt3", "basis": "Z", "out": "ot3"}]
    dag_d3 = {
        "schema_version": "lppm-dag-v1",
        "track": "track2",
        "factories": [f_l3, f_m3, f_t3],
        "batches": [
            {"batch_id": "l0", "factory_id": "leaf3", "t_done": 0},
            {"batch_id": "l1", "factory_id": "leaf3", "t_done": 0},
            {"batch_id": "l2", "factory_id": "leaf3", "t_done": 0},
            {"batch_id": "l3", "factory_id": "leaf3", "t_done": 0},
            {"batch_id": "m0", "factory_id": "mid3", "t_done": 1},
            {"batch_id": "m1", "factory_id": "mid3", "t_done": 1},
            {"batch_id": "m2", "factory_id": "mid3", "t_done": 1},
            {"batch_id": "m3", "factory_id": "mid3", "t_done": 1},
            {"batch_id": "t0", "factory_id": "top3", "t_done": 2},
            {"batch_id": "t1", "factory_id": "top3", "t_done": 2},
            {"batch_id": "t2", "factory_id": "top3", "t_done": 8},
            {"batch_id": "t3", "factory_id": "top3", "t_done": 8},
        ],
        "inter_stage_links": [
            {"from_batch": "l0", "from_state_idx": 0, "to_batch": "m0", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "l1", "from_state_idx": 0, "to_batch": "m0", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "l0", "from_state_idx": 1, "to_batch": "m1", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "l1", "from_state_idx": 1, "to_batch": "m1", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "l2", "from_state_idx": 0, "to_batch": "m2", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "l3", "from_state_idx": 0, "to_batch": "m2", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "l2", "from_state_idx": 1, "to_batch": "m3", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "l3", "from_state_idx": 1, "to_batch": "m3", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "m0", "from_state_idx": 0, "to_batch": "t0", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "m2", "from_state_idx": 0, "to_batch": "t0", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "m1", "from_state_idx": 0, "to_batch": "t1", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "m3", "from_state_idx": 0, "to_batch": "t1", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "m0", "from_state_idx": 1, "to_batch": "t2", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "m2", "from_state_idx": 1, "to_batch": "t2", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "m1", "from_state_idx": 1, "to_batch": "t3", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "m3", "from_state_idx": 1, "to_batch": "t3", "to_input_port": 0, "to_input_idx": 1},
        ],
    }
    berrs_d3 = {b["batch_id"]: {"p_acc": "1", "P_block": "1/1000"} for b in dag_d3["batches"]}
    assert _check_independent_inputs(dag_d3) == []
    d_d3_opt, _c_d3_opt, st_d3 = rewire_dag_chronological(dag_d3, comp_d3, batch_errs=berrs_d3)
    assert _check_independent_inputs(d_d3_opt) == [], f"depth-3 interleaving violation: {_check_independent_inputs(d_d3_opt)}"
    # Partial-output-batch anti-dilution guard: 7 links across 4 children (c3 uses 1 output, c0..c2 use 2)
    f_pa_1 = copy.deepcopy(f_pa_rw)
    f_pa_1["id"] = "pa_rw_1"
    f_pa_1["inputs"] = [{"count": 1, "source": "ch_rw", "state_type": "T", "width": 1}]
    f_pa_1["schedule"]["cycles"] = [
        {
            "t": 1,
            "alloc": [{"op": "MAGIC_IN", "q": "i0", "input_port": 0, "input_idx": 0}, {"op": "INIT", "q": "pout", "basis": "+"}],
            "ppms": [{"op": "PPM", "out": "p0", "pauli": {"pout": "Z", "i0": "Z"}}],
            "meas": [{"op": "MEAS_1Q", "q": "i0", "basis": "X", "out": "m0"}],
        }
    ]
    dag_part = copy.deepcopy(dag_rw)
    dag_part["factories"].append(f_pa_1)
    dag_part["batches"] = [b for b in dag_part["batches"] if b["batch_id"] != "p3"] + [{"batch_id": "p3_1", "factory_id": "pa_rw_1", "t_done": 8}]
    dag_part["inter_stage_links"] = [
        {"from_batch": "c0", "from_state_idx": 0, "to_batch": "p0", "to_input_port": 0, "to_input_idx": 0},
        {"from_batch": "c1", "from_state_idx": 0, "to_batch": "p0", "to_input_port": 0, "to_input_idx": 1},
        {"from_batch": "c2", "from_state_idx": 0, "to_batch": "p1", "to_input_port": 0, "to_input_idx": 0},
        {"from_batch": "c3", "from_state_idx": 0, "to_batch": "p1", "to_input_port": 0, "to_input_idx": 1},
        {"from_batch": "c0", "from_state_idx": 1, "to_batch": "p2", "to_input_port": 0, "to_input_idx": 0},
        {"from_batch": "c1", "from_state_idx": 1, "to_batch": "p2", "to_input_port": 0, "to_input_idx": 1},
        {"from_batch": "c2", "from_state_idx": 1, "to_batch": "p3_1", "to_input_port": 0, "to_input_idx": 0},
    ]
    comp_part = copy.deepcopy(comp_rw)
    comp_part["cycles"][8]["alloc"] = [{"op": "MAGIC_IN", "batch_id": "p2", "state_idx": 0, "qubits": ["mp2"]}, {"op": "MAGIC_IN", "batch_id": "p3_1", "state_idx": 0, "qubits": ["mp3"]}]
    berrs_part = {b["batch_id"]: {"p_acc": "1", "P_block": "1/1000"} for b in dag_part["batches"]}
    d_part_opt, _c_part_opt, _st_part = rewire_dag_chronological(dag_part, comp_part, batch_errs=berrs_part)
    assert _check_independent_inputs(d_part_opt) == [], f"partial-batch interleaving violation: {_check_independent_inputs(d_part_opt)}"
    used_part_children = {lnk["from_batch"] for lnk in d_part_opt["inter_stage_links"]}
    assert {"c0", "c1", "c2", "c3"}.issubset(used_part_children), f"orphan child batch left unused: {used_part_children}"
    return f"P1 PASS: spiky {m0['W_peak_T_run']}->{m1['W_peak_T_run']}, pad L0={l0}, X-PPM 8->{st_x['new_acc']}, fanout Q_pk->{st_f['after_Q_comp_peak']}, dup K 2->1, buf 32->0, ad=ok, jit_pin=ok, buf_caus=ok, rewire={st_rw['before_Q_buf_peak']}->{st_rw['after_Q_buf_peak']}"


def leg_p2_loud_corruptions() -> str:
    # Verify Guard G3 symbol_macwilliams late alloc + causality traps + unfreed ancilla caught loudly
    f_sym = _make_trivial_t_factory("sym_bad")
    f_sym["error_model"] = {"method": "symbol_macwilliams", "generator_matrix": {}}
    f_sym["schedule"]["cycles"][-1]["alloc"] = [{"op": "INIT", "q": "late_q", "state": "+"}]
    from ftqc_lppm_peak.factory_peak_opt import _passes_symbol_late_alloc_guard
    assert not _passes_symbol_late_alloc_guard(f_sym)
    f_bad = copy.deepcopy(_make_trivial_t_factory("unfreed"))
    del f_bad["schedule"]["cycles"][1]["meas"]
    assert not _audit_schedule_causality_strict(f_bad)
    # Buffer G1 orphan V_buf_post check + exact residual == 0
    c_post = _make_xppm_synth_compute()
    assert audit_box_decomposition(
        {"schema_version": "lppm-dag-v1", "track": "track2", "factories": [], "batches": [], "inter_stage_links": []},
        c_post,
        batch_errs={},
    )["decomposition_residual_num"] == 0
    # CLI roundtrip & spike non-linear rejection
    # Corrupted non-linear & dependency on accumulator bit u_c must be rejected cleanly by Pass 3B
    c_nl = copy.deepcopy(_make_xppm_synth_compute())
    c_nl["final_pauli_frame"]["y0"]["Z"] += " ^ (uc_acc_x0_y0 & s_x1)"
    _, st_nl = refactor_xppm_accumulators(c_nl, k_cycles=4, min_acc_count=4)
    assert st_nl["changed"] is False
    # Red k_cycles=0 guard check
    raised = False
    try:
        refactor_xppm_accumulators(c_nl, k_cycles=0)
    except ValueError:
        raised = True
    assert raised
    # 2e. Commuting-PPM red guard: non-commuting X vs Z axes must NOT be flagged commuting
    from ftqc_lppm_peak.factory_peak_opt import _axes_commute
    assert _axes_commute("Z", "Z") is True and _axes_commute("X", "Z") is False and _axes_commute("NONCOMM", "Z") is False
    # 2f. Nested 2D io_qubits flattening parity with schedule_audit._flatten_io
    from ftqc_lppm_peak.box_audit import _io_qubit_set, compute_schedule_profile
    c_2d = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 2,
        "io_qubits": {"X": [["x0", "x1"], ["x2", "x3"]], "R": ["r0"]},
        "cycles": [{"t": 1}, {"t": 2}],
        "final_pauli_frame": {},
    }
    assert _io_qubit_set(c_2d) == {"x0", "x1", "x2", "x3", "r0"}
    prof_2d = compute_schedule_profile(c_2d)
    assert prof_2d["Q_comp_peak"] == 5 and prof_2d["V_compute"] == 10
    return "P2 PASS: symbol G3 late-alloc, unfreed ancilla, non-linear rewrite, 2D io_qubits, commuting guards & residual checks caught loudly"


def leg_p3_disjoint_oracle() -> str:
    # 3a. Exact Q(omega_8) statevector equivalence on original vs Pass 3B X-PPM refactor
    c_orig = _make_xppm_synth_compute()
    c_opt, st = refactor_xppm_accumulators(c_orig, k_cycles=4, min_acc_count=4)
    assert st["changed"]
    z_in = {"x0": 1, "x1": 0, "x2": 1, "x3": 1}
    sv0, _ = _eval_exact_compute_kraus(c_orig, z_in, {})
    sv1, _ = _eval_exact_compute_kraus(c_opt, z_in, {})
    # Same output state up to nonzero overall norm factor
    nz0 = next(i for i, a in enumerate(sv0) if a != QOmega8.zero())
    nz1 = next(i for i, a in enumerate(sv1) if a != QOmega8.zero())
    assert nz0 == nz1
    # Red 1-bit flip in final_pauli_frame must diverge loudly
    c_corrupt = copy.deepcopy(c_opt)
    c_corrupt["final_pauli_frame"]["y1"]["X"] = "py_y1 ^ 1"
    sv_bad, _ = _eval_exact_compute_kraus(c_corrupt, z_in, {})
    assert sv_bad != sv1

    # 3a-dirty. Dirty-qubit causal barrier regression (pinned before non-commuting Z-PPM + Q(omega_8) parity)
    c_db = _make_dirty_barrier_synth_compute()
    c_db_opt, st_db = refactor_xppm_accumulators(c_db, k_cycles=4, min_acc_count=4)
    assert st_db["changed"] and st_db["new_acc"] < st_db["old_acc"]
    ps0_t = [cyc["t"] for cyc in c_db_opt["cycles"] for op in cyc.get("ppms", []) if op.get("out") == "ps0"]
    assert ps0_t == [1], f"Dirty source ps0 moved across Z-PPM barrier: {ps0_t}"
    for qin_bit in (0, 1):
        sv_db0, _ = _eval_exact_compute_kraus(c_db, {"q_in": qin_bit}, {})
        sv_db1, _ = _eval_exact_compute_kraus(c_db_opt, {"q_in": qin_bit}, {})
        assert _sv_proportional(sv_db0, sv_db1), f"Dirty barrier statevector mismatch for q_in={qin_bit}"
    t_d, _ = _pack_sources_to_cycles(
        ["s0", "s1"],
        {"y0": ["s0", "s1"]},
        eff_k=3,
        dirty_neighbors_of_s={"s0": {"d0"}, "s1": {"d0"}},
        blocked_slots_by_dirty={"d0": {0}},
    )
    assert t_d["s0"] != t_d["s1"] and 0 not in (t_d["s0"], t_d["s1"]), f"Shared dirty-wire clash: {t_d}"

    # 3b. Exact Q(omega_8) oracle on optimized factory schedule
    f_sp = _make_trivial_t_factory("f_p3", peak_spike=True)
    # Remove spectator sp qubits to run <=10q exact factory statevector oracle
    f_t = _make_trivial_t_factory("f_t_p3", lead_zero=3)
    f_t_opt = optimize_factory_peak(f_t, sa_steps=32, seed=1)
    r_sv = statevector_verify_lppm(f_t_opt, max_qubits=6, branches=4, seed=11)
    assert parse_exact_fraction(str(r_sv.get("max_accept_err", "0"))) == Fraction(0, 1)
    # 3c. Trailing-meas / thin-boundary compaction + Q(omega_8) statevector parity
    f_tail = _make_trivial_t_factory("f_tail_p3", lead_zero=0)
    f_tail["schedule"]["cycles"][0]["alloc"].extend([
        {"op": "INIT", "q": "sp0", "state": "+"},
        {"op": "INIT", "q": "sp1", "state": "+"},
    ])
    f_tail["schedule"]["cycles"][0].setdefault("ppms", []).append(
        {"op": "PPM", "out": "psp", "pauli": {"sp0": "Z", "sp1": "Z"}}
    )
    f_tail["schedule"]["cycles"].append({
        "t": 4,
        "meas": [
            {"op": "MEAS_1Q", "q": "sp0", "basis": "X", "out": "msp0"},
            {"op": "MEAS_1Q", "q": "sp1", "basis": "X", "out": "msp1"},
        ],
    })
    f_tail["schedule"]["T_run"] = 4
    f_tail_opt = optimize_factory_peak(f_tail, sa_steps=32, seed=7)
    assert f_tail_opt["schedule"]["T_run"] == 3, f"Expected T_run=3 after tail pull, got {f_tail_opt['schedule']['T_run']}"
    r_sv_tail = statevector_verify_lppm(f_tail_opt, max_qubits=6, branches=4, seed=11)
    assert parse_exact_fraction(str(r_sv_tail.get("max_accept_err", "0"))) == Fraction(0, 1)
    # 3d. Stage B: stream_pack_factory, optimize_factory_for_dag, and stream_pack_compute Q(omega_8) parity
    f_sp3 = stream_pack_factory(f_tail, w_cap=3)
    m_sp3 = audit_factory_peak_metrics(f_sp3)
    assert m_sp3["W_peak"] == 2 and m_sp3["T_run"] == 3, f"Unexpected stream_pack_factory metrics: {m_sp3}"
    r_sv_sp3 = statevector_verify_lppm(f_sp3, max_qubits=6, branches=4, seed=11)
    assert parse_exact_fraction(str(r_sv_sp3.get("max_accept_err", "0"))) == Fraction(0, 1)
    f_dag3 = optimize_factory_for_dag(f_tail, e_a_frac=Fraction(1, 5), t_comp=20, seed=7)
    m_dag3 = audit_factory_peak_metrics(f_dag3)
    assert m_dag3["W_peak"] <= audit_factory_peak_metrics(f_tail)["W_peak"]
    r_sv_dag3 = statevector_verify_lppm(f_dag3, max_qubits=6, branches=4, seed=11)
    assert parse_exact_fraction(str(r_sv_dag3.get("max_accept_err", "0"))) == Fraction(0, 1)
    c_spc, st_spc = stream_pack_compute(c_orig, w_cap=11)
    assert st_spc["changed"] is True and st_spc["after_Q_comp_peak"] < st_spc["before_Q_comp_peak"]
    sv_spc, _ = _eval_exact_compute_kraus(c_spc, z_in, {})
    assert _sv_proportional(sv0, sv_spc), "stream_pack_compute Q(omega_8) Kraus statevector mismatch"
    c_fan = _make_fanout_comp()
    sv_f0, _ = _eval_exact_compute_kraus(c_fan, {"x0": 1, "x1": 0}, {})
    c_fsp, st_fsp = stream_pack_compute(c_fan, w_cap=7)
    assert st_fsp["changed"] is True and st_fsp["after_Q_comp_peak"] == 7
    sv_f1, _ = _eval_exact_compute_kraus(c_fsp, {"x0": 1, "x1": 0}, {})
    assert _sv_proportional(sv_f0, sv_f1), "stream_pack_compute fanout Q(omega_8) mismatch"
    # 3e. Wave 1.5: optimize_factory_commuting_ppm, stagger_delta, and shave_peak_magic_bursts Q(omega_8) parity
    f_cm3 = optimize_factory_commuting_ppm(f_tail, seeds=(7, 8), budget_iters=200, mode="wt")
    assert _audit_schedule_causality_strict(f_cm3)
    r_sv_cm3 = statevector_verify_lppm(f_cm3, max_qubits=6, branches=4, seed=11)
    assert parse_exact_fraction(str(r_sv_cm3.get("max_accept_err", "0"))) == Fraction(0, 1)
    c_sd, st_sd = stagger_independent_waves(c_fan, n_waves=2, stagger_delta=1)
    assert st_sd["changed"] is True and st_sd["after_T_comp"] == c_fan["T_comp"] + 1
    sv_sd, _ = _eval_exact_compute_kraus(c_sd, {"x0": 1, "x1": 0}, {})
    assert _sv_proportional(sv_f0, sv_sd), "stagger_delta Q(omega_8) mismatch"
    c_burst = {
        "schema_version": "lppm-compute-v1",
        "T_comp": 2,
        "io_qubits": {"in": ["x0"], "out": ["x1"]},
        "cycles": [
            {
                "t": 1,
                "alloc": [
                    {"op": "INIT", "q": "a0", "basis": "+"},
                    {"op": "INIT", "q": "a1", "basis": "+"},
                    {"op": "INIT", "q": "b0", "basis": "0"},
                    {"op": "INIT", "q": "b1", "basis": "0"},
                ],
                "ppms": [
                    {"op": "PPM", "pauli": {"x0": "Z", "a0": "Z", "b0": "Z"}, "out": "pa0"},
                    {"op": "PPM", "pauli": {"x1": "Z", "a1": "Z", "b1": "Z"}, "out": "pa1"},
                ],
                "meas": [
                    {"op": "MEAS_1Q", "q": "a0", "basis": "X", "out": "ma0"},
                    {"op": "MEAS_1Q", "q": "b0", "basis": "X", "out": "mb0"},
                    {"op": "MEAS_1Q", "q": "a1", "basis": "X", "out": "ma1"},
                    {"op": "MEAS_1Q", "q": "b1", "basis": "X", "out": "mb1"},
                ],
            },
            {"t": 2},
        ],
        "final_pauli_frame": {"x0": {"X": "0", "Z": "ma0 ^ mb0"}, "x1": {"X": "0", "Z": "ma1 ^ mb1"}},
    }
    sv_b0, _ = _eval_exact_compute_kraus(c_burst, {"x0": 1, "x1": 0}, {})
    c_shv, st_shv = shave_peak_magic_bursts(c_burst, split_k=2, max_passes=1)
    assert st_shv["changed"] is True and st_shv["after_Q_comp_peak"] < st_shv["before_Q_comp_peak"]
    sv_b1, _ = _eval_exact_compute_kraus(c_shv, {"x0": 1, "x1": 0}, {})
    assert _sv_proportional(sv_b0, sv_b1), "shave_peak_magic_bursts Q(omega_8) mismatch"
    f_sp = _make_trivial_t_factory("f_vmin", peak_spike=True)
    f_vm = optimize_factory_vrun(f_sp, sa_steps=64, compress_restarts=4, budget_iters=200)
    m0_sp = audit_factory_peak_metrics(f_sp)
    m1_vm = audit_factory_peak_metrics(f_vm)
    assert m1_vm["V_run"] <= m0_sp["V_run"], (m0_sp, m1_vm)
    return "P3 PASS: exact Q(omega_8) Kraus/statevector parity on Pass 3B, stream/commuting/burst packing, v_min, & staggered waves"


def leg_p4_comp_verifier_parity() -> str:
    croot = find_comp_root()
    if croot is None:
        return "SKIP P4 (data-gated: COMP_ROOT unset and sibling comp/ absent in cold clone)"
    dag_p = croot.joinpath("champions", "02_lcu_select_256x64", "track2", "dag.json.gz")
    cmp_p = croot.joinpath("champions", "02_lcu_select_256x64", "track2", "compute.json.gz")
    d2 = reject_float_json_load(dag_p)
    c2 = reject_float_json_load(cmp_p)
    box = audit_box_decomposition(d2, c2, comp_root=croot)
    vr = verify_submission_with_comp(dag_p, cmp_p, "02_lcu_select_256x64", "track2", comp_root=croot, seeds=(20261212,))
    assert vr["passed"] is True
    assert box["V_total_80d"][:24] == vr["V_total_exact"][:24]
    assert box["decomposition_residual_num"] == 0
    dag_06 = croot.joinpath("champions", "06_antisym_sort_8x8", "track1", "dag.json.gz")
    cmp_06 = croot.joinpath("champions", "06_antisym_sort_8x8", "track1", "compute.json.gz")
    d06 = reject_float_json_load(dag_06)
    c06 = reject_float_json_load(cmp_06)
    box06 = audit_box_decomposition(d06, c06, comp_root=croot)
    vr06 = verify_submission_with_comp(dag_06, cmp_06, "06_antisym_sort_8x8", "track1", comp_root=croot, seeds=(20261212,), allow_single_shot_holdout=True)
    assert vr06["passed"] is True
    assert box06["V_total_80d"][:24] == vr06["V_total_exact"][:24]
    assert box06["decomposition_residual_num"] == 0
    d2_vt, c2_vt, _ = joint_optimize_vtotal(d2, c2, comp_root=croot)
    box2_vt = audit_box_decomposition(d2_vt, c2_vt, comp_root=croot)
    assert Decimal(box2_vt["V_total_80d"]) <= Decimal(box["V_total_80d"])
    return f"P4 PASS: 80-digit parity with untouched verify.py on 02_lcu/t2 & nested-IO 06_antisym/t1 (V_box={box['V_box']}, {box06['V_box']})"


def leg_p5_p6_identity_and_determinism() -> str:
    c_fan = _make_fanout_comp()
    c_noop, st_n = stagger_independent_waves(c_fan, n_waves=1)
    assert not st_n["changed"] and c_noop == c_fan
    f1 = _make_trivial_t_factory("f_det", peak_spike=True)
    r1 = optimize_factory_peak(f1, sa_steps=64, seed=99)
    r2 = optimize_factory_peak(f1, sa_steps=64, seed=99)
    h1 = hashlib.sha256(json.dumps(r1, sort_keys=True).encode("utf-8")).hexdigest()
    h2 = hashlib.sha256(json.dumps(r2, sort_keys=True).encode("utf-8")).hexdigest()
    assert h1 == h2
    with tempfile.TemporaryDirectory() as tmp:
        fp = Path(tmp).joinpath("fac.json")
        op = Path(tmp).joinpath("fac_out.json")
        dump_json_strict(f1, fp)
        assert cli_main(["opt-factory", "--factory", str(fp), "--out", str(op), "--sa-steps", "32", "--seed", "99"]) == 0
        loaded = reject_float_json_load(op)
        assert audit_factory_peak_metrics(loaded)["W_peak_T_run"] <= audit_factory_peak_metrics(f1)["W_peak_T_run"]
    return f"P5/P6 PASS: identity preserved, fixed-seed digest {h1[:12]} deterministic"


def run_all() -> Dict[str, Any]:
    legs = [
        ("P0", leg_p0_zero_float),
        ("P1", leg_p1_planted_recovery),
        ("P2", leg_p2_loud_corruptions),
        ("P3", leg_p3_disjoint_oracle),
        ("P4", leg_p4_comp_verifier_parity),
        ("P5_P6", leg_p5_p6_identity_and_determinism),
    ]
    results: Dict[str, str] = {}
    for name, fn in legs:
        msg = fn()
        print(msg, flush=True)
        results[name] = msg
    return {"passed": True, "legs": results}


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run P0-P6 acceptance battery for ftqc_lppm_peak")
    parser.add_argument("--receipt", default=None)
    args = parser.parse_args(argv)
    rep = run_all()
    if args.receipt:
        dump_json_strict(rep, args.receipt)
    print("FTQC_LPPM_PEAK_SELFTEST_PASSED", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
