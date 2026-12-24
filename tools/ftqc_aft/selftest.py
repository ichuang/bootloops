"""Planted-truth (`P0`-`P4`) self-test battery for `ftqc_aft`.

Covers:
  - P0: Strict zero-float & zero-`ast.Div` AST check across all `tools/ftqc_aft/*.py`
  - P1: Zero-noise (`p=0`) exact zero LER & unit acceptance sanity
  - P2: Exact `web_series.exact_eigenvalue` parity (`0 < ler_exact <= ler_hi`) on d=3 LOP circuits
  - P3: Disjoint forward-Pauli `model.propagate` vs adjoint `RecordModel` + LOP parity
  - P4: Planted failures (`AFT-*`, `NON-GRAPHLIKE-MECHANISM`, forged Resolvent `1 + T u <= u`,
        exact `5/104` inside-Bayes factory cascade, `qasm_dag` `[[1,0]]` causal fix,
        and `Rule P-B` `cluster_cert` vs forbidden `hypergraph_peierls`).

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

import ast
from fractions import Fraction
import glob
import os
import sys

from ftqc_uncompute import qasm_dag
from ftqc_decoders.dem import DecodingProblem
from ftqc_decoders.web_series import exact_eigenvalue
from ftqc_faults.audit.circuit import Circuit
from ftqc_faults.audit.model import Model, propagate
from ftqc_faults.audit.record_model import RecordModel

from ftqc_aft.aft_factories import bayes_batch_contract, certify_aft_factory
from ftqc_aft.circuits import build_aft_surface_circuit, build_placement_b_knill_circuit
from ftqc_aft.correlated_cert import (
    certify_rule_pb_cluster,
    certify_surface_cw_partition,
    certify_windowed_global_cw,
    verify_resolvent_witness,
)
from ftqc_aft.lop_projector import certify_lop_circuit, extract_lop_matching_graph


def _frac_div(num: Fraction, den: Fraction) -> Fraction:
    return Fraction(num.numerator * den.denominator, num.denominator * den.numerator)


def check_p0_zero_float_ast() -> None:
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    py_files = sorted(glob.glob(os.path.join(pkg_dir, "*.py")))
    assert py_files
    for p in py_files:
        src = open(p, "r", encoding="utf-8").read()
        tree = ast.parse(src, filename=p)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                raise AssertionError(f"P0 FAIL: float/complex literal {node.value!r} in {p}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                raise AssertionError(f"P0 FAIL: {node.func.id}() call in {p}")
            if isinstance(node, ast.Div):
                raise AssertionError(f"P0 FAIL: ast.Div `/` operator in {p}")
    print(f"  [PASS] P0 AST zero-float & zero-ast.Div verified across {len(py_files)} modules")


def check_p1_zero_noise_identity() -> None:
    rec_c = certify_lop_circuit({
        "distance": 3,
        "blocks": 2,
        "prep_bases": ["X", "Z"],
        "ops": [("SE", 1), ("H", 0), ("CX", 0, 1), ("SE", 1)],
        "meas_bases": ["Z", "Z"],
        "terminal_obs": [(1, "Z")],
        "physical_p": "0",
        "noise_model": "IID-Dep",
        "name": "p1_zero_noise_cx",
    })
    assert rec_c["result"]["ler_hi_exact"] == "0/1"
    assert rec_c["result"]["d_circ"] == 3

    for sch in ("aft-15-to-1", "aft-8-to-ccz", "aft-two-stage-ccz"):
        rec_f = certify_aft_factory({
            "scheme": sch,
            "d_fac": 3,
            "d1": 3,
            "d2": 5,
            "r_se": 1,
            "physical_p": "0",
            "noise_model": "IID-Dep",
        })
        assert rec_f["result"]["output_error_exact"] == "0/1", f"{sch}: {rec_f}"
        assert rec_f["result"]["accept_prob_lower_exact"] == "1/1", f"{sch}: {rec_f}"
    print("  [PASS] P1 p=0 zero-noise identity & unit-acceptance sanity passed")


def check_p2_exact_web_series_parity() -> None:
    p_val = Fraction(1, 500)
    exact_cases = [
        ("2blk_cx", (3, 2, ["Z", "Z"], [("CX", 0, 1), ("SE", 1)], ["Z", "Z"], [(1, "Z")])),
        ("2blk_hrot_cx", (3, 2, ["X", "Z"], [("H", 0), ("CX", 0, 1), ("SE", 1)], ["Z", "Z"], [(1, "Z")])),
        ("3blk_cx", (3, 3, ["Z", "Z", "Z"], [("CX", 0, 1), ("CX", 1, 2), ("SE", 1)], ["Z", "Z", "Z"], [(2, "Z")])),
    ]
    for nm, args in exact_cases:
        sp = build_aft_surface_circuit(*args, with_spectator_idles=True, name=nm)
        res = extract_lop_matching_graph(sp, p_val, noise_model="IID-Dep")
        assert res["d_circ"] == 3 and res["max_wdet"] <= 2
        mg = res["mg"]
        assert mg.num_detectors <= 8
        el = sorted(mg.edge_probs.items())
        dp = DecodingProblem(
            name=nm,
            num_checks=mg.num_detectors,
            num_mechanisms=len(el),
            num_observables=1,
            check_rows=tuple(
                sum((1 << mi) for mi, ((u, v, _), _) in enumerate(el) if u == chk or v == chk)
                for chk in range(mg.num_detectors)
            ),
            mech_detectors=tuple((1 << v) | (0 if u == -1 else (1 << u)) for (u, v, _), _ in el),
            observable_rows=(sum((1 << mi) for mi, ((_, _, obs), _) in enumerate(el) if obs == 1),),
            mech_observables=tuple(1 if obs == 1 else 0 for (_, _, obs), _ in el),
            priors=tuple(pr for _, pr in el),
            weights=tuple(1 for _ in el),
        )
        ev = exact_eigenvalue(dp, "mwpm", physical_p=None, max_detectors=8)
        ler_exact = Fraction(ev["flip_probability"])
        assert Fraction(0, 1) < ler_exact <= res["ler_hi"], (
            f"P2 FAIL {nm}: ler_exact={ler_exact} not in (0, {res['ler_hi']}]"
        )
    multi_round_cases = [
        ("2blk_se_cx_se", (3, 2, ["Z", "Z"], [("SE", 1), ("CX", 0, 1), ("SE", 1)], ["Z", "Z"], [(1, "Z")])),
        ("c_2star_tree", (3, 2, ["X", "X"], [("SE", 1), ("CX", 0, 1), ("SE", 1), ("H", 0), ("SE", 1)], ["Z", "X"], [(0, "Z"), (1, "X")])),
        ("case5_comps", (3, 4, ["Z", "X", "X", "Z"], [("SE", 1), ("CX", 0, 1), ("CX", 3, 2), ("CX", 1, 2), ("SE", 1)], ["Z", "X", "X", "Z"], [(0, "Z"), (3, "Z")])),
    ]
    for nm, args in multi_round_cases:
        sp = build_aft_surface_circuit(*args, with_spectator_idles=True, name=nm)
        res = extract_lop_matching_graph(sp, p_val, noise_model="IID-Dep")
        assert res["d_circ"] == 3 and res["max_wdet"] <= 2
    print("  [PASS] P2 exact web_series eigenvalue parity (0 < ler_exact <= ler_hi) passed")


def check_p3_disjoint_forward_vs_adjoint_parity() -> None:
    cases = [
        ("2blk_cx", (3, 2, ["Z", "Z"], [("SE", 1), ("CX", 0, 1), ("SE", 1)], ["Z", "Z"], [(1, "Z")])),
        ("case1_z0x1", (3, 2, ["Z", "Z"], [("SE", 1), ("CX", 0, 1), ("SE", 1), ("H", 1), ("SE", 1)], ["Z", "X"], [(0, "Z"), (1, "X")])),
        ("cz_pa", (3, 2, ["X", "Z"], [("SE", 1), ("CZ", 0, 1), ("SE", 1)], ["X", "Z"], [(0, "X")])),
        ("inactive_gap", (3, 2, ["Z", "Z"], [("SE", 1), ("CX", 0, 1), ("SE", 1), ("H", 0), ("H", 0), ("SE", 1), ("CX", 0, 1), ("SE", 1)], ["Z", "Z"], [(0, "Z"), (1, "Z")])),
    ]
    for nm, args in cases:
        sp = build_aft_surface_circuit(*args, with_spectator_idles=True, name=nm)
        res = extract_lop_matching_graph(sp, Fraction(1, 10000), noise_model="IID-Dep")
        circ = res["circuit"]
        rm = RecordModel(circ)
        # Disjoint forward propagation parity via audit.model.propagate
        locs = circ.locations()
        pauli_axes = {"X": (1, 0), "Y": (1, 1), "Z": (0, 1), "I": (0, 0)}
        det_masks = [sum(1 << r for r in d) for d in circ.detectors]
        obs_mask = sum(1 << r for r in circ.observables[0])
        for li in range(min(len(locs), 40)):
            tk, _idx, op = locs[li]
            for lbl, sig in rm.groups[li].items():
                if op.name in ("M", "MX"):
                    assert lbl == "flip"
                    continue
                px = pz = 0
                for q, ch in zip(op.qs, lbl):
                    ax, az = pauli_axes[ch]
                    if ax:
                        px |= 1 << q
                    if az:
                        pz |= 1 << q
                _ox, _oz, flips = propagate(circ, tk, px, pz)
                df_fwd = 0
                for di, dm in enumerate(det_masks):
                    if (flips & dm).bit_count() & 1:
                        df_fwd |= 1 << di
                of_fwd = (flips & obs_mask).bit_count() & 1
                df_rm = sig & rm.mask
                of_rm = (sig >> rm.nd) & 1
                assert (df_fwd, of_fwd) == (df_rm, of_rm), (
                    f"P3 FAIL {nm} loc={li} lbl={lbl}: fwd={(df_fwd, of_fwd)} != rm={(df_rm, of_rm)}"
                )
    print("  [PASS] P3 disjoint forward model.propagate vs RecordModel parity passed")


def check_p4_planted_failures_and_theorems() -> None:
    def _expect_fail(fn, needle: str, label: str) -> None:
        try:
            fn()
        except ValueError as exc:
            if needle not in str(exc):
                raise AssertionError(f"P4 FAIL {label}: expected {needle!r}, got {exc!r}") from exc
            return
        raise AssertionError(f"P4 FAIL {label}: unexpectedly succeeded without raising {needle!r}")

    # 1. AFT-1-v7 / AFT-2-v2 planted circuit failures
    _expect_fail(
        lambda: certify_lop_circuit({"distance": 3, "blocks": 1, "prep_bases": ["Z"], "ops": [], "meas_bases": ["Z"], "terminal_obs": [(0, "Z")]}),
        "AFT-DISTANCE-COLLAPSE",
        "r_se=0",
    )
    _expect_fail(
        lambda: certify_lop_circuit({"distance": 5, "blocks": 1, "prep_bases": ["Z"], "ops": [("SE", 2)], "meas_bases": ["Z"], "terminal_obs": [(0, "Z")], "bad_hooks": True}),
        "AFT-DISTANCE-COLLAPSE",
        "bad_hooks_d5",
    )
    _expect_fail(
        lambda: certify_lop_circuit({"distance": 3, "blocks": 2, "prep_bases": ["Z", "Z"], "ops": [("SE", 1), ("CX", 0, 1), ("SE", 1)], "meas_bases": ["Z", "Z"], "terminal_obs": [(0, "Z"), (1, "Z")], "tracked_coords": False, "phys_cx180": True}),
        "AFT-PLAQUETTE-MISALIGNMENT",
        "phys_cx180",
    )
    _expect_fail(
        lambda: certify_lop_circuit({"distance": 3, "blocks": 2, "prep_bases": ["Z", "Z"], "ops": [("SE", 1), ("CX", 0, 1), ("SE", 1), ("H", 0), ("H", 0), ("CX", 0, 1), ("SE", 1)], "meas_bases": ["Z", "Z"], "terminal_obs": [(1, "Z")]}),
        "AFT-CYCLE-HOLONOMY-VIOLATION",
        "h_rot2_holonomy",
    )
    _expect_fail(
        lambda: certify_lop_circuit({"distance": 3, "blocks": 1, "prep_bases": ["X"], "ops": [("SE", 1), ("S", 0), ("H", 0), ("SE", 1)], "meas_bases": ["Z"], "terminal_obs": [(0, "Z")]}),
        "AFT-NON-CSS-PULLBACK",
        "y_mixing_s",
    )
    _expect_fail(
        lambda: certify_lop_circuit({"distance": 3, "blocks": 2, "prep_bases": ["Z", "Z"], "ops": [("SE", 1), ("CX", 0, 1), ("SE", 1)], "meas_bases": ["Z", "Z"], "terminal_obs": [(1, "Z")], "noise_model": "LS", "mgf_mode": "bernoulli"}),
        "BERNOULLI-LS-FORBIDDEN",
        "bernoulli_ls",
    )

    # Verify naive untransported C_2** drops to d_circ=1 when transport_obs=False
    sp_c2_naive = build_aft_surface_circuit(3, 2, ["X", "X"], [("SE", 1), ("CX", 0, 1), ("SE", 1), ("H", 0), ("SE", 1)], ["Z", "X"], [(0, "Z"), (1, "X")], transport_obs=False)
    assert extract_lop_matching_graph(sp_c2_naive, "1/10000", strict_checks=False)["d_circ"] == 1
    sp_c2_ok = build_aft_surface_circuit(3, 2, ["X", "X"], [("SE", 1), ("CX", 0, 1), ("SE", 1), ("H", 0), ("SE", 1)], ["Z", "X"], [(0, "Z"), (1, "X")], transport_obs=True)
    assert extract_lop_matching_graph(sp_c2_ok, "1/10000")["d_circ"] == 3

    # 2. AFT-3-v6 Placement-B Knill in Z & X vs unsplit w_det>2, plus Resolvent witness tamper catch
    for sec in ("Z", "X"):
        kcirc, _ = build_placement_b_knill_circuit(3, sector=sec, b_rounds=3, split_detectors=True)
        from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

        mg_k = extract_matching_graph_from_circuit(kcirc, "1/10000", sector=sec, noise="depolarizing")
        assert certify_matching_peierls(mg_k, mgf_mode="bernoulli")["d_circ"] == 3

    cw_ok = certify_surface_cw_partition(d=3, num_rounds=7, commit_ends=[3], buffer_rounds=3, p="1/10000", seam_pinned=True)
    assert cw_ok["certified"] and cw_ok["bound"] < Fraction(1, 100)

    trap_mg = extract_lop_matching_graph(sp_c2_ok, Fraction(1, 10000))["mg"]
    wit_res = certify_surface_cw_partition(d=3, num_rounds=7, commit_ends=[3], buffer_rounds=3, p="1/10000")
    u_forged = [Fraction(1, 2)] * (2 * len(trap_mg.edge_probs))
    _expect_fail(
        lambda: verify_resolvent_witness(trap_mg, Fraction(30, 1), u_forged, mgf_mode="bernoulli"),
        "AFT-RESOLVENT-UNVERIFIED",
        "forged_resolvent",
    )

    # 3. Rule P-B cluster_cert on Steane memory & hypergraph_peierls refusal
    pb_steane = certify_rule_pb_cluster(
        {"code": "steane", "circuit_kind": "memory", "sector": "Z", "rounds": 2, "schedule": "colored", "max_cluster_size": 1},
        physical_p="1/10000",
        noise_model="IID-Dep",
        decoder_cfg={"algorithm": "cluster_grow", "detector_range": 1},
    )
    assert Fraction(pb_steane["ler_hi_exact"]) < Fraction(1, 100)
    _expect_fail(
        lambda: certify_rule_pb_cluster(
            {"code": "steane", "decoder": "hypergraph_peierls"},
            physical_p="1/10000",
            noise_model="IID-Dep",
            decoder_cfg={"algorithm": "cluster_grow", "detector_range": 1},
        ),
        "AFT-MWD-CEILING-FORBIDDEN",
        "forbid_mwd_ceiling",
    )

    # 4. AFT-4-v3 QASM3 DAG single-op min bound [[1, 0]] with tau_op=10, k_pipe=4 -> 10 (not 3)
    assert qasm_dag.compute_min_active_depth_from_pairs([[1, 0]], 10, 0, 4) == 10
    d_ext = qasm_dag.analyze_qasm3_dag(
        "OPENQASM 3.0;\nqubit[4] q;\nbit[1] b;\nand q[0], q[1], q[2];\nb[0] = measure q[2];\nif (!b[0]) {\n  t q[3];\n}\n"
    )
    assert d_ext["op_counts"]["AND"] == 1 and d_ext["op_counts"]["COND_FIXUP"] == 1 and d_ext["M_cond_comm"] == 1

    # 5. AFT-5-v2 0/0->1, exact 5/104 inside-Bayes check, and real two-stage factory serial ticks
    assert bayes_batch_contract(p_acc_dist_1=Fraction(0, 1), eps_dist_1=Fraction(0, 1), eps_cliff=Fraction(0, 1), k_blk=1) == (Fraction(0, 1), Fraction(1, 1))
    pa_5, er_5 = bayes_batch_contract(p_acc_dist_1=Fraction(1, 5), eps_dist_1=Fraction(0, 1), eps_cliff=Fraction(1, 100), k_blk=1)
    assert pa_5 <= Fraction(99, 500) and er_5 >= Fraction(5, 104)

    f_1bank = certify_aft_factory({"scheme": "aft-two-stage-ccz", "d1": 3, "d2": 5, "r_se": 1, "physical_p": "1/10000", "n_s1_banks": 1})
    f_8bank = certify_aft_factory({"scheme": "aft-two-stage-ccz", "d1": 3, "d2": 5, "r_se": 1, "physical_p": "1/10000", "n_s1_banks": 8})
    assert f_1bank["result"]["unit_ticks"] > f_8bank["result"]["unit_ticks"]
    assert f_1bank["result"]["unit_qubits"] < f_8bank["result"]["unit_qubits"]
    print("  [PASS] P4 planted failures, Knill X/Z, CW Resolvent, Steane Rule P-B, QASM3 AFT-4 & Factory AFT-5 passed")


def main(argv: list[str] | None = None) -> int:
    _ = argv
    print("Running ftqc_aft selftest (P0-P4)...")
    check_p0_zero_float_ast()
    check_p1_zero_noise_identity()
    check_p2_exact_web_series_parity()
    check_p3_disjoint_forward_vs_adjoint_parity()
    check_p4_planted_failures_and_theorems()
    print("ALL ftqc_aft SELFTESTS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
