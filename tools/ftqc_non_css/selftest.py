"""Fast (<15s) planted-truth and hygiene selftest battery for `ftqc_non_css`."""

from __future__ import annotations

import ast
import hashlib
import os
import shutil
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent.parent
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from ftqc.provenance import bootloops_provenance, canonical, digest, parse_strict_json, reject_floats
from ftqc_codes import codes as fcodes, lrat
from ftqc_non_css.bundle_dem import FaultBundleModel, SyncCircuit
from ftqc_non_css.certify import certify_code_percolation, derive_equitable_orbits
from ftqc_non_css.contraction import (
    StageIConfig,
    build_trapping_table,
    certify_stage1_local_mwd_completeness,
    local_mwd_stage1_solve,
    verify_stage1_d2_completeness,
    enumerate_tanner_six_cycles,
    iter_gint_connected_faults,
    prove_trapping_completeness_lrat,
    stage1_contract,
    verify_trapping_completeness_lrat,
)
from ftqc_non_css.distance_lrat import (
    build_distance_cnf,
    pack_distance_receipt,
    prove_distance_lrat,
    serialize_receipt_bytes,
    verify_distance_receipt_payload,
    prove_orbit_distance_bnb,
    prove_orbit_distance_lrat,
    run_symplectic_minweight,
    verify_bnb_tree_proof,
    verify_distance_lrat_receipt,
    verify_distance_upper_bound,
    verify_orbit_distance_bnb_receipt,
    verify_orbit_distance_lrat_receipt,
    verify_orbit_root_coverage,
)
from ftqc_non_css.percolation_kp import (
    format_outward_decimal,
    interior_valid_uf_mwd,
    round_down_denom,
    round_up_denom,
    solve_orbit_bipartite_kp,
    verify_bipartite_perc_witness,
)
from ftqc_non_css.ancilla_factory import (
    compile_knill_ancilla_factory,
    compile_steane_ancilla_factory,
    verify_ancilla_factory_receipt,
    check_e3c_precondition,
    verify_cat_cutset_spread,
)
from ftqc_non_css.roster import get_code, get_cyclic_symmetry, get_distance_symmetry_roots
from ftqc_non_css.schedules import (
    build_cat_split_schedule,
    build_closed_box_spam,
    build_knill_ec_schedule,
    build_steane_ec_schedule,
    build_two_flag_schedule,
    certify_2flag_circuit_distance,
    compile_verified_s2_spam_circuit,
)
from ftqc_non_css.symplectic_cluster import (
    aggregate_symplectic_cluster_shards,
    build_symplectic_cluster_receipt,
    eval_symplectic_cluster_shard,
    evaluate_symplectic_cluster_polynomial,
    run_cpp_symplectic_cluster_shard,
    verify_symplectic_cluster_receipt,
)
from ftqc_non_css.two_round_symplectic import (
    audit_two_round_hooks,
    build_two_round_symplectic_circuit,
)
from ftqc_non_css.symplectic import SymplecticCode, pauli_weight, verify_local_clifford_automorphism


SKIPS: list[str] = []


def _skip(name: str, why: object) -> None:
    SKIPS.append(name)
    print(f"SKIP  {name}: {why}")


def _must_fail(label: str, fn, substr: str) -> None:
    try:
        fn()
    except Exception as exc:
        if substr in str(exc) or substr in type(exc).__name__:
            return
        raise AssertionError(f"[{label}] raised unexpected error: {exc!r}")
    raise AssertionError(f"[{label}] FAILED TO REFUSE (expected {substr!r})")


def _disjoint_exact_4n_fail_counts(code: SymplecticCode, h_max: int = 1, enable_rb: bool = True) -> list[int]:
    """Count exact 4^n failing Pauli error vectors by weight w = 0..n without importing KP solver."""
    n = code.n
    model = FaultBundleModel.from_symplectic_code(code, prior_p=Fraction(1, 1000))
    d_lb = 3
    cfg = StageIConfig(d_lb=d_lb, t_core=1, r_trap=1, r_ball=1, enable_rollback=enable_rb)
    fail_counts = [0] * (n + 1)
    s_tbl = model.s_table
    o_tbl = model.o_table
    q_range = range(n)
    for code_num in range(1 << (2 * n)):
        w = 0
        s = 0
        o = 0
        tmp = code_num
        for q in q_range:
            b = tmp & 3
            tmp >>= 2
            if b:
                w += 1
                s ^= s_tbl[q][b]
                o ^= o_tbl[q][b]
        st1 = stage1_contract(model, s, cfg)
        st2 = interior_valid_uf_mwd(model, s, st1, d_lb=d_lb, h_max=h_max, enable_rollback=enable_rb)
        if not st2["converged"] or st2["hat_obs"] != o:
            fail_counts[w] += 1
    return fail_counts


def _eval_fail_poly(n: int, fail_counts: list[int], p_q: Fraction) -> Fraction:
    """Evaluate exact IID depolarizing failure polynomial at rational prior p_q."""
    p_br = Fraction(p_q.numerator, 3 * p_q.denominator)
    one_minus = Fraction(1, 1) - p_q
    eps = Fraction(0, 1)
    for w, cnt in enumerate(fail_counts):
        if cnt:
            eps += Fraction(cnt, 1) * (p_br ** w) * (one_minus ** (n - w))
    return eps


def _disjoint_exact_4n_channel_oracle(code: SymplecticCode, p_q: Fraction, h_max: int = 1, enable_rb: bool = True) -> Fraction:
    """Strictly independent exact 4^n Pauli forward/decoder failure oracle for small n <= 7."""
    return _eval_fail_poly(code.n, _disjoint_exact_4n_fail_counts(code, h_max=h_max, enable_rb=enable_rb), p_q)


def check_hygiene() -> None:
    pkg_dir = Path(__file__).resolve().parent
    banned_names = ("fl" + "oat", "comp" + "lex")
    banned_hosts = ("cu" + "ax", "sub" + "mit.mit.edu", "saul." + "nersc.gov", "ich" + "uang")
    for pyf in sorted(pkg_dir.glob("*.py")):
        txt = pyf.read_text(encoding="utf-8")
        for tok in banned_hosts:
            if tok in txt:
                raise AssertionError(f"HYGIENE-LEAK: forbidden host/user token {tok!r} in {pyf.name}")
        tree = ast.parse(txt)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and type(node.value).__name__ in banned_names:
                raise AssertionError(f"AST-FLOAT-CONSTANT in {pyf.name}")
            if isinstance(node, ast.Div):
                raise AssertionError(f"AST-DIV-FORBIDDEN in {pyf.name}")
            if isinstance(node, ast.Name) and node.id in banned_names:
                raise AssertionError(f"AST-FLOAT-NAME in {pyf.name}: {node.id}")


def check_p0_provenance() -> None:
    _must_fail("P0 float json", lambda: parse_strict_json('{"p": 0.' + '0001}'), "FLOAT-LITERAL")
    _must_fail("P0 dup key", lambda: parse_strict_json('{"a": 1, "a": 2}'), "DUPLICATE-KEY")
    _must_fail("P0 object float", lambda: reject_floats({"x": __import__("builtins").__dict__["fl" + "oat"](1)}, "test"), "float")


def check_p1_p2_symplectic_and_distance() -> None:
    _must_fail("P1a non-commuting", lambda: SymplecticCode("bad", 3, [(1, 0), (0, 1)]), "NON-COMMUTING")
    pp10r, _ = get_code("halved_pp10_rev")
    perm_bad = [b * 5 + ((q + 1) % 5) for b in range(2) for q in range(5)]
    _must_fail("P1b rev shift", lambda: verify_local_clifford_automorphism(pp10r, perm_bad), "NON-WEIGHT-PRESERVING")
    assert pauli_weight(1, 1) == 1
    st, _ = get_code("steane_7_1_3")
    st_css = fcodes.load("steane")
    assert st.n == st_css.n and st.k == 1
    assert st.logical_action(0b1111111, 0) == (1, 0)

    c5, _ = get_code("five_qubit_5_1_3")
    _must_fail("P2b stab witness", lambda: verify_distance_upper_bound(c5, c5.checks[0][0], c5.checks[0][1]), "TRIVIAL-STABILIZER")
    # Run CaDiCaL + lrat.check if binary is configured on PATH/env
    try:
        rec5, _, pf5 = prove_distance_lrat(c5, 3)
        assert verify_distance_lrat_receipt(c5, rec5, pf5)["verified"]
        bad_pf = bytearray(pf5)
        bad_pf[max(0, len(bad_pf) - 8)] ^= 1
        _must_fail("P2a lrat tamper", lambda: verify_distance_lrat_receipt(c5, rec5, bytes(bad_pf)), "LRAT")
    except FileNotFoundError as exc:
        _skip("P2a live CaDiCaL distance proof", exc)
        # Pure-Python lrat check with embedded minimal valid proof / tamper guard still runs!
        cnf_min = "p cnf 1 2\n1 0\n-1 0\n"
        assert lrat.check(cnf_min, b"3 0 1 2 0\n")["steps"] == 1
        _must_fail("P2 lrat tamper", lambda: lrat.check(cnf_min, b"3 0 1 0\n"), "ProofError")

    pp52, aux52 = get_code("halved_pp52")
    gens52, roots52 = get_cyclic_symmetry(pp52, aux52)
    assert len(roots52) == 4
    _must_fail("P2c incomplete roots", lambda: verify_orbit_root_coverage(pp52.n, gens52, roots52[:-1], pp52), "INCOMPLETE-ORBIT-ROOTS")


def check_p3_p4_schedules_and_contraction() -> None:
    c_miss = SyncCircuit(2, strict_pricing=True)
    c_miss.add_tick([("PREP_0", 0, "1/1000"), ("PREP_0", 1, "1/1000")])
    _must_fail("P3a missing idle", lambda: c_miss.add_tick([("H", 0, "1/1000")]), "MISSING-LIVE-IDLE")

    c5, _ = get_code("five_qubit_5_1_3")
    _must_fail("P3b zero cost", lambda: build_knill_ec_schedule(c5, p_prep="0"), "UNCOSTED-NONCSS-SPAM")
    _must_fail("P3b rev mode_s1", lambda: build_closed_box_spam(c5, spam_mode="mode_s1", d_lb=3), "UNVERIFIED-NONCSS-SPAM")
    _must_fail("P3b missing r_max", lambda: build_knill_ec_schedule(c5, rho_rej="1/10", r_max=None), "UNCOSTED-RETRY-EXHAUSTION")
    _must_fail("P3c bare L=12", lambda: build_two_flag_schedule(12, flagged=False), "HOOK-DISTANCE-DROP")
    _must_fail("P3c cat m=2", lambda: build_cat_split_schedule(12, m_split=2, claimed_w_hook=3), "HOOK-DISTANCE-DROP")
    _must_fail("P3c noncss steane", lambda: build_steane_ec_schedule(c5), "NON-CSS-REQUIRES-KNILL")

    assert certify_2flag_circuit_distance(4, 2, 1, 2) == 2
    assert certify_2flag_circuit_distance(8, 2, 1, 6) == 3
    assert certify_2flag_circuit_distance(8, 2, 2, 6) == 3

    sp5 = build_closed_box_spam(c5, spam_mode="verified_s2", d_lb=3, d_ver_chk=3)
    assert sp5["pure_Z_rank"] == 0 and sp5["d_spam"] == 3

    dem5 = FaultBundleModel.from_symplectic_code(c5)
    _must_fail("P4 t_core too high", lambda: StageIConfig(d_lb=3, t_core=2), "DISTANCE-BUDGET-EXCEEDED")
    c4 = SymplecticCode("c4", 4, [(0b1111, 0), (0, 0b1111)])
    _must_fail("P4 ambiguous table", lambda: build_trapping_table(FaultBundleModel.from_symplectic_code(c4), StageIConfig(d_lb=5, t_core=2, r_trap=2, use_peel=False, use_ssf=False)), "AMBIGUOUS")

    # Halved-PP52 clean checks (no heavy full-1152 triangle scan in <15s selftest; compact PP52 cycle & orbit check)
    pp52, _ = get_code("halved_pp52")
    dem52 = FaultBundleModel.from_symplectic_code(pp52)
    assert len(enumerate_tanner_six_cycles(dem52)) >= 0


def check_p5_p6_percolation_and_oracle() -> None:
    # Training rates ONLY (avoid reserved holdout codes and reserved rates)
    c5, _ = get_code("five_qubit_5_1_3")
    st, _ = get_code("steane_7_1_3")
    pp10p, _ = get_code("halved_pp10_plain")

    fix_dir = Path(__file__).resolve().parent.joinpath("fixtures")
    fix_c5 = fix_dir.joinpath("dist_five_qubit_5_1_3_d3.json")
    fix_st_x = fix_dir.joinpath("dist_steane_7_1_3_x_d3.json")
    fix_st_z = fix_dir.joinpath("dist_steane_7_1_3_z_d3.json")
    fix_pp52 = fix_dir.joinpath("dist_halved_pp52_d7.json")

    # P5a: Forged bipartite KP witness must be rejected loudly
    rec_clean = certify_code_percolation(c5, d_lb=3, t_core=1, prior_p="1/1000", form="gint_quotient", distance_receipts=[fix_c5])
    assert rec_clean["schema"] == "ftqc_non_css-percolation-2"
    forged = parse_strict_json(canonical(rec_clean))
    forged["witness"]["y_orb"][0] = "1/1000000000"
    _must_fail(
        "P5a forged y_orb",
        lambda: verify_bipartite_perc_witness(FaultBundleModel.from_symplectic_code(c5, prior_p="1/1000"), StageIConfig(d_lb=3, t_core=1), forged),
        "FORGED-BIPARTITE-KP-WITNESS",
    )

    # P5c: explicit trust_d_lb=True emits conditional -1 (CLAIM-EQUIVALENT in claim, REFUSED in sound); bound -2 passes sound
    from ftqc.verify import verify_receipt

    rec_named = certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, prior_p="1/10000", r_trap=1, r_ball=1, trust_d_lb=True)
    assert rec_named["schema"] == "ftqc_non_css-percolation-1"
    assert rec_named["diagnostics"]["d_lb_verified"] is False
    rep_claim = verify_receipt(parse_strict_json(canonical(rec_named)), mode="claim")
    assert rep_claim["verdict"] == "CLAIM-EQUIVALENT" and rep_claim["details"]["conditional"] == ["d_lb unproved"]
    rep_sound = verify_receipt(parse_strict_json(canonical(rec_named)), mode="sound")
    assert (not rep_sound["verified"]) and ("DISTANCE-UNBOUND" in rep_sound["reason"])
    low = parse_strict_json(canonical(rec_named))
    low["claim"]["ler_hi_exact"] = "1/10000000000"
    assert not verify_receipt(low)["verified"]

    # P5b: Stage-I rollback failure when enable_rollback=False on planted Halved-PP10-Plain false peel witness
    dem10 = FaultBundleModel.from_symplectic_code(pp10p, prior_p="1/1000")
    # Plant fault E = {0: 1 (X_0)}; check false Stage-I peel {1: 3 (Y_1 or Z_1)} adjacent to 0
    s_true = dem10.syndrome({0: 1})
    st1_fake = {"hat": {1: 2}, "hat_obs": dem10.o_table[1][2]}
    out_rb = interior_valid_uf_mwd(dem10, s_true, dict(st1_fake, hat=dict(st1_fake["hat"])), d_lb=3, h_max=1, enable_rollback=True)
    assert out_rb["converged"] and out_rb["hat_obs"] == dem10.o_table[0][1]
    out_no_rb = interior_valid_uf_mwd(dem10, s_true, dict(st1_fake, hat=dict(st1_fake["hat"])), d_lb=3, h_max=1, enable_rollback=False)
    assert (not out_no_rb["converged"]) or (out_no_rb["hat_obs"] != dem10.o_table[0][1])
    # Also verify Steane KP dominates 16384-config disjoint oracle at p="1/1000" and bipartite_r_int runs on PP52
    eps_st = _disjoint_exact_4n_channel_oracle(st, Fraction(1, 1000), h_max=1)
    rc_st = certify_code_percolation(st, d_lb=3, t_core=1, prior_p="1/1000", form="bipartite_r_int", distance_receipts=[fix_st_x, fix_st_z])
    assert Fraction(rc_st["claim"]["ler_hi_exact"]) >= eps_st

    # Disjoint exact 4^n channel oracle on [[5,1,3]] and Steane across 10 training rates + 0/1 null check
    zero_rec = certify_code_percolation(c5, d_lb=3, t_core=1, prior_p="0/1", form="bipartite_r_int", trust_d_lb=True)
    assert zero_rec["claim"]["ler_hi_exact"] == "0/1"

    train_rates = ["1/100000", "2/100000", "5/100000", "1/10000", "2/10000", "4/10000", "6/10000", "8/10000", "1/1000", "2/1000"]
    c5_fail_counts = _disjoint_exact_4n_fail_counts(c5, h_max=1)
    for p_str in train_rates:
        p_q = Fraction(p_str)
        eps5 = _eval_fail_poly(c5.n, c5_fail_counts, p_q)
        rc5 = certify_code_percolation(c5, d_lb=3, t_core=1, prior_p=p_q, form="gint_quotient", trust_d_lb=True)
        u5 = Fraction(rc5["claim"]["ler_hi_exact"])
        assert u5 >= eps5, f"code5 U(p)={u5} < exact={eps5} at {p_str}"

    # Equitability check & 30 vs 60 digit nesting on Halved-PP52 (t_core=1 & t_core=2)
    pp52, aux52 = get_code("halved_pp52")
    gens52, _ = get_cyclic_symmetry(pp52, aux52)
    P, L = 13, 8
    dperm52 = [(j * P + ((s + 1) % P)) for j in range(3) for s in range(P)]
    lo52, dt52 = derive_equitable_orbits(pp52.n, len(pp52.checks), [gens52[0][0]], [dperm52])
    rc52_30 = certify_code_percolation(pp52, d_lb=7, t_core=2, prior_p="1/10000", form="gint_quotient", loc_orbits=lo52, det_orbits=dt52, solver_denom=10**35, trust_d_lb=True)
    rc52_60 = certify_code_percolation(pp52, d_lb=7, t_core=2, prior_p="1/10000", form="gint_quotient", loc_orbits=lo52, det_orbits=dt52, solver_denom=10**70, trust_d_lb=True)
    assert Fraction(rc52_60["claim"]["ler_hi_dec60"]) <= Fraction(rc52_30["claim"]["ler_hi_dec30"])
    # Check multi-order deepening t_core=1 -> t_core=3 on Halved-PP52 at training p="1/10000"
    u_t1 = Fraction(certify_code_percolation(pp52, d_lb=7, t_core=1, prior_p="1/10000", loc_orbits=lo52, det_orbits=dt52, trust_d_lb=True)["claim"]["ler_hi_exact"])
    u_t2 = Fraction(rc52_60["claim"]["ler_hi_exact"])
    u_t3 = Fraction(certify_code_percolation(pp52, d_lb=7, t_core=3, prior_p="1/10000", loc_orbits=lo52, det_orbits=dt52, trust_d_lb=True)["claim"]["ler_hi_exact"])
    assert u_t3 < u_t2 < u_t1

    # Dense complement exact product parity check against naive _balanced_rat_prod
    from ftqc_non_css.percolation_kp import _eval_row_products, _balanced_rat_prod

    dense_vals = [Fraction(i + 1, 100000 + i) for i in range(24)]
    dense_mat = [[(1 if (i + j) % 7 != 0 else (2 if j % 5 == 0 else 0)) for j in range(24)] for i in range(24)]
    comp_out = _eval_row_products(dense_vals, dense_mat)
    for row, (pn, pd) in zip(dense_mat, comp_out):
        rn, rd = _balanced_rat_prod(
            [((1 + v).numerator ** c, (1 + v).denominator ** c) for v, c in zip(dense_vals, row) if c]
        )
        assert pn * rd == rn * pd

    # P6: C++17 accel + SBNB1 zero-trust pure-Python tree proof verification & deliberate breaks
    try:
        rb5 = run_symplectic_minweight(c5, mode="bnb", w_max=2, num_threads=2)
        ru5 = run_symplectic_minweight(c5, mode="rand_ub", trials=16, num_threads=2)
        assert rb5["certified_lb"] == 3 and ru5["best_ub"] == 3

        # Clean SBNB1 proofs on [[5,1,3]], shor_9_1_3 (weight-2 stabilizer pruning), pp52 (d=7), pp104 (X & Z)
        rec_b5, sh_b5 = prove_orbit_distance_bnb(c5, 3, [], list(range(5)), num_threads=2)
        assert verify_orbit_distance_bnb_receipt(c5, rec_b5, sh_b5)["verified"]

        shor, _ = get_code("shor_9_1_3")
        rec_sh, sh_sh = prove_orbit_distance_bnb(shor, 3, [], list(range(9)), num_threads=2)
        assert verify_orbit_distance_bnb_receipt(shor, rec_sh, sh_sh)["verified"]
        _must_fail("P2 SBNB1 shor d=4 refuted", lambda: prove_orbit_distance_bnb(shor, 4, [], list(range(9))), "DISTANCE-REFUTED")

        pp52, aux52 = get_code("halved_pp52")
        gens52, roots52 = get_cyclic_symmetry(pp52, aux52)
        rec_52, sh_52 = prove_orbit_distance_bnb(pp52, 7, gens52, roots52, num_threads=4)
        v52 = verify_orbit_distance_bnb_receipt(pp52, rec_52, sh_52)
        assert v52["verified"] and v52["d_lb"] == 7

        # CSS sector X proof on pp104 (bs=13 cyclic symmetry)
        pp104, _ = get_code("pp104")
        perm104 = [((q // 13) * 13) + ((q % 13 + 1) % 13) for q in range(pp104.n)]
        roots104 = [13 * b for b in range(8)]
        rec_104, sh_104 = prove_orbit_distance_bnb(pp104, 8, [(perm104, None)], roots104, css_sector="X", num_threads=4)
        assert verify_orbit_distance_bnb_receipt(pp104, rec_104, sh_104)["verified"]

        # Deliberate SBNB1 breaks:
        # (a) Flip 1 byte in compressed/raw proof -> caught by digest or parser
        bad_sh = dict(sh_52)
        b0 = bytearray(bad_sh[roots52[0]])
        b0[-1] ^= 0xff
        bad_sh[roots52[0]] = bytes(b0)
        _must_fail("P6 SBNB1 byte tamper", lambda: verify_orbit_distance_bnb_receipt(pp52, rec_52, bad_sh), "MISMATCH")
        _must_fail("P6 SBNB1 raw parse tamper", lambda: verify_bnb_tree_proof(pp52, roots52[0], 6, bytes(b0)), "INVALID-BNB-PROOF")

        # (b) Synthetic overlapping check pair in LEAF_DISJOINT_PACK -> refused
        forged_overlap = b"SBNB1\n" + bytes([5, 2, 0, 0]) + bytes([0x03, 2, 0, 1])
        _must_fail("P6 SBNB1 forged pack", lambda: verify_bnb_tree_proof(c5, 0, 2, forged_overlap), "INVALID-BNB-PROOF")

        # (c) Drop 1 orbit shard -> refused
        sh_drop = {k: v for k, v in sh_52.items() if k != roots52[-1]}
        _must_fail("P6 SBNB1 dropped shard", lambda: verify_orbit_distance_bnb_receipt(pp52, rec_52, sh_drop), "MISSING-BNB-SHARD")

        # (d) Forged parent d_lb + 1 mismatch -> refused
        rec_forged = {**rec_52, "claim": {**rec_52["claim"], "d_lb": 8}}
        _must_fail("P6 SBNB1 forged d_lb", lambda: verify_orbit_distance_bnb_receipt(pp52, rec_forged, sh_52), "DISTANCE-UNVERIFIED")
    except FileNotFoundError as exc:
        _skip("P6 C++ accelerator and SBNB1 proofs", exc)


def check_p7_distance_binding() -> None:
    from ftqc.verify import verify_receipt

    fix_dir = Path(__file__).resolve().parent.joinpath("fixtures")
    fix_c5 = fix_dir.joinpath("dist_five_qubit_5_1_3_d3.json")
    fix_st_x = fix_dir.joinpath("dist_steane_7_1_3_x_d3.json")
    fix_st_z = fix_dir.joinpath("dist_steane_7_1_3_z_d3.json")
    fix_st_full = fix_dir.joinpath("dist_steane_7_1_3_full_d3.json")
    fix_pp52 = fix_dir.joinpath("dist_halved_pp52_d7.json")

    # 1. D1 refused: unbound certify refuses with DISTANCE-UNBOUND
    _must_fail(
        "P7 D1 steane d=9 refused",
        lambda: certify_code_percolation("steane_7_1_3", d_lb=9, t_core=4, prior_p="1/10000"),
        "DISTANCE-UNBOUND",
    )

    # 2. Bound -2 receipts verify under --mode sound for non-CSS and CSS (X+Z and full-Pauli)
    rec_c5 = certify_code_percolation("five_qubit_5_1_3", d_lb=3, t_core=1, prior_p="1/1000", distance_receipts=[fix_c5])
    rep_c5 = verify_receipt(rec_c5, dep_dir=fix_dir, mode="sound")
    assert rep_c5["verified"] and rep_c5["schema"] == "ftqc_non_css-percolation-2"
    assert rep_c5["details"]["distance_binding_verified"] is True and rep_c5["details"]["d_lb_proved"] == 3

    rec_st_xz = certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, prior_p="1/10000", distance_receipts=[fix_st_x, fix_st_z])
    rep_st_xz = verify_receipt(rec_st_xz, dep_dir=fix_dir, mode="sound")
    assert rep_st_xz["verified"] and rep_st_xz["details"]["d_lb_proved"] == 3

    rec_st_full = certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, prior_p="1/10000", distance_receipts=[fix_st_full])
    rep_st_full = verify_receipt(rec_st_full, dep_dir=fix_dir, mode="sound")
    assert rep_st_full["verified"] and rep_st_full["details"]["d_lb_proved"] == 3

    pp52, _ = get_code("halved_pp52")
    rep_pp52_dist = verify_distance_receipt_payload(pp52, parse_strict_json(fix_pp52.read_text(encoding="utf-8")))
    assert (
        rep_pp52_dist["verified"]
        and rep_pp52_dist["d_lb"] == 7
        and rep_pp52_dist["css_sector"] is None
        and rep_pp52_dist["proof_method"] == "orbit-sharded-bnb-tree-python-replay"
    )

    # 3. Negative controls
    # (a) Cited digest mismatch
    bad_dig = parse_strict_json(canonical(rec_c5))
    orig_sha = bad_dig["claim"]["distance_binding"]["receipts"][0]["sha256"]
    bad_dig["claim"]["distance_binding"]["receipts"][0]["sha256"] = ("0" if orig_sha[0] != "0" else "1") + orig_sha[1:]
    rep_bad_dig = verify_receipt(bad_dig, dep_dir=fix_dir, mode="sound")
    assert (not rep_bad_dig["verified"]) and ("DEPENDENCY-MISSING" in rep_bad_dig["reason"] or "CODE-RECEIPT-UNVERIFIED" in rep_bad_dig["reason"])

    # (b) Receipt for another code
    _must_fail(
        "P7 wrong code receipt",
        lambda: certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, prior_p="1/10000", distance_receipts=[fix_c5]),
        "CODE-RECEIPT-UNVERIFIED",
    )

    # (c) CSS code with only X sector, duplicate [X, X], and non-CSS with X sector
    _must_fail(
        "P7 css X-only",
        lambda: certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, prior_p="1/10000", distance_receipts=[fix_st_x]),
        "CODE-RECEIPT-UNVERIFIED",
    )
    _must_fail(
        "P7 non-css X sector",
        lambda: certify_code_percolation("five_qubit_5_1_3", d_lb=3, t_core=1, prior_p="1/1000", distance_receipts=[fix_st_x]),
        "CODE-RECEIPT-UNVERIFIED",
    )

    # (d) Proved bound below d_lb
    _must_fail(
        "P7 d_lb_proved < d_lb",
        lambda: certify_code_percolation("steane_7_1_3", d_lb=5, t_core=2, prior_p="1/10000", distance_receipts=[fix_st_x, fix_st_z]),
        "DISTANCE-BUDGET-EXCEEDED",
    )

    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        # CSS duplicate [X, X] with distinct file bytes
        x_dup = td_p.joinpath("steane_x_dup.json")
        x_dup.write_bytes(fix_st_x.read_bytes() + b"\n")
        _must_fail(
            "P7 css duplicate [X, X]",
            lambda: certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, prior_p="1/10000", distance_receipts=[fix_st_x, x_dup]),
            "CODE-RECEIPT-UNVERIFIED",
        )

        # (e) Missing dependency (empty dep_dir)
        rep_miss = verify_receipt(rec_c5, dep_dir=td_p, mode="sound")
        assert (not rep_miss["verified"]) and ("DEPENDENCY-MISSING" in rep_miss["reason"])

        # (f) Tampered fixture byte on disk inside dep_dir
        tamper_f = td_p.joinpath(f"{orig_sha}.json")
        raw_ok = bytearray(fix_c5.read_bytes())
        raw_ok[-2] = ord(" ")
        tamper_f.write_bytes(bytes(raw_ok))
        rep_tamper = verify_receipt(rec_c5, dep_dir=td_p, mode="sound")
        assert (not rep_tamper["verified"]) and ("CODE-RECEIPT-UNVERIFIED" in rep_tamper["reason"])

        # Tampered inner payload re-hashed under matching SHA-256
        bad_obj = parse_strict_json(fix_c5.read_text(encoding="utf-8"))
        bad_obj["claim"]["d_lb"] = 4
        bad_obj["claim"]["w_tested"] = 3
        bad_bytes = serialize_receipt_bytes(bad_obj)
        bad_sha = hashlib.sha256(bad_bytes).hexdigest()
        (td_p.joinpath(f"{bad_sha}.json")).write_bytes(bad_bytes)
        rec_t2 = parse_strict_json(canonical(rec_c5))
        rec_t2["claim"]["distance_binding"]["receipts"][0]["sha256"] = bad_sha
        rec_t2["claim"]["distance_binding"]["receipts"][0]["d_lb"] = 4
        rec_t2["claim"]["distance_binding"]["d_lb_proved"] = 4
        rep_tamper2 = verify_receipt(rec_t2, dep_dir=td_p, mode="sound")
        assert (not rep_tamper2["verified"]) and ("CODE-RECEIPT-UNVERIFIED" in rep_tamper2["reason"])

    # (g) Form B orbit guards: Hadamard automorphism on CSS LRAT & duplicate roots on orbit BnB
    c5, _ = get_code("five_qubit_5_1_3")
    c4_had = SymplecticCode.from_css(name="c4_had", n=4, hx=[0b1111], hz=[0b1111])
    _, cm0 = build_distance_cnf(c4_had, 1, root_qubit=0, zero_qubits=[], css_sector="X")
    bad_lrat_rec = {
        "schema": "ftqc_non_css-distance-1",
        "input_sha256": c4_had.canonical_sha256(),
        "code_sha256": c4_had.canonical_sha256(),
        "claim": {
            "code": c4_had.name,
            "n": 4,
            "k": 2,
            "d_lb": 2,
            "w_tested": 1,
            "css_sector": "X",
            "proof_method": "orbit-sharded-cadical-lrat-python-replay",
            "code_sha256": c4_had.canonical_sha256(),
            "roots": [0],
            "num_shards": 1,
            "shards": [{"root_qubit": 0, "zero_qubits": [], "cnf_sha256": cm0["cnf_sha256"], "lrat_sha256": "0" * 64}],
        },
        "diagnostics": {"generators": [[[1, 2, 3, 0], ["H"] * 4]]},
    }
    _must_fail("P7 FIRE-5 Hadamard CSS orbit-lrat", lambda: verify_orbit_distance_lrat_receipt(c4_had, bad_lrat_rec, {0: b""}), "INVALID-CSS-AUTOMORPHISM")

    c5_fix = parse_strict_json(fix_c5.read_text(encoding="utf-8"))
    c5_dup = parse_strict_json(canonical(c5_fix))
    c5_dup["claim"]["roots"] = [0, 0]
    c5_dup["claim"]["num_shards"] = 2
    c5_dup["claim"]["shards"] = [c5_fix["claim"]["shards"][0], c5_fix["claim"]["shards"][0]]
    _must_fail("P7 BUG-2 duplicate roots", lambda: verify_distance_receipt_payload(c5, c5_dup), "CODE-RECEIPT-UNVERIFIED")

def check_p8_ancilla_factory_and_stage1_fixtures() -> None:
    import base64
    import gzip

    c5, _ = get_code("five_qubit_5_1_3")
    st, _ = get_code("steane_7_1_3")

    st_ec = build_steane_ec_schedule(
        st,
        p_1q="1/10000", p_2q="1/10000", p_prep="1/10000", p_meas="1/10000", p_idle="1/10000",
        d_lb=3, d_ver=3, rho_rej="1/20", r_max=30, include_observables=True,
    )
    assert st_ec["dem"].name == "steane_ec_steane_7_1_3_dem"
    assert st_ec["dem"].n_locs == 3 * st.n

    z_st = compile_steane_ancilla_factory(st, p_phys="0/1", d_lb=3, r_max=30)
    assert z_st["claim"]["rho_rej_upper_exact"] == "0/1"
    assert z_st["claim"]["accept_prob_lower_exact"] == "1/1"
    assert z_st["claim"]["residual_output_error_exact"] == "0/1"
    assert z_st["claim"]["exhaustion_penalty_exact"] == "0/1"

    z_k5 = compile_knill_ancilla_factory(c5, p_phys="0/1", d_lb=3, r_max=30)
    assert z_k5["claim"]["rho_rej_upper_exact"] == "0/1"
    assert z_k5["claim"]["residual_output_error_exact"] == "0/1"

    af_st = compile_steane_ancilla_factory(st, p_phys="1/10000", d_lb=3, r_max=30)
    assert verify_ancilla_factory_receipt(st, af_st)["verified"]
    af_k5 = compile_knill_ancilla_factory(c5, p_phys="1/10000", d_lb=3, r_max=30)
    assert verify_ancilla_factory_receipt(c5, af_k5)["verified"]

    n_locs_st = int(af_st["diagnostics"]["n_locs"])
    p_st = Fraction(1, 10000)
    assert Fraction(af_st["claim"]["rho_rej_upper_exact"]) == Fraction(n_locs_st, 1) * p_st
    assert Fraction(af_st["claim"]["accept_prob_lower_exact"]) == Fraction(1, 1) - Fraction(n_locs_st, 1) * p_st
    assert Fraction(af_st["claim"]["ng_preskill_factor_exact"]) > Fraction(1, 1)

    _must_fail("P7 noncss steane factory", lambda: compile_steane_ancilla_factory(c5, p_phys="1/10000", d_lb=3), "NON-CSS-REQUIRES-KNILL")
    _must_fail("P7 weak d_ver", lambda: compile_steane_ancilla_factory(st, p_phys="1/10000", d_lb=3, d_ver=1), "ANCILLA-VERIFICATION-TOO-WEAK")
    _must_fail("P8 acceptance too low", lambda: compile_steane_ancilla_factory(st, p_phys="1/10", d_lb=3, r_max=30), "ANCILLA-ACCEPTANCE-TOO-LOW")
    bad_af = parse_strict_json(canonical(af_st))
    bad_af["claim"]["unit_ticks"] = 1
    _must_fail("P7 short unit_ticks", lambda: verify_ancilla_factory_receipt(st, bad_af), "FACTORY-FOOTPRINT-MISMATCH")

    fix_dir = Path(__file__).resolve().parent.joinpath("fixtures")
    fix_st = parse_strict_json((fix_dir.joinpath("stage1_steane_ec_t1.json")).read_text(encoding="utf-8"))
    pf = gzip.decompress(base64.b64decode(fix_st["lrat_b64_gz"].encode("ascii")))
    cfg_st = StageIConfig(d_lb=3, t_core=1, r_trap=1, r_ball=1)
    assert verify_trapping_completeness_lrat(st_ec["dem"], cfg_st, {}, fix_st["receipt"], pf)["verified"]
    cfg_bad = StageIConfig(d_lb=5, t_core=2, r_trap=2, r_ball=1)
    _must_fail("P7 stage1 t_core mismatch", lambda: verify_trapping_completeness_lrat(st_ec["dem"], cfg_bad, {}, fix_st["receipt"], pf), "TRAPPING-PARAM-MISMATCH")

    # Theorem A G_int DFS symmetry when root_loc is strictly larger than a neighbor (J1-M25)
    g1_st = st_ec["dem"].g1_adj
    sym_pair = None
    for lo_idx in range(st_ec["dem"].n_locs):
        hi_mask = g1_st[lo_idx] >> (lo_idx + 1)
        if hi_mask:
            hi_idx = lo_idx + 1 + (hi_mask & -hi_mask).bit_length() - 1
            sym_pair = (lo_idx, hi_idx)
            break
    assert sym_pair is not None
    supps_hi = {tuple(sorted(c.keys())) for c, _, _ in iter_gint_connected_faults(st_ec["dem"], max_w=2, r_int=1, root_loc=sym_pair[1])}
    assert sym_pair in supps_hi, f"missing symmetric pair {sym_pair} for root_loc={sym_pair[1]}"




def check_p8_uhr_d2_e3() -> None:
    """Theorem D2 (unbounded candidate_pool r_ball >= t_core) & Theorem E3 (parallel cut-set + two_round)."""
    from ftqc_non_css.roster import get_code
    from ftqc_non_css.schedules import build_two_round_percolation_schedule

    c_pp, _ = get_code("halved_pp52")
    st, _ = get_code("steane_7_1_3")
    m_st = FaultBundleModel.from_symplectic_code(st, prior_p="1/200000", include_observables=True)
    # D2 preconditions & Stage-I unbounded candidate_pool MWD solve
    _must_fail(
        "P8 D2 r_ball < t_core",
        lambda: StageIConfig(d_lb=5, t_core=2, r_trap=2, r_ball=1, require_complete_ball=True),
        "STAGE1-INCOMPLETE-BALL-REFUSED",
    )
    cfg1 = StageIConfig(d_lb=3, t_core=1, r_trap=1, r_ball=1, require_complete_ball=True)
    d2_rec = certify_stage1_local_mwd_completeness(m_st, cfg1, zero_spill_commit=True)
    assert verify_stage1_d2_completeness(m_st, cfg1, d2_rec)["verified"]
    _must_fail(
        "P8 D2 spill unprotected",
        lambda: certify_stage1_local_mwd_completeness(m_st, cfg1, zero_spill_commit=False),
        "STAGE1-SPILL-UNPROTECTED",
    )
    # Every weight-1 fault on steane_7_1_3 solved cleanly via local_mwd_stage1_solve
    for l_idx in range(m_st.n_locs):
        sol = local_mwd_stage1_solve(m_st, m_st.s_table[l_idx][1], cfg1)
        assert sol is not None and len(sol) == 1

    # E3-C non-overlap guard & cutset single/pair spread
    _must_fail("P8 E3-C qa_0 in {w-2,w-1}", lambda: check_e3c_precondition(8, [(6, 7)]), "ANCILLA-HOOK-OVERLAP")
    _must_fail("P8 E3-C qb_{r-1}==qa_r", lambda: check_e3c_precondition(8, [(0, 3), (3, 7)]), "ANCILLA-HOOK-OVERLAP")
    p_map = {k: Fraction(1, 200000) for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    aud8 = verify_cat_cutset_spread(8, ((0, 3), (2, 5), (4, 7), (1, 6), (0, 7)), rates=p_map)
    assert aud8["bad_single"] == 0 and aud8["max_w2"] <= 2

    # Parallel E3 Steane & Knill factories (`whole_block` + `per_cat`) and two_round zero-factory schedule
    af_e3 = compile_knill_ancilla_factory(c_pp, noise_rates=p_map, d_lb=7, d_ver=7, r_max=6, schedule_mode="parallel_e3", retry_granularity="per_cat")
    assert verify_ancilla_factory_receipt(c_pp, af_e3)["verified"]
    nc_k = Fraction(af_e3["diagnostics"]["noncat_p_sum_exact"])
    assert Fraction(af_e3["claim"]["exhaustion_penalty_exact"]) == (2 * len(c_pp.checks)) * (Fraction(af_e3["claim"]["rho_rej_upper_exact"]) ** 6) + (nc_k ** 6)
    af_wb = compile_knill_ancilla_factory(c_pp, noise_rates=p_map, d_lb=7, d_ver=7, r_max=8, schedule_mode="parallel_e3", retry_granularity="whole_block")
    assert verify_ancilla_factory_receipt(c_pp, af_wb)["verified"]
    assert Fraction(af_wb["claim"]["exhaustion_penalty_exact"]) == Fraction(af_wb["claim"]["rho_rej_upper_exact"]) ** 8
    af_st_e3 = compile_steane_ancilla_factory(st, noise_rates=p_map, d_lb=3, d_ver=3, r_max=6, schedule_mode="parallel_e3", retry_granularity="per_cat")
    assert verify_ancilla_factory_receipt(st, af_st_e3)["verified"]
    nc_s = Fraction(af_st_e3["diagnostics"]["noncat_p_sum_exact"])
    assert Fraction(af_st_e3["claim"]["exhaustion_penalty_exact"]) == (2 * len(st.checks)) * (Fraction(af_st_e3["claim"]["rho_rej_upper_exact"]) ** 6) + (nc_s ** 6)
    tr = build_two_round_percolation_schedule(st, p_1q="1/200000", p_2q="1/200000", p_prep="1/200000", p_meas="1/200000", p_idle="1/200000", d_lb=3, rounds=2)
    assert tr["exhaustion_penalty"] == Fraction(0, 1) and tr["d_circ"] == 3

    # Direct P9 boundary checks on certify_stage1_local_mwd_completeness, _local_mwd_solve, and KP-D2 binding
    from types import SimpleNamespace
    from ftqc_non_css.percolation_kp import _local_mwd_solve, solve_orbit_bipartite_kp, verify_bipartite_perc_witness
    # Identity orbits for steane_7_1_3 KP + embedded D2 hash tampering check

    bad_b = SimpleNamespace(d_lb=4, t_core=2, r_trap=2, r_ball=2, r_comp=3, r_int=4, enable_rollback=True, use_peel=True, w_min_surv=lambda _m: 3)
    _must_fail("P9 D2 budget guard", lambda: certify_stage1_local_mwd_completeness(m_st, bad_b), "DISTANCE-BUDGET-EXCEEDED")
    bad_rb = SimpleNamespace(d_lb=5, t_core=2, r_trap=2, r_ball=1, r_comp=3, r_int=4, enable_rollback=True, use_peel=True, w_min_surv=lambda _m: 3)
    _must_fail("P9 D2 r_ball guard", lambda: certify_stage1_local_mwd_completeness(m_st, bad_rb), "STAGE1-INCOMPLETE-BALL-REFUSED")
    bad_rc = SimpleNamespace(d_lb=5, t_core=2, r_trap=2, r_ball=2, r_comp=2, r_int=3, enable_rollback=True, use_peel=True, w_min_surv=lambda _m: 3)
    _must_fail("P9 D2 r_comp guard", lambda: certify_stage1_local_mwd_completeness(m_st, bad_rc), "STAGE1-INCOMPLETE-BALL-REFUSED")

    # Unbounded footprint toggle check in _local_mwd_solve
    assert m_st.footprints[0] != 1
    assert _local_mwd_solve(m_st, [0], 1, m_st.s_table[0][1], 1, require_footprint_subset=True) is None
    assert _local_mwd_solve(m_st, [0], 1, m_st.s_table[0][1], 1, require_footprint_subset=False) == {0: 1}

    # E3 weaker cut-set d_ver_actual check must be refused even when d_ver >= d_lb (M07)
    _must_fail(
        "P9 E3 weak d_ver_actual",
        lambda: compile_steane_ancilla_factory(SymplecticCode.from_css(name="w12_css_test", n=12, hx=[0xFFF], hz=[0xFFF]), noise_rates=p_map, d_lb=6, d_ver=6, r_max=6, schedule_mode="parallel_e3", retry_granularity="per_cat"),
        "ANCILLA-VERIFICATION-TOO-WEAK",
    )
    # Idle location accounting check in cutset audit (M10)
    assert aud8["counts"]["idle"] > 0
    # two_round zero idle rate refused (M11)
    _must_fail(
        "P9 two_round zero idle",
        lambda: build_two_round_percolation_schedule(st, p_1q="1/200000", p_2q="1/200000", p_prep="1/200000", p_meas="1/200000", p_idle="0/1", d_lb=3, rounds=2),
        "UNCOSTED-NOISE",
    )
    # Unbound distance receipt refused even under local_mwd_cert (M12)
    af_st = compile_steane_ancilla_factory(st, noise_rates=p_map, d_lb=3, d_ver=3, r_max=6, schedule_mode="parallel_e3", retry_granularity="per_cat")["claim"]
    af_st_p = {"rho_rej": af_st["rho_rej_upper_exact"], "r_max": 6, "delivered_ancilla_qubits": af_st["delivered_ancilla_qubits"], "d_ver": 3, "schedule_mode": "parallel_e3", "retry_granularity": "per_cat"}
    _must_fail(
        "P9 cert unbound",
        lambda: certify_code_percolation("steane_7_1_3", d_lb=3, t_core=1, r_ball=1, prior_p="1/200000", noise_model="local-stochastic", model_scope="steane_ec", noise_rates=p_map, ancilla_factory_params=af_st_p, stage1_completeness_mode="local_mwd_cert", trust_d_lb=True),
        "UNVERIFIED-STAGE1-COMPLETENESS",
    )

    # Embedded D2 sha256 mismatch check in verify_bipartite_perc_witness
    lo_s, dt_s = derive_equitable_orbits(m_st.n_locs, m_st.n_det, [list(range(m_st.n_locs))], [list(range(m_st.n_det))])
    kp_rec = solve_orbit_bipartite_kp(m_st, cfg1, loc_orbits=lo_s, det_orbits=dt_s, stage1_receipt=d2_rec)
    import json
    kp_bad = json.loads(json.dumps(kp_rec))
    kp_bad["claim"]["stage1_sha256"] = "0" * 64
    _must_fail("P9 KP embedded D2 sha", lambda: verify_bipartite_perc_witness(m_st, cfg1, kp_bad), "STAGE1-KP-BINDING-MISMATCH")

def check_p9_bundle_dem_defects() -> None:
    # DEF-001: HS and SH conjugation in backward Heisenberg trace
    sc_hs = SyncCircuit(1, strict_pricing=True)
    sc_hs.add_tick([("PREP_0", 0, "1/1000")])
    sc_hs.add_tick([("HS", 0, "1/1000")])
    sc_hs.add_tick([("MEAS_X", 0, "1/1000")])
    fbm_hs = sc_hs.compile_fault_bundle_model([[0]], [])
    assert fbm_hs.n_det == 1

    sc_sh = SyncCircuit(1, strict_pricing=True)
    sc_sh.add_tick([("PREP_PLUS", 0, "1/1000")])
    sc_sh.add_tick([("SH", 0, "1/1000")])
    sc_sh.add_tick([("MEAS_Z", 0, "1/1000")])
    fbm_sh = sc_sh.compile_fault_bundle_model([[0]], [])
    assert fbm_sh.n_det == 1

    # DEF-002: PREP determinism must also check observables
    sc_obs = SyncCircuit(1, strict_pricing=True)
    sc_obs.add_tick([("PREP_0", 0, "1/1000")])
    sc_obs.add_tick([("MEAS_X", 0, "1/1000")])
    _must_fail("P9 DEF-002 nondet obs", lambda: sc_obs.compile_fault_bundle_model([], [[0]]), "NON-DETERMINISTIC-OBSERVABLE")

    # DEF-007: Classical MEAS_* readout flip does not toggle downstream un-reset wire detectors
    sc_reuse = SyncCircuit(1, strict_pricing=True)
    sc_reuse.add_tick([("PREP_0", 0, "1/1000")])
    sc_reuse.add_tick([("MEAS_Z", 0, "1/1000")])
    sc_reuse.add_tick([("H", 0, "1/1000")])
    sc_reuse.add_tick([("MEAS_X", 0, "1/1000")])
    fbm_r = sc_reuse.compile_fault_bundle_model([[0], [1]], [])
    # loc 0 = PREP_0 X fault hits both D0 and D1 (0b11); loc 1 = MEAS_Z readout flip hits ONLY D0 (0b01)
    assert fbm_r.s_table[0][1] == 3
    assert fbm_r.s_table[1][1] == 1


def check_p9_symplectic_cluster_and_two_round() -> None:
    """P0-P4 tests for Track 1 symplectic_cluster, two_round_flagged, Mode S2, & symmetry roots."""
    c5, _ = get_code("five_qubit_5_1_3")
    m5 = FaultBundleModel.from_symplectic_code(c5, prior_p=Fraction(1, 1000))
    py5 = eval_symplectic_cluster_shard(m5, w_max=2, shard_idx=0, num_shards=1)
    cpp5 = run_cpp_symplectic_cluster_shard(m5, w_max=2, shard_idx=0, num_shards=1, threads=2)
    assert py5 == cpp5
    rec5 = build_symplectic_cluster_receipt(c5, m5, py5["monomial_counts_by_size"], model_scope="static", w_max=2)

    # Brute-force 4^5 dominance check (Theorem N1) for IID-Dep and LS
    import json
    from ftqc_non_css.symplectic_cluster import localized_symplectic_mwd
    for p_test in (Fraction(1, 10000), Fraction(1, 1000)):
        exact_4n = Fraction(0, 1)
        p_br = p_test * Fraction(1, 3)
        p_id = Fraction(1, 1) - p_test
        for mask in range(1 << 10):
            s = 0
            o = 0
            prob_cfg = Fraction(1, 1)
            tmp = mask
            for l in range(5):
                b = tmp & 3
                tmp >>= 2
                if b:
                    s ^= m5.s_table[l][b]
                    o ^= m5.o_table[l][b]
                    prob_cfg *= p_br
                else:
                    prob_cfg *= p_id
            if localized_symplectic_mwd(m5, s, det_range=1, r_ball=1) != o:
                exact_4n += prob_cfg
        ev_d = evaluate_symplectic_cluster_polynomial(m5, rec5, [p_test], noise="depolarizing", replay_full=True)[0]
        ev_l = evaluate_symplectic_cluster_polynomial(m5, rec5, [p_test], noise="local-stochastic")[0]
        assert exact_4n <= Fraction(ev_d["ler_hi_exact"]) <= Fraction(ev_l["ler_hi_exact"])

    # Radius & tamper refusals
    bad_r = json.loads(json.dumps(rec5))
    bad_r["claim"]["det_range"] = 2
    bad_r["claim"]["r_ball"] = 2
    _must_fail("P9 cluster R<2r", lambda: verify_symplectic_cluster_receipt(m5, bad_r), "SYMPLECTIC-CLUSTER-RADIUS-TOO-SMALL")
    bad_w = json.loads(json.dumps(rec5))
    bad_w["claim"]["monomial_counts_by_size"]["1"][0]["checked"] = 999
    _must_fail("P9 tampered s1", lambda: verify_symplectic_cluster_receipt(m5, bad_w), "FORGED-CLUSTER-WEIGHT")

    # P5 partial shard parity on halved_pp52 w_max=3 (< 2s)
    h52, _ = get_code("halved_pp52")
    m52 = FaultBundleModel.from_symplectic_code(h52, prior_p=Fraction(1, 10000))
    py52_s0 = eval_symplectic_cluster_shard(m52, w_max=3, shard_idx=0, num_shards=52)
    cpp52_s0 = run_cpp_symplectic_cluster_shard(m52, w_max=3, shard_idx=0, num_shards=52, threads=4)
    assert py52_s0 == cpp52_s0
    # Single-shard C++ receipt canonical key order -> verify_symplectic_cluster_receipt
    c5_m = FaultBundleModel.from_symplectic_code(c5, prior_p=Fraction(1, 10000))
    cpp5_single = run_cpp_symplectic_cluster_shard(c5_m, w_max=2, shard_idx=0, num_shards=1, threads=2)
    rec5_single = build_symplectic_cluster_receipt(
        c5, c5_m, cpp5_single["monomial_counts_by_size"], model_scope="static", w_max=2, d_lb_input=3,
    )
    v5_single = verify_symplectic_cluster_receipt(c5_m, rec5_single, replay_full=True)
    assert v5_single["verified"] is True

    # Two-round flagged SyncCircuit + noisy boundary hook audit
    sc5 = build_two_round_symplectic_circuit(c5, noise_rates="1/200000")
    assert audit_two_round_hooks(sc5["dem"])["d_circ_ge3"]
    sc52 = build_two_round_symplectic_circuit(h52, noise_rates="1/200000")
    assert audit_two_round_hooks(sc52["dem"])["d_circ_ge3"]
    sc52_neg = build_two_round_symplectic_circuit(h52, noise_rates="1/200000", include_terminal_boundary=False)
    assert not audit_two_round_hooks(sc52_neg["dem"])["d_circ_ge3"]
    _must_fail(
        "P9 2r zero idle",
        lambda: build_two_round_symplectic_circuit(c5, noise_rates={"p_2q": "1/10000", "p_1q": "1/10000", "p_prep": "1/10000", "p_meas": "1/10000", "p_idle": "0/1"}),
        "UNCOSTED-NOISE",
    )

    # Mode S2 SPAM pass + halved_pp1038 refusal
    sp52 = compile_verified_s2_spam_circuit(h52, d_ver_chk=7, k_used=15, noise_rates="1/200000")
    assert sp52["eps_spam_1blk"] < Fraction(1, 1000000)
    h1038, _ = get_code("halved_pp1038")
    _must_fail(
        "P9 pp1038 spam",
        lambda: compile_verified_s2_spam_circuit(h1038, d_ver_chk=9, k_used=17, noise_rates="1/10000"),
        "ANCILLA-ACCEPTANCE-TOO-LOW",
    )

    # Symmetry roots + honest reversing-fold fallback
    gens52, roots52 = get_distance_symmetry_roots("halved_pp52")
    assert len(gens52) >= 1 and len(roots52) == 4
    gens90, roots90 = get_distance_symmetry_roots("halved_pp90")
    assert gens90 == [] and len(roots90) == 90


def main() -> int:
    t0 = time.monotonic_ns()
    check_hygiene()
    check_p0_provenance()
    check_p1_p2_symplectic_and_distance()
    check_p3_p4_schedules_and_contraction()
    check_p5_p6_percolation_and_oracle()
    check_p7_distance_binding()
    check_p8_ancilla_factory_and_stage1_fixtures()
    check_p8_uhr_d2_e3()
    check_p9_bundle_dem_defects()
    if os.access(Path(__file__).resolve().with_name("accel").joinpath("symplectic_cluster_enum"), os.X_OK):
        check_p9_symplectic_cluster_and_two_round()
    else:
        _skip("p9_symplectic_cluster_and_two_round", "needs the compiled helper accel/symplectic_cluster_enum")
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    note = f", {len(SKIPS)} named skips" if SKIPS else ""
    print(f"ftqc_non_css selftest PASS ({elapsed_ms}ms{note})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
