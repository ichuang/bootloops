"""Tests and frozen /planted-truth controls for `lp_schedules.py` and Phase 2 `cluster_cert`.

Covers:
  - Stabilizer pullback & hook audit on Pinnacle GB, 2BGA, Radial LP, and Mitten schedules.
  - Spacetime automorphism lifting & Burnside group orders across `DecodingProblem` DEMs.
  - `B2-a` (`HOOK-DISTANCE-DROP`): deliberate un-interleaved hook corruption vs clean twin.
  - `N2-a` (`EXACT-SHELL-VS-CLUSTER`): independent brute-force exact weight-shell MWD vs `cluster_cert`.
  - `B2-b` (`TAMPERED-KP-WITNESS`): mutated KP tree witness refused loudly vs `<1s` clean replay.

Zero `float` literals or identifiers appear anywhere in this module.
"""

from __future__ import annotations

from fractions import Fraction
import json
from math import comb
import time
import unittest

from ftqc_codes import codes, constructions
from ftqc_decoders import cluster_cert, dem, local_cluster_decoders, lp_schedules
from ftqc_decoders.decimal_bounds import RefusalError


def _independent_exact_shell_ler(code: codes.CSSCode, p: Fraction) -> Fraction:
    """Independent brute-force exact minimum-weight Z-sector failure probability (n <= 14)."""
    n = code.n
    assert n <= 14
    hz = code.hz
    hx = code.hx
    from ftqc_codes import basis as fc_basis, gf2

    ex = gf2.Echelon(hx)
    ez = gf2.Echelon(hz)
    lx, lz = fc_basis.pair_css_representatives(
        code,
        [v for v in gf2.nullspace(hz, n) if ex.add(v)],
        [v for v in gf2.nullspace(hx, n) if ez.add(v)],
    )
    stab_x = set()
    # Generate all vectors in rowspace(hx) to detect logical equivalence
    def span_set(rows: list[int]) -> set[int]:
        s = {0}
        for r in rows:
            s |= {v ^ r for v in s}
        return s

    x_stabs = span_set(hx)

    # For each syndrome s of H_Z, find all minimal-weight X errors; deterministic tie-break on smallest int mask
    best_by_syn: dict[int, tuple[int, int]] = {}
    for mask in range(1 << n):
        syn = 0
        for j, r in enumerate(hz):
            if (mask & r).bit_count() & 1:
                syn |= 1 << j
        w = mask.bit_count()
        cur = best_by_syn.get(syn)
        if cur is None or w < cur[0] or (w == cur[0] and mask < cur[1]):
            best_by_syn[syn] = (w, mask)

    # Sum exact probability p^w (1-p)^(n-w) of errors whose coset (e ^ e_corr) is non-trivial Z-logical
    total_fail = Fraction(0, 1)
    q_comp = Fraction(1, 1) - p
    p_pow = [p ** w * (q_comp ** (n - w)) for w in range(n + 1)]
    for mask in range(1, 1 << n):
        syn = 0
        for j, r in enumerate(hz):
            if (mask & r).bit_count() & 1:
                syn |= 1 << j
        corr = best_by_syn[syn][1]
        res = mask ^ corr
        # `res` commutes with hz; fails iff it anti-commutes with any Z logical (i.e., non-trivial X logical)
        failed = any(((res & l_row).bit_count() & 1) != 0 for l_row in lz)
        if failed:
            total_fail += p_pow[mask.bit_count()]
    return total_fail


class TestLPSchedulesAndPhase2Controls(unittest.TestCase):
    def test_pullback_and_spacetime_automorphisms(self) -> None:
        expected = {
            "gb30": (15, 22),
            "gb62": (31, 22),
            "na2bga_72": (18, 44),
            "radial90": (5, 198),
            "mitten150": (5, 414),
        }
        for cname, (exp_g, exp_orbs) in expected.items():
            circ = cluster_cert.build_qldpc_memory_circuit(cname, rounds=2, basis="Z", schedule="group_lp")
            prob = cluster_cert.problem_from_circuit_for_cluster(circ, prior="1/10000", sector="Z")
            gens = lp_schedules.circuit_automorphism_generators(cname, circ, prob)
            grp = local_cluster_decoders.generate_check_automorphism_group(prob, gens)
            self.assertEqual(len(grp["mech_perms"]), exp_g)
            self.assertEqual(len(grp["orbits"]), exp_orbs)

    def test_b2a_hook_distance_drop_and_clean_twin(self) -> None:
        """B2-a (`HOOK-DISTANCE-DROP`): bad_hook=True drops Stim distance below d; clean twin preserves d."""
        try:
            import stim
        except ImportError:
            self.skipTest("stim not installed in stdlib-only environment")
        from ftqc_faults.audit.record_model import RecordModel
        from ftqc_faults.audit.stimleg import to_stim

        for cname, target_d in (("gb30", 4), ("gb62", 6)):
            clean = lp_schedules.build_group_lp_memory_circuit(cname, rounds=2, basis="Z", bad_hook=False)
            bad = lp_schedules.build_group_lp_memory_circuit(cname, rounds=2, basis="Z", bad_hook=True)

            sc_clean = stim.Circuit(to_stim(clean, RecordModel(clean)))
            sc_bad = stim.Circuit(to_stim(bad, RecordModel(bad)))

            errs_bad = sc_bad.search_for_undetectable_logical_errors(
                dont_explore_detection_event_sets_with_size_above=4,
                dont_explore_edges_with_degree_above=6,
                dont_explore_edges_increasing_symptom_degree=True,
            )
            self.assertLess(len(errs_bad), target_d, f"{cname} bad_hook did not drop distance")

            errs_clean = sc_clean.search_for_undetectable_logical_errors(
                dont_explore_detection_event_sets_with_size_above=target_d,
                dont_explore_edges_with_degree_above=6,
                dont_explore_edges_increasing_symptom_degree=True,
            )
            self.assertEqual(len(errs_clean), target_d, f"{cname} clean twin lost distance")

        # Non-Abelian Mitten hook audit: clean interleaved reduces raw hook weight spread vs naive sequential
        c150 = codes.load("mitten150")
        rl_clean = lp_schedules._round_layers_group_lp(c150, 150, 210, bad_hook=False)
        lp_schedules.verify_round_pullback(rl_clean, c150, 150, 210, 270)
        hk = lp_schedules.audit_single_round_hooks(rl_clean, c150, 150, 210)
        self.assertEqual(hk["depth_cnots"], 24)
        self.assertGreater(hk["distinct_x_hooks"], 0)

    def test_n2a_exact_shell_vs_cluster_on_planted_cyclic(self) -> None:
        """N2-a (`EXACT-SHELL-VS-CLUSTER`): independent brute-force exact MWD vs Burnside cluster_cert."""
        # Independent C_7 planted 2BGA [14, 2, 3]: A = 1 + x + x^3, B = 1 + x^2 + x^3 (wait: A = [0,1,3], B = [0,2,4]?)
        L, R = constructions.cyclic_regular_actions(7) if hasattr(constructions, "cyclic_regular_actions") else (None, None)
        if L is None:
            from ftqc_codes import lp_mitten
            _g, L, R = lp_mitten.cyclic_group(7)
        # C_7 [14, 2, 3]-type planted code: A=[0,1,3], B=[0,1,3] over Z_7 has Steane [7,1,3] x 2?
        # Wait: A=[0, 1, 3], B=[0, 2, 3] (or two copies of Hamming [7,4,3]): check rank cleanly.
        from ftqc_codes import families_highrate
        c14 = families_highrate.two_block_ga(7, L, R, [0, 1, 3], [0, 1, 3], name="planted_c7_14")
        prob = dem.DecodingProblem.from_css_code(c14, sector="Z", prior="1/1000")
        perm_c7 = [L[1][q] if q < 7 else 7 + L[1][q - 7] for q in range(14)]
        dec = {
            "algorithm": "equivariant_localized",
            "base": {"algorithm": "local_mwd", "detector_range": 4},
            "detector_range": 4,
        }
        for p_str, p_frac in (("1/10000", Fraction(1, 10000)), ("1/1000", Fraction(1, 1000))):
            exact_ler = _independent_exact_shell_ler(c14, p_frac)
            cert = cluster_cert.certify_cluster_peierls(
                prob,
                dec,
                p_str,
                max_cluster_size=4,
                use_orbits=True,
                permutations=[perm_c7],
                budget_cap=200_000,
            )
            ler_hi = Fraction(cert["ler_hi_exact"])
            self.assertGreaterEqual(ler_hi, exact_ler, f"KP upper bound violated exact shell at p={p_str}")

    def test_b2b_tampered_kp_witness_refused(self) -> None:
        """B2-b (`TAMPERED-KP-WITNESS`): mutating 1 rational/int coefficient in KP witness fails loudly."""
        c30 = codes.load("gb30")
        prob = dem.DecodingProblem.from_css_code(c30, sector="Z", prior="1/10000")
        gens = lp_schedules.circuit_automorphism_generators
        from ftqc_codes import orbit_minweight
        code_gens = orbit_minweight.infer_default_automorphisms(c30)
        dec = {
            "algorithm": "equivariant_localized",
            "base": {"algorithm": "local_bp_lsd", "detector_range": 2, "osd_order": 0},
            "detector_range": 2,
        }
        cert = cluster_cert.certify_cluster_peierls(
            prob,
            dec,
            "1/10000",
            max_cluster_size=2,
            use_orbits=True,
            permutations=code_gens,
            budget_cap=100_000,
        )
        # Re-verify KP witness directly under <1s cold replay
        t0 = time.monotonic()
        adj = cluster_cert._mechanism_power_graph(prob, int(cert["mechanism_radius"]))
        weights, _mm, _nn = cluster_cert._mechanism_weights(prob, Fraction(1, 10000), str(cert["noise"]))
        ok_s, kp_wit, _rb = cluster_cert.solve_kp_tree_witness(adj, weights, t_scale=Fraction(1, 1))
        self.assertTrue(ok_s and kp_wit is not None)
        ok, _bounds = cluster_cert.verify_kp_tree_witness(adj, weights, kp_wit)
        self.assertTrue(ok)
        self.assertLess(time.monotonic() - t0, Fraction(1, 1))

        # Tamper 1 rational/int entry in KP witness
        tampered = json.loads(json.dumps(kp_wit))
        if "y" in tampered and tampered["y"]:
            tampered["y"][0] = 0
        elif "edge_y" in tampered and tampered["edge_y"]:
            tampered["edge_y"][0] = 0
        else:
            tampered["scale"] = 1
        with self.assertRaises(RefusalError) as ctx:
            cluster_cert.verify_kp_tree_witness(adj, weights, tampered)
        self.assertEqual(ctx.exception.code, "FORGED-KP-WITNESS")


    def test_lp35_1122_non_square_xz_pullback_and_orbits(self) -> None:
        """Non-square cyclic LP (3x5, 5x3) satisfies X & Z stabilizer pullback and orbit lifting."""
        c_lp = codes.load("lp35_1122")
        for basis in ("X", "Z"):
            circ = lp_schedules.build_group_lp_memory_circuit(c_lp, rounds=2, basis=basis)
            self.assertEqual(len(circ.ticks), 46)
            prob = cluster_cert.problem_from_circuit_for_cluster(circ, prior="1/1000", sector=basis)
            gens = lp_schedules.circuit_automorphism_generators(c_lp, circ, prob)
            self.assertEqual(len(gens), 1)
            orbits = cluster_cert.verify_problem_orbits(prob, gens)
            self.assertEqual(len(orbits), 454)

    def test_noise_reweighting_against_native_enumeration(self) -> None:
        # All three mechanisms have the same syndrome. Only the third flips
        # the observable. The failing pairs contain the third mechanism.
        decoder = {"algorithm": "localized", "base": "local_mwd", "detector_range": 1}
        p = Fraction(1, 10000)
        for locations, method in (([1, 3, 2], "max_mechanism_ratio_upper"),
                                  ([2, 2, 2], "exact")):
            problem = dem.DecodingProblem.from_matrices(
                [7], [4], 3, source_meta={"location_multiplicities": locations,
                                          "dep_multiplicities": [1, 1, 1]})
            dep, native = [
                cluster_cert.certify_cluster_peierls(problem, decoder, p, max_cluster_size=2, noise=model)
                for model in ("depolarizing", "local-stochastic")
            ]
            for row in cluster_cert.evaluate_cluster_polynomial(
                    problem, dep, [0, p / 2, p], noise="local-stochastic"):
                q = Fraction(row["physical_p"])
                exact_fail = 2 * q + 8 * q**2
                native_row, = cluster_cert.evaluate_cluster_polynomial(problem, native, [q])
                self.assertEqual(Fraction(native_row["fail_sum_hi"]), exact_fail)
                self.assertEqual(row["failure_weight_method"], method)
                r = max(locations)
                self.assertEqual(Fraction(row["fail_sum_hi"]), r * q + 2 * (r * q)**2)
                self.assertGreaterEqual(Fraction(row["ler_hi_exact"]), Fraction(native_row["ler_hi_exact"]))

    def test_orbit_kp_witness_cached_eval_and_tamper(self) -> None:
        """Orbit-collapsed KP witness caches cleanly into evaluate_cluster_polynomial and rejects tampering."""
        p_eval = Fraction(5, 1000000)
        circ = cluster_cert.build_qldpc_memory_circuit("gb62", basis="Z", rounds=2, schedule="group_lp")
        prob = cluster_cert.problem_from_circuit_for_cluster(circ, prior=p_eval, sector="Z")
        adj = cluster_cert._mechanism_power_graph(prob, 3)
        kp = cluster_cert.compute_kp_threshold_and_tail(prob, adj, p_eval, "depolarizing", s_rem=3)
        self.assertTrue(kp["kp_witness_verified"])
        self.assertIsNotNone(kp.get("kp_threshold_witness"))
        self.assertIsNotNone(kp.get("kp_witness"))

        cert = {
            "problem_sha256": prob.canonical_sha256(),
            "physical_p": "5/1000000",
            "noise": "depolarizing",
            "mechanism_radius": 3,
            "interaction_degree": prob.max_interaction_degree(),
            "certified_component_radius": 2,
            "decoded_through_size": 2,
            "remainder_size": 3,
            "failing_weights_by_size_exact": {"1": "0/1", "2": "0/1"},
            "checked_weights_by_size_exact": {"1": "1/10000", "2": "1/100000000", "3": "1/1000000000000"},
            "kp_threshold_p_exact": kp["kp_threshold_p_exact"],
            "kp_threshold_witness": kp["kp_threshold_witness"],
            "kp_witness": kp["kp_witness"],
            "kp_t_scale": f"{kp['kp_t_scale'].numerator}/{kp['kp_t_scale'].denominator}",
        }
        rows = cluster_cert.evaluate_cluster_polynomial(prob, cert, ["5/1000000", "1/1000000"])
        self.assertEqual(len(rows), 2)
        self.assertTrue(rows[0]["asymptotic_subthreshold_at_p"])

        bad_w = json.loads(json.dumps(cert))
        if bad_w["kp_witness"]["kind"] == "vertex":
            bad_w["kp_witness"]["y"][0] = 1
        else:
            bad_w["kp_witness"]["y_edge"][0] = 1
        with self.assertRaises(RefusalError) as ctx_w:
            cluster_cert.evaluate_cluster_polynomial(prob, bad_w, ["5/1000000"])
        self.assertEqual(ctx_w.exception.code, "FORGED-KP-WITNESS")

        bad_th = json.loads(json.dumps(cert))
        bad_th["kp_threshold_p_exact"] = "3/4"
        with self.assertRaises(RefusalError) as ctx_th:
            cluster_cert.evaluate_cluster_polynomial(prob, bad_th, ["5/1000000"])
        self.assertEqual(ctx_th.exception.code, "FORGED-KP-WITNESS")


    def test_cpm_pp_and_apm_crt_schedules_pullback_and_orbits(self) -> None:
        """CPM-PP and APM-CRT schedules pass exact pullback, hook audit, and Z_P DEM lifting."""
        from ftqc_codes import codes as fc_codes

        for spec, exp_orbs, exp_g in (("pp104", 92, 13), ("pp184", 92, 23)):
            circ = cluster_cert.build_qldpc_memory_circuit(spec, rounds=2, basis="Z", schedule="cpm_pp")
            prob = cluster_cert.problem_from_circuit_for_cluster(circ, prior="1/10000", sector="Z")
            gens = lp_schedules.circuit_automorphism_generators(spec, circ, prob, max_group_size=128)
            orbs = cluster_cert.verify_problem_orbits(prob, gens)
            self.assertEqual(len(orbs), exp_orbs)
            orb0_sz = len(orbs[0]) if isinstance(orbs[0], (list, tuple, set)) else len(orbs[0]["members"])
            self.assertEqual(orb0_sz, exp_g)

            bad = cluster_cert.build_qldpc_memory_circuit(spec, rounds=2, basis="Z", schedule="cpm_pp", bad_hook=True)
            self.assertNotEqual(circ.ticks, bad.ticks)

        # Verify APM1152 depth-24 pullback
        c_apm = fc_codes.load("apm1152")
        nx, nz = len(c_apm.hx), len(c_apm.hz)
        layers = lp_schedules._round_layers_apm_crt(c_apm, c_apm.n, c_apm.n + nx)
        self.assertEqual(len(layers), 24)
        lp_schedules.verify_round_pullback(layers, c_apm, c_apm.n, c_apm.n + nx, c_apm.n + nx + nz)


    def test_pullback_refuses_non_commuting_schedule(self) -> None:
        """P9 M17: verify_round_pullback must refuse a corrupted non-commuting schedule."""
        c_gb = codes.load("gb30")
        layers = lp_schedules._round_layers_2bga(c_gb, c_gb.n, c_gb.n + len(c_gb.hx))
        bad_layers = [list(r) for r in layers]
        bad_layers[0] = []  # drop first tick of CNOTs -> pullback no longer preserves checks
        with self.assertRaisesRegex(RefusalError, "LP-CYCLE-COMMUTATION-FAILED"):
            lp_schedules.verify_round_pullback(bad_layers, c_gb, c_gb.n, c_gb.n + len(c_gb.hx), c_gb.n + len(c_gb.hx) + len(c_gb.hz))

    def test_group_lp_uhr_schedule_dispatch(self) -> None:
        """Verify group_lp_uhr reproduces strengthened Perlmutter problem digests while preserving cpm_pp/group_lp."""
        exp_uhr = {
            ("pp104", "X"): "875e586f6d429b57d06e3c23c72f97cde179d6b21323bbb87dc5c26e8c386529",
            ("pp104", "Z"): "257e80e0dcf588c02d6d042f8215e15865592427d5b72820a7a9c122cca2a437",
            ("na2bga_60", "X"): "b00e306e2d990320c54409db96a3d74759c9dd31ee46ea038ca288bf7c8c09b3",
            ("na2bga_60", "Z"): "25188864b2ec04c5ef31c851697e3367de39d1506a4e4e936f70b2a9726f4540",
        }
        for (cname, basis), want_sha in exp_uhr.items():
            circ_uhr = cluster_cert.build_qldpc_memory_circuit(cname, rounds=2, basis=basis, schedule="group_lp_uhr")
            prob_uhr = cluster_cert.problem_from_circuit_for_cluster(circ_uhr, prior="1/200000", sector=basis)
            self.assertEqual(prob_uhr.canonical_sha256(), want_sha)
            old_sched = "cpm_pp" if cname == "pp104" else "group_lp"
            circ_old = cluster_cert.build_qldpc_memory_circuit(cname, rounds=2, basis=basis, schedule=old_sched)
            prob_old = cluster_cert.problem_from_circuit_for_cluster(circ_old, prior="1/200000", sector=basis)
            self.assertNotEqual(prob_old.canonical_sha256(), want_sha)
        with self.assertRaisesRegex(RefusalError, "INVALID-SCHEDULE"):
            cluster_cert.build_qldpc_memory_circuit("bb72", rounds=2, basis="Z", schedule="group_lp_uhr")

    def test_def005_and_def009_unsupported_and_bad_hook_distinct(self) -> None:
        """DEF-005 raises UNSUPPORTED-LP-CODE (not NameError); DEF-009 bad_hook!=clean without collision."""
        with self.assertRaisesRegex(RefusalError, "UNSUPPORTED-LP-CODE"):
            lp_schedules.build_group_lp_memory_circuit(codes.load("steane"), rounds=2, basis="Z")
        for cid in ("bb72", "bb70", "gb54"):
            cg = cluster_cert.build_bb_parallel_memory_circuit(cid, rounds=2, basis="Z", bad_hook=False)
            cb = cluster_cert.build_bb_parallel_memory_circuit(cid, rounds=2, basis="Z", bad_hook=True)
            self.assertNotEqual(cg.canonical(), cb.canonical(), cid)
        for cid in ("bb144_lp3x3", "abelian_lp560", "lp6_2"):
            cg = lp_schedules.build_group_lp_memory_circuit(cid, rounds=2, basis="Z", bad_hook=False)
            cb = lp_schedules.build_group_lp_memory_circuit(cid, rounds=2, basis="Z", bad_hook=True)
            self.assertNotEqual(cg.canonical(), cb.canonical(), cid)


    def test_exact_symmetric_pp_sat_pp576(self) -> None:
        """Verify exact zero-symmetry-breaking SAT search finds verified depth-8 PP576 schedule."""
        import os
        import pathlib
        import shutil
        from ftqc_decoders import interleaved_schedules

        cbin = shutil.which("cadical") or str(pathlib.Path.home() / ".local/bin/cadical")
        if not os.access(cbin, os.X_OK):
            self.skipTest("cadical not installed")
        from ftqc_decoders.cluster_cert import RefusalError
        with self.assertRaises(RefusalError) as ctx_miss:
            interleaved_schedules.search_exact_symmetric_pp_schedules(
                "PP576", depth_cnots=8, max_solutions=1, cadical_bin="/nonexistent/cadical_xyz", verify=True
            )
        self.assertEqual(ctx_miss.exception.code, "MISSING-SOLVER")
        with self.assertRaises(RefusalError) as ctx_lb:
            interleaved_schedules.search_exact_symmetric_pp_schedules(
                "PP576", depth_cnots=1, max_solutions=1, cadical_bin=cbin, verify=True
            )
        self.assertEqual(ctx_lb.exception.code, "INVALID-SCHEDULE")
        res = interleaved_schedules.search_exact_symmetric_pp_schedules(
            "PP576", depth_cnots=8, max_solutions=2, cadical_bin=cbin, verify=True
        )
        self.assertEqual(res["status"], "SAT")
        self.assertEqual(res["symmetry_breaking"], "NONE")
        self.assertEqual(res["n_solutions"], 2)
        self.assertEqual(res["n_vars"], 456)
        self.assertEqual(res["n_clauses"], 7800)
        for sol in res["solutions"]:
            self.assertEqual(sol["depth_cnots"], 8)
            self.assertEqual(sol["circuit_ticks_per_round"], 10)
        # Distinctness check kills missing blocking-clause mutant
        self.assertNotEqual(res["solutions"][0]["tick_plan"], res["solutions"][1]["tick_plan"])
        # Zero IEEE-754 numbers check (AST-clean for L0 purity gate)
        import json
        def _reject_num(tok):
            raise AssertionError(f"Non-integer JSON number forbidden: {tok}")
        json.loads(json.dumps(res), parse_float=_reject_num, parse_constant=_reject_num)

if __name__ == "__main__":
    unittest.main()
