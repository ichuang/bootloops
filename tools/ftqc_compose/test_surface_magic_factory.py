"""Tests for closed-box analytical surface magic factory and Phase 4 algorithm_cert engines."""

import copy
import unittest
from fractions import Fraction

from ftqc_compose.__main__ import evaluate, receipt
from ftqc_compose.surface_magic_factory import (
    audit_msc3_cultivation_gap,
    certify_surface_ccz_factory,
    certify_surface_rm15_factory,
    certify_surface_t_injection,
)
from ftqc_compose.test_algorithm_cert import _valid_grover2_macro_spec


def _surface_pilot_spec():
    fac = dict(certify_surface_rm15_factory(
        {"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "stages": 1}
    ))
    fac["unit_ticks"] = int(fac.get("unit_rounds", fac["unit_ticks"]))
    spec = {
        "kind": "algorithm-cert",
        "algorithm": "Grover-2-Surface-Pilot",
        "interface": "Type-I",
        "calls": 1,
        "closed_box": True,
        "noise_model": "IID-Dep",
        "p": "1/10000",
        "hardware": "Clifford+T",
        "connectivity": "2D-Grid",
        "target_eps": "1/5",
        "strict_less": True,
        "intrinsic": {"mode": "grover-exact", "n": 2, "r": 1, "marked": 1},
        "logical_checks": [],
        "schedule": {
            "mode": "macro-boxes",
            "Q_peak": 4 * fac["unit_qubits"],
            "D_ticks": fac["unit_ticks"] + 6,
            "grid": {"rows": 128, "cols": 128, "couplings": [[[0, 0], [0, 1]]]},
            "live_intervals": [[0, 36, fac["unit_ticks"], fac["unit_ticks"] + 6, "surf_grover2"]],
            "boxes": [
                {
                    "name": "rm15_t_factory",
                    "kind": "factory",
                    "q_start": 0,
                    "q_end": 4 * fac["unit_qubits"],
                    "t_start": 0,
                    "t_end": fac["unit_ticks"],
                    "locations": 4 * fac["unit_qubits"] * fac["unit_ticks"],
                    "produces": {
                        "kind": "t_d2",
                        "deliveries": 1,
                        "outputs_per_delivery": 1,
                        "accept_prob_lower": fac["accept_prob_lower"],
                        "retry_cap": 4,
                        "retry_mode": "parallel",
                        "unit_qubits": fac["unit_qubits"],
                        "unit_ticks": fac["unit_ticks"],
                        "batch_correlated": False,
                        "account_rejection": True,
                    },
                },
                {
                    "name": "surf_body",
                    "kind": "active",
                    "q_start": 0,
                    "q_end": 36,
                    "t_start": fac["unit_ticks"],
                    "t_end": fac["unit_ticks"] + 6,
                    "locations": 36 * 6,
                    "consumes": [{"kind": "t_d2", "count": 1, "batch_mode": "single"}],
                },
            ],
        },
        "ft_bound": {
            "engine": "windowed-matching-peierls",
            "distance": 3,
            "buffer_rounds": 3,
            "consumed_resources": {"t_d2": 1},
            "surface_factories": {"t_d2": {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 5, "stages": 1}},
            "clifford_windows": [{"name": "zz_step", "kind": "patch_pair", "distance": 3, "rounds": 3, "count": 1}],
        },
        "premises": ["Phase 1 & 3 matching_peierls exact-rational Peierls bounds"],
    }
    return spec


class TestSurfaceMagicFactory(unittest.TestCase):
    def test_t_injection_and_rm15_and_ccz_live_d3_5_7(self):
        inj = certify_surface_t_injection(3, "1/10000", noise="depolarizing")
        self.assertEqual(inj["status"], "proved")
        self.assertGreater(inj["idle_ops_verified"], 0)
        self.assertGreater(inj["two_q_ops_verified"], 0)

        rm1 = certify_surface_rm15_factory(
            {"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "stages": 1}
        )
        self.assertFalse(rm1["heuristic_used"])
        self.assertLess(Fraction(rm1["output_error_exact"]), Fraction(1, 20))
        self.assertEqual(rm1["unit_ticks"], 6 * rm1["unit_rounds"])

        ccz = certify_surface_ccz_factory(
            {"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "d2": 7}
        )
        self.assertFalse(ccz["heuristic_used"])
        self.assertGreater(Fraction(ccz["accept_prob_lower_exact"]), Fraction(0))
        self.assertEqual(ccz["unit_ticks"], 6 * ccz["unit_rounds"])

    def test_msc3_cultivation_honest_gap_audit(self):
        audit = audit_msc3_cultivation_gap()
        self.assertFalse(audit["closed_box_eligible"])
        self.assertEqual(audit["refusal_code"], "CULTIVATION-ESCAPE-GAP")
        self.assertEqual(audit["exact_cultivation_fault_distance"], 3)

    def test_windowed_matching_peierls_and_cluster_in_algorithm_cert(self):
        spec = _surface_pilot_spec()
        rec = receipt(spec)
        self.assertEqual(rec["result"]["status"], "certified")
        self.assertTrue(rec["result"]["competition_eligible"])

        # C9..C12 planted cheat controls
        c9 = copy.deepcopy(spec)
        c9["ft_bound"]["verified_component_radius"] = 5
        with self.assertRaisesRegex(ValueError, "UNVERIFIED-RADIUS-FORBIDDEN"):
            evaluate(c9)

        c10 = copy.deepcopy(spec)
        c10["ft_bound"]["buffer_rounds"] = 0
        with self.assertRaisesRegex(ValueError, "INSUFFICIENT-BUFFER"):
            evaluate(c10)

        c11_heur = copy.deepcopy(spec)
        c11_heur["ft_bound"]["magic_formula"] = "0.1*(100*p)^((d+1)/2)"
        with self.assertRaisesRegex(ValueError, "HEURISTIC-SURFACE-FORBIDDEN"):
            evaluate(c11_heur)

        c11_msc = copy.deepcopy(spec)
        c11_msc["ft_bound"]["surface_factories"]["t_d2"] = {"scheme": "msc3_z_flagged"}
        with self.assertRaisesRegex(ValueError, "CULTIVATION-ESCAPE-GAP"):
            evaluate(c11_msc)

        # C12 non-local decoder in windowed-cluster-cert
        c12 = copy.deepcopy(_valid_grover2_macro_spec())
        c12["ft_bound"] = {
            "engine": "windowed-cluster-cert",
            "decoder": "bp_osd",
            "qldpc_study": {"code": "bb18", "model_scope": "static", "max_cluster_size": 2},
        }
        with self.assertRaisesRegex(ValueError, "NON-LOCAL-DECODER-REFUSED"):
            evaluate(c12)

        # Phase 4: phase3_qldpc_cluster_certification-1 + surface-rm15 + Data/Factory breakdown
        p4_spec = copy.deepcopy(spec)
        p4_spec["algorithm"] = "Grover-2-qLDPC-Phase4"
        p4_spec["ft_bound"] = {
            "engine": "windowed-cluster-cert",
            "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "local_mwd"}, "detector_range": 2},
            "surgery_bridge_qubits": 18,
            "consumed_resources": {"t_d2": 1},
            "qldpc_factories": {"t_d2": {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 5, "stages": 1}},
            "certified_cluster_terms": [
                {
                    "source_schema": "phase3_qldpc_cluster_certification-1",
                    "label": "bb144_static_w5",
                    "certified_component_radius": 4,
                    "num_mechanisms": 144,
                    "count": 1,
                    "ler_hi": "12208964232/1000000000000000000000000",
                }
            ],
        }
        p4_res = receipt(p4_spec)
        self.assertEqual(p4_res["result"]["status"], "certified")
        rb = p4_res["result"]["ft_bound_summary"]["resource_breakdown"]
        self.assertEqual(rb["surgery_bridge_qubits"], 18)
        self.assertGreater(rb["factory_qubits"], 0)


    def test_receipt_cache_is_digest_bound_scoped_and_reported(self):
        import hashlib
        import json
        import tempfile
        from pathlib import Path

        from ftqc_compose.surface_magic_factory import get_cached_window_ler

        row = {"distance": 3, "physical_p": "1/10000", "noise": "depolarizing", "ler_hi": "1/1000000"}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "phase3.json"
            path.write_text(json.dumps({"schema": "phase3_windowed_surgery_certification-1", "patch_pair_sweep": [row]}))
            digest = hashlib.sha256(path.read_bytes()).hexdigest()

            unbound = _surface_pilot_spec()
            unbound["ft_bound"]["receipt_cache_paths"] = {"phase3_path": str(path)}
            with self.assertRaisesRegex(ValueError, "UNBOUND-CACHE-RECEIPT"):
                evaluate(unbound)

            wrong = _surface_pilot_spec()
            wrong["ft_bound"]["receipt_cache_paths"] = {"phase3_path": str(path), "phase3_sha256": "0" * 64}
            with self.assertRaisesRegex(ValueError, "CACHE-RECEIPT-DIGEST-MISMATCH"):
                evaluate(wrong)

            bound = _surface_pilot_spec()
            bound["ft_bound"]["receipt_cache_paths"] = {"phase3_path": str(path), "phase3_sha256": digest}
            res = evaluate(bound)
            self.assertEqual(res["status"], "conditional-certified")
            self.assertFalse(res["competition_eligible"])
            ext = res["external_bound_receipts"]
            self.assertEqual(ext["receipts"], [{"receipt": "phase3", "sha256": digest, "rows_loaded": 1}])
            self.assertEqual(ext["cached_bounds_used"], ["patch_pair|3|3|1/10000|depolarizing"])
            self.assertNotIn(tmp, json.dumps(res))

        # The cache does not outlive the certification that loaded it.
        self.assertIsNone(get_cached_window_ler("patch_pair", 3, 3, "1/10000", "depolarizing"))
        self.assertEqual(evaluate(_surface_pilot_spec())["status"], "certified")

    def test_p0_zero_float_ast_and_legacy_5rate_parity(self):
        import ast
        from pathlib import Path
        from ftqc_compose.surface_magic_factory import certify_surface_rm15_factory

        comp_dir = Path(__file__).resolve().parent
        dec_dir = comp_dir.parent.joinpath("ftqc_decoders")
        zero_div_files = [
            comp_dir.joinpath("windowed_cluster.py"),
            comp_dir.joinpath("surface_magic_factory.py"),
            comp_dir.joinpath("grid_layout.py"),
            comp_dir.joinpath("lowering_audit.py"),
            dec_dir.joinpath("matching_peierls.py"),
        ]
        for fpath in zero_div_files + [comp_dir.joinpath("algorithm_cert.py")]:
            src = fpath.read_text(encoding="utf-8")
            tree = ast.parse(src, filename=fpath.name)
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and not isinstance(
                    node.value, (str, int, bool, bytes, type(None), tuple, type(Ellipsis))
                ):
                    raise AssertionError(f"Non-exact constant {node.value!r} in {fpath.name}:{node.lineno}")
                if isinstance(node, ast.Name) and node.id in ("float", "complex"):
                    if fpath in zero_div_files:
                        raise AssertionError(f"Forbidden builtin {node.id} in {fpath.name}:{node.lineno}")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                    raise AssertionError(f"Forbidden call {node.func.id}() in {fpath.name}:{node.lineno}")
                if fpath in zero_div_files and isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
                    raise AssertionError(f"Forbidden ast.Div (/) in {fpath.name}:{node.lineno}")

        p_u = "1/10000"
        r_leg = certify_surface_rm15_factory({"physical_p": p_u, "d0": 3, "d1": 5, "stages": 1})
        r_5u = certify_surface_rm15_factory(
            {
                "physical_p": p_u,
                "d0": 3,
                "d1": 5,
                "stages": 1,
                "noise_rates": {"p_2q": p_u, "p_1q": p_u, "p_idle": p_u, "p_prep": p_u, "p_meas": p_u},
            }
        )
        self.assertEqual(r_leg["output_error_exact"], r_5u["output_error_exact"])
        self.assertEqual(r_leg["accept_prob_lower_exact"], r_5u["accept_prob_lower_exact"])

        # P1 Zero-noise limit (p = 0) across compiled surface PPR and two-stage factories
        from ftqc_compose.surface_magic_factory import (
            certify_surface_ppr_factory,
            certify_surface_two_stage_ccz_factory,
        )
        for sch in (
            "surface-recycled-rm15-t",
            "surface-bh49-t",
            "surface-cube8-ccz",
            "surface-bgm36-ccz",
            "surface-gprw64-2ccz",
        ):
            r0 = certify_surface_ppr_factory(
                {"scheme": sch, "physical_p": "0", "d0": 5, "d_fac": 7, "r_inj": 3}
            )
            self.assertEqual(Fraction(r0["output_error_exact"]), 0)
            self.assertEqual(Fraction(r0["accept_prob_lower_exact"]), 1)
        for sch2 in ("surface-recycled-rm15-ccz", "surface-bh14-ccz"):
            r0_2 = certify_surface_two_stage_ccz_factory(
                {"scheme": sch2, "physical_p": "0", "d0": 3, "d1": 5, "d2": 7, "r_inj": 3}
            )
            self.assertEqual(Fraction(r0_2["output_error_exact"]), 0)
            self.assertEqual(Fraction(r0_2["accept_prob_lower_exact"]), 1)

    def test_p1_t1_s1_ppr_two_stage_and_3patch_strip(self):
        from fractions import Fraction
        from ftqc_compose.surface_magic_factory import (
            _audit_recycled_ppr_algebra,
            _cached_surface_surgery_ler,
            certify_surface_ppr_factory,
            certify_surface_two_stage_ccz_factory,
        )
        from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit
        from ftqc_faults.audit.circuit import Circuit, Op

        po = {"mgf_mode": "bernoulli"}
        # Cube-8 column-span check (>= 22 windows across 3 output CZ pairs on 2 rows)
        alg_cube = _audit_recycled_ppr_algebra("cube_8_3_2_ccz", "ccz")
        self.assertGreaterEqual(alg_cube["out_cz_wins"], 22)
        self.assertEqual(alg_cube["total_tiles"], 12)
        alg_bh49 = _audit_recycled_ppr_algebra("bh_49_1_5_t", "t")
        self.assertEqual(alg_bh49["active_qubits"], 5)
        self.assertEqual(alg_bh49["total_tiles"], 15)

        r_bgm36 = certify_surface_ppr_factory(
            {"scheme": "surface-bgm36-ccz", "physical_p": "1/10000", "d0": 5, "d_fac": 9, "r_inj": 3, "peierls_options": po}
        )
        self.assertEqual(r_bgm36["unit_qubits"], 21 * 2 * 9 * 9)
        self.assertEqual(r_bgm36["outputs_per_delivery"], 1)
        self.assertEqual(r_bgm36["output_patches_per_delivery"], 3)
        self.assertFalse(r_bgm36["batch_correlated"])
        self.assertGreater(Fraction(r_bgm36["accept_prob_lower_exact"]), Fraction(9, 10))

        r_bh14_ccz = certify_surface_two_stage_ccz_factory(
            {"scheme": "surface-bh14-ccz", "physical_p": "1/10000", "d0": 5, "d1": 7, "d2": 9, "r_inj": 3, "peierls_options": po}
        )
        self.assertEqual(r_bh14_ccz["outputs_per_delivery"], 2)
        self.assertEqual(r_bh14_ccz["output_patches_per_delivery"], 6)
        self.assertTrue(r_bh14_ccz["batch_correlated"])
        self.assertGreater(Fraction(r_bh14_ccz["accept_prob_lower_exact"]), 0)
        self.assertEqual(r_bh14_ccz["stage1"]["grid_tiles"]["total_tiles"], 15)
        # Eight BH14 banks supply two T states each to two eight-input Cube-8 cores.
        self.assertEqual(r_bh14_ccz["unit_qubits"], 8 * (15 * 2 * 7**2) + 2 * (12 * 2 * 9**2))

        from ftqc_compose.surface_magic_factory import _build_corner_injection_no_q0_circuit
        c_inj = _build_corner_injection_no_q0_circuit(5, "Z", 5)
        q0_cx = [op for tick in c_inj.ticks for op in tick if op.name == "CX" and 0 in op.qs]
        self.assertTrue(any(not op.noisy for op in q0_cx) and any(op.noisy for op in q0_cx))

        with self.assertRaisesRegex(ValueError, "NOISE-RATE-MISMATCH"):
            certify_surface_ppr_factory({"scheme": "surface-bgm36-ccz", "physical_p": "1/10000", "d0": 5, "d_fac": 7, "noise_rates": {"p_2q": "1/10000"}})

        # Theorem S1-C INSUFFICIENT-INJECTION-SLOT refusal when 2*d_fac < r_inj*t_ps + d0 (d0=5 has t_ps=2 -> 17 > 14)
        with self.assertRaisesRegex(ValueError, "INSUFFICIENT-INJECTION-SLOT"):
            certify_surface_ppr_factory({"scheme": "surface-recycled-rm15-t", "physical_p": "1/10000", "d0": 5, "d_fac": 7, "r_inj": 6})

        # T1-S1 d=3 3-patch rotated surface-code merge+split strip sanity check vs 2 * surg(3)
        from ftqc_codes.codes import rotated_plaquettes

        data_coords = {}
        for rl in range(3):
            for cl in range(3):
                data_coords[rl * 3 + cl] = (2 * rl, 2 * cl)
                data_coords[9 + rl * 3 + cl] = (2 * (5 - rl), 2 * cl)
                data_coords[18 + rl * 3 + cl] = (2 * (6 + rl), 2 * cl)
        coord_to_q = {v: k for k, v in data_coords.items()}
        split_checks = []
        for pid, off_fn in [(0, lambda r, c: (r, c)), (1, lambda r, c: (10 - r, c)), (2, lambda r, c: (12 + r, c))]:
            base_q = pid * 9
            for kind, (i, j), cells in rotated_plaquettes(3):
                ctr = off_fn(2 * i - 1, 2 * j - 1)
                sites = tuple(sorted(base_q + q for q in cells.values()))
                split_checks.append((kind, ctr, sites, pid))
        by_ctr = {}
        for kind, ctr, sites, _pid in split_checks:
            if ctr in by_ctr:
                by_ctr[ctr] = (kind, tuple(sorted(set(by_ctr[ctr][1]) | set(sites))))
            else:
                by_ctr[ctr] = (kind, sites)
        by_ctr[(5, -1)] = ("Z", (6, 15))
        by_ctr[(5, 3)] = ("Z", (7, 8, 16, 17))
        by_ctr[(11, 1)] = ("Z", (9, 10, 18, 19))
        by_ctr[(11, 5)] = ("Z", (11, 20))
        anc_ids = {ctr: 27 + idx for idx, ctr in enumerate(sorted(by_ctr))}
        n_tot = 27 + len(anc_ids)
        orders = {"X": [(-1, -1), (-1, 1), (1, -1), (1, 1)], "Z": [(-1, -1), (1, -1), (-1, 1), (1, 1)]}
        split_main, split_extra, seen_c = [], [], set()
        for kind, ctr, sites, pid in split_checks:
            if ctr not in seen_c:
                seen_c.add(ctr)
                split_main.append((kind, ctr, sites, anc_ids[ctr], pid))
            else:
                split_extra.append((kind, ctr, sites, anc_ids[ctr], pid))
        merged_list = [(k, ctr, sites, anc_ids[ctr], -1) for ctr, (k, sites) in sorted(by_ctr.items())]

        total_3patch = Fraction(0, 1)
        for sec in ("Z", "X"):
            ticks = [[Op("R" if sec == "Z" else "RX", (q,), noisy=True) for q in range(27)]]
            live_data = set(range(27))
            mc = [0]

            def run_round(clist):
                live_now = live_data | {m for _, _, _, m, _ in clist}
                busy_m = {m for _, _, _, m, _ in clist}
                ticks.append(
                    [Op("RX" if k == "X" else "R", (m,), noisy=True) for k, _, _, m, _ in clist]
                    + [Op("I", (q,), noisy=True) for q in sorted(live_now - busy_m)]
                )
                for step in range(4):
                    ops = []
                    for k, ctr, sites, m, _ in clist:
                        di, dj = orders[k][step]
                        q = coord_to_q.get((ctr[0] + di, ctr[1] + dj))
                        if q is not None and q in sites:
                            ops.append(Op("CX", (m, q) if k == "X" else (q, m), noisy=True))
                    busy = {q for op in ops for q in op.qs}
                    ticks.append(ops + [Op("I", (q,), noisy=True) for q in sorted(live_now - busy)])
                ticks.append(
                    [Op("MX" if k == "X" else "M", (m,), noisy=True) for k, _, _, m, _ in clist]
                    + [Op("I", (q,), noisy=True) for q in sorted(live_now - busy_m)]
                )
                out = {(ctr, pid): mc[0] + idx for idx, (_k, ctr, _s, _m, pid) in enumerate(clist)}
                mc[0] += len(clist)
                return out

            pre_m = run_round(split_main)
            pre_m.update(run_round(split_extra))
            merge_ms = [run_round(merged_list) for _ in range(3)]
            post_ms = []
            for _ in range(3):
                pm = run_round(split_main)
                pm.update(run_round(split_extra))
                post_ms.append(pm)
            ticks.append([Op("M" if sec == "Z" else "MX", (q,), noisy=True) for q in range(27)])
            data_m = {q: mc[0] + q for q in range(27)}
            dets = []
            for k, ctr, _sites, pid in split_checks:
                if k == sec:
                    dets.append([pre_m[(ctr, pid)]])
            for ctr, (_k, _s) in sorted(by_ctr.items()):
                if ctr in ((5, -1), (5, 3), (11, 1), (11, 5)):
                    continue
                elif ctr in ((5, 1), (11, 3)):
                    pids = [pid for _, c2, _, pid in split_checks if c2 == ctr]
                    dets.append([pre_m[(ctr, p)] for p in pids] + [merge_ms[0][(ctr, -1)]])
                else:
                    pids = [pid for _, c2, _, pid in split_checks if c2 == ctr]
                    dets.append([pre_m[(ctr, pids[0])], merge_ms[0][(ctr, -1)]])
            for r in range(1, 3):
                for ctr in sorted(by_ctr):
                    dets.append([merge_ms[r - 1][(ctr, -1)], merge_ms[r][(ctr, -1)]])
            for ctr in ((5, 1), (11, 3)):
                pids = [pid for _, c2, _, pid in split_checks if c2 == ctr]
                dets.append([merge_ms[2][(ctr, -1)]] + [post_ms[0][(ctr, p)] for p in pids])
            for k, ctr, _sites, pid in split_checks:
                if ctr not in ((5, 1), (11, 3)):
                    dets.append([merge_ms[2][(ctr, -1)], post_ms[0][(ctr, pid)]])
            for r in range(1, 3):
                for k, ctr, _sites, pid in split_checks:
                    dets.append([post_ms[r - 1][(ctr, pid)], post_ms[r][(ctr, pid)]])
            for k, ctr, sites, pid in split_checks:
                if k == sec:
                    dets.append([post_ms[2][(ctr, pid)]] + [data_m[q] for q in sites])
            obs_list = (
                [
                    [data_m[0], data_m[1], data_m[2]],
                    [merge_ms[0][(c, -1)] for c in ((5, -1), (5, 3), (11, 1), (11, 5))],
                ]
                if sec == "Z"
                else [[data_m[q] for q in (0, 3, 6, 9, 12, 15, 18, 21, 24)]]
            )
            for ob in obs_list:
                circ = Circuit(ticks, n=n_tot, detectors=dets, observables=[ob], name=f"strip3_{sec}")
                mg_s = extract_matching_graph_from_circuit(circ, "1/10000", sector=sec, noise="depolarizing")
                rs = certify_matching_peierls(mg_s)
                self.assertEqual(rs["d_circ"], 3)
                total_3patch += Fraction(rs["ler_hi_exact"])
        surg3 = _cached_surface_surgery_ler(3, 3, "1/10000", "depolarizing")
        self.assertGreater(total_3patch, surg3)
        self.assertLessEqual(total_3patch, 2 * surg3)

    def test_p2_t1_s2_pooled_end_to_end_and_soft_audit(self):
        from fractions import Fraction
        from ftqc_compose.surface_magic_factory import (
            audit_soft_cultivation_vs_surface_ppr,
            certify_surface_ppr_factory,
        )

        # Exact T1-S2 binomial rational checks verified against end-to-end macro-box evaluator
        der_t = certify_surface_ppr_factory(
            {"scheme": "surface-bh49-t", "physical_p": "1/10000", "d0": 5, "d_fac": 9, "r_inj": 3}
        )
        uq = int(der_t["unit_qubits"])
        ut = int(der_t.get("unit_rounds", der_t["unit_ticks"]))
        kmx_str = "\n".join([
            "REGISTER r0 \"in\"",
            "APPEND_TO_REGISTER q0 r0",
            "APPEND_TO_REGISTER q1 r0",
            "CCX q0 q1 q2",
            "HMR q2 b0",
            "CZ q0 q1 if b0",
            "CX q0 q1",
        ])
        spec = _surface_pilot_spec()
        spec["schema_version"] = 3
        spec["noise_model"] = "IID-Dep"
        spec["p"] = "1/10000"
        spec["strict_competition"] = True
        spec["target_eps"] = "1/2"
        spec["intrinsic"] = {"mode": "exact-zero"}
        spec["logical_checks"] = [{"kind": "kmx-hmr", "name": "t_gate_test", "kmx": kmx_str}]
        mux_q = 4 * (2 * 9 * 9)
        drain_t = 9
        pool_q = 3 * uq + mux_q
        tot_t = ut + drain_t
        rows = 40
        fac_cols = (pool_q + rows - 1) // rows
        data_cols = 4
        cols = fac_cols + data_cols + 2
        spec["lowering_map"] = {
            "reaction_latency_ticks": 0,
            "min_logical_depth_ticks": tot_t + 9,
            "magic_resource_weights": {"T": 1, "TDG": 1, "CCX": 1, "AND": 1, "CCZ": 1},
            "resource_to_magic_units": {"t_d9": 1},
            "min_clifford_windows": 2,
            "min_spectator_memory_windows": 1,
        }
        spec["schedule"] = {
            "mode": "macro-boxes",
            "Q_peak": 54 + pool_q,
            "D_ticks": tot_t + 9,
            "grid": {"rows": rows, "cols": cols, "couplings": [[[0, 0], [0, 1]], [[1, 0], [1, 1]]]},
            "grid_floorplan": {
                "rows": rows,
                "cols": cols,
                "tick_bands": [
                    {
                        "t_start": 0,
                        "t_end": tot_t,
                        "regions": [
                            {"name": "pool_bank", "role": "factory", "rect": [0, 0, rows, fac_cols], "qubits": pool_q},
                            {"name": "idle_data", "role": "idle", "rect": [0, fac_cols, rows, fac_cols + data_cols], "qubits": 54},
                        ],
                        "magic_routes": [{"path": ["pool_bank", "idle_data"]}],
                    },
                    {
                        "t_start": tot_t,
                        "t_end": tot_t + 9,
                        "regions": [
                            {"name": "data_a", "role": "patch", "rect": [0, 0, 6, 5], "qubits": 27},
                            {"name": "data_b", "role": "patch", "rect": [0, 5, 6, 10], "qubits": 27},
                        ],
                        "surgery_seams": [{"a": "data_a", "b": "data_b"}],
                        "magic_routes": [{"path": ["data_a", "data_b"]}],
                    },
                ],
            },
            "live_intervals": [[0, 54, 0, tot_t + 9, "wire"]],
            "boxes": [
                {"name": "idle_spec", "kind": "idle", "q_start": 0, "q_end": 54, "t_start": 0, "t_end": tot_t, "locations": 54 * tot_t},
                {
                    "name": "bh49_pool",
                    "kind": "factory",
                    "q_start": 54,
                    "q_end": 54 + pool_q,
                    "t_start": 0,
                    "t_end": tot_t,
                    "locations": pool_q * tot_t,
                    "produces": {
                        "kind": "t_d9",
                        "deliveries": 1,
                        "outputs_per_delivery": 1,
                        "retry_mode": "pooled",
                        "pool_size": 3,
                        "pool_mux_qubits": mux_q,
                        "pool_drain_ticks": drain_t,
                        "corr_width": 1,
                        "corr_length": 4,
                        "corridor_distance": 9,
                        "output_patches_per_delivery": 1,
                        "unit_qubits": uq,
                        "unit_ticks": ut,
                        "accept_prob_lower": der_t["accept_prob_lower"],
                        "batch_correlated": False,
                        "account_rejection": True,
                    },
                },
                {"name": "data_act", "kind": "active", "q_start": 0, "q_end": 54, "t_start": tot_t, "t_end": tot_t + 9, "locations": 54 * 9, "consumes": [{"kind": "t_d9", "count": 1, "batch_mode": "single"}]},
            ],
        }
        spec["ft_bound"] = {
            "engine": "windowed-matching-peierls",
            "distance": 9,
            "buffer_rounds": 9,
            "peierls_options": {"mgf_mode": "bernoulli"},
            "consumed_resources": {"t_d9": 1},
            "surface_factories": {"t_d9": {"scheme": "surface-bh49-t", "d0": 5, "d_fac": 9, "r_inj": 3}},
            "clifford_windows": [
                {"kind": "surface_memory", "distance": 9, "rounds": 9, "count": 1},
                {"kind": "patch_pair", "distance": 9, "rounds": 9, "count": 1},
            ],
        }
        res = evaluate(spec)
        self.assertEqual(res["status"], "certified")
        self.assertTrue(res["competition_eligible"])
        self.assertGreater(Fraction(res["ft_bound_summary"]["pool_corridor_error_upper"]), 0)

        soft_aud = audit_soft_cultivation_vs_surface_ppr(
            {"scheme": "surface-bh49-t", "physical_p": "1/10000", "d0": 5, "d_fac": 9, "r_inj": 3}
        )
        self.assertFalse(soft_aud["closed_box_eligible"])
        self.assertEqual(soft_aud["refusal_code"], "CULTIVATION-ESCAPE-GAP")

    def test_p3_t1_s3_exact_bernoulli_and_5rate_checks(self):
        from fractions import Fraction
        from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit
        from ftqc_faults.audit.circuit import Circuit, Op

        # Connected rep3_3r small distance check: Bernoulli <= Legacy and non-trivial < 1
        rep3 = Circuit(
            ticks=[
                [Op("RX", (q,)) for q in range(3)],
                [Op("RX", (3,)), Op("RX", (4,)), Op("I", (0,)), Op("I", (1,)), Op("I", (2,))],
                [Op("CX", (3, 0)), Op("CX", (4, 1)), Op("I", (2,))],
                [Op("CX", (3, 1)), Op("CX", (4, 2)), Op("I", (0,))],
                [Op("MX", (3,)), Op("MX", (4,)), Op("I", (0,)), Op("I", (1,)), Op("I", (2,))],
                [Op("MX", (q,)) for q in range(3)],
            ],
            n=5,
            detectors=[[0], [1], [0, 2, 3], [1, 3, 4]],
            observables=[[2, 3, 4]],
            name="rep3_p3_check",
        )
        mg = extract_matching_graph_from_circuit(rep3, "1/1000", sector="X", noise="depolarizing")
        res_l = certify_matching_peierls(mg, mgf_mode="legacy")
        res_b = certify_matching_peierls(mg, mgf_mode="bernoulli", optimize_chernoff_t=True)
        self.assertLessEqual(Fraction(res_b["ler_hi_exact"]), Fraction(res_l["ler_hi_exact"]))


if __name__ == "__main__":
    unittest.main()
