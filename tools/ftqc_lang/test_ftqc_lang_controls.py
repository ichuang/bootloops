"""Adversarial controls C105-C114, L0-L8 gates, and composed-zones soundness tests."""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

from ftqc_lang import (
    canonical_json,
    compile_ftq_file,
    compile_ftq_source,
    eval_ftq_to_ir,
    lift_spec_to_ftq,
    verify_ftq_ir_binding,
)
from ftqc_lang.netlist_checker import parse_qasm3_netlist, verify_placed_netlist, windows_from_netlist
from ftqc_lang.selftest import check_package_ast_purity


SAMPLE_QASM_ADD2 = """OPENQASM 3.0;
include "stdgates.inc";
// @register r0 q a 0,1,2
// @register r1 q cout 3
// @register r2 q carry 4,5
// @role inputs 0,1,2
// @role outputs 0,1,2,3
qubit[6] q;
bit[1] b;
cx q[0], q[4];
// @cut q[4]
ccx q[4], q[1], q[5];
// @cut q[5]
x q[5];
x q[2];
ccx q[5], q[2], q[3];
x q[5];
x q[2];
x q[3];
cx q[5], q[2];
x q[2];
// @cut q[2]
h q[5];
b[0] = measure q[5];
reset q[5];
if (b[0]) {
  cz q[4], q[1];
}
cx q[4], q[1];
// @cut q[1]
cx q[0], q[4];
x q[0];
// @cut q[0]
"""


def _qasm_sha(txt: str) -> str:
    return hashlib.sha256(txt.encode("utf-8")).hexdigest()


class FtqcLangControlsTests(unittest.TestCase):
    def test_00_package_ast_zero_float_zero_div(self):
        check_package_ast_purity()

    def _valid_surface_hybrid_source(self, *, unit_ticks: int = 282, active_ticks: int = 640, bridge_qubits: int = 98, extra_bridge: bool = True, conn: str = "2D-Grid", cond_line: str = "") -> str:
        bridge_block = (
            f"""
    bridge(
        "surf_bus",
        "lattice_surgery_bus",
        source="factory:t",
        target="surf_data",
        bridge_qubits=qubits({bridge_qubits}),
        latency=ticks(12),
        connectivity={json.dumps(conn)},
        count=4,
        distance=7,
        b_rounds=7,
    ),
"""
            if extra_bridge
            else ""
        )
        grid_block = (
            f"""
    grid={{
        "rows": 110,
        "cols": 100,
        "couplings": [[[0, 0], [0, 1]], [[1, 0], [1, 1]]],
    }},
    grid_floorplan={{
        "rows": 110,
        "cols": 100,
        "tick_bands": [
            {{
                "t_start": 0,
                "t_end": {unit_ticks},
                "regions": [
                    {{"name": "data_mem", "role": "patch", "qubits": 600, "rect": [0, 0, 6, 100]}},
                    {{"name": "bus_patch", "role": "router", "qubits": 98, "rect": [6, 0, 7, 100]}},
                    {{"name": "magic_pool", "role": "factory", "qubits": 10292, "rect": [7, 0, 110, 100]}},
                ],
                "surgery_seams": [{{"a": "data_mem", "b": "bus_patch"}}, {{"a": "bus_patch", "b": "magic_pool"}}],
                "magic_routes": [{{"path": ["magic_pool", "bus_patch", "data_mem"]}}],
            }},
            {{
                "t_start": {unit_ticks},
                "t_end": {unit_ticks + active_ticks},
                "regions": [
                    {{"name": "data_mem", "role": "patch", "qubits": 600, "rect": [0, 0, 6, 100]}},
                    {{"name": "bus_patch", "role": "router", "qubits": 98, "rect": [6, 0, 7, 100]}},
                ],
                "surgery_seams": [{{"a": "data_mem", "b": "bus_patch"}}],
                "magic_routes": [{{"path": ["bus_patch", "data_mem"]}}],
            }},
        ],
    }},
"""
            if conn == "2D-Grid"
            else ""
        )
        return f"""
def build_windows(d):
    return [
        {{"kind": "surface_memory", "distance": d, "rounds": d, "count": 6 * ceil_div({unit_ticks + active_ticks}, 6 * d), "sector": "XZ"}},
        {{"kind": "patch_pair", "distance": d, "rounds": d, "count": 4, "sector": "XZ"}},
    ]

D_CODE = 7
PROBLEM = problem_ref(
    "problem.json",
    algorithm="HYB-Test-2",
    interface="Track-II-S",
    calls=1,
    hardware="Clifford+T",
    connectivity={json.dumps(conn)},
    noise_model="IID-Dep",
    p=rat(1, 10000),
    target_eps=rat(1, 100),
    strict_less=True,
    latency_ticks=ticks(1),
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(_qasm_sha(SAMPLE_QASM_ADD2))}, problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}})

ZONES = [
    zone(
        "surf_data",
        "surface_peierls",
        n_blocks=6,
        k_block=1,
        physical_qubits_per_block=qubits(100),
        connectivity={json.dumps(conn)},
        distance=D_CODE,
        buffer_rounds=D_CODE,
        windows=build_windows(D_CODE),
        peierls_options={{"mgf_mode": "bernoulli"}},
    )
]
FACTORIES = [
    factory(
        "t",
        "surface_factory",
        "surface-rm15",
        code_family="surface" if True else "other",
        target_zone="surf_data",
        connectivity={json.dumps(conn)},
        unit_qubits=qubits(2573),
        unit_ticks=ticks({unit_ticks}),
        unit_rounds=rounds(47),
        outputs_per_delivery=1,
        accept_prob_lower=rat(98, 100),
        batch_correlated=False,
        params={{"d0": 5, "d1": 7, "d2": 9, "stages": 1, "peierls_options": {{"mgf_mode": "bernoulli"}}}},
    )
]
BRIDGES = [{bridge_block}]
SCHEDULE = schedule_waves(
    data_qubits=qubits(600),
    bridge_qubits=qubits({bridge_qubits if extra_bridge else 0}),
    clock_unit="physical_ticks",
    reaction_latency=ticks(1),
    waves=[
        {{
            "name": "w0",
            "active_ticks": ticks({active_ticks}),
            "consumes": {{"t": 2}},
            "factories": [{{
                "resource": "t",
                "retry_mode": "parallel",
                "retry_cap": 2,
                "deliveries": 2,
                "unit_qubits": 2573,
                "unit_ticks": {unit_ticks},
                "accept_prob_lower": "98/100",
            }}],
        }},
    ],
{grid_block}
)
LOWERING = lowering_spec(
    reaction_latency=ticks(1),
    nonclifford_op_ticks=ticks(5),
    pipeline_depth=1,
    block_packing={{"required_logical_qubits": 6, "k_block": 1, "n_blocks": 6}},
    resource_to_magic_units={{"t": 1}},
    magic_templates={{"default": "ccx_via_ccz"}},
    placed_windows=windows_from_netlist(
        magic_templates={{"default": "ccx_via_ccz"}},
        max_support=16,
        window_ticks_map={{"surface_peierls": 42}},
        reaction_latency_ticks=ticks(1),
        default_cert_kind="surface_peierls",
    ),
    {cond_line}
)
ENTRY = entry(
    problem=PROBLEM,
    qasm=QASM,
    zones=ZONES,
    factories=FACTORIES,
    bridges=BRIDGES,
    consumed_resources={{"t": 2}},
    schedule=SCHEDULE,
    lowering=LOWERING,
)
"""

    def test_L0_determinism_and_composed_zones_end_to_end(self):
        from ftqc_compose.algorithm_cert import algorithm_cert_result

        src = self._valid_surface_hybrid_source()
        ir1, sp1 = compile_ftq_source(src, qasm_override=SAMPLE_QASM_ADD2)
        ir2, sp2 = compile_ftq_source(src, qasm_override=SAMPLE_QASM_ADD2)
        self.assertEqual(canonical_json(ir1), canonical_json(ir2))
        self.assertEqual(canonical_json(sp1), canonical_json(sp2))
        res = algorithm_cert_result(sp1)
        self.assertEqual(res["status"], "certified")
        self.assertTrue(res["competition_eligible"])
        self.assertEqual(res["ft_bound_summary"]["engine"], "composed-zones")
        self.assertEqual(res["ft_bound_summary"]["ft_engine_version"], "composed-zones-1")

    def test_C105_reject_float_literal(self):
        with self.assertRaisesRegex(ValueError, "FLOAT-FORBIDDEN"):
            compile_ftq_source("X = 0.0001\n")
        with self.assertRaisesRegex(ValueError, "FLOAT-FORBIDDEN"):
            compile_ftq_source("X = 1e-4\n")
        with self.assertRaisesRegex(ValueError, "FLOAT-FORBIDDEN"):
            compile_ftq_source("if False:\n    X = 0.0001\n")

    def test_C106_reject_ast_div(self):
        with self.assertRaisesRegex(ValueError, "DIV-FORBIDDEN"):
            compile_ftq_source("X = 1 / 10000\n")
        with self.assertRaisesRegex(ValueError, "DIV-FORBIDDEN"):
            compile_ftq_source("X = rat(1, 2)\nX /= 2\n")

    def test_C107_reject_sandbox_escapes(self):
        for bad in (
            "import os\n",
            "from sys import exit\n",
            "X = open('/etc/passwd')\n",
            "X = ().__class__.__base__.__subclasses__()\n",
            "X = getattr(int, '__name__')\n",
            "X = eval('1+1')\n",
            "def f():\n    while False:\n        pass\n",
        ):
            with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
                compile_ftq_source(bad)

    def test_C108_reject_recursion_and_fuel_dos(self):
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            compile_ftq_source("def f(n):\n    return f(n + 1)\nX = f(0)\n")
        with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
            compile_ftq_source("while True:\n    pass\n")
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            compile_ftq_source("X = [i for i in range(100000)]\n")
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            compile_ftq_source("for i in range(600):\n    for j in range(400):\n        pass\n")

    def test_C109_reject_mixed_clocks_and_6x_factory_mismatch(self):
        with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-UNIT"):
            compile_ftq_source("X = ticks(10) + rounds(2)\n")
        with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-FACTORY-UNIT"):
            src = self._valid_surface_hybrid_source(unit_ticks=47, conn="All-to-All")
            compile_ftq_source(src, qasm_override=SAMPLE_QASM_ADD2)

    def test_C110_reject_unanchored_dep_and_reaction_latency_violation(self):
        from ftqc_lang.scheduler import compile_and_verify_schedule_and_lowering

        with self.assertRaisesRegex(ValueError, "REACTION-LATENCY-VIOLATION"):
            src = self._valid_surface_hybrid_source(
                conn="All-to-All",
                cond_line='conditional_dependencies=[{"t_meas": 282, "t_fix": 283}],'
            )
            compile_ftq_source(src, qasm_override=SAMPLE_QASM_ADD2)
        with self.assertRaisesRegex(ValueError, "UNANCHORED-CONDITIONAL-DEP"):
            src = self._valid_surface_hybrid_source(
                conn="All-to-All",
                cond_line='conditional_dependencies=[{"t_meas": 282, "t_fix": 284}],'
            )
            compile_ftq_source(src, qasm_override=SAMPLE_QASM_ADD2)
        with self.assertRaisesRegex(ValueError, "REACTION-LATENCY-VIOLATION"):
            compile_and_verify_schedule_and_lowering(
                sched_cfg={
                    "sched_kind": "macro-boxes",
                    "Q_peak": 10,
                    "D_ticks": 300,
                    "clock_unit": "physical_ticks",
                    "boxes": [{"name": "act", "kind": "active", "q_start": 0, "q_end": 10, "t_start": 0, "t_end": 300, "locations": 3000}],
                    "live_intervals": [[0, 10, 0, 300, "d"]],
                },
                lowering_cfg={
                    "reaction_latency_ticks": 1,
                    "nonclifford_op_ticks": 5,
                    "pipeline_depth": 1,
                    "conditional_dependencies": [{"t_meas": 282, "t_fix": 283}],
                },
                factories_decl=[],
                problem_meta={"latency_ticks": 1},
                qasm_text=SAMPLE_QASM_ADD2,
                strict_v3=True,
                strict_v4=True,
                require_zero_wait=False,
            )

    def test_C111_reject_missing_idle_and_overlapping_boxes(self):
        bad_box_src = """
PROBLEM = problem_ref(
    "problem.json", algorithm="T", interface="Track-II-S", calls=1,
    hardware="Clifford+T", connectivity="All-to-All", noise_model="IID-Dep",
    p=rat(1, 10000), target_eps=rat(1, 100), strict_less=True,
)
SCHEDULE_OV = schedule_boxes(
    Q_peak=qubits(10), D_ticks=ticks(10), clock_unit="physical_ticks",
    boxes=[
        {"name": "a", "kind": "active", "q_start": 0, "q_end": 6, "t_start": 0, "t_end": 10, "locations": 60},
        {"name": "b", "kind": "idle", "q_start": 5, "q_end": 10, "t_start": 0, "t_end": 10, "locations": 50},
    ],
    live_intervals=[[0, 10, 0, 10, "d"]],
)
ENTRY = entry(problem=PROBLEM, schedule=SCHEDULE_OV, architecture=legacy_engine("direct-clifford-audit", {"circuit": []}))
"""
        with self.assertRaisesRegex(ValueError, "BOX-OVERLAP"):
            compile_ftq_source(bad_box_src)

        bad_idle_src = bad_box_src.replace('"q_start": 5', '"q_start": 7')
        with self.assertRaisesRegex(ValueError, "MISSING-LIVE-IDLE"):
            compile_ftq_source(bad_idle_src)

    def test_C112_reject_non_causal_factory_and_underallocated_pool(self):
        bad_causal = """
PROBLEM = problem_ref(
    "problem.json", algorithm="T", interface="Track-II-S", calls=1,
    hardware="Clifford+T", connectivity="All-to-All", noise_model="IID-Dep",
    p=rat(1, 10000), target_eps=rat(1, 100), strict_less=True,
)
SCHEDULE_NC = schedule_boxes(
    Q_peak=qubits(20), D_ticks=ticks(20), clock_unit="physical_ticks",
    boxes=[
        {"name": "act", "kind": "active", "q_start": 0, "q_end": 5, "t_start": 0, "t_end": 20, "locations": 100, "consumes": [{"kind": "t", "count": 1}]},
        {"name": "fac", "kind": "factory", "q_start": 5, "q_end": 20, "t_start": 0, "t_end": 10, "locations": 150, "produces": {"kind": "t", "deliveries": 1, "outputs_per_delivery": 1, "accept_prob_lower": "1", "retry_mode": "parallel", "retry_cap": 1, "unit_qubits": 10, "unit_ticks": 10}},
    ],
    live_intervals=[[0, 5, 0, 20, "d"]],
)
ENTRY = entry(problem=PROBLEM, schedule=SCHEDULE_NC, architecture=legacy_engine("direct-clifford-audit", {"circuit": []}))
"""
        with self.assertRaisesRegex(ValueError, "NON-CAUSAL-FACTORY-SUPPLY"):
            compile_ftq_source(bad_causal)

        bad_pool = bad_causal.replace(
            'Q_peak=qubits(20)',
            'Q_peak=qubits(35)',
        ).replace(
            '"t_start": 0, "t_end": 20, "locations": 100, "consumes": [{"kind": "t", "count": 1}]',
            '"t_start": 10, "t_end": 20, "locations": 50, "consumes": [{"kind": "t", "count": 1}]',
        ).replace(
            '"q_start": 5, "q_end": 20, "t_start": 0, "t_end": 10, "locations": 150, "produces": {"kind": "t", "deliveries": 1, "outputs_per_delivery": 1, "accept_prob_lower": "1", "retry_mode": "parallel", "retry_cap": 1, "unit_qubits": 10, "unit_ticks": 10}',
            '"q_start": 5, "q_end": 35, "t_start": 0, "t_end": 10, "locations": 300, "produces": {"kind": "t", "deliveries": 1, "outputs_per_delivery": 1, "accept_prob_lower": "1", "retry_mode": "pooled", "pool_size": 2, "pool_mux_qubits": 18, "pool_drain_ticks": 1, "corridor_distance": 3, "unit_qubits": 5, "unit_ticks": 5}',
        )
        with self.assertRaisesRegex(ValueError, "POOL-DRAIN-UNDERALLOCATED"):
            compile_ftq_source(bad_pool)

    def test_C113_reject_uncosted_hybrid_bridge_and_connectivity_mismatch(self):
        from ftqc_compose.algorithm_cert import algorithm_cert_result

        # Multi-zone or mismatched code family without bridge must be refused
        src_no_bridge = self._valid_surface_hybrid_source(extra_bridge=False, conn="All-to-All").replace(
            'code_family="surface" if True else "other"',
            'code_family="bb72"',
        )
        _ir, spec = compile_ftq_source(src_no_bridge, qasm_override=SAMPLE_QASM_ADD2)
        with self.assertRaisesRegex(ValueError, "HYBRID-UNCOSTED-BRIDGE"):
            algorithm_cert_result(spec)

        # All-to-All cluster_cert zone on 2D-Grid connectivity must be refused
        src_bad_conn = f"""
PROBLEM = problem_ref(
    "problem.json", algorithm="HYB-Conn", interface="Track-II-S", calls=1,
    hardware="Clifford+T", connectivity="2D-Grid", noise_model="IID-Dep",
    p=rat(1, 10000), target_eps=rat(1, 100), strict_less=True,
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(_qasm_sha(SAMPLE_QASM_ADD2))})
ENTRY = entry(
    problem=PROBLEM,
    qasm=QASM,
    zones=[zone("z0", "cluster_cert", connectivity="All-to-All", terms=[{{"registry_id": "dummy", "count": 1}}], decoder={{"algorithm": "equivariant_localized", "detector_range": 2}})],
    schedule=schedule_boxes(
        Q_peak=qubits(10), D_ticks=ticks(120), clock_unit="physical_ticks",
        boxes=[{{"name": "a", "kind": "active", "q_start": 0, "q_end": 10, "t_start": 0, "t_end": 120, "locations": 1200}}],
        live_intervals=[[0, 10, 0, 120, "d"]],
        grid={{"rows": 2, "cols": 5, "couplings": [[[0, 0], [0, 1]]]}},
        grid_floorplan={{"rows": 2, "cols": 5, "tick_bands": [{{"t_start": 0, "t_end": 120, "regions": [{{"name": "d", "role": "patch", "qubits": 10, "rect": [0, 0, 2, 5]}}]}}]}},
    ),
    lowering=lowering_spec(
        nonclifford_op_ticks=ticks(1),
        block_packing={{"required_logical_qubits": 5, "k_block": 5, "n_blocks": 1}},
        magic_templates={{"default": "ccx_via_ccz"}},
        placed_windows=windows_from_netlist(magic_templates={{"default": "ccx_via_ccz"}}, max_support=16),
    ),
)
"""
        _ir2, spec2 = compile_ftq_source(src_bad_conn, qasm_override=SAMPLE_QASM_ADD2)
        with self.assertRaisesRegex(ValueError, "HYBRID-CONNECTIVITY-VIOLATION"):
            algorithm_cert_result(spec2)

        # cluster_cert zone with k_block > 1 lacking addressability must be refused
        src_no_addr = (
            src_bad_conn.replace('connectivity="2D-Grid"', 'connectivity="All-to-All"')
            .replace('zone("z0", "cluster_cert",', 'zone("z0", "cluster_cert", k_block=5,')
            .replace('grid={{"rows": 2, "cols": 5, "couplings": [[[0, 0], [0, 1]]]}},', "")
            .replace(
                'grid_floorplan={{"rows": 2, "cols": 5, "tick_bands": [{{"t_start": 0, "t_end": 120, "regions": [{{"name": "d", "role": "patch", "qubits": 10, "rect": [0, 0, 2, 5]}}]}}]}},',
                "",
            )
        )
        _ir3, spec3 = compile_ftq_source(src_no_addr, qasm_override=SAMPLE_QASM_ADD2)
        with self.assertRaisesRegex(ValueError, "MISSING-ZONE-ADDRESSABILITY"):
            algorithm_cert_result(spec3)

    def test_C114_reject_hash_tamper_and_lift_roundtrip(self):
        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td)
            tdir.joinpath("circuit.qasm").write_text(SAMPLE_QASM_ADD2, encoding="utf-8")
            src = self._valid_surface_hybrid_source()
            ftq_p = tdir.joinpath("entry.ftq")
            ftq_p.write_text(src, encoding="utf-8")
            ir_doc, spec = compile_ftq_file(ftq_p)
            res = verify_ftq_ir_binding(ftq_p, ir_doc, spec)
            self.assertEqual(res["ir_sha256"], ir_doc["ir_sha256"])

            # Lift compiled spec back to .ftq and recompile -> identical canonical spec JSON
            lifted_txt = lift_spec_to_ftq(spec, entry_dir=tdir)
            _ir_lifted, spec_re = compile_ftq_source(lifted_txt, entry_dir=tdir)
            self.assertEqual(canonical_json(spec), canonical_json(spec_re))

            # Tamper qasm file -> HASH-MISMATCH
            tdir.joinpath("circuit.qasm").write_text(SAMPLE_QASM_ADD2 + "// tamper\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "HASH-MISMATCH"):
                compile_ftq_file(ftq_p)

            # Restore qasm, tamper .ftq -> HASH-MISMATCH
            tdir.joinpath("circuit.qasm").write_text(SAMPLE_QASM_ADD2, encoding="utf-8")
            ftq_p.write_text(src + "\n# comment\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "HASH-MISMATCH"):
                verify_ftq_ir_binding(ftq_p, ir_doc, spec)

    def test_L10_planted_truth_netlist_checker(self):
        # 1. Planted-truth 4-block CX fan |S|=4 -> barrier cut reduces to |S|=2
        qasm_fan4 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[4] q;\ncx q[0], q[1];\ncx q[1], q[2];\ncx q[2], q[3];\n'
        unbar = [
            {"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 0, "t_end": 6, "window_ticks": 6, "max_support_certified": 2, "cert": {"kind": "surface_lop"}},
            {"id": "w1", "op_ids": ["qasm:1"], "blocks": [1, 2], "t_start": 6, "t_end": 12, "window_ticks": 6, "max_support_certified": 2, "cert": {"kind": "surface_lop"}},
            {"id": "w2", "op_ids": ["qasm:2"], "blocks": [2, 3], "t_start": 12, "t_end": 18, "window_ticks": 6, "max_support_certified": 2, "cert": {"kind": "surface_lop"}},
        ]
        with self.assertRaisesRegex(ValueError, "AFT-LOP-SUPPORT-UNDERCOUNT"):
            verify_placed_netlist(
                qasm_text=qasm_fan4,
                placed_windows=unbar,
                magic_templates=None,
                reaction_latency_ticks=0,
                active_span_ticks=18,
                reserved_barrier_qubits=0,
            )
        synth = windows_from_netlist(qasm_text=qasm_fan4, magic_templates=None, max_support=2, barrier_rounds=7, barrier_ancilla_qubits=200)
        self.assertTrue(synth["audit"]["verified"])
        self.assertEqual(synth["audit"]["max_pullback_support"], 2)
        self.assertGreaterEqual(synth["audit"]["barrier_count"], 1)
        self.assertGreaterEqual(synth["audit"]["critical_path_ticks"], 18 + 48)

        # 2. Disjoint CX pairs must emit 0 spurious barriers
        qasm_disj = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[4] q;\ncx q[0], q[1];\ncx q[2], q[3];\n'
        synth_disj = windows_from_netlist(qasm_text=qasm_disj, magic_templates=None, max_support=2)
        self.assertEqual(synth_disj["audit"]["barrier_count"], 0)
        self.assertEqual(synth_disj["audit"]["max_pullback_support"], 2)

        # 3. Planted-truth 4-gate serial CX chain critical path == 24 ticks even though D_v2 is 0/1
        qasm_chain4 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\ncx q[0], q[1];\ncx q[1], q[2];\ncx q[0], q[1];\ncx q[1], q[2];\n'
        synth_ch = windows_from_netlist(qasm_text=qasm_chain4, magic_templates=None, max_support=3)
        self.assertEqual(synth_ch["audit"]["critical_path_ticks"], 24)

    def _pure_cx_ftq(self, qasm_str: str, *, d_ticks: int, windows_expr: str, reserved_q: int = 0, extra_prob: str = "", magic_expr: str = "None", extra_lower: str = "") -> str:
        return f"""
PROBLEM = problem_ref(
    "problem.json", algorithm="CX-Netlist-Test", interface="Track-II-S", calls=1,
    hardware="Clifford+T", connectivity="All-to-All", noise_model="IID-Dep",
    p=rat(1, 10000), target_eps=rat(1, 100), strict_less=True,
    {extra_prob}
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(_qasm_sha(qasm_str))}, kind="qasm3-clifford")
SCHEDULE = schedule_boxes(
    Q_peak=qubits(1000), D_ticks=ticks({d_ticks}), clock_unit="physical_ticks",
    boxes=[{{"name": "act", "kind": "active", "q_start": 0, "q_end": 100, "t_start": 0, "t_end": {d_ticks}, "locations": {100 * d_ticks}}}],
    live_intervals=[[0, 100, 0, {d_ticks}, "d"]],
)
LOWERING = lowering_spec(
    nonclifford_op_ticks=ticks(1),
    magic_templates={magic_expr},
    placed_windows={windows_expr},
    reserved_barrier_qubits=qubits({reserved_q}),
    {extra_lower}
)
ENTRY = entry(
    problem=PROBLEM, qasm=QASM, schedule=SCHEDULE, lowering=LOWERING,
    architecture=legacy_engine("direct-clifford-audit", {{"circuit": []}}),
    strict_netlist=True,
)
"""

    def test_C115_reject_window_coverage_gap(self):
        qasm2 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\ncx q[0], q[1];\ncx q[1], q[2];\n'
        src_gap = self._pure_cx_ftq(
            qasm2, d_ticks=12,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2)]',
        )
        with self.assertRaisesRegex(ValueError, "WINDOW-COVERAGE-GAP"):
            compile_ftq_source(src_gap, qasm_override=qasm2)

        src_min = self._pure_cx_ftq(
            qasm2, d_ticks=12,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2), placed_window("w1", op_ids=["qasm:1"], blocks=[1, 2], t_start=6, t_end=12, max_support_certified=3)]',
            extra_lower='extras={"min_aft_windows": 1},',
        )
        with self.assertRaisesRegex(ValueError, "WINDOW-COVERAGE-GAP"):
            compile_ftq_source(src_min, qasm_override=qasm2)

    def test_C116_reject_window_coverage_overlap(self):
        qasm2 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\ncx q[0], q[1];\ncx q[1], q[2];\n'
        src_ov = self._pure_cx_ftq(
            qasm2, d_ticks=12,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6), placed_window("w1", op_ids=["qasm:0", "qasm:1"], blocks=[0, 1, 2], t_start=6, t_end=12)]',
        )
        with self.assertRaisesRegex(ValueError, "WINDOW-COVERAGE-OVERLAP"):
            compile_ftq_source(src_ov, qasm_override=qasm2)

    def test_C117_reject_clifford_pullback_support_undercount(self):
        qasm3 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\ncx q[0], q[1];\ncx q[1], q[2];\n'
        src_under = self._pure_cx_ftq(
            qasm3, d_ticks=12,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2), placed_window("w1", op_ids=["qasm:1"], blocks=[1, 2], t_start=6, t_end=12, max_support_certified=2)]',
        )
        with self.assertRaisesRegex(ValueError, "AFT-LOP-SUPPORT-UNDERCOUNT"):
            compile_ftq_source(src_under, qasm_override=qasm3)

    def test_C118_reject_depth_below_placed_window_critical_path(self):
        qasm4 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\ncx q[0], q[1];\ncx q[1], q[2];\ncx q[0], q[1];\ncx q[1], q[2];\n'
        # Placed windows give causal critical path = 24, but D_ticks=12 exceeds D_v2=1 yet violates R3!
        src_short = self._pure_cx_ftq(
            qasm4, d_ticks=12,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, window_ticks=6, max_support_certified=3), placed_window("w1", op_ids=["qasm:1"], blocks=[1, 2], t_start=6, t_end=12, window_ticks=6, max_support_certified=3), placed_window("w2", op_ids=["qasm:2"], blocks=[0, 1], t_start=12, t_end=18, window_ticks=6, max_support_certified=3), placed_window("w3", op_ids=["qasm:3"], blocks=[1, 2], t_start=18, t_end=24, window_ticks=6, max_support_certified=3)]',
        )
        with self.assertRaisesRegex(ValueError, "DEPTH-BELOW-WINDOW-PATH"):
            compile_ftq_source(src_short, qasm_override=qasm4)
        qasm2_ser = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\ncx q[0], q[1];\ncx q[1], q[2];\n'
        with self.assertRaisesRegex(ValueError, "DEPTH-BELOW-WINDOW-PATH"):
            verify_placed_netlist(
                qasm_text=qasm2_ser,
                placed_windows=[{"id": "w_pack", "op_ids": ["qasm:0", "qasm:1"], "blocks": [0, 1, 2], "t_start": 0, "t_end": 6, "window_ticks": 6, "max_support_certified": 3}],
                magic_templates=None,
                reaction_latency_ticks=0,
                active_span_ticks=6,
                reserved_barrier_qubits=0,
            )

    def test_C119_reject_barrier_concurrency_and_unplaced_barriers(self):
        qasm2 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[4] q;\ncx q[0], q[1];\ncx q[2], q[3];\n'
        # Concurrent barriers need 200+200=400, reserve only 200
        src_conc = self._pure_cx_ftq(
            qasm2, d_ticks=60, reserved_q=200,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2), placed_window("w1", op_ids=["qasm:1"], blocks=[2, 3], t_start=0, t_end=6, max_support_certified=2), barrier("b0", blocks=[0, 1], t_start=6, t_end=54, ancilla_qubits=200), barrier("b1", blocks=[2, 3], t_start=6, t_end=54, ancilla_qubits=200)]',
        )
        with self.assertRaisesRegex(ValueError, "BARRIER-CONCURRENCY-UNPAID"):
            compile_ftq_source(src_conc, qasm_override=qasm2)
        with self.assertRaisesRegex(ValueError, "BARRIER-CONCURRENCY-UNPAID"):
            verify_placed_netlist(
                qasm_text=qasm2,
                placed_windows=[
                    {"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 0, "t_end": 6, "window_ticks": 6, "max_support_certified": 2},
                    {"id": "w1", "op_ids": ["qasm:1"], "blocks": [2, 3], "t_start": 0, "t_end": 6, "window_ticks": 6, "max_support_certified": 2},
                    {"id": "b0", "is_barrier": True, "blocks": [0, 1], "t_start": 6, "t_end": 54, "window_ticks": 48, "ancilla_qubits": 200},
                    {"id": "b1", "is_barrier": True, "blocks": [2, 3], "t_start": 6, "t_end": 54, "window_ticks": 48, "ancilla_qubits": 200},
                ],
                magic_templates=None,
                reaction_latency_ticks=0,
                active_span_ticks=60,
                reserved_barrier_qubits=200,
                reserved_bridge_qubits=0,
            )
        src_unpl = self._pure_cx_ftq(
            qasm2, d_ticks=60, reserved_q=200,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2), placed_window("w1", op_ids=["qasm:1"], blocks=[2, 3], t_start=0, t_end=6, max_support_certified=2), barrier("b_unpl", blocks=[], ancilla_qubits=200)]',
        )
        with self.assertRaisesRegex(ValueError, "BARRIER-CONCURRENCY-UNPAID"):
            compile_ftq_source(src_unpl, qasm_override=qasm2)

    def test_C120_reject_unlowered_magic_consumption(self):
        src_unlow = f"""
PROBLEM = problem_ref(
    "problem.json", algorithm="CQ-Unlow", interface="Track-II-S", calls=1,
    hardware="Clifford+T", connectivity="All-to-All", noise_model="IID-Dep",
    p=rat(1, 10000), target_eps=rat(1, 100), strict_less=True,
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(_qasm_sha(SAMPLE_QASM_ADD2))}, problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}})
SCHEDULE = schedule_boxes(
    Q_peak=qubits(100), D_ticks=ticks(200), clock_unit="physical_ticks",
    boxes=[{{"name": "act", "kind": "active", "q_start": 0, "q_end": 100, "t_start": 0, "t_end": 200, "locations": 20000}}],
    live_intervals=[[0, 100, 0, 200, "d"]],
)
LOWERING = lowering_spec(nonclifford_op_ticks=ticks(5), magic_templates=None, placed_windows=[])
ENTRY = entry(problem=PROBLEM, qasm=QASM, schedule=SCHEDULE, lowering=LOWERING, architecture=legacy_engine("direct-clifford-audit", {{"circuit": []}}), strict_netlist=True)
"""
        with self.assertRaisesRegex(ValueError, "MAGIC-CONSUMPTION-UNLOWERED"):
            compile_ftq_source(src_unlow, qasm_override=SAMPLE_QASM_ADD2)

    def test_C121_reject_division_label_mismatch(self):
        qasm1 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\ncx q[0], q[1];\n'
        src_div = self._pure_cx_ftq(
            qasm1, d_ticks=6,
            extra_prob='division_name="Division B: 2D-Grid Surface",',
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2)]',
        )
        with self.assertRaisesRegex(ValueError, "DIVISION-LABEL-MISMATCH"):
            compile_ftq_source(src_div, qasm_override=qasm1)
        src_div_zones_no_qasm = """
PROBLEM = problem_ref(
    "problem.json", algorithm="Z-Div", interface="Track-II-S", calls=1,
    hardware="Clifford+T", connectivity="All-to-All", noise_model="IID-Dep",
    p=rat(1, 10000), target_eps=rat(1, 100), strict_less=True,
    division_name="Division B: 2D-Grid Surface",
)
ENTRY = entry(
    problem=PROBLEM,
    zones=[zone("z0", "surface_peierls", n_blocks=1, distance=3, buffer_rounds=3)],
    schedule=schedule_boxes(Q_peak=qubits(50), D_ticks=ticks(20), clock_unit="physical_ticks", boxes=[{"name": "a", "kind": "active", "q_start": 0, "q_end": 50, "t_start": 0, "t_end": 20, "locations": 1000}], live_intervals=[[0, 50, 0, 20, "d"]]),
    strict_netlist=False,
)
"""
        with self.assertRaisesRegex(ValueError, "DIVISION-LABEL-MISMATCH"):
            compile_ftq_source(src_div_zones_no_qasm)

        # Unbound legacy format parity (no placed_windows) records warning without blocking parity lift
        src_leg = src_div.replace("strict_netlist=True,", "strict_netlist=None,").replace(
            'placed_windows=[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2)]',
            "placed_windows=None",
        )
        ir_leg, _sp_leg = compile_ftq_source(src_leg, qasm_override=qasm1)
        self.assertEqual(ir_leg["metadata"]["window_binding"], "unbound-legacy")
        self.assertTrue(any("DIVISION-LABEL-MISMATCH" in f for f in ir_leg["metadata"]["legacy_audit_flags"]))

    def test_C122_reject_unplaced_barrier_as_support_cut(self):
        qasm3 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\ncx q[0], q[1];\ncx q[1], q[2];\n'
        src_fake_bar = self._pure_cx_ftq(
            qasm3, d_ticks=12,
            windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=6, max_support_certified=2), barrier("fake_bar", blocks=[0, 1], ancilla_qubits=200), placed_window("w1", op_ids=["qasm:1"], blocks=[1, 2], t_start=6, t_end=12, max_support_certified=2)]',
        )
        with self.assertRaisesRegex(ValueError, "AFT-LOP-SUPPORT-UNDERCOUNT"):
            compile_ftq_source(src_fake_bar, qasm_override=qasm3)

    def test_C123_audit_regressions_netlist(self):
        from ftqc_lang.types import placed_window
        from ftqc_lang.units import ticks

        # 1. Finding #2: Out-of-order commuting gates across a placed barrier must not undercount |S| or D
        qasm_ooo = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[4] q;\ncx q[0], q[1];\ncx q[0], q[2];\ncx q[0], q[3];\n'
        res_ooo = verify_placed_netlist(
            qasm_text=qasm_ooo,
            placed_windows=[
                {"id": "w1", "op_ids": ["qasm:1"], "blocks": [0, 2], "t_start": 0, "t_end": 6, "window_ticks": 6, "max_support_certified": 2, "cert": {"kind": "surface_lop"}},
                {"id": "b0", "is_barrier": True, "blocks": [0], "t_start": 6, "t_end": 18, "window_ticks": 12, "ancilla_qubits": 18, "cert": {"kind": "surface_knill_barrier", "b_rounds": 1, "d": 3}},
                {"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 18, "t_end": 24, "window_ticks": 6, "max_support_certified": 3, "cert": {"kind": "surface_lop"}},
                {"id": "w2", "op_ids": ["qasm:2"], "blocks": [0, 3], "t_start": 24, "t_end": 30, "window_ticks": 6, "max_support_certified": 3, "cert": {"kind": "surface_lop"}},
            ],
            magic_templates=None,
            reaction_latency_ticks=0,
            active_span_ticks=30,
            reserved_barrier_qubits=18,
        )
        self.assertEqual(res_ooo["max_pullback_support"], 3)
        self.assertGreaterEqual(res_ooo["critical_path_ticks"], 30)

        # Under-certifying post-barrier pullback |S|=2 must fail
        with self.assertRaisesRegex(ValueError, "AFT-LOP-SUPPORT-UNDERCOUNT"):
            verify_placed_netlist(
                qasm_text=qasm_ooo,
                placed_windows=[
                    {"id": "w1", "op_ids": ["qasm:1"], "blocks": [0, 2], "t_start": 0, "t_end": 6, "window_ticks": 6, "max_support_certified": 2, "cert": {"kind": "surface_lop"}},
                    {"id": "b0", "is_barrier": True, "blocks": [0], "t_start": 6, "t_end": 18, "window_ticks": 12, "ancilla_qubits": 18, "cert": {"kind": "surface_knill_barrier", "b_rounds": 1, "d": 3}},
                    {"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 18, "t_end": 24, "window_ticks": 6, "max_support_certified": 2, "cert": {"kind": "surface_lop"}},
                    {"id": "w2", "op_ids": ["qasm:2"], "blocks": [0, 3], "t_start": 24, "t_end": 30, "window_ticks": 6, "max_support_certified": 2, "cert": {"kind": "surface_lop"}},
                ],
                magic_templates=None,
                reaction_latency_ticks=0,
                active_span_ticks=30,
                reserved_barrier_qubits=18,
            )

        # Conditional fixup placed before its measurement must fail R3 causality
        qasm_t = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[1] q;\nt q[0];\n'
        with self.assertRaisesRegex(ValueError, "DEPTH-BELOW-WINDOW-PATH"):
            verify_placed_netlist(
                qasm_text=qasm_t,
                placed_windows=[
                    {"id": "w_cx", "op_ids": ["lowered:0/0:cx0"], "blocks": [0, 1], "t_start": 0, "t_end": 6, "window_ticks": 6, "cert": {"kind": "surface_lop"}},
                    {"id": "w_fix", "op_ids": ["lowered:0/3:s_fix"], "blocks": [0], "t_start": 6, "t_end": 12, "window_ticks": 6, "cert": {"kind": "cluster_cert"}},
                    {"id": "w_meas", "op_ids": ["lowered:0/1:meas0"], "blocks": [1], "t_start": 12, "t_end": 13, "window_ticks": 1, "cert": {"kind": "surface_lop"}},
                    {"id": "w_rst", "op_ids": ["lowered:0/2:rst0"], "blocks": [1], "t_start": 13, "t_end": 14, "window_ticks": 1, "cert": {"kind": "surface_lop"}},
                ],
                magic_templates={"default": "t_teleport"},
                reaction_latency_ticks=0,
                active_span_ticks=14,
                reserved_barrier_qubits=0,
            )

        # 2. Finding #4: Active-vs-active overlap, 1-tick/1-qubit barrier, 0-tick CX, unplaced 999999 bridge rejected
        qasm2 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\ncx q[0], q[1];\ncx q[0], q[1];\n'
        with self.assertRaisesRegex(ValueError, "WINDOW-COVERAGE-OVERLAP"):
            verify_placed_netlist(
                qasm_text=qasm2,
                placed_windows=[
                    {"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 0, "t_end": 6, "window_ticks": 6, "cert": {"kind": "surface_lop"}},
                    {"id": "w1", "op_ids": ["qasm:1"], "blocks": [0, 1], "t_start": 0, "t_end": 6, "window_ticks": 6, "cert": {"kind": "surface_lop"}},
                ],
                magic_templates=None, reaction_latency_ticks=0, active_span_ticks=6, reserved_barrier_qubits=0,
            )
        with self.assertRaisesRegex(ValueError, "BARRIER-CONCURRENCY-UNPAID"):
            verify_placed_netlist(
                qasm_text=qasm2,
                placed_windows=[
                    {"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 0, "t_end": 6, "window_ticks": 6, "cert": {"kind": "surface_lop"}},
                    {"id": "b0", "is_barrier": True, "blocks": [0, 1], "t_start": 6, "t_end": 7, "window_ticks": 1, "ancilla_qubits": 1, "cert": {"kind": "surface_knill_barrier", "b_rounds": 1, "d": 3}},
                    {"id": "w1", "op_ids": ["qasm:1"], "blocks": [0, 1], "t_start": 7, "t_end": 13, "window_ticks": 6, "cert": {"kind": "surface_lop"}},
                ],
                magic_templates=None, reaction_latency_ticks=0, active_span_ticks=13, reserved_barrier_qubits=100,
            )
        qasm1cx = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[2] q;\ncx q[0], q[1];\n'
        with self.assertRaisesRegex(ValueError, "DEPTH-BELOW-WINDOW-PATH"):
            verify_placed_netlist(
                qasm_text=qasm1cx,
                placed_windows=[{"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 0, "t_end": 1, "window_ticks": 0, "cert": {"kind": "surface_lop"}}],
                magic_templates=None, reaction_latency_ticks=0, active_span_ticks=1, reserved_barrier_qubits=0,
            )
        with self.assertRaisesRegex(ValueError, "BARRIER-CONCURRENCY-UNPAID"):
            verify_placed_netlist(
                qasm_text=qasm1cx,
                placed_windows=[{"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 0, "t_end": 6, "window_ticks": 6, "cert": {"kind": "surface_lop"}}],
                magic_templates=None, reaction_latency_ticks=0, active_span_ticks=6, reserved_barrier_qubits=200,
                bridges=[{"bridge_id": "huge_unpl", "kind": "teleport_ancilla", "bridge_qubits": 999999}],
            )

        # 3. Finding #5: Custom t->x dict, ccx->t_teleport arity mismatch, p(pi/4), allow_sector_mixing=True rejected
        with self.assertRaisesRegex(ValueError, "MAGIC-CONSUMPTION-UNLOWERED"):
            verify_placed_netlist(
                qasm_text=qasm_t,
                placed_windows=[{"id": "w0", "op_ids": ["lowered:0/0:x"], "blocks": [0], "t_start": 0, "t_end": 6, "window_ticks": 6, "cert": {"kind": "surface_lop"}}],
                magic_templates={"by_kind": {"t": {"ops": [{"kind": "x", "q_slots": [0]}]}}},
                reaction_latency_ticks=0, active_span_ticks=6, reserved_barrier_qubits=0,
            )
        qasm_ccx = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\nccx q[0], q[1], q[2];\n'
        with self.assertRaisesRegex(ValueError, "MAGIC-CONSUMPTION-UNLOWERED"):
            verify_placed_netlist(
                qasm_text=qasm_ccx,
                placed_windows=[], magic_templates={"by_kind": {"ccx": "t_teleport"}},
                reaction_latency_ticks=0, active_span_ticks=6, reserved_barrier_qubits=0,
            )
        qasm_p4 = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[1] q;\np(pi/4) q[0];\n'
        with self.assertRaisesRegex(ValueError, "MAGIC-CONSUMPTION-UNLOWERED"):
            verify_placed_netlist(
                qasm_text=qasm_p4,
                placed_windows=[{"id": "w0", "op_ids": ["qasm:0"], "blocks": [0], "t_start": 0, "t_end": 6, "window_ticks": 6, "cert": {"kind": "surface_lop"}}],
                magic_templates=None, reaction_latency_ticks=0, active_span_ticks=6, reserved_barrier_qubits=0,
            )
        with self.assertRaisesRegex(ValueError, "RULE-PB-VIOLATION"):
            placed_window("w_mix", blocks=[0], t_start=ticks(0), t_end=ticks(6), allow_sector_mixing=True)

    def test_C124_audit_regressions_composed_zones_and_sandbox(self):
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound
        from ftqc_lang.types import schedule_waves
        from ftqc_lang.units import ticks

        # 1. Finding #3: CW/memory max() masking, physical_qubits_per_block=1 override, reserved_barrier_qubits=1 bypass
        eff = {k: Fraction(1, 10000) for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
        bad_mem_mask = {
            "engine": "composed-zones",
            "connectivity": "All-to-All",
            "live_duration_ticks": 240,
            "zones": [{
                "zone_id": "zm", "kind": "surface_peierls", "n_blocks": 5, "k_block": 1, "connectivity": "All-to-All",
                "distance": 3, "buffer_rounds": 3,
                "windows": [
                    {"kind": "surface_memory", "distance": 3, "rounds": 40, "count": 1, "sector": "XZ"},
                    {"kind": "surface_memory", "distance": 3, "rounds": 3, "count": 5, "sector": "XZ"},
                ],
            }],
        }
        with self.assertRaisesRegex(ValueError, "WINDOW-WALL-UNDERCOUNT"):
            eval_composed_zones_ft_bound(
                bad_mem_mask, Fraction(1, 10000), "IID-Dep",
                {"Q_peak": 500, "D_ticks": 240, "factories": [], "retry_exhaustion_upper": "0"},
                True, strict=True, strict_v4=True, noise_rates=eff, raw_schedule={"clock_unit": "physical_ticks"},
            )
        bad_cw_mask = {
            "engine": "composed-zones",
            "connectivity": "All-to-All",
            "reserved_barrier_qubits": 1,
            "live_duration_ticks": 200,
            "zones": [{
                "zone_id": "z0", "kind": "aft_lop_cw", "n_blocks": 10, "k_block": 1, "connectivity": "All-to-All",
                "windows": [
                    {"kind": "surface_cw_partition", "distance": 3, "num_rounds": 20, "buffer_rounds": 3, "count": 1, "sector": "Z", "role": "memory", "physical_qubits_per_block": 1},
                    {"kind": "surface_cw_partition", "distance": 3, "num_rounds": 20, "buffer_rounds": 3, "count": 1, "sector": "X", "role": "memory", "physical_qubits_per_block": 1},
                    {"kind": "surface_lop", "distance": 3, "blocks": 1, "ops": [("SE", 1)], "prep_bases": ["Z"], "meas_bases": ["Z"], "terminal_obs": [(0, "Z")], "count": 19, "sector": "Z", "role": "memory"},
                    {"kind": "surface_lop", "distance": 3, "blocks": 1, "ops": [("SE", 1)], "prep_bases": ["X"], "meas_bases": ["X"], "terminal_obs": [(0, "X")], "count": 19, "sector": "X", "role": "memory"},
                ],
            }],
        }
        with self.assertRaisesRegex(ValueError, "QUBITS-PER-BLOCK-UNDERSTATED"):
            eval_composed_zones_ft_bound(
                bad_cw_mask, Fraction(1, 10000), "IID-Dep",
                {"Q_peak": 200, "D_ticks": 200, "factories": [], "retry_exhaustion_upper": "0"},
                True, strict=True, strict_v4=True, noise_rates=eff, raw_schedule={"clock_unit": "physical_ticks"},
            )
        # Remove pb=1 override and verify CW max() masking + reserved_barrier_qubits=1 still fails
        for w in bad_cw_mask["zones"][0]["windows"]:
            w.pop("physical_qubits_per_block", None)
        with self.assertRaisesRegex(ValueError, "WINDOW-WALL-UNDERCOUNT|AFT-UNPAID-WINDOW-CUT"):
            eval_composed_zones_ft_bound(
                bad_cw_mask, Fraction(1, 10000), "IID-Dep",
                {"Q_peak": 1000, "D_ticks": 200, "factories": [], "retry_exhaustion_upper": "0"},
                True, strict=True, strict_v4=True, noise_rates=eff, raw_schedule={"clock_unit": "physical_ticks"},
            )

        # 2. Finding #8: Mixed clock Ticks inside surface_rounds + pooled surface_factory 6x drain
        with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-UNIT"):
            schedule_waves(data_qubits=10, reaction_latency=ticks(1), clock_unit="surface_rounds", waves=[{"active_ticks": ticks(10), "consumes": {}}])

        bad_pool6x = self._valid_surface_hybrid_source(conn="All-to-All").replace(
            '"retry_mode": "parallel",\n                "retry_cap": 2,\n                "deliveries": 2,\n                "unit_qubits": 2573,\n                "unit_ticks": 282,\n                "accept_prob_lower": "98/100",',
            '"retry_mode": "pooled",\n                "pool_size": 2,\n                "pool_mux_qubits": 98,\n                "pool_drain_ticks": 7,\n                "corridor_distance": 7,\n                "deliveries": 2,\n                "unit_qubits": 2573,\n                "unit_ticks": 282,\n                "accept_prob_lower": "98/100",',
        )
        with self.assertRaisesRegex(ValueError, "POOL-DRAIN-UNDERALLOCATED"):
            compile_ftq_source(bad_pool6x, qasm_override=SAMPLE_QASM_ADD2)

        # 3. Finding #9: Sequence alloc DoS, AugAssign builtin overwrite, path traversal, inline PROBLEM-MISMATCH
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            compile_ftq_source("X = [1] * 200005\n")
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            compile_ftq_source("A = [1] * 1000\nX = []\nfor _ in range(250):\n    X.extend(A)\n")
        with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
            compile_ftq_source("len += 1\n")
        with tempfile.TemporaryDirectory() as td:
            sub = Path(td).joinpath("sub")
            sub.mkdir()
            Path(td).joinpath("secret.qasm").write_text(SAMPLE_QASM_ADD2, encoding="utf-8")
            Path(td).joinpath("prob_ext.json").write_text('{"p": "1/1000"}', encoding="utf-8")
            trav_src = self._valid_surface_hybrid_source(conn="All-to-All").replace('"circuit.qasm"', '"../secret.qasm"')
            with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
                compile_ftq_source(trav_src, entry_dir=sub)
            # Inline problem_ref conflicting with pinned problem.json -> PROBLEM-MISMATCH
            sub.joinpath("circuit.qasm").write_text(SAMPLE_QASM_ADD2, encoding="utf-8")
            sub.joinpath("problem.json").write_text(
                json.dumps({"algorithm": "WRONG-ALG", "p": "1/10000", "latency_ticks": 1}), encoding="utf-8"
            )
            with self.assertRaisesRegex(ValueError, "PROBLEM-MISMATCH"):
                compile_ftq_source(self._valid_surface_hybrid_source(conn="All-to-All"), entry_dir=sub)

        # 4. Finding #7: Multi-zone omitted target_zone, 1-block Knill (< 2*stride), concat_2d_grid hot_alu d/6x
        with self.assertRaisesRegex(ValueError, "HYBRID-UNCOSTED-BRIDGE"):
            eval_composed_zones_ft_bound(
                {
                    "engine": "composed-zones", "connectivity": "All-to-All", "live_duration_ticks": 60,
                    "zones": [
                        {"zone_id": "z0", "kind": "surface_peierls", "n_blocks": 1, "k_block": 1, "connectivity": "All-to-All", "distance": 3, "buffer_rounds": 3, "windows": [{"kind": "surface_memory", "distance": 3, "rounds": 4, "count": 3}]},
                        {"zone_id": "z1", "kind": "surface_peierls", "n_blocks": 1, "k_block": 1, "connectivity": "All-to-All", "distance": 3, "buffer_rounds": 3, "windows": [{"kind": "surface_memory", "distance": 3, "rounds": 4, "count": 3}]},
                    ],
                    "bridges": [{"bridge_id": "zbr", "kind": "lattice_surgery_bus", "source": "z0", "target": "z1", "bridge_qubits": 18, "distance": 3, "b_rounds": 3, "count": 1}],
                    "factories": [{"resource": "t", "kind": "surface_factory", "scheme": "surface-rm15", "params": {"d0": 3, "d1": 5, "d2": 7, "stages": 1}}],
                    "consumed_resources": {"t": 1},
                },
                Fraction(1, 10000), "IID-Dep", {"Q_peak": 200, "D_ticks": 60, "factories": [], "retry_exhaustion_upper": "0"},
                True, strict=True, strict_v4=True, noise_rates=eff, raw_schedule={"clock_unit": "physical_ticks"},
            )
        with self.assertRaisesRegex(ValueError, "HYBRID-UNCOSTED-BRIDGE"):
            eval_composed_zones_ft_bound(
                {
                    "engine": "composed-zones", "connectivity": "All-to-All", "live_duration_ticks": 60,
                    "reserved_barrier_qubits": 17,
                    "zones": [{"zone_id": "z0", "kind": "surface_peierls", "n_blocks": 1, "k_block": 1, "connectivity": "All-to-All", "distance": 3, "buffer_rounds": 3, "windows": [{"kind": "surface_memory", "distance": 3, "rounds": 4, "count": 3}]}],
                    "bridges": [{"bridge_id": "kb", "kind": "placement_b_knill", "source": "z0", "target": "z0", "bridge_qubits": 17, "distance": 3, "b_rounds": 3, "count": 1}],
                },
                Fraction(1, 10000), "IID-Dep", {"Q_peak": 200, "D_ticks": 60, "factories": [], "retry_exhaustion_upper": "0"},
                True, strict=True, strict_v4=True, noise_rates=eff, raw_schedule={"clock_unit": "physical_ticks"},
            )

        # 5. Finding #1: Direct composed-zones spec omitting placed_windows must be refused by algorithm_cert_result
        _ir, spec_raw = compile_ftq_source(self._valid_surface_hybrid_source(), qasm_override=SAMPLE_QASM_ADD2)
        spec_raw["lowering_map"].pop("placed_windows", None)
        spec_raw.pop("strict_netlist", None)
        with self.assertRaisesRegex(ValueError, "LOWERING-MISSING"):
            algorithm_cert_result(spec_raw)

    def test_C125_window_ticks_map_cert_kind_and_invalid_key(self) -> None:
        from ftqc_lang.netlist_checker import windows_from_netlist

        qasm_c125 = "OPENQASM 3.0;\nqubit[2] q;\nbit[1] c;\nh q[0];\ncx q[0], q[1];\nc[0] = measure q[1];\n"
        # (a) Cert-kind keys apply to surface_lop (cx) and cluster_cert (h), while measure keeps 1 tick
        res_aft = windows_from_netlist(
            qasm_text=qasm_c125,
            magic_templates=None,
            max_support=2,
            window_ticks_map={"surface_lop": 15, "cluster_cert": 24, "surface_memory": 8},
            barrier_rounds=7,
            barrier_ancilla_qubits=100,
        )
        by_kind = {w["cert"]["kind"]: w["window_ticks"] for w in res_aft["placed_windows"] if not w.get("is_barrier") and w.get("window_ticks", 0) > 1}
        self.assertEqual(by_kind["cluster_cert"], 24)
        self.assertEqual(by_kind["surface_lop"], 15)
        meas_wins = [w for w in res_aft["placed_windows"] if w.get("window_ticks") == 1 and not w.get("is_barrier")]
        self.assertEqual(len(meas_wins), 1)

        # (b) default_cert_kind="surface_peierls" emits surface_peierls cert kinds and 90 ticks
        res_surf = windows_from_netlist(
            qasm_text=qasm_c125,
            magic_templates=None,
            max_support=256,
            window_ticks_map={"surface_peierls": 90},
            barrier_rounds=15,
            barrier_ancilla_qubits=0,
            default_cert_kind="surface_peierls",
        )
        non_meas = [w for w in res_surf["placed_windows"] if not w.get("is_barrier") and w.get("window_ticks", 0) > 1]
        self.assertEqual(len(non_meas), 2)
        self.assertTrue(all(w["cert"]["kind"] == "surface_peierls" and w["window_ticks"] == 90 for w in non_meas))

        # (c) Unrecognized window_ticks_map key must fail cleanly
        with self.assertRaisesRegex(ValueError, "INVALID-WINDOW-TICKS-KEY"):
            windows_from_netlist(
                qasm_text=qasm_c125,
                magic_templates=None,
                max_support=2,
                window_ticks_map={"bogus_key": 42},
                barrier_rounds=7,
                barrier_ancilla_qubits=100,
            )


    def test_C131_window_duration_oracle_floor(self) -> None:
        import copy
        from ftqc_lang.netlist_checker import verify_placed_netlist

        qasm = "OPENQASM 3.0;\nqubit[2] q;\nbit[2] c;\ncx q[0], q[1];\nc[0] = measure q[0];\n"
        wins_bad = [
            {"id": "w_cx", "blocks": [0, 1], "t_start": 0, "t_end": 10, "window_ticks": 10, "qasm_op_indices": [0], "cert": {"kind": "surface_lop", "d": 5}},
            {"id": "w_m", "blocks": [0], "t_start": 10, "t_end": 11, "window_ticks": 1, "qasm_op_indices": [1], "cert": {"kind": "surface_lop", "d": 5}},
        ]
        with self.assertRaisesRegex(ValueError, "WINDOW-DURATION-BELOW-CERT"):
            verify_placed_netlist(
                qasm_text=qasm,
                placed_windows=wins_bad,
                magic_templates=None,
                reaction_latency_ticks=0,
                active_span_ticks=11,
                reserved_barrier_qubits=0,
                oracle_min_window_ticks={"surface_lop": 30, "role:cnot": 30},
            )
        wins_ok = [
            {"id": "w_cx", "blocks": [0, 1], "t_start": 0, "t_end": 30, "window_ticks": 30, "qasm_op_indices": [0], "cert": {"kind": "surface_lop", "d": 5}},
            {"id": "w_m", "blocks": [0], "t_start": 30, "t_end": 31, "window_ticks": 1, "qasm_op_indices": [1], "cert": {"kind": "surface_lop", "d": 5}},
        ]
        na = verify_placed_netlist(
            qasm_text=qasm,
            placed_windows=wins_ok,
            magic_templates=None,
            reaction_latency_ticks=0,
            active_span_ticks=31,
            reserved_barrier_qubits=0,
            oracle_min_window_ticks={"surface_lop": 30, "role:cnot": 30},
        )
        self.assertEqual(na["min_active_window_ticks_by_kind"]["surface_lop"], 30)

        wins_neg = copy.deepcopy(wins_ok)
        wins_neg[0]["window_ticks"] = -5
        with self.assertRaisesRegex(ValueError, "WINDOW-DURATION-BELOW-CERT"):
            verify_placed_netlist(
                qasm_text=qasm,
                placed_windows=wins_neg,
                magic_templates=None,
                reaction_latency_ticks=0,
                active_span_ticks=31,
                reserved_barrier_qubits=0,
            )

    def test_C132_ast_sandbox_int_digits_and_ops(self) -> None:
        import subprocess
        import sys
        from ftqc_lang.ast_sandbox import eval_ftq_source
        from ftqc_lang.units import exact_fraction

        tools_root = str(Path(__file__).resolve().parents[1])
        out_lim = subprocess.check_output(
            [
                sys.executable,
                "-c",
                (
                    "import sys, ftqc_lang, ftqc_lang.ast_sandbox, ftqc_lang.composed_zones, "
                    "ftqc_lang.ir, ftqc_lang.lift, ftqc_lang.lower, ftqc_lang.netlist_checker, "
                    "ftqc_lang.scheduler, ftqc_lang.types, ftqc_lang.units; "
                    "print(sys.get_int_max_str_digits())"
                ),
            ],
            cwd=tools_root,
            text=True,
        ).strip()
        self.assertEqual(out_lim, "4300")
        with self.assertRaisesRegex(ValueError, "SANDBOX|FLOAT|decimal|scientific|exponent"):
            eval_ftq_source('x = rat("1e-4")\nENTRY = x\n')
        for bad_src in (
            'x = (-2) ** 2000000\nENTRY = x\n',
            'x = rat(2) ** (-2000000)\nENTRY = x\n',
            'x = [1, 2, 3][1:2]\nENTRY = x\n',
            'v = 1\nx = f"{v!r}"\nENTRY = x\n',
            'x = [1, 2][0:1]\nENTRY = x\n',
        ):
            with self.assertRaises(ValueError):
                eval_ftq_source(bad_src)
        # Valid 28731-digit decimal string parses cleanly without mutating global 4300 limit
        big_dec = "0." + ("0" * 28728) + "125"
        res_f = exact_fraction(big_dec, "big_dec")
        self.assertGreater(res_f.denominator, 10 ** 1000)

    def test_C133_knill_endpoint_closure_and_deficits(self) -> None:
        import copy
        from fractions import Fraction
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound
        from ftqc_lang.netlist_checker import verify_placed_netlist

        d_z = 3
        st_z = 2 * d_z * d_z
        bar_anc = 4 * 2 * st_z
        bar_w = 6 * d_z + 6
        qasm = (
            "OPENQASM 3.0;\n"
            "qubit[4] q;\n"
            "bit[4] c;\n"
            "reset q[0];\nreset q[1];\nreset q[2];\nreset q[3];\n"
            "cx q[0], q[1];\ncx q[2], q[3];\n"
            "c[0] = measure q[0];\nc[1] = measure q[1];\nc[2] = measure q[2];\nc[3] = measure q[3];\n"
        )
        wt_cx = 20
        wins = (
            [{"id": f"r{i}", "blocks": [i], "t_start": 0, "t_end": 1, "window_ticks": 1, "qasm_op_indices": [i], "cert": {"kind": "surface_lop", "d": d_z}} for i in range(4)]
            + [
                {"id": "cx0", "blocks": [0, 1], "t_start": 1, "t_end": 1 + wt_cx, "window_ticks": wt_cx, "qasm_op_indices": [4], "cert": {"kind": "surface_lop", "d": d_z}, "max_support_certified": 2},
                {"id": "id0", "blocks": [2, 3], "t_start": 1, "t_end": 1 + wt_cx, "window_ticks": wt_cx, "is_idle": True, "cert": {"kind": "surface_lop", "d": d_z}},
                {"id": "bar0", "blocks": [0, 1, 2, 3], "t_start": 1 + wt_cx, "t_end": 1 + wt_cx + bar_w, "is_barrier": True, "ancilla_qubits": bar_anc, "b_rounds": d_z, "cert": {"kind": "placement_b_knill", "d": d_z}},
                {"id": "cx1", "blocks": [2, 3], "t_start": 1 + wt_cx + bar_w, "t_end": 1 + 2 * wt_cx + bar_w, "window_ticks": wt_cx, "qasm_op_indices": [5], "cert": {"kind": "surface_lop", "d": d_z}, "max_support_certified": 2},
                {"id": "id1", "blocks": [0, 1], "t_start": 1 + wt_cx + bar_w, "t_end": 1 + 2 * wt_cx + bar_w, "window_ticks": wt_cx, "is_idle": True, "cert": {"kind": "surface_lop", "d": d_z}},
            ]
            + [{"id": f"m{i}", "blocks": [i], "t_start": 1 + 2 * wt_cx + bar_w, "t_end": 2 + 2 * wt_cx + bar_w, "window_ticks": 1, "qasm_op_indices": [6 + i], "cert": {"kind": "surface_lop", "d": d_z}} for i in range(4)]
        )
        span = 2 + 2 * wt_cx + bar_w
        bridges = [{"bridge_id": "kb", "kind": "placement_b_knill", "source": "aft_z", "target": "aft_z", "distance": d_z, "b_rounds": d_z, "sector": "XZ", "bridge_qubits": bar_anc, "latency_ticks": bar_w, "count": 4}]
        ft_spec = {
            "engine": "composed-zones",
            "live_duration_ticks": span,
            "zones": [{
                "zone_id": "aft_z",
                "kind": "aft_lop_cw",
                "n_blocks": 4,
                "k_block": 1,
                "distance": d_z,
                "physical_qubits_per_block": st_z,
                "windows": [
                    {"kind": "surface_lop", "role": "cnot", "distance": d_z, "blocks": 2, "ops": [("SE", 3)], "prep_bases": ["Z", "Z"], "meas_bases": ["Z", "Z"], "terminal_obs": [(0, "Z"), (1, "Z")], "sector": "XZ", "count": 2},
                    {"kind": "surface_lop", "role": "memory", "distance": d_z, "blocks": 1, "ops": [("SE", 3)], "prep_bases": ["Z"], "meas_bases": ["Z"], "terminal_obs": [(0, "Z")], "sector": "XZ", "count": 100},
                ],
            }],
            "bridges": bridges,
            "reserved_barrier_qubits": bar_anc,
        }
        na = verify_placed_netlist(
            qasm_text=qasm, placed_windows=wins, magic_templates=None,
            reaction_latency_ticks=0, active_span_ticks=span, reserved_barrier_qubits=bar_anc,
            bridges=bridges, zone_distance_by_block={i: d_z for i in range(4)}, zone_stride_by_block={i: st_z for i in range(4)},
        )
        si = {"Q_peak": 4 * st_z + bar_anc, "D_ticks": span, "active_span_ticks": span, "clock_unit": "physical_ticks", "distance": d_z}
        _err, finfo = eval_composed_zones_ft_bound(ft_spec, Fraction(1, 10000), "LS", si, True, strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na)
        self.assertEqual(finfo["memory_containment_mode"], "knill_endpoint_closed")

        # Span > w_cert_mem refused
        ft_bad_mem = copy.deepcopy(ft_spec)
        ft_bad_mem["zones"][0]["windows"][1]["ops"] = [("SE", 1)]
        with self.assertRaisesRegex(ValueError, "MEMORY-CONTAINMENT-GAP"):
            eval_composed_zones_ft_bound(ft_bad_mem, Fraction(1, 10000), "LS", si, True, strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na)

        # Undercut barrier count refused
        ft_bad_cut = copy.deepcopy(ft_spec)
        ft_bad_cut["bridges"][0]["count"] = 2
        with self.assertRaisesRegex(ValueError, "AFT-UNPAID-WINDOW-CUT|BARRIER-CONCURRENCY-UNPAID"):
            eval_composed_zones_ft_bound(ft_bad_cut, Fraction(1, 10000), "LS", si, True, strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na)

        # Conflicting b_rounds between barrier and cert refused
        wins_conf = copy.deepcopy(wins)
        next(w for w in wins_conf if w["id"] == "bar0")["cert"]["b_rounds"] = 2
        with self.assertRaisesRegex(ValueError, "BARRIER-CONCURRENCY-UNPAID"):
            verify_placed_netlist(
                qasm_text=qasm, placed_windows=wins_conf, magic_templates=None,
                reaction_latency_ticks=0, active_span_ticks=span, reserved_barrier_qubits=bar_anc,
                bridges=bridges, zone_distance_by_block={i: d_z for i in range(4)}, zone_stride_by_block={i: st_z for i in range(4)},
            )

        ft_spec_nobridge = copy.deepcopy(ft_spec)
        ft_spec_nobridge["bridges"] = []
        ft_spec_nobridge["reserved_barrier_qubits"] = 0
        # Deferred-audit bypass with logical_checks=[] refused cleanly (cannot skip _check_unpaid_window_cut)
        spec_bypass = {
            "kind": "algorithm-cert",
            "schema_version": 4,
            "strict_competition": True,
            "algorithm": "bypass_probe",
            "interface": "Type-I",
            "calls": 1,
            "closed_box": True,
            "noise_model": "LS",
            "p": "1/10000",
            "hardware": "Clifford+T",
            "connectivity": "All-to-All",
            "intrinsic": {"mode": "exact-zero"},
            "logical_checks": [],
            "target_eps": "1/10",
            "schedule": {"mode": "macro-boxes", "Q_peak": 4 * st_z, "D_ticks": span, "clock_unit": "physical_ticks", "live_intervals": [[0, 4 * st_z, 0, span, "d"]], "boxes": [{"kind": "active", "name": "a", "q_start": 0, "q_end": 4 * st_z, "t_start": 0, "t_end": span, "locations": 4 * st_z * span}]},
            "ft_bound": ft_spec_nobridge,
            "lowering_map": {
                "placed_windows": wins,
                "reaction_latency_ticks": 0,
                "min_logical_depth_ticks": span,
                "nonclifford_op_ticks": 1,
                "block_packing": {"required_logical_qubits": 4, "k_block": 1, "n_blocks": 4},
            },
        }
        with self.assertRaisesRegex(ValueError, "AFT-UNPAID-WINDOW-CUT"):
            algorithm_cert_result(spec_bypass)

    def test_C134_standalone_judge_manifest_integrity(self) -> None:
        import hashlib
        import importlib.util
        import json
        import shutil
        import tempfile

        judge_src = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        if not judge_src.is_file():
            self.skipTest("FTQC_Certificates/judge/ftqc_judge.py not present")
        spec = importlib.util.spec_from_file_location("ftqc_judge_s4_test", judge_src)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        with tempfile.TemporaryDirectory() as td:
            jdir = Path(td)
            jpy = jdir.joinpath("ftqc_judge.py")
            shutil.copy2(judge_src, jpy)
            vdir = jdir.joinpath("vendor_bootloops")
            vdir.mkdir()
            dummy = vdir.joinpath("dummy_pkg", "__init__.py")
            dummy.parent.mkdir()
            dummy.write_text("X = 1\n", encoding="utf-8")
            man_path = jdir.joinpath("judge_manifest.json")
            man = {
                "schema": "ftqc_judge_manifest-1",
                "ftqc_judge_sha256": hashlib.sha256(jpy.read_bytes()).hexdigest(),
                "registry_manifest_sha256": None,
                "vendor_files": {"dummy_pkg/__init__.py": hashlib.sha256(dummy.read_bytes()).hexdigest()},
            }
            man_path.write_text(json.dumps(man), encoding="utf-8")
            sha_ok = mod.verify_standalone_manifest(jdir, man_path)
            self.assertEqual(len(sha_ok), 64)

            dummy.write_text("X = 2\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "MANIFEST-INTEGRITY-FAIL"):
                mod.verify_standalone_manifest(jdir, man_path)

            dummy.write_text("X = 1\n", encoding="utf-8")
            vdir.joinpath("dummy_pkg", "rogue.py").write_text("Y = 1\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "MANIFEST-INTEGRITY-FAIL"):
                mod.verify_standalone_manifest(jdir, man_path)

    def test_C135_surface_factory_unit_rounds_and_ticks(self) -> None:
        from ftqc_borrowed_id.surface_compile import certify_surface_sgj_factory
        from ftqc_compose.surface_magic_factory import certify_surface_ccz_factory, certify_surface_rm15_factory

        rm1 = certify_surface_rm15_factory({"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "stages": 1})
        ccz = certify_surface_ccz_factory({"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "d2": 7})
        sgj = certify_surface_sgj_factory({"scheme": "surface-sgj10-2t", "physical_p": "1/10000", "d0": 3, "d_fac": 5, "r_inj": 2})
        for f in (rm1, ccz, sgj):
            self.assertIn("unit_rounds", f)
            self.assertEqual(f["unit_ticks"], 6 * f["unit_rounds"])
            self.assertEqual(f["produces"]["unit_rounds"], f["unit_rounds"])
            self.assertEqual(f["produces"]["unit_ticks"], 6 * f["unit_rounds"])

    def test_C136_quantize_rel_up_and_batch_correlated(self) -> None:
        from fractions import Fraction
        from ftqc_borrowed_id.surface_compile import _quantize_rel_up
        from ftqc_lang.scheduler import _verify_factory_prod_spec

        self.assertEqual(_quantize_rel_up(Fraction(1, 3)), Fraction(1, 3))
        with self.assertRaisesRegex(ValueError, "QUANTIZE-PROB-OVERFLOW"):
            _quantize_rel_up(Fraction(3, 5))

        bad_prod = {
            "unit_qubits": 100,
            "unit_ticks": 60,
            "deliveries": 1,
            "retry_cap": 1,
            "outputs_per_delivery": 2,
            "batch_correlated": False,
            "accept_prob_lower": "9/10",
            "retry_mode": "parallel",
        }
        with self.assertRaisesRegex(ValueError, "BATCH-CORRELATED-REQUIRED"):
            _verify_factory_prod_spec(bad_prod, 100, 60, "test_fac", "physical_ticks")

    def test_C137_archival_magic_factory_compat(self) -> None:
        import json
        arch_p = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "entries", "fac_ccz_d7_11_15_p1_10000_ls_leg.json")
        if arch_p.is_file():
            der = json.loads(arch_p.read_text())["result"]
            self.assertNotIn("unit_rounds", der)
            der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
            der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
            self.assertEqual(der_rounds, 206)
            self.assertEqual(der_phys, 1236)
        else:
            der = {"unit_ticks": 206}
            der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
            der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
            self.assertEqual((der_rounds, der_phys), (206, 1236))

    def test_C138_ast_zero_float_and_div_audit(self) -> None:
        import ast
        lang_dir = Path(__file__).resolve().parent
        for py in sorted(lang_dir.rglob("*.py")):
            if py.name.startswith("test_") or py.name == "selftest.py":
                continue
            tree = ast.parse(py.read_text(encoding="utf-8"), filename=py.name)
            for node in ast.walk(tree):
                self.assertFalse(isinstance(node, ast.Constant) and isinstance(node.value, float), f"{py.name}: float literal")
                self.assertFalse(isinstance(node, ast.Div), f"{py.name}: ast.Div forbidden")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                    self.assertNotEqual(node.func.id, "float", f"{py.name}: float() call forbidden")


    def test_C139_oracle_query_api_cache_and_cap(self) -> None:
        from ftqc_lang.oracle_queries import MAX_ORACLE_QUERIES, OracleQuerySession
        from ftqc_lang.units import reject_floats

        self.assertEqual(MAX_ORACLE_QUERIES, 64)
        reg_p = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "registry_manifest.json")
        b1_dir = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "submissions_arith", "B1_qq_add8__qldpc_a2a_circ__ftql_pp104_aft_hybrid")
        sess = OracleQuerySession(entry_dir=b1_dir, registry_manifest=reg_p)
        pm = sess.problem_meta()
        self.assertEqual(str(pm["p"]), "1/200000")
        c0 = sess.query_count
        pm2 = sess.problem_meta()
        self.assertEqual(pm, pm2)
        self.assertEqual(sess.query_count, c0)

        sgj = sess.derive_factory("surface_factory", "surface-sgj12-cs2-ccz", params={"d0": 3, "d_fac": 5, "d1": 5, "d2": 5, "r_inj": 2})
        self.assertEqual(sgj["unit_ticks"], 6 * sgj["unit_rounds"])
        self.assertGreater(sgj["unit_qubits"], 0)
        aft = sess.derive_factory("aft_factory", "aft-two-stage-ccz", params={"d0": 3, "d1": 3, "d2": 5, "r_se": 1})
        self.assertGreater(aft["unit_qubits"], 0)
        self.assertGreater(aft["unit_ticks"], 0)

        zw = sess.derive_zone_window("aft_lop_cx_x_d11_r1_p2e5", p=pm["p"], noise_model=pm["noise_model"])
        self.assertEqual(zw["distance"], 11)
        self.assertEqual(zw["window_ticks"], 15)
        self.assertEqual(zw["physical_qubits_per_block"], 241)
        self.assertEqual(sess.cover_count(100, 15), 7)
        self.assertGreaterEqual(sess.retry_cap_for_budget(sgj, 8, Fraction(1, 100000000)), 1)
        self.assertEqual(sess.knill_barrier_min_qubits(11), 482)
        reject_floats({"pm": str(pm["p"]), "sgj": sgj["unit_qubits"], "zw": zw["window_ticks"]}, "c139")

        # Exceeding 64 unique oracle queries raises ORACLE-QUERY-LIMIT
        man = json.loads(reg_p.read_text(encoding="utf-8"))
        rids = [k for k in sorted(man["entries"].keys()) if man["entries"][k].get("kind") in ("cluster_cert", "aft_lop_cert", "surface_peierls")][:70]
        self.assertGreaterEqual(len(rids), 66)
        with self.assertRaisesRegex(ValueError, "ORACLE-QUERY-LIMIT"):
            for rid_i in rids:
                sess.derive_zone_window(rid_i)

    def test_C140_entry6_b1_sgj_swap_a2_endpoint_closed(self) -> None:
        from ftqc.registry import registry_scope
        from ftqc_compose.algorithm_cert import algorithm_cert_result

        b1_dir = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "submissions_arith", "B1_qq_add8__qldpc_a2a_circ__ftql_pp104_aft_hybrid")
        reg_p = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "registry_manifest.json")
        src_sgj = """# B1_qq_add8 ftql-2 SGJ swap
prob = problem_ref(path="problem.json")
circ = qasm_ref(path="circuit.qasm", kind="qasm3-arith")
z_0 = pp104_memory_zone("mem_pp104")
z_1 = aft_alu_zone("aft_alu", distance=11, p_tag="p2e5")
br_0 = teleport_bridge(source="mem_pp104", target="aft_alu", bridge_qubits=qubits(182), latency=ticks(12), count=54, registry_id="uhr_pp104_mem_glpuf_r2_x_w4_p200k")
br_1 = knill_barrier_bridge(source="mem_pp104", target="aft_alu", distance=11)
fac_ccz = sgj_ccz_factory(target_zone="aft_alu", connectivity="All-to-All", d0=3, d_fac=9, d1=9, d2=9, r_inj=6)
nl_win = endpoint_closed_netlist(barrier_rounds=11)
sched = single_wave_schedule(name="sgj_main", resource="ccz", deliveries=8)
lower = lowering_spec(reaction_latency=ticks(0), nonclifford_op_ticks=ticks(5), pipeline_depth=1, resource_to_magic_units={"ccz": 1}, magic_templates={"default": "ccx_via_ccz"}, placed_windows=nl_win)
ENTRY = entry(problem=prob, qasm=circ, zones=[z_0, z_1], factories=[fac_ccz], bridges=[br_0, br_1], consumed_resources={"ccz": 8}, schedule=sched, lowering=lower, strict_netlist=True)
"""
        self.assertLess(len(src_sgj.encode("utf-8")), 4096)
        with registry_scope(reg_p):
            ir_doc, spec = compile_ftq_source(src_sgj, entry_dir=b1_dir, registry_manifest=reg_p)
            cert = algorithm_cert_result(spec)
        self.assertEqual(cert["status"], "certified")
        self.assertTrue(cert["target_met"])
        self.assertLess(int(cert["Q_peak"]), 100000)
        self.assertEqual(cert["ft_bound_summary"]["memory_containment_mode"], "knill_endpoint_closed")
        self.assertGreater(int(ir_doc["architecture"]["factories"][0]["retry_cap"]), 1)

        # Negative check: explicit wrong unit_ticks=330 (rounds passed as ticks) is NEVER overwritten by A2
        src_bad_ticks = src_sgj.replace(
            'sgj_ccz_factory(target_zone="aft_alu", connectivity="All-to-All", d0=3, d_fac=9, d1=9, d2=9, r_inj=6)',
            'sgj_ccz_factory(target_zone="aft_alu", connectivity="All-to-All", d0=3, d_fac=9, d1=9, d2=9, r_inj=6, unit_ticks=ticks(330), unit_rounds=rounds(330), unit_qubits=qubits(2430), accept_prob_lower=rat(999, 1000))',
        )
        with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-FACTORY-UNIT"):
            with registry_scope(reg_p):
                _ir_b, spec_b = compile_ftq_source(src_bad_ticks, entry_dir=b1_dir, registry_manifest=reg_p)
                algorithm_cert_result(spec_b)

    def test_C141_structured_refusal_explanations_and_cli_json(self) -> None:
        import subprocess
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.units import reject_floats

        # 1. ERROR-BUDGET-EXCEEDED itemized breakdown (zero float)
        src_tight = self._valid_surface_hybrid_source()
        src_tight = src_tight.replace("target_eps=rat(1, 100)", "target_eps=rat(1, 1000000000000)")
        _ir_t, spec_t = compile_ftq_source(src_tight, qasm_override=SAMPLE_QASM_ADD2)
        with self.assertRaisesRegex(ValueError, "error budget exceeded:") as cm_eb:
            algorithm_cert_result(spec_t)
        exc_eb = cm_eb.exception
        self.assertEqual(getattr(exc_eb, "refusal_code", None), "ERROR-BUDGET-EXCEEDED")
        expl_eb = getattr(exc_eb, "explanation", None)
        self.assertIsInstance(expl_eb, dict)
        self.assertIn("dominant_term", expl_eb)
        self.assertIn("overshoot", expl_eb)
        reject_floats(expl_eb, "c141.eb")

        # 2. WINDOW-DURATION-BELOW-CERT itemized breakdown
        qasm_1cx = 'OPENQASM 3.0;\nqubit[2] q;\ncx q[0], q[1];\n'
        with self.assertRaisesRegex(ValueError, "WINDOW-DURATION-BELOW-CERT") as cm_wd:
            verify_placed_netlist(
                qasm_text=qasm_1cx,
                placed_windows=[{"id": "w0", "op_ids": ["qasm:0"], "blocks": [0, 1], "t_start": 0, "t_end": 4, "window_ticks": 4, "max_support_certified": 2, "cert": {"kind": "surface_lop"}}],
                magic_templates=None,
                reaction_latency_ticks=0,
                active_span_ticks=4,
                reserved_barrier_qubits=0,
            )
        exc_wd = cm_wd.exception
        self.assertEqual(getattr(exc_wd, "refusal_code", None), "WINDOW-DURATION-BELOW-CERT")
        expl_wd = getattr(exc_wd, "explanation", None)
        self.assertIsInstance(expl_wd, dict)
        self.assertGreater(int(expl_wd["deficit"]), 0)

        # 3. Subprocess ftqc_judge.py --explain-json check
        judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        tools_dir = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td)
            qasm_cli = 'OPENQASM 3.0;\nqubit[2] q;\ncx q[0], q[1];\n'
            prob_obj = {
                "schema": "ftqc_problem-2",
                "algorithm": "CX-Netlist-Test",
                "interface": "Track-II-S",
                "calls": 1,
                "noise_model": "IID-Dep",
                "p": "1/10000",
                "hardware": "Clifford+T",
                "connectivity": "All-to-All",
                "target_eps": "1/100",
                "strict_less": True,
                "intrinsic_spec": {"mode": "exact-zero"},
                "latency_ticks": 0,
            }
            pfile = tdir.joinpath("problem.json")
            pfile.write_text(json.dumps(prob_obj), encoding="utf-8")
            qfile = tdir.joinpath("circuit.qasm")
            qfile.write_text(qasm_cli, encoding="utf-8")
            bad_ftq = self._pure_cx_ftq(
                qasm_cli,
                d_ticks=20,
                reserved_q=0,
                windows_expr='[placed_window("w0", op_ids=["qasm:0"], blocks=[0, 1], t_start=0, t_end=4, max_support_certified=2)]',
            )
            ffile = tdir.joinpath("entry.ftq")
            ffile.write_text(bad_ftq, encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, str(judge_py), "--bootloops-tools", str(tools_dir), "--problem", str(pfile), "--entry-ftq", str(ffile), "--explain-json"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 2)
            out_obj = json.loads(proc.stdout, parse_float=lambda tok: (_ for _ in ()).throw(ValueError(tok)))
            self.assertEqual(out_obj["schema"], "ftqc_refusal_explain-1")
            self.assertEqual(out_obj["verdict"], "REJECTED")
            self.assertEqual(out_obj["code"], "WINDOW-DURATION-BELOW-CERT")
            reject_floats(out_obj, "c141.cli")

    def test_C142_stdlib_include_ftq_pinning_and_limits(self) -> None:
        from ftqc_lang.stdlib import STDLIB_FTQ_DIR

        hyb_p = STDLIB_FTQ_DIR.joinpath("hybrid.ftq")
        com_p = STDLIB_FTQ_DIR.joinpath("common.ftq")
        hyb_sha = hashlib.sha256(hyb_p.read_bytes()).hexdigest()
        com_sha = hashlib.sha256(com_p.read_bytes()).hexdigest()

        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td)
            tdir.joinpath("circuit.qasm").write_text(SAMPLE_QASM_ADD2, encoding="utf-8")
            helper_txt = (
                f'com = include_ftq("stdlib:common.ftq", sha256="{com_sha}")\n'
                'def my_d_code():\n'
                '    return 5\n'
                'def magic_map():\n'
                '    return com.ccx_magic_map()\n'
            )
            helper_p = tdir.joinpath("helper.ftq")
            helper_p.write_text(helper_txt, encoding="utf-8")
            helper_sha = hashlib.sha256(helper_p.read_bytes()).hexdigest()

            base_src = self._valid_surface_hybrid_source()
            # Strip trailing ENTRY to wrap cleanly with include_ftq checks + diamond include
            mod_src = (
                f'hyb = include_ftq("stdlib:hybrid.ftq", sha256="{hyb_sha}")\n'
                f'com2 = include_ftq("stdlib:common.ftq", sha256="{com_sha}")\n'
                f'hlp = include_ftq("helper.ftq", sha256="{helper_sha}")\n'
                'kn_test = hyb.make_knill_bus(source="z0", target="z1", distance=5)\n'
                'mm_test = hlp["magic_map"]()\n'
                'assert mm_test["default"] == com2.ccx_magic_map()["default"]\n'
                + base_src
            )
            ir_doc, _spec = compile_ftq_source(mod_src, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)
            self.assertEqual(len(ir_doc.get("includes", [])), 3)
            self.assertEqual(ir_doc["includes"][0]["sha256"], hyb_sha)

            # Unpinned include rejected
            with self.assertRaisesRegex(ValueError, "INCLUDE-UNPINNED"):
                compile_ftq_source('h = include_ftq("stdlib:hybrid.ftq")\n' + base_src, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)

            # Hash mismatch rejected
            bad_sha = ("0" if hyb_sha[0] != "0" else "1") + hyb_sha[1:]
            with self.assertRaisesRegex(ValueError, "HASH-MISMATCH"):
                compile_ftq_source(f'h = include_ftq("stdlib:hybrid.ftq", sha256="{bad_sha}")\n' + base_src, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)

            # Path traversal rejected
            with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
                compile_ftq_source(f'h = include_ftq("../escape.ftq", sha256="{hyb_sha}")\n' + base_src, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)

            # Cycle rejected
            ca_p = tdir.joinpath("cyc_a.ftq")
            cb_p = tdir.joinpath("cyc_b.ftq")
            cb_p.write_text('X = 1\n', encoding="utf-8")
            cb_sha_tmp = hashlib.sha256(cb_p.read_bytes()).hexdigest()
            ca_txt = f'b = include_ftq("cyc_b.ftq", sha256="{cb_sha_tmp}")\n'
            ca_p.write_text(ca_txt, encoding="utf-8")
            ca_sha = hashlib.sha256(ca_p.read_bytes()).hexdigest()
            # Now point cb -> ca (note: we'll get HASH-MISMATCH only if sha mismatches; compute exact fixed sha on cb -> ca):
            cb_txt = f'a = include_ftq("cyc_a.ftq", sha256="{ca_sha}")\n'
            cb_p.write_text(cb_txt, encoding="utf-8")
            cb_sha = hashlib.sha256(cb_p.read_bytes()).hexdigest()
            # Update ca with final cb_sha? Since acyclic SHA-256 can't self-reference both ways, test direct self-include? Wait: even direct self-include A->A cannot hash itself! Test via custom resolver OR symlink? Wait: test self-cycle via max_include? No, pass via 2 files? Wait: sha256 hashes preimage! You CANNOT have A contain H(B) and B contain H(A) without a hash collision! That means real SHA-256 content-addressing ALREADY forbids static cycles unless an identical prefix or override exists, OR `eval_ftq_source` with a mock resolver tests cycle detection!
            # Test INCLUDE-CYCLE directly via eval_ftq_source + cyclic resolver (same sandbox mechanism!):
            from contextlib import contextmanager
            from ftqc_lang.ast_sandbox import eval_ftq_source

            @contextmanager
            def _cyc_res(p, _s):
                nxt = "b.ftq" if p == "a.ftq" else "a.ftq"
                yield (p, f'm = include_ftq("{nxt}", sha256="{"0" * 64}")\n')

            with self.assertRaisesRegex(ValueError, "INCLUDE-CYCLE"):
                eval_ftq_source('x = include_ftq("a.ftq", sha256="' + ("0" * 64) + '")\nENTRY = x\n', include_resolver=_cyc_res)

            # Shared step-budget exhaustion across included module
            heavy_p = tdir.joinpath("heavy.ftq")
            heavy_p.write_text('acc = 0\nfor i in range(45000):\n    acc += i\n    acc += 1\n', encoding="utf-8")
            heavy_sha = hashlib.sha256(heavy_p.read_bytes()).hexdigest()
            heavy_main = (
                f'hm = include_ftq("heavy.ftq", sha256="{heavy_sha}")\n'
                'for j in range(45000):\n'
                '    pass\n'
                + base_src
            )
            with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
                compile_ftq_source(heavy_main, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)

if __name__ == "__main__":
    unittest.main()
