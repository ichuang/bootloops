"""Adversarial controls C105-C114, L0-L8 gates, and composed-zones soundness tests."""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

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

    def _valid_surface_hybrid_source(self, *, unit_ticks: int = 282, active_ticks: int = 120, bridge_qubits: int = 98, extra_bridge: bool = True, conn: str = "2D-Grid", cond_line: str = "") -> str:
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
        reaction_latency_ticks=ticks(1),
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


if __name__ == "__main__":
    unittest.main()
