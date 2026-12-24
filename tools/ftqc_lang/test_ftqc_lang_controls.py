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
from ftqc.testing import needs_certificates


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



def _build_lrat_unsat_text(formula) -> str:
    """Pure-Python DPLL+LRAT witness generator for small UNSAT CNF formulas (zero floats, zero ast.Div)."""
    clauses: dict[int, tuple[int, ...]] = {
        idx + 1: tuple(cl) for idx, cl in enumerate(formula.clauses)
    }
    next_cid = [len(formula.clauses) + 1]
    lines: list[str] = []

    def _prove(assump: dict[int, bool]) -> int:
        local_a = dict(assump)
        props: list[tuple[int, int]] = []
        conflict_cid: int | None = None
        while True:
            progressed = False
            for cid, cl in list(clauses.items()):
                unset: list[int] = []
                sat = False
                for lit in cl:
                    v = abs(lit)
                    if v in local_a:
                        if local_a[v] == (lit > 0):
                            sat = True
                            break
                    else:
                        unset.append(lit)
                if sat:
                    continue
                if not unset:
                    conflict_cid = cid
                    break
                if len(unset) == 1:
                    ul = unset[0]
                    local_a[abs(ul)] = ul > 0
                    props.append((ul, cid))
                    progressed = True
            if conflict_cid is not None or not progressed:
                break

        blk_lits = tuple((-v if val else v) for v, val in sorted(assump.items()))
        if conflict_cid is not None:
            hints = [rcid for _, rcid in props] + [conflict_cid]
            nid = next_cid[0]
            next_cid[0] += 1
            clauses[nid] = blk_lits
            lits_s = " ".join(str(x) for x in blk_lits)
            hints_s = " ".join(str(h) for h in hints)
            lines.append(f"{nid} " + (f"{lits_s} " if lits_s else "") + f"0 {hints_s} 0")
            return nid

        pick_v = None
        for cl in clauses.values():
            if any((abs(lit) in local_a and local_a[abs(lit)] == (lit > 0)) for lit in cl):
                continue
            for lit in cl:
                if abs(lit) not in local_a:
                    pick_v = abs(lit)
                    break
            if pick_v is not None:
                break
        if pick_v is None:
            raise AssertionError("Satisfiable formula in test fixture")

        c_true = _prove({**local_a, pick_v: True})
        c_false = _prove({**local_a, pick_v: False})
        hints = [rcid for _, rcid in props] + [c_true, c_false]
        nid = next_cid[0]
        next_cid[0] += 1
        clauses[nid] = blk_lits
        lits_s = " ".join(str(x) for x in blk_lits)
        hints_s = " ".join(str(h) for h in hints)
        lines.append(f"{nid} " + (f"{lits_s} " if lits_s else "") + f"0 {hints_s} 0")
        return nid

    empty_cid = _prove({})
    assert clauses[empty_cid] == ()
    return "\n".join(lines) + "\n"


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
        latency=ticks(42),
        connectivity={json.dumps(conn)},
        count=8,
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
        "rows": 420,
        "cols": 100,
        "couplings": [[[0, 0], [0, 1]], [[1, 0], [1, 1]]],
    }},
    grid_floorplan={{
        "rows": 420,
        "cols": 100,
        "tick_bands": [
            {{
                "t_start": 0,
                "t_end": {unit_ticks},
                "regions": [
                    {{"name": "data_mem", "role": "patch", "qubits": 600, "rect": [0, 0, 6, 100]}},
                    {{"name": "bus_patch", "role": "router", "qubits": 98, "rect": [6, 0, 7, 100]}},
                    {{"name": "magic_pool", "role": "factory", "qubits": 41168, "rect": [7, 0, 420, 100]}},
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
    p=rat(1, 20000),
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
            "consumes": {{"t": 8}},
            "factories": [{{
                "resource": "t",
                "retry_mode": "parallel",
                "retry_cap": 2,
                "deliveries": 8,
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
    magic_resource_weights={{"CCX": 4, "AND": 4, "CCZ": 4, "CSWAP": 4, "T": 1, "TDG": 1}},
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
    consumed_resources={{"t": 8}},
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
            '"retry_mode": "parallel",\n                "retry_cap": 2,\n                "deliveries": 8,\n                "unit_qubits": 2573,\n                "unit_ticks": 282,\n                "accept_prob_lower": "98/100",',
            '"retry_mode": "pooled",\n                "pool_size": 8,\n                "pool_mux_qubits": 98,\n                "pool_drain_ticks": 7,\n                "corridor_distance": 7,\n                "deliveries": 8,\n                "unit_qubits": 2573,\n                "unit_ticks": 282,\n                "accept_prob_lower": "98/100",',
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

        # C131 regression: 2-block aft_lop_cw window with role omitted/forged must still enforce role:cnot floor
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound, validate_netlist_against_composed_zones
        from ftqc_lang.ir import _derive_netlist_oracle_constraints

        for role_kw in ({}, {"role": "memory"}):
            om_min, _, _ = _derive_netlist_oracle_constraints([{
                "zone_id": "aft_omit",
                "kind": "aft_lop_cw",
                "n_blocks": 2,
                "k_block": 1,
                "distance": 3,
                "physical_qubits_per_block": 40,
                "windows": [
                    {"kind": "surface_lop", "distance": 3, "blocks": 2, "window_ticks": 18, **role_kw},
                ],
            }])
            self.assertEqual(om_min.get("role:cnot"), 18)
            self.assertEqual(om_min.get("surface_lop"), 18)

        ft_omit = {
            "engine": "composed-zones",
            "live_duration_ticks": 36,
            "zones": [{
                "zone_id": "aft_omit",
                "kind": "aft_lop_cw",
                "n_blocks": 2,
                "k_block": 1,
                "distance": 3,
                "physical_qubits_per_block": 40,
                "windows": [
                    {"kind": "surface_lop", "distance": 3, "blocks": 2, "ops": [("SE", 3)], "prep_bases": ["Z", "Z"], "meas_bases": ["Z", "Z"], "terminal_obs": [(0, "Z"), (1, "Z")], "sector": "XZ", "count": 1},
                    {"kind": "surface_cw_partition", "role": "memory", "distance": 3, "num_rounds": 6, "buffer_rounds": 3, "commit_ends": [6], "sector": "X", "count": 2},
                    {"kind": "surface_cw_partition", "role": "memory", "distance": 3, "num_rounds": 6, "buffer_rounds": 3, "commit_ends": [6], "sector": "Z", "count": 2},
                ],
            }],
            "bridges": [{"bridge_id": "kb", "kind": "placement_b_knill", "source": "aft_omit", "target": "aft_omit", "distance": 3, "b_rounds": 3, "sector": "XZ", "bridge_qubits": 160, "latency_ticks": 18, "count": 2}],
            "reserved_barrier_qubits": 160,
        }
        _, z_omit_info = eval_composed_zones_ft_bound(ft_omit, Fraction(1, 10000), "LS", {"Q_peak": 240, "D_ticks": 36, "active_span_ticks": 36, "clock_unit": "physical_ticks", "distance": 3}, True, strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"})
        self.assertGreaterEqual(z_omit_info["zones"][0]["oracle_cnot_ticks"], 18)
        with self.assertRaisesRegex(ValueError, "WINDOW-DURATION-BELOW-CERT"):
            validate_netlist_against_composed_zones(
                {"qasm_width": 2, "critical_path_ticks": 36, "barrier_count": 2, "min_active_window_ticks_by_role": {"cnot": 6}, "min_active_window_ticks_by_kind": {"surface_lop": 6}},
                ft_omit,
                z_omit_info,
                {"D_ticks": 36},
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
        # C132 regressions: negative count str.replace DoS and bool+int bit-limit bypass
        for bad_reg in (
            'x = ("a" * 100).replace("a", "b" * 5000, -1)\nENTRY = x\n',
            'x = ((2 ** 1024) ** 1023) * (2 ** 1023)\ny = x + (x - 1)\nENTRY = True + y\n',
        ):
            with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
                eval_ftq_source(bad_reg)

        # P9 regressions: empty-list repetition, MAX_STR_LEN vs max_alloc, precheck_int_pow, precheck_int_mul
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source('x = [] * 300000\nENTRY = x\n')
        with self.assertRaisesRegex(ValueError, r"str\.replace\(\) exceeds MAX_STR_LEN"):
            eval_ftq_source('x = ("a" * 100).replace("a", "b" * 5000, -1)\nENTRY = x\n', max_alloc=600_000)
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT: arithmetic gas"):
            eval_ftq_source('x = (2 ** 1024) ** 1024\nENTRY = x\n')
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT: arithmetic gas"):
            eval_ftq_source('a = (2 ** 1024) ** 600\nENTRY = a * a\n')
        with self.assertRaisesRegex(ValueError, "result exceeds .* bits"):
            eval_ftq_source('x = (2 ** 1024) ** 1024\nENTRY = x\n', max_int_bits=1 << 16, max_arith_gas=10**9)
        with self.assertRaisesRegex(ValueError, "result exceeds .* bits"):
            eval_ftq_source('a = (2 ** 1024) ** 600\nENTRY = a * a\n', max_int_bits=1 << 20, max_arith_gas=10**9)
        big_dec_in = "0." + ("0" * 28728) + "125"
        big_env = eval_ftq_source(f"r = rat('{big_dec_in}')\nENTRY = r\n", return_env=True)
        self.assertGreater(big_env["r"].value.denominator, 10 ** 1000)

        # Valid 28731-digit decimal string parses cleanly without mutating global 4300 limit
        big_dec = "0." + ("0" * 28728) + "125"
        res_f = exact_fraction(big_dec, "big_dec")
        self.assertGreater(res_f.denominator, 10 ** 1000)

        from ftqc_lang.units import precheck_int_pow

        with self.assertRaisesRegex(ValueError, "min_bits"):
            precheck_int_pow(1 << 1024, 1024, max_int_bits=1 << 16)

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

        # P9 regressions: direct KNILL-WIDTH-DEFICIT (M33), cross-zone unpaid cut (M37), active/mem straddle gap (M38)
        wins_short_b = copy.deepcopy(wins)
        bar_short = next(w for w in wins_short_b if w["id"] == "bar0")
        bar_short["b_rounds"] = 2
        bar_short["cert"]["b_rounds"] = 2
        with self.assertRaisesRegex(ValueError, "KNILL-WIDTH-DEFICIT"):
            verify_placed_netlist(
                qasm_text=qasm, placed_windows=wins_short_b, magic_templates=None,
                reaction_latency_ticks=0, active_span_ticks=span, reserved_barrier_qubits=bar_anc,
                bridges=bridges, zone_distance_by_block={i: d_z for i in range(4)}, zone_stride_by_block={i: st_z for i in range(4)},
            )

        ft_wrong_zone_cut = copy.deepcopy(ft_spec)
        ft_wrong_zone_cut["zones"].append({
            "zone_id": "other_z",
            "kind": "surface_peierls",
            "n_blocks": 1,
            "k_block": 1,
            "distance": d_z,
            "physical_qubits_per_block": st_z,
            "windows": [
                {"kind": "surface_memory", "distance": d_z, "rounds": 10, "count": 10, "sector": "XZ"},
            ],
        })
        ft_wrong_zone_cut["bridges"][0]["count"] = 1
        ft_wrong_zone_cut["bridges"].append({
            "bridge_id": "kb_other",
            "kind": "placement_b_knill",
            "source": "other_z",
            "target": "other_z",
            "distance": d_z,
            "b_rounds": d_z,
            "sector": "XZ",
            "bridge_qubits": bar_anc,
            "latency_ticks": bar_w,
            "count": 3,
        })
        ft_wrong_zone_cut["bridges"].append({
            "bridge_id": "bus",
            "kind": "lattice_surgery_bus",
            "source": "aft_z",
            "target": "other_z",
            "distance": d_z,
            "b_rounds": d_z,
            "bridge_qubits": 2 * d_z * d_z,
            "latency_ticks": 6 * d_z,
            "count": 1,
        })
        si_other = dict(si, Q_peak=6 * st_z + 2 * bar_anc)
        with self.assertRaisesRegex(ValueError, "AFT-UNPAID-WINDOW-CUT: zone 'aft_z' placed Knill cuts"):
            eval_composed_zones_ft_bound(ft_wrong_zone_cut, Fraction(1, 10000), "LS", si_other, True, strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na)

        na_gap = copy.deepcopy(na)
        first_blk = sorted(na_gap["per_block_audit"], key=lambda k: int(k))[0]
        na_gap["per_block_audit"][first_blk]["has_active_mem_gap"] = True
        with self.assertRaisesRegex(ValueError, "straddles active/memory windows"):
            eval_composed_zones_ft_bound(ft_spec, Fraction(1, 10000), "LS", si, True, strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_gap)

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

            # C134 regression: --registry override must match pinned registry_manifest_sha256
            vdir.joinpath("dummy_pkg", "rogue.py").unlink()
            reg_ok = jdir.joinpath("reg_ok.json")
            reg_ok.write_text('{"entries": []}', encoding="utf-8")
            reg_bad = jdir.joinpath("reg_bad.json")
            reg_bad.write_text('{"entries": ["tampered"]}', encoding="utf-8")
            man["registry_manifest_sha256"] = hashlib.sha256(reg_ok.read_bytes()).hexdigest()
            man_path.write_text(json.dumps(man), encoding="utf-8")
            mod.verify_standalone_manifest(jdir, man_path, registry_override=reg_ok)
            with self.assertRaisesRegex(ValueError, "MANIFEST-INTEGRITY-FAIL"):
                mod.verify_standalone_manifest(jdir, man_path, registry_override=reg_bad)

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


    @needs_certificates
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
        # Regressions: p=None metadata fallback for cluster_cert, percolation_cert, surface_peierls + magic_factory registry fast-path
        zw_bb = sess.derive_zone_window("bb144_static_x_w6")
        self.assertEqual(zw_bb["window_ticks"], 1)
        self.assertEqual(zw_bb["physical_qubits_per_block"], 288)
        zw_gb = sess.derive_zone_window("gb62_glp_r2_x_w3")
        self.assertEqual(zw_gb["window_ticks"], 20)
        self.assertEqual(zw_gb["physical_qubits_per_block"], 124)
        zw_pc = sess.derive_zone_window("perc_apm1152_steane_t5")
        self.assertEqual(zw_pc["window_ticks"], 4)
        self.assertEqual(zw_pc["physical_qubits_per_block"], 3456)
        from ftqc_lang.ir import _derive_netlist_oracle_constraints
        om_c, _, sb_c = _derive_netlist_oracle_constraints(
            [{"kind": "cluster_cert", "n_blocks": 1, "distance": 11, "terms": [{"registry_id": "gb62_glp_r2_x_w3"}]}],
            oracle_sess=sess,
        )
        self.assertEqual(om_c["cluster_cert"], 20)
        self.assertEqual(sb_c[0], 124)
        om_p, _, sb_p = _derive_netlist_oracle_constraints(
            [{"kind": "percolation_cert", "n_blocks": 1, "distance": 5, "terms": [{"registry_id": "perc_apm1152_steane_t5"}]}],
            oracle_sess=sess,
        )
        self.assertEqual(om_p["percolation_cert"], 4)
        self.assertEqual(sb_p[0], 3456)
        zw_sp = sess.derive_zone_window("surf_mem_d11_r11_p1_10000_dep_bern")
        self.assertEqual(zw_sp["distance"], 11)
        self.assertEqual(zw_sp["window_ticks"], 66)
        self.assertEqual(zw_sp["physical_qubits_per_block"], 242)
        fac_reg = sess.derive_factory(
            "surface_factory",
            "surface-ccz",
            p=Fraction(1, 10000),
            params={"d0": 9, "d1": 13, "d2": 17, "registry_id": "fac_ccz_d9_13_17_p1_10000_dep_bern"},
            peierls_options={"mgf_mode": "bernoulli"},
        )
        self.assertEqual(fac_reg["unit_qubits"], 35492)
        self.assertEqual(fac_reg["unit_ticks"], 1452)
        self.assertEqual(fac_reg["output_patches_per_delivery"], 3)
        self.assertLessEqual(fac_reg["accept_prob_lower"].value.denominator.bit_length(), 256)

        reject_floats({"pm": str(pm["p"]), "sgj": sgj["unit_qubits"], "zw": zw["window_ticks"]}, "c139")

        # Exceeding 64 unique oracle queries raises ORACLE-QUERY-LIMIT
        man = json.loads(reg_p.read_text(encoding="utf-8"))
        rids = [k for k in sorted(man["entries"].keys()) if man["entries"][k].get("kind") in ("cluster_cert", "aft_lop_cert", "surface_peierls")][:70]
        self.assertGreaterEqual(len(rids), 66)
        with self.assertRaisesRegex(ValueError, "ORACLE-QUERY-LIMIT"):
            for rid_i in rids:
                sess.derive_zone_window(rid_i)

    @needs_certificates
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
br_0 = teleport_bridge(source="mem_pp104", target="aft_alu", bridge_qubits=qubits(182), count=54, registry_id="uhr_pp104_mem_glpuf_r2_x_w4_p200k")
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

    @needs_certificates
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

            # Include depth cap chain (depth 5 > MAX_INCLUDE_DEPTH=4 while total 5 <= MAX_TOTAL_INCLUDES=16)
            d4_p = tdir.joinpath("d4.ftq")
            d4_p.write_text("VAL = 1\n", encoding="utf-8")
            prev_name = "d4.ftq"
            prev_sha = hashlib.sha256(d4_p.read_bytes()).hexdigest()
            for lvl in (3, 2, 1, 0):
                cur_name = f"d{lvl}.ftq"
                cur_p = tdir.joinpath(cur_name)
                cur_p.write_text(f'nxt = include_ftq("{prev_name}", sha256="{prev_sha}")\n', encoding="utf-8")
                prev_name = cur_name
                prev_sha = hashlib.sha256(cur_p.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "max depth"):
                compile_ftq_source(f'd0 = include_ftq("d0.ftq", sha256="{prev_sha}")\n' + base_src, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)


    def test_C143_borrowed_id_factory_and_lrat_gate(self) -> None:
        from ftqc_borrowed_id.borrowed_id import BorrowedIdRefusalError, BorrowedIdentityFactory, get_sgj_catalog_factory
        from ftqc_borrowed_id.surface_compile import certify_surface_borrowed_id_factory
        from ftqc_codes import cnf as codes_cnf
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.scheduler import _verify_factory_prod_spec

        # 1. Positive d=2 BYO (sgj_12_3_2_cs2_ccz) both direct and end-to-end .ftq
        cat12 = get_sgj_catalog_factory("sgj_12_3_2_cs2_ccz")
        r2 = certify_surface_borrowed_id_factory({
            "k": cat12.k,
            "r": cat12.r,
            "l": cat12.l,
            "columns": list(cat12.columns),
            "coeffs": list(cat12.coeffs),
            "physical_p": "1/100000",
            "noise": "depolarizing",
            "d0": 3,
            "d_fac": 5,
            "r_inj": 1,
        })
        self.assertEqual(r2["mode"], "surface-borrowed-id-factory")
        self.assertEqual(r2["distances"]["d_fac"], 5)
        self.assertEqual(r2["unit_ticks"], 6 * r2["unit_rounds"])

        qsha = _qasm_sha(SAMPLE_QASM_ADD2)
        src_d2 = f"""
PROBLEM = problem_ref(
    "problem.json",
    algorithm="HYB-E1-d2",
    interface="Track-II-S",
    calls=1,
    hardware="Clifford+T",
    connectivity="All-to-All",
    noise_model="IID-Dep",
    p=rat(1, 100000),
    target_eps=rat(1, 2),
    strict_less=True,
    latency_ticks=ticks(1),
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(qsha)}, problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}})
ZONES = [
    zone(
        "surf_data",
        "surface_peierls",
        n_blocks=6,
        k_block=1,
        physical_qubits_per_block=qubits(50),
        connectivity="All-to-All",
        distance=5,
        buffer_rounds=5,
        windows=[
            {{"kind": "surface_memory", "distance": 5, "rounds": 5, "count": 6 * ceil_div({r2["unit_ticks"] + 500}, 30), "sector": "XZ"}},
            {{"kind": "patch_pair", "distance": 5, "rounds": 5, "count": 4, "sector": "XZ"}},
        ],
        peierls_options={{"mgf_mode": "bernoulli"}},
    )
]
FACTORIES = [
    borrowed_id_factory(
        "ccz",
        k={cat12.k},
        r={cat12.r},
        l={cat12.l},
        columns={list(cat12.columns)},
        coeffs={list(cat12.coeffs)},
        d0=3,
        d_fac=5,
        r_inj=1,
        target_zone="surf_data",
        connectivity="All-to-All",
    )
]
SCHEDULE = schedule_waves(
    data_qubits=qubits(300),
    clock_unit="physical_ticks",
    reaction_latency=ticks(1),
    waves=[
        {{
            "name": "w0",
            "active_ticks": ticks(500),
            "consumes": {{"ccz": 2}},
            "factories": [{{"resource": "ccz", "retry_mode": "parallel", "retry_cap": 2, "deliveries": 2, "unit_qubits": {r2["unit_qubits"]}, "unit_ticks": {r2["unit_ticks"]}, "accept_prob_lower": {json.dumps(r2["accept_prob_lower_exact"])}}}],
        }}
    ],
)
LOWERING = lowering_spec(
    reaction_latency=ticks(1),
    nonclifford_op_ticks=ticks(5),
    pipeline_depth=1,
    block_packing={{"required_logical_qubits": 6, "k_block": 1, "n_blocks": 6}},
    resource_to_magic_units={{"ccz": 1}},
    magic_templates={{"default": "ccx_via_ccz"}},
    placed_windows=windows_from_netlist(
        magic_templates={{"default": "ccx_via_ccz"}},
        max_support=16,
        window_ticks_map={{"surface_peierls": 30}},
        reaction_latency_ticks=ticks(1),
        default_cert_kind="surface_peierls",
    ),
)
ENTRY = entry(
    problem=PROBLEM,
    qasm=QASM,
    zones=ZONES,
    factories=FACTORIES,
    bridges=[],
    consumed_resources={{"ccz": 2}},
    schedule=SCHEDULE,
    lowering=LOWERING,
)
"""
        _ir2, sp2 = compile_ftq_source(src_d2, qasm_override=SAMPLE_QASM_ADD2)
        res2 = algorithm_cert_result(sp2)
        self.assertEqual(res2["status"], "certified")
        self.assertTrue(res2["competition_eligible"])
        self.assertEqual(res2["ft_bound_summary"]["factories"]["ccz"]["kind"], "borrowed_id_factory")

        # 2. d=3 SGJ 15-1-3 T factory: LRAT-PROOF-REQUIRED without proof, passes with pure-Python LRAT proof
        cat15 = get_sgj_catalog_factory("sgj_15_1_3_t")
        with self.assertRaisesRegex(ValueError, "LRAT-PROOF-REQUIRED"):
            certify_surface_borrowed_id_factory({
                "k": cat15.k,
                "r": cat15.r,
                "l": cat15.l,
                "columns": list(cat15.columns),
                "coeffs": list(cat15.coeffs),
                "physical_p": "1/100000",
                "noise": "depolarizing",
                "d0": 3,
                "d_fac": 5,
                "r_inj": 1,
            })

        chk_rows = [0] * cat15.r
        out_rows = [0] * cat15.k
        for idx_col, col in enumerate(cat15.columns):
            pm = col & ((1 << cat15.k) - 1)
            sm = col >> cat15.k
            for a in range(cat15.k):
                if (pm >> a) & 1:
                    out_rows[a] |= 1 << idx_col
            for b in range(cat15.r):
                if (sm >> b) & 1:
                    chk_rows[b] |= 1 << idx_col
        formula15 = codes_cnf.Formula(len(cat15.columns), chk_rows, out_rows, 2)
        proof_txt = _build_lrat_unsat_text(formula15)
        proof_sha = hashlib.sha256(proof_txt.encode("utf-8")).hexdigest()

        r3 = certify_surface_borrowed_id_factory({
            "k": cat15.k,
            "r": cat15.r,
            "l": cat15.l,
            "columns": list(cat15.columns),
            "coeffs": list(cat15.coeffs),
            "physical_p": "1/100000",
            "noise": "depolarizing",
            "d0": 3,
            "d_fac": 5,
            "r_inj": 1,
            "lrat_proof": {"text": proof_txt, "sha256": proof_sha},
        })
        self.assertEqual(r3["mode"], "surface-borrowed-id-factory")
        self.assertIsNotNone(r3.get("lrat_info"))

        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td)
            tdir.joinpath("proof15.lrat").write_text(proof_txt, encoding="utf-8")
            src_d3 = f"""
PROBLEM = problem_ref(
    "problem.json",
    algorithm="HYB-E1-d3",
    interface="Track-II-S",
    calls=1,
    hardware="Clifford+T",
    connectivity="All-to-All",
    noise_model="IID-Dep",
    p=rat(1, 100000),
    target_eps=rat(1, 2),
    strict_less=True,
    latency_ticks=ticks(1),
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(qsha)}, problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}})
ZONES = [
    zone(
        "surf_data",
        "surface_peierls",
        n_blocks=6,
        k_block=1,
        physical_qubits_per_block=qubits(50),
        connectivity="All-to-All",
        distance=5,
        buffer_rounds=5,
        windows=[
            {{"kind": "surface_memory", "distance": 5, "rounds": 5, "count": 6 * ceil_div({r3["unit_ticks"] + 500}, 30), "sector": "XZ"}},
            {{"kind": "patch_pair", "distance": 5, "rounds": 5, "count": 4, "sector": "XZ"}},
        ],
        peierls_options={{"mgf_mode": "bernoulli"}},
    )
]
FACTORIES = [
    borrowed_id_factory(
        "t",
        k={cat15.k},
        r={cat15.r},
        l={cat15.l},
        columns={list(cat15.columns)},
        coeffs={list(cat15.coeffs)},
        d0=3,
        d_fac=5,
        r_inj=1,
        outputs_per_delivery=1,
        target_zone="surf_data",
        connectivity="All-to-All",
        lrat_proof={{"path": "proof15.lrat", "sha256": {json.dumps(proof_sha)}}},
    )
]
SCHEDULE = schedule_waves(
    data_qubits=qubits(300),
    clock_unit="physical_ticks",
    reaction_latency=ticks(1),
    waves=[
        {{
            "name": "w0",
            "active_ticks": ticks(500),
            "consumes": {{"t": 8}},
            "factories": [{{"resource": "t", "retry_mode": "parallel", "retry_cap": 2, "deliveries": 8, "unit_qubits": {r3["unit_qubits"]}, "unit_ticks": {r3["unit_ticks"]}, "accept_prob_lower": {json.dumps(r3["accept_prob_lower_exact"])}}}],
        }}
    ],
)
LOWERING = lowering_spec(
    reaction_latency=ticks(1),
    nonclifford_op_ticks=ticks(5),
    pipeline_depth=1,
    block_packing={{"required_logical_qubits": 6, "k_block": 1, "n_blocks": 6}},
    magic_resource_weights={{"CCX": 4, "AND": 4, "CCZ": 4, "CSWAP": 4, "T": 1, "TDG": 1}},
    resource_to_magic_units={{"t": 1}},
    magic_templates={{"default": "ccx_via_ccz"}},
    placed_windows=windows_from_netlist(
        magic_templates={{"default": "ccx_via_ccz"}},
        max_support=16,
        window_ticks_map={{"surface_peierls": 30}},
        reaction_latency_ticks=ticks(1),
        default_cert_kind="surface_peierls",
    ),
)
ENTRY = entry(
    problem=PROBLEM,
    qasm=QASM,
    zones=ZONES,
    factories=FACTORIES,
    bridges=[],
    consumed_resources={{"t": 8}},
    schedule=SCHEDULE,
    lowering=LOWERING,
)
"""
            _ir3, sp3 = compile_ftq_source(src_d3, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)
            res3 = algorithm_cert_result(sp3)
            self.assertEqual(res3["status"], "certified")
            self.assertTrue(res3["competition_eligible"])

            src_d3_bad = (
                src_d3.replace('borrowed_id_factory(\n        "t",', 'borrowed_id_factory(\n        "ccz",', 1)
                .replace('"consumes": {"t": 8}', '"consumes": {"ccz": 2}', 1)
                .replace('"resource": "t", "retry_mode": "parallel", "retry_cap": 2, "deliveries": 8,', '"resource": "ccz", "retry_mode": "parallel", "retry_cap": 2, "deliveries": 2,', 1)
                .replace('resource_to_magic_units={"t": 1},', 'resource_to_magic_units={"ccz": 1},', 1)
                .replace('consumed_resources={"t": 8},', 'consumed_resources={"ccz": 2},', 1)
            )
            _ir3_bad, sp3_bad = compile_ftq_source(src_d3_bad, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)
            with self.assertRaisesRegex(ValueError, "MAGIC-TYPE-MISMATCH"):
                algorithm_cert_result(sp3_bad)

            with self.assertRaisesRegex(ValueError, "LRAT-DIGEST-MISMATCH"):
                compile_ftq_source(src_d3.replace(proof_sha, "0" * 64), entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)

        with self.assertRaisesRegex(ValueError, "LRAT-PROOF-INVALID"):
            bad_proof = "1 0 1 0\n"
            certify_surface_borrowed_id_factory({
                "k": cat15.k, "r": cat15.r, "l": cat15.l,
                "columns": list(cat15.columns), "coeffs": list(cat15.coeffs),
                "physical_p": "1/100000", "noise": "depolarizing", "d0": 3, "d_fac": 5, "r_inj": 1,
                "lrat_proof": {"text": bad_proof, "sha256": hashlib.sha256(bad_proof.encode("utf-8")).hexdigest()},
            })

        with self.assertRaisesRegex(ValueError, "DISTANCE-1-UNCHECKED-INPUT"):
            certify_surface_borrowed_id_factory({
                "k": 1, "r": 1, "l": 3, "columns": [1], "coeffs": [1],
                "physical_p": "1/100000", "noise": "depolarizing", "d0": 3, "d_fac": 5, "r_inj": 1,
            })

        with self.assertRaises(BorrowedIdRefusalError) as ctx_leak:
            BorrowedIdentityFactory(k=1, r=2, l=3, columns=(7,), coeffs=(1,), name="leaky_test").verify_algebraic_structure()
        self.assertEqual(ctx_leak.exception.code, "NON-CLIFFORD-CHECK-LEAK")

        with self.assertRaisesRegex(ValueError, "BATCH-CORRELATED-REQUIRED"):
            _verify_factory_prod_spec(
                {"kind": "ccz", "deliveries": 1, "retry_cap": 1, "outputs_per_delivery": 2, "batch_correlated": False, "accept_prob_lower": "99/100", "unit_qubits": 200, "unit_ticks": 60},
                200, 60, "e1_batch", "physical_ticks",
            )

    def test_C144_receipt_contracts_and_L9_static_guard(self) -> None:
        from ftqc.provenance import digest as ftqc_digest
        from ftqc_aft.aft_factories import certify_aft_factory
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.receipt_contracts import verify_receipt_contract
        from ftqc_lang.units import NOISE_RATE_KEYS
        from ftqc_non_css.certify import certify_code_percolation

        aft_spec = {
            "physical_p": "1/100000",
            "noise_model": "IID-Dep",
            "noise_rates": {k: "1/100000" for k in NOISE_RATE_KEYS},
            "code_family": "surface_lop",
            "scheme": "aft-15-to-1",
            "d_fac": 5,
            "r_se": 1,
            "batch_correlated": True,
        }
        aft_rec = certify_aft_factory(aft_spec)
        aft_sha = ftqc_digest(aft_rec)
        spec_sha = ftqc_digest(aft_spec)
        res_d = aft_rec["result"]
        base_rates = {k: Fraction(1, 100000) for k in NOISE_RATE_KEYS}

        qsha = _qasm_sha(SAMPLE_QASM_ADD2)
        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td)
            tdir.joinpath("aft_fac.json").write_text(canonical_json(aft_rec), encoding="utf-8")
            tdir.joinpath("aft_spec.json").write_text(canonical_json(aft_spec), encoding="utf-8")
            src_rc = f"""
PROBLEM = problem_ref(
    "problem.json",
    algorithm="HYB-E2-RC",
    interface="Track-II-S",
    calls=1,
    hardware="Clifford+T",
    connectivity="All-to-All",
    noise_model="IID-Dep",
    p=rat(1, 100000),
    noise_rates={json.dumps({k: "1/100000" for k in NOISE_RATE_KEYS})},
    target_eps=rat(1, 2),
    strict_less=True,
    latency_ticks=ticks(1),
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(qsha)}, problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}})
ZONES = [
    zone(
        "surf_data",
        "surface_peierls",
        n_blocks=6,
        k_block=1,
        physical_qubits_per_block=qubits(50),
        connectivity="All-to-All",
        distance=5,
        buffer_rounds=5,
        windows=[
            {{"kind": "surface_memory", "distance": 5, "rounds": 5, "count": 6 * ceil_div({int(res_d["unit_ticks"]) + 500}, 30), "sector": "XZ"}},
            {{"kind": "patch_pair", "distance": 5, "rounds": 5, "count": 4, "sector": "XZ"}},
        ],
        peierls_options={{"mgf_mode": "bernoulli"}},
    )
]
FACTORIES = [
    factory(
        "t",
        "receipt_contract",
        "aft-15-to-1",
        target_zone="surf_data",
        connectivity="All-to-All",
        receipt=receipt_ref(
            "factory",
            path="aft_fac.json",
            sha256={json.dumps(aft_sha)},
            expected_op="t",
            spec_path="aft_spec.json",
            spec_sha256={json.dumps(spec_sha)},
        ),
    )
]
BRIDGES = [
    bridge(
        "br_rc",
        "lattice_surgery_bus",
        source="factory:t",
        target="surf_data",
        bridge_qubits=qubits(50),
        latency=ticks(30),
        connectivity="All-to-All",
        count=8,
        distance=5,
        b_rounds=5,
    )
]
SCHEDULE = schedule_waves(
    data_qubits=qubits(300),
    bridge_qubits=qubits(50),
    clock_unit="physical_ticks",
    reaction_latency=ticks(1),
    waves=[
        {{
            "name": "w0",
            "active_ticks": ticks(500),
            "consumes": {{"t": 8}},
            "factories": [{{"resource": "t", "retry_mode": "parallel", "retry_cap": 2, "deliveries": 8, "unit_qubits": {int(res_d["unit_qubits"])}, "unit_ticks": {int(res_d["unit_ticks"])}, "accept_prob_lower": {json.dumps(res_d["accept_prob_lower_exact"])}}}],
        }}
    ],
)
LOWERING = lowering_spec(
    reaction_latency=ticks(1),
    nonclifford_op_ticks=ticks(5),
    pipeline_depth=1,
    block_packing={{"required_logical_qubits": 6, "k_block": 1, "n_blocks": 6}},
    magic_resource_weights={{"CCX": 4, "AND": 4, "CCZ": 4, "CSWAP": 4, "T": 1, "TDG": 1}},
    resource_to_magic_units={{"t": 1}},
    magic_templates={{"default": "ccx_via_ccz"}},
    placed_windows=windows_from_netlist(
        magic_templates={{"default": "ccx_via_ccz"}},
        max_support=16,
        window_ticks_map={{"surface_peierls": 30}},
        reaction_latency_ticks=ticks(1),
        default_cert_kind="surface_peierls",
    ),
)
ENTRY = entry(
    problem=PROBLEM,
    qasm=QASM,
    zones=ZONES,
    factories=FACTORIES,
    bridges=BRIDGES,
    consumed_resources={{"t": 8}},
    schedule=SCHEDULE,
    lowering=LOWERING,
)
"""
            _ir_rc, sp_rc = compile_ftq_source(src_rc, entry_dir=tdir, qasm_override=SAMPLE_QASM_ADD2)
            res_rc = algorithm_cert_result(sp_rc)
            self.assertEqual(res_rc["status"], "certified")
            self.assertTrue(res_rc["competition_eligible"])
            self.assertTrue(res_rc["ft_bound_summary"]["receipt_contracts"])

        rc_good = {
            "_ftql_kind": "receipt_ref",
            "schema": "ftqc_aft-factory-1",
            "sha256": aft_sha,
            "spec_sha256": spec_sha,
            "role": "factory",
            "expected_op": "t",
            "exhibition": False,
            "receipt": aft_rec,
            "spec": aft_spec,
        }

        with self.assertRaisesRegex(ValueError, "RECEIPT-DIGEST-MISMATCH"):
            bad = dict(rc_good)
            bad["sha256"] = "0" * 64
            verify_receipt_contract(bad, expected_role="factory", problem_p=Fraction(1, 100000), problem_noise_model="IID-Dep", problem_noise_rates=base_rates, problem_connectivity="All-to-All")

        with self.assertRaisesRegex(ValueError, "RECEIPT-UNVERIFIED"):
            tampered_rec = json.loads(canonical_json(aft_rec))
            tampered_rec["result"]["unit_ticks"] = int(tampered_rec["result"]["unit_ticks"]) + 10
            tamp = {**rc_good, "sha256": ftqc_digest(tampered_rec), "receipt": tampered_rec}
            verify_receipt_contract(tamp, expected_role="factory", problem_p=Fraction(1, 100000), problem_noise_model="IID-Dep", problem_noise_rates=base_rates, problem_connectivity="All-to-All")

        for ch in NOISE_RATE_KEYS:
            weaker = dict(base_rates)
            weaker[ch] = Fraction(1, 50000)
            with self.assertRaisesRegex(ValueError, "RECEIPT-NOISE-RATE-WEAKER"):
                verify_receipt_contract(rc_good, expected_role="factory", problem_p=Fraction(1, 100000), problem_noise_model="IID-Dep", problem_noise_rates=weaker, problem_connectivity="All-to-All")

        with self.assertRaisesRegex(ValueError, "RECEIPT-NOISE-MODEL-MISMATCH"):
            verify_receipt_contract(rc_good, expected_role="factory", problem_p=Fraction(1, 100000), problem_noise_model="LS", problem_noise_rates=base_rates, problem_connectivity="All-to-All")

        with self.assertRaisesRegex(ValueError, "RECEIPT-CONNECTIVITY-VIOLATION"):
            verify_receipt_contract(rc_good, expected_role="factory", problem_p=Fraction(1, 100000), problem_noise_model="IID-Dep", problem_noise_rates=base_rates, problem_connectivity="2D-Grid")

        with self.assertRaisesRegex(ValueError, "RECEIPT-DISTANCE-BELOW-TARGET"):
            verify_receipt_contract({**rc_good, "target_d": 7}, expected_role="factory", problem_p=Fraction(1, 100000), problem_noise_model="IID-Dep", problem_noise_rates=base_rates, problem_connectivity="All-to-All")

        with self.assertRaisesRegex(ValueError, "RECEIPT-ROLE-MISMATCH"):
            verify_receipt_contract(rc_good, expected_role="memory", problem_p=Fraction(1, 100000), problem_noise_model="IID-Dep", problem_noise_rates=base_rates, problem_connectivity="All-to-All")

        with self.assertRaisesRegex(ValueError, "RECEIPT-OP-MISMATCH"):
            verify_receipt_contract({**rc_good, "expected_op": "ccz"}, expected_role="factory", problem_p=Fraction(1, 100000), problem_noise_model="IID-Dep", problem_noise_rates=base_rates, problem_connectivity="All-to-All")

        # Regression (d2 extraction): aft-two-stage-ccz exposes top-level result.d2 / spec.d2
        ccz_spec = {
            "physical_p": "1/100000",
            "noise_model": "IID-Dep",
            "noise_rates": {k: "1/100000" for k in NOISE_RATE_KEYS},
            "code_family": "surface_lop",
            "scheme": "aft-two-stage-ccz",
            "d0": 3,
            "d1": 7,
            "d2": 11,
            "r_se": 1,
            "n_s1_banks": 2,
            "stage1_retry_cap": 5,
            "batch_correlated": True,
        }
        ccz_rec = certify_aft_factory(ccz_spec)
        ccz_ref = {
            "_ftql_kind": "receipt_ref",
            "schema": ccz_rec["schema"],
            "sha256": ftqc_digest(ccz_rec),
            "spec_sha256": ftqc_digest(ccz_spec),
            "role": "factory",
            "target_d": 11,
            "exhibition": False,
            "receipt": ccz_rec,
            "spec": ccz_spec,
        }
        ccz_ok = verify_receipt_contract(
            ccz_ref,
            expected_role="factory",
            problem_p=Fraction(1, 100000),
            problem_noise_model="IID-Dep",
            problem_noise_rates=base_rates,
            problem_connectivity="All-to-All",
        )
        self.assertEqual(ccz_ok["d_eff"], 11)
        with self.assertRaisesRegex(ValueError, "RECEIPT-DISTANCE-BELOW-TARGET"):
            verify_receipt_contract(
                {**ccz_ref, "target_d": 13},
                expected_role="factory",
                problem_p=Fraction(1, 100000),
                problem_noise_model="IID-Dep",
                problem_noise_rates=base_rates,
                problem_connectivity="All-to-All",
            )

        stat_rec = certify_code_percolation("five_qubit_5_1_3", d_lb=3, t_core=1, prior_p=Fraction(1, 100000), noise_model="local-stochastic", model_scope="static", trust_d_lb=True)
        stat_ref = {
            "_ftql_kind": "receipt_ref",
            "schema": stat_rec["schema"],
            "sha256": ftqc_digest(stat_rec),
            "role": "memory",
            "exhibition": False,
            "receipt": stat_rec,
        }
        with self.assertRaisesRegex(ValueError, "RECEIPT-STATIC-SCOPE-FORBIDDEN"):
            verify_receipt_contract(stat_ref, expected_role="memory", problem_p=Fraction(1, 100000), problem_noise_model="LS", problem_noise_rates=base_rates, problem_connectivity="All-to-All", exhibition=False)
        with self.assertRaisesRegex(ValueError, "RECEIPT-STATIC-SCOPE-FORBIDDEN"):
            verify_receipt_contract({**stat_ref, "exhibition": True}, expected_role="memory", problem_p=Fraction(1, 100000), problem_noise_model="LS", problem_noise_rates=base_rates, problem_connectivity="All-to-All", exhibition=False)
        ok_exh = verify_receipt_contract(stat_ref, expected_role="memory", problem_p=Fraction(1, 100000), problem_noise_model="LS", problem_noise_rates=base_rates, problem_connectivity="All-to-All", exhibition=True)
        self.assertEqual(ok_exh["model_scope"], "static")

        judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        if judge_py.is_file():
            import importlib.util
            jspec = importlib.util.spec_from_file_location("_test_ftqc_judge_mod", str(judge_py))
            jmod = importlib.util.module_from_spec(jspec)
            assert jspec.loader is not None
            jspec.loader.exec_module(jmod)
            aft_ls_spec = {**aft_spec, "noise_model": "LS"}
            aft_ls_rec = certify_aft_factory(aft_ls_spec)
            aft_ls_sha = ftqc_digest(aft_ls_rec)
            aft_ls_spec_sha = ftqc_digest(aft_ls_spec)
            stat_sha = ftqc_digest(stat_rec)
            ls_res_d = aft_ls_rec["result"]
            with tempfile.TemporaryDirectory() as td_l9:
                tdir9 = Path(td_l9)
                tdir9.joinpath("aft_ls.json").write_text(canonical_json(aft_ls_rec), encoding="utf-8")
                tdir9.joinpath("aft_ls_spec.json").write_text(canonical_json(aft_ls_spec), encoding="utf-8")
                tdir9.joinpath("stat_mem.json").write_text(canonical_json(stat_rec), encoding="utf-8")
                src_l9 = f"""
PROBLEM = problem_ref(
    "problem.json",
    algorithm="HYB-E2-L9",
    interface="Track-II-S",
    calls=1,
    hardware="Clifford+T",
    connectivity="All-to-All",
    noise_model="LS",
    p=rat(1, 100000),
    noise_rates={json.dumps({k: "1/100000" for k in NOISE_RATE_KEYS})},
    target_eps=rat(1, 2),
    strict_less=True,
    latency_ticks=ticks(1),
    division_id="Track-II-S-AllToAll",
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(qsha)}, problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}})
ZONES = [
    zone(
        "static_mem",
        "receipt_contract",
        n_blocks=1,
        k_block=1,
        physical_qubits_per_block=qubits(5),
        connectivity="All-to-All",
        distance=3,
        buffer_rounds=3,
        receipt=receipt_ref("memory", path="stat_mem.json", sha256={json.dumps(stat_sha)}, exhibition=True),
    ),
    zone(
        "surf_data",
        "surface_peierls",
        n_blocks=6,
        k_block=1,
        physical_qubits_per_block=qubits(50),
        connectivity="All-to-All",
        distance=5,
        buffer_rounds=5,
        windows=[
            {{"kind": "surface_memory", "distance": 5, "rounds": 5, "count": 6 * ceil_div({int(ls_res_d["unit_ticks"]) + 500}, 30), "sector": "XZ"}},
            {{"kind": "patch_pair", "distance": 5, "rounds": 5, "count": 4, "sector": "XZ"}},
        ],
        peierls_options=None,
    ),
]
FACTORIES = [
    factory(
        "t",
        "receipt_contract",
        "aft-15-to-1",
        target_zone="surf_data",
        connectivity="All-to-All",
        receipt=receipt_ref(
            "factory",
            path="aft_ls.json",
            sha256={json.dumps(aft_ls_sha)},
            expected_op="t",
            spec_path="aft_ls_spec.json",
            spec_sha256={json.dumps(aft_ls_spec_sha)},
        ),
    )
]
BRIDGES = [
    bridge(
        "br_rc",
        "lattice_surgery_bus",
        source="factory:t",
        target="surf_data",
        bridge_qubits=qubits(50),
        latency=ticks(30),
        connectivity="All-to-All",
        count=8,
        distance=5,
        b_rounds=5,
    ),
    bridge(
        "br_s",
        "lattice_surgery_bus",
        source="static_mem",
        target="surf_data",
        bridge_qubits=qubits(50),
        latency=ticks(30),
        connectivity="All-to-All",
        count=4,
        distance=5,
        b_rounds=5,
    ),
]
SCHEDULE = schedule_waves(
    data_qubits=qubits(310),
    bridge_qubits=qubits(100),
    clock_unit="physical_ticks",
    reaction_latency=ticks(1),
    waves=[
        {{
            "name": "w0",
            "active_ticks": ticks(500),
            "consumes": {{"t": 8}},
            "factories": [{{"resource": "t", "retry_mode": "parallel", "retry_cap": 2, "deliveries": 8, "unit_qubits": {int(ls_res_d["unit_qubits"])}, "unit_ticks": {int(ls_res_d["unit_ticks"])}, "accept_prob_lower": {json.dumps(ls_res_d["accept_prob_lower_exact"])}}}],
        }}
    ],
)
LOWERING = lowering_spec(
    reaction_latency=ticks(1),
    nonclifford_op_ticks=ticks(5),
    pipeline_depth=1,
    block_packing={{"required_logical_qubits": 6, "k_block": 1, "n_blocks": 6}},
    magic_resource_weights={{"CCX": 4, "AND": 4, "CCZ": 4, "CSWAP": 4, "T": 1, "TDG": 1}},
    resource_to_magic_units={{"t": 1}},
    magic_templates={{"default": "ccx_via_ccz"}},
    placed_windows=windows_from_netlist(
        magic_templates={{"default": "ccx_via_ccz"}},
        max_support=16,
        window_ticks_map={{"surface_peierls": 30}},
        reaction_latency_ticks=ticks(1),
        default_cert_kind="surface_peierls",
    ),
)
ENTRY = entry(
    problem=PROBLEM,
    qasm=QASM,
    zones=ZONES,
    factories=FACTORIES,
    bridges=BRIDGES,
    consumed_resources={{"t": 8}},
    schedule=SCHEDULE,
    lowering=LOWERING,
)
"""
                with self.assertRaisesRegex(ValueError, "RECEIPT-STATIC-SCOPE-FORBIDDEN"):
                    compile_ftq_source(src_l9, entry_dir=tdir9, qasm_override=SAMPLE_QASM_ADD2)
                src_l9_exh = src_l9.replace(
                    "PROBLEM = problem_ref(",
                    "PROBLEM = {**problem_ref(",
                    1,
                ).replace(
                    ")\nQASM =",
                    '), "exhibition": True}\nQASM =',
                    1,
                )
                ir_l9, sp_l9 = compile_ftq_source(src_l9_exh, entry_dir=tdir9, qasm_override=SAMPLE_QASM_ADD2)
                prob_l9 = dict(ir_l9["problem"])
                prob_l9["exhibition"] = False
                prob_l9["division_id"] = "Track-II-S-AllToAll"
                reg_man = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "registry_manifest.json")
                with self.assertRaisesRegex(ValueError, "RECEIPT-STATIC-SCOPE-FORBIDDEN|Anti-Loophole L9 violation"):
                    jmod.judge_submission(prob_l9, sp_l9, registry_manifest=reg_man if reg_man.is_file() else None)
                with self.assertRaisesRegex(ValueError, "RECEIPT-STATIC-SCOPE-FORBIDDEN|Anti-Loophole L9 violation"):
                    jmod.judge_submission(prob_l9, {**sp_l9, "exhibition": True}, registry_manifest=reg_man if reg_man.is_file() else None)

    def test_C145_placed_factory_netlist_and_T1_exact(self) -> None:
        from ftqc_borrowed_id.borrowed_id import get_sgj_catalog_factory
        from ftqc_borrowed_id.surface_compile import certify_surface_borrowed_id_factory, certify_surface_sgj_factory
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.placed_factory import exact_binomial_tail_lt, verify_placed_factory_netlist

        t1_nl = {
            "stages": [
                {
                    "stage_id": "s1",
                    "q_start": 0, "q_end": 9600, "t_start": 0, "t_end": 120,
                    "distance": 9, "mode": "parallel",
                    "unit_qubits": 400, "unit_ticks": 120,
                    "n_del": 8, "outputs_per_delivery": 1, "retry_cap": 3,
                    "error_mode": "conditional", "eps_cond": "1/10000", "p_acc_eff": "9/10",
                },
                {
                    "stage_id": "s2",
                    "q_start": 0, "q_end": 3600, "t_start": 186, "t_end": 366,
                    "distance": 15, "mode": "parallel",
                    "unit_qubits": 900, "unit_ticks": 180,
                    "n_del": 1, "outputs_per_delivery": 1, "retry_cap": 4,
                    "error_mode": "conditional", "eps_dist": "1/100000", "eps_cliff": "1/10000", "p_acc": "1/2",
                },
            ],
            "edges": [{"src": "s1", "dst": "s2", "k_in": 2, "d_buf": 9, "patches_per_input": 1, "eps_grow": "1/200000", "eps_buf": "1/50000", "retry_disjoint": True}],
            "expand_boxes": [{"kind": "expand", "src": "s1", "dst": "s2", "q_start": 0, "q_end": 3600, "t_start": 120, "t_end": 174}],
            "idle_boxes": [{"kind": "idle", "src": "s1", "dst": "s2", "q_start": 0, "q_end": 3600, "t_start": 174, "t_end": 186}],
        }
        r_t1 = verify_placed_factory_netlist(t1_nl)
        self.assertEqual(r_t1["Q_fac"], 9600)
        self.assertEqual(r_t1["D_fac"], 366)
        self.assertEqual(r_t1["per_stage"]["s2"]["eps_pre_exact"], "1/4000")
        self.assertEqual(r_t1["output_error_exact"], "2839786001/4001399900000")
        self.assertEqual(r_t1["per_stage"]["s1"]["retry_exhaustion_exact"], "1/125")
        self.assertEqual(r_t1["per_stage"]["s2"]["p_acc_eff_exact"], "39986001/80000000")
        self.assertEqual(
            r_t1["per_stage"]["s2"]["retry_exhaustion_exact"],
            "2563585625770193931745015944001/40960000000000000000000000000000",
        )

        self.assertEqual(exact_binomial_tail_lt(4, 2, Fraction(3, 4)), Fraction(13, 256))
        pooled_uncond = {
            "stages": [{
                "stage_id": "p0",
                "q_start": 0, "q_end": 410, "t_start": 0, "t_end": 110,
                "distance": 5, "mode": "pooled",
                "unit_qubits": 100, "unit_ticks": 50,
                "n_del": 2, "outputs_per_delivery": 1, "pool_size": 4, "t_batches": 2, "mux_qubits": 10, "drain_ticks": 5,
                "error_mode": "unconditional", "eps_uncond": "1/100", "eps_cliff": "1/100", "p_acc": "9/10",
            }],
        }
        r_pool = verify_placed_factory_netlist(pooled_uncond)
        self.assertEqual(Fraction(r_pool["per_stage"]["p0"]["p_acc_eff_exact"]), Fraction(99, 100) * Fraction(9, 10) - Fraction(1, 100))

        def _mut_t1():
            return json.loads(canonical_json(t1_nl))

        with self.assertRaisesRegex(ValueError, "BOX-OVERLAP"):
            bad = _mut_t1()
            bad["idle_boxes"][0]["t_start"] = 170
            verify_placed_factory_netlist(bad)

        with self.assertRaisesRegex(ValueError, "STAGE-DISTANCE-DECREASE"):
            bad = _mut_t1()
            bad["stages"][1]["distance"] = 7
            verify_placed_factory_netlist(bad)

        with self.assertRaisesRegex(ValueError, "BUFFER-DISTANCE-DEFICIT"):
            bad = _mut_t1()
            bad["edges"][0]["d_buf"] = 7
            verify_placed_factory_netlist(bad)

        with self.assertRaisesRegex(ValueError, "CAUSAL-HANDOFF-VIOLATION"):
            bad = _mut_t1()
            bad["idle_boxes"] = []
            bad["expand_boxes"] = []
            bad["stages"][1]["t_start"] = 150
            verify_placed_factory_netlist(bad)

        with self.assertRaisesRegex(ValueError, "DELIVERY-CONSERVATION-VIOLATION"):
            bad = _mut_t1()
            bad["stages"][0]["n_del"] = 7
            verify_placed_factory_netlist(bad)

        with self.assertRaisesRegex(ValueError, "EXPAND-FOOTPRINT-DEFICIT"):
            bad = _mut_t1()
            bad["expand_boxes"][0]["q_end"] = 3599
            verify_placed_factory_netlist(bad)

        with self.assertRaisesRegex(ValueError, "STAGE-FOOTPRINT-DEFICIT"):
            bad = _mut_t1()
            bad["stages"][0]["q_end"] = 9599
            verify_placed_factory_netlist(bad)

        with self.assertRaisesRegex(ValueError, "MISSING-LIVE-IDLE"):
            seq_gap = {
                "stages": [
                    {"stage_id": "s1", "q_start": 0, "q_end": 400, "t_start": 0, "t_end": 240, "distance": 5, "mode": "sequential", "unit_qubits": 400, "unit_ticks": 120, "n_del": 1, "retry_cap": 2, "eps_cond": "1/10000", "p_acc_eff": "9/10"},
                    {"stage_id": "s2", "q_start": 0, "q_end": 400, "t_start": 240, "t_end": 360, "distance": 5, "mode": "parallel", "unit_qubits": 400, "unit_ticks": 120, "n_del": 1, "retry_cap": 1, "eps_dist": "0", "eps_cliff": "0", "p_acc": "1"},
                ],
                "edges": [{"src": "s1", "dst": "s2", "k_in": 1, "d_buf": 5, "patches_per_input": 1}],
            }
            verify_placed_factory_netlist(seq_gap)

        cat12 = get_sgj_catalog_factory("sgj_12_3_2_cs2_ccz")
        byo_base = {"k": cat12.k, "r": cat12.r, "l": cat12.l, "columns": list(cat12.columns), "coeffs": list(cat12.coeffs), "d0": 3, "d_fac": 5, "r_inj": 1}
        r_s1 = certify_surface_sgj_factory({"scheme": "surface-sgj11-t", "physical_p": "1/100000", "noise": "depolarizing", "d0": 3, "d_fac": 5, "r_inj": 1})
        r_s2 = certify_surface_borrowed_id_factory({**byo_base, "physical_p": "1/100000", "noise": "depolarizing"})
        u1_q, u1_t = r_s1["unit_qubits"], r_s1["unit_ticks"]
        u2_q, u2_t = r_s2["unit_qubits"], r_s2["unit_ticks"]
        Q_FAC = max(24 * 2 * u1_q, 2 * u2_q)
        D_FAC = u1_t + u2_t
        qsha = _qasm_sha(SAMPLE_QASM_ADD2)

        ftq_pf = f"""
PROBLEM = problem_ref(
    "problem.json",
    algorithm="HYB-E3-PF",
    interface="Track-II-S",
    calls=1,
    hardware="Clifford+T",
    connectivity="All-to-All",
    noise_model="IID-Dep",
    p=rat(1, 100000),
    target_eps=rat(1, 2),
    strict_less=True,
    latency_ticks=ticks(1),
    problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}},
)
QASM = qasm_ref("circuit.qasm", sha256={json.dumps(qsha)}, problem_spec={{"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}})
ZONES = [
    zone(
        "surf_data",
        "surface_peierls",
        n_blocks=6,
        k_block=1,
        physical_qubits_per_block=qubits(50),
        connectivity="All-to-All",
        distance=5,
        buffer_rounds=5,
        windows=[
            {{"kind": "surface_memory", "distance": 5, "rounds": 5, "count": 6 * ceil_div({D_FAC + 500}, 30), "sector": "XZ"}},
            {{"kind": "patch_pair", "distance": 5, "rounds": 5, "count": 4, "sector": "XZ"}},
        ],
        peierls_options={{"mgf_mode": "bernoulli"}},
    )
]
FACTORIES = [
    placed_factory(
        "ccz",
        target_zone="surf_data",
        connectivity="All-to-All",
        Q_fac=qubits({Q_FAC}),
        D_fac=ticks({D_FAC}),
        stages=[
            placed_factory_stage(
                "s1",
                q_start=0, q_end={24 * 2 * u1_q},
                t_start=ticks(0), t_end=ticks({u1_t}),
                distance=5, mode="parallel",
                unit_qubits=qubits({u1_q}), unit_ticks=ticks({u1_t}),
                n_del=24, outputs_per_delivery=1, retry_cap=2,
                factory_spec={{"kind": "surface_factory", "scheme": "surface-sgj11-t", "d0": 3, "d_fac": 5, "r_inj": 1}},
            ),
            placed_factory_stage(
                "s2",
                q_start=0, q_end={2 * u2_q},
                t_start=ticks({u1_t}), t_end=ticks({D_FAC}),
                distance=5, mode="parallel",
                unit_qubits=qubits({u2_q}), unit_ticks=ticks({u2_t}),
                n_del=1, outputs_per_delivery=1, retry_cap=2,
                factory_spec={json.dumps({"kind": "borrowed_id_factory", **byo_base})},
            ),
        ],
        edges=[placed_factory_edge("s1", "s2", k_in=12, d_buf=5, patches_per_input=1, eps_grow=0, eps_buf=0, retry_disjoint=True)],
    )
]
SCHEDULE = schedule_placed_factories(
    data_qubits=qubits(300),
    clock_unit="physical_ticks",
    reaction_latency=ticks(1),
    waves=[{{"name": "w0", "active_ticks": ticks(500), "consumes": {{"ccz": 2}}, "factories": [{{"resource": "ccz", "deliveries": 2, "unit_qubits": {Q_FAC}, "unit_ticks": {D_FAC}}}]}}],
)
LOWERING = lowering_spec(
    reaction_latency=ticks(1),
    nonclifford_op_ticks=ticks(5),
    pipeline_depth=1,
    block_packing={{"required_logical_qubits": 6, "k_block": 1, "n_blocks": 6}},
    resource_to_magic_units={{"ccz": 1}},
    magic_templates={{"default": "ccx_via_ccz"}},
    placed_windows=windows_from_netlist(
        magic_templates={{"default": "ccx_via_ccz"}},
        max_support=16,
        window_ticks_map={{"surface_peierls": 30}},
        reaction_latency_ticks=ticks(1),
        default_cert_kind="surface_peierls",
    ),
)
ENTRY = entry(
    problem=PROBLEM, qasm=QASM, zones=ZONES, factories=FACTORIES,
    bridges=[], consumed_resources={{"ccz": 2}}, schedule=SCHEDULE, lowering=LOWERING,
)
"""
        _ir_pf, sp_pf = compile_ftq_source(ftq_pf, qasm_override=SAMPLE_QASM_ADD2)
        res_pf = algorithm_cert_result(sp_pf)
        self.assertEqual(res_pf["status"], "certified")
        self.assertTrue(res_pf["competition_eligible"])
        self.assertEqual(res_pf["ft_bound_summary"]["factories"]["ccz"]["kind"], "placed_factory")

        from ftqc_borrowed_id.surface_compile import _cached_patch_expansion_ler
        from ftqc_lang.scheduler import _synthesize_placed_factories_schedule

        with self.assertRaisesRegex(ValueError, "STAGE-ERROR-UNDERSTATED"):
            verify_placed_factory_netlist({
                "stages": [
                    {"stage_id": "s1", "q_start": 0, "q_end": u1_q, "t_start": 0, "t_end": u1_t, "distance": 5, "mode": "parallel", "unit_qubits": u1_q, "unit_ticks": u1_t, "n_del": 1, "outputs_per_delivery": 1, "retry_cap": 1, "factory_spec": {"kind": "surface_factory", "scheme": "surface-sgj11-t", "d0": 3, "d_fac": 5, "r_inj": 1}},
                    {"stage_id": "s2", "q_start": 0, "q_end": u1_q, "t_start": u1_t, "t_end": 2 * u1_t, "distance": 5, "mode": "parallel", "unit_qubits": u1_q, "unit_ticks": u1_t, "n_del": 1, "outputs_per_delivery": 1, "retry_cap": 1, "eps_dist": "0", "factory_spec": {"kind": "surface_factory", "scheme": "surface-sgj11-t", "d0": 3, "d_fac": 5, "r_inj": 1}},
                ],
                "edges": [{"src": "s1", "dst": "s2", "k_in": 1, "d_buf": 5, "patches_per_input": 1}],
            }, physical_p=Fraction(1, 100000), noise_model="IID-Dep", require_certified_oracles=True)

        # C145 regressions: patches_per_input scaling on eps_grow, scheduler placed_factory cross-check
        r_s0 = certify_surface_sgj_factory({"scheme": "surface-sgj11-t", "physical_p": "1/100000", "noise": "depolarizing", "d0": 3, "d_fac": 3, "r_inj": 1})
        u0_q, u0_t = r_s0["unit_qubits"], r_s0["unit_ticks"]
        single_grow = _cached_patch_expansion_ler(3, 5, "1/100000", "depolarizing", None, None)
        nl_grow_base = {
            "stages": [
                {"stage_id": "s1", "q_start": 0, "q_end": u0_q, "t_start": 0, "t_end": u0_t, "distance": 3, "mode": "parallel", "unit_qubits": u0_q, "unit_ticks": u0_t, "n_del": 1, "outputs_per_delivery": 1, "retry_cap": 1, "factory_spec": {"kind": "surface_factory", "scheme": "surface-sgj11-t", "d0": 3, "d_fac": 3, "r_inj": 1}},
                {"stage_id": "s2", "q_start": 0, "q_end": u1_q, "t_start": u0_t + 18, "t_end": u0_t + 18 + u1_t, "distance": 5, "mode": "parallel", "unit_qubits": u1_q, "unit_ticks": u1_t, "n_del": 1, "outputs_per_delivery": 1, "retry_cap": 1, "factory_spec": {"kind": "surface_factory", "scheme": "surface-sgj11-t", "d0": 3, "d_fac": 5, "r_inj": 1}},
            ],
            "edges": [{"src": "s1", "dst": "s2", "k_in": 1, "d_buf": 3, "patches_per_input": 2, "eps_grow": str(single_grow)}],
            "expand_boxes": [{"kind": "expand", "src": "s1", "dst": "s2", "q_start": 0, "q_end": max(100, u1_q), "t_start": u0_t, "t_end": u0_t + 18}],
        }
        with self.assertRaisesRegex(ValueError, "STAGE-ERROR-UNDERSTATED"):
            verify_placed_factory_netlist(nl_grow_base, physical_p=Fraction(1, 100000), noise_model="IID-Dep", require_certified_oracles=True)
        nl_grow_ok = json.loads(canonical_json(nl_grow_base))
        nl_grow_ok["edges"][0]["eps_grow"] = str(2 * single_grow)
        res_grow_ok = verify_placed_factory_netlist(nl_grow_ok, physical_p=Fraction(1, 100000), noise_model="IID-Dep", require_certified_oracles=True)
        self.assertEqual(res_grow_ok["per_edge"][0]["eps_grow_exact"], str(2 * single_grow))

        with self.assertRaisesRegex(ValueError, "PLACED-FACTORY-INVALID"):
            _synthesize_placed_factories_schedule(
                {"sched_kind": "placed-factories", "data_qubits": 10, "placed_factories": {"t": t1_nl}, "waves": [{"name": "w0", "active_ticks": 10, "consumes": {"t": 1}, "factories": [{"resource": "t", "deliveries": 1}]}]},
                {"t": {"resource": "t", "kind": "surface_factory"}},
            )
        with self.assertRaisesRegex(ValueError, "FACTORY-FOOTPRINT-MISMATCH"):
            _synthesize_placed_factories_schedule(
                {"sched_kind": "placed-factories", "data_qubits": 10, "placed_factories": {"t": t1_nl}, "waves": [{"name": "w0", "active_ticks": 10, "consumes": {"t": 1}, "factories": [{"resource": "t", "deliveries": 1, "unit_qubits": 1, "unit_ticks": 366}]}]},
                {"t": {"resource": "t", "kind": "placed_factory", "params": {"netlist": t1_nl}}},
            )

        # Regression: large-n high-precision oracle exact_binomial_tail_lt stays fast, exact-format, and conservative
        from ftqc_lang.units import rat_str
        tail_176 = exact_binomial_tail_lt(
            176,
            168,
            Fraction(99872768139088216247282237116420540140684513955541, 10**50),
        )
        self.assertGreater(tail_176, Fraction(0, 1))
        self.assertLess(tail_176, Fraction(1, 10**8))
        self.assertTrue(rat_str(tail_176))
        self.assertGreaterEqual(tail_176, exact_binomial_tail_lt(176, 168, Fraction(999, 1000)))

    def test_C146_lean_e4_soundness_receipt_and_crosscheck(self) -> None:
        import re
        from ftqc_lang.placed_factory import verify_placed_factory_netlist

        t1_nl = {
            "stages": [
                {"stage_id": "s1", "q_start": 0, "q_end": 9600, "t_start": 0, "t_end": 120, "distance": 9, "mode": "parallel", "unit_qubits": 400, "unit_ticks": 120, "n_del": 8, "outputs_per_delivery": 1, "retry_cap": 3, "error_mode": "conditional", "eps_cond": "1/10000", "p_acc_eff": "9/10"},
                {"stage_id": "s2", "q_start": 0, "q_end": 3600, "t_start": 186, "t_end": 366, "distance": 15, "mode": "parallel", "unit_qubits": 900, "unit_ticks": 180, "n_del": 1, "outputs_per_delivery": 1, "retry_cap": 4, "error_mode": "conditional", "eps_dist": "1/100000", "eps_cliff": "1/10000", "p_acc": "1/2"},
            ],
            "edges": [{"src": "s1", "dst": "s2", "k_in": 2, "d_buf": 9, "patches_per_input": 1, "eps_grow": "1/200000", "eps_buf": "1/50000", "retry_disjoint": True}],
            "expand_boxes": [{"kind": "expand", "src": "s1", "dst": "s2", "q_start": 0, "q_end": 3600, "t_start": 120, "t_end": 174}],
            "idle_boxes": [{"kind": "idle", "src": "s1", "dst": "s2", "q_start": 0, "q_end": 3600, "t_start": 174, "t_end": 186}],
        }
        r_t1 = verify_placed_factory_netlist(t1_nl)
        self.assertEqual(Fraction(r_t1["per_stage"]["s2"]["eps_pre_exact"]), Fraction(1, 4000))
        self.assertEqual(Fraction(r_t1["output_error_exact"]), Fraction(2839786001, 4001399900000))
        self.assertEqual(Fraction(r_t1["per_stage"]["s1"]["retry_exhaustion_exact"]), Fraction(1, 125))
        self.assertEqual(Fraction(r_t1["per_stage"]["s2"]["p_acc_eff_exact"]), Fraction(39986001, 80000000))
        self.assertEqual(
            Fraction(r_t1["per_stage"]["s2"]["retry_exhaustion_exact"]),
            Fraction(2563585625770193931745015944001, 40960000000000000000000000000000),
        )

        # v2.1 LS additive clean floor cross-check (matches Lean placed_factory_T1_LS_exact)
        r_t1_ls = verify_placed_factory_netlist(t1_nl, noise_model="LS")
        self.assertEqual(Fraction(r_t1_ls["per_stage"]["s2"]["eps_pre_exact"]), Fraction(1, 4000))
        self.assertEqual(Fraction(r_t1_ls["output_error_exact"]), Fraction(157777, 222300000))
        self.assertEqual(Fraction(r_t1_ls["per_stage"]["s1"]["retry_exhaustion_exact"]), Fraction(1, 125))
        self.assertEqual(Fraction(r_t1_ls["per_stage"]["s2"]["p_acc_eff_exact"]), Fraction(19993, 40000))
        self.assertEqual(
            Fraction(r_t1_ls["per_stage"]["s2"]["retry_exhaustion_exact"]),
            Fraction(160224117627442401, 2560000000000000000),
        )

        import subprocess
        root_dir = Path(__file__).resolve().parents[3]
        rec_candidates = [
            root_dir.joinpath("data", "lean_e4_receipt.json"),
            root_dir.joinpath("ANALYSIS-ftqc-arithmetic-competition-language-2026-12-12", "data", "lean_e4_receipt.json"),
        ]
        rec_p = next((p for p in rec_candidates if p.is_file()), None)
        lean_repo = root_dir.joinpath("Lean-FTQC")
        if lean_repo.is_dir() and root_dir.joinpath("data").is_dir():
            self.assertIsNotNone(rec_p, f"Missing E4 Lean receipt in {rec_candidates}")
        if rec_p is not None and rec_p.is_file():
            rec = json.loads(rec_p.read_text(encoding="utf-8"))
            self.assertEqual(rec["build_exit_code"], 0)
            self.assertEqual(rec["sorry_count"], 0)
            self.assertEqual(rec["admit_count"], 0)
            self.assertEqual(rec["custom_axiom_count"], 0)
            allowed = {"propext", "Classical.choice", "Quot.sound"}
            expected_thms = {
                "FTQC.JudgeSoundness.composed_zones_union_soundness",
                "FTQC.JudgeSoundness.composed_zones_union_soundness_clamped",
                "FTQC.JudgeSoundness.knill_endpoint_closed_partition_soundness",
                "FTQC.JudgeSoundness.knill_endpoint_closed_partition_multi_epoch_soundness",
                "FTQC.JudgeSoundness.placed_factory_retry_exhaustion_soundness",
                "FTQC.JudgeSoundness.placed_factory_retry_exhaustion_coin_LS_soundness",
                "FTQC.JudgeSoundness.window_floor_monotonicity",
                "FTQC.JudgeSoundness.placed_factory_stage2_bayes_soundness",
                "FTQC.JudgeSoundness.placed_factory_stage2_bayes_LS_soundness",
                "FTQC.JudgeSoundness.placed_factory_T1_exact",
                "FTQC.JudgeSoundness.placed_factory_T1_LS_exact",
            }
            self.assertEqual(set(rec["theorems"].keys()), expected_thms)
            for thm, axs in rec["theorems"].items():
                self.assertTrue(set(axs) <= allowed, (thm, axs))
            lean_head = None
            if lean_repo.is_dir():
                try:
                    lean_head = subprocess.check_output(
                        ["git", "-C", str(lean_repo), "rev-parse", "HEAD"],
                        text=True,
                        stderr=subprocess.DEVNULL,
                    ).strip()
                except Exception:
                    lean_head = None
            if lean_repo.is_dir() and (rec_p == rec_candidates[0] or lean_head == rec.get("lean_commit")):
                for rel_f, want_sha in rec["files"].items():
                    fp = lean_repo.joinpath(rel_f)
                    self.assertTrue(fp.is_file(), fp)
                    self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(), want_sha)
                    code_stripped = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", fp.read_text(encoding="utf-8"), flags=re.DOTALL))
                    self.assertEqual(len(re.findall(r"\bsorry\b|\badmit\b", code_stripped)), 0)
                    self.assertEqual(len(re.findall(r"^\s*axiom\s+", code_stripped, flags=re.MULTILINE)), 0)

    def test_C147_b1_magic_yield_and_unit_override(self) -> None:
        import copy
        import hashlib
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.ir import compile_ftq_source

        # 1. Clean twin passes with certified verdict & canonical magic supply
        _ir_ok, spec_ok = compile_ftq_source(
            self._valid_surface_hybrid_source(),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        res_ok = algorithm_cert_result(spec_ok)
        self.assertEqual(res_ok["status"], "certified")

        # 2. Contestant override resource_to_magic_units != 1 refused by lowering_audit
        _ir_rmu, spec_rmu = compile_ftq_source(
            self._valid_surface_hybrid_source(),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        spec_rmu["lowering_map"]["resource_to_magic_units"] = {"ccz": 8}
        with self.assertRaisesRegex(ValueError, "MAGIC-UNIT-OVERRIDE-FORBIDDEN"):
            algorithm_cert_result(spec_rmu)

        # magic_resource_weights < 1 refused by lowering_audit
        spec_mrw = copy.deepcopy(spec_ok)
        spec_mrw["lowering_map"]["magic_resource_weights"] = {"CCZ": 0}
        with self.assertRaisesRegex(ValueError, "MAGIC-UNIT-OVERRIDE-FORBIDDEN"):
            algorithm_cert_result(spec_mrw)

        # 3. Direct scheduler enforcement on resource_to_magic_units override in lowering_spec
        qsha = hashlib.sha256(SAMPLE_QASM_ADD2.encode("utf-8")).hexdigest()
        src_sched_rmu = f"""prob = problem_ref(
    "problem.json", algorithm="HYB-RMU", interface="Track-II-S", calls=1,
    hardware="Clifford+T", connectivity="All-to-All", noise_model="IID-Dep",
    p=rat(1, 20000), target_eps=rat(1, 100), strict_less=False, latency_ticks=ticks(1),
)
q = qasm_ref("circuit.qasm", sha256="{qsha}")
z0 = zone("surf_data", "surface_peierls", n_blocks=3, k_block=1, connectivity="All-to-All", distance=9,
          windows=[{{"name": "mem0", "kind": "surface_memory", "distance": 9, "rounds": 9, "count": 4}},
                   {{"name": "surg0", "kind": "surface_surgery", "distance": 9, "rounds": 9, "count": 2}}])
f0 = factory("t", "surface_factory", scheme="15to1_d7", unit_qubits=qubits(420), unit_ticks=ticks(150),
             outputs_per_delivery=1, accept_prob_lower=rat(99, 100))
sched = schedule_waves(data_qubits=qubits(486), bridge_qubits=qubits(0), clock_unit="physical_ticks",
    waves=[{{"name": "w0", "active_ticks": ticks(300), "consumes": {{"t": 1}},
             "factories": [{{"resource": "t", "deliveries": 1, "retry_mode": "parallel", "retry_cap": 4, "count": 1}}]}}])
low = lowering_spec(reaction_latency=ticks(12), nonclifford_op_ticks=ticks(60), resource_to_magic_units={{"ccz": 8}})
ENTRY = entry(problem=prob, qasm=q, zones=[z0], factories=[f0], bridges=[], consumed_resources={{"t": 1}}, schedule=sched, lowering=low)
"""
        with self.assertRaisesRegex(ValueError, "MAGIC-UNIT-OVERRIDE-FORBIDDEN"):
            compile_ftq_source(src_sched_rmu, qasm_override=SAMPLE_QASM_ADD2)

        # 4. Short / relabeled T supply cannot pay for required magic gates
        spec_t_short = copy.deepcopy(spec_ok)
        spec_t_short["ft_bound"]["consumed_resources"] = {"t": 1}
        spec_t_short["ft_bound"]["factories"] = [
            {**dict(f), "resource": "t"} if isinstance(f, dict) else f
            for f in (spec_t_short["ft_bound"].get("factories") or [])
        ]
        with self.assertRaisesRegex(ValueError, "MAGIC-TYPE-MISMATCH|LOWERING-MISSING|INSUFFICIENT-RESOURCE-DELIVERY"):
            algorithm_cert_result(spec_t_short)

    def test_C148_b2_qasm_arith_binding_and_spec_extras(self) -> None:
        import copy
        import hashlib
        import json
        from pathlib import Path
        import subprocess
        import sys
        import tempfile
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.ir import compile_ftq_source
        from ftqc_lang.types import qasm_ref

        # 1. Clean qasm3-arith passes
        _ir_ok, spec_ok = compile_ftq_source(
            self._valid_surface_hybrid_source(),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        res_ok = algorithm_cert_result(spec_ok)
        self.assertEqual(res_ok["status"], "certified")

        # 2. All 8 reserved keys in spec_extras are refused with SPEC-EXTRAS-RESERVED-KEY
        qsha = hashlib.sha256(SAMPLE_QASM_ADD2.encode("utf-8")).hexdigest()
        for rkey in ("kind", "qasm3", "qasm_sha256", "problem_spec", "spec", "arith_spec", "oracle", "circuit"):
            with self.assertRaisesRegex(ValueError, "SPEC-EXTRAS-RESERVED-KEY"):
                qasm_ref("circuit.qasm", sha256=qsha, spec_extras={rkey: "override"})
            bad_src = self._valid_surface_hybrid_source().replace(
                f'sha256="{qsha}"',
                f'sha256="{qsha}", spec_extras={{{rkey!r}: "evil"}}',
            )
            with self.assertRaisesRegex(ValueError, "SPEC-EXTRAS-RESERVED-KEY"):
                compile_ftq_source(bad_src, qasm_override=SAMPLE_QASM_ADD2)

        # 3. Standalone judge refuses kind="block-program" when requires_qasm_arith_binding=True
        judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        if judge_py.is_file():
            with tempfile.TemporaryDirectory() as td:
                tp = Path(td)
                pspec = {"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True}
                prob_bad = {
                    "schema": "ftqc_problem-2",
                    "algorithm": "HYB-Test-2",
                    "interface": "Track-II-S",
                    "calls": 1,
                    "noise_model": "IID-Dep",
                    "p": "1/20000",
                    "hardware": "Clifford+T",
                    "connectivity": "2D-Grid",
                    "target_eps": "1/100",
                    "strict_less": True,
                    "latency_ticks": 1,
                    "problem_spec": pspec,
                }
                spec_bad = copy.deepcopy(spec_ok)
                spec_bad["logical_checks"] = [
                    {"kind": "block-program", "spec": {"program": {"layers": []}}, "problem_spec": pspec}
                ]
                pf = tp.joinpath("problem.json")
                sf = tp.joinpath("spec.json")
                pf.write_text(json.dumps(prob_bad), encoding="utf-8")
                sf.write_text(json.dumps(spec_bad), encoding="utf-8")
                proc = subprocess.run(
                    [sys.executable, "-B", str(judge_py), "--problem", str(pf), "--spec", str(sf), "--explain-json"],
                    capture_output=True,
                    text=True,
                    timeout=30,
                    check=False,
                )
                self.assertEqual(proc.returncode, 2, (proc.stdout, proc.stderr))
                out = json.loads(proc.stdout)
                self.assertEqual(out.get("code"), "ARITH-BINDING-FORBIDDEN-KIND", out)

        from ftqc_lang.ir import eval_ftq_to_ir
        from ftqc_lang.lower import lower_ir_to_spec

        bad_kind_src = self._valid_surface_hybrid_source().replace(
            "QASM = qasm_ref(\"circuit.qasm\", ",
            "QASM = qasm_ref(\"circuit.qasm\", kind=\"block-program\", ",
            1,
        )
        with self.assertRaisesRegex(ValueError, "ARITH-BINDING-FORBIDDEN-KIND"):
            eval_ftq_to_ir(bad_kind_src, qasm_override=SAMPLE_QASM_ADD2)

        bad_dict_src = self._valid_surface_hybrid_source().replace(
            "ENTRY = entry(",
            "QASM = {**QASM, \"spec_extras\": {\"qasm3\": \"evil\"}}\nENTRY = entry(",
            1,
        )
        with self.assertRaisesRegex(ValueError, "SPEC-EXTRAS-RESERVED-KEY"):
            eval_ftq_to_ir(bad_dict_src, qasm_override=SAMPLE_QASM_ADD2)

        ir_se_bad = copy.deepcopy(_ir_ok)
        ir_se_bad["qasm"]["spec_extras"] = {"qasm3": "evil"}
        with self.assertRaisesRegex(ValueError, "SPEC-EXTRAS-RESERVED-KEY"):
            lower_ir_to_spec(ir_se_bad, qasm_text=SAMPLE_QASM_ADD2)

    def test_C149_b3_trust_boundary_registry_fail_closed(self) -> None:
        import copy
        from ftqc_lang.ir import compile_ftq_source
        from ftqc_lang.trust_boundary import (
            TRUST_BOUNDARY_SCHEMA,
            audit_composed_zones_ft_bound,
            audit_ir_trust_boundary,
            export_trust_boundary_table,
        )

        tbl = export_trust_boundary_table()
        self.assertGreater(len(tbl), 20)
        valid_classes = {"derived", "checked", "trusted_by_rule", "meta_only", "design_choice"}
        by_sec_field = {(r["section"], r["field"]): r["classification"] for r in tbl}
        for sec, fmap in TRUST_BOUNDARY_SCHEMA.items():
            for fld in fmap:
                self.assertIn((sec, fld), by_sec_field)
                self.assertIn(by_sec_field[(sec, fld)], valid_classes)

        ir_ok, spec_ok = compile_ftq_source(
            self._valid_surface_hybrid_source(),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        audit_ir_trust_boundary(ir_ok, strict=True)
        audit_composed_zones_ft_bound(spec_ok["ft_bound"], strict=True)

        ir_bad = copy.deepcopy(ir_ok)
        ir_bad["qasm"]["unclassified_cheat"] = 1
        with self.assertRaisesRegex(ValueError, "UNCLASSIFIED-CONTESTANT-FIELD"):
            audit_ir_trust_boundary(ir_bad, strict=True)

        ft_bad = copy.deepcopy(spec_ok["ft_bound"])
        ft_bad["zones"][0]["unclassified_discount"] = 99
        with self.assertRaisesRegex(ValueError, "UNCLASSIFIED-CONTESTANT-FIELD"):
            audit_composed_zones_ft_bound(ft_bad, strict=True)

        ir_se_unk = copy.deepcopy(ir_ok)
        ir_se_unk["qasm"]["spec_extras"] = {"unclassified_extra_cheat": 1}
        with self.assertRaisesRegex(ValueError, "UNCLASSIFIED-CONTESTANT-FIELD"):
            audit_ir_trust_boundary(ir_se_unk, strict=True)

    def test_C150_b4_pct_format_bomb_refused(self) -> None:
        import time
        from ftqc_lang.ast_sandbox import eval_ftq_source

        env_ok = eval_ftq_source('val = f"n={1 + 2}"', return_env=True)
        self.assertEqual(env_ok["val"], "n=3")

        for bomb_src in (
            'x = "%01000000000d" % 0',
            'x = "%s" % (1,)',
        ):
            t0 = time.monotonic_ns()
            with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
                eval_ftq_source(bomb_src, return_env=True)
            dt_ns = time.monotonic_ns() - t0
            self.assertLess(dt_ns, 500_000_000)

        import ast
        from ftqc_lang.ast_sandbox import _validate_ast

        for bad_f_src in ('x = f"{1:01000000d}"', 'x = f"{1!r}"'):
            with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
                _validate_ast(ast.parse(bad_f_src, mode="exec"))
        with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
            eval_ftq_source('x = f"{1:0100d}"', return_env=True)

    def test_C151_b4_container_closure_and_huge_scalar_str(self) -> None:
        import os
        from pathlib import Path
        import subprocess
        import sys
        import time
        from ftqc_lang.ast_sandbox import eval_ftq_source

        before_digits = sys.get_int_max_str_digits()
        env_ok = eval_ftq_source(
            'a = str(42)\nb = str(rat(1, 3))\nc = str(ticks(4))',
            return_env=True,
        )
        self.assertEqual(env_ok["a"], "42")
        self.assertEqual(env_ok["b"], "1/3")
        self.assertEqual(env_ok["c"], "ticks(4)")

        dag_bomb = """x = [1, 2]
for i in range(12):
    x = [x, x]
s = str(x)
"""
        closure_bomb = """def mk():
    f = len
    for i in range(30):
        def g(y, prev=f):
            return prev
        f = g
    return f
s = str(mk())
"""
        for bad_src in (dag_bomb, closure_bomb):
            t0 = time.monotonic_ns()
            with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
                eval_ftq_source(bad_src, return_env=True)
            self.assertLess(time.monotonic_ns() - t0, 500_000_000)

        self.assertGreater(
            eval_ftq_source("x = (1 << 50000) + 1", max_arith_gas=800_000, return_env=True)["x"],
            0,
        )
        for huge_src in (
            "s = str((1 << 50000) + 1)",
            "s = str(ticks((1 << 50000) + 1))",
        ):
            t0 = time.monotonic_ns()
            with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
                eval_ftq_source(huge_src, max_arith_gas=800_000, return_env=True)
            self.assertLess(time.monotonic_ns() - t0, 500_000_000)

        t_big = time.monotonic_ns()
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source("s = str((1 << 700000) + 1)", return_env=True)
        self.assertLess(time.monotonic_ns() - t_big, 500_000_000)

        self.assertEqual(sys.get_int_max_str_digits(), before_digits)

        # Verify fresh-process invariant: ftqc_lang never mutates 4300 default
        tools_dir = str(Path(__file__).resolve().parents[1])
        sub_code = (
            "import sys\n"
            "assert sys.get_int_max_str_digits() == 4300\n"
            "from ftqc_lang.ast_sandbox import eval_ftq_source\n"
            "assert sys.get_int_max_str_digits() == 4300\n"
            "eval_ftq_source('s = str((1 << 50000) + 1)', return_env=True)\n"
            "assert sys.get_int_max_str_digits() == 4300\n"
            "try:\n"
            "    eval_ftq_source('s = str((1 << 700000) + 1)', return_env=True)\n"
            "except ValueError:\n"
            "    pass\n"
            "assert sys.get_int_max_str_digits() == 4300\n"
        )
        proc_d = subprocess.run(
            [sys.executable, "-B", "-c", sub_code],
            env={"PATH": os.environ.get("PATH", ""), "PYTHONPATH": tools_dir},
            capture_output=True,
            text=True,
            timeout=20,
            check=False,
        )
        self.assertEqual(proc_d.returncode, 0, proc_d.stderr)

    def test_C152_b4_callable_repr_and_is_restrictions(self) -> None:
        from ftqc_lang.ast_sandbox import eval_ftq_source

        env_ok = eval_ftq_source(
            "x = None\na = (x is None)\nb = (1 is not None)\nfl = True\nc = (fl is True)",
            return_env=True,
        )
        self.assertTrue(env_ok["a"])
        self.assertTrue(env_ok["b"])
        self.assertTrue(env_ok["c"])

        for bad_src in (
            's = "%s" % (len,)',
            's = f"{len}"',
            "s = str(len)",
            "b = (1000 is 1000)",
            'b = ("abc" is "abc")',
            "b = (rat(1, 2) is not rat(1, 2))",
        ):
            with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
                eval_ftq_source(bad_src, return_env=True)

    def test_C153_b4_oracle_problem_meta_and_retry_cap_metering(self) -> None:
        from fractions import Fraction
        import time
        from ftqc_lang.ast_sandbox import eval_ftq_source
        from ftqc_lang.oracle_queries import OracleQuerySession

        sess = OracleQuerySession(
            problem_override={
                "schema": "ftqc_problem-2",
                "algorithm": "Oracle-Meter",
                "interface": "Track-II-S",
                "calls": 1,
                "noise_model": "IID-Dep",
                "p": "1/10000",
                "hardware": "Clifford+T",
                "connectivity": "All-to-All",
                "target_eps": "1/1000000",
            }
        )
        pm = sess.problem_meta(None)
        self.assertEqual(pm["algorithm"], "Oracle-Meter")
        rc = sess.retry_cap_for_budget(Fraction(9, 10), 4, Fraction(1, 1_000_000))
        self.assertGreaterEqual(rc, 1)

        with self.assertRaisesRegex(ValueError, "INVALID-ORACLE-QUERY"):
            sess.problem_meta("a" * 5000)
        with self.assertRaisesRegex(ValueError, "INVALID-ORACLE-QUERY"):
            sess.problem_meta(123)
        big_ref = {"_ftql_kind": "problem_ref", **{f"k{i}": i for i in range(40)}}
        with self.assertRaisesRegex(ValueError, "INVALID-ORACLE-QUERY"):
            sess.problem_meta(big_ref)

        sess_lim = OracleQuerySession(max_calls=64)
        for i in range(1, 65):
            sess_lim.retry_cap_for_budget(Fraction(9, 10), i, Fraction(1, 1000))
        with self.assertRaisesRegex(ValueError, "ORACLE-QUERY-LIMIT"):
            sess_lim.retry_cap_for_budget(Fraction(9, 10), 65, Fraction(1, 1000))

        t0 = time.monotonic_ns()
        with self.assertRaisesRegex(ValueError, "ORACLE-RETRY-UNFEASIBLE|SANDBOX-LIMIT"):
            eval_ftq_source(
                "r = retry_cap_for_budget(rat(1, 100), (1 << 64000), rat(1, 100))",
                extra_api=OracleQuerySession().sandbox_api(),
                max_int_bits=None,
                return_env=True,
            )
        self.assertLess(time.monotonic_ns() - t0, 500_000_000)

        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source(
                "r = retry_cap_for_budget(rat(1, 100), (1 << 64000), rat(1, 100))",
                extra_api=OracleQuerySession().sandbox_api(),
                max_int_bits=4096,
                return_env=True,
            )

    def test_C154_q2_gas_meter_optional_max_int_bits_trie_and_range(self) -> None:
        import time
        from ftqc_lang.ast_sandbox import DEFAULT_MAX_ARITH_GAS, MAX_INT_BITS, eval_ftq_source

        self.assertIsNone(MAX_INT_BITS)
        self.assertEqual(DEFAULT_MAX_ARITH_GAS, 50_000_000)

        big_rat_src = "x = (1 << 95442) + 1\nr = rat(x, 3)\n"
        env_un = eval_ftq_source(big_rat_src, max_int_bits=None, return_env=True)
        self.assertGreater(env_un["x"].bit_length(), 95000)
        env_131 = eval_ftq_source(big_rat_src, max_int_bits=131072, return_env=True)
        self.assertEqual(env_un["r"], env_131["r"])
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source(big_rat_src, max_int_bits=4096, return_env=True)

        dos_src = """x = (1 << 8192) + 3
for i in range(400):
    x = x * x + 1
"""
        t0 = time.monotonic_ns()
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source(dos_src, max_int_bits=None, max_arith_gas=500_000, return_env=True)
        self.assertLess(time.monotonic_ns() - t0, 5_000_000_000)

        trie_src = """step = 1 << 61
d = {j + step: j for j in range(1, 201)}
hit0 = (0 in d)
cnt = len(d)
"""
        t1 = time.monotonic_ns()
        env_t = eval_ftq_source(trie_src, max_int_bits=None, return_env=True)
        self.assertLess(time.monotonic_ns() - t1, 500_000_000)
        self.assertFalse(env_t["hit0"])
        self.assertEqual(env_t["cnt"], 200)

        with self.assertRaisesRegex(ValueError, "SANDBOX-FORBIDDEN"):
            eval_ftq_source("d = {(1, 2): 3}", return_env=True)

        range_src = "y = 1 << 65536\nxs = list(range(y, y + 50000))\n"
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source(range_src, max_int_bits=None, max_arith_gas=50_000_000, return_env=True)

        from ftqc_lang.units import precheck_int_mul

        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source("x = (1 << 4095) + (1 << 4095)", max_int_bits=4096, return_env=True)
        with self.assertRaisesRegex(ValueError, "operand bit_lengths"):
            precheck_int_mul(1 << 4096, 3, max_int_bits=4096)
        rat_dos_src = "r = rat((1 << 4096) + 1, 3)\ninc = rat((1 << 4096) + 3, 5)\nfor i in range(60):\n    r = r + inc\n"
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT: arithmetic gas"):
            eval_ftq_source(rat_dos_src, max_int_bits=None, max_arith_gas=100_000, return_env=True)

    def test_C155_b5_judge_harness_and_problem_override_pin(self) -> None:
        import hashlib
        import json
        from pathlib import Path
        import subprocess
        import sys
        import tempfile
        from ftqc_lang.ir import compile_ftq_file

        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            prob_ok = {
                "schema": "ftqc_problem-2",
                "algorithm": "HYB-Test-2",
                "interface": "Track-II-S",
                "calls": 1,
                "noise_model": "IID-Dep",
                "p": "1/20000",
                "hardware": "Clifford+T",
                "connectivity": "2D-Grid",
                "target_eps": "1/100",
                "strict_less": True,
                "latency_ticks": 1,
                "problem_spec": {"task": "CQ-Add", "width": 3, "constant": 5, "out_width": 4, "carry_out": True, "requires_qasm_arith_binding": True},
            }
            pf = tp.joinpath("problem.json")
            pf.write_text(json.dumps(prob_ok), encoding="utf-8")
            raw_sha = hashlib.sha256(pf.read_bytes()).hexdigest()
            qsha = hashlib.sha256(SAMPLE_QASM_ADD2.encode("utf-8")).hexdigest()
            src = self._valid_surface_hybrid_source()
            ef = tp.joinpath("entry.ftq")
            ef.write_text(src, encoding="utf-8")

            # Use problem_ref with matching raw SHA and problem_override
            ef_pin = tp.joinpath("entry_pin.ftq")
            ef_pin.write_text(
                src.replace('problem_ref(\n    "problem.json",', f'problem_ref(\n    "problem.json", sha256="{raw_sha}",', 1),
                encoding="utf-8",
            )
            src_pin = ef_pin.read_text(encoding="utf-8")
            if f'sha256="{raw_sha}"' not in src_pin:
                ef_pin.write_text(
                    src.replace('problem_ref("problem.json",', f'problem_ref("problem.json", sha256="{raw_sha}",', 1),
                    encoding="utf-8",
                )
            self.assertIn(f'sha256="{raw_sha}"', ef_pin.read_text(encoding="utf-8"))

            ir_m, _sp_m = compile_ftq_file(
                ef_pin,
                problem_override=prob_ok,
                problem_override_raw_sha256=raw_sha,
                qasm_override=SAMPLE_QASM_ADD2,
            )
            self.assertEqual(ir_m["qasm"]["sha256"], qsha)

            with self.assertRaisesRegex(ValueError, "HASH-MISMATCH"):
                compile_ftq_file(
                    ef_pin,
                    problem_override=dict(prob_ok, algorithm="Tampered"),
                    problem_override_raw_sha256="0" * 64,
                    qasm_override=SAMPLE_QASM_ADD2,
                )

        judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        tools_dir = Path(__file__).resolve().parents[1]
        if judge_py.is_file():
            with tempfile.TemporaryDirectory() as td:
                tp = Path(td)
                pf = tp.joinpath("p.json")
                sf = tp.joinpath("s.json")
                pf.write_text("{}", encoding="utf-8")
                sf.write_text("{}", encoding="utf-8")
                p1 = subprocess.run(
                    [sys.executable, "-B", str(judge_py), "--bootloops-tools", str(tools_dir), "--strict-clean", "--problem", str(pf), "--spec", str(sf), "--explain-json"],
                    capture_output=True, text=True, timeout=20, check=False,
                )
                self.assertEqual(p1.returncode, 2)
                self.assertEqual(json.loads(p1.stdout).get("code"), "STRICT-CLEAN-VIOLATION")
                p2 = subprocess.run(
                    [sys.executable, "-B", str(judge_py), "--max-int-bits", "0", "--problem", str(pf), "--spec", str(sf), "--explain-json"],
                    capture_output=True, text=True, timeout=20, check=False,
                )
                self.assertEqual(p2.returncode, 2)
                self.assertEqual(json.loads(p2.stdout).get("code"), "INVALID-ARGS")

    def test_C156_p4_provenance_and_canonical_verdict_hash(self) -> None:
        import json
        import os
        from pathlib import Path
        import shutil
        import subprocess
        import sys
        import tempfile
        from ftqc.provenance import read_bootloops_version

        ver = read_bootloops_version()
        self.assertTrue(ver)
        self.assertNotEqual(ver, "0.0.0-unknown")

        src_ftqc = Path(__file__).resolve().parents[1].joinpath("ftqc")
        with tempfile.TemporaryDirectory() as td:
            vroot = Path(td).joinpath("vendor_pkg")
            shutil.copytree(src_ftqc, vroot.joinpath("ftqc"))
            vroot.joinpath("VENDOR_PROVENANCE.json").write_text(
                json.dumps({"version": "1.9.9-vendored", "git_commit": "a" * 40, "git_dirty": False}),
                encoding="utf-8",
            )
            p_v = subprocess.run(
                [sys.executable, "-B", "-c", "from ftqc.provenance import read_bootloops_version; print(read_bootloops_version())"],
                cwd=str(vroot),
                env={"PATH": os.environ.get("PATH", ""), "PYTHONPATH": str(vroot)},
                capture_output=True,
                text=True,
                timeout=15,
                check=True,
            )
            self.assertEqual(p_v.stdout.strip(), "1.9.9-vendored")

        judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        sub_dir = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "submissions_arith", "A1_cq_add8__concat_a2a__uhr_opt")
        if judge_py.is_file() and sub_dir.is_dir():
            hashes = []
            for _run in range(2):
                p_j = subprocess.run(
                    [sys.executable, "-B", str(judge_py), "--problem", str(sub_dir.joinpath("problem.json")), "--spec", str(sub_dir.joinpath("spec.json")), "--explain-json"],
                    capture_output=True,
                    text=True,
                    timeout=30,
                    check=True,
                )
                obj_j = json.loads(p_j.stdout)
                self.assertEqual(obj_j["verdict"], "VALID")
                self.assertEqual(len(str(obj_j.get("canonical_verdict_sha256") or "")), 64)
                hashes.append(obj_j["canonical_verdict_sha256"])
            self.assertEqual(hashes[0], hashes[1])

    def test_C157_p5_bridge_count_latency_retry_disjoint_and_strict_less(self) -> None:
        import copy
        from fractions import Fraction
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound
        from ftqc_lang.ir import compile_ftq_source
        from ftqc_lang.placed_factory import verify_placed_factory_netlist

        # 1. Default strict_less=False accepts eps_total == target_eps; explicit strict_less=True refuses
        _ir_ok, spec_ok = compile_ftq_source(
            self._valid_surface_hybrid_source(),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        res_base = algorithm_cert_result(spec_ok)
        exact_eps = Fraction(res_base["eps_total_upper"])

        spec_eq_le = copy.deepcopy(spec_ok)
        spec_eq_le["target_eps"] = f"{exact_eps.numerator}/{exact_eps.denominator}"
        spec_eq_le["strict_less"] = False
        res_le = algorithm_cert_result(spec_eq_le)
        self.assertEqual(res_le["status"], "certified")

        spec_eq_lt = copy.deepcopy(spec_eq_le)
        spec_eq_lt["strict_less"] = True
        with self.assertRaisesRegex(ValueError, "(?i)error[- ]budget[- ]exceeded|error budget exceeded"):
            algorithm_cert_result(spec_eq_lt)

        # 2. retry_disjoint=False refused with SHARED-BATCH-RETRY-FORBIDDEN under strict=True
        nl_shared = {
            "resource": "ccz",
            "final_stage_id": "s2",
            "deliveries": 1,
            "outputs_per_delivery": 1,
            "stages": [
                {
                    "stage_id": "s1", "q_start": 0, "q_end": 120, "t_start": 0, "t_end": 10,
                    "distance": 5, "mode": "parallel", "unit_qubits": 10, "unit_ticks": 10,
                    "deliveries": 4, "outputs_per_delivery": 1, "retry_cap": 3,
                    "p_acc": "9/10", "eps_cond": "1/10000", "eps_dist": "1/10000", "eps_cliff": "0",
                },
                {
                    "stage_id": "s2", "q_start": 0, "q_end": 80, "t_start": 28, "t_end": 48,
                    "distance": 5, "mode": "parallel", "unit_qubits": 20, "unit_ticks": 20,
                    "deliveries": 1, "outputs_per_delivery": 1, "retry_cap": 4,
                    "p_acc": "1/2", "eps_dist": "1/100000", "eps_cliff": "1/10000",
                    "n_inputs": 1, "clean_input_exact": True,
                },
            ],
            "edges": [
                {"src": "s1", "dst": "s2", "transport_ticks": 18, "eps_grow": "1/200000", "eps_buf": "1/50000", "retry_disjoint": False}
            ],
            "idle_boxes": [
                {"src": "s1", "dst": "s2", "q_start": 0, "q_end": 200, "t_start": 10, "t_end": 28},
            ],
        }
        with self.assertRaisesRegex(ValueError, "SHARED-BATCH-RETRY-FORBIDDEN"):
            verify_placed_factory_netlist(nl_shared, noise_model="IID-Dep", strict=True)

        # 3. BRIDGE-COUNT-UNDERCOUNT and BRIDGE-LATENCY-BELOW-CERT in composed-zones
        ft_br = {
            "engine": "composed-zones",
            "connectivity": "All-to-All",
            "zones": [
                {
                    "zone_id": "z_a",
                    "kind": "surface_peierls",
                    "n_blocks": 1,
                    "k_block": 1,
                    "distance": 3,
                    "buffer_rounds": 3,
                    "windows": [{"name": "a_mem", "kind": "surface_memory", "distance": 3, "rounds": 3, "count": 2}],
                },
                {
                    "zone_id": "z_b",
                    "kind": "surface_peierls",
                    "n_blocks": 1,
                    "k_block": 1,
                    "distance": 3,
                    "buffer_rounds": 3,
                    "windows": [{"name": "b_mem", "kind": "surface_memory", "distance": 3, "rounds": 3, "count": 2}],
                },
            ],
            "factories": [],
            "bridges": [
                {
                    "bridge_id": "br_ab",
                    "kind": "lattice_surgery_bus",
                    "source": "z_a",
                    "target": "z_b",
                    "distance": 3,
                    "b_rounds": 3,
                    "bridge_qubits": 18,
                    "latency_ticks": 18,
                    "count": 2,
                }
            ],
            "consumed_resources": {},
        }
        si_br = {"Q_peak": 100, "D_ticks": 36, "active_span_ticks": 36, "clock_unit": "physical_ticks", "distance": 3}
        na_br = {
            "qasm_width": 2,
            "cross_zone_window_count": 2,
            "per_block_audit": {
                "0": {"has_active_mem_gap": False, "has_multi_window_straddle": False, "max_mem_seg_ticks": 18, "window_count": 1},
                "1": {"has_active_mem_gap": False, "has_multi_window_straddle": False, "max_mem_seg_ticks": 18, "window_count": 1},
            },
            "window_block_spans": [
                {"id": "cx0", "kind": "surface_surgery", "blocks": [0, 1], "window_ticks": 18, "span_ticks": 18},
                {"id": "cx1", "kind": "surface_surgery", "blocks": [0, 1], "window_ticks": 18, "span_ticks": 18},
            ],
        }
        _err_b, _info_b = eval_composed_zones_ft_bound(
            ft_br, Fraction(1, 10000), "IID-Dep", si_br, True,
            strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_br,
        )

        ft_cnt_low = copy.deepcopy(ft_br)
        ft_cnt_low["bridges"][0]["count"] = 1
        with self.assertRaisesRegex(ValueError, "BRIDGE-COUNT-UNDERCOUNT"):
            eval_composed_zones_ft_bound(
                ft_cnt_low, Fraction(1, 10000), "IID-Dep", si_br, True,
                strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_br,
            )

        ft_lat_low = copy.deepcopy(ft_br)
        ft_lat_low["bridges"][0]["latency_ticks"] = 17
        with self.assertRaisesRegex(ValueError, "BRIDGE-LATENCY-BELOW-CERT"):
            eval_composed_zones_ft_bound(
                ft_lat_low, Fraction(1, 10000), "IID-Dep", si_br, True,
                strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_br,
            )

    def test_C158_q1_ls_additive_bayes_retry_and_compat(self) -> None:
        import copy
        from fractions import Fraction
        from ftqc.compat import extract_claim
        from ftqc_lang.placed_factory import verify_placed_factory_netlist

        t1_nl = {
            "resource": "ccz",
            "final_stage_id": "s2",
            "deliveries": 1,
            "outputs_per_delivery": 1,
            "stages": [
                {
                    "stage_id": "s1a", "q_start": 0, "q_end": 120, "t_start": 0, "t_end": 10,
                    "distance": 5, "mode": "parallel", "unit_qubits": 10, "unit_ticks": 10,
                    "deliveries": 4, "outputs_per_delivery": 1, "retry_cap": 3,
                    "p_acc": "9/10", "eps_cond": "1/10000", "eps_dist": "1/10000", "eps_cliff": "0",
                },
                {
                    "stage_id": "s1b", "q_start": 120, "q_end": 240, "t_start": 0, "t_end": 10,
                    "distance": 5, "mode": "parallel", "unit_qubits": 10, "unit_ticks": 10,
                    "deliveries": 4, "outputs_per_delivery": 1, "retry_cap": 3,
                    "p_acc": "9/10", "eps_cond": "1/10000", "eps_dist": "1/10000", "eps_cliff": "0",
                },
                {
                    "stage_id": "s2", "q_start": 0, "q_end": 80, "t_start": 28, "t_end": 48,
                    "distance": 5, "mode": "parallel", "unit_qubits": 20, "unit_ticks": 20,
                    "deliveries": 1, "outputs_per_delivery": 1, "retry_cap": 4,
                    "p_acc": "1/2", "eps_dist": "1/100000", "eps_cliff": "1/10000",
                    "n_inputs": 2, "clean_input_exact": True,
                },
            ],
            "edges": [
                {"src": "s1a", "dst": "s2", "transport_ticks": 18, "eps_grow": "1/200000", "eps_buf": "1/50000", "retry_disjoint": True},
                {"src": "s1b", "dst": "s2", "transport_ticks": 18, "eps_grow": "1/200000", "eps_buf": "1/50000", "retry_disjoint": True},
            ],
            "idle_boxes": [
                {"src": "s1a", "dst": "s2", "q_start": 0, "q_end": 200, "t_start": 10, "t_end": 28},
                {"src": "s1b", "dst": "s2", "q_start": 200, "q_end": 400, "t_start": 10, "t_end": 28},
            ],
        }
        res_ls = verify_placed_factory_netlist(t1_nl, noise_model="LS", strict=True)
        res_iid = verify_placed_factory_netlist(t1_nl, noise_model="IID-Dep", strict=True)

        self.assertEqual(Fraction(res_ls["output_error_exact"]), Fraction(157777, 222300000))
        self.assertEqual(Fraction(res_ls["per_stage"]["s2"]["p_acc_eff_exact"]), Fraction(19993, 40000))
        self.assertEqual(
            Fraction(res_ls["per_stage"]["s2"]["retry_exhaustion_exact"]),
            Fraction(160224117627442401, 2560000000000000000),
        )
        self.assertGreater(Fraction(res_ls["output_error_exact"]), Fraction(res_iid["output_error_exact"]))

        legacy_doc = {
            "schema": "ftqc_aft-factory-1",
            "result": {
                "stage1": {
                    "error_upper": "1/1000000",
                    "fac_barrier_ticks": 0,
                    "n_internal_barriers": 0,
                    "placed_internal_support": False,
                    "internal_support_certified": 2,
                },
                "stage2": {"error_upper": "1/1000000"},
            },
        }
        modern_doc = {
            "schema": "ftqc_aft-factory-1",
            "result": {
                "stage1": {"error_upper": "1/1000000"},
                "stage2": {"error_upper": "1/1000000"},
            },
        }
        self.assertEqual(extract_claim(legacy_doc), extract_claim(modern_doc))

        non_default_doc = copy.deepcopy(legacy_doc)
        non_default_doc["result"]["stage1"]["fac_barrier_ticks"] = 6
        self.assertNotEqual(extract_claim(non_default_doc), extract_claim(modern_doc))

    def test_C159_q3_dual_leaderboard_tracks(self) -> None:
        from fractions import Fraction
        import json
        from pathlib import Path
        import subprocess
        import sys
        import tempfile
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_lang.ir import compile_ftq_source

        judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        if not judge_py.is_file():
            self.skipTest("FTQC_Certificates/judge/ftqc_judge.py not present")

        src_serial = self._valid_surface_hybrid_source(active_ticks=1200, bridge_qubits=98, conn="All-to-All")
        src_pipe = self._valid_surface_hybrid_source(active_ticks=640, bridge_qubits=30000, conn="All-to-All")

        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            tracks_out = {}
            for tag, src in (("serial", src_serial), ("pipe", src_pipe)):
                _ir_t, sp_t = compile_ftq_source(src, qasm_override=SAMPLE_QASM_ADD2)
                res_t = algorithm_cert_result(sp_t)
                self.assertEqual(res_t["status"], "certified")
                sub_t = tp.joinpath(tag)
                sub_t.mkdir()
                prob_t = {
                    "schema": "ftqc_problem-2",
                    "algorithm": "HYB-Test-2",
                    "interface": "Track-II-S",
                    "calls": 1,
                    "hardware": "Clifford+T",
                    "connectivity": "All-to-All",
                    "noise_model": "IID-Dep",
                    "p": "1/20000",
                    "target_eps": "1/100",
                    "strict_less": True,
                    "latency_ticks": 1,
                    "problem_spec": sp_t["logical_checks"][0]["problem_spec"],
                }
                pf = sub_t.joinpath("problem.json")
                sf = sub_t.joinpath("spec.json")
                pf.write_text(json.dumps(prob_t), encoding="utf-8")
                sf.write_text(json.dumps(sp_t), encoding="utf-8")
                pr = subprocess.run(
                    [sys.executable, "-B", str(judge_py), "--problem", str(pf), "--spec", str(sf), "--explain-json"],
                    capture_output=True, text=True, timeout=180, check=True,
                )
                obj = json.loads(pr.stdout)
                self.assertEqual(obj["verdict"], "VALID", obj)
                tracks_out[tag] = obj["leaderboard_tracks"]

            d_pipe = Fraction(tracks_out["pipe"]["latency"]["primary_value"])
            d_ser = Fraction(tracks_out["serial"]["latency"]["primary_value"])
            v_pipe = Fraction(tracks_out["pipe"]["volume"]["primary_value"])
            v_ser = Fraction(tracks_out["serial"]["volume"]["primary_value"])
            self.assertLess(d_pipe, d_ser)
            self.assertGreater(v_pipe, v_ser)
            self.assertEqual(tracks_out["pipe"]["volume"]["primary_metric"], "V_QxD_per_call")
            self.assertEqual(tracks_out["pipe"]["latency"]["primary_metric"], "D_ticks_per_call")

    def test_C160_q4_hash_verified_cert_cache(self) -> None:
        from pathlib import Path
        import tempfile
        from ftqc_lang.cert_cache import (
            compute_cache_key,
            lookup_cache_entry,
            save_verified_cache,
            store_cache_entry,
            verify_and_load_cache,
        )

        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            cpath = tp.joinpath("cert_cache.json")
            mpath = tp.joinpath("cert_cache_manifest.json")
            key = compute_cache_key(
                problem_sha256="a" * 64,
                qasm_sha256="b" * 64,
                source_sha256="c" * 64,
                ir_sha256="d" * 64,
                provenance_digest="e" * 64,
                bundle_digest="f" * 64,
            )
            entries = verify_and_load_cache(cpath, mpath)
            self.assertEqual(entries, {})
            self.assertIsNone(lookup_cache_entry(entries, key))

            payload = {"verdict": "VALID", "eps_total_upper": "1/1000000", "Q_peak": 128}
            store_cache_entry(entries, key, payload)
            save_verified_cache(cpath, mpath, entries, bundle_digest="f" * 64)

            loaded = verify_and_load_cache(cpath, mpath, expected_bundle_digest="f" * 64)
            hit = lookup_cache_entry(loaded, key)
            self.assertIsNotNone(hit)
            self.assertEqual(hit["verdict"], "VALID")
            self.assertEqual(hit["eps_total_upper"], "1/1000000")

            key_other_prov = compute_cache_key(
                problem_sha256="a" * 64,
                qasm_sha256="b" * 64,
                source_sha256="c" * 64,
                ir_sha256="d" * 64,
                provenance_digest="0" * 64,
                bundle_digest="f" * 64,
            )
            self.assertNotEqual(key_other_prov, key)
            self.assertIsNone(lookup_cache_entry(loaded, key_other_prov))

            with self.assertRaisesRegex(ValueError, "MANIFEST-INTEGRITY-FAIL"):
                verify_and_load_cache(cpath, mpath, expected_bundle_digest="0" * 64)

            cpath.write_text(cpath.read_text(encoding="utf-8") + " ", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "MANIFEST-INTEGRITY-FAIL"):
                verify_and_load_cache(cpath, mpath, expected_bundle_digest="f" * 64)

            cpath.write_text("{broken", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "MANIFEST-INTEGRITY-FAIL"):
                verify_and_load_cache(cpath, mpath, expected_bundle_digest="f" * 64)

            import json
            from ftqc_lang.cert_cache import sha256_bytes, sha256_obj

            save_verified_cache(cpath, mpath, entries, bundle_digest="f" * 64)
            tamper_doc = json.loads(cpath.read_text(encoding="utf-8"))
            tamper_doc["entries"][key]["verdict"] = "INVALID"
            cpath.write_text(json.dumps(tamper_doc, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
            tamper_man = json.loads(mpath.read_text(encoding="utf-8"))
            tamper_man["cache_sha256"] = sha256_bytes(cpath.read_bytes())
            tamper_man["entries_sha256"] = sha256_obj(tamper_doc["entries"])
            mpath.write_text(json.dumps(tamper_man, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "record_sha256 tamper"):
                verify_and_load_cache(cpath, mpath, expected_bundle_digest="f" * 64)

            save_verified_cache(cpath, mpath, entries, bundle_digest="f" * 64)
            mpath.unlink()
            with self.assertRaisesRegex(ValueError, "MANIFEST-INTEGRITY-FAIL"):
                verify_and_load_cache(cpath, mpath, expected_bundle_digest="f" * 64)

    def test_C161_q5_uniform_s3_containment_three_zone_kinds(self) -> None:
        import copy
        from fractions import Fraction
        from pathlib import Path
        from ftqc.registry import registry_scope
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound

        reg_p = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "registry_manifest.json")
        if not reg_p.is_file():
            self.skipTest("FTQC_Certificates/registry/registry_manifest.json not present")

        cases = [
            ("percolation_cert", [{"registry_id": "perc_halved_pp52_static_t3_1e4_dep", "count": 4}], {}, Fraction(1, 10000), 52, 1, 7),
            (
                "cluster_cert",
                [{"registry_id": "bb108_static_x_w3", "count": 4}, {"registry_id": "bb108_static_z_w3", "count": 4}],
                {"decoder": {"algorithm": "equivariant_localized", "detector_range": 2}, "addressability": "transversal_block"},
                Fraction(1, 200000), 216, 1, 3,
            ),
            (
                "symplectic_cluster_cert",
                [{"registry_id": "sclust_five_qubit_5_1_3_2r_w2", "count": 4}],
                {"decoder": {"algorithm": "equivariant_localized", "detector_range": 2}},
                Fraction(1, 200000), 7, 66, 3,
            ),
        ]
        with registry_scope(reg_p):
            for zkind, terms, extra_z, pval, pb_z, wt_z, d_z in cases:
                bq = max(4 * pb_z if d_z >= 7 else 2 * pb_z, 34)
                ft_spec = {
                    "engine": "composed-zones",
                    "connectivity": "All-to-All",
                    "zones": [{"zone_id": "z0", "kind": zkind, "n_blocks": 1, "k_block": 1, "distance": d_z, "terms": terms, **extra_z}],
                    "factories": [],
                    "bridges": [
                        {
                            "bridge_id": "kb",
                            "kind": "placement_b_knill",
                            "source": "z0",
                            "target": "z0",
                            "distance": d_z,
                            "b_rounds": d_z,
                            "bridge_qubits": bq,
                            "latency_ticks": 6 * d_z,
                            "count": 2,
                        }
                    ],
                    "consumed_resources": {},
                }
                si = {"Q_peak": 3 * pb_z + bq, "D_ticks": wt_z * 2, "active_span_ticks": wt_z * 2, "clock_unit": "physical_ticks", "distance": d_z}
                na = {
                    "qasm_width": 1,
                    "per_block_audit": {"0": {"has_active_mem_gap": False, "has_multi_window_straddle": False, "max_mem_seg_ticks": wt_z, "window_count": 2}},
                    "barrier_intervals_detail": [{"id": "kb0", "blocks": [0], "t_start": 0, "t_end": 6 * d_z + 6, "b_rounds": d_z, "d": d_z, "ancilla_qubits": 2 * pb_z}],
                    "window_block_spans": [{"id": "w0", "kind": zkind, "blocks": [0], "window_ticks": wt_z, "span_ticks": wt_z}],
                }
                _err, info = eval_composed_zones_ft_bound(
                    ft_spec, pval, "IID-Dep", si, True,
                    strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na,
                )
                self.assertEqual(info["memory_containment_mode"], "knill_endpoint_closed", zkind)

                na_span = copy.deepcopy(na)
                na_span["per_block_audit"]["0"]["max_mem_seg_ticks"] = wt_z + 1
                with self.assertRaisesRegex(ValueError, "MEMORY-CONTAINMENT-GAP"):
                    eval_composed_zones_ft_bound(
                        ft_spec, pval, "IID-Dep", si, True,
                        strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_span,
                    )

                na_gap = copy.deepcopy(na)
                na_gap["per_block_audit"]["0"]["has_active_mem_gap"] = True
                with self.assertRaisesRegex(ValueError, "MEMORY-CONTAINMENT-GAP"):
                    eval_composed_zones_ft_bound(
                        ft_spec, pval, "IID-Dep", si, True,
                        strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_gap,
                    )

                na_act = copy.deepcopy(na)
                na_act["window_block_spans"] = [{"id": "w_big", "kind": zkind, "blocks": [0], "window_ticks": wt_z * 5, "span_ticks": wt_z * 5}]
                with self.assertRaisesRegex(ValueError, "MEMORY-CONTAINMENT-GAP"):
                    eval_composed_zones_ft_bound(
                        ft_spec, pval, "IID-Dep", si, True,
                        strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_act,
                    )


    def test_C162_rt1_binding_split_and_duplicate_json_keys(self) -> None:
        import copy
        from ftqc_compose.lowering_audit import audit_lowering
        from ftqc_lang.ir import compile_ftq_source, eval_ftq_to_ir

        src_base = self._valid_surface_hybrid_source(active_ticks=640, bridge_qubits=98, conn="All-to-All")
        src_split = src_base.replace(
            "ENTRY = entry(",
            'QASM = {**QASM, "extra_checks": [{"kind": "qasm3-arith", "name": "spoof", "qasm3": "OPENQASM 3.0; qubit[1] q;"}]}\nENTRY = entry(',
            1,
        )
        with self.assertRaisesRegex(ValueError, "ARITH-BINDING-SPLIT"):
            compile_ftq_source(src_split, qasm_override=SAMPLE_QASM_ADD2)

        ir_tb_ok, sp_ok = compile_ftq_source(
            self._valid_surface_hybrid_source(active_ticks=640, bridge_qubits=98, conn="All-to-All"),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        from ftqc_lang.trust_boundary import audit_ir_trust_boundary
        ir_tb_bad = copy.deepcopy(ir_tb_ok)
        ir_tb_bad["qasm"]["extra_checks"] = [{"kind": "qasm3-arith", "name": "spoof"}]
        with self.assertRaisesRegex(ValueError, "ARITH-BINDING-SPLIT"):
            audit_ir_trust_boundary(ir_tb_bad, strict=True)
        extra_chk = copy.deepcopy(sp_ok["logical_checks"][0])
        extra_chk["qasm3"] = extra_chk["qasm3"] + "\n// extra"
        sp_ok["logical_checks"].append(extra_chk)
        l_dummy = [{"kind": "qasm3-arith", "name": "ok", "valid": True, "counts": {"t_ops": 0, "ccx_ops": 0, "ccz_ops": 0, "and_ops": 0}}]
        with self.assertRaisesRegex(ValueError, "ARITH-BINDING-SPLIT"):
            audit_lowering(
                sp_ok,
                l_dummy,
                {"Q_peak": 1000, "D_ticks": 640, "active_span_ticks": 640},
                {"factories": {}, "zones": [{"kind": "surface_peierls", "zone_id": "surf_data"}], "blocks": [{"zone_id": "surf_data"}]},
            )

        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            tp.joinpath("dup.json").write_text('{"algorithm": "A", "algorithm": "B"}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "DUPLICATE-JSON-KEY"):
                eval_ftq_to_ir(
                    src_base.replace('"problem.json"', '"dup.json"', 1),
                    entry_dir=tp,
                    qasm_override=SAMPLE_QASM_ADD2,
                )

            judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
            if judge_py.is_file():
                import importlib.util

                jspec = importlib.util.spec_from_file_location("_test_judge_dup_key", str(judge_py))
                jmod = importlib.util.module_from_spec(jspec)
                assert jspec.loader is not None
                jspec.loader.exec_module(jmod)
                with self.assertRaisesRegex(ValueError, "DUPLICATE-JSON-KEY"):
                    jmod.load_strict_json(tp.joinpath("dup.json"))

    def test_C163_rt2_rt6_receipt_forgery_and_exhibition_escalation(self) -> None:
        from ftqc_aft.aft_factories import certify_aft_factory
        from ftqc_borrowed_id.borrowed_id import get_sgj_catalog_factory
        from ftqc_borrowed_id.surface_compile import certify_surface_borrowed_id_factory
        from ftqc_lang.receipt_contracts import verify_receipt_contract
        from ftqc_lang.units import NOISE_RATE_KEYS
        import hashlib as _hl

        cat12 = get_sgj_catalog_factory("sgj_12_3_2_cs2_ccz")
        aft_spec = {
            "physical_p": "1/100000",
            "noise_model": "IID-Dep",
            "noise_rates": {k: "1/100000" for k in NOISE_RATE_KEYS},
            "code_family": "surface_lop",
            "scheme": "aft-15-to-1",
            "d_fac": 5,
            "r_se": 1,
            "batch_correlated": True,
        }
        rec_t = certify_aft_factory(aft_spec)
        spec_sha = _hl.sha256(canonical_json(aft_spec).encode("utf-8")).hexdigest()
        rec_ccz = certify_surface_borrowed_id_factory({
            "k": cat12.k,
            "r": cat12.r,
            "l": cat12.l,
            "columns": list(cat12.columns),
            "coeffs": list(cat12.coeffs),
            "physical_p": "1/100000",
            "noise": "depolarizing",
            "d0": 3,
            "d_fac": 5,
            "r_inj": 1,
        })
        self.assertEqual(rec_ccz.get("magic_kind"), "ccz")

        rec_no_q = {k: v for k, v in rec_t.items() if k not in ("result", "claim", "diagnostics")}
        rec_no_q["result"] = {"status": "proved", "outputs_per_delivery": 1}
        base_rates = {k: Fraction(1, 100000) for k in NOISE_RATE_KEYS}
        bad_ref = {
            "_ftql_kind": "receipt_ref",
            "schema": str(rec_t.get("schema", "")),
            "sha256": _hl.sha256(canonical_json(rec_no_q).encode("utf-8")).hexdigest(),
            "spec_sha256": spec_sha,
            "role": "factory",
            "op": "t",
            "params": {"qubits": 1, "ticks": 1},
            "receipt": rec_no_q,
            "spec": aft_spec,
        }
        with self.assertRaisesRegex(ValueError, "RECEIPT-"):
            verify_receipt_contract(
                bad_ref,
                expected_role="factory",
                problem_p=Fraction(1, 100000),
                problem_noise_model="IID-Dep",
                problem_noise_rates=base_rates,
                problem_connectivity="All-to-All",
            )

        good_ref = {
            "_ftql_kind": "receipt_ref",
            "schema": str(rec_t.get("schema", "")),
            "sha256": _hl.sha256(canonical_json(rec_t).encode("utf-8")).hexdigest(),
            "spec_sha256": spec_sha,
            "role": "factory",
            "op": "t",
            "params": {"qubits": 1, "ticks": 1},
            "exhibition": True,
            "receipt": rec_t,
            "spec": aft_spec,
        }
        ok = verify_receipt_contract(
            good_ref,
            expected_role="factory",
            problem_p=Fraction(1, 100000),
            problem_noise_model="IID-Dep",
            problem_noise_rates=base_rates,
            problem_connectivity="All-to-All",
            exhibition=False,
        )
        self.assertGreater(int(ok["qubits"]), 1)
        self.assertEqual(ok["magic_kind"], "t")

    def test_C164_rt3_transversal_block_and_bridge_accounting(self) -> None:
        from ftqc.registry import registry_scope
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound

        reg_p = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "registry_manifest.json")
        if not reg_p.is_file():
            self.skipTest("FTQC_Certificates/registry/registry_manifest.json not present")

        with registry_scope(reg_p):
            ft_tb = {
                "engine": "composed-zones",
                "connectivity": "All-to-All",
                "zones": [
                    {
                        "zone_id": "z_tb",
                        "kind": "cluster_cert",
                        "n_blocks": 1,
                        "k_block": 2,
                        "distance": 3,
                        "addressability": "transversal_block",
                        "decoder": {"algorithm": "equivariant_localized", "detector_range": 2},
                        "terms": [{"registry_id": "bb108_static_x_w3", "count": 4}, {"registry_id": "bb108_static_z_w3", "count": 4}],
                    }
                ],
                "factories": [],
                "bridges": [
                    {
                        "bridge_id": "kb",
                        "kind": "placement_b_knill",
                        "source": "z_tb",
                        "target": "z_tb",
                        "distance": 3,
                        "b_rounds": 3,
                        "bridge_qubits": 432,
                        "latency_ticks": 18,
                        "count": 2,
                    }
                ],
                "consumed_resources": {},
            }
            si_tb = {"Q_peak": 1200, "D_ticks": 2, "active_span_ticks": 2, "clock_unit": "physical_ticks", "distance": 3}
            na_tb = {
                "qasm_width": 2,
                "per_block_audit": {"0": {"has_active_mem_gap": False, "has_multi_window_straddle": False, "max_mem_seg_ticks": 1, "window_count": 2}},
                "barrier_intervals_detail": [{"id": "kb0", "blocks": [0], "t_start": 0, "t_end": 24, "b_rounds": 3, "d": 3, "ancilla_qubits": 432}],
                "window_block_spans": [{"id": "w0", "kind": "cluster_cert", "blocks": [0], "window_ticks": 1, "span_ticks": 1, "count": 2}],
                "nonpauli_op_wires": [("cx", (0, 1))],
            }
            with self.assertRaisesRegex(ValueError, "NON-TRANSVERSAL-BLOCK-OP"):
                eval_composed_zones_ft_bound(
                    ft_tb, Fraction(1, 200000), "IID-Dep", si_tb, True,
                    strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_tb,
                )

            ft_zero_br = {
                "engine": "composed-zones",
                "connectivity": "All-to-All",
                "zones": [
                    {
                        "zone_id": "z_a",
                        "kind": "surface_peierls",
                        "n_blocks": 1,
                        "k_block": 1,
                        "distance": 5,
                        "windows": [{"kind": "surface_memory", "distance": 5, "rounds": 5, "count": 4, "sector": "XZ"}],
                    },
                    {
                        "zone_id": "z_b",
                        "kind": "surface_peierls",
                        "n_blocks": 1,
                        "k_block": 1,
                        "distance": 5,
                        "windows": [{"kind": "surface_memory", "distance": 5, "rounds": 5, "count": 4, "sector": "XZ"}],
                    },
                ],
                "factories": [],
                "bridges": [
                    {
                        "bridge_id": "br_ab",
                        "kind": "lattice_surgery_bus",
                        "source": "z_a",
                        "target": "z_b",
                        "distance": 5,
                        "b_rounds": 5,
                        "bridge_qubits": 200,
                        "latency_ticks": 30,
                        "count": 1,
                    }
                ],
                "consumed_resources": {},
            }
            na_zero_br = {
                "qasm_width": 2,
                "per_block_audit": {
                    "0": {"has_active_mem_gap": False, "has_multi_window_straddle": False, "max_mem_seg_ticks": 1, "window_count": 1},
                    "1": {"has_active_mem_gap": False, "has_multi_window_straddle": False, "max_mem_seg_ticks": 1, "window_count": 1},
                },
                "barrier_intervals_detail": [],
                "window_block_spans": [{"id": "w_cross", "kind": "surface_peierls", "blocks": [0, 1], "window_ticks": 1, "span_ticks": 1, "count": 2}],
            }
            with self.assertRaisesRegex(ValueError, "BRIDGE-COUNT-UNDERCOUNT"):
                eval_composed_zones_ft_bound(
                    ft_zero_br, Fraction(1, 20000), "IID-Dep",
                    {"Q_peak": 400, "D_ticks": 1, "active_span_ticks": 1, "clock_unit": "physical_ticks", "distance": 5},
                    True,
                    strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_zero_br,
                )

    def test_C165_rt4_rt5_pilot_b_word_cap_and_dag_boundary(self) -> None:
        from ftqc_lang.ast_sandbox import MAX_ALLOC_WORDS, eval_ftq_source

        self.assertEqual(MAX_ALLOC_WORDS, 2_000_000)
        d_orig = sys.get_int_max_str_digits()
        sys.set_int_max_str_digits(4300)
        try:
            self.assertEqual(sys.get_int_max_str_digits(), 4300)

            env_big = eval_ftq_source("ENTRY = 1 << 95443", return_env=True)
            self.assertEqual(env_big["ENTRY"].bit_length(), 95444)

            with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
                eval_ftq_source("ENTRY = 1 << 100", max_int_bits=64, return_env=True)

            with self.assertRaisesRegex(ValueError, "scalar word allocation limit"):
                eval_ftq_source("y = 1 << 65536\nxs = list(range(y, y + 50000))\nENTRY = len(xs)", return_env=True)

            with self.assertRaisesRegex(ValueError, "max_arith_gas"):
                eval_ftq_source("x = 3\nfor i in range(40):\n    x = x * x\nENTRY = x", return_env=True)

            with self.assertRaisesRegex(ValueError, "host boundary traversal exceeded node budget"):
                eval_ftq_source("x = [1, 2]\nfor i in range(30):\n    x = [x, x]\nENTRY = x", return_env=True)

            with self.assertRaisesRegex(ValueError, "FTQL-ASSERT-FAILED"):
                eval_ftq_source("x = [1, 2]\nfor i in range(25):\n    x = [x, x]\nassert False, x", return_env=True)

            with self.assertRaisesRegex(ValueError, "FTQL-ASSERT-FAILED"):
                eval_ftq_source('assert False, "bad".upper', return_env=True)

            env_rat = eval_ftq_source("ENTRY = str(rat((1 << 16000) + 1, 3))", return_env=True)
            s_rat = env_rat["ENTRY"]
            self.assertIsInstance(s_rat, str)
            self.assertGreater(len(s_rat), 4300)
            self.assertEqual(sys.get_int_max_str_digits(), 4300)
        finally:
            sys.set_int_max_str_digits(d_orig)

    def test_C166_rt7_magic_family_binding(self) -> None:
        from ftqc_borrowed_id.borrowed_id import get_sgj_catalog_factory
        from ftqc_borrowed_id.surface_compile import certify_surface_borrowed_id_factory, certify_surface_sgj_factory
        from ftqc_compose.lowering_audit import audit_lowering

        cat12 = get_sgj_catalog_factory("sgj_12_3_2_cs2_ccz")
        rec_t = certify_surface_sgj_factory({
            "scheme": "surface-sgj11-t",
            "physical_p": "1/100000",
            "noise": "depolarizing",
            "d0": 3,
            "d_fac": 5,
            "r_inj": 1,
        })
        self.assertIn(rec_t.get("scheme"), ("surface-sgj11-t", "t"))

        rec_ccz = certify_surface_borrowed_id_factory({
            "k": cat12.k,
            "r": cat12.r,
            "l": cat12.l,
            "columns": list(cat12.columns),
            "coeffs": list(cat12.coeffs),
            "physical_p": "1/100000",
            "noise": "depolarizing",
            "d0": 3,
            "d_fac": 5,
            "r_inj": 1,
        })
        self.assertEqual(rec_ccz.get("magic_kind"), "ccz")

        _ir_ok, sp_bad = compile_ftq_source(
            self._valid_surface_hybrid_source(active_ticks=640, bridge_qubits=98, conn="All-to-All"),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        l_dummy_m = [{"kind": "qasm3-arith", "name": "ok", "valid": True, "counts": {"t_ops": 8, "ccx_ops": 0, "ccz_ops": 0, "and_ops": 0}}]
        with self.assertRaisesRegex(ValueError, "MAGIC-TYPE-MISMATCH"):
            audit_lowering(
                sp_bad,
                l_dummy_m,
                {"Q_peak": 1000, "D_ticks": 640, "active_span_ticks": 640},
                {"factories": {"t": {"kind": "aft_factory", "scheme": "aft-two-stage-ccz", "magic_kind": "ccz"}}},
            )

    def test_C167_rt8_certified_distance_floor(self) -> None:
        from ftqc.registry import registry_scope, verify_registry_percolation_term
        from ftqc_lang.composed_zones import eval_composed_zones_ft_bound
        from ftqc_lang.stdlib.zones import bb_memory_zone, pp104_memory_zone

        reg_p = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "registry_manifest.json")
        if not reg_p.is_file():
            self.skipTest("FTQC_Certificates/registry/registry_manifest.json not present")

        z_pp = pp104_memory_zone(distance=10)
        self.assertEqual(z_pp.get("distance"), 10)
        z_bb = bb_memory_zone(distance=7)
        self.assertEqual(z_bb.get("distance"), 7)

        with registry_scope(reg_p):
            info = verify_registry_percolation_term(
                {"registry_id": "perc_halved_pp52_static_t3_1e4_dep", "count": 4},
                physical_p=Fraction(1, 10000),
                noise_model="IID-Dep",
            )
            self.assertEqual(int(info.get("d_eff", 0)), 7)

            ft_under_d = {
                "engine": "composed-zones",
                "connectivity": "All-to-All",
                "zones": [
                    {
                        "zone_id": "z0",
                        "kind": "percolation_cert",
                        "n_blocks": 1,
                        "k_block": 1,
                        "distance": 3,
                        "terms": [{"registry_id": "perc_halved_pp52_static_t3_1e4_dep", "count": 4}],
                    }
                ],
                "factories": [],
                "bridges": [
                    {
                        "bridge_id": "kb",
                        "kind": "placement_b_knill",
                        "source": "z0",
                        "target": "z0",
                        "distance": 7,
                        "b_rounds": 7,
                        "bridge_qubits": 208,
                        "latency_ticks": 42,
                        "count": 2,
                    }
                ],
                "consumed_resources": {},
            }
            si_d = {"Q_peak": 364, "D_ticks": 2, "active_span_ticks": 2, "clock_unit": "physical_ticks", "distance": 7}
            na_d = {
                "qasm_width": 1,
                "per_block_audit": {"0": {"has_active_mem_gap": False, "has_multi_window_straddle": False, "max_mem_seg_ticks": 1, "window_count": 2}},
                "barrier_intervals_detail": [{"id": "kb0", "blocks": [0], "t_start": 0, "t_end": 48, "b_rounds": 7, "d": 7, "ancilla_qubits": 104}],
                "window_block_spans": [{"id": "w0", "kind": "percolation_cert", "blocks": [0], "window_ticks": 1, "span_ticks": 1}],
            }
            with self.assertRaisesRegex(ValueError, "ZONE-DISTANCE-UNDERSTATED"):
                eval_composed_zones_ft_bound(
                    ft_under_d, Fraction(1, 10000), "IID-Dep", si_d, True,
                    strict=True, strict_v4=True, raw_schedule={"clock_unit": "physical_ticks"}, netlist_audit=na_d,
                )

    def test_C168_spec_discrepancies_1_to_7(self) -> None:
        from ftqc_lang.ast_sandbox import eval_ftq_source
        from ftqc_lang.oracle_queries import OracleQuerySession
        from ftqc_lang.units import Qubits, Rat, Ticks

        self.assertEqual(str(Rat(1, 3)), "1/3")
        with self.assertRaisesRegex(ValueError, "INVALID-OP"):
            eval_ftq_source("ENTRY = rat(1, 2) % 1", return_env=True)
        with self.assertRaisesRegex(ValueError, "SANDBOX-LIMIT"):
            eval_ftq_source("ENTRY = 100000000000000000000", max_int_bits=32, return_env=True)

        t_ok = Ticks(10) * 2
        self.assertEqual(t_ok.count, 20)
        self.assertEqual(eval_ftq_source("ENTRY = floor_div(10, 3)", return_env=True)["ENTRY"], 3)
        self.assertEqual((Qubits(10) + Qubits(3)).count, 13)

        sess = OracleQuerySession(max_calls=2)
        with tempfile.TemporaryDirectory() as td:
            tp = Path(td)
            tp.joinpath("dup_prob.json").write_text('{"p": "1/10000", "p": "1/20000"}', encoding="utf-8")
            sess_dir = OracleQuerySession(entry_dir=tp, max_calls=2)
            with self.assertRaisesRegex(ValueError, "DUPLICATE-JSON-KEY"):
                sess_dir.problem_meta("dup_prob.json")
        self.assertEqual(sess.cover_count(10, 4), 3)

    def test_C169_spec_discrepancy_8_stored_receipt_claim_consistency(self) -> None:
        import copy
        import importlib.util

        judge_py = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "judge", "ftqc_judge.py")
        if not judge_py.is_file():
            self.skipTest("FTQC_Certificates/judge/ftqc_judge.py not present")
        jspec = importlib.util.spec_from_file_location("_test_judge_c169", str(judge_py))
        jmod = importlib.util.module_from_spec(jspec)
        assert jspec.loader is not None
        jspec.loader.exec_module(jmod)

        _ir, sp = compile_ftq_source(
            self._valid_surface_hybrid_source(active_ticks=640, bridge_qubits=98, conn="All-to-All"),
            qasm_override=SAMPLE_QASM_ADD2,
        )
        prob = {
            "schema": "ftqc_problem-2",
            "algorithm": "HYB-Test-2",
            "interface": "Track-II-S",
            "calls": 1,
            "hardware": "Clifford+T",
            "connectivity": "All-to-All",
            "noise_model": "IID-Dep",
            "p": "1/20000",
            "target_eps": "1/100",
            "strict_less": True,
            "latency_ticks": 1,
            "problem_spec": sp["logical_checks"][0]["problem_spec"],
        }
        from ftqc.registry import registry_scope
        from ftqc_compose.__main__ import receipt as compose_receipt

        reg_man = Path(__file__).resolve().parents[3].joinpath("FTQC_Certificates", "registry", "registry_manifest.json")
        with registry_scope(reg_man if reg_man.is_file() else None):
            rec = copy.deepcopy(compose_receipt(sp))
        rec["result"]["D_ticks"] = int(rec["result"]["D_ticks"]) + 777
        with self.assertRaisesRegex(ValueError, "stored receipt result diverges from sealed claim"):
            jmod.judge_submission(prob, sp, rec, registry_manifest=reg_man if reg_man.is_file() else None)

    def test_C170_rt9_cache_key_mode_and_registry_isolation(self) -> None:
        from ftqc_lang.cert_cache import compute_cache_key

        base_kw = dict(
            problem_sha256="a" * 64,
            qasm_sha256="b" * 64,
            source_sha256="c" * 64,
            ir_sha256="d" * 64,
            provenance_digest="e" * 64,
            bundle_digest="f" * 64,
        )
        k0 = compute_cache_key(**base_kw)
        k_l2 = compute_cache_key(**base_kw, legacy_v2=True)
        k_sc = compute_cache_key(**base_kw, strict_clean=True)
        k_r1 = compute_cache_key(**base_kw, registry_sha256="1" * 64)
        k_r2 = compute_cache_key(**base_kw, registry_sha256="2" * 64)
        self.assertEqual(len({k0, k_l2, k_sc, k_r1, k_r2}), 5)


if __name__ == "__main__":
    unittest.main()
