"""Fast standalone acceptance battery for ftqc_priced_cards (~5 s)."""
from __future__ import annotations

import os
import random
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

from decimal import Decimal
from ftqc_priced_cards.gross_card_builder import _symplectic_logical_pairs, build_gross_circuit
from ftqc_priced_cards.lppm_lifter import (
    count_factory_primitives,
    lift_schedule,
    prepend_l0_stage,
    wire_miniature_factories,
)
from ftqc_priced_cards.miniature_builders import MINIATURE_IDS, build_miniature_compute_and_dag
from ftqc_priced_cards.surface_card_builder import (
    build_surface_inj,
    build_surface_mem_or_io,
    build_surface_ppm_in,
    build_surface_ppm_in_dual,
    build_surface_ppm_x,
)
from lppm_reference.sim import Sim, fidelity_up_to_phase


def _check_circuit_ticks_and_grid(txt: str, *, check_manhattan: bool = True) -> None:
    coords = {}
    zone = None
    in_tick_qubits: set[int] = set()
    for ln in txt.splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        m = re.fullmatch(r"QUBIT_COORDS\(\s*(-?[0-9]+)\s*,\s*(-?[0-9]+)\s*\)\s+([0-9]+)", s)
        if m:
            coords[int(m.group(3))] = (int(m.group(1)), int(m.group(2)))
            continue
        if s in ("ZONE_ENCODE", "ZONE_BODY", "ZONE_READOUT"):
            zone = s
            in_tick_qubits.clear()
            continue
        if s in ("INSTANCE_START", "INSTANCE_END"):
            continue
        if s == "TICK":
            in_tick_qubits.clear()
            continue
        if s.startswith(("DETECTOR", "OBSERVABLE_INCLUDE")):
            continue
        toks = s.split()
        op, qargs = toks[0], [int(x) for x in toks[1:]]
        if zone == "ZONE_BODY":
            for q in qargs:
                assert q not in in_tick_qubits, f"Tick collision on qubit {q}: {s}"
                in_tick_qubits.add(q)
            if check_manhattan and op in ("CX", "CZ"):
                for i in range(0, len(qargs), 2):
                    a, b = qargs[i], qargs[i + 1]
                    xa, ya = coords[a]
                    xb, yb = coords[b]
                    assert abs(xa - xb) + abs(ya - yb) == 1, f"Manhattan != 1 for {a}-{b} in {s}"


def main() -> int:
    t0 = time.monotonic()

    # 1. Surface code circuit invariants across d = 3, 5, 7
    for d in (3, 5, 7):
        for basis in ("Z", "X"):
            _check_circuit_ticks_and_grid(build_surface_mem_or_io(d, basis))
            _check_circuit_ticks_and_grid(build_surface_mem_or_io(d, basis, is_io=True))
            _check_circuit_ticks_and_grid(build_surface_ppm_in(d, basis))
            _check_circuit_ticks_and_grid(build_surface_ppm_in_dual(d, basis))
            _check_circuit_ticks_and_grid(build_surface_ppm_x(d, basis))
            _check_circuit_ticks_and_grid(build_surface_ppm_x(d, basis, dual_witness=True))
            inj_txt, ps = build_surface_inj(d, basis)
            _check_circuit_ticks_and_grid(inj_txt)
            assert len(ps) > 0
    print("PASS surface_card_builder (d=3,5,7 Manhattan-1 & collision-free)")

    for d, b in ((5, 3), (7, 5)):
        for complement in (False, True):
            circuit = build_surface_ppm_x(d, "Z", d_b=b, projective_interface=True,
                                          dual_witness=complement, encode_complement=complement)
            _check_circuit_ticks_and_grid(circuit)
            instance = circuit.split("INSTANCE_START")[1].split("INSTANCE_END")[0]
            assert instance.count("TICK") == 6*d + 1
            assert instance.strip().startswith("RX ")
            assert instance.strip().splitlines()[-2].startswith("MX ")
    print("PASS mixed-distance interface routing and duration")

    # 2. Gross [[144,12,12]] code invariants (seq & interleaved)
    hx, hz, px, pz = _symplectic_logical_pairs()
    assert len(hx) == 72 and len(hz) == 72 and len(px) == 12 and len(pz) == 12
    for sched in ("interleaved", "seq"):
        for basis in ("Z", "X"):
            _check_circuit_ticks_and_grid(build_gross_circuit(basis=basis, schedule=sched, is_io=True), check_manhattan=False)
    print("PASS gross_card_builder ([[144,12,12]] seq & interleaved)")

    # 3. Miniature schedules m01..m08 + lppm_lifter check
    fake_card = {
        "card_digest": "0" * 64,
        "primitives": {
            "MEM": {"footprint_qubits": 17, "duration_ticks": 18, "certified_error": {"measured_upper": "0.0001"}},
            "IO": {"footprint_qubits": 17, "duration_ticks": 6, "certified_error": {"measured_upper": "0.0001"}},
            "PPM_IN": {"footprint_qubits": 35, "duration_ticks": 19, "certified_error": {"measured_upper": "0.0001"}},
            "PPM_X": {"footprint_qubits": 53, "duration_ticks": 19, "certified_error": {"measured_upper": "0.0001"}},
            "INJ": {"footprint_qubits": 17, "duration_ticks": 12, "certified_error": {"measured_upper": "0.001"}},
        },
    }
    fake_card["primitives"] = [dict(v, primitive=k) for k, v in fake_card["primitives"].items()]
    contract = {"reaction_latency_ticks": 10}
    for bid in MINIATURE_IDS:
        comp, dag = build_miniature_compute_and_dag(bid)
        assert comp["T_comp"] >= 1
        cw, dw = wire_miniature_factories(comp)
        comp_l, dag_l = lift_schedule(cw, dw, fake_card, contract, board="measured")
        assert len(comp_l["physical"]["blocks"]) >= 8
        assert len(comp_l["physical"]["cycle_start_tick"]) == len(comp_l["cycles"])
        if dw.get("batches"):
            assert any(f["id"].startswith("L0_") or f["id"] == "T1_8T_1CCZ_d2" for f in dag_l["factories"])
            # Test explicit L0 prepending when INJ > 0.0015
            hi_card = dict(fake_card)
            hi_card["primitives"] = [
                (dict(p, certified_error={"measured_upper": "0.012"}) if p["primitive"] == "INJ" else p)
                for p in fake_card["primitives"]
            ]
            comp_h, dag_h = lift_schedule(cw, dw, hi_card, contract, board="measured")
            assert any(f["id"] == "L0_T1_15T_1T_d3" for f in dag_h["factories"])
            assert Decimal(dag_h["p_raw"]) == Decimal("0.012")
            dag_idemp = prepend_l0_stage(dag_h)
            assert len(dag_idemp["batches"]) == len(dag_h["batches"])
    # A QROM lift with unequal factory and compute windows preserves both input branches.
    cpu = dict(fake_card, card_id="cpu", family="surface", block={"k": 1}, contract="free")
    fac = dict(cpu, card_id="fac", card_digest="1" * 64)
    fac["primitives"] = [dict(p, duration_ticks=9, footprint_qubits=9) for p in cpu["primitives"]]
    f2c = {
        "card_id": "f2c", "card_digest": "2" * 64, "contract": "free",
        "schema_version": "uhr-ftqc-interface-v1",
        "parties": {"A": {"card_digest": fac["card_digest"]}, "B": {"card_digest": cpu["card_digest"]}},
        "primitives": [{"primitive": "PPM_X", "duration_ticks": 23}],
    }
    qrom, _ = build_miniature_compute_and_dag("m01_qrom_16x4")
    qrom, qrom_dag = wire_miniature_factories(qrom)
    qrom_h, dag_h = lift_schedule(
        qrom, qrom_dag, cpu, dict(contract, contract_name="free"),
        board="measured", factory_card=fac, interface_card=f2c,
    )
    phys = qrom_h["physical"]
    assert phys["schema"] == "uhr-ftqc-physical-v2"
    assert set(phys["cards"]) == {"cpu", "fac", "f2c"}
    assert "p_raw" not in dag_h
    assert all(f["card"] == "fac" for f in dag_h["factories"])
    moves = 0
    for cyc in qrom_h["cycles"]:
        ppms = phys["ppm_ops"].get(str(cyc["t"]), [])
        allocs = cyc.get("alloc", [])
        sources = {q for op in allocs if op["op"] == "MAGIC_IN" for q in op["qubits"]}
        for q in sources:
            assert phys["blocks"][phys["qubit_to_block"][q]["block"]]["card"] == "fac"
        for op, meta in zip(cyc.get("ppms", []), ppms):
            if meta.get("via") == "f2c":
                moves += 1
                assert len(op["pauli"]) == 2 and set(op["pauli"].values()) == {"Z"}
                assert len(sources.intersection(op["pauli"])) == 1
    assert moves == sum(
        len(op["qubits"]) for cyc in qrom["cycles"] for op in cyc.get("alloc", [])
        if op["op"] == "MAGIC_IN"
    ) > 0
    qrom_io = qrom["io_qubits"]["X"] + qrom["io_qubits"]["Y"]
    src = {1: 2 ** -0.5, 7: 1j * 2 ** -0.5}
    ordinary, mixed = Sim(random.Random(17)), Sim(random.Random(23))
    ordinary.set_io_state(qrom_io, src)
    mixed.set_io_state(qrom_io, src)
    ordinary.run(qrom)
    mixed.run(qrom_h)
    assert fidelity_up_to_phase(ordinary.io_state(qrom_io), mixed.io_state(qrom_io)) > 1 - 1e-12

    # Check transitive downstream-cone disjointness when packing m_F=2 L0 factory (T1_14T_2T_d2)
    import gzip, json
    from ftqc_priced_cards.lppm_lifter import _find_factory_file
    l0_2 = json.loads(gzip.decompress(_find_factory_file("T1_14T_2T_d2.json.gz").read_bytes()))
    # Build synthetic 3-tier DAG where mid_0 & mid_1 both feed top_0 (must NOT share L0 batch),
    # while mid_2 feeds top_1 (CAN share L0 batch with mid_0).
    toy_mid = {
        "id": "mid_fac",
        "inputs": [{"source": "RAW_T", "state_type": "T", "width": 1, "count": 1, "port": 0}],
        "outputs": {"m_F": 1},
        "schedule": {"T_run": 5, "cycles": [{"t": 1, "alloc": [{"op": "RAW_T", "q": "q0", "input_port": 0, "input_idx": 0}]}]},
    }
    toy_top = {
        "id": "top_fac",
        "inputs": [{"source": "mid_fac", "state_type": "T", "width": 1, "count": 2, "port": 0}],
        "outputs": {"m_F": 1},
        "schedule": {"T_run": 5, "cycles": [{"t": 1, "alloc": [
            {"op": "MAGIC_IN", "q": "a0", "input_port": 0, "input_idx": 0},
            {"op": "MAGIC_IN", "q": "a1", "input_port": 0, "input_idx": 1},
        ]}]},
    }
    toy_dag = {
        "factories": [toy_mid, toy_top],
        "batches": [
            {"batch_id": "mid_0", "factory_id": "mid_fac", "t_done": 10},
            {"batch_id": "mid_1", "factory_id": "mid_fac", "t_done": 10},
            {"batch_id": "mid_2", "factory_id": "mid_fac", "t_done": 10},
            {"batch_id": "top_0", "factory_id": "top_fac", "t_done": 20},
            {"batch_id": "top_1", "factory_id": "top_fac", "t_done": 20},
        ],
        "inter_stage_links": [
            {"from_batch": "mid_0", "from_state_idx": 0, "to_batch": "top_0", "to_input_port": 0, "to_input_idx": 0},
            {"from_batch": "mid_1", "from_state_idx": 0, "to_batch": "top_0", "to_input_port": 0, "to_input_idx": 1},
            {"from_batch": "mid_2", "from_state_idx": 0, "to_batch": "top_1", "to_input_port": 0, "to_input_idx": 0},
        ],
    }
    toy_out = prepend_l0_stage(toy_dag, l0_factory=l0_2)
    l0_to_mids: dict[str, set[str]] = {}
    for lnk in toy_out["inter_stage_links"]:
        if lnk["from_batch"].startswith("L0_T1_14T_"):
            l0_to_mids.setdefault(lnk["from_batch"], set()).add(lnk["to_batch"])
    assert len(l0_to_mids) == 2, l0_to_mids
    assert all(not ({"mid_0", "mid_1"} <= mids) for mids in l0_to_mids.values()), l0_to_mids
    # Check Sim on a compact 3-qubit Toffoli gadget (< 1 MB RAM)
    from lppm_reference.prog import P, Prog
    rng = random.Random(7)
    for a_v, b_v, c_v in ((1, 1, 0), (1, 0, 1), (0, 1, 0)):
        pg = Prog({"X": ["x", "y", "z"]}, prefix="_t")
        pg.toffoli_into(pg.io["z"], P(pg.io["x"]), P(pg.io["y"]))
        cmp_g = pg.finish("tof_test", "tof_test")
        sim = Sim(rng)
        sim.set_io_state(["x", "y", "z"], {a_v | (b_v << 1) | (c_v << 2): 1.0})
        sim.run(cmp_g)
        st = sim.io_state(["x", "y", "z"])
        assert len(st) == 1
        assert next(iter(st)) == (a_v | (b_v << 1) | ((c_v ^ (a_v & b_v)) << 2))
    print(f"PASS miniature_builders + lppm_lifter ({time.monotonic() - t0:.2f}s)")
    print("ftqc_priced_cards selftest: ALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
