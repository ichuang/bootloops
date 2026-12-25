"""Fast standalone acceptance battery for ftqc_priced_cards (~5 s)."""
from __future__ import annotations

import argparse
import random
import re
import sys
import tempfile
import time
from pathlib import Path
from unittest import TestCase

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[1]
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

from decimal import Decimal
from ftqc_cards.priced.gross_card_builder import _symplectic_logical_pairs, build_gross_circuit
from ftqc_cards.priced.lppm_lifter import (
    count_factory_primitives,
    lift_schedule,
    prepend_l0_stage,
    wire_miniature_factories,
)
from ftqc_cards.priced.miniature_builders import MINIATURE_IDS, build_miniature_compute_and_dag
from ftqc_cards.priced.surface_card_builder import (
    build_surface_inj,
    build_surface_mem_or_io,
    build_surface_ppm_in,
    build_surface_ppm_in_dual,
    build_surface_ppm_x,
    export_surface_card,
    export_surface_interface,
)
from ftqc_lppm.reference.sim import Sim, fidelity_up_to_phase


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


def _check_interface_export(repo: Path) -> None:
    sys.path.insert(0, str(repo))
    from verifier.io_utils import load_json_strict
    from verify_card import verify_card

    decoder = repo / "cards/surface_d21_free_anchored/decoders/mwpm_decoder.cpp"
    with tempfile.TemporaryDirectory(prefix="surface-interface-selftest-") as td:
        root = Path(td)
        parties = {
            key: export_surface_card(root / key, d, contract="grid", tier="anchored",
                                     repo_root=repo, cpp_source=decoder)
            for key, d in (("A", 5), ("B", 3))
        }
        invalid = root / "invalid"
        with TestCase().assertRaisesRegex(ValueError, "positive shot count"):
            export_surface_interface(invalid, parties["A"], parties["B"], anchor_shots=0)
        assert not invalid.exists()
        interface = export_surface_interface(root / "interface", parties["A"], parties["B"])
        report = verify_card(interface, party_card_dirs=parties)
        assert report["passed"], report["errors"]
        prim = load_json_strict(interface / "card.json")["primitives"][0]
        assert prim["routing_tile_qubits"] == 49
    print("PASS d=5/3 interface export, maps, and noiseless channel")


def _check_hybrid_timing(cpu, fac, interface, contract) -> None:
    # Three names initially exist, so the first proposed destination collides.
    colliding_name = "_hybrid_patch_3"
    program = {
        "benchmark_id": "m01_qrom_16x4",
        "io_qubits": {"X": ["q", colliding_name]},
        "T_comp": 3,
        "cycles": [
            {"t": 1, "alloc": [{"op": "MAGIC_IN", "q": "m", "batch_id": "used"}]},
            {"t": 2, "ppms": [{"op": "PPM", "pauli": {"q": "Z"}, "out": "z"}]},
            {"t": 3, "meas": [{"op": "MEAS_1Q", "q": "q", "basis": "X", "cond": "z", "out": "x"}]},
        ],
    }
    dag = {"batches": [{"batch_id": "used", "t_done": 0}, {"batch_id": "unused", "t_done": 1}]}

    def lift(compute=program, factory=fac, seam=interface):
        return lift_schedule(compute, dag, cpu, contract, board="measured",
                             factory_card=factory, interface_card=seam)

    with TestCase().assertRaisesRegex(ValueError, "QROM and LCU"):
        lift(compute=dict(program, benchmark_id="unsupported"))
    with TestCase().assertRaisesRegex(ValueError, "two single-logical-qubit surface"):
        lift(factory=dict(fac, family="gross"))
    with TestCase().assertRaisesRegex(ValueError, "interface must bind"):
        lift(factory=dict(fac, card_digest="3" * 64))
    with TestCase().assertRaisesRegex(ValueError, "selected contract"):
        lift(seam=dict(interface, contract="grid"))

    compute, new_dag = lift()
    assert compute["T_comp"] == 4
    assert set(compute["physical"]["qubit_to_block"]) == {"q", colliding_name, "m", "_hybrid_patch_4"}
    assert compute["physical"]["ppm_ops"]["1"][0]["t_start"] == 7
    # CPU INIT occupies 1–6, ZZ occupies 7–29, and factory X readout
    # occupies 30–38. The first frame correction can run at tick 49.
    # After an 18-tick compute window and the PPM_IN at 67–85, the
    # conditional measurement can start at tick 96.
    assert compute["physical"]["cycle_start_tick"] == {"1": 1, "2": 49, "3": 67, "4": 96}
    # An unused completion on the original transfer cycle shifts with
    # that cycle and is timed in factory MEM windows of 9 ticks.
    assert new_dag["batches"] == [
        {"batch_id": "used", "t_done": 0, "t_done_phys": 0},
        {"batch_id": "unused", "t_done": 2, "t_done_phys": 18},
    ]


def main(competition: Path | None = None) -> int:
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
    with TestCase().assertRaisesRegex(ValueError, "odd distances"):
        build_surface_ppm_x(3, "Z", d_b=5, projective_interface=True)
    with TestCase().assertRaisesRegex(ValueError, "Complement encoding requires"):
        build_surface_ppm_x(5, "Z", encode_complement=True)
    print("PASS mixed-distance interface routing and duration")
    if competition is not None:
        _check_interface_export(competition)
        sys.path.insert(0, str(competition.resolve()))
        from ftqc_cards.priced.placement_test import run as check_placement
        check_placement()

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
    hybrid_contract = dict(contract, contract_name="free")
    _check_hybrid_timing(cpu, fac, f2c, hybrid_contract)
    qrom, _ = build_miniature_compute_and_dag("m01_qrom_16x4")
    qrom, qrom_dag = wire_miniature_factories(qrom)
    qrom_h, dag_h = lift_schedule(
        qrom, qrom_dag, cpu, hybrid_contract,
        board="measured", factory_card=fac, interface_card=f2c,
    )
    phys = qrom_h["physical"]
    assert phys["schema"] == "uhr-ftqc-physical-v2"
    assert set(phys["cards"]) == {"cpu", "fac", "f2c"}
    assert "p_raw" not in dag_h
    for factory in dag_h["factories"]:
        assert factory["card"] == "fac"
        counts, peak = count_factory_primitives(factory, d_mem=9)
        assert factory["physical_primitive_counts"] == counts
        assert factory["physical_w_peak"] == peak * 9

    # Anchored hybrid lifting still selects the L0 factory using the measured
    # injection rate on the factory card, independently of the CPU's INJ.
    noisy_fac = dict(fac, primitives=[
        dict(prim, certified_error={"measured_upper": "0.012", "anchored_upper": "0.0001"})
        if prim["primitive"] == "INJ" else prim for prim in fac["primitives"]
    ])
    _, anchored_dag = lift_schedule(
        qrom, qrom_dag, cpu, hybrid_contract, board="anchored", factory_card=noisy_fac, interface_card=f2c,
    )
    assert any(factory["id"] == "L0_T1_15T_1T_d3" for factory in anchored_dag["factories"])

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
    from ftqc_cards.priced.lppm_lifter import _find_factory_file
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
    # Verify P9 boundary assertions on prepend_l0_stage (m_F=1), count_factory_primitives (PPM_IN), and 1-block PPM routing
    l0_1_out = prepend_l0_stage(toy_dag)
    from collections import Counter
    l0_1_counts = Counter(lnk["from_batch"] for lnk in l0_1_out["inter_stage_links"] if lnk["from_batch"].startswith("L0_"))
    assert all(c == 1 for c in l0_1_counts.values()), l0_1_counts
    p_in_cnt, _ = count_factory_primitives({
        "schedule": {"T_run": 1, "W_peak": 1, "cycles": [{"t": 1, "alloc": [{"op": "RAW_T", "q": "q0"}], "ppms": [{"pauli": {"q0": "Z"}}]}]},
    })
    assert p_in_cnt.get("PPM_IN") == 1 and "PPM_X" not in p_in_cnt, p_in_cnt
    single_comp = {
        "schema_version": "lppm-compute-v1", "benchmark_id": "toy", "T_comp": 1,
        "io_qubits": {"X": ["x0"], "Y": []}, "ancilla_qubits": [], "pauli_frame_bits": [], "classical_bits": [],
        "cycles": [{"t": 1, "ppms": [{"pauli": {"x0": "Z"}, "out": "m0"}]}],
    }
    single_l, _ = lift_schedule(single_comp, {"schema_version": "lppm-factory-dag-v1", "track": "track1", "factories": [], "batches": [], "inter_stage_links": []}, fake_card, contract, board="measured")
    assert "routing_tiles" not in single_l["physical"]["ppm_ops"]["1"][0], single_l["physical"]["ppm_ops"]
    try:
        lift_schedule(qrom, qrom_dag, cpu, hybrid_contract, board="measured", factory_card=fac, interface_card=None)
        raise AssertionError("expected ValueError when interface_card is None")
    except ValueError:
        pass
    from ftqc_cards.priced.lppm_lifter import _load_json_exact
    with tempfile.TemporaryDirectory(prefix="lppm-float-") as ftd_json:
        bp = Path(ftd_json) / "bad.json"
        bp.write_text('{"x": 1.5}\n', encoding="utf-8")
        try:
            _load_json_exact(bp)
            raise AssertionError("expected ValueError for float JSON literal")
        except ValueError:
            pass
    # Check Sim on a compact 3-qubit Toffoli gadget (< 1 MB RAM)
    from ftqc_lppm.reference.prog import P, Prog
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
    # Factory Price Card builder & Claim 03-R audit checks
    from ftqc_cards.priced.factory_card_builder import audit_soft_surface_contract
    from ftqc_cards.priced.lppm_lifter import lift_schedule_with_factory_card

    ss_res = audit_soft_surface_contract(
        p_acc_cult="0.8", d0_err="0.0005", d_grow_err="0.0001", p_escape_transfer="0.0001", delta_clif="0.001"
    )
    assert Decimal(ss_res["p_acc_lo"]) < Decimal("0.8")
    assert Decimal(ss_res["eps_out_upper"]) >= Decimal("0.00195")
    for bad_kw in (
        {"p_acc_cult": "0", "d0_err": "0.0005", "d_grow_err": "0.0001", "p_escape_transfer": "0.0001", "delta_clif": "0.001"},
        {"p_acc_cult": "1.1", "d0_err": "0.0005", "d_grow_err": "0.0001", "p_escape_transfer": "0.0001", "delta_clif": "0.001"},
        {"p_acc_cult": "0.5", "d0_err": "0.0005", "d_grow_err": "0.0001", "p_escape_transfer": "0.0001", "delta_clif": "0.5"},
    ):
        try:
            audit_soft_surface_contract(**bad_kw)
            raise AssertionError(f"expected ValueError for {bad_kw}")
        except ValueError:
            pass

    if competition is not None:
        from ftqc_cards.priced.factory_card_builder import (
            _require_comp_verifier,
            export_exact_dm_factory_card,
            export_peierls_factory_card,
            solve_peierls_cw_witness,
        )
        from verifier.io_utils import load_json_strict as _ljs
        _require_comp_verifier(None)
        assert "None" not in sys.path
        with tempfile.TemporaryDirectory(prefix="factory-card-selftest-") as ftd:
            froot = Path(ftd)
            out_comp = export_surface_card(
                froot / "comp", 3, contract="grid", tier="measured",
                repo_root=competition,
                cpp_source=competition / "cards/surface_d21_free_anchored/decoders/mwpm_decoder.cpp",
            )
            from fractions import Fraction as _Frac
            try:
                solve_peierls_cw_witness(
                    {"num_detectors": 2, "edge_probs": {(0, 1, 0): _Frac(1, 2), (1, -1, 1): _Frac(1, 2), (0, -1, 0): _Frac(1, 2)}},
                    sqrt_t_candidates=("4",),
                    comp_root=competition,
                )
                raise AssertionError("expected ValueError when no CW witness converges")
            except ValueError:
                pass
            try:
                export_exact_dm_factory_card(
                    froot / "bad_dm", out_comp, card_id="bad_dm",
                    dm_circuit_text="QUBIT_COORDS(0,0) 0\nQUBIT_COORDS(5,0) 1\nR 0 1\nTICK\nCX 0 1\n",
                    target_state="T", output_qubits=(0,), contract_name="grid",
                )
                raise AssertionError("expected ValueError for invalid nonlocal DM grid gate")
            except ValueError as exc:
                assert "DM circuit invalid" in str(exc), str(exc)
            f_dm = export_exact_dm_factory_card(
                froot / "fac_dm", out_comp, card_id="fac_dm_self",
                dm_circuit_text="QUBIT_COORDS(0,0) 0\nR 0\nTICK\nH 0\nTICK\nT 0\n",
                target_state="T", output_qubits=(0,), contract_name="grid",
            )
            f_peierls = export_peierls_factory_card(
                froot / "fac_peierls", out_comp, card_id="fac_peierls_self",
                contract_name="grid", method="rm15_exact", d0=5, d_body=7, r_inj=3, clif_windows_stage1=2, comp_root=competition,
            )
            assert _ljs(f_peierls / "card.json")["output_state"]["state_type"] == "T"
            f_peierls_ccz = export_peierls_factory_card(
                froot / "fac_peierls_ccz", out_comp, card_id="fac_peierls_ccz_self",
                contract_name="grid", method="ccz8_exact", d0=5, d_body=7, r_inj=3, clif_windows_stage1=2, comp_root=competition,
            )
            assert _ljs(f_peierls_ccz / "card.json")["output_state"]["state_type"] == "CCZ"
            f_peierls_2st = export_peierls_factory_card(
                froot / "fac_peierls_2st", out_comp, card_id="fac_peierls_2st_self",
                contract_name="grid", method="rm15_exact", stage2_method="ccz8_exact",
                d0=5, d_body=7, r_inj=3, clif_windows_stage1=2, stage2_clif_windows=2, comp_root=competition,
            )
            c_2st = _ljs(f_peierls_2st / "card.json")
            assert len(c_2st["certificate"]["stages"]) == 2
            assert c_2st["certificate"]["stages"][1]["input_copies"] == 8
            comp_c = _ljs(out_comp / "card.json")
            fac_c = _ljs(f_peierls / "card.json")
            q_fc, dag_fc = lift_schedule_with_factory_card(
                qrom, qrom_dag, compute_card=comp_c, factory_card=fac_c,
                contract=dict(contract, contract_name="grid"), board="measured", track="track1",
            )
            assert q_fc["physical"]["schema"] == "uhr-ftqc-physical-v2"
            assert any(f.get("factory_card") == "fac" for f in dag_fc["factories"])
            assert all(op.get("op") != "RAW_T" for f in dag_fc["factories"] for cyc in f.get("schedule", {}).get("cycles", []) for op in cyc.get("alloc", []))
            assert len(dag_fc["inter_stage_links"]) >= 8
            for bad_kwargs in (
                {"compute_card": dict(comp_c, block={"k": 2}), "output_card": comp_c, "contract": dict(contract, contract_name="grid")},
                {"compute_card": comp_c, "output_card": comp_c, "contract": dict(contract, contract_name="free")},
            ):
                try:
                    lift_schedule_with_factory_card(qrom, qrom_dag, factory_card=fac_c, board="measured", track="track1", **bad_kwargs)
                    raise AssertionError(f"expected ValueError for {bad_kwargs}")
                except ValueError:
                    pass
            print("PASS factory_card_builder + lift_schedule_with_factory_card (--competition)")

    import unittest
    from ftqc_cards.priced import uhr_hybrid_compiler_test as _uhct
    _suite = unittest.defaultTestLoader.loadTestsFromModule(_uhct)
    _res = unittest.TextTestRunner(verbosity=1).run(_suite)
    assert _res.wasSuccessful(), f"uhr_hybrid_compiler_test failed: {_res.failures} {_res.errors}"
    print("PASS uhr_hybrid_compiler_test (P0-P6, C2 H-conjugation, m03 theta-col)")
    from ftqc_cards.priced import timeline_relifter_test as _trt
    _tsuite = unittest.defaultTestLoader.loadTestsFromModule(_trt)
    _tres = unittest.TextTestRunner(verbosity=1).run(_tsuite)
    assert _tres.wasSuccessful(), f"timeline_relifter_test failed: {_tres.failures} {_tres.errors}"
    print("PASS timeline_relifter_test (P0-P2, P7 zero-float, explicit instances)")
    from ftqc_cards.priced import factory_hosting_test as _fht
    _fhsuite = unittest.defaultTestLoader.loadTestsFromModule(_fht)
    _fhres = unittest.TextTestRunner(verbosity=1).run(_fhsuite)
    assert _fhres.wasSuccessful(), f"factory_hosting_test failed: {_fhres.failures} {_fhres.errors}"
    print("PASS factory_hosting_test (P1-P3, P9 guards, zero-Div/zero-float, exact MILP)")

    print("ftqc_priced_cards selftest: ALL PASS")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--competition", type=Path, help="Run the interface export test with this competition checkout")
    sys.exit(main(parser.parse_args().competition))
