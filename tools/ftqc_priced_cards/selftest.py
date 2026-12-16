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

from ftqc_priced_cards.gross_card_builder import _symplectic_logical_pairs, build_gross_circuit
from ftqc_priced_cards.lppm_lifter import count_factory_primitives, lift_schedule
from ftqc_priced_cards.miniature_builders import MINIATURE_IDS, build_miniature_compute_and_dag
from ftqc_priced_cards.surface_card_builder import (
    build_surface_inj,
    build_surface_mem_or_io,
    build_surface_ppm_in,
    build_surface_ppm_in_dual,
    build_surface_ppm_x,
)
from lppm_reference.sim import Sim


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
        comp_l, dag_l = lift_schedule(comp, dag, fake_card, contract, board="measured")
        assert len(comp_l["physical"]["blocks"]) >= 8
        assert len(comp_l["physical"]["cycle_start_tick"]) == len(comp_l["cycles"])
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
