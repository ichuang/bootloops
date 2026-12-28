"""Tests for interleaved, cycle-ordered, JIT R/M merged-round compiler (IBG2 Wave 8)."""
from __future__ import annotations

import json
import sys
from fractions import Fraction
import os
from pathlib import Path

import stim

TOOLS_DIR = Path(__file__).resolve().parents[2]
IBG2_ROOT = Path(os.environ.get("IBG2_ROOT", Path.home() / "work" / "ibg2"))
COMP_DIR = IBG2_ROOT / "competition"
SCHED_T2 = IBG2_ROOT / "schedules" / "T2_LP3x5_33_cyclic_compact.json"

if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))
if str(COMP_DIR) not in sys.path:
    sys.path.insert(0, str(COMP_DIR))

from ftqc_lp_extractor import (
    build_canonical_lp,
    build_column_extractor,
    build_merged_gadget,
    build_seed_gadget,
)
from ftqc_lp_extractor.circuit_compiler import (
    _build_interleaved_merged_round_ticks,
    build_full_logical_basis,
    compile_merged_surgery_stim,
)
from verify_card import load_contract
from verifier.card_parser import build_noisy_and_noiseless_ops, parse_card_circuit


def _stepm_mem_ticks(layers, n: int, n_e: int, nx: int, nz: int):
    x_ancs = [n + n_e + i for i in range(nx)]
    z_ancs = [n + n_e + nx + j for j in range(nz)]

    def sh(q: int) -> int:
        return q if q < n else q + n_e

    ticks = [[("RX", x_ancs), ("R", z_ancs)]]
    for lay in layers:
        flat = []
        for _op, c, t in lay:
            flat.extend((sh(int(c)), sh(int(t))))
        ticks.append([("CX", flat)])
    ticks.append([("MX", x_ancs), ("M", z_ancs)])
    return ticks


def _to_raw_stim(txt: str) -> str:
    out = []
    for ln in txt.splitlines():
        st = ln.strip()
        if st.startswith(("ZONE_", "REF_QUBITS", "INSTANCE_", "END_")):
            continue
        if st.startswith("Sdg "):
            ln = ln.replace("Sdg ", "S_DAG ", 1)
        out.append(ln)
    return "\n".join(out)


def _ops_to_stim(ops, parsed) -> stim.Circuit:
    gmap = {"Sdg": "S_DAG", "D1": "DEPOLARIZE1", "D2": "DEPOLARIZE2", "XE": "X_ERROR", "ZE": "Z_ERROR", "CNOT": "CX", "RZ": "R", "MZ": "M"}
    c = stim.Circuit()
    for item in ops:
        op = gmap.get(str(item[0]), str(item[0]))
        if len(item) >= 3:
            arg = item[1]
            if isinstance(arg, Fraction):
                arg = float(arg)
            elif isinstance(arg, (list, tuple)):
                arg = [float(x) if isinstance(x, Fraction) else x for x in arg]
            c.append(op, [int(q) for q in item[2]], arg)
        else:
            c.append(op, [int(q) for q in item[1]])
    for d in parsed.dets:
        c.append("DETECTOR", [stim.target_rec(idx - parsed.n_meas) for idx in d])
    for oi, ob in enumerate(parsed.obs):
        c.append("OBSERVABLE_INCLUDE", [stim.target_rec(idx - parsed.n_meas) for idx in ob], oi)
    return c


def test_interleaved_all_7_t2_circuits_and_hook_elimination():
    code = build_canonical_lp("T2_LP3x5_33")
    col = build_column_extractor(code)
    fb = build_full_logical_basis(code)
    layers = json.loads(SCHED_T2.read_text(encoding="utf-8"))["round_layers"]
    contract = load_contract("free")
    all132_z = [(i, j, m, "Z") for i in range(2) for j in range(2) for m in range(code.l)]

    specs = [
        ("t2_ext_css_z_single", build_merged_gadget(col, [(0, 0, 0, "Z")], op_label="t2_ext_Z0"), "Z", 20),
        ("t2_seed_css_z_single", build_seed_gadget(code, 0).to_merged_gadget(), "Z", 20),
        ("t2_ext_css_x_single", build_merged_gadget(col, [(0, 0, 0, "X")], op_label="t2_ext_X0"), "X", 20),
        ("t2_ext_css_z_all132", build_merged_gadget(col, all132_z, op_label="t2_ext_Z132"), "Z", 20),
        ("t2_ext_mixed_xz", build_merged_gadget(col, [(0, 0, 0, "Z"), (1, 1, 5, "X")], op_label="t2_ext_XZ"), "Z", 25),
        ("t2_ext_sym_y", build_merged_gadget(col, [(0, 0, 0, "Y")], op_label="t2_ext_Ysym"), "Z", 25),
        ("t2_ext_asym_y", build_merged_gadget(col, [(0, 1, 0, "Y")], op_label="t2_ext_Yasym"), "Z", 26),
    ]

    for name, mg, rbasis, max_ticks_per_round in specs:
        ov = _stepm_mem_ticks(layers, code.n, mg.n_edge, len(code.hx), len(code.hz))
        x_off = code.n + mg.n_edge
        z_off = x_off + len(code.hx)
        v_off = z_off + len(code.hz)
        c_off = v_off + len(mg.vertex_checks_v)
        m_ticks, _mmap, _ny = _build_interleaved_merged_round_ticks(
            code, mg, layers, x_anc_off=x_off, z_anc_off=z_off, v_anc_off=v_off, c_anc_off=c_off
        )
        assert len(m_ticks) <= max_ticks_per_round, f"{name}: ticks/round={len(m_ticks)} > {max_ticks_per_round}"

        comp = compile_merged_surgery_stim(
            code,
            mg,
            r_in=2,
            r_merge=3,
            r_out=2,
            readout_basis=rbasis,
            full_basis_cache=fb,
            mem_round_ticks_override=ov,
            mem_layers_for_interleave=layers,
        )
        parsed = parse_card_circuit(comp.stim_text, contract, is_inj=False)
        circ = stim.Circuit(_to_raw_stim(comp.stim_text))
        d, o = circ.compile_detector_sampler(seed=0).sample(shots=200, separate_observables=True)
        assert int(d.sum()) == 0, f"C12 failed on {name}: {int(d.sum())} fires!"
        for oi, exp_bit in zip(comp.target_obs_indices, comp.target_expected_obs_bits):
            assert {int(v) for v in o[:, oi]} == {int(exp_bit)}, f"C12 obs {oi} mismatch on {name}"
        print(f"OK {name:24s} ticks/rnd={len(m_ticks)} inst={comp.instance_ticks} tot={comp.n_ticks}")

        # Check V-only weight-4 C-hook mechanisms eliminated on t2_ext_css_z_single!
        if name == "t2_ext_css_z_single":
            _nl, noisy_ops = build_noisy_and_noiseless_ops(parsed, Fraction(1, 1000), is_inj=False)
            c_noisy = _ops_to_stim(noisy_ops, parsed)
            dem = c_noisy.detector_error_model(decompose_errors=False)
            # Detector slices for r_in=2, r_merge=3, r_out=2:
            nx = len(code.hx)
            nz = len(code.hz)
            nc = len(mg.cycle_checks_c)
            nv = len(mg.vertex_checks_v)
            v_dets = set()
            pos = 2 * (nx + nz)
            for t in range(3):
                pos += nx + nz + nc
                if t > 0:
                    v_dets.update(range(pos, pos + nv))
                    pos += nv
            v_only_w4 = 0
            for inst in dem.flattened():
                if inst.type == "error":
                    ds = [t.val for t in inst.targets_copy() if t.is_relative_detector_id()]
                    if len(ds) >= 4 and all(dd in v_dets for dd in ds):
                        v_only_w4 += 1
            print(f"t2_ext_css_z_single r_merge=3 V-only ndet>=4 mechanisms = {v_only_w4}")
            assert v_only_w4 == 0, f"Expected 0 V-only ndet>=4 C-hook mechanisms, got {v_only_w4}"
