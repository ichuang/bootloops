#!/usr/bin/env python3
"""Tests for GeneCS synthesizer (genecs.py) — Campaign IBG1 Track 1B."""

from __future__ import annotations

import json
import math
import os
import random
from pathlib import Path

import pytest

import genecs

G0_PATH = Path(
    os.environ.get(
        "IBG1_G0_PATH",
        str(Path.home() / "work/ibg1/g0_code_identity.json"),
    )
)
C5_PATH = Path(
    os.environ.get(
        "IBG1_C5_PATH",
        str(Path.home() / "work/ibg1/c5_genecs_sizes.json"),
    )
)


def _steane_code():
    """Small [[7, 1, 3]] CSS code for fast self-contained checks."""
    rows = [
        [1, 1, 1, 1, 0, 0, 0],
        [1, 1, 0, 0, 1, 1, 0],
        [1, 0, 1, 0, 1, 0, 1],
    ]
    masks = [sum((1 << j) for j, v in enumerate(r) if v) for r in rows]
    return 7, masks, list(masks), [4, 5, 6]  # Z_L = Z4 Z5 Z6 (wt 3), X_L = X4 X5 X6 (wt 3)


def test_zero_float_guard_and_negative_control():
    good = {"a": 1, "b": [2, 3], "c": {"d": 0}}
    txt = genecs.assert_zero_float_json(good)
    assert isinstance(txt, str)
    # Negative control: float literal must be rejected loudly
    with pytest.raises(ValueError, match="float"):
        genecs.assert_zero_float_json({"bad": 1.0})
    with pytest.raises(ValueError, match="float"):
        genecs.assert_zero_float_json({"nested": [1, 2, 3.5]})


@pytest.mark.parametrize(
    "L,d_c",
    [
        (5, 4),
        (6, 4),
        (7, 4),
        (8, 4),
        (9, 4),
        (10, 4),
        (13, 5),
        (14, 6),
        (20, 12),
        (25, 12),
        (37, 12),
    ],
)
def test_prop_c1_zigzag_cellulation_exact_counts(L: int, d_c: int):
    """Proposition C.1: r = ceil((L-2)/(d_c-2)) cells of len <= d_c, r-1 added edges."""
    edges = [(i, (i + 1) % L) for i in range(L)]
    ordered = [(i, i, (i + 1) % L) for i in range(L)]
    next_eid = [L]

    def add_edge(u: int, v: int) -> int:
        assert u != v
        eid = next_eid[0]
        next_eid[0] += 1
        edges.append((u, v))
        return eid

    cells, added = genecs.zigzag_cellulate_cycle(ordered, d_c, add_edge)
    exp_r = math.ceil((L - 2) / (d_c - 2))
    assert len(cells) == exp_r
    assert added == exp_r - 1
    assert len(edges) == L + exp_r - 1
    for cell in cells:
        assert 3 <= len(cell) <= d_c
        # Every cell must have zero vertex boundary mod 2
        bdry = 0
        for eid in cell:
            u, v = edges[eid]
            bdry ^= (1 << u) ^ (1 << v)
        assert bdry == 0

    # GF(2) XOR of all cells equals original L-cycle
    xor_e = set()
    for cell in cells:
        for eid in cell:
            if eid in xor_e:
                xor_e.remove(eid)
            else:
                xor_e.add(eid)
    assert xor_e == set(range(L))


def test_dynamic_cycle_basis_invariants():
    """Alg. 2 + BFS rebuild maintains exact cycle rank beta_1 and zero boundary."""
    rng = random.Random(42)
    n_v = 16
    dcb = genecs.DynamicCycleBasis(n_v, rng)
    edges = []
    for step in range(40):
        u = rng.randrange(n_v)
        v = rng.randrange(n_v - 1)
        if v >= u:
            v += 1
        eid = len(edges)
        edges.append((u, v))
        dcb.add_edge(eid, u, v, do_swap=True)
        # Check connected components
        g_tmp = genecs.SurgeryGraph(num_vertices=n_v, edges=list(edges))
        n_comp = len(g_tmp.connected_components())
        beta1 = len(edges) - n_v + n_comp
        rows = []
        for cyc in dcb.cycles:
            bdry = 0
            r = 0
            for e in cyc:
                a, b = edges[e]
                bdry ^= (1 << a) ^ (1 << b)
                r ^= 1 << e
            assert bdry == 0
            rows.append(r)
        assert len(dcb.cycles) == beta1
        assert genecs.gf2_rank(rows) == beta1


@pytest.mark.parametrize("basis", ["Z", "X"])
def test_steane_synthesis_both_orientations(basis: str):
    n, hx, hz, l_supp = _steane_code()
    sg, meta = genecs.synthesize_genecs(n, hx, hz, basis, l_supp, seed=123, d_q=6, d_c=4, tau=6)
    den = genecs.denote_css(sg, n, hx, hz, basis)
    ver = genecs.verify_denotation(sg, n, hx, hz, basis, genecs.gf2_from_supp(l_supp), den)
    assert ver["valid"], ver["errors"]
    assert ver["comm_bad"] == 0
    assert ver["prod_v_eq_l"] is True
    assert ver["k_before"] == 1
    assert ver["k_after"] == 0
    assert meta["max_cycle_cdeg"] <= 4
    # Negative control: dropping a cycle check MUST fail loudly!
    if sg.cycles:
        sg_drop = sg.copy()
        sg_drop.cycles.pop()
        ver_drop = genecs.verify_denotation(
            sg_drop, n, hx, hz, basis, genecs.gf2_from_supp(l_supp)
        )
        assert not ver_drop["valid"], "Dropping a cycle check must fail verification!"
        assert any("Cycle basis rank" in e or "k' mismatch" in e for e in ver_drop["errors"])


@pytest.mark.skipif(not G0_PATH.exists(), reason="G0 receipt not found")
@pytest.mark.parametrize(
    "code_name,basis,idx",
    [
        ("bb144", "Z", 6),
        ("bb144", "X", 0),
        ("bb144", "Z", 7),
        ("bb144", "Z", 9),
        ("bb288", "Z", 0),
        ("bb288", "X", 0),
    ],
)
def test_bb_denotation_and_9tick_embedding(code_name: str, basis: str, idx: int):
    op = genecs.load_g0_operator(G0_PATH, code_name, basis, idx)
    sg, meta = genecs.synthesize_genecs(
        op["n_data"], op["hx_rows"], op["hz_rows"], basis, op["l_supp"],
        seed=1001, d_q=12, d_c=12, tau=8,
    )
    den = genecs.denote_css(sg, op["n_data"], op["hx_rows"], op["hz_rows"], basis)
    ver = genecs.verify_denotation(
        sg, op["n_data"], op["hx_rows"], op["hz_rows"], basis, op["l_mask"], den
    )
    assert ver["valid"], ver["errors"]
    assert ver["comm_bad"] == 0
    assert ver["prod_v_eq_l"] is True
    assert ver["k_before"] == 12
    assert ver["k_after"] == 11
    assert meta["max_cycle_cdeg"] <= 12

    # 9-tick BB idle-slot embedding + exact backward Pauli-pull validation
    emb = genecs.embed_in_bb_9tick(
        sg, op["ell"], op["m"], op["a_strs"], op["b_strs"], basis
    )
    assert emb["valid"] is True
    assert emb["collisions"] == 0
    assert emb["bad_x_leak"] == 0
    assert emb["bad_z_leak"] == 0
    assert emb["bad_x_supp"] == 0
    assert emb["bad_z_supp"] == 0
    assert emb["ports_in_bb_idle_slots"] == op["weight"]

    # Zero-float serialization check
    cand = genecs.serialize_candidate(sg, meta, den, emb)
    genecs.assert_zero_float_json(cand)


@pytest.mark.skipif(not G0_PATH.exists(), reason="G0 receipt not found")
def test_tighter_degree_caps_8_and_10():
    op = genecs.load_g0_operator(G0_PATH, "bb144", "Z", 6)
    for cap in (8, 10):
        sg, meta = genecs.synthesize_genecs(
            op["n_data"], op["hx_rows"], op["hz_rows"], "Z", op["l_supp"],
            seed=2025, d_q=cap, d_c=cap, tau=8,
        )
        den = genecs.denote_css(sg, op["n_data"], op["hx_rows"], op["hz_rows"], "Z")
        ver = genecs.verify_denotation(
            sg, op["n_data"], op["hx_rows"], op["hz_rows"], "Z", op["l_mask"], den
        )
        assert ver["valid"], ver["errors"]
        assert meta["max_cycle_cdeg"] <= cap


@pytest.mark.skipif(not G0_PATH.exists(), reason="G0 receipt not found")
def test_negative_controls_dropped_cycle_and_broken_port():
    op = genecs.load_g0_operator(G0_PATH, "bb144", "Z", 6)
    sg, _ = genecs.synthesize_genecs(
        op["n_data"], op["hx_rows"], op["hz_rows"], "Z", op["l_supp"],
        seed=777, d_q=12, d_c=12, tau=8,
    )
    # 1. Dropped cycle check fails loudly (either incomplete cycle basis or extra gauge qubit)
    sg_bad_cyc = sg.copy()
    sg_bad_cyc.cycles.pop(0)
    ver1 = genecs.verify_denotation(
        sg_bad_cyc, op["n_data"], op["hx_rows"], op["hz_rows"], "Z", op["l_mask"]
    )
    assert not ver1["valid"]
    assert any("Cycle basis rank" in e for e in ver1["errors"]) or ver1["k_after"] != ver1["k_before"] - 1

    # 2. Broken port (reassign port to wrong data qubit) fails loudly
    sg_bad_port = sg.copy()
    old_q = next(iter(sg_bad_port.ports))
    old_v = sg_bad_port.ports.pop(old_q)
    new_q = next(q for q in range(op["n_data"]) if q not in sg_bad_port.ports and q != old_q)
    sg_bad_port.ports[new_q] = old_v
    ver2 = genecs.verify_denotation(
        sg_bad_port, op["n_data"], op["hx_rows"], op["hz_rows"], "Z", op["l_mask"]
    )
    assert not ver2["valid"]
    assert ver2["prod_v_eq_l"] is False

    # 3. Corrupted cycle layer (collision) fails verify_cycle_pauli_pull loudly
    bad_pull = genecs.verify_cycle_pauli_pull(
        n_qubits=4,
        reset_x=[2],
        reset_z=[3],
        cnot_layers=[[("CX", 2, 0), ("CX", 0, 3)]],  # qubit 0 collides in same tick!
        meas_x=[2],
        meas_z=[3],
        expected_hx_by_anc={2: 1},
        expected_hz_by_anc={3: 1},
    )
    assert not bad_pull["valid"]
    assert bad_pull["collisions"] > 0


@pytest.mark.skipif(not C5_PATH.exists(), reason="C5 receipt not generated yet")
def test_c5_distribution_receipt_zero_float_and_targets():
    raw = C5_PATH.read_text()
    data = json.loads(raw, parse_float=genecs._reject_float)
    assert data["schema"] == "ibg1-c5-genecs-sizes-1"
    ops = data["operators"]
    # Check BB144 light Z6 / X0 against Zhou et al. Tables 2-3 (min ~24/25, med ~28/29)
    gross_keys = [k for k in ops if k.startswith("bb144_Z6") or k.startswith("bb144_X0")]
    assert gross_keys
    for k in gross_keys:
        entry = ops[k]
        assert entry["num_candidates"] >= 50
        q_dist = entry["qubits_dist"]
        c_dist = entry["checks_dist"]
        assert 18 <= q_dist["min"] <= 36, f"{k} q min={q_dist['min']}"
        assert 19 <= c_dist["min"] <= 37, f"{k} c min={c_dist['min']}"
        assert 18 <= q_dist["med"] <= 48, f"{k} q med={q_dist['med']}"
        assert len(entry["top4"]) == 4

    # Check BB288 light Z0 / X0 against Zhou et al. Tables 2-3 (min ~43-46, med ~49-50)
    bb288_keys = [k for k in ops if k.startswith("bb288_Z0") or k.startswith("bb288_X0")]
    assert bb288_keys
    for k in bb288_keys:
        entry = ops[k]
        assert entry["num_candidates"] >= 50
        q_dist = entry["qubits_dist"]
        c_dist = entry["checks_dist"]
        assert 27 <= q_dist["min"] <= 80, f"{k} q min={q_dist['min']}"
        assert 28 <= c_dist["min"] <= 81, f"{k} c min={c_dist['min']}"
        assert len(entry["top4"]) == 4


def test_gf2_wt_and_in_span():
    assert genecs.gf2_wt(0) == 0
    assert genecs.gf2_wt(0b10110) == 3
    assert genecs.gf2_wt(0b11111111) == 8
    assert genecs.gf2_in_span(0b110, [0b100, 0b010]) is True
    assert genecs.gf2_in_span(0b001, [0b100, 0b010]) is False
