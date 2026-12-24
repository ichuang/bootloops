"""The two-block transversal CNOT circuit with parallel syndrome extraction."""

from __future__ import annotations

from typing import Any


def build_two_block_transversal_cnot_circuit(
    code_spec: Any,
    *,
    rounds: int = 2,
    basis: str = "Z",
    schedule: str = "group_lp",
    direction: str = "A_to_B",
) -> tuple[Any, int]:
    """Construct a 2-block physical transversal-CNOT + `rounds` syndrome-extraction Circuit.

    Returns `(circuit, len(circuit.ticks))` using dynamically measured physical ticks (J9-1-v2).
    """
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_decoders.cluster_cert import RefusalError, build_qldpc_memory_circuit
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles

    from ftqc_codes.uhr_css import load_uhr_css_code

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-TWO-BLOCK-SPEC", f"Expected X/Z and rounds>=1, got basis={basis!r}, rounds={rounds}")
    if direction not in ("A_to_B", "B_to_A"):
        raise RefusalError("INVALID-TWO-BLOCK-SPEC", f"direction must be A_to_B or B_to_A, got {direction!r}")

    sched = schedule.lower()
    if sched == "flagged":
        raise RefusalError(
            "UNSUPPORTED-TWO-BLOCK-SCHEDULE",
            "Use 'colored', 'group_lp', or 'bb_parallel' for 2-block parallel syndrome extraction",
        )

    # Extract verified 1-round qubit layout and CNOT schedule from single-block memory circuit
    ref = build_qldpc_memory_circuit(code, rounds=1, basis=b, schedule=schedule)
    n = code.n
    stride = ref.n
    total_q = 2 * stride

    # Extract ancilla prep, round CNOT ticks, ancilla meas from ref.ticks[1:-1]
    raw_ticks = [[(op.name, *op.qs) for op in tk if op.name != "I"] for tk in ref.ticks[1:-1]]
    if len(raw_ticks) < 3:
        raise RefusalError("INVALID-TWO-BLOCK-SPEC", f"Unexpected single-round tick structure on {code.name}")
    anc_prep_ops = raw_ticks[0]
    anc_meas_ops = raw_ticks[-1]
    cnot_ticks = raw_ticks[1:-1]

    def _shift_op(op: tuple[Any, ...], off: int) -> tuple[Any, ...]:
        if len(op) == 2:
            return (op[0], op[1] + off)
        if len(op) == 3:
            return (op[0], op[1] + off, op[2] + off)
        raise RefusalError("INVALID-TWO-BLOCK-SPEC", f"Unexpected op arity {op!r}")

    prep_op, meas_op = ("R", "M") if b == "Z" else ("RX", "MX")
    layers: list[list[tuple[Any, ...]]] = [
        [(prep_op, q) for q in range(n)] + [(prep_op, stride + q) for q in range(n)]
    ]
    # Depth-1 transversal physical CNOT between Block A and Block B
    if direction == "A_to_B":
        layers.append([("CX", q, stride + q) for q in range(n)])
    else:
        layers.append([("CX", stride + q, q) for q in range(n)])

    # Map measured checks in anc_meas_ops back to X and Z detector indices
    det_records: list[list[int]] = []
    meas_count = 0
    prev_a_recs: list[int] | None = None
    prev_b_recs: list[int] | None = None
    m_per_blk = len(anc_meas_ops)
    # Match single-block round-0 detector selection from `ref.detectors`
    ref_r0_dets = sorted({d[0] for d in ref.detectors if len(d) == 1})

    for rnd in range(rounds):
        layers.append(list(anc_prep_ops) + [_shift_op(op, stride) for op in anc_prep_ops])
        for ctick in cnot_ticks:
            layers.append(list(ctick) + [_shift_op(op, stride) for op in ctick])
        layers.append(list(anc_meas_ops) + [_shift_op(op, stride) for op in anc_meas_ops])
        a_recs = [meas_count + i for i in range(m_per_blk)]
        b_recs = [meas_count + m_per_blk + i for i in range(m_per_blk)]
        meas_count += 2 * m_per_blk

        if rnd == 0:
            for r0 in ref_r0_dets:
                det_records.append([a_recs[r0]])
                det_records.append([b_recs[r0]])
        else:
            assert prev_a_recs is not None and prev_b_recs is not None
            for i in range(m_per_blk):
                det_records.append([prev_a_recs[i], a_recs[i]])
                det_records.append([prev_b_recs[i], b_recs[i]])
        prev_a_recs = a_recs
        prev_b_recs = b_recs

    # Match final data parity detectors from `ref.detectors` (those touching final data range `>= m_per_blk`)
    layers.append([(meas_op, q) for q in range(n)] + [(meas_op, stride + q) for q in range(n)])
    final_a = {q: meas_count + q for q in range(n)}
    final_b = {q: meas_count + n + q for q in range(n)}
    assert prev_a_recs is not None and prev_b_recs is not None
    ref_final_dets = [d for d in ref.detectors if any(r >= m_per_blk for r in d)]
    for d in ref_final_dets:
        anc_r = [r for r in d if r < m_per_blk]
        dat_qs = [r - m_per_blk for r in d if r >= m_per_blk]
        det_records.append([prev_a_recs[r] for r in anc_r] + [final_a[q] for q in dat_qs])
        det_records.append([prev_b_recs[r] for r in anc_r] + [final_b[q] for q in dat_qs])

    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    raw_lx = [v for v in gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(code.hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    logs = lz if b == "Z" else lx
    obs_records = (
        [[final_a[q] for q in gf2.supp(l_mask)] for l_mask in logs]
        + [[final_b[q] for q in gf2.supp(l_mask)] for l_mask in logs]
    )
    tag = f"{code.name}_cnot2_r{rounds}_{b}_{sched}_{direction}"
    circ = Circuit(with_idles(layers, total_q), total_q, detectors=det_records, observables=obs_records, outputs=[], name=tag)
    return circ, len(circ.ticks)
