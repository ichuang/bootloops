"""Certified qLDPC magic-state factories (`ftqc_algo_cert-4`, Tracks F1, F2, F3, F4, Theorem J9-1-v2).

Zero IEEE-754 float literals, zero float() conversions, zero ast.Div (`/`) operators,
and zero heuristic `(10*p)^d` polynomials.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
from typing import Any

from ftqc_decoders.decimal_bounds import parse_exact_probability
from ftqc_magic.catalog import CATALOG_NAMES, get_catalog_factory

from .surface_magic_factory import (
    _PPR_CATALOG_SCHEMES,
    _TWO_STAGE_SCHEMES,
    _frac_div,
    _reject_floats,
    certify_surface_t_injection,
)
from .tails import SIG, sci, up
from .transversal_ccz_verify import (
    audit_code_transversal_ccz,
    load_swapped_tricycle_css,
    verify_css_transversal_ccz,
)


SURFACE_ROUND_FACTORY_SCHEMES = frozenset(
    {"surface-ccz", "surface-rm15"}
    | set(_PPR_CATALOG_SCHEMES.keys())
    | set(_TWO_STAGE_SCHEMES.keys())
)

# Exact rational metadata for supported BinaryFactory catalog entries (target_kind, outputs_per_instance)
_CATALOG_TARGET_INFO: dict[str, tuple[str, int, str]] = {
    "cube_8_3_2_ccz": ("ccz", 1, "T->CCZ"),
    "bk_15_1_3_t": ("t", 1, "T->T"),
    "bh_14_2_2_t": ("t", 2, "T->T"),
    "bgm_36_3_3_cs2_ccz": ("ccz", 1, "T->CCZ"),
    "bgm_48_3_4_ccz_2level": ("ccz", 1, "T->CCZ"),
    "bh_49_1_5_t": ("t", 1, "T->T"),
    "jvbs_47_3_3_ccz": ("ccz", 1, "T->CCZ"),
    "jvbs_48_3_4_ccz": ("ccz", 1, "T->CCZ"),
    "jvbs_64_1_4_t": ("t", 1, "T->T"),
    "jvbs_165_1_5_t": ("t", 1, "T->T"),
    "jws_63_2_3_t2": ("t", 2, "T->T"),
    "gprw_64_6_4_2ccz": ("ccz", 2, "T->2CCZ"),
    "gf8_rs_8_1_2_ccz": ("ccz", 1, "T->CCZ"),
    "gf4_hermitian_ag_8_1_2_cs": ("cs", 1, "T->CS"),
}

_NAMED_TWO_STAGE_PRESETS: dict[str, tuple[str, str]] = {
    "bk_15_to_cube_8": ("bk_15_1_3_t", "cube_8_3_2_ccz"),
    "bh_14_to_cube_8": ("bh_14_2_2_t", "cube_8_3_2_ccz"),
    "bk_15_to_bgm_36": ("bk_15_1_3_t", "bgm_36_3_3_cs2_ccz"),
    "bh_14_to_bgm_36": ("bh_14_2_2_t", "bgm_36_3_3_cs2_ccz"),
    "bh_14_to_gprw_64": ("bh_14_2_2_t", "gprw_64_6_4_2ccz"),
    "jws_63_to_cube_8": ("jws_63_2_3_t2", "cube_8_3_2_ccz"),
}


def _rat(val: Any, where: str) -> Fraction:
    _reject_floats(val, where)
    if isinstance(val, Fraction):
        return val
    if type(val) is int:
        return Fraction(val, 1)
    if isinstance(val, str):
        return Fraction(val.strip())
    raise ValueError(f"{where}: expected int, exact rational string, or Fraction, got {val!r}")


def _nonneg_rat(val: Any, where: str) -> Fraction:
    r = _rat(val, where)
    if r < 0:
        raise ValueError(f"{where}: must be >= 0, got {r}")
    return r


def _pos_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{where}: expected int >= 1, got {val!r}")
    return val


def _nonneg_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{where}: expected int >= 0, got {val!r}")
    return val


def _ceil_int_div(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError("denominator must be positive")
    return (num + den - 1) // den


def _quantize_up(val: Fraction, sig_bits: int = 48) -> Fraction:
    """Conservative relative upward rational quantization (exact for 0 or compact rationals)."""
    if val <= 0:
        return val
    if max(val.numerator.bit_length(), val.denominator.bit_length()) <= sig_bits + 8:
        return val
    shift = max(0, val.denominator.bit_length() - val.numerator.bit_length() + sig_bits)
    return Fraction(((val.numerator << shift) + val.denominator - 1) // val.denominator, 1 << shift)


def _quantize_down(val: Fraction, sig_bits: int = 48) -> Fraction:
    """Conservative relative downward rational quantization (exact for 0 or compact rationals)."""
    if val <= 0:
        return Fraction(0, 1)
    if max(val.numerator.bit_length(), val.denominator.bit_length()) <= sig_bits + 8:
        return val
    shift = max(0, val.denominator.bit_length() - val.numerator.bit_length() + sig_bits)
    return Fraction((val.numerator << shift) // val.denominator, 1 << shift)


def _eval_binary_factory_upper(fac: Any, r_in: Fraction) -> tuple[Fraction, Fraction]:
    """Evaluate `BinaryFactory` at `r_in`, quantizing upward relatively when bitlength grows."""
    if r_in == 0:
        return Fraction(1, 1), Fraction(0, 1)
    if r_in >= Fraction(1, 2):
        raise ValueError(f"BINARY-FACTORY-INPUT-OUT-OF-RANGE: r_in={r_in} must lie in [0, 1/2)")
    sig = 24 if (fac.r + fac.k) > 10 else 48
    r_eval = _quantize_up(r_in, sig_bits=sig)
    if r_eval >= Fraction(1, 2):
        r_eval = min(Fraction(1, 2) - Fraction(1, 1 << 48), r_in)
    contract, _ = fac.evaluate_at_p(r_eval)
    return (
        _quantize_down(contract.acceptance_lower, 48),
        min(Fraction(1, 1), _quantize_up(contract.conditional_infidelity_upper, 48)),
    )


def bayes_batch_contract(
    *,
    p_acc_dist_1: Fraction,
    eps_dist_1: Fraction,
    eps_cliff: Fraction,
    k_blk: int,
) -> tuple[Fraction, Fraction]:
    """Exact Theorem F1-1-v2 multi-block Bayes & batch-correlation bounds."""
    if k_blk < 1:
        raise ValueError(f"k_blk must be >= 1, got {k_blk}")
    tilde_cliff = min(Fraction(1, 1), max(Fraction(0, 1), eps_cliff))
    p_acc_b = _quantize_down(p_acc_dist_1 ** k_blk, 48)
    eps_dist_b = min(Fraction(1, 1), _quantize_up(Fraction(1, 1) - (Fraction(1, 1) - eps_dist_1) ** k_blk, 48))
    p_acc = _quantize_down((Fraction(1, 1) - tilde_cliff) * p_acc_b, 48)
    denom = p_acc + tilde_cliff
    if denom == 0:
        return Fraction(0, 1), Fraction(1, 1)
    eps_batch = min(Fraction(1, 1), _quantize_up(_frac_div(p_acc * eps_dist_b + tilde_cliff, denom), 48))
    return p_acc, eps_batch


def stage0_seed_contract(
    seed_spec: dict[str, Any],
    p: Fraction,
    *,
    noise: str = "depolarizing",
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Certify Track F4 Stage-0 |T> seed (either `d0_injection` or verified `soft_d3_twirled`)."""
    _reject_floats(seed_spec, "stage0_seed")
    mode = str(seed_spec.get("mode", "d0_injection"))
    handoff_qubits = _nonneg_int(seed_spec.get("handoff_qubits", 0), "stage0.handoff_qubits")
    handoff_ticks = _nonneg_int(seed_spec.get("handoff_ticks", 0), "stage0.handoff_ticks")
    handoff_err = Fraction(0, 1) if p == 0 else _nonneg_rat(seed_spec.get("handoff_error_exact", "0"), "stage0.handoff_error_exact")

    if mode == "uhr_convolved_injection":
        from ftqc_uhr_gadgets.convolved_seed import verify_uhr_convolved_injection

        if "code" not in seed_spec or "coupling_polys" not in seed_spec:
            raise ValueError("STAGE0-UHR-CONVOLVED-MISSING: uhr_convolved_injection requires 'code' and 'coupling_polys'")
        conv = verify_uhr_convolved_injection(
            seed_spec["code"],
            seed_spec["coupling_polys"],
            pair_program=tuple(tuple(int(x) for x in p_item) for p_item in seed_spec.get("pair_program", ())),
            single_program=tuple(int(x) for x in seed_spec.get("single_program", (0,))),
            sector=str(seed_spec.get("sector", "Z")),
            drop_sz_blocks=tuple(int(x) for x in seed_spec.get("drop_sz_blocks", ())),
            stage0_spec=seed_spec.get("underlying_stage0_seed", seed_spec.get("stage0_spec")),
            physical_p=p,
            noise=noise,
            check_temporal_complex=bool(seed_spec.get("check_temporal_complex", False)),
        )
        u_seed = conv["underlying_stage0_seed"]
        out_seed = {
            "mode": "uhr_convolved_injection",
            "circuit": f"convolved:{conv['code']}",
            "r_in_exact": str(u_seed["r_in_exact"]),
            "r_in_upper": str(u_seed["r_in_upper"]),
            "accept_prob_lower_exact": str(conv["accept_prob_lower_exact"]),
            "stage0_qubits_per_seed": int(conv["stage0_qubits_per_seed"]) + handoff_qubits,
            "attempt_ticks": int(conv["attempt_ticks"]),
            "handoff_ticks": max(int(conv["handoff_ticks"]), handoff_ticks),
            "handoff_error_exact": str(u_seed["handoff_error_exact"]),
            "retry_cap_stage0": int(conv["retry_cap_stage0"]),
            "retry_exhaustion_per_seed": str(conv["retry_exhaustion_per_seed"]),
            "convolved_port_overhead_qubits": int(conv["port_overhead_qubits"]),
            "convolved_merged_n": int(conv["merged_n"]),
        }
        if "receipt_sha256" in u_seed:
            out_seed["receipt_sha256"] = u_seed["receipt_sha256"]
        return out_seed

    if p > 0 and handoff_ticks == 0 and handoff_qubits == 0:
        # Require explicit nonzero handoff cost when injecting into encoded qLDPC unless folded explicitly
        explicit_free = bool(seed_spec.get("direct_block_port", False))
        if not explicit_free:
            raise ValueError(
                "STAGE0-HANDOFF-UNCOSTED: non-zero noise requires explicit stage0 handoff_qubits/handoff_ticks"
            )

    if mode == "d0_injection":
        d0 = _pos_int(seed_spec.get("d0", 3), "stage0.d0")
        inj = certify_surface_t_injection(
            d0, p, noise=noise, noise_rates=noise_rates, peierls_options=peierls_options
        )
        r_in = Fraction(inj["injection_error_exact"])
        return {
            "mode": "d0_injection",
            "d0": d0,
            "r_in_exact": f"{r_in.numerator}/{r_in.denominator}",
            "r_in_upper": str(up(r_in, SIG)),
            "accept_prob_lower_exact": "1/1",
            "stage0_qubits_per_seed": int(inj["physical_qubits"]) + handoff_qubits,
            "attempt_ticks": int(inj["ticks"]),
            "handoff_ticks": handoff_ticks,
            "handoff_error_exact": f"{handoff_err.numerator}/{handoff_err.denominator}",
            "retry_cap_stage0": 1,
            "retry_exhaustion_per_seed": "0/1",
        }

    if mode == "soft_d3_twirled":
        if p == 0:
            return {
                "mode": "soft_d3_twirled",
                "circuit": str(seed_spec.get("circuit", "decode-twirled")),
                "r_in_exact": "0/1",
                "r_in_upper": "0",
                "accept_prob_lower_exact": "1/1",
                "stage0_qubits_per_seed": 15 + handoff_qubits,
                "attempt_ticks": 87,
                "handoff_ticks": handoff_ticks,
                "handoff_error_exact": "0/1",
                "retry_cap_stage0": _pos_int(seed_spec.get("retry_cap_stage0", 1), "stage0.retry_cap_stage0"),
                "retry_exhaustion_per_seed": "0/1",
            }
        rec_path = seed_spec.get("receipt_path")
        raw_rec = seed_spec.get("delivery_receipt")
        if raw_rec is None and isinstance(rec_path, str):
            raw_text = Path(rec_path).read_text(encoding="utf-8")
            raw_rec = json.loads(raw_text, parse_float=lambda t: (_ for _ in ()).throw(ValueError(f"float {t!r}")))
        if not isinstance(raw_rec, dict):
            raise ValueError("STAGE0-SOFTD3-MISSING: soft_d3_twirled requires verified receipt_path or delivery_receipt")
        rec_obj = raw_rec.get("receipt", raw_rec)
        if rec_obj.get("schema") != "ftqc-soft-d3-1":
            raise ValueError(f"STAGE0-SOFTD3-INVALID: expected ftqc-soft-d3-1 receipt, got {rec_obj.get('schema')!r}")
        rec_p = parse_exact_probability(rec_obj["physical_p"], allow_zero=True, allow_one=False, max_half=True)
        if rec_p != p:
            raise ValueError(f"NOISE-RATE-MISMATCH: soft-d3 receipt physical_p={rec_p} != {p}")
        expected_sha = seed_spec.get("receipt_sha256")
        canon_rec = json.dumps(rec_obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
        actual_sha = hashlib.sha256(canon_rec).hexdigest()
        if expected_sha and actual_sha != expected_sha:
            raise ValueError(f"STAGE0-SOFTD3-HASH-MISMATCH: expected {expected_sha}, got {actual_sha}")

        port = rec_obj.get("output")
        if not isinstance(port, dict) or port.get("twirl") is None:
            raise ValueError("STAGE0-SOFTD3-UNTWIRLED: soft-d3 cultivation requires explicit twirled port")
        acc = Fraction(*(int(x, 16) for x in rec_obj["acceptance_hex"]))
        bad = Fraction(*(int(x, 16) for x in rec_obj["joint_wrong_hex"]))
        if acc <= 0:
            raise ValueError("STAGE0-SOFTD3-ZERO-ACCEPTANCE: acceptance <= 0")
        r_in = _frac_div(bad, acc)
        k_s0 = _pos_int(seed_spec.get("retry_cap_stage0", 8), "stage0.retry_cap_stage0")
        exh_s0 = (Fraction(1, 1) - acc) ** k_s0
        sites = _pos_int(int(port["sites_reserved"]), "soft_d3.sites_reserved")
        att_ticks = _pos_int(int(port["attempt_ticks"]), "soft_d3.attempt_ticks")
        return {
            "mode": "soft_d3_twirled",
            "circuit": str(rec_obj["circuit"]),
            "receipt_sha256": actual_sha,
            "r_in_exact": f"{r_in.numerator}/{r_in.denominator}",
            "r_in_upper": str(up(r_in, SIG)),
            "accept_prob_lower_exact": f"{acc.numerator}/{acc.denominator}",
            "stage0_qubits_per_seed": sites + handoff_qubits,
            "attempt_ticks": att_ticks,
            "handoff_ticks": handoff_ticks,
            "handoff_error_exact": f"{handoff_err.numerator}/{handoff_err.denominator}",
            "retry_cap_stage0": k_s0,
            "retry_exhaustion_per_seed": f"{exh_s0.numerator}/{exh_s0.denominator}",
        }

    raise ValueError(f"Unknown Stage-0 seed mode {mode!r}; expected 'd0_injection', 'soft_d3_twirled', or 'uhr_convolved_injection'")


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

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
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


def two_block_automorphism_perms(
    circuit: Any,
    problem: Any,
    code_spec: Any,
    sector: str,
    *,
    max_group_size: int = 512,
    code_generators: Any = None,
) -> list[list[int]]:
    """Return verified diagonal automorphism permutations for arbitrary 2-block CNOT CSS circuits."""
    from ftqc_uhr_gadgets.two_block_automorphisms import two_block_automorphism_perms as _impl

    return _impl(
        circuit,
        problem,
        code_spec,
        sector,
        max_group_size=max_group_size,
        code_generators=code_generators,
    )


def bb_two_block_automorphism_perms(
    circuit: Any,
    problem: Any,
    code_spec: Any,
    sector: str,
) -> list[list[int]]:
    """Return diagonal BB translational automorphism permutations (dx=1, dy=1) for 2-block CNOT circuits."""
    from ftqc_codes import codes as fc_codes
    from ftqc_decoders.cluster_cert import RefusalError

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise RefusalError("INVALID-BB-CODE", f"Expected BB code, got {getattr(code, 'name', code_spec)!r}")
    return two_block_automorphism_perms(circuit, problem, code, sector)


def _certify_single_stage_binary(
    *,
    fac_name: str,
    r_in: Fraction,
    cnot2_ler: Fraction,
    mem_ler: Fraction,
    block_n: int,
    block_k: int,
    cnot2_ticks: int,
    mem_ticks: int,
    seed_info: dict[str, Any],
    bridge_ler: Fraction,
    bridge_qubits: int,
    bridge_ticks: int,
    p: Fraction,
) -> dict[str, Any]:
    fac = get_catalog_factory(fac_name)
    if not hasattr(fac, "evaluate_at_p"):
        raise ValueError(f"Catalog factory {fac_name!r} is not a BinaryFactory")
    target_kind, k_out_inst, _label = _CATALOG_TARGET_INFO[fac_name]
    p_acc1, eps1 = _eval_binary_factory_upper(fac, r_in)

    n_wires_active = fac.k + fac.r
    n_blocks = n_wires_active + 1  # +1 shared ancilla/input-prep qLDPC block
    # Conservatively bound each PPR / stabilizer gate across blocks by 1 transversal CNOT window per non-zero parity check + CNOT conversion depth
    n_cnot2_wins = max(fac.n, sum(int(row).bit_count() for row in tuple(fac.output_rows) + tuple(fac.check_rows)))
    t_seed = int(seed_info["attempt_ticks"]) + int(seed_info["handoff_ticks"])
    n_stages_time = max(1, fac.n)
    t_batch_phys = max(1, t_seed + n_cnot2_wins * cnot2_ticks + bridge_ticks)
    n_mem_wins = n_blocks * _ceil_int_div(t_batch_phys, mem_ticks)

    handoff_err = _nonneg_rat(seed_info["handoff_error_exact"], "handoff_error_exact")
    exh_s0 = _nonneg_rat(seed_info["retry_exhaustion_per_seed"], "retry_exhaustion_per_seed")
    n_seeds_batch = fac.n * block_k

    eps_cliff = Fraction(0, 1) if p == 0 else (
        n_cnot2_wins * cnot2_ler
        + n_mem_wins * mem_ler
        + n_seeds_batch * (handoff_err + exh_s0)
        + bridge_ler
    )
    p_acc_b, eps_batch = bayes_batch_contract(
        p_acc_dist_1=p_acc1, eps_dist_1=eps1, eps_cliff=eps_cliff, k_blk=block_k
    )

    k_s0 = int(seed_info.get("retry_cap_stage0", 1))
    # Parallel Stage-0 cultivation banks feed `fac.n` input streams per tick-slot or concurrently
    s0_ports_parallel = _pos_int(k_s0 * fac.k if fac.k >= 1 else k_s0, "s0_ports")
    unit_qubits = n_blocks * block_n + s0_ports_parallel * int(seed_info["stage0_qubits_per_seed"]) + bridge_qubits
    outputs_per_batch = k_out_inst * block_k

    return {
        "catalog_name": fac_name,
        "target_kind": target_kind,
        "blocks_used": n_blocks,
        "block_n": block_n,
        "block_k": block_k,
        "outputs_per_batch": outputs_per_batch,
        "correlation_mode": "BATCH_CORRELATED",
        "batch_correlated": True,
        "n_cnot2_windows": n_cnot2_wins,
        "n_mem_windows": n_mem_wins,
        "unit_qubits": unit_qubits,
        "unit_ticks": t_batch_phys,
        "accept_prob_lower_exact": f"{p_acc_b.numerator}/{p_acc_b.denominator}",
        "accept_prob_lower": str(up(p_acc_b, SIG)),
        "output_error_exact": f"{eps_batch.numerator}/{eps_batch.denominator}",
        "output_error_upper": str(up(eps_batch, SIG)),
        "output_error_sci": sci(eps_batch, 6),
        "p_acc_dist_single": f"{p_acc1.numerator}/{p_acc1.denominator}",
        "eps_dist_single": f"{eps1.numerator}/{eps1.denominator}",
        "eps_cliff_exact": f"{eps_cliff.numerator}/{eps_cliff.denominator}",
    }


def certify_qldpc_transversal_cnot_distill(
    spec: dict[str, Any],
    *,
    cnot2_ler_exact: Fraction | str | None,
    mem_ler_exact: Fraction | str,
    block_n: int,
    block_k: int,
    cnot2_ticks: int,
    mem_ticks: int,
    strict: bool = True,
) -> dict[str, Any]:
    """Certify Track F1 / Track F3 multi-block transversal-CNOT batched distillation on CSS qLDPC blocks."""
    _reject_floats(spec, "qldpc_transversal_cnot_distill")
    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    noise = str(spec.get("noise", "depolarizing"))
    if strict and bool(spec.get("disable_k_blk_batch_exponent", False)) and block_k > 1:
        raise ValueError("UNBATCHED-F1-FORBIDDEN: k_blk > 1 batching requires exact F1-1-v2 p_acc^k_blk & 1-(1-eps)^k_blk")

    if p > 0 and cnot2_ler_exact is None:
        raise ValueError(
            "NAIVE-2X-CNOT-FORBIDDEN: Track F1/F3 requires explicit 2-block transversal-CNOT cluster_cert bound (not 2*eps_mem)"
        )
    cnot2_ler = Fraction(0, 1) if cnot2_ler_exact is None else _nonneg_rat(cnot2_ler_exact, "cnot2_ler_exact")
    mem_ler = _nonneg_rat(mem_ler_exact, "mem_ler_exact")
    _pos_int(block_n, "block_n")
    _pos_int(block_k, "block_k")
    _pos_int(cnot2_ticks, "cnot2_ticks")
    _pos_int(mem_ticks, "mem_ticks")

    seed_spec = dict(spec.get("stage0_seed", {"mode": "d0_injection", "d0": 3, "handoff_qubits": 0 if p == 0 else 16, "handoff_ticks": 0 if p == 0 else 8, "handoff_error_exact": "0"}))
    seed_info = stage0_seed_contract(seed_spec, p, noise=noise)
    r_in = _nonneg_rat(seed_info["r_in_exact"], "seed.r_in_exact")

    bridge_qubits = _nonneg_int(spec.get("bridge_qubits", 0), "bridge_qubits")
    bridge_ticks = _nonneg_int(spec.get("bridge_ticks", 0), "bridge_ticks")
    bridge_ler = Fraction(0, 1) if p == 0 else _nonneg_rat(spec.get("bridge_error_exact", "0"), "bridge_error_exact")

    cat = str(spec.get("catalog_name", spec.get("preset", "cube_8_3_2_ccz")))
    if cat in _NAMED_TWO_STAGE_PRESETS or ("stage1_catalog" in spec and "stage2_catalog" in spec):
        if cat in _NAMED_TWO_STAGE_PRESETS:
            s1_name, s2_name = _NAMED_TWO_STAGE_PRESETS[cat]
        else:
            s1_name, s2_name = str(spec["stage1_catalog"]), str(spec["stage2_catalog"])
        s1 = _certify_single_stage_binary(
            fac_name=s1_name,
            r_in=r_in,
            cnot2_ler=cnot2_ler,
            mem_ler=mem_ler,
            block_n=block_n,
            block_k=block_k,
            cnot2_ticks=cnot2_ticks,
            mem_ticks=mem_ticks,
            seed_info=seed_info,
            bridge_ler=Fraction(0, 1),
            bridge_qubits=0,
            bridge_ticks=0,
            p=p,
        )
        if s1["target_kind"] != "t":
            raise ValueError(f"Two-stage Stage 1 {s1_name!r} must output 't', got {s1['target_kind']!r}")
        r_s1 = _nonneg_rat(s1["output_error_exact"], "s1.output_error_exact")
        if r_s1 >= Fraction(1, 2):
            raise ValueError(f"STAGE1-TOO-NOISY: Stage-1 output error {r_s1} >= 1/2")
        s2_fac = get_catalog_factory(s2_name)
        n_s1_batches = _ceil_int_div(s2_fac.n, int(_CATALOG_TARGET_INFO[s1_name][1]))
        # Stage 2 consumes clean batches from Stage 1 (no extra Stage-0 ports inside Stage 2)
        s2_seed = {
            "mode": "stage1_distill",
            "attempt_ticks": int(s1["unit_ticks"]),
            "handoff_ticks": 0,
            "handoff_error_exact": "0/1",
            "stage0_qubits_per_seed": 0,
            "retry_cap_stage0": 1,
            "retry_exhaustion_per_seed": "0/1",
        }
        s2 = _certify_single_stage_binary(
            fac_name=s2_name,
            r_in=r_s1,
            cnot2_ler=cnot2_ler,
            mem_ler=mem_ler,
            block_n=block_n,
            block_k=block_k,
            cnot2_ticks=cnot2_ticks,
            mem_ticks=mem_ticks,
            seed_info=s2_seed,
            bridge_ler=bridge_ler,
            bridge_qubits=bridge_qubits,
            bridge_ticks=bridge_ticks,
            p=p,
        )
        # Charge Stage-1 rejection exhaustion / serial duration cleanly
        p1_acc = _nonneg_rat(s1["accept_prob_lower_exact"], "s1.accept_prob_lower_exact")
        k_s1_retry = _pos_int(spec.get("stage1_retry_cap", 4), "stage1_retry_cap")
        exh_s1 = Fraction(0, 1) if p == 0 else n_s1_batches * ((Fraction(1, 1) - p1_acc) ** k_s1_retry)
        stage2_hold_err = (
            Fraction(n_s1_batches * _ceil_int_div(int(s2["unit_ticks"]), mem_ticks), 1) * mem_ler
            if (p > 0 and bool(spec.get("stage2_staged_prep", False)))
            else Fraction(0, 1)
        )
        eps_s2 = min(Fraction(1, 1), _nonneg_rat(s2["output_error_exact"], "s2.eps") + exh_s1 + stage2_hold_err)
        p_acc_final = _nonneg_rat(s2["accept_prob_lower_exact"], "s2.p_acc")
        unit_qubits = max(int(s2["unit_qubits"]), k_s1_retry * int(s1["unit_qubits"]) + int(s2["unit_qubits"]))
        unit_ticks = int(s1["unit_ticks"]) + int(s2["unit_ticks"])
        return {
            "schema": "ftqc_qldpc_factory-1",
            "scheme": str(spec.get("scheme", "qldpc-transversal-cnot-distill")),
            "preset": cat,
            "two_stage": True,
            "stage1": s1,
            "stage2": s2,
            "stage0_seed": seed_info,
            "target_kind": s2["target_kind"],
            "blocks_used": int(s1["blocks_used"]) + int(s2["blocks_used"]),
            "block_n": block_n,
            "block_k": block_k,
            "outputs_per_batch": int(s2["outputs_per_batch"]),
            "correlation_mode": "BATCH_CORRELATED",
            "batch_correlated": True,
            "unit_qubits": unit_qubits,
            "unit_ticks": unit_ticks,
            "accept_prob_lower_exact": f"{p_acc_final.numerator}/{p_acc_final.denominator}",
            "accept_prob_lower": str(up(p_acc_final, SIG)),
            "output_error_exact": f"{eps_s2.numerator}/{eps_s2.denominator}",
            "output_error_upper": str(up(eps_s2, SIG)),
            "output_error_sci": sci(eps_s2, 6),
        }

    if cat not in _CATALOG_TARGET_INFO:
        raise ValueError(f"Unknown qLDPC distillation catalog {cat!r}; available: {sorted(_CATALOG_TARGET_INFO) + sorted(_NAMED_TWO_STAGE_PRESETS)}")

    s1 = _certify_single_stage_binary(
        fac_name=cat,
        r_in=r_in,
        cnot2_ler=cnot2_ler,
        mem_ler=mem_ler,
        block_n=block_n,
        block_k=block_k,
        cnot2_ticks=cnot2_ticks,
        mem_ticks=mem_ticks,
        seed_info=seed_info,
        bridge_ler=bridge_ler,
        bridge_qubits=bridge_qubits,
        bridge_ticks=bridge_ticks,
        p=p,
    )
    return {
        "schema": "ftqc_qldpc_factory-1",
        "scheme": str(spec.get("scheme", "qldpc-transversal-cnot-distill")),
        "catalog_name": cat,
        "two_stage": False,
        "stage0_seed": seed_info,
        **s1,
    }


def certify_qldpc_3d_tricycle_factory(
    spec: dict[str, Any],
    *,
    window_ler_x: Fraction | str,
    window_ler_z: Fraction | str,
    t_cl_x: int,
    t_cl_z: int,
    window_ticks_x: int,
    window_ticks_z: int,
    bridge_ler_exact: Fraction | str,
    bridge_qubits: int,
    bridge_ticks: int,
    strict: bool = True,
) -> dict[str, Any]:
    """Certify Track F2 circuit-level 3D tricycle (L>=3 `[2,1,2]_X`) or flagged `rm15` CCZ factory."""
    _reject_floats(spec, "qldpc_3d_tricycle_ccz")
    if spec.get("heuristic_formula") or "0.1" in str(spec.get("magic_formula", "")) or "10*" in str(spec.get("magic_formula", "")):
        raise ValueError("HEURISTIC-FORMULA-FORBIDDEN: heuristic (10*p)^d formulas prohibited under ftqc_algo_cert-4")

    p = parse_exact_probability(spec["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    if p > 0 and (t_cl_x < 1 or t_cl_z < 1):
        raise ValueError(
            f"INSUFFICIENT-CIRCUIT-TCL: Track F2 requires certified circuit t_cl >= 1 in both sectors (got X={t_cl_x}, Z={t_cl_z})"
        )

    w_x = _nonneg_rat(window_ler_x, "window_ler_x")
    w_z = _nonneg_rat(window_ler_z, "window_ler_z")
    _pos_int(window_ticks_x, "window_ticks_x")
    _pos_int(window_ticks_z, "window_ticks_z")
    b_ler = Fraction(0, 1) if p == 0 else _nonneg_rat(bridge_ler_exact, "bridge_ler_exact")
    _nonneg_int(bridge_qubits, "bridge_qubits")
    _nonneg_int(bridge_ticks, "bridge_ticks")

    kind = str(spec.get("factory_kind", "tricycle_3d"))
    if kind == "tricycle_3d":
        L = _pos_int(spec.get("L", 3), "tricycle.L")
        fanout_m = _pos_int(spec.get("fanout_m", 2), "tricycle.fanout_m")
        if L < 3 and p > 0:
            raise ValueError(f"INSUFFICIENT-CIRCUIT-TCL: 3D tricycle requires L >= 3 (got L={L}, d_Z=2)")
        tri = load_swapped_tricycle_css(L, L, L, fanout_m=fanout_m)
        wit = verify_css_transversal_ccz(
            tri["hx"], tri["hz"], tri["lx"], tri["lz"], tri["n"],
            tri["hx"], tri["hz"], tri["lx"], tri["lz"], tri["n"],
            tri["hx"], tri["hz"], tri["lx"], tri["lz"], tri["n"],
            tri["triples"],
            require_complete=True,
            require_depth1=True,
            raise_on_fail=True,
        )
        n_blocks = 7
        outputs_per_batch = 2
        unit_phys_per_block = tri["n"] + len(tri["hx"]) + len(tri["hz"])
        # Prep + fan-out + depth-1 CCZ + metacheck SE + gauge collapse + bridge windows
        n_win_x = _pos_int(spec.get("n_windows_x", 7), "n_windows_x")
        n_win_z = _pos_int(spec.get("n_windows_z", 7), "n_windows_z")
        t_batch = max(1, max(window_ticks_x, window_ticks_z) + 4 + bridge_ticks)
    elif kind == "rm15_color":
        audit = audit_code_transversal_ccz("rm15", require_depth1=True)
        if not audit["has_transversal_ccz"]:
            raise ValueError(f"{audit['error_code']}: rm15 failed J8 verification")
        wit = audit
        n_blocks = 3
        outputs_per_batch = 1
        unit_phys_per_block = 15 + 4 + 10
        n_win_x = _pos_int(spec.get("n_windows_x", 3), "n_windows_x")
        n_win_z = _pos_int(spec.get("n_windows_z", 3), "n_windows_z")
        t_batch = max(1, max(window_ticks_x, window_ticks_z) + 2 + bridge_ticks)
    else:
        raise ValueError(f"Unknown Track F2 factory_kind {kind!r}; expected 'tricycle_3d' or 'rm15_color'")

    eps_batch = Fraction(0, 1) if p == 0 else min(
        Fraction(1, 1),
        n_win_x * w_x + n_win_z * w_z + outputs_per_batch * b_ler,
    )
    unit_qubits = n_blocks * unit_phys_per_block + bridge_qubits

    return {
        "schema": "ftqc_qldpc_factory-1",
        "scheme": "qldpc-3d-tricycle-ccz",
        "factory_kind": kind,
        "target_kind": "ccz",
        "blocks_used": n_blocks,
        "outputs_per_batch": outputs_per_batch,
        "correlation_mode": "BATCH_CORRELATED",
        "batch_correlated": True,
        "t_cl_x": t_cl_x,
        "t_cl_z": t_cl_z,
        "witness_sha256": wit["witness_sha256"],
        "max_deg": wit["max_deg"],
        "unit_qubits": unit_qubits,
        "unit_ticks": t_batch,
        "accept_prob_lower_exact": "1/1",
        "accept_prob_lower": "1",
        "output_error_exact": f"{eps_batch.numerator}/{eps_batch.denominator}",
        "output_error_upper": str(up(eps_batch, SIG)),
        "output_error_sci": sci(eps_batch, 6),
    }
