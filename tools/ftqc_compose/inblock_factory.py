"""Closed-box rational magic-factory contracts for Pinnacle In-Block & Oratomic 5-Block CCZ engines.

Strictly zero IEEE-754 float or complex literals/conversions (`Fraction` and `int` only).
Placed alongside `ftqc_compose.surface_magic_factory` so `ftqc_magic` package sources
and its SHA-pinned `examples/*.receipt.json` receipts remain untouched.

Frozen Phase 4 controls:
  - `N4-a` (`ZERO-ERROR-AND-SINGLE-UNIT`): `p=0 -> output_error == 0`, exact 15-to-1 `35 p^3` match.
  - `B4-a` (`CULTIVATION-ESCAPE-GAP`): uncertified cultivation refused when `strict=True`;
    explicitly segregated as `parametric_cultivation_estimate` when `strict=False`.
  - `B4-b` (`BATCH-CORRELATION-MISMATCH`): mislabeled `batch_correlated` tag refused cleanly.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from ftqc_codes import codes, gf2
from ftqc_decoders.dem import parse_exact_probability
from ftqc_magic import get_catalog_factory


class InBlockFactoryRefusal(ValueError):
    """Explicit refusal carrying a structured Phase 4 / magic-factory error code."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code


def _frac_str(val: Fraction) -> str:
    return f"{val.numerator}/{val.denominator}"


def _reject_float_input(val: Any, name: str) -> Fraction:
    if isinstance(val, (float, complex)):
        raise InBlockFactoryRefusal("FLOAT-INPUT-FORBIDDEN", f"{name}: IEEE-754 float {val!r} forbidden")
    if isinstance(val, Fraction):
        p = val
    elif isinstance(val, (int, str)):
        if val == 0 or val == "0" or val == "0/1":
            return Fraction(0, 1)
        p = parse_exact_probability(val, allow_zero=True, allow_one=False, max_half=True)
    else:
        raise InBlockFactoryRefusal("INVALID-PROBABILITY", f"{name}: unsupported type {type(val).__name__}")
    if p < Fraction(0, 1) or p >= Fraction(1, 2):
        raise InBlockFactoryRefusal("INVALID-PROBABILITY", f"{name} must lie in [0, 1/2), got {p}")
    return p


def _code_k(code: codes.CSSCode) -> int:
    return code.n - gf2.rank(code.hx) - gf2.rank(code.hz)


def rm15_to_1_exact(p_in: Fraction | str | int) -> tuple[Fraction, Fraction, int]:
    """Return `(accept_prob_exact, cond_output_error_exact, leading_order_coeff)` for Bravyi-Haah 15-to-1."""
    p = _reject_float_input(p_in, "p_in")
    if p == 0:
        return Fraction(1, 1), Fraction(0, 1), 35
    bk15 = get_catalog_factory("bk_15_1_3_t")
    c = bk15.to_source_contract(p, mode="postselect")
    return c.acceptance_lower, c.conditional_infidelity_upper, int(c.leading_order_coeff or 35)


def ccz_batch_8t_exact(p_in: Fraction | str | int) -> tuple[Fraction, Fraction, int]:
    """Return `(accept_prob_exact, cond_output_error_exact, leading_order_coeff)` for 8T->CCZ (`cube_8_3_2_ccz`)."""
    p = _reject_float_input(p_in, "p_in")
    if p == 0:
        return Fraction(1, 1), Fraction(0, 1), 28
    fac = get_catalog_factory("cube_8_3_2_ccz")
    c = fac.to_source_contract(p, mode="postselect")
    return c.acceptance_lower, c.conditional_infidelity_upper, int(c.leading_order_coeff or 28)


def _enforce_magic_source_and_correlation(
    *,
    magic_source: str,
    batch_correlated: bool,
    expected_batch_correlated: bool,
    strict: bool,
) -> tuple[str, bool]:
    src = str(magic_source).strip()
    if src == "parametric_cultivation":
        if strict:
            raise InBlockFactoryRefusal(
                "CULTIVATION-ESCAPE-GAP",
                "Uncertified parametric cultivation has no all-order escape bound; set strict=False for non-certified exploration or use certified_distillation.",
            )
        evidence_kind = "parametric_cultivation_estimate"
        certified = False
    elif src == "certified_distillation":
        evidence_kind = "certified_rational_distillation"
        certified = True
    else:
        raise InBlockFactoryRefusal("UNKNOWN-MAGIC-SOURCE", f"Unsupported magic_source {magic_source!r}")

    if type(batch_correlated) is not bool:
        raise InBlockFactoryRefusal("BATCH-CORRELATION-MISMATCH", "batch_correlated must be an explicit bool")
    if batch_correlated != expected_batch_correlated:
        raise InBlockFactoryRefusal(
            "BATCH-CORRELATION-MISMATCH",
            f"Protocol requires batch_correlated={expected_batch_correlated}, got {batch_correlated}",
        )
    return evidence_kind, certified


def pinnacle_magic_engine_contract(
    code_name: str,
    *,
    p_phys: Fraction | str | int,
    distillation_protocol: str = "15_to_1",
    magic_source: str = "certified_distillation",
    batch_correlated: bool = False,
    strict: bool = True,
) -> dict[str, Any]:
    """Construct exact rational accounting for a Pinnacle in-block cyclic/LP magic engine.

    In Pinnacle's seed-port architecture, distillation inputs occupy logical slots within the
    high-rate LP/GB memory block plus one ancilla seed-bus register, eliminating large external
    2D surface-code factory islands.
    """
    p = _reject_float_input(p_phys, "p_phys")
    code = codes.load(code_name)
    k = _code_k(code)
    proto = str(distillation_protocol).strip()
    if proto == "15_to_1":
        expected_corr = False
        acc, err_out, lead = rm15_to_1_exact(p)
        outputs_per_batch = 1
        unit_ticks = 15
    elif proto == "ccz_batch_8t":
        expected_corr = True
        acc, err_out, lead = ccz_batch_8t_exact(p)
        outputs_per_batch = 1
        unit_ticks = 8
    else:
        raise InBlockFactoryRefusal("UNKNOWN-PROTOCOL", f"Unsupported protocol {distillation_protocol!r}")

    evidence_kind, certified = _enforce_magic_source_and_correlation(
        magic_source=magic_source,
        batch_correlated=batch_correlated,
        expected_batch_correlated=expected_corr,
        strict=strict,
    )

    if not certified:
        # Parametric cultivation estimate explicitly scaled at d_T=3 leading circuit coefficient (non-certified)
        err_out = Fraction(0, 1) if p == 0 else min(Fraction(1, 1), 16 * (p**3))
        acc = Fraction(1, 1) if p == 0 else max(Fraction(1, 10**9), Fraction(1, 1) - 100 * p)

    # Pinnacle in-block magic: 1 data qLDPC block + dedicated seed-port/injection register (max(2*n//max(k,1), 16))
    data_qubits = code.n
    factory_qubits = max(16, (code.n + max(1, k) - 1) // max(1, k))
    q_peak = data_qubits + factory_qubits
    fac_share = Fraction(factory_qubits, q_peak)

    return {
        "schema": "ftqc_inblock_magic-1",
        "architecture": "pinnacle_inblock_magic",
        "code": code.name,
        "n": code.n,
        "k": k,
        "distillation_protocol": proto,
        "magic_source": magic_source,
        "evidence_kind": evidence_kind,
        "certified": certified,
        "batch_correlated": batch_correlated,
        "outputs_per_batch": outputs_per_batch,
        "p_phys_exact": _frac_str(p),
        "accept_prob_lower_exact": _frac_str(acc),
        "output_error_exact": _frac_str(err_out),
        "leading_order_coeff": lead,
        "data_qubits": data_qubits,
        "factory_qubits": factory_qubits,
        "Q_peak": q_peak,
        "factory_share_exact": _frac_str(fac_share),
        "unit_ticks": unit_ticks,
    }


def oratomic_five_block_ccz_contract(
    code_name: str,
    *,
    p_phys: Fraction | str | int,
    rounds: int | None = None,
    magic_source: str = "certified_distillation",
    batch_correlated: bool = True,
    strict: bool = True,
) -> dict[str, Any]:
    """Construct exact rational accounting for Oratomic's 5-block Mitten / cyclic-LP transversal CCZ engine."""
    p = _reject_float_input(p_phys, "p_phys")
    code = codes.load(code_name)
    k = _code_k(code)
    evidence_kind, certified = _enforce_magic_source_and_correlation(
        magic_source=magic_source,
        batch_correlated=batch_correlated,
        expected_batch_correlated=True,
        strict=strict,
    )
    acc, err_out, lead = ccz_batch_8t_exact(p)
    if not certified:
        err_out = Fraction(0, 1) if p == 0 else min(Fraction(1, 1), 16 * (p**3))
        acc = Fraction(1, 1) if p == 0 else max(Fraction(1, 10**9), Fraction(1, 1) - 100 * p)

    # 3 blocks hold the shared transversal CCZ operands + 1 block factory staging + 1 block readout/compute
    # (or 2 compute blocks + 3 magic-CCZ blocks -> total 5 qLDPC blocks + minimal ancilla port bridge)
    num_blocks = 5
    data_qubits = 2 * code.n
    bridge_qubits = max(8, min(32, 2 * k))
    factory_qubits = 3 * code.n + bridge_qubits
    q_peak = data_qubits + factory_qubits
    fac_share = Fraction(factory_qubits, q_peak)
    eff_rounds = rounds if rounds is not None else 6

    return {
        "schema": "ftqc_inblock_magic-1",
        "architecture": "oratomic_five_block_ccz",
        "code": code.name,
        "n": code.n,
        "k": k,
        "num_blocks": num_blocks,
        "magic_source": magic_source,
        "evidence_kind": evidence_kind,
        "certified": certified,
        "batch_correlated": batch_correlated,
        "outputs_per_batch": k,
        "p_phys_exact": _frac_str(p),
        "accept_prob_lower_exact": _frac_str(acc),
        "output_error_exact": _frac_str(err_out),
        "leading_order_coeff": lead,
        "data_qubits": data_qubits,
        "factory_qubits": factory_qubits,
        "bridge_qubits": bridge_qubits,
        "Q_peak": q_peak,
        "factory_share_exact": _frac_str(fac_share),
        "unit_ticks": eff_rounds,
    }
