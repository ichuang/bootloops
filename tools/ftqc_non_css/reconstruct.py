"""Rebuild a non-CSS fault model from its registry parameters."""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from typing import Any


@lru_cache(maxsize=128)
def _reconstruct_non_css_model_cached(
    code_name: str,
    model_scope: str,
    prior_p_str: str,
    d_lb_input: int,
    nr_items: tuple[tuple[str, str], ...] | None,
    af_items: tuple[tuple[str, str], ...] | None,
    include_observables: bool,
) -> tuple[Any, Any, int, dict[str, Any]]:
    from ftqc_non_css.bundle_dem import FaultBundleModel
    from ftqc_non_css.roster import get_code
    from ftqc_non_css.schedules import (
        build_knill_ec_schedule,
        build_steane_ec_schedule,
        build_two_flag_schedule,
        build_two_round_percolation_schedule,
    )
    from ftqc_non_css.two_round_symplectic import audit_two_round_hooks, build_two_round_symplectic_circuit

    code, _ = get_code(code_name)
    p = Fraction(prior_p_str)
    if nr_items is not None:
        nr_map = {k: Fraction(v) for k, v in nr_items}
        p2q = nr_map["p_2q"]
        p1q = nr_map["p_1q"]
        pid = nr_map["p_idle"]
        ppr = nr_map["p_prep"]
        pms = nr_map["p_meas"]
    else:
        p2q = p
        ppr = p
        pms = p
        p1q = p * Fraction(1, 10)
        pid = p * Fraction(1, 10)

    nr_strs = {
        "p_2q": f"{p2q.numerator}/{p2q.denominator}",
        "p_1q": f"{p1q.numerator}/{p1q.denominator}",
        "p_idle": f"{pid.numerator}/{pid.denominator}",
        "p_prep": f"{ppr.numerator}/{ppr.denominator}",
        "p_meas": f"{pms.numerator}/{pms.denominator}",
    }
    d_lb_in = int(d_lb_input)

    if model_scope == "static":
        p_st = p2q if nr_items is not None else p
        st_strs = {k: f"{p_st.numerator}/{p_st.denominator}" for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
        return code, FaultBundleModel.from_symplectic_code(code, prior_p=p_st, include_observables=include_observables), d_lb_in, {
            "physical_qubits_per_block": code.n,
            "circuit_ticks": 1,
            "exhaustion_penalty": "0/1",
            "noise_rates": st_strs,
        }
    if model_scope in ("knill_ec", "steane_ec"):
        af_map = dict(af_items) if af_items is not None else {}
        rho_str = str(af_map.get("rho_rej", "1/20"))
        r_max_val = int(af_map.get("r_max", 30))
        deliv_anc_q = int(af_map.get("delivered_ancilla_qubits", 2 * code.n))
        d_ver_val = int(af_map.get("d_ver", d_lb_in))
        rgran_val = str(af_map.get("retry_granularity", "whole_block"))
        exh_mult_val = len(code.checks) if rgran_val == "per_cat" else 1
        fn = build_knill_ec_schedule if model_scope == "knill_ec" else build_steane_ec_schedule
        sched = fn(
            code,
            p_1q=p1q,
            p_2q=p2q,
            p_prep=ppr,
            p_meas=pms,
            p_idle=pid,
            d_lb=d_lb_in,
            d_ver=d_ver_val,
            rho_rej=rho_str,
            r_max=r_max_val,
            exhaust_mult=exh_mult_val,
            include_observables=include_observables,
        )
        exh = sched["exhaustion_penalty"]
        return code, sched["dem"], int(sched["d_circ"]), {
            "physical_qubits_per_block": code.n + deliv_anc_q,
            "circuit_ticks": int(sched["circuit_ticks"]),
            "exhaustion_penalty": f"{exh.numerator}/{exh.denominator}",
            "rho_rej": rho_str,
            "r_max": r_max_val,
            "noise_rates": nr_strs,
        }
    if model_scope == "two_round_flagged":
        sched = build_two_round_symplectic_circuit(
            code,
            noise_rates=nr_strs,
            include_observables=True,
        )
        aud = audit_two_round_hooks(sched["dem"])
        if not aud["d_circ_ge3"]:
            raise ValueError(f"HOOK-DISTANCE-TOO-WEAK: two_round_flagged {code_name} has w1_log={aud['w1_log']}, w2_log={aud['w2_log']}")
        return code, sched["dem"], min(d_lb_in, 3), {
            "physical_qubits_per_block": int(sched["physical_qubits_per_block"]),
            "circuit_ticks": int(sched["circuit_ticks"]),
            "exhaustion_penalty": "0/1",
            "noise_rates": sched["noise_rates"],
        }
    if model_scope == "two_round":
        sched = build_two_round_percolation_schedule(
            code,
            p_1q=p1q,
            p_2q=p2q,
            p_prep=ppr,
            p_meas=pms,
            p_idle=pid,
            d_lb=d_lb_in,
            rounds=2,
            flagged=True,
            include_observables=include_observables,
        )
        return code, sched["dem"], int(sched["d_circ"]), {
            "physical_qubits_per_block": int(sched["physical_qubits_per_block"]),
            "circuit_ticks": int(sched["circuit_ticks"]),
            "exhaustion_penalty": "0/1",
            "noise_rates": nr_strs,
        }
    if model_scope in ("two_flag_12", "two_flag_16"):
        L = 12 if model_scope == "two_flag_12" else 16
        tf = build_two_flag_schedule(L, flagged=True, d_loc=d_lb_in, p_gate=p2q)
        max_deg = max(code.qubit_degrees(), default=1)
        p_eff = min(Fraction(1, 2), p2q * Fraction(3 * max_deg + 1, 1) + pid * Fraction(max_deg, 1))
        return code, FaultBundleModel.from_symplectic_code(code, prior_p=p_eff, include_observables=include_observables), int(tf["d_circ"]), {
            "physical_qubits_per_block": code.n + 3 * len(code.checks),
            "circuit_ticks": max(1, L + 4),
            "exhaustion_penalty": "0/1",
            "noise_rates": nr_strs,
        }
    raise ValueError(f"REGISTRY-PARAM-MISMATCH: unknown ftqc_non_css model_scope {model_scope!r}")


def reconstruct_non_css_model(
    code_name: str,
    model_scope: str,
    prior_p_str: str,
    d_lb_input: int,
    *,
    noise_rates: dict[str, Any] | None = None,
    ancilla_factory_params: dict[str, Any] | None = None,
    include_observables: bool = False,
) -> tuple[Any, Any, int, dict[str, Any]]:
    """Deterministically reconstruct `(code, FaultBundleModel, d_eff, sched_meta)` cleanly."""
    nr_items = None
    if noise_rates is not None:
        nr_items = tuple(sorted((str(k), str(Fraction(str(noise_rates[k])))) for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")))
    af_items = None
    if ancilla_factory_params is not None:
        af_items = tuple(sorted((str(k), str(v)) for k, v in ancilla_factory_params.items() if k in ("rho_rej", "r_max", "delivered_ancilla_qubits", "d_ver", "schedule_mode", "retry_granularity")))
    return _reconstruct_non_css_model_cached(
        str(code_name),
        str(model_scope),
        str(prior_p_str),
        int(d_lb_input),
        nr_items,
        af_items,
        bool(include_observables),
    )
