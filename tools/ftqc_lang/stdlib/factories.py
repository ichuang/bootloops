"""Reusable FTQL factory constructors (`A4`, Layer 1 stdlib)."""

from __future__ import annotations

from typing import Any

from ..types import factory


def sgj_ccz_factory(
    *,
    resource: str = "ccz",
    scheme: str = "surface-sgj12-cs2-ccz",
    target_zone: str | None = None,
    connectivity: str | None = None,
    d0: int = 3,
    d_fac: int = 9,
    d1: int | None = None,
    d2: int | None = None,
    r_inj: int = 6,
    retry_mode: str = "parallel",
    retry_cap: int | str | None = "auto",
    params: dict[str, Any] | None = None,
    unit_ticks: Any = "auto",
    unit_rounds: Any = "auto",
    unit_qubits: Any = "auto",
    accept_prob_lower: Any = "auto",
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare an SGJ borrowed-identity surface CCZ factory with A2 oracle auto-derivation."""
    d2_val = int(d2 if d2 is not None else d_fac)
    d1_val = int(d1 if d1 is not None else min(9, d2_val))
    p_eff: dict[str, Any] = {"d0": int(d0), "d_fac": int(d_fac), "d1": d1_val, "d2": d2_val, "r_inj": int(r_inj)}
    if params:
        p_eff.update(params)
    return factory(
        resource,
        "surface_factory",
        scheme,
        code_family="surface",
        target_zone=target_zone,
        connectivity=connectivity,
        unit_ticks=unit_ticks,
        unit_rounds=unit_rounds,
        unit_qubits=unit_qubits,
        outputs_per_delivery="auto",
        output_patches_per_delivery="auto",
        accept_prob_lower=accept_prob_lower,
        batch_correlated="auto",
        retry_mode=retry_mode,
        retry_cap=retry_cap,
        params=p_eff,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
    )


def aft_ccz_factory(
    *,
    resource: str = "ccz",
    scheme: str = "aft-two-stage-ccz",
    target_zone: str | None = None,
    connectivity: str | None = "All-to-All",
    d0: int = 3,
    d1: int = 7,
    d2: int = 13,
    r_se: int = 1,
    n_s1_banks: int = 2,
    stage1_retry_cap: int = 5,
    retry_mode: str = "parallel",
    retry_cap: int | str | None = "auto",
    params: dict[str, Any] | None = None,
    unit_ticks: Any = "auto",
    unit_qubits: Any = "auto",
    accept_prob_lower: Any = "auto",
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified two-stage AFT CCZ factory with A2 oracle auto-derivation."""
    p_eff: dict[str, Any] = {
        "d0": int(d0),
        "d1": int(d1),
        "d2": int(d2),
        "r_se": int(r_se),
        "n_s1_banks": int(n_s1_banks),
        "stage1_retry_cap": int(stage1_retry_cap),
    }
    if params:
        p_eff.update(params)
    return factory(
        resource,
        "aft_factory",
        scheme,
        code_family="surface",
        target_zone=target_zone,
        connectivity=connectivity,
        unit_ticks=unit_ticks,
        unit_qubits=unit_qubits,
        outputs_per_delivery="auto",
        output_patches_per_delivery="auto",
        accept_prob_lower=accept_prob_lower,
        batch_correlated="auto",
        retry_mode=retry_mode,
        retry_cap=retry_cap,
        params=p_eff,
        noise_rates=noise_rates,
    )


def surface_t_factory(
    *,
    resource: str = "t",
    scheme: str = "surface-rm15",
    target_zone: str | None = None,
    connectivity: str | None = None,
    d0: int = 5,
    d1: int = 9,
    d2: int = 15,
    stages: int = 2,
    retry_mode: str = "parallel",
    retry_cap: int | str | None = "auto",
    params: dict[str, Any] | None = None,
    unit_ticks: Any = "auto",
    unit_rounds: Any = "auto",
    unit_qubits: Any = "auto",
    accept_prob_lower: Any = "auto",
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified 2D surface-code |T> factory with A2 oracle auto-derivation."""
    p_eff: dict[str, Any] = {"d0": int(d0), "d1": int(d1), "d2": int(d2), "stages": int(stages)}
    if params:
        p_eff.update(params)
    return factory(
        resource,
        "surface_factory",
        scheme,
        code_family="surface",
        target_zone=target_zone,
        connectivity=connectivity,
        unit_ticks=unit_ticks,
        unit_rounds=unit_rounds,
        unit_qubits=unit_qubits,
        outputs_per_delivery="auto",
        output_patches_per_delivery="auto",
        accept_prob_lower=accept_prob_lower,
        batch_correlated="auto",
        retry_mode=retry_mode,
        retry_cap=retry_cap,
        params=p_eff,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
    )


def surface_ccz_factory(
    *,
    resource: str = "ccz",
    scheme: str = "surface-ccz",
    target_zone: str | None = None,
    connectivity: str | None = None,
    d0: int = 9,
    d1: int = 15,
    d2: int = 19,
    retry_mode: str = "parallel",
    retry_cap: int | str | None = "auto",
    params: dict[str, Any] | None = None,
    unit_ticks: Any = "auto",
    unit_rounds: Any = "auto",
    unit_qubits: Any = "auto",
    accept_prob_lower: Any = "auto",
    noise_rates: dict[str, Any] | None = None,
    peierls_options: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Declare a certified 2D surface-code |CCZ> factory with A2 oracle auto-derivation."""
    p_eff: dict[str, Any] = {"d0": int(d0), "d1": int(d1), "d2": int(d2)}
    if params:
        p_eff.update(params)
    return factory(
        resource,
        "surface_factory",
        scheme,
        code_family="surface",
        target_zone=target_zone,
        connectivity=connectivity,
        unit_ticks=unit_ticks,
        unit_rounds=unit_rounds,
        unit_qubits=unit_qubits,
        outputs_per_delivery="auto",
        output_patches_per_delivery="auto",
        accept_prob_lower=accept_prob_lower,
        batch_correlated="auto",
        retry_mode=retry_mode,
        retry_cap=retry_cap,
        params=p_eff,
        noise_rates=noise_rates,
        peierls_options=peierls_options,
    )
