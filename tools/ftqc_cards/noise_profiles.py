"""Shared zero-float named noise profiles for FTQC price-card builders.

Used across `ftqc_cards.hgp`, `ftqc_cards.priced`, and `ftqc_cards.uhr`.
Zero IEEE-754 floats, zero `ast.Div`.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

NOISE_PROFILES: dict[str, dict[str, Any]] = {
    "paper_2606_03507": {
        "idle_ratio": Fraction(1, 10),
        "noiseless_prep": True,
        "noiseless_readout": True,
        "legacy_idle_mode": "paper",
        "contract_name": None,
        "description": "arXiv:2606.03507v2 App. G noise model: gates/prep/meas p, idle p/10",
    },
    "contract_v2": {
        "idle_ratio": Fraction(1, 1),
        "noiseless_prep": True,
        "noiseless_readout": True,
        "legacy_idle_mode": "contract",
        "contract_name": "free",
        "description": "Season 0 contract v2 noise model: gates/prep/meas p, idle p on all live qubits",
    },
    "sd_i10": {
        "idle_ratio": Fraction(1, 10),
        "noiseless_prep": True,
        "noiseless_readout": True,
        "legacy_idle_mode": "paper",
        "contract_name": "free_i10",
        "description": "Season 0 free/sd-i10/p=1e-3/latency=10: gates/reset/meas p, idle D1(p/10)",
    },
    "idle_zero": {
        "idle_ratio": Fraction(0, 1),
        "noiseless_prep": True,
        "noiseless_readout": True,
        "legacy_idle_mode": "zero",
        "contract_name": None,
        "description": "Diagnostic zero-idle profile: gates/reset/meas p, idle 0",
    },
}

CONTRACT_TO_PROFILE: dict[str, str] = {
    "grid": "contract_v2",
    "free": "contract_v2",
    "free_i10": "sd_i10",
}


def get_noise_profile(name: str) -> dict[str, Any]:
    if name not in NOISE_PROFILES:
        raise ValueError(f"Unknown noise profile {name!r}; expected one of {sorted(NOISE_PROFILES)}")
    return dict(NOISE_PROFILES[name])


def profile_p_and_idle(profile_name: str, p: Fraction) -> tuple[Fraction, Fraction]:
    prof = get_noise_profile(profile_name)
    if isinstance(p, bool) or type(p).__name__ in ("float", "complex"):
        raise ValueError(f"IEEE-754 float/bool forbidden for p: {p!r}")
    if not isinstance(p, Fraction):
        p = Fraction(str(p))
    return p, p * prof["idle_ratio"]


def contract_name_to_profile(contract_name: str) -> str:
    if contract_name not in CONTRACT_TO_PROFILE:
        raise ValueError(
            f"Unknown contract {contract_name!r}; expected one of {sorted(CONTRACT_TO_PROFILE)}"
        )
    return CONTRACT_TO_PROFILE[contract_name]
