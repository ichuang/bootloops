"""Symplectic non-CSS stabilizer machinery and analytical percolation FTQC certifiers.

Python 3.10+ standard library only (zero IEEE-754 floats; zero external packages).
Loosely coupled sibling package to `ftqc_codes` and `ftqc_decoders`.
"""

from __future__ import annotations

SCHEMA_STABILIZER = "ftqc_non_css-stabilizer-1"
SCHEMA_DISTANCE = "ftqc_non_css-distance-1"
SCHEMA_PERCOLATION = "ftqc_non_css-percolation-1"

from .symplectic import (
    SymplecticCode,
    pauli_weight,
    symplectic_inner,
    plain_fold,
    reversing_fold,
    twisted_balanced_product,
    cyclic_fold_automorphism,
    verify_local_clifford_automorphism,
)

__all__ = [
    "SCHEMA_STABILIZER",
    "SCHEMA_DISTANCE",
    "SCHEMA_PERCOLATION",
    "SymplecticCode",
    "pauli_weight",
    "symplectic_inner",
    "plain_fold",
    "reversing_fold",
    "twisted_balanced_product",
    "cyclic_fold_automorphism",
    "verify_local_clifford_automorphism",
]
