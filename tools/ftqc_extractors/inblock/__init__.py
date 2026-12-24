"""Season 0 in-block measurement gadgets (LPU & GeneCS): W4 coverage, pipeline, and selftest.

Zero IEEE-754 floats and zero ``ast.Div`` (``/``) inside this package.
"""
from __future__ import annotations

SCHEMA_COVERAGE = "ibg1-w4-coverage-1"
SCHEMA_PIPELINE = "ibg1-pipeline-1"
SCHEMA_SELFTEST = "ibg1-selftest-1"

__all__ = [
    "SCHEMA_COVERAGE",
    "SCHEMA_PIPELINE",
    "SCHEMA_SELFTEST",
]
