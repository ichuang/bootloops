"""FTQL (`.ftq`) -> Canonical Core IR (`ftqc_cert_ir-1`) -> BootLoops `ftqc_compose`.

Pure Python 3.10+ stdlib. Zero IEEE-754 float literals, zero float conversions,
zero `ast.Div` (`/`) operators.
"""

from __future__ import annotations

import sys

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

FTQL_VERSION = "ftql-1"
IR_SCHEMA = "ftqc_cert_ir-1"
COMPOSED_ZONES_ENGINE = "composed-zones"
COMPOSED_ZONES_VERSION = "composed-zones-1"

from .ast_sandbox import eval_ftq_source
from .ir import (
    canonical_json,
    compile_ftq_file,
    compile_ftq_source,
    eval_ftq_to_ir,
    sha256_obj,
    verify_ftq_ir_binding,
)
from .lift import lift_spec_to_ftq
from .lower import lower_ir_to_spec

__all__ = [
    "FTQL_VERSION",
    "IR_SCHEMA",
    "COMPOSED_ZONES_ENGINE",
    "COMPOSED_ZONES_VERSION",
    "canonical_json",
    "compile_ftq_file",
    "compile_ftq_source",
    "eval_ftq_source",
    "eval_ftq_to_ir",
    "lift_spec_to_ftq",
    "lower_ir_to_spec",
    "sha256_obj",
    "verify_ftq_ir_binding",
]
