"""Deterministic selftest for `ftqc_lang` (`L0`-`L8` & zero-float / zero-ast.Div package check)."""

from __future__ import annotations

import ast
import json
from pathlib import Path
import sys
import unittest

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def check_package_ast_purity() -> None:
    """Enforce zero IEEE-754 float literals, zero float() calls, and zero ast.Div across ftqc_lang."""
    pkg_dir = Path(__file__).resolve().parent
    for pyf in sorted(pkg_dir.glob("*.py")):
        tree = ast.parse(pyf.read_text(encoding="utf-8"), filename=str(pyf))
        for node in ast.walk(tree):
            if isinstance(node, ast.Div):
                raise AssertionError(f"{pyf.name}:{node.lineno}: forbidden ast.Div ('/') operator")
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                raise AssertionError(f"{pyf.name}:{node.lineno}: forbidden float/complex literal {node.value!r}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
                raise AssertionError(f"{pyf.name}:{node.lineno}: forbidden float() call")


def run_selftest() -> int:
    check_package_ast_purity()
    loader = unittest.TestLoader()
    suite = loader.discover(str(Path(__file__).resolve().parent), pattern="test_*.py")
    runner = unittest.TextTestRunner(verbosity=2)
    res = runner.run(suite)
    return 0 if res.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(run_selftest())
