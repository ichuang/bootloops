"""Deterministic selftest for `ftqc_lang` (`L0`-`L8` & zero-float / zero-ast.Div package check)."""

from __future__ import annotations

import os
import sys

_PKG_DIR = os.path.dirname(os.path.abspath(__file__))
_TOOLS_DIR = os.path.dirname(_PKG_DIR)
sys.path[:] = [p for p in sys.path if os.path.abspath(p or os.curdir) != _PKG_DIR]
if _TOOLS_DIR not in sys.path:
    sys.path.insert(0, _TOOLS_DIR)
_pypath_env = os.environ.get("PYTHONPATH", "")
if _pypath_env:
    _clean_pypath = [
        p for p in _pypath_env.split(os.pathsep)
        if p and os.path.abspath(p) != _PKG_DIR
    ]
    if _TOOLS_DIR not in _clean_pypath:
        _clean_pypath.insert(0, _TOOLS_DIR)
    os.environ["PYTHONPATH"] = os.pathsep.join(_clean_pypath)

import ast
import json
from pathlib import Path
import unittest


def check_package_ast_purity() -> None:
    """Enforce zero IEEE-754 float literals, zero float() calls, and zero ast.Div across ftqc_lang."""
    pkg_dir = Path(__file__).resolve().parent
    for pyf in sorted(pkg_dir.rglob("*.py")):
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
    suite = loader.discover(str(Path(__file__).resolve().parent), pattern="test_*.py", top_level_dir=str(Path(__file__).resolve().parents[1]))
    runner = unittest.TextTestRunner(verbosity=2)
    res = runner.run(suite)
    return 0 if res.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(run_selftest())
