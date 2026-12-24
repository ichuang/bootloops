"""Exact-arithmetic hygiene: no float literals or float() calls outside the test oracle sim.py,
and the JSON loader refuses floating-point literals."""
import ast
import json
import tempfile
from pathlib import Path

from ftqc_lppm.reference.dag import load_json_exact

_UP = Path(__file__).resolve().parent.parent
PKG = _UP if (_UP / "prog.py").exists() else _UP / "reference"
ORACLE = {"sim.py"}  # dense statevector test oracle (complex amplitudes by design)


def main():
    bad = []
    for f in sorted(PKG.rglob("*.py")):
        if f.name in ORACLE or "tests" in f.relative_to(PKG).parts:
            continue
        t = ast.parse(f.read_text())
        for n in ast.walk(t):
            if isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)):
                bad.append((str(f), n.lineno, "literal"))
            if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "float":
                bad.append((str(f), n.lineno, "float()"))
    assert not bad, bad
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "x.json"
        p.write_text(json.dumps({"a": 1, "b": "0.001"}))
        assert load_json_exact(p) == {"a": 1, "b": "0.001"}
        p.write_text('{"a": 0.001}')
        try:
            load_json_exact(p)
            raise SystemExit("FAIL: float literal accepted")
        except ValueError:
            pass
    print("nofloat PASS")


main()
