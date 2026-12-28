"""No module may import from a layer above its own, at module level or inside a function.

`ORDER` lists the packages from low to high. `ABOVE` lists the modules that sit higher than their
package: entry points and dispatchers, which may import anything and which only each other and tests
may import. Tests are not checked. `ftqc_experimental` may import anything; nothing may import it.
"""

from __future__ import annotations

import ast
import re
import tempfile
import unittest
from pathlib import Path

from ftqc import _forward

TOOLS = Path(__file__).resolve().parents[1]

ORDER = [
    "ftqc",
    "ftqc_codes", "ftqc_distance", "ftqc_faults",
    "ftqc_decoders",
    "ftqc_non_css", "ftqc_gadgets", "ftqc_magic", "ftqc_uncompute", "ftqc_extractors",
    "ftqc.registry",
    "ftqc_uhr_gadgets", "ftqc_extractors.inblock",
    "ftqc_lppm.reference", "ftqc_cards.noise_profiles", "ftqc_cards.uhr", "ftqc_cards.hgp",
    "ftqc_cards.uhr.hgp_spec", "ftqc_cards.uhr.hgp_circuit_profiles",
    "ftqc_cards.priced", "ftqc_cards", "ftqc_lp_extractor", "ftqc_lppm",
    "ftqc_compose", "ftqc_borrowed_id", "ftqc_aft", "ftqc_lang",
    "ftqc_lppm.factories", "ftqc_lppm.msd", "ftqc_lppm.peak",
    "top",
]
ABOVE = {
    "ftqc.registry": "ftqc.registry",
    **dict.fromkeys([
        "ftqc.__init__", "ftqc.__main__", "ftqc.services", "ftqc.verify", "ftqc.migrate", "ftqc.replay",
        "ftqc_compose.__main__", "ftqc_compose.algorithm_cert", "ftqc_compose.lowering_audit",
        "ftqc_faults.__main__", "ftqc_faults.audit.__main__", "ftqc_gadgets.__main__", "ftqc_uhr_gadgets.__main__",
        "ftqc_lang.__main__",
    ], "top"),
}
BESIDE = "ftqc_experimental"
TEST = re.compile(r"(^|/)(test_[^/]*|[^/]*_test|selftest[^/]*|testing|conftest)\.py$|/(tests|examples|benchmarks)/")


def modules(tools: Path) -> dict[str, Path]:
    tops = {p.split(".")[0] for p in ORDER} | {BESIDE}
    out = {}
    for top in tops:
        for f in (tools / top).rglob("*.py"):
            name = f.relative_to(tools).with_suffix("").as_posix().replace("/", ".")
            out[name] = f
    return out


def layer_name(module: str) -> str:
    return ABOVE.get(module) or max((p for p in ORDER if module == p or module.startswith(p + ".")), key=len, default="")


def imports(name: str, path: Path, known: dict[str, Path]):
    """(line, imported module) for every import in the file, resolved to a file of this repository."""
    package = name.rpartition(".")[0].split(".")
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.Import):
            targets = [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            head = package[: len(package) - node.level + 1] if node.level else []
            base = ".".join(head + ([node.module] if node.module else []))
            targets = [f"{base}.{a.name}" if f"{base}.{a.name}" in known or f"{base}.{a.name}.__init__" in known else base
                       for a in node.names]
        else:
            continue
        for t in targets:
            if t in known:
                yield node.lineno, t
            elif t + ".__init__" in known:
                yield node.lineno, t if t != "ftqc" else "ftqc.provenance"  # `import ftqc` is always allowed


def upward(tools: Path) -> list[str]:
    known, rank, bad = modules(tools), {p: i for i, p in enumerate(ORDER)}, []
    for name, path in sorted(known.items()):
        rel = path.relative_to(tools).as_posix()
        if TEST.search(rel) or name.startswith(BESIDE + "."):
            continue
        here = layer_name(name)
        for line, target in imports(name, path, known):
            if target == BESIDE or target.startswith(BESIDE + "."):
                bad.append(f"{rel}:{line}: imports {target}, which nothing may import")
            elif rank[layer_name(target)] > rank[here]:
                bad.append(f"{rel}:{line}: {here} imports {target} from a higher layer")
    return bad


class LayerTest(unittest.TestCase):
    def test_no_upward_import(self):
        self.assertEqual(upward(TOOLS), [])

    def test_every_package_has_a_layer(self):
        found = {p.name for p in TOOLS.iterdir() if (p / "__init__.py").is_file() and re.match(r"ftqc|lppm_|season0_", p.name)}
        self.assertLessEqual(found - set(_forward.TABLE), {p.split(".")[0] for p in ORDER} | {BESIDE})

    def test_planted_upward_imports_are_caught(self):
        for body in ("from ftqc_compose import tails\n", "def f():\n    from ftqc_compose.tails import up\n",
                     "import ftqc_experimental.x\n", "from ftqc import verify\n"):
            with self.subTest(body=body), tempfile.TemporaryDirectory() as d:
                for f, text in {"ftqc_codes/a.py": body, "ftqc_compose/tails.py": "", "ftqc_experimental/x.py": "", "ftqc/verify.py": ""}.items():
                    (Path(d) / f).parent.mkdir(exist_ok=True)
                    (Path(d) / f).write_text(text)
                self.assertEqual(len(upward(Path(d))), 1)


if __name__ == "__main__":
    unittest.main()
