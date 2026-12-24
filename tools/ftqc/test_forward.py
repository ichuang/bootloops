"""Old import names give the same objects as the new ones, in both import orders and under `python3 -m`.

Every import check runs in a fresh interpreter, because the result must not depend on what came first.
"""

from __future__ import annotations

import importlib.util
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from ftqc import _forward
from ftqc.provenance import TOOLS_ROOT, compute_package_source_sha256

MOVED = [r.split("\t") for r in (TOOLS_ROOT / "ftqc/MIGRATION.tsv").read_text().splitlines()[2:]]
# old module name -> new module name; a frozen list, so that a lost module is noticed
OLD = {a.removesuffix(".py").replace("/", ".").removesuffix(".__init__"): b.removesuffix(".py").replace("/", ".").removesuffix(".__init__")
       for a, b in MOVED if a.endswith(".py")}
PACKAGES = sorted(k for k in OLD if "." not in k)
# These run something, or read their arguments, when imported.
NOT_IMPORTED = re.compile(r"\.(tests\..*|test_\w+|\w+_test|run_\w+|compare_\w+)$")


SAME = """
import importlib, sys
for pair in sys.argv[2:]:
    first, second = pair.split(":")[::int(sys.argv[1])]
    try:
        a, b = importlib.import_module(first), importlib.import_module(second)
    except ModuleNotFoundError as exc:
        if exc.name.split(".")[0] not in ("numpy", "scipy", "stim", "networkx", "sinter", "pymatching", "gurobipy"):
            raise
        continue  # an optional library is missing here
    assert a is b and sys.modules[first] is sys.modules[second], pair
    assert a.__name__ == a.__spec__.name == pair.split(":")[1], (a.__name__, a.__spec__)
"""


def python(*args: str) -> subprocess.CompletedProcess:
    env = dict(os.environ, PYTHONPATH=str(TOOLS_ROOT), PYTHONDONTWRITEBYTECODE="1")
    return subprocess.run([sys.executable, *args], env=env, capture_output=True, text=True)


class ForwardTest(unittest.TestCase):
    def ok(self, *args: str) -> None:
        p = python(*args)
        self.assertEqual(p.returncode, 0, p.stderr)

    def test_moved_submodule_is_still_an_attribute(self):
        self.ok("-c", "import ftqc_uhr_gadgets as u, ftqc_compose.convolved_seed as new; "
                      "assert u.convolved_seed is new; assert not hasattr(u, 'no_such_name')")

    def test_a_missing_dependency_is_named(self):
        """A moved package that cannot import must report what is missing, not blame the forwarding table."""
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / "zz_new").mkdir()
            (Path(d) / "zz_new/__init__.py").write_text("import zz_not_installed\n")
            self.ok("-c", f"""
import sys
sys.path.insert(0, {d!r})
from ftqc import _forward
_forward.install()
_forward.TABLE["zz_old"] = "zz_new.part"
try:
    import zz_old
except ModuleNotFoundError as e:
    assert e.name == "zz_not_installed", e
else:
    raise AssertionError("imported")
""")

    def test_table_and_list_agree(self) -> None:
        for a, b in MOVED:
            with self.subTest(a):
                self.assertTrue((TOOLS_ROOT / b).is_file())
        for old, new in OLD.items():
            with self.subTest(old):
                if ".test_" not in old or old.split(".")[0] in PACKAGES:
                    self.assertEqual(_forward.resolve(old), new)
        for old, new in _forward.TABLE.items():
            with self.subTest(old):
                self.assertEqual(OLD.get(old), new)
        for old in PACKAGES:
            # besides the forwarding __init__, only a script that runs the moved selftest
            self.assertLessEqual({p.name for p in (TOOLS_ROOT / old).glob("*.py")}, {"__init__.py", "selftest.py"},
                                 f"{old} has moved to {new}: git mv the other files there, then run this again")

    def test_same_objects_in_both_orders(self) -> None:
        groups: dict[str, list[str]] = {}
        for old, new in OLD.items():
            if not NOT_IMPORTED.search(old):
                groups.setdefault(old.split(".")[0], []).append(f"{old}:{new}")
        for pkg, pairs in groups.items():
            for step in ("1", "-1"):
                with self.subTest(pkg, step=step):
                    self.ok("-c", SAME, step, *pairs)

    def test_every_module_can_be_found_and_run(self) -> None:
        _forward.install()
        for name, new in OLD.items():
            if _forward.resolve(name) is None:
                continue  # a test file of an experiment
            with self.subTest(name):
                spec = importlib.util.find_spec(name)
                path = TOOLS_ROOT / new.replace(".", "/")
                path = path / "__init__.py" if path.is_dir() else path.with_suffix(".py")
                self.assertEqual(spec.origin, str(path))
                self.assertEqual(spec.loader.get_code(name).co_filename, str(path))

    def test_import_forms(self) -> None:
        self.ok("-c", """
import ftqc_lppm_factories.exact_math as x
from ftqc_lppm_factories import QOmega8, exact_math
from ftqc_lppm_factories.exact_math import QOmega8 as Q2
from ftqc_lppm.factories.exact_math import QOmega8 as Q3
import ftqc_lppm_factories, pickle
assert x is exact_math is ftqc_lppm_factories.exact_math and QOmega8 is Q2 is Q3
assert pickle.loads(b"cftqc_lppm_factories.exact_math\\nQOmega8\\n.") is Q3
""")

    def test_run_as_module(self) -> None:
        for want, name, *args in ((2, "ftqc_lppm_factories"), (0, "ftqc_lppm_factories", "ast-audit"),
                                  (0, "ftqc_lppm_factories.cli", "ast-audit"), (0, "ftqc_lppm_peak", "--help"),
                                  (0, "lppm_reference.tests.test_keccak_kat"), (1, "lppm_reference")):
            with self.subTest(name, args=args):
                a, b = python("-m", name, *args), python("-m", _forward.resolve(name), *args)
                self.assertEqual((a.returncode, a.stdout), (want, b.stdout), a.stderr)
                self.assertEqual(b.returncode, want, b.stderr)

    def test_reference_stands_alone(self) -> None:
        self.ok("-c", "import sys, ftqc_lppm.reference.cge_uncompute\n"
                "bad = [m for m in sys.modules if m.startswith('ftqc') and not m.startswith('ftqc_lppm.reference')]\n"
                "assert bad == ['ftqc_lppm'], bad")

    def test_single_module_entry(self) -> None:
        self.ok("-c", "from ftqc import _forward\n"
                "_forward.TABLE['ftqc_lppm.moved'] = 'ftqc_lppm.reference.expr'; _forward.install()\n"
                "from ftqc_lppm import moved; import ftqc_lppm.moved as m, ftqc_lppm.reference.expr as e\n"
                "assert moved is m is e")

    def test_wrong_entry_fails_loudly(self) -> None:
        for new in ("ftqc_lppm.nope", "ftqc_nope.a.b"):
            for old in ("ftqc_ghost", "ftqc_ghost.sub"):
                p = python("-c", f"from ftqc import _forward\n_forward.TABLE['ftqc_ghost'] = {new!r}; _forward.install()\n"
                           f"import {old}")
                self.assertEqual(p.returncode, 1)
                self.assertIn(f"forwards 'ftqc_ghost' to {new!r}, which does not exist", p.stderr)
        p = python("-c", "import lppm_reference.nope")
        self.assertIn("No module named 'lppm_reference.nope'", p.stderr)

    def test_placeholder_reports_a_wrong_entry(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            os.mkdir(f"{tmp}/ftqc_ghost")
            with open(f"{tmp}/ftqc_ghost/__init__.py", "w") as f:
                f.write("from ftqc import _forward\n_forward.TABLE[__name__] = 'ftqc_lppm.nope'\n_forward.forward(__name__)\n")
            p = python("-c", f"import sys; sys.path.insert(0, {tmp!r}); import ftqc_ghost")
            self.assertIn("forwards 'ftqc_ghost' to 'ftqc_lppm.nope', which does not exist", p.stderr)

    def test_source_hash_follows_the_move(self) -> None:
        for old in PACKAGES:
            sha = compute_package_source_sha256(old)
            self.assertEqual(len(sha), 64)
            self.assertEqual(sha, compute_package_source_sha256(_forward.TABLE[old]))
        self.assertEqual(len({compute_package_source_sha256(p) for p in (*PACKAGES, "ftqc_lppm")}), len(PACKAGES) + 1)


if __name__ == "__main__":
    unittest.main()
