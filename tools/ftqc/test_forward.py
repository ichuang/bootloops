"""Old import names give the same objects as the new ones, in both import orders and under `python3 -m`.

Every import check runs in a fresh interpreter, because the result must not depend on what came first.
"""

from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
import tempfile
import unittest

from ftqc import _forward
from ftqc.provenance import TOOLS_ROOT, compute_package_source_sha256

# Module names under each old package before it moved. A plain list, so that a lost module is noticed.
OLD = {
    "ftqc_lppm_factories": "__main__ catalytic_lppm champion_wiring cli compiler exact_math mixed_fleet_opt "
        "qldpc_audit selftest symbol_search",
    "ftqc_lppm_peak": "__main__ box_audit buffer_peak_opt cli compute_peak_opt dag_consolidate "
        "factory_peak_opt selftest",
    "ftqc_qldpc_msd": "ag_ccz_proj cultivation_audit cyclic_sym_search ebch_triorth_builder "
        "pure_z_projection_compiler rm2_exterior_packer selftest sparse_lppm_compiler sparse_triorth "
        "sym_cert_builder tricycle_search",
    "lppm_reference": "arith benchmarks benchmarks.b01_qrom benchmarks.b01_qrom_unary benchmarks.b02_select "
        "benchmarks.b03_walk benchmarks.b04_thc benchmarks.b05_normsq benchmarks.b06_sort benchmarks.b07_mq "
        "benchmarks.b08_keccak benchmarks.b09_aes benchmarks.b10_kyber benchmarks.b11_cmodadd "
        "benchmarks.b12_winmodmul benchmarks.b13_gfinv benchmarks.b14_mul benchmarks.b15_matmul build cellrun "
        "cge_uncompute dag enumerate_stacks expr factorial gf2logic gfmul intarith lookup modarith prog "
        "selftest sim unary tests.test_arith tests.test_cge_uncompute tests.test_dagpolicy "
        "tests.test_directed tests.test_gadgets tests.test_gf2logic tests.test_gfmul tests.test_golden "
        "tests.test_intarith tests.test_keccak_kat tests.test_lookup tests.test_minigolden "
        "tests.test_modarith tests.test_nofloat tests.test_select",
}

SAME = """
import importlib, sys
for pair in sys.argv[2:]:
    first, second = pair.split(":")[::int(sys.argv[1])]
    a, b = importlib.import_module(first), importlib.import_module(second)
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

    def test_table_and_list_agree(self) -> None:
        self.assertEqual(set(_forward.TABLE), set(OLD))
        for old, new in _forward.TABLE.items():
            with self.subTest(old):
                self.assertIsNotNone(importlib.util.find_spec(new))
                if (TOOLS_ROOT / old).is_dir():
                    self.assertEqual([p.name for p in (TOOLS_ROOT / old).glob("*.py")], ["__init__.py"])

    def test_same_objects_in_both_orders(self) -> None:
        for pkg, mods in OLD.items():
            # The tests/ files run on import; the next test covers them without executing them.
            old = [f"{pkg}.{m}" for m in mods.split() if not m.startswith("tests.")] + [pkg]
            pairs = [f"{o}:{_forward.resolve(o)}" for o in old]
            for step in ("1", "-1"):
                with self.subTest(pkg, step=step):
                    self.ok("-c", SAME, step, *pairs)

    def test_every_module_can_be_found_and_run(self) -> None:
        _forward.install()
        for pkg, mods in OLD.items():
            for name in (f"{pkg}.{m}" for m in mods.split()):
                with self.subTest(name):
                    spec = importlib.util.find_spec(name)
                    path = TOOLS_ROOT / _forward.resolve(name).replace(".", "/")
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
        for old, new in _forward.TABLE.items():
            sha = compute_package_source_sha256(old)
            self.assertEqual(len(sha), 64)
            self.assertEqual(sha, compute_package_source_sha256(new))
        self.assertEqual(len({compute_package_source_sha256(p) for p in (*OLD, "ftqc_lppm")}), len(OLD) + 1)


if __name__ == "__main__":
    unittest.main()
