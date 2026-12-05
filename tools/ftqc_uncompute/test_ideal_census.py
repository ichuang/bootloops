import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import json
from .ideal_census import ideal_census
from .arith_circuits import build_arithmetic_qasm3
from .cli import main


HEADER = 'OPENQASM 3.0;\ninclude "stdgates.inc";\nqubit[3] q;\nbit[1] b;\n'


class IdealCensusTests(unittest.TestCase):
    def test_idle_arity_and_parallelism(self):
        alone = ideal_census(HEADER + "cx q[0], q[1];")
        self.assertEqual((alone["active"], alone["G0"], alone["L0"]), (2, 1, 2))
        both = ideal_census(HEADER + "cx q[0], q[1];\nx q[2];")
        self.assertEqual((both["D0"], both["G0"], both["idle"]), (1, 2, 0))
        self.assertEqual(ideal_census(HEADER)["G0"], 0)

    def test_feed_forward_and_overwrite(self):
        hmr = "h q[0];\nb[0] = measure q[0];\nreset q[0];\n"
        guarded = "if (b[0]) {\nx q[1];\nx q[1];\n}\n"
        measured = ideal_census(HEADER + hmr + guarded)
        self.assertEqual((measured["D0"], measured["G0"]), (4, 3))
        # A second write to b must wait for both reads on the other qubit.
        overwrite = "h q[2];\nb[0] = measure q[2];\nreset q[2];\n"
        self.assertEqual(ideal_census(HEADER + hmr + guarded + overwrite)["D0"], 6)

    def test_toffoli_and_actual_carry_source(self):
        one = ideal_census(HEADER + "ccx q[0], q[1], q[2];")
        self.assertEqual(one["counts"], {"CX": 6, "H": 2, "T": 4, "TDG": 3})
        result = ideal_census(build_arithmetic_qasm3("CQ-Add", dict(width=8,constant=173,carry_out=True)))
        self.assertEqual((result["Q0"],result["D0"],result["G0"],result["L0"]),
                         (17,94,166,1541))

    def test_cli_normal_and_refused_input(self):
        with TemporaryDirectory() as folder:
            source = Path(folder) / "example.qasm"
            source.write_text(HEADER + "cx q[0], q[1];")
            out, err = StringIO(), StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                self.assertEqual(main(["ideal-census", str(source)]), 0)
                source.write_text(HEADER + "barrier q[0];")
                self.assertEqual(main(["ideal-census", str(source)]), 2)
            self.assertEqual(json.loads(out.getvalue())["G0"], 1)
            self.assertIn("unsupported or malformed", err.getvalue())

    def test_refusals(self):
        for bad in ("p(pi * 1 / 8) q[1];", "cz q[1], q[3];",
                    "if (b[0]) {\nx q[1];", "}", "b[0] = 1;", "barrier q[0];",
                    "x q[-1];", "if (b[1]) {\nx q[0];\n}", "x q[0]; reset q[1];",
                    'include "stdgates.inc"; x q[1];', "p(pi * 1 / 0) q[0];"):
            with self.subTest(bad=bad):
                with self.assertRaises(ValueError):
                    ideal_census(HEADER + bad)
