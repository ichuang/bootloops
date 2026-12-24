"""Mini-golden: re-run the builders of the unit tests with the simulator stubbed out and pin the
exact schedules they emit (sha256 over every compute witness, in order). The functional tests
check what each gadget computes; this pins how it is scheduled, including the boundary cases
(fresh qubits at cycle 1, frames still pending at a measurement) that the 15 benchmarks never
reach. Regenerate DIGEST only after an intended change, with LPPM_MINIGOLDEN_PRINT=1."""
import hashlib
import io
import json
import os
import runpy
import sys
from contextlib import redirect_stdout
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = ["test_gadgets.py", "test_arith.py", "test_lookup.py", "test_modarith.py", "test_intarith.py",
         "test_gfmul.py"]
DIGEST = "589e0ae6a24ecbf542d9bad9abe80febb02628107b8adf67b3039313580d578f"


def main():
    import ftqc_lppm.reference.prog as prog_mod
    import ftqc_lppm.reference.sim as sim_mod
    h = hashlib.sha256()
    n = [0]
    orig = prog_mod.Prog.finish

    def finish(self, *a, **k):
        c = orig(self, *a, **k)
        h.update(json.dumps(c, separators=(",", ":"), sort_keys=True).encode())
        n[0] += 1
        return c

    prog_mod.Prog.finish = finish
    sim_mod.Sim.run = lambda self, comp: None
    sim_mod.Sim.set_io_state = lambda self, *a, **k: None
    sim_mod.Sim.io_state = lambda self, *a, **k: {}
    sim_mod.fidelity_up_to_phase = lambda *a, **k: 1.0
    for f in FILES:
        with redirect_stdout(io.StringIO()):
            try:
                runpy.run_path(str(HERE / f), run_name="__main__")
            except (AssertionError, SystemExit):
                pass  # planted-corruption checks expect low fidelity; with the stub they "fail": ignore
    d = h.hexdigest()
    if os.environ.get("LPPM_MINIGOLDEN_PRINT") == "1":
        print(d, n[0])
        return
    if d != DIGEST:
        print(f"FAIL minigolden: {n[0]} schedules, digest {d[:16]} != {DIGEST[:16]}")
        sys.exit(1)
    print(f"minigolden PASS ({n[0]} schedules)")


main()
