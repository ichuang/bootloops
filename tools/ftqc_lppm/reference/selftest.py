"""Battery: run every tests/test_*.py of ftqc_lppm.reference; exit 1 on any failure."""
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[1]


def main() -> int:
    env = dict(os.environ, PYTHONPATH=str(TOOLS) + os.pathsep + os.environ.get("PYTHONPATH", ""))
    fails = []
    for t in sorted((HERE / "tests").glob("test_*.py")):
        t0 = time.monotonic()
        r = subprocess.run([sys.executable, "-B", str(t)], env=env, capture_output=True, text=True)
        dt = time.monotonic() - t0
        tail = (r.stdout.strip().splitlines() or [""])[-1]
        print(f"{'PASS' if r.returncode == 0 else 'FAIL'} {t.name:22} {dt:6.1f}s  {tail[:90]}")
        if r.returncode != 0:
            fails.append(t.name)
            print(r.stderr[-1500:])
    print("lppm_reference selftest:", "ALL PASS" if not fails else f"FAILED {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
