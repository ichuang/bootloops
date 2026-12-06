# Committed Distance Fixtures (`ftqc_non_css`)

Self-contained `ftqc_non_css-distance-1` receipts (`SBNB1`, gzip `mtime=0`, zero floats) used by `tools/ftqc_non_css/selftest.py`, `tools/ftqc/test_ftqc.py`, and `tools/ftqc_compose/test_competition_exploits.py` so the always-on test batteries verify `-2` distance binding without requiring CaDiCaL or the C++17 `symplectic_minweight` binary.

Generated with `symplectic_minweight` via `prove_orbit_distance_bnb` + `pack_distance_receipt` + `serialize_receipt_bytes` (`python3 -m ftqc_non_css prove-distance`):

```sh
export PYTHONPATH="$PWD/tools"
export BOOTLOOPS_NON_CSS_ACCEL_BIN=/path/to/symplectic_minweight
python3 -m ftqc_non_css prove-distance --code five_qubit_5_1_3 --d-lb 3 --out tools/ftqc_non_css/fixtures/dist_five_qubit_5_1_3_d3.json
python3 -m ftqc_non_css prove-distance --code steane_7_1_3 --d-lb 3 --css-sector X --out tools/ftqc_non_css/fixtures/dist_steane_7_1_3_x_d3.json
python3 -m ftqc_non_css prove-distance --code steane_7_1_3 --d-lb 3 --css-sector Z --out tools/ftqc_non_css/fixtures/dist_steane_7_1_3_z_d3.json
python3 -m ftqc_non_css prove-distance --code steane_7_1_3 --d-lb 3 --out tools/ftqc_non_css/fixtures/dist_steane_7_1_3_full_d3.json
python3 -m ftqc_non_css prove-distance --code halved_pp52 --d-lb 7 --out tools/ftqc_non_css/fixtures/dist_halved_pp52_d7.json
```
