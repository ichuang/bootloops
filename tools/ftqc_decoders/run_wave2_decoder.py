#!/usr/bin/env python3
"""Referee-compatible stateless untrusted decoder launcher (E07/P4) for Wave 2 candidates.

CLI matches competition verifier `oracle_sampler.py`:
  python3 run_wave2_decoder.py --mode <ldpc_lsd_o0|ldpc_lsd_cs2|bp_reweight|check_nbr_highs|windowed_highs> <dem_file.json>

Reads syndromes on stdin (`s:d1,d2,...` sparse-lines OR LSB-first hex lines).
Writes one LSB-first hex observable prediction per line on stdout.
Deterministic, zero persistent state, zero floats in wrapper logic.
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from ftqc_decoders.decimal_bounds import scaled_log_odds_int
from ftqc_decoders.wave2_candidates import (
    decode_bp_reweight_restarts,
    decode_check_nbr_submip,
    decode_ldpc_lsd,
    decode_windowed_highs_submip,
)


def _load_sparse_dem_json(path: Path):
    obj = json.loads(path.read_text(encoding="utf-8"))
    n_det = int(obj["num_detectors"])
    n_obs = int(obj["num_observables"])
    mechs = obj["mechanisms"]
    n_col = len(mechs)
    weights: list[int] = []
    col_dets: list[list[int]] = []
    col_obs: list[list[int]] = []
    row_cols: list[list[int]] = [[] for _ in range(n_det)]
    p_nums: list[int] = []
    p_dens: list[int] = []
    for j, rec in enumerate(mechs):
        p_frac = Fraction(str(rec[0]))
        if p_frac <= 0:
            p_frac = Fraction(1, 10**12)
        if p_frac >= Fraction(1, 2):
            p_frac = Fraction(49, 100)
        p_nums.append(p_frac.numerator)
        p_dens.append(p_frac.denominator)
        weights.append(max(1, scaled_log_odds_int(p_frac, scale=1000)))
        ds = [int(d) for d in rec[1]]
        om = int(rec[2])
        ls: list[int] = []
        bit = 0
        while om:
            if om & 1:
                ls.append(bit)
            om >>= 1
            bit += 1
        col_dets.append(ds)
        col_obs.append(ls)
        for r in ds:
            row_cols[r].append(j)
    return n_det, n_col, n_obs, weights, col_dets, col_obs, row_cols, p_nums, p_dens


def _parse_syn_line(line: str, m: int) -> list[int]:
    bits = [0] * m
    s = line.strip()
    if s.startswith("s:"):
        body = s[2:].strip()
        if body:
            for tok in body.split(","):
                idx = int(tok)
                if 0 <= idx < m:
                    bits[idx] ^= 1
        return bits
    val = int(s or "0", 16)
    while val:
        lsb = val & -val
        idx = lsb.bit_length() - 1
        if idx < m:
            bits[idx] = 1
        val ^= lsb
    return bits


def main(argv: list[str]) -> int:
    if len(argv) < 4 or argv[1] != "--mode":
        sys.stderr.write("Usage: run_wave2_decoder.py --mode <mode> <dem_file.json>\n")
        return 2
    mode = argv[2]
    dem_path = Path(argv[3])
    m, n, _k_obs, weights, col_dets, col_obs, row_cols, p_nums, p_dens = _load_sparse_dem_json(dem_path)

    out_lines: list[str] = []
    for raw in sys.stdin:
        if not raw.strip():
            continue
        syn = _parse_syn_line(raw, m)
        if not any(syn):
            out_lines.append("0")
            continue
        if mode == "ldpc_lsd_o0":
            res = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_0", lsd_order=0, max_iter=100)
        elif mode == "ldpc_lsd_cs2":
            res = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_CS", lsd_order=2, max_iter=100)
        elif mode == "bp_reweight":
            res = decode_bp_reweight_restarts(m, n, weights, col_dets, col_obs, row_cols, syn, num_restarts=8, max_iters_per_restart=80, seed=20261222)
        elif mode == "check_nbr_highs":
            base = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_0", lsd_order=0, max_iter=100)
            res = decode_check_nbr_submip(m, n, weights, col_dets, col_obs, row_cols, syn, base["chosen"], hops=2, max_active_cols=40000, time_limit_sec=30, seed=20261222)
        elif mode == "windowed_highs":
            base = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_0", lsd_order=0, max_iter=100)
            res = decode_windowed_highs_submip(m, n, weights, col_dets, col_obs, row_cols, syn, base["chosen"], num_windows=4, buffer_dets=1000, time_limit_sec_per_win=15, seed=20261222)
        else:
            sys.stderr.write(f"Unknown mode: {mode}\n")
            return 2
        out_lines.append(res["obs_hex"])
    sys.stdout.write("\n".join(out_lines) + ("\n" if out_lines else ""))
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
