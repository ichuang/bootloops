#!/usr/bin/env python3
"""Referee-compatible stateless untrusted decoder launcher (E07/P4) for Wave 2 candidates.

CLI matches competition verifier oracle_sampler.py:
  python3 run_wave2_decoder.py --mode <mode> <dem_file.json>

Modes:
  Full-DEM:  ldpc_lsd_o0 | ldpc_lsd_cs2 | bp_reweight | check_nbr_highs | windowed_highs
  CSS-split: css_ldpc_lsd_o0 | css_check_nbr_highs | css_relay_exact
             (auto-splits raw sparse-v1 DEM with exact atomic-mechanism CSS lifting check;
              fails closed to full-DEM on any non-CSS coupling)

Reads syndromes on stdin (s:d1,d2,... sparse-lines OR LSB-first hex lines).
Writes one LSB-first hex observable prediction per line on stdout.
Deterministic, zero persistent state, zero floats in wrapper logic (L0-clean).
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from ftqc_decoders.css_sector_split import split_raw_dem_css_sectors
from ftqc_decoders.decimal_bounds import scaled_log_odds_int
from ftqc_decoders.two_stage import find_relay_bp_exact_bin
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
    col_obs_masks: list[int] = []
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
        col_obs_masks.append(om)
        ls: list[int] = []
        bit = 0
        tmp = om
        while tmp:
            if tmp & 1:
                ls.append(bit)
            tmp >>= 1
            bit += 1
        col_dets.append(ds)
        col_obs.append(ls)
        for r in ds:
            row_cols[r].append(j)
    return n_det, n_col, n_obs, weights, col_dets, col_obs, col_obs_masks, row_cols, p_nums, p_dens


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


def _bits_to_hex_lsb(bits: list[int]) -> str:
    val = 0
    for idx, b in enumerate(bits):
        if b & 1:
            val |= 1 << idx
    return f"{val:x}"


def _write_relay_problem(
    path: Path,
    m: int,
    k_obs: int,
    weights: list[int],
    col_dets: list[list[int]],
    col_obs: list[list[int]],
    p_nums: list[int],
    p_dens: list[int],
) -> None:
    lines = [f"RELAY_EXACT_V1 {m} {len(weights)} {k_obs}"]
    for j in range(len(weights)):
        t_val = (int(p_nums[j]) << 64) // int(p_dens[j])
        if t_val < 1:
            t_val = 1
        ds = col_dets[j]
        ol = col_obs[j]
        d_part = f"D {len(ds)} " + " ".join(str(d) for d in ds) if ds else "D 0"
        l_part = f"L {len(ol)} " + " ".join(str(o) for o in ol) if ol else "L 0"
        lines.append(f"{weights[j]} T:{t_val} {d_part} {l_part}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _run_relay_batch(
    prob_path: Path,
    syn_list: list[list[int]],
    *,
    schedule: str = "serial",
    alpha: str = "3/4",
    pre_iters: int = 100,
    num_relays: int = 30,
    iters_per_relay: int = 40,
    stage2: str = "osd_e_10",
    seed: int = 20261222,
    timeout_sec: int = 600,
) -> list[int]:
    bpath = shutil.which("relay_bp_exact") or find_relay_bp_exact_bin()
    if not bpath:
        raise RuntimeError("relay_bp_exact binary not found")
    payload = "".join(_bits_to_hex_lsb(s) + "\n" for s in syn_list)
    cmd = [
        bpath,
        "--problem", str(prob_path),
        "--mode", "stream",
        "--seed", str(int(seed)),
        "--pre-iters", str(int(pre_iters)),
        "--num-relays", str(int(num_relays)),
        "--iters-per-relay", str(int(iters_per_relay)),
        "--gamma0", "7/20",
        "--gamma-min", "1/5",
        "--gamma-max", "3/5",
        "--alpha", alpha,
        "--stop-n", "1",
        "--schedule", schedule,
        "--stage2", stage2,
        "--osd-depth", "10",
    ]
    pr = subprocess.run(cmd, input=payload, capture_output=True, text=True, timeout=timeout_sec)
    if pr.returncode != 0:
        raise RuntimeError(f"relay_bp_exact rc={pr.returncode}: {pr.stderr[:200]}")
    lines = [ln.strip() for ln in pr.stdout.splitlines() if ln.strip()]
    if len(lines) != len(syn_list):
        raise RuntimeError(f"relay_bp_exact line mismatch: {len(lines)} != {len(syn_list)}")
    return [int(ln.split()[8] or "0", 16) for ln in lines]


def _decode_single_sector(
    mode: str,
    m: int,
    n: int,
    weights: list[int],
    col_dets: list[list[int]],
    col_obs: list[list[int]],
    row_cols: list[list[int]],
    p_nums: list[int],
    p_dens: list[int],
    syn: list[int],
) -> int:
    if not any(syn):
        return 0
    if mode in ("ldpc_lsd_o0", "css_ldpc_lsd_o0"):
        res = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_0", lsd_order=0, max_iter=100)
    elif mode == "ldpc_lsd_cs2":
        res = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_CS", lsd_order=2, max_iter=100)
    elif mode == "bp_reweight":
        res = decode_bp_reweight_restarts(m, n, weights, col_dets, col_obs, row_cols, syn, num_restarts=8, max_iters_per_restart=80, seed=20261222)
    elif mode in ("check_nbr_highs", "css_check_nbr_highs"):
        base = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_0", lsd_order=0, max_iter=100)
        res = decode_check_nbr_submip(m, n, weights, col_dets, col_obs, row_cols, syn, base["chosen"], hops=2, max_active_cols=40000, time_limit_sec=30, seed=20261222)
    elif mode == "windowed_highs":
        base = decode_ldpc_lsd(m, n, weights, col_dets, col_obs, p_nums, p_dens, syn, lsd_method="LSD_0", lsd_order=0, max_iter=100)
        res = decode_windowed_highs_submip(m, n, weights, col_dets, col_obs, row_cols, syn, base["chosen"], num_windows=4, buffer_dets=1000, time_limit_sec_per_win=15, seed=20261222)
    else:
        raise ValueError(f"Unknown mode: {mode}")
    return int(res["obs_hex"] or "0", 16)


def main(argv: list[str]) -> int:
    if len(argv) < 4 or argv[1] != "--mode":
        sys.stderr.write("Usage: run_wave2_decoder.py --mode <mode> <dem_file.json>\n")
        return 2
    mode = argv[2]
    dem_path = Path(argv[3])
    m, n, k_obs, weights, col_dets, col_obs, col_obs_masks, row_cols, p_nums, p_dens = _load_sparse_dem_json(dem_path)
    syns = [_parse_syn_line(raw, m) for raw in sys.stdin if raw.strip()]
    if not syns:
        return 0

    if mode in ("css_ldpc_lsd_o0", "css_check_nbr_highs", "css_relay_exact"):
        split = split_raw_dem_css_sectors(m, k_obs, col_dets, col_obs_masks, p_nums, p_dens)
    else:
        split = None

    obs_out = [0] * len(syns)
    if split is not None:
        for sec in split["sectors"]:
            det_idx = sec["det_indices"]
            sec_syns = [[s[d] for d in det_idx] for s in syns]
            if mode == "css_relay_exact":
                with tempfile.TemporaryDirectory(prefix="css_rel_") as td:
                    pp = Path(td) / "sec.txt"
                    _write_relay_problem(pp, sec["m_sec"], k_obs, sec["weights"], sec["col_dets"], sec["col_obs"], sec["p_nums"], sec["p_dens"])
                    preds = _run_relay_batch(pp, sec_syns)
                    for i, pv in enumerate(preds):
                        obs_out[i] ^= pv
            else:
                for i, ss in enumerate(sec_syns):
                    obs_out[i] ^= _decode_single_sector(
                        mode, sec["m_sec"], sec["n_sec"], sec["weights"],
                        sec["col_dets"], sec["col_obs"], sec["row_cols"],
                        sec["p_nums"], sec["p_dens"], ss,
                    )
    elif mode == "css_relay_exact":
        with tempfile.TemporaryDirectory(prefix="full_rel_") as td:
            pp = Path(td) / "full.txt"
            _write_relay_problem(pp, m, k_obs, weights, col_dets, col_obs, p_nums, p_dens)
            obs_out = _run_relay_batch(pp, syns)
    else:
        for i, ss in enumerate(syns):
            obs_out[i] = _decode_single_sector(mode, m, n, weights, col_dets, col_obs, row_cols, p_nums, p_dens, ss)

    sys.stdout.write("\n".join(f"{v:x}" for v in obs_out) + "\n")
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
