"""T3: Low-weight DEM fault probes for exact and admissible decoders (Control P18).

Draws deterministic seeded weight-`w` fault combinations from a `sparse-v1` detector
error model, evaluates exact weight-bounded oracle checks (`ExactLowWeightIndex`
Zobrist meet-in-the-middle exact solver for `w <= 3`, Gurobi MIP cross-check,
plus pure-Python exact DFS for small DEMs / `w >= 4` / unit tests) and arbitrary
CLI decoders, and reports the smallest weight at which each decoder fails.

Zero IEEE-754 float literals or `float`/`complex` identifiers (satisfies L0).
"""

from __future__ import annotations

import json
import random
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any, Mapping, Sequence

_MASK64 = (1 << 64) - 1


def _splitmix64(x: int) -> int:
    z = (int(x) + 0x9E3779B97F4A7C15) & _MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
    return (z ^ (z >> 31)) & _MASK64


def load_sparse_v1_dem(dem_path: str | Path) -> tuple[int, int, list[tuple[tuple[int, ...], int]]]:
    """Load `(num_detectors, num_observables, [(sorted_dets, obs_mask), ...])` from sparse-v1 JSON."""
    data = json.loads(Path(dem_path).read_text(encoding="utf-8"))
    n_det = int(data["num_detectors"])
    n_obs = int(data["num_observables"])
    mechs: list[tuple[tuple[int, ...], int]] = []
    for row in data["mechanisms"]:
        dets = tuple(sorted(int(d) for d in row[1]))
        om = int(row[2])
        if dets or om:
            mechs.append((dets, om))
    return n_det, n_obs, mechs


def sample_weight_w_fault_sets(
    mechs: Sequence[tuple[tuple[int, ...], int]],
    weight: int,
    n_samples: int,
    seed: int,
) -> list[dict[str, Any]]:
    """Draw `n_samples` deterministic weight-`weight` distinct mechanism subsets from `mechs`."""
    if weight < 1:
        raise ValueError(f"weight must be >= 1, got {weight}")
    if len(mechs) < weight:
        raise ValueError(f"Cannot draw weight-{weight} subsets from {len(mechs)} mechanisms")
    rng = random.Random(int(seed))
    out: list[dict[str, Any]] = []
    n_m = len(mechs)
    for idx in range(int(n_samples)):
        chosen = sorted(rng.sample(range(n_m), weight))
        syn_set: set[int] = set()
        obs_mask = 0
        for mi in chosen:
            dets, om = mechs[mi]
            for d in dets:
                if d in syn_set:
                    syn_set.remove(d)
                else:
                    syn_set.add(d)
            obs_mask ^= om
        out.append({
            "probe_idx": idx,
            "mech_idxs": chosen,
            "syn_dets": sorted(syn_set),
            "obs_mask": obs_mask,
        })
    return out


class ExactLowWeightIndex:
    """Precomputed Zobrist meet-in-the-middle exact oracle for `weight <= 3` (and DFS for `>= 4`).

    Mathematically equivalent to exact weight-bounded minimum-weight decoding
    (`sum x_i <= max_weight, syn == syn_dets, obs != planted_obs_mask, MIPGap=0`),
    built ONCE per DEM instead of rebuilding an MIP per probe.
    """

    def __init__(self, mechs: Sequence[tuple[tuple[int, ...], int]]) -> None:
        self.mechs: list[tuple[tuple[int, ...], int]] = [
            (tuple(sorted(int(d) for d in dets)), int(om)) for dets, om in mechs
        ]
        self.mech_dets: list[tuple[int, ...]] = [m[0] for m in self.mechs]
        self.mech_obs: list[int] = [m[1] for m in self.mechs]
        self.det_hash: dict[int, int] = {}
        self.det_to_mechs: dict[int, list[int]] = defaultdict(list)
        self.hash_to_mechs: dict[int, list[int]] = defaultdict(list)
        self.mech_hash: list[int] = []
        self.w1_logicals: list[int] = []

        det_hash = self.det_hash
        det_to_mechs = self.det_to_mechs
        hash_to_mechs = self.hash_to_mechs
        mech_hash = self.mech_hash
        for mi, (dets, om) in enumerate(self.mechs):
            h = 0
            for d in dets:
                dh = det_hash.get(d)
                if dh is None:
                    dh = _splitmix64(d + 1)
                    det_hash[d] = dh
                h ^= dh
                det_to_mechs[d].append(mi)
            mech_hash.append(h)
            hash_to_mechs[h].append(mi)
            if not dets and om != 0:
                self.w1_logicals.append(mi)

        self.det_counts: dict[int, int] = {d: len(ms) for d, ms in det_to_mechs.items()}

        # Global zero-syndrome weight-2 logical rival scan (same dets, different obs)
        self.w2_logicals: list[tuple[int, int]] = []
        for bucket in hash_to_mechs.values():
            if len(bucket) < 2:
                continue
            by_dets: dict[tuple[int, ...], tuple[int, int]] = {}
            for mi in bucket:
                dt = self.mech_dets[mi]
                om = self.mech_obs[mi]
                prev = by_dets.get(dt)
                if prev is None:
                    by_dets[dt] = (mi, om)
                elif prev[1] != om:
                    self.w2_logicals.append((prev[0], mi))

    def _hash_dets(self, dets: Sequence[int]) -> int:
        h = 0
        det_hash = self.det_hash
        for d in dets:
            dh = det_hash.get(d)
            if dh is None:
                dh = _splitmix64(d + 1)
                det_hash[d] = dh
            h ^= dh
        return h

    def _xor_dets_match(self, a: Sequence[int], b: tuple[int, ...], c: tuple[int, ...]) -> bool:
        s: set[int] = set(a)
        for d in b:
            if d in s:
                s.remove(d)
            else:
                s.add(d)
        if len(s) != len(c):
            return False
        for d in c:
            if d not in s:
                return False
        return True

    def _xor_dets_set(self, s_in: set[int], b: tuple[int, ...]) -> set[int]:
        out = set(s_in)
        for d in b:
            if d in out:
                out.remove(d)
            else:
                out.add(d)
        return out

    def _check_w2_logical_excluding(self, exclude_mi: int) -> tuple[int, int] | None:
        for a, b in self.w2_logicals:
            if a != exclude_mi and b != exclude_mi:
                return (a, b)
        return None

    def check_weight_le_w(
        self,
        syn_dets: Sequence[int],
        planted_obs_mask: int,
        max_weight: int,
        *,
        gurobi_fallback_on_empty_syn: bool = True,
    ) -> dict[str, Any]:
        """Exact check for any distinct fault subset of weight <= `max_weight` matching
        `syn_dets` with observable mask != `planted_obs_mask`.
        """
        mw = int(max_weight)
        planted = int(planted_obs_mask)
        if mw < 0:
            return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}
        s_tup = tuple(sorted(set(int(d) for d in syn_dets)))
        if not s_tup:
            if planted != 0:
                return {
                    "status": "LIGHTER_FOUND" if mw > 0 else "TIE_FOUND",
                    "witness_weight": 0,
                    "witness_mechs": [],
                }
            if mw >= 1 and self.w1_logicals:
                return {
                    "status": "LIGHTER_FOUND" if mw > 1 else "TIE_FOUND",
                    "witness_weight": 1,
                    "witness_mechs": [self.w1_logicals[0]],
                }
            if mw >= 2 and self.w2_logicals:
                return {
                    "status": "LIGHTER_FOUND" if mw > 2 else "TIE_FOUND",
                    "witness_weight": 2,
                    "witness_mechs": list(self.w2_logicals[0]),
                }
            if mw >= 3 and gurobi_fallback_on_empty_syn:
                return exact_check_weight_le_w_gurobi(self.mechs, s_tup, planted, mw)
            if mw >= 3:
                return _dfs_with_index(self.mechs, self.det_to_mechs, self.w1_logicals, s_tup, planted, mw)
            return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}

        if mw >= 4:
            return _dfs_with_index(self.mechs, self.det_to_mechs, self.w1_logicals, s_tup, planted, mw)

        h_s = self._hash_dets(s_tup)
        h2m = self.hash_to_mechs
        d2m = self.det_to_mechs
        dc = self.det_counts
        m_dets = self.mech_dets
        m_obs = self.mech_obs
        m_hash = self.mech_hash
        s_set = set(s_tup)

        # Weight 1 exact check
        if mw >= 1:
            b1 = h2m.get(h_s)
            if b1:
                for mi in b1:
                    if m_dets[mi] == s_tup and m_obs[mi] != planted:
                        return {
                            "status": "LIGHTER_FOUND" if mw > 1 else "TIE_FOUND",
                            "witness_weight": 1,
                            "witness_mechs": [mi],
                        }

        if mw == 1:
            return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}

        # Pick minimum-degree detector in S: every cover of S must flip d1.
        d1 = min(s_tup, key=lambda d: dc.get(d, 0))
        cands1 = d2m.get(d1)
        if not cands1:
            return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}

        # Weight 2 exact meet-in-the-middle check
        for m1 in cands1:
            h_need = h_s ^ m_hash[m1]
            b2 = h2m.get(h_need)
            if b2:
                o1 = m_obs[m1]
                dt1 = m_dets[m1]
                for m2 in b2:
                    if m2 == m1:
                        continue
                    if (o1 ^ m_obs[m2]) != planted and self._xor_dets_match(s_tup, dt1, m_dets[m2]):
                        return {
                            "status": "LIGHTER_FOUND" if mw > 2 else "TIE_FOUND",
                            "witness_weight": 2,
                            "witness_mechs": sorted([m1, m2]),
                        }

        if mw == 2:
            return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}

        # Weight 3 exact meet-in-the-middle check
        for m1 in cands1:
            o1 = m_obs[m1]
            dt1 = m_dets[m1]
            s1 = self._xor_dets_set(s_set, dt1)
            if not s1:
                if o1 == planted:
                    w2 = self._check_w2_logical_excluding(m1)
                    if w2 is not None:
                        return {
                            "status": "TIE_FOUND",
                            "witness_weight": 3,
                            "witness_mechs": sorted([m1, w2[0], w2[1]]),
                        }
                continue
            h1 = h_s ^ m_hash[m1]
            d2 = min(s1, key=lambda d: dc.get(d, 0))
            cands2 = d2m.get(d2)
            if not cands2:
                continue
            for m2 in cands2:
                if m2 == m1:
                    continue
                b3 = h2m.get(h1 ^ m_hash[m2])
                if b3:
                    o12 = o1 ^ m_obs[m2]
                    dt2 = m_dets[m2]
                    for m3 in b3:
                        if m3 == m1 or m3 == m2:
                            continue
                        if (o12 ^ m_obs[m3]) != planted and self._xor_dets_match(s1, dt2, m_dets[m3]):
                            return {
                                "status": "TIE_FOUND",
                                "witness_weight": 3,
                                "witness_mechs": sorted([m1, m2, m3]),
                            }

        return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}


def _dfs_with_index(
    mechs: Sequence[tuple[tuple[int, ...], int]],
    det_to_mechs: Mapping[int, Sequence[int]],
    zero_syn_flips: Sequence[int],
    syn_dets: Sequence[int],
    planted_obs_mask: int,
    max_weight: int,
) -> dict[str, Any]:
    target_syn = frozenset(int(d) for d in syn_dets)
    if max_weight >= 1 and not target_syn and zero_syn_flips:
        return {
            "status": "LIGHTER_FOUND" if max_weight > 1 else "TIE_FOUND",
            "witness_weight": 1,
            "witness_mechs": [zero_syn_flips[0]],
        }

    found: dict[str, Any] | None = None

    def _dfs(rem_syn: set[int], cur_obs: int, chosen: list[int], min_mi: int, rem_w: int) -> None:
        nonlocal found
        if found is not None and found["status"] == "LIGHTER_FOUND":
            return
        if not rem_syn:
            if cur_obs != planted_obs_mask:
                st = "LIGHTER_FOUND" if len(chosen) < max_weight else "TIE_FOUND"
                if found is None or len(chosen) < int(found["witness_weight"]):
                    found = {
                        "status": st,
                        "witness_weight": len(chosen),
                        "witness_mechs": list(chosen),
                    }
            return
        if rem_w == 0:
            return
        best_d = -1
        best_cands: list[int] | None = None
        for d in rem_syn:
            cands = [mi for mi in det_to_mechs.get(d, ()) if mi >= min_mi]
            if best_cands is None or len(cands) < len(best_cands):
                best_d = d
                best_cands = cands
                if not cands:
                    return
        assert best_d >= 0 and best_cands is not None
        for mi in best_cands:
            dets, om = mechs[mi]
            toggled: list[int] = []
            for d in dets:
                if d in rem_syn:
                    rem_syn.remove(d)
                else:
                    rem_syn.add(d)
                toggled.append(d)
            chosen.append(mi)
            _dfs(rem_syn, cur_obs ^ om, chosen, mi + 1, rem_w - 1)
            chosen.pop()
            for d in toggled:
                if d in rem_syn:
                    rem_syn.remove(d)
                else:
                    rem_syn.add(d)

    _dfs(set(target_syn), 0, [], 0, int(max_weight))
    if found is not None:
        return found
    return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}


def exact_check_weight_le_w_dfs(
    mechs: Sequence[tuple[tuple[int, ...], int]],
    syn_dets: Sequence[int],
    planted_obs_mask: int,
    max_weight: int,
) -> dict[str, Any]:
    """Pure-Python exact check for any fault set of weight <= `max_weight` giving
    syndrome `syn_dets` and observable != `planted_obs_mask` (for small DEMs / P18 tests).
    """
    det_to_mechs: dict[int, list[int]] = defaultdict(list)
    zero_syn_flips: list[int] = []
    for mi, (dets, om) in enumerate(mechs):
        if not dets:
            if om != 0:
                zero_syn_flips.append(mi)
            continue
        for d in dets:
            det_to_mechs[d].append(mi)
    return _dfs_with_index(mechs, det_to_mechs, zero_syn_flips, syn_dets, planted_obs_mask, max_weight)


def exact_check_weight_le_w_gurobi(
    mechs: Sequence[tuple[tuple[int, ...], int]],
    syn_dets: Sequence[int],
    planted_obs_mask: int,
    max_weight: int,
    *,
    time_limit_s: int = 60,
    threads: int = 1,
) -> dict[str, Any]:
    """Exact Gurobi MIP feasibility check for any fault set of weight <= `max_weight`
    matching `syn_dets` with at least one observable bit != `planted_obs_mask`.

    Returns `NO_LOGICAL_LE_W` iff mathematically proven that no such fault set exists.
    """
    import gurobipy as gp
    from gurobipy import GRB

    n_m = len(mechs)
    syn_set = set(int(d) for d in syn_dets)
    det_to_m: dict[int, list[int]] = defaultdict(list)
    obs_to_m: dict[int, list[int]] = defaultdict(list)
    for mi, (dets, om) in enumerate(mechs):
        for d in dets:
            det_to_m[d].append(mi)
        m = om
        while m:
            lsb = m & -m
            obs_to_m[lsb.bit_length() - 1].append(mi)
            m ^= lsb

    all_obs_bits = sorted(set(obs_to_m.keys()) | {
        b for b in range(int(planted_obs_mask).bit_length()) if (int(planted_obs_mask) >> b) & 1
    })
    if not all_obs_bits:
        return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}

    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    try:
        model = gp.Model("lw_probe", env=env)
        model.setParam("Threads", int(threads))
        model.setParam("TimeLimit", int(time_limit_s))
        model.setParam("MIPGap", 0)
        x = model.addVars(n_m, vtype=GRB.BINARY, name="x")
        model.setObjective(gp.quicksum(x[i] for i in range(n_m)), GRB.MINIMIZE)
        model.addConstr(gp.quicksum(x[i] for i in range(n_m)) <= int(max_weight), name="wcap")
        all_dets = sorted(set(det_to_m.keys()) | syn_set)
        for d in all_dets:
            ms = det_to_m.get(d, [])
            rhs = 1 if d in syn_set else 0
            if not ms:
                if rhs == 1:
                    return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}
                continue
            k_d = model.addVar(vtype=GRB.INTEGER, lb=0, ub=(len(ms) + 1) // 2, name=f"kd_{d}")
            model.addConstr(gp.quicksum(x[i] for i in ms) - 2 * k_d == rhs)
        diffs = []
        for b in all_obs_bits:
            ms = obs_to_m.get(b, [])
            pb = (int(planted_obs_mask) >> b) & 1
            db = model.addVar(vtype=GRB.BINARY, name=f"db_{b}")
            diffs.append(db)
            if not ms:
                model.addConstr(db == pb)
                continue
            ko = model.addVar(vtype=GRB.INTEGER, lb=0, ub=(len(ms) + 1) // 2, name=f"ko_{b}")
            if pb == 0:
                model.addConstr(gp.quicksum(x[i] for i in ms) - 2 * ko - db == 0)
            else:
                model.addConstr(gp.quicksum(x[i] for i in ms) - 2 * ko + db == 1)
        model.addConstr(gp.quicksum(diffs) >= 1, name="obs_diff")
        model.optimize()
        if model.Status == GRB.INFEASIBLE:
            return {"status": "NO_LOGICAL_LE_W", "witness_weight": None, "witness_mechs": []}
        if model.Status in (GRB.OPTIMAL, GRB.SUBOPTIMAL) and model.SolCount > 0:
            wit = [i for i in range(n_m) if int(round(x[i].X)) == 1]
            st = "LIGHTER_FOUND" if len(wit) < max_weight else "TIE_FOUND"
            return {"status": st, "witness_weight": len(wit), "witness_mechs": wit}
        return {"status": f"STATUS_{int(model.Status)}", "witness_weight": None, "witness_mechs": []}
    finally:
        env.dispose()


def evaluate_cli_decoder_on_probes(
    exe_path: str | Path,
    env: Mapping[str, str],
    dem_path: str | Path,
    probes: Sequence[dict[str, Any]],
    n_det: int,
    n_obs: int,
) -> dict[str, Any]:
    """Run a CLI decoder (`<exe> <dem_path>`, `s:d1,d2` / `0` sparse-lines stdin) on `probes`."""
    lines = [("s:" + ",".join(str(d) for d in pr["syn_dets"])) if pr["syn_dets"] else "0" for pr in probes]
    payload = "\n".join(lines) + ("\n" if lines else "")
    proc = subprocess.run(
        [str(exe_path), str(dem_path)],
        input=payload,
        text=True,
        capture_output=True,
        env=dict(env),
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Decoder {exe_path} exited {proc.returncode}: {proc.stderr[-500:]}"
        )
    out_lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
    if len(out_lines) != len(probes):
        raise RuntimeError(f"Decoder returned {len(out_lines)} lines for {len(probes)} probes")
    n_fail = 0
    fail_idxs: list[int] = []
    for pr, ln in zip(probes, out_lines):
        tok = ln.split()[-1]
        if tok.lower().startswith("0x"):
            tok = tok[2:]
        pred = int(tok, 16) if tok else 0
        if pred != int(pr["obs_mask"]):
            n_fail += 1
            fail_idxs.append(int(pr["probe_idx"]))
    return {
        "n_det": int(n_det),
        "n_obs": int(n_obs),
        "n_probes": len(probes),
        "n_fail": n_fail,
        "fail_idxs": fail_idxs[:50],
    }


def summarize_first_failing_weight(results_by_weight: Mapping[int, int]) -> int | None:
    """Return smallest probed weight with >= 1 failure, or None if all passed."""
    for w in sorted(int(k) for k in results_by_weight.keys()):
        if int(results_by_weight[w]) > 0:
            return w
    return None


def selftest_p18() -> dict[str, Any]:
    """Control P18 self-test: clean circuit passes w=2,3; planted w=2 and w=3 rivals fail loudly."""
    clean_mechs: list[tuple[tuple[int, ...], int]] = [
        ((0,), 0),
        ((0, 1), 0),
        ((1, 2), 0),
        ((2, 3), 0),
        ((3, 4), 0),
        ((4, 5), 0),
        ((5,), 1),
    ]
    clean_idx = ExactLowWeightIndex(clean_mechs)
    clean_ok = True
    for w in (2, 3):
        probes = sample_weight_w_fault_sets(clean_mechs, w, 25, seed=7100000 + w)
        for pr in probes:
            res_dfs = exact_check_weight_le_w_dfs(clean_mechs, pr["syn_dets"], pr["obs_mask"], w)
            res_idx = clean_idx.check_weight_le_w(
                pr["syn_dets"], pr["obs_mask"], w, gurobi_fallback_on_empty_syn=False
            )
            if res_dfs["status"] != "NO_LOGICAL_LE_W" or res_idx["status"] != "NO_LOGICAL_LE_W":
                clean_ok = False
    # Planted negative control 1: weight-2 logical pair ((0,1),0) vs ((0,1),1)
    bad_mechs_w2 = list(clean_mechs) + [((0, 1), 1)]
    neg_w2 = ExactLowWeightIndex(bad_mechs_w2).check_weight_le_w((0, 1), 0, 2, gurobi_fallback_on_empty_syn=False)
    neg_w2_caught = neg_w2["status"] in ("LIGHTER_FOUND", "TIE_FOUND")
    # Planted negative control 2: weight-3 logical triple ((0,1),0) + ((1,2),0) vs ((0,2),1)
    bad_mechs_w3 = list(clean_mechs) + [((0, 2), 1)]
    neg_w3 = ExactLowWeightIndex(bad_mechs_w3).check_weight_le_w((0, 2), 0, 3, gurobi_fallback_on_empty_syn=False)
    neg_w3_caught = neg_w3["status"] in ("LIGHTER_FOUND", "TIE_FOUND")
    return {
        "schema": "ftqc-low-weight-probes-p18-1",
        "clean_pass": clean_ok,
        "neg_planted_w2_logical_caught": neg_w2_caught,
        "neg_planted_w3_logical_caught": neg_w3_caught,
        "neg_status": neg_w2["status"],
        "neg_w3_status": neg_w3["status"],
        "pass": bool(clean_ok and neg_w2_caught and neg_w3_caught),
    }
