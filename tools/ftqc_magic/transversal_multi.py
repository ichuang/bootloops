"""Sampling and exact pair sums for transversal-T blocks that deliver k >= 2 outputs into surface patches.

Same circuit, noise, matching and open gap as `transversal_delivery`; nothing is approximated. Three
changes make k = 11 patches of distance 19 affordable:

  1. Two-stage sampling. The merged fault mechanisms are independent. Those that flip a post-selected
     detector or touch the block before T ("side", a few thousand) are sampled first. Only shots that pass the
     block post-selection get the other mechanisms ("plain", 7e5 for k = 11). A plain mechanism flips no
     post-selected detector and has no part before T, so it cannot change acceptance: the two stages
     give the same joint law as one draw of all mechanisms.
  2. The exact evaluator is compiled on the same block with small patches (`small_d`). Acceptance and logical
     classes depend on a label only through (A, block detectors, e, f) after the patch corrections, and the
     map from there does not involve the patch size. `label_part` moves labels between the two circuits.
  3. Per-output keeping: a block is dropped if a post-selected detector fires, output group g is kept if
     the gaps of its own patches pass.

`local_seam=True` is a different (looser) rule: a repeated-boundary-check detector of patch i drops the group of
output i only, not the block. The block X checks still use the patch discs of every output.
"""

from __future__ import annotations

import random
from collections import defaultdict
from dataclasses import replace
from typing import Any, Iterable, Sequence

import numpy as np

from .transversal_delivery import (LATENCY_TICKS, BlockSpec, Delivery, FaultTable, Params, PatchMatcher, build_delivery,
                                   fault_table, mask_of, merged_rates, supp)
from .transversal_encoders import group_ok
from .transversal_source import CompiledSource, SourceCircuitError, _Span, compile_source

# ----------------------------------------------------------------------------------- Z-check sets


def light_z_words(spec: BlockSpec, weight: int = 4) -> list[int]:
    """All Z stabilizers of weight 4 (or up to 6) of the block, from pairs or triples of equal syndrome."""
    col = [sum((x >> q & 1) << i for i, x in enumerate(spec.hx + spec.lx)) for q in range(spec.n)]
    half: dict[int, list[int]] = defaultdict(list)
    for a in range(spec.n):
        for b in range(a + 1, spec.n):
            if weight == 4:
                half[col[a] ^ col[b]].append(1 << a | 1 << b)
            else:
                for c in range(b + 1, spec.n):
                    half[col[a] ^ col[b] ^ col[c]].append(1 << a | 1 << b | 1 << c)
    return sorted({u | v for ws in half.values() for i, u in enumerate(ws) for v in ws[:i] if not u & v})


def low_degree_checks(spec: BlockSpec, tries: int = 400, seed: int = 0) -> tuple[int, ...]:
    """Generating set of the Z stabilizers with few checks per qubit, one less on the representatives.

    This is the construction rule of `rm15_z_checks` for any block: lightest words first, then the smallest
    largest degree (a representative qubit counts one more, for its boundary contact). No noise model enters."""
    sz = _Span()
    rank = sum(sz.add(z, 0) for z in spec.hz)
    pool = light_z_words(spec)
    sp = _Span()
    if sum(sp.add(w, 0) for w in pool) < rank:
        pool = pool + [z for z in spec.hz if z.bit_count() > 4] + (light_z_words(spec, 6) if spec.n <= 64 else [])
    reps = mask_of(q for r in spec.reps for q in supp(r))
    rng, best = random.Random(seed), None
    for _ in range(tries):
        sp, deg, out = _Span(), [reps >> q & 1 for q in range(spec.n)], []
        left = rng.sample(pool, min(len(pool), 3000))
        for wt in sorted({w.bit_count() for w in left}):
            cand = [(supp(w), w) for w in left if w.bit_count() == wt]
            while cand and len(out) < rank:
                scored = [(max(deg[q] for q in s), sum(deg[q] ** 2 for q in s), i) for i, (s, _) in enumerate(cand)]
                i = min(scored)[2]
                s, w = cand.pop(i)
                if sp.add(w, 0):
                    out.append(w)
                    for q in s:
                        deg[q] += 1
                else:
                    cand = [c for c in cand if sp.reduce(c[1])[0]]
        if len(out) == rank:
            key = (max(deg), sum(w.bit_count() for w in out), sum(d * d for d in deg))
            if best is None or key < best[0]:
                best = (key, tuple(sorted(out)))
    if best is None:
        raise SourceCircuitError("no generating set found")
    return best[1]


# ----------------------------------------------------------------------------- evaluator transfer


class SmallEvaluator:
    """Exact evaluator of the block, compiled with patches of distance `small_d`."""

    def __init__(self, spec: BlockSpec, params: Params, small_d: int = 7) -> None:
        self.dl = build_delivery(spec, replace(params, d=small_d))
        self.comp: CompiledSource = compile_source(self.dl.circuit)
        self.n, self.nd, self.k = self.comp.n, self.comp.nd, self.comp.k
        self.col = {kd[1]: self.n + j for j, kd in enumerate(self.dl.det_kind) if kd[0] == "post"}

    def label(self, A: int, block_dets: Iterable[str], e: int, f: int) -> int:
        return A | sum(1 << self.col[x] for x in block_dets) | e << self.n + self.nd | f << self.n + self.nd + self.k


def label_part(dl: Delivery, tab: FaultTable, lab: int) -> tuple[int, tuple[str, ...], int, int]:
    """(A, names of fired post-selected detectors, e, f) of a label of a full circuit."""
    n, nd, k = tab.n, tab.nd, tab.k
    d = lab >> n & (1 << nd) - 1
    ms = (1 << k) - 1
    return (lab & (1 << n) - 1, tuple(dl.det_kind[j][1] for j in supp(d) if dl.det_kind[j][0] == "post"),
            lab >> n + nd & ms, lab >> n + nd + k & ms)


# ----------------------------------------------------------------------------------------- engine


def pack(labels: Sequence[int], width: int) -> np.ndarray:
    """Label rows as little-endian uint64 words."""
    nb = (width + 63) // 64 * 8
    return np.frombuffer(b"".join(l.to_bytes(nb, "little") for l in labels), dtype=np.uint64).reshape(-1, nb // 8).copy()


def unpack(words: np.ndarray, width: int) -> np.ndarray:
    return np.unpackbits(words.view(np.uint8), axis=1, bitorder="little")[:, :width].astype(bool)


class MultiEngine:
    """Two-stage sampler and exact scorer. groups: output indices that form one magic state."""

    def __init__(self, spec: BlockSpec, params: Params, groups: Sequence[Sequence[int]] | None = None, p: float = 1e-3,
                 small_d: int = 7, local_seam: bool = False) -> None:
        self.spec, self.params, self.p = spec, params, p
        self.k = len(spec.lx)
        self.groups = [tuple(g) for g in (groups or [(i,) for i in range(self.k)])]
        if sorted(q for g in self.groups for q in g) != list(range(self.k)):
            raise SourceCircuitError("groups must partition the outputs")
        self.gmask = [mask_of(g) for g in self.groups]
        self.full = build_delivery(spec, params)
        self.tab = fault_table(self.full.circuit)
        self.rates = merged_rates(self.tab, p)
        self.matcher = PatchMatcher(self.full, self.rates, self.tab)
        if params.latency:
            self.vis = build_delivery(spec, replace(params, latency=0))
            vt = fault_table(self.vis.circuit)
            self.vis_matcher = PatchMatcher(self.vis, merged_rates(vt, p), vt)
        else:
            self.vis, self.vis_matcher = self.full, self.matcher
        where = {kd: j for j, kd in enumerate(self.full.det_kind)}
        last = self.vis.params.rounds
        cols = [(j, where[kd]) for j, kd in enumerate(self.vis.det_kind) if kd[0] != "post" and (kd[4] < last or not params.latency)]
        self.vis_a, self.vis_b = (np.array(c) for c in zip(*cols))
        self.small = SmallEvaluator(spec, params, small_d)
        n, nd = self.tab.n, self.tab.nd
        self.n, self.nd, self.width = n, nd, n + nd + 2 * self.k
        kinds = self.full.det_kind
        self.post = [j for j, kd in enumerate(kinds) if kd[0] == "post"]
        self.soft = [j for j in self.post if kinds[j][1].startswith("hx")]
        seam = [j for j in self.post if kinds[j][1].startswith("m")]
        self.local = seam if local_seam else []
        self.local_out = np.array([int(kinds[j][1][1:].split("_")[0]) for j in self.local], dtype=int)
        hard = set(self.soft) | set(self.local)
        self.rigid = [j for j in self.post if j not in hard]
        # side mechanisms: any post-selected detector or any part before T
        pm = sum(1 << n + j for j in self.post) | (1 << n) - 1
        self.side = sorted(l for l in self.rates if l & pm)
        self.plain = sorted(l for l in self.rates if not l & pm)
        self.side_rows = pack(self.side, self.width)
        ccol = list(range(n)) + [n + j for j in self.post]  # compact columns of stage 1
        self.ncompact = len(ccol)
        at = {c: i for i, c in enumerate(ccol)}
        self.c_rigid = [at[n + j] for j in self.rigid]
        self.c_soft = [at[n + j] for j in self.soft]
        abort = [j for j in self.post if j not in set(self.local)]
        self.c_abort = [at[n + j] for j in abort]
        self.abort_tick = np.array([self.full.det_tick[j] for j in abort])
        self.dem1 = self._dem(((l, [at[b] for b in supp(l & pm)]) for l in self.side), self.ncompact)
        self.dem2 = self._dem(((l, supp(l)) for l in self.plain), self.width)
        live = np.array(self.full.live_block) + np.array(self.full.live_patch)
        self.cum = np.concatenate([[0], np.cumsum(live)])

    def _dem(self, items: Iterable[tuple[int, list[int]]], width: int) -> Any:
        import stim
        dem = stim.DetectorErrorModel()
        for lab, bits in items:
            dem.append("error", self.rates[lab], [stim.target_relative_detector_id(b) for b in bits])
        dem.append("detector", [], [stim.target_relative_detector_id(width - 1)])
        return dem

    # ---- sampling
    def samplers(self, seed: int) -> tuple[Any, Any]:
        return self.dem1.compile_sampler(seed=2 * seed), self.dem2.compile_sampler(seed=2 * seed + 1)

    def stage1(self, sampler: Any, shots: int) -> tuple[np.ndarray, np.ndarray]:
        """(live cost of every shot, packed side rows of the shots that the block checks do not surely reject)."""
        det, _, err = sampler.sample(shots, return_errors=True, bit_packed=True)
        det = np.unpackbits(det, axis=1, bitorder="little")[:, :self.ncompact].astype(bool)
        T = self.full.ticks
        first = np.where(det[:, self.c_abort], self.abort_tick[None, :], T).min(axis=1)
        cost = self.cum[np.minimum(first + 1 + LATENCY_TICKS, T)]
        ok = ~det[:, self.c_rigid].any(axis=1) & (det[:, :self.n].any(axis=1) | ~det[:, self.c_soft].any(axis=1))
        idx = np.flatnonzero(ok)
        rows = np.zeros((len(idx), self.side_rows.shape[1]), dtype=np.uint64)
        s, e = np.nonzero(np.unpackbits(err[idx], axis=1, bitorder="little")[:, :len(self.side_rows)])
        np.bitwise_xor.at(rows, s, self.side_rows[e])
        return cost, rows

    def stage2(self, sampler: Any, rows: np.ndarray) -> np.ndarray:
        """Adds the plain mechanisms to packed rows; returns boolean label rows."""
        if not len(rows):
            return np.zeros((0, self.width), dtype=bool)
        det, _, _ = sampler.sample(len(rows), bit_packed=True)
        out = unpack(rows, self.width)
        out ^= np.unpackbits(det, axis=1, bitorder="little")[:, :self.width].astype(bool)
        return out

    # ---- scoring
    def score(self, raw: np.ndarray, rng: np.random.Generator | None = None) -> dict[str, np.ndarray]:
        """Exact scores of label rows whose rigid block bits are zero.

        acc: acceptance; gerr[:, g]: P(group g wrong | accept); any: P(some group wrong | accept); gap[:, g]: the smallest of the gaps
        of the group's patches (-1 when a local seam detector fired); cls: with rng, one draw of the
        logical class per shot, as wrong-group flags."""
        n, nd, k, m, G = self.n, self.nd, self.k, len(raw), len(self.groups)
        A, det, obs = raw[:, :n], raw[:, n:n + nd], raw[:, n + nd:].astype(np.uint8)
        if m:
            dz, dx = self.matcher.decode(det)
            vis = np.zeros((m, len(self.vis.det_kind)), dtype=np.uint8)
            vis[:, self.vis_a] = det[:, self.vis_b]
            pg = self.vis_matcher.gap(vis)
        else:
            dz = dx = np.zeros((0, k), np.uint8)
            pg = np.zeros((0, 2 * k))
        e, f = obs[:, :k] ^ dz, obs[:, k:] ^ dx
        pg = np.minimum(pg[:, :k], pg[:, k:])
        if self.local:
            for o in range(k):
                cols = [j for j, i in zip(self.local, self.local_out) if i == o]
                pg[det[:, cols].any(axis=1), o] = -1
        gap = np.stack([pg[:, list(g)].min(axis=1) for g in self.groups], axis=1)
        acc = (~det[:, self.soft].any(axis=1)).astype(float)
        gerr, wrong = np.zeros((m, G)), np.zeros((m, G), dtype=bool)
        any_ = np.zeros(m)
        for s in np.flatnonzero(A.any(axis=1) | ((acc > 0) & (e.any(axis=1) | f.any(axis=1)))):
            r = self.small.comp.evaluate_label(self._small_label(A[s], det[s], e[s], f[s]))
            acc[s] = float(r.acceptance)
            if not r.acceptance:
                continue
            gerr[s] = [float(1 - group_ok(r, gm) / r.acceptance) for gm in self.gmask]
            any_[s] = float(r.infidelity)
            if rng is not None and any_[s]:
                sec = r.sectors[0]  # block detectors are all post-selected: one sector
                c = sec.c0
                for b in sec.basis:
                    if rng.random() < 0.5:
                        c ^= b
                wrong[s] = [bool(c & gm) for gm in self.gmask]
        return {"acc": acc, "gerr": gerr, "any": any_, "gap": gap, "wrong": wrong, "coherent": A.any(axis=1)}

    def _small_label(self, A: np.ndarray, det: np.ndarray, e: np.ndarray, f: np.ndarray) -> int:
        bits = lambda v: sum(1 << int(i) for i in np.flatnonzero(v))
        return self.small.label(bits(A), [self.full.det_kind[j][1] for j in self.soft if det[j]], bits(e), bits(f))

    def label_rows(self, labels: Sequence[int]) -> np.ndarray:
        return unpack(pack(labels, self.width), self.width)

    # ---- accounting
    def peak_cost(self) -> dict[str, int]:
        """`full`: peak live qubits x all ticks. `before`, `after`: the same in two parts, split at the tick in
        which the patches start (peak of each part), for a gated start where rejected blocks start no patch."""
        live = self.cum[1:] - self.cum[:-1]
        s = self.full.merge_start
        return {"full": int(live.max()) * len(live), "before": int(live[:s].max()) * s, "after": int(live[s:].max()) * (len(live) - s)}

    def started(self, cost: np.ndarray) -> np.ndarray:
        """Shots whose attempt was still running when the patches started."""
        return cost > self.cum[self.full.merge_start]


def side_rejection(eng: MultiEngine) -> dict[str, float]:
    """Sum of the rates of the mechanisms that flip a block-wide post-selected detector, by what they flip
    first in the order z (Z checks and flags), m (boundary repeats), hx (X readout only)."""
    n, out = eng.n, defaultdict(float)
    kinds = eng.full.det_kind
    for l in eng.side:
        nm = {kinds[j][1][0] for j in supp(l >> n & (1 << eng.nd) - 1) if kinds[j][0] == "post"}
        if nm:
            out["z" if nm & {"z", "v"} else "m" if "m" in nm else "hx"] += eng.rates[l]
    return dict(out)



# ----------------------------------------------------------------------------- small test block


def cube_spec() -> BlockSpec:
    """[[8,3,2]] cube: T on even corners and T^dagger on odd ones make a CCZ state. Distance 2, for checks
    of the delivery of entangled outputs only."""
    pts = range(8)
    hx = (255,)
    lx = tuple(mask_of(q for q in pts if q >> i & 1) for i in range(3))
    faces = [mask_of(q for q in pts if q >> i & 1 == v) for i in range(3) for v in (0, 1)]
    sp, hz = _Span(), []
    for z in faces:
        if sp.add(z, 0):
            hz.append(z)
    reps = (1 << 0 | 1 << 1, 1 << 4 | 1 << 6, 1 << 3 | 1 << 7)  # edges along x, y, z
    layers = (((0, 3), (1, 5), (2, 6), (4, 7)), ((0, 5), (1, 7), (2, 3), (4, 6)), ((0, 6), (1, 3), (2, 7), (4, 5)))
    even = mask_of(q for q in pts if bin(q).count("1") % 2 == 0)
    return BlockSpec("cube", 8, hx, tuple(hz), lx, reps, 255 ^ even, 0b10111, layers, post_z=tuple(hz))
