"""Class gap of one logical observable for a merge into a qLDPC block: relay belief propagation plus matching.

A merge of a surface patch into a high-rate block has two kinds of checks. Patch checks and the vertex checks of the merge form a graph
(the seam graph: every mechanism on them alone fires at most two); the block's own checks do not. `MergeDecoder` lets relay belief
propagation propose whole corrections, keeps the part of each outside the seam graph, and re-solves the seam graph by minimum-weight
matching once for each value of observable bit 0. This works because the observable can be rewritten to live on boundary edges only; edges that
would close an odd loop are handed back to the relay stage. The class cost is the least over all proposals.

Each class cost is the cost of an explicit valid correction, so it bounds the class minimum from above; the gap is a difference of two
upper bounds and is NOT a bound. Compare it with an exact solver before relying on it (IT1 did so with an integer program).

There is no fallback: where relay finds no valid correction the gap is -1 and the prediction is 0. Reject such a shot, and decode
observables that must survive a rejection (other logical qubits of the block) with a decoder that always answers. In IT1 27 of 2,000,000
shots had no correction, and all 27 mispredicted a sibling.

Give `window` (the detectors known at the decision) to get a gap that uses only data available then. Repeated detectors, which
two routes to the same check produce, are removed: they made relay belief propagation fail about twice as often in IT1.

Needs numpy and pymatching, and a C++17 compiler for merge_relay.cpp. Matching weights and messages are floats: no receipt depends on them.
"""

from __future__ import annotations

import hashlib
import heapq
import os
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

SOURCE = Path(__file__).resolve().parent / "merge_relay.cpp"


def relay_binary(directory: str | os.PathLike | None = None) -> Path:
    """Compile merge_relay.cpp once per source version (default directory: the system temporary directory)."""
    h = hashlib.sha256(SOURCE.read_bytes()).hexdigest()[:12]
    base = Path(directory or os.environ.get("FTQC_MAGIC_BIN", tempfile.gettempdir()))
    out = base / f"merge_relay_{os.uname().sysname}_{os.uname().machine}_{h}"
    if not out.exists():
        cxx = shutil.which("g++") or shutil.which("clang++")
        if cxx is None:
            raise RuntimeError("merge_relay.cpp needs a C++17 compiler")
        base.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=base, delete=False) as f:
            tmp = f.name
        subprocess.run([cxx, "-O3", "-ffp-contract=off", "-std=c++17", str(SOURCE), "-o", tmp], check=True)
        os.replace(tmp, out)
    return out


def mechanisms_of(circuit: Any) -> list[tuple[float, tuple[int, ...], int]]:
    """(probability, detectors, observable mask) of every mechanism of a stim circuit."""
    out = []
    for ins in circuit.detector_error_model(decompose_errors=False).flattened():
        if ins.type == "error":
            ts = ins.targets_copy()
            ob = 0
            for t in ts:
                if t.is_logical_observable_id():
                    ob ^= 1 << t.val
            out.append((ins.args_copy()[0], tuple(t.val for t in ts if t.is_relative_detector_id()), ob))
    return out


class MergeDecoder:
    """mechanisms: (probability, detectors, observable mask). keep: the detectors of one CSS sector. seam: those on the seam graph."""

    def __init__(self, mechanisms: Iterable[tuple[float, Sequence[int], int]], keep: Sequence[int], seam: Iterable[int],
                 window: Iterable[int] | None = None, dedupe: bool = True) -> None:
        seam = set(seam)
        kinds = [d in seam for d in keep]
        vis = set(keep) if window is None else set(window)
        new = {d: i for i, d in enumerate(x for x in keep if x in vis)}
        self.cols = np.array([d for d in keep if d in vis], dtype=int)
        self.kinds = [k for d, k in zip(keep, kinds) if d in vis]
        ks = set(keep)
        acc = defaultdict(float)
        for p, dets, ob in mechanisms:
            ds = [d for d in dets if d in ks]
            if not ds and ob:
                raise ValueError("observable flip outside the sector")
            s = tuple(sorted(new[d] for d in ds if d in new))
            if s:
                acc[s, ob] = acc[s, ob] + p - 2 * acc[s, ob] * p
        # a detector that fires in exactly the same mechanisms as another carries no information: keep the first
        rows = defaultdict(list)
        for j, (s, _) in enumerate(acc):
            for d in s:
                rows[d].append(j)
        seen, dup = {}, set()
        for d in sorted(rows):
            if seen.setdefault(tuple(rows[d]), d) != d:
                dup.add(d)
        self.duplicates = len(dup)
        if dup and dedupe:
            order = [i for i in range(len(self.cols)) if i not in dup]
            re = {i: j for j, i in enumerate(order)}
            acc = {(tuple(re[d] for d in s if d in re), o): v for (s, o), v in acc.items()}
            self.cols, self.kinds = self.cols[order], [self.kinds[i] for i in order]
        items = sorted(acc.items())
        self.det = [k[0] for k, _ in items]
        self.obs = np.array([k[1] for k, _ in items], dtype=object)
        self.p = np.array([v for _, v in items])
        self.llr = np.log((1 - self.p) / self.p)
        self.nc, self.nv = len(self.cols), len(items)
        self._seam()

    def _seam(self) -> None:
        ok = self.kinds
        nodes = [i for i in range(self.nc) if ok[i]]
        self.node = {d: i for i, d in enumerate(nodes)}
        n = len(nodes)
        free = np.array([len(s) <= 2 and all(ok[d] for d in s) for s in self.det])
        adj = defaultdict(list)
        for v in np.nonzero(free)[0]:
            if len(self.det[v]) == 2:
                a, b = (self.node[d] for d in self.det[v])
                adj[a].append((b, int(v)))
                adj[b].append((a, int(v)))
        # potential: rewrite the observable so that only boundary edges carry it. Tree edges are taken in order of weight,
        # and an edge that closes an odd loop is handed back to the relay stage.
        pot, comp = [None] * n, [None] * n
        for r in range(n):
            if pot[r] is not None:
                continue
            h = [(0.0, r, 0)]
            while h:
                w, a, q = heapq.heappop(h)
                if pot[a] is not None:
                    continue
                pot[a], comp[a] = q, r
                for b, v in adj[a]:
                    if pot[b] is None:
                        heapq.heappush(h, (max(w, self.llr[v]), b, q ^ (int(self.obs[v]) & 1)))
        self.odd_loops = 0
        for v in np.nonzero(free)[0]:
            if len(self.det[v]) == 2:
                a, b = (self.node[d] for d in self.det[v])
                if pot[a] ^ pot[b] != (int(self.obs[v]) & 1):
                    free[v] = False
                    self.odd_loops += 1
        self.free, self.pot, self.n_node = free, np.array(pot, dtype=np.uint8), n
        self.n_comp = len(set(comp))
        edges = {}
        for v in np.nonzero(free)[0]:
            s = [self.node[d] for d in self.det[v]]
            if len(s) == 2:
                key = (min(s), max(s))
            else:
                key = (s[0], n + 1 if (int(self.obs[v]) & 1) ^ pot[s[0]] else n)     # n: plain boundary, n+1: observable node
            if key not in edges or self.llr[v] < self.llr[edges[key]]:
                edges[key] = int(v)
        self.edges = edges
        self.closed_class = any(b == n + 1 for _, b in edges)
        self.nodes = np.array(nodes, dtype=int)
        self._matcher()

    def _matcher(self) -> None:
        import pymatching
        m = pymatching.Matching()
        for (a, b), v in self.edges.items():
            m.add_edge(a, b, weight=float(self.llr[v]), fault_ids=set())
        m.set_boundary_nodes({self.n_node})
        self.match = m

    def __getstate__(self):
        return {k: v for k, v in self.__dict__.items() if k != "match"}

    def __setstate__(self, d):
        self.__dict__.update(d)
        self._matcher()

    def write(self, path):
        with open(path, "w") as f:
            f.write(f"{self.nc} {self.nv}\n")
            for s, l, fr in zip(self.det, self.llr, self.free):
                f.write(f"{float(l)!r} {int(fr)} {len(s)} {' '.join(map(str, s))}\n")

    def relay(self, syn, legs, stop):
        """syn: bool array (shots, all circuit detectors). Returns per shot (legs run, [(leg, times, mechanism list)])."""
        sub = syn[:, self.cols]
        with tempfile.TemporaryDirectory() as td:
            self.write(Path(td) / "m.txt")
            r = subprocess.run([str(relay_binary()), str(Path(td) / "m.txt"), str(legs), str(stop)], check=True, text=True, capture_output=True,
                               input="".join(" ".join(map(str, np.nonzero(row)[0])) + "\n" for row in sub))
        out, L, i = [], r.stdout.split("\n"), 0
        for _ in range(len(sub)):
            _, lg, k = L[i].split()
            i += 1
            rows = []
            for _ in range(int(k)):
                x = list(map(int, L[i].split()))
                rows.append((x[0], x[1], x[2:]))
                i += 1
            out.append((int(lg), rows))
        return out

    def classes(self, syn, sols):
        """Class costs by matching. Returns arrays: cost0, cost1 (inf if none), first (observable of the earliest relay solution, -1 if
        none), raw0, raw1 (class costs without matching)."""
        sub = syn[:, self.cols]
        n = self.n_node
        N = len(sub)
        c = np.full((N, 2), np.inf)
        raw = np.full((N, 2), np.inf)
        first = np.full(N, -1)
        who, S, base, par = [], [], [], []
        for i, (_, rows) in enumerate(sols):
            if rows:
                e = min(rows)[2]
                first[i] = sum(int(self.obs[v]) & 1 for v in e) & 1
            for _, _, e in rows:
                k = sum(int(self.obs[v]) & 1 for v in e) & 1
                raw[i, k] = min(raw[i, k], sum(self.llr[v] for v in e))
                s = sub[i].astype(np.uint8).copy()
                w, o = 0.0, 0
                for v in e:
                    if not self.free[v]:
                        w += self.llr[v]
                        o ^= int(self.obs[v]) & 1
                        for d in self.det[v]:
                            s[d] ^= 1
                sn = s[self.nodes]
                if s.sum() != sn.sum():
                    raise AssertionError("relay correction leaves a syndrome outside the seam graph")
                who.append(i)
                S.append(sn)
                base.append(w)
                par.append(o ^ (int((sn & self.pot).sum()) & 1))
        if who:
            S = np.array(S, dtype=np.uint8)
            Z = np.zeros((len(S), n + 1 + self.closed_class), dtype=np.uint8)
            Z[:, :n] = S
            for b in (0, 1) if self.closed_class else (0,):          # without observable edges only one class exists
                Z[:, n + 1:] = b
                _, w = self.match.decode_batch(Z, return_weights=True)
                for i, wb, wm, o in zip(who, base, w, par):
                    k = o ^ b
                    if wb + wm < c[i, k]:
                        c[i, k] = wb + wm
        return c, first, raw


    def predict(self, cost, sols):
        """Predicted observables (bit mask). Bit 0 is the cheaper class; the other bits come from the earliest relay correction."""
        pred = np.zeros(len(sols), dtype=np.int64)
        for i, (_, rows) in enumerate(sols):
            if rows:
                for v in min(rows)[2]:
                    pred[i] ^= int(self.obs[v])
        b0 = np.where(np.isfinite(cost).any(axis=1), np.argmin(cost, axis=1), pred & 1)
        return (pred & ~1) | b0

    def decode(self, syn: np.ndarray, legs: int = 1200, stop: int = 1) -> tuple[np.ndarray, np.ndarray]:
        """(predicted observable masks, class gap in nats). Gap -1: no correction found, or only one class; never keep such a shot."""
        sols = self.relay(syn, legs, stop)
        cost, _, _ = self.classes(syn, sols)
        ok = np.isfinite(cost).all(axis=1)
        c = np.where(ok[:, None], cost, 0)
        return self.predict(cost, sols), np.where(ok, np.abs(c[:, 1] - c[:, 0]), -1)
