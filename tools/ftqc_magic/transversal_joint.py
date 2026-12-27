"""Joint sampling of a transversal-T source and the merge that consumes its patch, with exact T evaluation.

The source circuit (`transversal_delivery`) ends with one noiseless round of patch checks. Merged onward, the patch meets the first
checks of the next stage instead. If that stage is a Clifford circuit whose model starts from a perfect patch, the joint label of a fault is
found without building one circuit: a source fault flips its own visible detectors, its closing-round detectors land on the next
stage's first comparison of the same patch check, and its logical flips (e, f) add to those of the next stage. This holds when both stages
use the same patch checks and the next stage's logical operators are the ones the source's output is defined on.

Two-stage sampling (exact, IT1 Theorem 4 as corrected): every mechanism that touches a T-layer qubit or a detector that a Z pattern on the T
layer can flip is drawn in stage 1; the acceptance weight depends on those alone; the full label is handed on, XORed with the
label of stage 2 and with the decoder's frame, and only then is the logical class evaluated. Handing on (accept, class) is not exact.

`SourcePort`    draws source labels that pass the block post-selection, and scores final labels
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Mapping, Sequence

import numpy as np

from .transversal_delivery import BlockSpec, DeliveryEngine, Params, stim_sampler, supp
from .transversal_source import SourceCircuitError


@dataclass
class SourceBatch:
    attempts: int
    block_kept: int
    kept: int
    cost: int  # live qubit-ticks of all attempts, with early stops
    rows: np.ndarray  # labels (bool) of the kept attempts
    gap: np.ndarray  # smaller pre-merge gap of the two patch graphs


class SourcePort:
    """One transversal-T source with one output, whose patch is handed to a next stage."""

    def __init__(self, spec: BlockSpec, params: Params, p: float = 1e-3, *, idle_ratio: float = 1.0) -> None:
        if len(spec.lx) != 1:
            raise SourceCircuitError("one output only")
        if not params.latency:
            raise SourceCircuitError("the pre-merge decision needs at least one latency round")
        self.eng = e = DeliveryEngine(spec, params, p, idle_ratio=idle_ratio)
        self.n, self.nd = e.tab.n, e.tab.nd
        self.R = params.rounds
        kinds = e.full.det_kind
        self.visible = [j for j, kd in enumerate(kinds) if kd[0] != "post" and kd[4] < self.R]
        self.closing = [j for j, kd in enumerate(kinds) if kd[0] != "post" and kd[4] == self.R]
        self.kinds = kinds
        cut = max(e.full.det_tick[j] for j in e.post)
        self.stage1_ends = cut

    def sample(self, shots: int, seed: int, min_gap: float = 0.0) -> SourceBatch:
        """Draw attempts; keep those that pass the block rule (soft detectors with their exact weight) and the pre-merge gap."""
        e, n, nd = self.eng, self.n, self.nd
        raw = stim_sampler(e.dem, seed).sample(shots)[0]
        cost = int(e.abort_cost(raw[:, n:n + nd]).sum())
        rows = raw[e.survivors(raw)]
        u = np.random.default_rng([seed, 41]).random(len(rows))
        ok = u < self.acceptance(rows)
        rows = rows[ok]
        vis = np.zeros((len(rows), len(e.vis.det_kind)), dtype=np.uint8)
        a, b = zip(*e.vis_cols)
        vis[:, list(a)] = rows[:, n:n + nd][:, list(b)]
        gap = e.vis_matcher.gap(vis).min(axis=1) if len(rows) else np.zeros(0)
        k = gap >= min_gap
        return SourceBatch(shots, len(rows), int(k.sum()), cost, rows[k], gap[k])

    def acceptance(self, rows: np.ndarray) -> np.ndarray:
        """Exact probability that every post-selected detector is even, given the label (rigid bits are zero)."""
        n = self.n
        soft = rows[:, [n + j for j in self.eng.soft]]
        acc = (~soft.any(axis=1)).astype(float)
        for i in np.flatnonzero(rows[:, :n].any(axis=1)):
            acc[i] = float(self.eng.comp.evaluate_label(self._label(rows[i], 0, 0)).acceptance)
        return acc

    def _label(self, row: np.ndarray, e: int, f: int) -> int:
        n, nd = self.n, self.nd
        keep = list(range(n)) + [n + j for j in self.eng.soft]
        return sum(1 << j for j in keep if row[j]) | int(e) << (n + nd) | int(f) << (n + nd + 1)

    def residual(self, row: np.ndarray, e: int, f: int) -> float:
        """Infidelity of the receiver's residual given acceptance: 0, 1/2 or 1. e, f: flips of Zbar and Xbar of the WHOLE route, source label, next
        stage and decoder frame XORed. Given the label and the sector the state is pure, so any value above 0 means a wrong state with certainty.
        With a T part the flips alone say nothing: e = 1 can leave the ideal state (X S |T> = |T> up to phase) and e = 0 a wrong one."""
        if not row[:self.n].any():
            return 0.5 if e else float(f)
        r = self.eng.comp.evaluate_label(self._label(row, e, f))
        if not r.acceptance:
            raise SourceCircuitError("label is never accepted")
        q = float(r.infidelity)
        if q not in (0.0, 0.5, 1.0):
            raise AssertionError("a pure residual of one output has infidelity 0, 1/2 or 1")
        return q

    def flips(self, rows: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return rows[:, self.n + self.nd], rows[:, self.n + self.nd + 1]

    def detectors(self, rows: np.ndarray, columns: Mapping[int, int], width: int) -> np.ndarray:
        """Source labels as flips of the joint detector list. columns: source detector index -> joint column."""
        out = np.zeros((len(rows), width), dtype=bool)
        src = list(columns)
        out[:, [columns[j] for j in src]] = rows[:, [self.n + j for j in src]]
        return out

    def mechanisms(self, columns: Mapping[int, int], z_bit: int | None, x_bit: int | None) -> list[tuple[float, tuple[int, ...], int]]:
        """The decoder's error model of the source in joint columns: mechanisms that no post-selected detector and no T qubit sees.
        z_bit, x_bit: observable bits that a Zbar (Xbar) flip toggles, None if the output is discarded."""
        n, nd = self.n, self.nd
        bad = (1 << n) - 1 | sum(1 << (n + j) for j in self.eng.post)
        out = []
        for lab, q in self.eng.rates.items():
            if lab & bad:
                continue
            ds = tuple(sorted(columns[b - n] for b in supp(lab & (1 << (n + nd)) - 1)))
            ob = 0
            if lab >> (n + nd) & 1 and z_bit is not None:
                ob ^= 1 << z_bit
            if lab >> (n + nd + 1) & 1 and x_bit is not None:
                ob ^= 1 << x_bit
            if ds or ob:
                out.append((q, ds, ob))
        return out


def port_columns(port: SourcePort, first_comparison: Callable[[str, int, int], int], start: int) -> dict[int, int]:
    """Joint columns of a source's patch detectors: visible ones get new columns from `start`, closing ones the next stage's first
    comparison of the same check, `first_comparison(type, row, column)`."""
    col = {j: start + i for i, j in enumerate(port.visible)}
    for j in port.closing:
        typ, _, a, b, _ = port.kinds[j]
        col[j] = first_comparison(typ, a, b)
    if len(set(col.values())) != len(col):
        raise SourceCircuitError("two source detectors share a joint column")
    return col


def realize(port: SourcePort, rows: np.ndarray, e: Sequence[int], f: Sequence[int]) -> tuple[np.ndarray, np.ndarray]:
    """(wrong with infidelity 1/2, wrong with infidelity 1) per shot; never both. Any fault = either. Without a T part these are a Zbar flip, and an
    Xbar flip alone."""
    e, f = np.asarray(e, dtype=bool), np.asarray(f, dtype=bool)
    half, full = e.copy(), f & ~e
    for i in np.flatnonzero(rows[:, :port.n].any(axis=1)):
        q = port.residual(rows[i], bool(e[i]), bool(f[i]))
        half[i], full[i] = q == 0.5, q == 1.0
    return half, full


__all__: list[Any] = ["SourceBatch", "SourcePort", "port_columns", "realize"]
