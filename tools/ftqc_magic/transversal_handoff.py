"""A delivered transversal-T state at the moment its patch is merged onward.

`transversal_delivery` scores a patch with one noiseless round of checks right after the protocol. A patch that is
consumed by a further merge never gets that round. This module appends an explicit next stage to the delivery
circuit and scores the state after it, so that the error of the live patch is defined by a circuit:

  "memory"  `rounds` more noisy rounds of the patch, then the noiseless round;
  "merge"   the patch's logical Z (row 0) is merged for `rounds` rounds with a second patch in |+>, and the first
            patch is then read in X. The state ends in the second patch. The second patch is noiseless, so that the
            stage has only the faults of the incoming patch and of the seam. It stands in for a strong receiver.

Each onward round takes 6 + `pad` ticks; the patch idles, with noise, in the padding. The accept decision uses the data
before the `latency` rounds, exactly as in `transversal_delivery`, and never sees the onward stage.

`HandoffEngine.run` draws the faults before and after the cut separately and scores three configurations
of the same shot: both sets, the first alone, the second alone. The difference is what adding errors misses.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Callable

import numpy as np

from .transversal_delivery import (ROUND, BlockSpec, Delivery, DeliveryEngine, FaultTable, Params, PatchMatcher,
                                   build_delivery, fault_table, merged_rates, patch_checks, stim_sampler, supp)
from .transversal_source import Detector, Output, SourceCircuit, SourceCircuitError, Tick, compile_source


@dataclass(frozen=True)
class Onward:
    kind: str = "memory"  # "memory" or "merge"
    rounds: int = 5
    pad: int = 6  # idle ticks after each six-tick round


def build_handoff(spec: BlockSpec, params: Params, onward: Onward) -> tuple[Delivery, int]:
    """(circuit with the onward stage, first tick of that stage). One output only."""
    if onward.kind not in ("memory", "merge") or onward.rounds < 1 or onward.pad < 0:
        raise SourceCircuitError("bad onward stage")
    if len(spec.lx) != 1:
        raise SourceCircuitError("one output only")
    if params.wait + params.latency < 1:
        raise SourceCircuitError("the patch needs one round of its own after the first merge")
    longer = replace(params, latency=params.latency + onward.rounds)
    if onward.kind == "memory":
        return _memory(build_delivery(spec, longer), onward)
    return _merge(build_delivery(spec, params), longer, onward)


def _memory(dl: Delivery, onward: Onward) -> tuple[Delivery, int]:
    cut = dl.ticks - ROUND * onward.rounds
    ideal = [t for t in dl.circuit.ticks if not t.noisy]
    noisy = [t for t in dl.circuit.ticks if t.noisy]
    if len(noisy) != dl.ticks:
        raise SourceCircuitError("software gates in the noisy part are not supported")
    src: list[int | None] = list(range(cut))
    for r in range(onward.rounds):
        src += [cut + ROUND * r + s for s in range(ROUND)] + [None] * onward.pad
    new = {t: i for i, t in enumerate(src) if t is not None}
    data = dl.params.d ** 2
    ticks = tuple(noisy[t] if t is not None else Tick((), True) for t in src) + tuple(ideal)
    live = lambda v, idle: [v[t] if t is not None else idle for t in src]
    return replace(dl, circuit=replace(dl.circuit, ticks=ticks, name=dl.circuit.name + "_memory"),
                   det_tick=[new[t] for t in dl.det_tick], live_block=live(dl.live_block, 0),
                   live_patch=live(dl.live_patch, data), ticks=len(src),
                   stage=dl.stage[:cut] + ["onward"] * (len(src) - cut)), cut


def _merge(dl: Delivery, longer: Params, onward: Onward) -> tuple[Delivery, int]:
    d, R, M, cut = dl.params.d, dl.params.rounds, onward.rounds, dl.ticks
    circ = dl.circuit
    ticks = [t for t in circ.ticks if t.noisy]
    if len(ticks) != cut:
        raise SourceCircuitError("software gates in the noisy part are not supported")
    nrec = sum(o[0] in ("M", "MX") for t in ticks for o in t.ops)
    names = dict(dl.qubit_names)
    ids = {v: k for k, v in names.items()}
    checks = patch_checks(d)
    shape = {(a, b): typ for typ, a, b, _ in checks}

    def q(key: Any) -> int:
        if key not in ids:
            ids[key] = len(ids)
            names[ids[key]] = key
        return ids[key]

    # last outcome of every check of the incoming patch, from the detectors that close on it
    last: dict[tuple[int, int], int] = {}
    keep = []
    for det, kd, t in zip(circ.detectors, dl.det_kind, dl.det_tick):
        if kd[0] != "post" and kd[4] == R:
            last[kd[2], kd[3]] = min(det.records)
        else:
            keep.append((det, kd, t))
    # joint lattice: global rows 0..2d-1, row g < d is row d-1-g of the incoming patch, else row g-d of the receiver
    cell = lambda g, c: ("p", 0, (d - 1 - g) * d + c) if g < d else ("rp", (g - d) * d + c)
    joint = []
    for i in range(2 * d + 1):
        for j in range(d + 1):
            typ = "X" if (i - d + j) % 2 else "Z"
            if i in (0, 2 * d) and (j in (0, d) or typ == "Z") or j in (0, d) and typ == "X":
                continue
            order = [(-1, -1), (-1, 0), (0, -1), (0, 0)] if typ == "X" else [(-1, -1), (0, -1), (-1, 0), (0, 0)]
            cor = [(s + 1, cell(i + a, j + b)) for s, (a, b) in enumerate(order) if 0 <= i + a < 2 * d and 0 <= j + b < d]
            # incoming check (a, b), seam check, or receiver check
            key = ("s", 0, d - i, j) if i < d else ("seam", j) if i == d else ("rs", i - d, j)
            joint.append((typ, key, cor))
    rec: dict[Any, int] = {}
    rec_tick: dict[int, int] = {}

    def measure(out: list, kind: str, key: Any, name: Any, t: int) -> None:
        nonlocal nrec
        out.append((kind, q(key)))
        rec[name] = nrec
        rec_tick[nrec] = t
        nrec += 1

    live = []
    for r in range(M):
        t0 = len(ticks)
        ops: list[list] = [[] for _ in range(ROUND)]
        if r == 0:
            ops[0] += [("RX", q(("rp", u))) for u in range(d * d)]
        for typ, key, cor in joint:
            ops[0].append(("RX" if typ == "X" else "R", q(key)))
            for s, u in cor:
                ops[s].append(("CX", q(key), q(u)) if typ == "X" else ("CX", q(u), q(key)))
            measure(ops[5], "MX" if typ == "X" else "M", key, (key, r), t0 + 5)
        ticks += [Tick(tuple(o), True) for o in ops] + [Tick((), True)] * onward.pad
        # charged qubits: the incoming patch, its checks and the seam, not the receiver
        own = sum(key[0] in ("s", "seam") for _, key, _ in joint)
        live += [d * d + own] * ROUND + [d * d] * onward.pad
    end: list = []
    for u in range(d * d):
        measure(end, "MX", ("p", 0, u), ("read", u), len(ticks))
    ticks.append(Tick(tuple(end), True))
    live.append(d * d)
    total = len(ticks)
    ideal: list[list] = [[] for _ in range(ROUND)]
    for typ, a, b, cor in checks:
        key = ("rs", a, b)
        ideal[0].append(("RX" if typ == "X" else "R", q(key)))
        for s, u in cor:
            ideal[s].append(("CX", q(key), q(("rp", u))) if typ == "X" else ("CX", q(("rp", u)), q(key)))
        measure(ideal[5], "MX" if typ == "X" else "M", key, (key, M), total - 1)
    ticks += [Tick(tuple(o), False) for o in ideal]

    def add(records: list[int], kd: tuple) -> None:
        keep.append((Detector(tuple(records), False, 0, False, "_".join(map(str, kd))), kd, max(rec_tick.get(x, 0) for x in records)))

    for typ, key, cor in joint:
        if key[0] == "s":
            tag = (typ, 0, key[2], key[3])
            seq = [last[key[2], key[3]]] + [rec[key, r] for r in range(M)]
            for r in range(M):
                add([seq[r], seq[r + 1]], (*tag, R + r))
            if typ == "X":
                add([seq[-1]] + [rec["read", u[2]] for _, u in cor], (*tag, R + M))
        elif key[0] == "seam":
            tag = (typ, 0, "seam", key[1])
            seq = [rec[key, r] for r in range(M)]
            if typ == "X":  # product of the two edge discs; the receiver's is +1
                add([last[0, key[1]], seq[0]], (*tag, R))
                add([seq[-1], rec[("rs", 0, key[1]), M]] + [rec["read", u[2]] for _, u in cor if u[0] == "p"], (*tag, R + M))
            for r in range(1, M):
                add([seq[r - 1], seq[r]], (*tag, R + r))
        else:
            tag = (typ, 0, "receiver", key[1:])
            seq = [rec[key, r] for r in range(M + 1)]
            if typ == "X":
                add([seq[0]], (*tag, R))
            for r in range(1, M + 1):
                add([seq[r - 1], seq[r]], (*tag, R + r))
    # Zbar on the far row of the receiver: only faults with one patch detector can then flip an output
    o = circ.outputs[0]
    out = Output(tuple((q(("rp", r * d)), "X") for r in range(d)), tuple((q(("rp", (d - 1) * d + c)), "Z") for c in range(d)),
                 o.x_records + tuple(rec["read", r * d] for r in range(d)),
                 o.z_records + tuple(rec[("seam", j), 0] for j in range(0, d + 1, 2) if (("seam", j), 0) in rec)
                 + tuple(rec[("rs", a, b), 0] for (a, b), typ in shape.items() if typ == "Z"))
    new = SourceCircuit(len(ids), tuple(ticks), tuple(x for x, _, _ in keep), (out,), circ.name + "_merge")
    return Delivery(new, dl.spec, longer, [k for _, k, _ in keep], [t for _, _, t in keep], dl.live_block + [0] * len(live),
                    dl.live_patch + live, total, dl.t_tick, dl.merge_start, dl.stage + ["onward"] * len(live), names), cut


def location_side(li: int, tab: FaultTable, dl: Delivery) -> str:
    """"receiver" (only qubits of the noiseless second patch), "patch" (only the incoming patch) or "block"
    (everything that touches the code block, its ancillas or a boundary check of the first merge)."""
    kinds = {dl.qubit_names[u][0] for u in tab.qubits[li]}
    if kinds <= {"rp", "rs"}:
        return "receiver"
    return "patch" if kinds <= {"p", "s", "seam", "rp", "rs"} else "block"


class HandoffEngine(DeliveryEngine):
    """`DeliveryEngine` for a circuit with an onward stage. Faults on the receiver alone are left out of the
    noise, of the fault table and of the decoder's model."""

    def __init__(self, spec: BlockSpec, params: Params, onward: Onward, p: float = 1e-3,
                 noisy: Callable[[int, FaultTable, Delivery], bool] | None = None) -> None:
        import stim
        self.full, self.cut = build_handoff(spec, params, onward)
        tab = fault_table(self.full.circuit)
        pick = [x for x, li in enumerate(tab.loc) if location_side(li, tab, self.full) != "receiver"]
        self.tab = tab = replace(tab, labels=[tab.labels[x] for x in pick], loc=[tab.loc[x] for x in pick],
                                 paulis=[tab.paulis[x] for x in pick])
        self.rates = merged_rates(tab, p)
        self.matcher = PatchMatcher(self.full, self.rates, tab)
        self.vis = build_delivery(spec, replace(params, latency=0))
        vt = fault_table(self.vis.circuit)
        self.vis_matcher = PatchMatcher(self.vis, merged_rates(vt, p), vt)
        where = {kd: j for j, kd in enumerate(self.full.det_kind)}
        seen = self.vis.params.rounds
        if not params.latency:
            raise SourceCircuitError("the decision needs at least one latency round")
        self.vis_cols = [(j, where[kd]) for j, kd in enumerate(self.vis.det_kind) if kd[0] != "post" and kd[4] < seen]
        self.width = tab.n + tab.nd + 2 * tab.k
        self.dems = {}
        for part in ("pre", "post"):
            sel = [x for x, li in enumerate(tab.loc) if (tab.ticks[li] < self.cut) == (part == "pre")
                   and (noisy is None or noisy(li, tab, self.full))]
            dem = stim.DetectorErrorModel()
            for lab, r in merged_rates(replace(tab, labels=[tab.labels[x] for x in sel], loc=[tab.loc[x] for x in sel]), p).items():
                dem.append("error", r, [stim.target_relative_detector_id(b) for b in supp(lab)])
            dem.append("detector", [], [stim.target_relative_detector_id(self.width - 1)])
            self.dems[part] = dem
        self.comp = compile_source(self.full.circuit)
        self.tq = [o[1] for o in self.full.circuit.flat_ops() if o[0] in ("T", "TDG")]
        names = {kd[1]: j for j, kd in enumerate(self.full.det_kind) if kd[0] == "post"}
        self.soft = {names[f"hx{h}"]: np.array([x >> u & 1 for u in range(spec.n)]) for h, x in enumerate(spec.hx)}
        self.lx = np.array([[x >> u & 1 for u in range(spec.n)] for x in spec.lx])
        self.post = [j for j, kd in enumerate(self.full.det_kind) if kd[0] == "post"]
        self.rigid = [j for j in self.post if j not in self.soft]
        self.post_tick = np.array([self.full.det_tick[j] for j in self.post])
        if self.post_tick.max() >= self.cut:
            raise SourceCircuitError("a post-selected detector lies after the cut")
        live = (np.array(self.full.live_block) + np.array(self.full.live_patch))
        live[self.cut:] = 0  # the onward stage is not charged to the source
        self.cum = np.concatenate([[0], np.cumsum(live)])

    def run(self, shots: int, seed: int) -> dict[str, Any]:
        """Per shot kept by the block post-selection: acc, gap, cost and the exact error of the same shot with all faults
        ("joint"), with those before the cut ("pre") and with those after it ("post"). parts["joint"]["closed"] is the gap
        from all data of both stages, parts["post"]["closed"] that of the onward stage fed a perfect patch."""
        n, nd = self.tab.n, self.tab.nd
        a = stim_sampler(self.dems["pre"], 2 * seed).sample(shots)[0]
        b = stim_sampler(self.dems["post"], 2 * seed + 1).sample(shots)[0]
        if (b[:, :n].any() or b[:, [n + j for j in self.post]].any()):
            raise AssertionError("a fault after the cut reaches the block")
        cost = self.abort_cost(a[:, n:n + nd])
        keep = self.survivors(a)
        a, b = a[keep], b[keep]
        r = {"joint": self.score(a ^ b), "pre": self.score(a, gaps=False), "post": self.score(b)}
        if not np.array_equal(r["joint"]["acc"], r["pre"]["acc"]):
            raise AssertionError("acceptance depends on faults after the cut")
        return {"shots": shots, "keep": keep, "cost": cost, "acc": r["joint"]["acc"], "gap": r["joint"]["gap"], "parts": r}
