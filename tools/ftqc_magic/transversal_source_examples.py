"""Small explicit circuits for `transversal_source`: encoder, T layer, check rounds, delivery.

They exist for tests and as a pattern for real schedules. They are not fault tolerant by design
(no flags unless asked), because tests need malignant and coherent faults to occur.
"""

from __future__ import annotations

from typing import Any, Sequence

from .transversal_source import Detector, Output, SourceCircuit, Tick, op_qubits


class Builder:
    """Collects operations with named records and packs them into ticks (earliest possible)."""

    def __init__(self) -> None:
        self.ticks: list[tuple[list[tuple[Any, ...]], bool]] = []
        self.free: dict[int, int] = {}
        self.floor = 0
        self.rec_tick: dict[str, int] = {}
        self.dets: list[tuple[tuple[str, ...], bool, bool, str]] = []

    def barrier(self) -> None:
        self.floor = len(self.ticks)

    def add(self, *op: Any, noisy: bool = True) -> None:
        """Measurements take a record name last: ("M", q, "name"); CX_REC takes a name first."""
        qs = (op[1],) if op[0] in ("M", "MX") else op_qubits(op)
        t = max([self.floor] + [self.free.get(q, 0) for q in qs])
        if op[0] in ("CX_REC", "CZ_REC"):
            t = max(t, self.rec_tick[op[1]] + 1)
        while t < len(self.ticks) and self.ticks[t][1] != noisy:
            t += 1
        if t == len(self.ticks):
            self.ticks.append(([], noisy))
        self.ticks[t][0].append(op)
        for q in qs:
            self.free[q] = t + 1
        if op[0] in ("M", "MX"):
            self.rec_tick[op[2]] = t

    def detector(self, *names: str, postselect: bool = True, projective: bool = False, name: str = "") -> None:
        self.dets.append((names, postselect, projective, name))

    def build(self, num_qubits: int, outputs, name: str) -> SourceCircuit:
        index: dict[str, int] = {}
        for ops, _ in self.ticks:
            for op in ops:
                if op[0] in ("M", "MX"):
                    index[op[2]] = len(index)
        ticks = []
        for ops, noisy in self.ticks:
            out = []
            for op in ops:
                if op[0] in ("M", "MX"):
                    out.append(op[:2])
                elif op[0] in ("CX_REC", "CZ_REC"):
                    out.append((op[0], index[op[1]], op[2]))
                else:
                    out.append(op)
            ticks.append(Tick(tuple(out), noisy))
        dets = tuple(Detector(tuple(index[m] for m in ms), ps, 0, pj, nm) for ms, ps, pj, nm in self.dets)
        outs = tuple(Output(tuple(x), tuple(z), tuple(index[m] for m in xr), tuple(index[m] for m in zr))
                     for x, z, xr, zr in outputs)
        return SourceCircuit(num_qubits, tuple(ticks), dets, outs, name)


def _supp(mask: int) -> list[int]:
    return [i for i in range(mask.bit_length()) if mask >> i & 1]


def cube_code() -> dict[str, Any]:
    """[[8,3,2]] on the vertices of a cube. T on even and TDG on odd vertices gives logical CCZ."""
    coord = [sum(1 << v for v in range(8) if v >> i & 1) for i in range(3)]
    return {"name": "cube832", "n": 8, "hx": [255], "lx": coord, "lz": [0b11, 0b101, 0b10001],
            "hz": [0b00001111, 0b00110011, 0b01010101, 255],
            "t": [v for v in range(8) if v.bit_count() % 2 == 0],
            "tdg": [v for v in range(8) if v.bit_count() % 2], "phase": {(0, 1, 2): 4}}


def rm15_code() -> dict[str, Any]:
    """[[15,1,3]] punctured Reed-Muller. TDG on every qubit gives logical T."""
    hx = [sum(1 << (v - 1) for v in range(1, 16) if v >> i & 1) for i in range(4)]
    rows = hx + [(1 << 15) - 1]
    hz: list[int] = []
    span = {0}
    for a in range(15):
        for b in range(a + 1, 15):
            for c in range(b + 1, 15):
                for d in range(c + 1, 15):
                    w = 1 << a | 1 << b | 1 << c | 1 << d
                    if w not in span and all((w & r).bit_count() % 2 == 0 for r in rows):
                        hz.append(w)
                        span |= {s ^ w for s in span}
    return {"name": "rm15", "n": 15, "hx": hx, "lx": [(1 << 15) - 1], "lz": [0b111], "hz": hz,
            "t": [], "tdg": list(range(15)), "phase": {(0,): 1}}


def _encode_plus(b: Builder, code: dict[str, Any], noisy: bool = True) -> None:
    rows: list[int] = []
    for v in code["hx"] + code["lx"]:
        for r in rows:
            if v & (r & -r):
                v ^= r
        low = v & -v
        rows = [r ^ v if r & low else r for r in rows] + [v]
    piv = {(r & -r).bit_length() - 1: r for r in rows}
    for q in range(code["n"]):
        b.add("RX" if q in piv else "R", q, noisy=noisy)
    for p, r in piv.items():
        for q in _supp(r):
            if q != p:
                b.add("CX", p, q, noisy=noisy)


def _check(b: Builder, kind: str, mask: int, anc: int, rec: str, noisy: bool = True, flag: int | None = None) -> None:
    qs = _supp(mask)
    b.add("RX" if kind == "X" else "R", anc, noisy=noisy)
    if flag is not None:
        b.add("R" if kind == "X" else "RX", flag, noisy=noisy)
    for i, q in enumerate(qs):
        if flag is not None and i in (1, len(qs) - 1):
            b.add("CX", *((anc, flag) if kind == "X" else (flag, anc)), noisy=noisy)
        b.add("CX", *((anc, q) if kind == "X" else (q, anc)), noisy=noisy)
    b.add("MX" if kind == "X" else "M", anc, rec, noisy=noisy)
    if flag is not None:
        b.add("M" if kind == "X" else "MX", flag, rec + "f", noisy=noisy)
        b.detector(rec + "f", name=rec + "f")


def _data_outputs(code: dict[str, Any]):
    return [([(q, "X") for q in _supp(x)], [(q, "Z") for q in _supp(z)], (), ())
            for x, z in zip(code["lx"], code["lz"])]


def _t_layer(b: Builder, code: dict[str, Any], swap: bool = False) -> None:
    b.barrier()
    for q in code["t"]:
        b.add("TDG" if swap else "T", q)
    for q in code["tdg"]:
        b.add("T" if swap else "TDG", q)
    b.barrier()


def css_source(code: dict[str, Any], rounds: int, *, flagged: bool = False, clifford_fix: bool = False,
               sector_final: bool = False, measured_prep: str = "") -> tuple[SourceCircuit, dict]:
    """Encoder, T layer, `rounds` noisy rounds of all checks, one ideal round. Returns the circuit
    and the phase polynomial of the output (monomial -> exponent of omega_8).

    clifford_fix: use the inverse T layer followed by a noisy S layer (rm15 only).
    sector_final: the ideal round is recorded instead of post-selected.
    measured_prep: "feedforward" or "projective" prepares by measuring Z checks (cube only)."""
    n = code["n"]
    a, fl = n, n + 1
    b = Builder()
    if measured_prep:
        for q in range(n):
            b.add("RX", q)
        indep = code["hz"][:3] + [255]
        for j, h in enumerate(indep):
            _check(b, "Z", h, a, f"p{j}")
            if measured_prep == "projective":
                b.detector(f"p{j}", projective=True, name=f"p{j}")
        if measured_prep == "feedforward":
            for j, m in enumerate(_dual_x(indep, n)):
                for q in _supp(m):
                    b.add("CX_REC", f"p{j}", q)
    else:
        _encode_plus(b, code)
    _t_layer(b, code, swap=clifford_fix)
    phase = dict(code["phase"])
    if clifford_fix:
        if code["name"] != "rm15":
            raise ValueError("clifford_fix is defined for rm15")
        for q in range(n):
            b.add("S", q)
        phase = {(0,): 5}  # T^15 S^15 on |1_L>: omega^7 * i^7
    for r in range(rounds):
        for j, h in enumerate(code["hx"]):
            _check(b, "X", h, a, f"x{r}_{j}", flag=fl if flagged else None)
            b.detector(f"x{r}_{j}")
        for j, h in enumerate(code["hz"]):
            _check(b, "Z", h, a if flagged else fl, f"z{r}_{j}")
            b.detector(f"z{r}_{j}")
    b.barrier()
    for kind, rows in (("X", code["hx"]), ("Z", code["hz"])):
        for j, h in enumerate(rows):
            _check(b, kind, h, a, f"i{kind}{j}", noisy=False)
            b.detector(f"i{kind}{j}", postselect=not sector_final)
    tag = "".join([f"_r{rounds}", "_flag" * flagged, "_sfix" * clifford_fix, "_sector" * sector_final,
                   "_" * bool(measured_prep) + measured_prep])
    return b.build(n + 2, _data_outputs(code), code["name"] + tag), phase


def _dual_x(rows: Sequence[int], n: int) -> list[int]:
    """X patterns m_j with rows[i].m_j = delta_ij (brute force, small n)."""
    out = []
    for j in range(len(rows)):
        out.append(next(m for m in sorted(range(1 << n), key=lambda v: (v.bit_count(), v))
                        if all((m & h).bit_count() % 2 == (i == j) for i, h in enumerate(rows))))
    return out


def cube_delivery() -> tuple[SourceCircuit, dict]:
    """[[8,3,2]] source, one check round, then its three outputs moved to bare qubits: CX from each
    Zbar onto a fresh target, transversal MX of the block (random outcomes), Z feed-forward."""
    code = cube_code()
    b = Builder()
    _encode_plus(b, code)
    _t_layer(b, code)
    _check(b, "X", 255, 8, "x0")
    b.detector("x0")
    for i, z in enumerate(code["lz"]):
        b.add("R", 8 + i)
        for q in _supp(z):
            b.add("CX", q, 8 + i)
    for q in range(8):
        b.add("MX", q, f"d{q}")
    b.detector(*[f"d{q}" for q in range(8)])
    for i, x in enumerate(code["lx"]):
        for q in _supp(x):
            b.add("CZ_REC", f"d{q}", 8 + i)
    outs = [([(8 + i, "X")], [(8 + i, "Z")], (), ()) for i in range(3)]
    return b.build(11, outs, "cube832_delivery"), dict(code["phase"])


def standard_cases() -> dict[str, tuple[SourceCircuit, dict]]:
    cube, rm = cube_code(), rm15_code()
    out = [css_source(cube, 1), css_source(cube, 2), css_source(cube, 1, flagged=True),
           css_source(cube, 1, sector_final=True), css_source(cube, 1, measured_prep="feedforward"),
           css_source(cube, 1, measured_prep="projective"), cube_delivery(),
           css_source(rm, 1), css_source(rm, 2), css_source(rm, 1, clifford_fix=True)]
    return {c.name: (c, ph) for c, ph in out}
