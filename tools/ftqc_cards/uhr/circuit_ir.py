"""Canonical 3-zone ticked Clifford IR, full-Clifford backward sweep, SignedTableau,
forward DEM cross-checker, and 2k reference Choi interface.

Zero IEEE-754 float literals, zero `float()`/`complex()` calls, and zero `ast.Div`.
All noise probabilities are exact `fractions.Fraction`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
import random
from typing import Any, Sequence

from ftqc_codes import gf2

PAULIS1 = ("X", "Y", "Z")
PAULIS2 = tuple((a, b) for a in "IXYZ" for b in "IXYZ" if (a, b) != ("I", "I"))
VALID_CLIFFORD_OPS = frozenset({"R", "RX", "H", "S", "SDG", "CX", "CZ", "M", "MX", "I"})
VALID_NOISE_OPS = frozenset({"XE", "ZE", "D1", "D2"})


class CircuitSpecError(ValueError):
    """Explicit refusal carrying a structured contract error tag."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code


def _frac_div(num: int | Fraction, den: int | Fraction) -> Fraction:
    a = Fraction(num)
    b = Fraction(den)
    if b == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def parse_exact_fraction(val: Any, label: str = "prob") -> Fraction:
    if isinstance(val, bool) or type(val).__name__ in ("float", "complex"):
        raise CircuitSpecError("FLOAT-FORBIDDEN", f"{label}: IEEE-754 float forbidden ({val!r})")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, str):
        return Fraction(val.strip())
    raise CircuitSpecError("INVALID-FRACTION", f"{label}: unsupported type {type(val).__name__}")


@dataclass(frozen=True)
class ContractSpec:
    """Competition physical contract specification (default: free/sd/p=1e-3/l=10)."""

    connectivity: str = "free"
    p: Fraction = Fraction(1, 1000)
    reaction_latency_ticks: int = 10
    idle_ratio: Fraction = Fraction(1, 1)

    def __post_init__(self) -> None:
        if self.connectivity not in ("free", "grid"):
            raise CircuitSpecError("INVALID-CONTRACT", f"Unknown connectivity {self.connectivity!r}")
        p_f = parse_exact_fraction(self.p, "contract.p")
        if not (Fraction(0) <= p_f <= Fraction(1)):
            raise CircuitSpecError("INVALID-CONTRACT", f"Noise probability out of [0,1]: {p_f}")
        object.__setattr__(self, "p", p_f)
        ir_f = parse_exact_fraction(self.idle_ratio, "contract.idle_ratio")
        if not (Fraction(0) <= ir_f <= Fraction(1)):
            raise CircuitSpecError("INVALID-CONTRACT", f"idle_ratio out of [0,1]: {ir_f}")
        object.__setattr__(self, "idle_ratio", ir_f)
        if type(self.reaction_latency_ticks) is not int or self.reaction_latency_ticks < 1:
            raise CircuitSpecError("INVALID-CONTRACT", "reaction_latency_ticks must be int >= 1")

    @property
    def p_idle(self) -> Fraction:
        return self.p * self.idle_ratio


@dataclass
class TickCircuit:
    """Three-zone ticked noiseless Clifford circuit + detector/observable metadata."""

    nq: int
    ticks: list[tuple[str, list[tuple[Any, ...]]]] = field(default_factory=list)
    detectors: list[list[int]] = field(default_factory=list)
    observables: list[list[int]] = field(default_factory=list)
    det_rounds: list[int] = field(default_factory=list)
    noiseless_qubits: frozenset[int] = frozenset()
    live_body_qubits: frozenset[int] | None = None
    postselect_detectors: list[int] = field(default_factory=list)
    grid_coords: dict[int, tuple[int, int]] | None = None
    meta: dict[str, Any] = field(default_factory=dict)

    def n_meas(self) -> int:
        tot = 0
        for _zone, ops in self.ticks:
            for op in ops:
                if op[0] in ("M", "MX"):
                    tot += len(op[1])
        return tot


def _validate_and_expand_tick_ops(
    zone: str,
    ops: Sequence[tuple[Any, ...]],
    nq: int,
    noiseless_qs: frozenset[int],
    body_live_qs: Sequence[int],
    p: Fraction,
    connectivity: str,
    grid_coords: dict[int, tuple[int, int]] | None,
    idle_ratio: Fraction = Fraction(1, 1),
) -> tuple[list[tuple[Any, ...]], set[int], int]:
    """Validate 1-op-per-qubit-per-tick and expand contract noise in BODY."""
    if zone not in ("ENCODE", "BODY", "READOUT"):
        raise CircuitSpecError("INVALID-ZONE", f"Unknown zone {zone!r}")

    used: set[int] = set()
    normalized_ops: list[tuple[Any, ...]] = []
    for raw in ops:
        if not isinstance(raw, (tuple, list)) or len(raw) != 2:
            raise CircuitSpecError("INVALID-OP", f"Malformed op {raw!r} in zone {zone}")
        kind = str(raw[0]).upper()
        if kind in VALID_NOISE_OPS:
            raise CircuitSpecError("ENTRANT-NOISE-FORBIDDEN", f"Entrant noise op {kind!r} forbidden")
        if kind not in VALID_CLIFFORD_OPS:
            raise CircuitSpecError("INVALID-OP", f"Unsupported gate {kind!r}")
        qs = list(raw[1])
        if any(type(q) is not int or not (0 <= q < nq) for q in qs):
            raise CircuitSpecError("QUBIT-OUT-OF-RANGE", f"Op {kind} references qubit outside [0,{nq})")
        if kind in ("CX", "CZ"):
            if len(qs) % 2 != 0:
                raise CircuitSpecError("INVALID-2Q-OP", f"{kind} requires even qubit count")
            for idx in range(0, len(qs), 2):
                a, b = qs[idx], qs[idx + 1]
                if a == b:
                    raise CircuitSpecError("SELF-LOOP-2Q", f"{kind} on same qubit {a}")
                # Grid adjacency binds noisy ZONE_BODY gates only, as in the competition
                # referee (`verifier/card_parser.py`); noiseless Choi ENCODE CXs are exempt.
                if connectivity == "grid" and zone == "BODY":
                    if grid_coords is None or a not in grid_coords or b not in grid_coords:
                        raise CircuitSpecError("MISSING-GRID-COORDS", f"Grid connectivity missing coords for {a},{b}")
                    xa, ya = grid_coords[a]
                    xb, yb = grid_coords[b]
                    if abs(xa - xb) + abs(ya - yb) != 1:
                        raise CircuitSpecError("NON-ADJACENT-GRID-2Q", f"{kind}({a},{b}) not Manhattan-1")
        for q in qs:
            if q in used:
                raise CircuitSpecError("TICK-COLLISION", f"Qubit {q} acted on twice in same tick ({zone})")
            if zone == "BODY" and q in noiseless_qs:
                raise CircuitSpecError("REF-QUBIT-BODY-TOUCH", f"Reference qubit {q} touched inside BODY")
            used.add(q)
        if qs:
            normalized_ops.append((kind, qs))

    if zone != "BODY" or p == 0:
        return normalized_ops, used, 0

    # Insert uniform contract Pauli noise + mandatory D1 on every untouched live qubit in BODY
    out: list[tuple[Any, ...]] = []
    pre_meas: list[tuple[Any, ...]] = []
    post_ops: list[tuple[Any, ...]] = []
    gates_1q: list[int] = []
    explicit_idles: list[int] = []

    for kind, qs in normalized_ops:
        if kind == "R":
            post_ops.append((kind, qs))
            post_ops.append(("XE", qs))
        elif kind == "RX":
            post_ops.append((kind, qs))
            post_ops.append(("ZE", qs))
        elif kind == "M":
            pre_meas.append(("XE", qs))
            post_ops.append((kind, qs))
        elif kind == "MX":
            pre_meas.append(("ZE", qs))
            post_ops.append((kind, qs))
        elif kind in ("H", "S", "SDG"):
            gates_1q.extend(qs)
            post_ops.append((kind, qs))
        elif kind in ("CX", "CZ"):
            post_ops.append((kind, qs))
            post_ops.append(("D2", qs))
        elif kind == "I":
            explicit_idles.extend(qs)

    idle_qs = [q for q in body_live_qs if (q not in used) or (q in explicit_idles)]
    out.extend(pre_meas)
    out.extend(post_ops)
    if gates_1q:
        out.append(("D1", gates_1q))
    if idle_qs:
        out.append(("D1_IDLE", idle_qs))

    # Materialize probability p (and p_idle = p * idle_ratio) onto noise ops
    p_idle = p * idle_ratio
    final_tick: list[tuple[Any, ...]] = []
    for item in out:
        if item[0] == "D1_IDLE":
            if p_idle > 0:
                final_tick.append(("D1", p_idle, item[1]))
        elif item[0] in VALID_NOISE_OPS:
            final_tick.append((item[0], p, item[1]))
        else:
            final_tick.append(item)
    return final_tick, used, len(idle_qs)


def compile_contract_circuit(
    tc: TickCircuit,
    contract: ContractSpec | None = None,
) -> tuple[list[tuple[Any, ...]], dict[str, Any]]:
    """Validate 3-zone structure, insert contract noise inside BODY, and compute metrics."""
    if contract is None:
        contract = ContractSpec()

    # Check zone ordering: ENCODE* -> BODY+ -> READOUT*
    zone_rank = {"ENCODE": 0, "BODY": 1, "READOUT": 2}
    prev_r = 0
    body_ticks = 0
    body_touched: set[int] = set()
    for z, ops in tc.ticks:
        if z not in zone_rank:
            raise CircuitSpecError("INVALID-ZONE", f"Invalid zone {z!r}")
        r = zone_rank[z]
        if r < prev_r:
            raise CircuitSpecError("ZONE-ORDER-ERROR", f"Zone {z} appeared after later zone")
        prev_r = r
        if z == "BODY":
            body_ticks += 1
            for _k, qs in ops:
                body_touched.update(qs)

    if body_ticks == 0:
        raise CircuitSpecError("EMPTY-BODY", "Circuit must contain at least one BODY tick")

    if tc.live_body_qubits is not None:
        live_set = set(tc.live_body_qubits) - set(tc.noiseless_qubits)
        if not body_touched.issubset(live_set):
            extra = sorted(body_touched - live_set)[:5]
            raise CircuitSpecError("BODY-QUBIT-UNDECLARED", f"BODY touches undeclared qubits {extra}")
    else:
        live_set = body_touched - set(tc.noiseless_qubits)
    body_live_sorted = sorted(live_set)

    flat: list[tuple[Any, ...]] = []
    total_idles = 0
    for z, ops in tc.ticks:
        expanded, _used, n_idles = _validate_and_expand_tick_ops(
            z,
            ops,
            tc.nq,
            tc.noiseless_qubits,
            body_live_sorted,
            contract.p,
            contract.connectivity,
            tc.grid_coords,
            idle_ratio=contract.idle_ratio,
        )
        flat.extend(expanded)
        total_idles += n_idles

    metrics = {
        "footprint_qubits": len(body_live_sorted),
        "duration_ticks": body_ticks,
        "total_qubits_with_refs": tc.nq,
        "num_ref_qubits": len(tc.noiseless_qubits),
        "num_measurements": tc.n_meas(),
        "num_detectors": len(tc.detectors),
        "num_observables": len(tc.observables),
        "body_idle_locations": total_idles,
    }
    return flat, metrics


def _meas_masks(dets: Sequence[Sequence[int]], obs: Sequence[Sequence[int]]) -> dict[int, int]:
    mm: dict[int, int] = {}
    for j, ms in enumerate(list(dets) + list(obs)):
        bit = 1 << j
        for m in ms:
            mm[m] = mm.get(m, 0) ^ bit
    return mm


def _n_meas(circ: Sequence[tuple[Any, ...]]) -> int:
    return sum(len(op[1]) for op in circ if op[0] in ("M", "MX"))


def _sens(xs: Sequence[int], zs: Sequence[int], q: int, pauli: str) -> int:
    if pauli == "I":
        return 0
    if pauli == "X":
        return zs[q]
    if pauli == "Z":
        return xs[q]
    return xs[q] ^ zs[q]


def backward_sweep(
    circ: Sequence[tuple[Any, ...]],
    nq: int,
    dets: Sequence[Sequence[int]],
    obs: Sequence[Sequence[int]],
) -> tuple[int, list[tuple[int, tuple[Any, ...], Fraction, int]]]:
    """One reverse Heisenberg pass over full-Clifford circuits.

    Supports R, RX, H, S, SDG, CX, CZ, M, MX, I and Pauli noise XE, ZE, D1, D2.
    Returns `(nondeterministic_bits, mechanisms)` in forward order.
    """
    mm = _meas_masks(dets, obs)
    xs = [0] * nq
    zs = [0] * nq
    m = _n_meas(circ)
    nondet = 0
    mechs: list[tuple[int, tuple[Any, ...], Fraction, int]] = []
    p3_den = 3
    p15_den = 15

    for loc in range(len(circ) - 1, -1, -1):
        op = circ[loc]
        k = op[0]
        if k == "M":
            for q in reversed(op[1]):
                m -= 1
                nondet |= xs[q]
                zs[q] ^= mm.get(m, 0)
        elif k == "MX":
            for q in reversed(op[1]):
                m -= 1
                nondet |= zs[q]
                xs[q] ^= mm.get(m, 0)
        elif k == "R":
            for q in op[1]:
                nondet |= xs[q]
                xs[q] = 0
                zs[q] = 0
        elif k == "RX":
            for q in op[1]:
                nondet |= zs[q]
                xs[q] = 0
                zs[q] = 0
        elif k == "H":
            for q in op[1]:
                xs[q], zs[q] = zs[q], xs[q]
        elif k in ("S", "SDG"):
            for q in op[1]:
                zs[q] ^= xs[q]
        elif k == "CX":
            t = op[1]
            for i in range(len(t) - 2, -1, -2):
                c, tg = t[i], t[i + 1]
                xs[tg] ^= xs[c]
                zs[c] ^= zs[tg]
        elif k == "CZ":
            t = op[1]
            for i in range(len(t) - 2, -1, -2):
                a, b = t[i], t[i + 1]
                zs[a] ^= xs[b]
                zs[b] ^= xs[a]
        elif k == "I":
            pass
        elif k == "XE":
            p = op[1]
            for q in op[2]:
                mechs.append((loc, (q, "X"), p, zs[q]))
        elif k == "ZE":
            p = op[1]
            for q in op[2]:
                mechs.append((loc, (q, "Z"), p, xs[q]))
        elif k == "D1":
            p = op[1]
            p_sub = _frac_div(p, p3_den)
            for q in op[2]:
                for p1 in PAULIS1:
                    mechs.append((loc, (q, p1), p_sub, _sens(xs, zs, q, p1)))
        elif k == "D2":
            p = op[1]
            p_sub = _frac_div(p, p15_den)
            t = op[2]
            for i in range(0, len(t), 2):
                a, b = t[i], t[i + 1]
                for pa, pb in PAULIS2:
                    mechs.append(
                        (
                            loc,
                            (a, b, pa, pb),
                            p_sub,
                            _sens(xs, zs, a, pa) ^ _sens(xs, zs, b, pb),
                        )
                    )
        else:
            raise CircuitSpecError("UNSUPPORTED-OP", f"Unsupported op {k!r}")

    for q in range(nq):
        nondet |= xs[q]
    mechs.reverse()
    return nondet, mechs


def forward_dem_crosscheck(
    circ: Sequence[tuple[Any, ...]],
    nq: int,
    dets: Sequence[Sequence[int]],
    obs: Sequence[Sequence[int]],
) -> list[tuple[int, tuple[Any, ...], Fraction, int]]:
    """Independent forward Pauli-frame propagator used solely as a verification oracle."""
    nm = _n_meas(circ)
    faults: list[tuple[int, tuple[Any, ...], Fraction, dict[int, str]]] = []
    for loc, op in enumerate(circ):
        k = op[0]
        if k in ("XE", "ZE"):
            p_ch = k[0]
            for q in op[2]:
                faults.append((loc, (q, p_ch), op[1], {q: p_ch}))
        elif k == "D1":
            p_sub = _frac_div(op[1], 3)
            for q in op[2]:
                for p1 in PAULIS1:
                    faults.append((loc, (q, p1), p_sub, {q: p1}))
        elif k == "D2":
            p_sub = _frac_div(op[1], 15)
            t = op[2]
            for i in range(0, len(t), 2):
                a, b = t[i], t[i + 1]
                for pa, pb in PAULIS2:
                    d: dict[int, str] = {}
                    if pa != "I":
                        d[a] = pa
                    if pb != "I":
                        d[b] = pb
                    faults.append((loc, (a, b, pa, pb), p_sub, d))

    all_m = list(dets) + list(obs)
    out: list[tuple[int, tuple[Any, ...], Fraction, int]] = []
    for loc, lab, p, pa_map in faults:
        x = [0] * nq
        z = [0] * nq
        for q, p1 in pa_map.items():
            x[q] = 1 if p1 in "XY" else 0
            z[q] = 1 if p1 in "ZY" else 0
        flips = [0] * nm
        m = sum(len(o[1]) for o in circ[: loc + 1] if o[0] in ("M", "MX"))
        for op in circ[loc + 1 :]:
            k = op[0]
            if k == "M":
                for q in op[1]:
                    flips[m] = x[q]
                    m += 1
            elif k == "MX":
                for q in op[1]:
                    flips[m] = z[q]
                    m += 1
            elif k in ("R", "RX"):
                for q in op[1]:
                    x[q] = 0
                    z[q] = 0
            elif k == "H":
                for q in op[1]:
                    x[q], z[q] = z[q], x[q]
            elif k in ("S", "SDG"):
                for q in op[1]:
                    z[q] ^= x[q]
            elif k == "CX":
                t = op[1]
                for i in range(0, len(t), 2):
                    c, tg = t[i], t[i + 1]
                    x[tg] ^= x[c]
                    z[c] ^= z[tg]
            elif k == "CZ":
                t = op[1]
                for i in range(0, len(t), 2):
                    a, b = t[i], t[i + 1]
                    z[a] ^= x[b]
                    z[b] ^= x[a]
        mask = 0
        for j, ms in enumerate(all_m):
            if sum(flips[i] for i in ms) & 1:
                mask |= 1 << j
        out.append((loc, lab, p, mask))
    return out


def merge_dem(
    mechs: Sequence[tuple[int, tuple[Any, ...], Fraction, int]],
) -> list[tuple[Fraction, int]]:
    """Merge fault mechanisms with identical `(syndrome, observable)` masks in exact Rationals.

    Only truly silent mechanisms (`mask == 0`, flipping neither detector nor observable) are dropped.
    """
    acc: dict[int, Fraction] = {}
    for _loc, _lab, p, mask in mechs:
        if mask == 0:
            continue
        q = acc.get(mask, Fraction(0))
        acc[mask] = q + p - 2 * q * p
    return sorted(((p, mk) for mk, p in acc.items() if p > 0), key=lambda t: t[1])


class SignedTableau:
    """Exact bitpacked i^phi * X^x * Z^z stabilizer generator tableau simulator.

    Verifies that every detector evaluates deterministically to `0` (`+1`) and every
    logical/Choi observable evaluates deterministically to `0` (`+1` eigenvalue) in the
    noiseless circuit, catching Bell `-1` sign errors and S vs SDG phase bugs missed by
    unsigned backward_sweep.
    """

    def __init__(self, nq: int, seed: int = 0) -> None:
        self.nq = nq
        self.xs = [0] * nq
        self.zs = [1 << q for q in range(nq)]
        self.signs = [0] * nq  # 0 => +1, 1 => -1
        self.rng = random.Random(seed)
        self.records: list[int] = []
        self._piv_cache: dict[int, tuple[int, int, int]] | None = None

    @staticmethod
    def _g(x1: int, z1: int, x2: int, z2: int) -> int:
        if x1 == 0 and z1 == 0:
            return 0
        if x1 == 1 and z1 == 1:
            return z2 - x2
        if x1 == 1 and z1 == 0:
            return z2 * (2 * x2 - 1)
        return x2 * (1 - 2 * z2)

    def _rowmult(self, target: int, src: int) -> None:
        xs_t, zs_t = self.xs[target], self.zs[target]
        xs_s, zs_s = self.xs[src], self.zs[src]
        shared = (xs_t | zs_t) & (xs_s | zs_s)
        acc = 2 * (self.signs[target] ^ self.signs[src])
        cur = shared
        while cur:
            lsb = cur & -cur
            q = lsb.bit_length() - 1
            acc += self._g((xs_s >> q) & 1, (zs_s >> q) & 1, (xs_t >> q) & 1, (zs_t >> q) & 1)
            cur ^= lsb
        mod4 = acc % 4
        if mod4 not in (0, 2):
            raise RuntimeError(f"Non-commuting stabilizer rowmult phase {mod4}")
        self.signs[target] = 1 if mod4 == 2 else 0
        self.xs[target] = xs_t ^ xs_s
        self.zs[target] = zs_t ^ zs_s

    def h(self, q: int) -> None:
        self._piv_cache = None
        bit = 1 << q
        for i in range(self.nq):
            a = (self.xs[i] >> q) & 1
            b = (self.zs[i] >> q) & 1
            if a & b:
                self.signs[i] ^= 1
            if a ^ b:
                self.xs[i] ^= bit
                self.zs[i] ^= bit

    def s(self, q: int, *, dagger: bool = False) -> None:
        self._piv_cache = None
        bit = 1 << q
        for i in range(self.nq):
            a = (self.xs[i] >> q) & 1
            b = (self.zs[i] >> q) & 1
            if a:
                self.signs[i] ^= (b ^ 1) if dagger else b
                self.zs[i] ^= bit

    def cx(self, c: int, t: int) -> None:
        self._piv_cache = None
        cbit = 1 << c
        tbit = 1 << t
        for i in range(self.nq):
            xc = (self.xs[i] >> c) & 1
            zc = (self.zs[i] >> c) & 1
            xt = (self.xs[i] >> t) & 1
            zt = (self.zs[i] >> t) & 1
            self.signs[i] ^= xc & zt & (xt ^ zc ^ 1)
            if xc:
                self.xs[i] ^= tbit
            if zt:
                self.zs[i] ^= cbit

    def cz(self, a: int, b: int) -> None:
        self._piv_cache = None
        abit = 1 << a
        bbit = 1 << b
        for i in range(self.nq):
            xa = (self.xs[i] >> a) & 1
            za = (self.zs[i] >> a) & 1
            xb = (self.xs[i] >> b) & 1
            zb = (self.zs[i] >> b) & 1
            self.signs[i] ^= xa & xb & (za ^ zb)
            if xa:
                self.zs[i] ^= bbit
            if xb:
                self.zs[i] ^= abit

    def measure_z(self, q: int) -> int:
        bit = 1 << q
        anticomm = [i for i in range(self.nq) if (self.xs[i] >> q) & 1]
        if anticomm:
            self._piv_cache = None
            p = anticomm[0]
            for i in anticomm[1:]:
                self._rowmult(i, p)
            self.xs[p] = 0
            self.zs[p] = bit
            outcome = self.rng.getrandbits(1)
            self.signs[p] = outcome
            return outcome

        comb = 0
        # Reuse cached GF(2) echelon over stabilizer generators when tableau X/Z support is unchanged
        piv_map = self._piv_cache
        if piv_map is None:
            piv_map = {}
            for i in range(self.nq):
                vx, vz, cm = self.xs[i], self.zs[i], 1 << i
                vec = vx | (vz << self.nq)
                while vec:
                    h = vec.bit_length() - 1
                    if h in piv_map:
                        px, pz, pcm = piv_map[h]
                        vx ^= px
                        vz ^= pz
                        cm ^= pcm
                        vec = vx | (vz << self.nq)
                    else:
                        piv_map[h] = (vx, vz, cm)
                        break
            self._piv_cache = piv_map
        rx, rz = 0, bit
        vec = rx | (rz << self.nq)
        while vec:
            h = vec.bit_length() - 1
            if h not in piv_map:
                raise RuntimeError("Z_q not in full stabilizer group")
            px, pz, pcm = piv_map[h]
            rx ^= px
            rz ^= pz
            comb ^= pcm
            vec = rx | (rz << self.nq)

        # Multiply chosen generators cleanly to read off exact +/- sign
        acc_x, acc_z, acc_s = 0, 0, 0
        for i in range(self.nq):
            if not ((comb >> i) & 1):
                continue
            sx, sz = self.xs[i], self.zs[i]
            shared = (acc_x | acc_z) & (sx | sz)
            phase = 2 * (acc_s ^ self.signs[i])
            cur = shared
            while cur:
                lsb = cur & -cur
                qb = lsb.bit_length() - 1
                phase += self._g((sx >> qb) & 1, (sz >> qb) & 1, (acc_x >> qb) & 1, (acc_z >> qb) & 1)
                cur ^= lsb
            acc_s = 1 if (phase % 4) == 2 else 0
            acc_x ^= sx
            acc_z ^= sz
        assert acc_x == 0 and acc_z == bit
        return acc_s

    def reset_z(self, q: int) -> None:
        m = self.measure_z(q)
        if m:
            bit = 1 << q
            for i in range(self.nq):
                if (self.zs[i] >> q) & 1:
                    self.signs[i] ^= 1

    def run(self, circ: Sequence[tuple[Any, ...]]) -> list[int]:
        for op in circ:
            k = op[0]
            if k in VALID_NOISE_OPS or k == "I":
                continue
            if k == "R":
                for q in op[1]:
                    self.reset_z(q)
            elif k == "RX":
                for q in op[1]:
                    self.reset_z(q)
                    self.h(q)
            elif k == "H":
                for q in op[1]:
                    self.h(q)
            elif k == "S":
                for q in op[1]:
                    self.s(q, dagger=False)
            elif k == "SDG":
                for q in op[1]:
                    self.s(q, dagger=True)
            elif k == "CX":
                t = op[1]
                for i in range(0, len(t), 2):
                    self.cx(t[i], t[i + 1])
            elif k == "CZ":
                t = op[1]
                for i in range(0, len(t), 2):
                    self.cz(t[i], t[i + 1])
            elif k == "M":
                for q in op[1]:
                    self.records.append(self.measure_z(q))
            elif k == "MX":
                for q in op[1]:
                    self.h(q)
                    self.records.append(self.measure_z(q))
                    self.h(q)
            else:
                raise CircuitSpecError("UNSUPPORTED-OP", f"Unsupported op {k!r} in SignedTableau")
        return self.records


def verify_noiseless_tableau(
    circ: Sequence[tuple[Any, ...]],
    nq: int,
    dets: Sequence[Sequence[int]],
    obs: Sequence[Sequence[int]],
    *,
    seeds: Sequence[int] = (0, 1, 7),
) -> tuple[bool, str]:
    """Run noiseless SignedTableau across seeds; assert all detectors==0 and all observables==0 (+1)."""
    for sd in seeds:
        tab = SignedTableau(nq, seed=sd)
        recs = tab.run(circ)
        for j, d in enumerate(dets):
            val = 0
            for idx in d:
                val ^= recs[idx]
            if val != 0:
                return False, f"seed={sd}: detector {j} evaluated to -1 (1 mod 2)"
        for j, o in enumerate(obs):
            val = 0
            for idx in o:
                val ^= recs[idx]
            if val != 0:
                return False, f"seed={sd}: observable {j} evaluated to -1 (1 mod 2)"
    return True, "ok"


def build_choi_encoder(
    n: int,
    hx: Sequence[int],
    x_bars: Sequence[int],
    ref_offset: int,
    *,
    data_offset: int = 0,
) -> list[tuple[str, list[tuple[Any, ...]]]]:
    """Build noiseless ZONE_ENCODE ticks preparing (I (x) E)|Phi^+>^k on data + ref qubits.

    Prepares data in |0>_L^k (|+> on hx pivots + CX fanout for each hx stabilizer),
    puts ref qubits in |+>, and applies CX(ref_i -> supp(x_bar_i)).
    Disjoint-qubit CX layers are emitted cleanly (one layer per CX or batched disjointly).
    """
    k = len(x_bars)
    ec = gf2.Echelon(list(hx))
    pivs = set(ec.pivots)

    rx_qs = [data_offset + p for p in sorted(pivs)] + [ref_offset + i for i in range(k)]
    r_qs = [data_offset + q for q in range(n) if q not in pivs]

    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    init_ops: list[tuple[Any, ...]] = []
    if r_qs:
        init_ops.append(("R", r_qs))
    if rx_qs:
        init_ops.append(("RX", rx_qs))
    if init_ops:
        ticks.append(("ENCODE", init_ops))

    # Stage 1: CSS |0>_L^k stabilizer projection CXs (pivs -> non_pivs, all pairwise commuting)
    stab_cxs: list[tuple[int, int]] = []
    for p, row in zip(ec.pivots, ec.basis):
        ctrl = data_offset + p
        m = row ^ (1 << p)
        while m:
            lsb = m & -m
            q = lsb.bit_length() - 1
            stab_cxs.append((ctrl, data_offset + q))
            m ^= lsb

    # Stage 2: Bell-pair entangling CXs (refs -> data, all pairwise commuting; MUST follow Stage 1!)
    log_cxs: list[tuple[int, int]] = []
    for i, xb in enumerate(x_bars):
        rq = ref_offset + i
        m = int(xb)
        while m:
            lsb = m & -m
            q = lsb.bit_length() - 1
            log_cxs.append((rq, data_offset + q))
            m ^= lsb

    for cx_stage in (stab_cxs, log_cxs):
        pending = list(cx_stage)
        while pending:
            used: set[int] = set()
            layer: list[int] = []
            nxt: list[tuple[int, int]] = []
            for c, t in pending:
                if c not in used and t not in used:
                    used.add(c)
                    used.add(t)
                    layer.extend((c, t))
                else:
                    nxt.append((c, t))
            ticks.append(("ENCODE", [("CX", layer)]))
            pending = nxt
    return ticks


def build_choi_readout(
    n: int,
    k: int,
    ref_offset: int,
    *,
    basis: str = "Z",
    data_offset: int = 0,
    meas_start_idx: int = 0,
) -> tuple[list[tuple[str, list[tuple[Any, ...]]]], list[int], list[int]]:
    """Build noiseless ZONE_READOUT ticks measuring data + reference qubits in Z or X basis."""
    if basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-READOUT-BASIS", f"Expected 'Z' or 'X', got {basis!r}")
    op = "M" if basis == "Z" else "MX"
    data_qs = [data_offset + q for q in range(n)]
    ref_qs = [ref_offset + i for i in range(k)]
    tick_ops = [(op, data_qs + ref_qs)]
    data_rec = [meas_start_idx + q for q in range(n)]
    ref_rec = [meas_start_idx + n + i for i in range(k)]
    return [("READOUT", tick_ops)], data_rec, ref_rec


def symplectic_choi_rank(
    obs_x_pairs: Sequence[tuple[int, int]],
    obs_z_pairs: Sequence[tuple[int, int]],
    k_expected: int,
) -> tuple[int, bool]:
    """Verify full 2*k_expected symplectic rank & canonical pairing on reference-restricted Paulis.

    Each pair `(data_mask, ref_mask)` represents the logical observable supported on
    data and reference qubits. Returns `(rank_2k, matches_canonical_commutation)`.
    """
    if len(obs_x_pairs) != k_expected or len(obs_z_pairs) != k_expected:
        return 0, False
    # Build 2k symplectic vectors over ref qubits [0..k_expected-1] (X in low bits, Z in high bits)
    vecs: list[int] = []
    for _dx, rx in obs_x_pairs:
        vecs.append(int(rx))
    for _dz, rz in obs_z_pairs:
        vecs.append(int(rz) << k_expected)
    rk = gf2.rank(vecs)
    if rk != 2 * k_expected:
        return rk, False
    # Check canonical symplectic pairing on reference qubits
    for i in range(k_expected):
        rxi = obs_x_pairs[i][1]
        for j in range(k_expected):
            rzj = obs_z_pairs[j][1]
            if ((rxi & rzj).bit_count() & 1) != (1 if i == j else 0):
                return rk, False
            # Same-type ref Paulis commute automatically (pure X with X, Z with Z)
    return rk, True


def verify_choi_interface(
    tc: TickCircuit,
    contract: ContractSpec | None = None,
    *,
    run_tableau: bool = True,
    run_forward_check: bool = False,
) -> dict[str, Any]:
    """Run contract compilation, backward_sweep, optional SignedTableau, and optional forward_dem."""
    flat, metrics = compile_contract_circuit(tc, contract)
    nondet, mechs = backward_sweep(flat, tc.nq, tc.detectors, tc.observables)
    if nondet != 0:
        bad_bits = [j for j in range(nondet.bit_length()) if (nondet >> j) & 1]
        raise CircuitSpecError(
            "NONDETERMINISTIC-BIT",
            f"{len(bad_bits)} nondeterministic detectors/observables: first={bad_bits[:10]}",
        )
    if run_tableau:
        ok_tab, msg = verify_noiseless_tableau(flat, tc.nq, tc.detectors, tc.observables)
        if not ok_tab:
            raise CircuitSpecError("TABLEAU-SIGN-FAIL", msg)
    if run_forward_check:
        fw = forward_dem_crosscheck(flat, tc.nq, tc.detectors, tc.observables)
        if {(a[0], a[1]): a[3] for a in mechs} != {(a[0], a[1]): a[3] for a in fw}:
            raise CircuitSpecError("FORWARD-DEM-MISMATCH", "backward_sweep disagreed with forward_dem")
    dem = merge_dem(mechs)
    max_span = compute_max_mech_span(mechs, tc.det_rounds, len(tc.detectors))
    return {
        "metrics": metrics,
        "mechanisms": len(mechs),
        "merged_mechanisms": len(dem),
        "max_mech_round_span": max_span,
        "dem": dem,
        "flat_circuit": flat,
    }


def compute_max_mech_span(
    mechs: Sequence[tuple[int, tuple[Any, ...], Fraction, int]],
    det_rounds: Sequence[int],
    ndet: int,
) -> int:
    """Compute Delta_t_max across all non-silent detector-touching mechanisms (Claim C3)."""
    if not det_rounds or len(det_rounds) != ndet:
        return 0
    det_mask = (1 << ndet) - 1
    max_span = 0
    for item in mechs:
        mask = item[-1]
        syn = mask & det_mask
        if syn == 0:
            continue
        r_min = None
        r_max = None
        cur = syn
        while cur:
            lsb = cur & -cur
            d = lsb.bit_length() - 1
            rd = det_rounds[d]
            if r_min is None or rd < r_min:
                r_min = rd
            if r_max is None or rd > r_max:
                r_max = rd
            cur ^= lsb
        if r_min is not None and r_max is not None:
            sp = r_max - r_min
            if sp > max_span:
                max_span = sp
    return max_span
