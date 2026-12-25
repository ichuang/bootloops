"""Exact evaluation of Pauli fault configurations in circuits with ONE transversal T layer.

Circuit: Clifford operations, resets, measurements and record-controlled Paulis, plus one tick of
physical T / T^dagger on a set D of qubits. For a fixed configuration of Pauli faults the module
returns, with integer linear algebra over F_2 and no floats:

- the probability that every post-selected detector is even (given that the fault-free value of each
  `projective` detector occurs: multiply by `ideal_acceptance` for the rate per attempt);
- the joint law of (sector, class c), where class c means the output is Z^c |psi>, |psi> = U|+>^k
  being the fault-free output. p_0 is the fidelity with |psi>; (p_c) is what a logical twirl over
  U X^a U^dagger leaves; the i-th marginal of c is the per-output error.

Averaging over sampled faults: average acceptance and acceptance * infidelity, count rejects as zero,
then divide. Never average infidelity. With sector detectors pass a decoder.

Method. Defer all measurements, so each qubit "life" (reset to measurement) is one wire. Pull every
fault to the T cut: P before it, R after it. The result depends only on the label
    A = supp_X(P) & D,  d = detector flips of RP,  e = Zbar flips,  f = Xbar flips,
which is linear in the faults (one XOR per fault). T X T^dag = X (1 + iZ)/sqrt2 up to phase, so the
error left by P is P times a coherent sum over Z^w, w subset of A. Two terms are parallel when
Z^(w+w') stabilizes the pre-T state (up to sign) and orthogonal otherwise; each parallel class is a
Gauss sum of i^|w|, which is zero or of one common size. Probabilities are therefore 0 or 2^-j,
uniform on affine subspaces of F_2^A and F_2^k. Proof: TS1 campaign, prove/S2_PROOF.md.

Frame propagation of post-T faults is right for the label (d, e, f). It is NOT right to evaluate
those flips on a stabilizer stand-in separately from A.

Refused, not approximated: detectors that are random without faults, circuits whose detectors do
not fix the environment of the outputs (IncompleteSectorError), several T ticks, conditional
Cliffords.
"""

from __future__ import annotations

from bisect import bisect_left
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import product
from typing import Any, Callable, Iterable, Sequence

from .cultivate import _mul_hermitian_paulis
from .rings import QSqrt2, ZOmega8


class SourceCircuitError(ValueError):
    """The circuit violates a hypothesis of the evaluator."""


class NondeterministicDetectorError(SourceCircuitError):
    """A detector is not even with probability 1 in the fault-free circuit."""


class IncompleteSectorError(SourceCircuitError):
    """Detectors and T-commuting stabilizers do not fix the environment of the outputs."""


# ----------------------------------------------------------------------------------------- IR


@dataclass(frozen=True)
class Tick:
    """Operations on disjoint qubits. `noisy=False` marks an ideal tick (no fault locations).

    ops: ("R",q) ("RX",q) ("M",q) ("MX",q) ("H"|"S"|"SDG"|"X"|"Y"|"Z"|"I",q) ("CX",c,t) ("CZ",a,b)
         ("T",q) ("TDG",q) ("CX_REC",r,q) ("CZ_REC",r,q)   with r a record index.
    M and MX end the qubit's life; it must be reset before it is used again.
    """

    ops: tuple[tuple[Any, ...], ...]
    noisy: bool = True


@dataclass(frozen=True)
class Detector:
    """Parity of records plus `constant`. postselect=False makes it a sector label.
    projective=True allows a pre-T parity that is random without faults and is post-selected."""

    records: tuple[int, ...]
    postselect: bool = True
    constant: int = 0
    projective: bool = False
    name: str = ""


@dataclass(frozen=True)
class Output:
    """Logical pair at the end of the circuit: Pauli strings ((q,"X"),...) times record parities."""

    x: tuple[tuple[int, str], ...]
    z: tuple[tuple[int, str], ...]
    x_records: tuple[int, ...] = ()
    z_records: tuple[int, ...] = ()


@dataclass(frozen=True)
class SourceCircuit:
    num_qubits: int
    ticks: tuple[Tick, ...]
    detectors: tuple[Detector, ...]
    outputs: tuple[Output, ...]
    name: str = ""

    def flat_ops(self) -> list[tuple[Any, ...]]:
        """Operations in order. In the T tick the T gates come last. A fault position p means
        "just before flat_ops()[p]"; p = len(flat_ops()) is the end."""
        out: list[tuple[Any, ...]] = []
        for t in self.ticks:
            out += [o for o in t.ops if o[0] not in ("T", "TDG")]
            out += [o for o in t.ops if o[0] in ("T", "TDG")]
        return out


Fault = tuple[int, tuple[tuple[int, str], ...]]  # (position, ((qubit, "X"|"Y"|"Z"), ...))


@dataclass(frozen=True)
class Location:
    """One noise location; exactly one of `faults` occurs, each with equal share of the rate."""

    kind: str  # "D1", "D2", "RESET", "MEAS", "IDLE"
    tick: int
    qubits: tuple[int, ...]
    faults: tuple[Fault, ...]


def op_qubits(op: tuple[Any, ...]) -> tuple[int, ...]:
    return (op[2],) if op[0] in ("CX_REC", "CZ_REC") else tuple(op[1:])


def fault_locations(circuit: SourceCircuit) -> list[Location]:
    """D1 after 1-qubit gates (T included) and on idle live qubits, D2 after 2-qubit gates, a flip
    after each reset and before each measurement. Record-controlled Paulis carry no gate noise."""
    out: list[Location] = []
    live: set[int] = set()
    pos = 0
    for ti, tick in enumerate(circuit.ticks):
        ops = [o for o in tick.ops if o[0] not in ("T", "TDG")]
        ops += [o for o in tick.ops if o[0] in ("T", "TDG")]
        busy: set[int] = set()
        for i, op in enumerate(ops):
            kind, qs, after = op[0], op_qubits(op), pos + i + 1
            if kind not in ("CX_REC", "CZ_REC"):
                busy.update(qs)
            if kind in ("R", "RX"):
                live.add(qs[0])
            if not tick.noisy or kind in ("CX_REC", "CZ_REC"):
                continue
            if kind in ("R", "RX"):
                fl = ((after, ((qs[0], "X" if kind == "R" else "Z"),)),)
                out.append(Location("RESET", ti, qs, fl))
            elif kind in ("M", "MX"):
                fl = ((pos + i, ((qs[0], "X" if kind == "M" else "Z"),)),)
                out.append(Location("MEAS", ti, qs, fl))
            elif len(qs) == 1:
                out.append(Location("D1", ti, qs, tuple((after, ((qs[0], p),)) for p in "XYZ")))
            else:
                fl2 = []
                for a, b in product("IXYZ", repeat=2):
                    pl = tuple((q, p) for q, p in zip(qs, (a, b)) if p != "I")
                    if pl:
                        fl2.append((after, pl))
                out.append(Location("D2", ti, qs, tuple(fl2)))
        pos += len(ops)
        if tick.noisy:
            for q in sorted(live - busy):
                out.append(Location("IDLE", ti, (q,), tuple((pos, ((q, p),)) for p in "XYZ")))
        for op in ops:
            if op[0] in ("M", "MX"):
                live.discard(op[1])
    return out


# ------------------------------------------------------------------------------ F_2 helpers


def _par(x: int) -> int:
    return x.bit_count() & 1


def _bits(x: int) -> Iterable[int]:
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


class _Span:
    """Incremental echelon form over F_2 that remembers which inputs were combined."""

    def __init__(self) -> None:
        self.rows: dict[int, tuple[int, int]] = {}  # top bit -> (vector, combination)
        self.kernel: list[int] = []

    def reduce(self, v: int, combo: int = 0) -> tuple[int, int]:
        rest = 0
        while v:
            h = v.bit_length() - 1
            row = self.rows.get(h)
            if row is None:
                rest |= 1 << h
                v ^= 1 << h
            else:
                v ^= row[0]
                combo ^= row[1]
        return rest, combo

    def add(self, v: int, combo: int) -> bool:
        while v:
            h = v.bit_length() - 1
            row = self.rows.get(h)
            if row is None:
                self.rows[h] = (v, combo)
                return True
            v ^= row[0]
            combo ^= row[1]
        self.kernel.append(combo)
        return False


def _solve(eqs: Iterable[tuple[int, int]], variables: int) -> tuple[int, list[int]] | None:
    """Solutions of {mask.x = rhs} over the variable set `variables` (a mask): (particular, basis)."""
    rows: list[tuple[int, int, int]] = []  # pivot bit, mask, rhs (fully reduced)
    for m, r in eqs:
        for pb, pm, pr in rows:
            if m & pb:
                m ^= pm
                r ^= pr
        if m == 0:
            if r:
                return None
            continue
        b = m & -m
        rows = [(pb, pm ^ m, pr ^ r) if pm & b else (pb, pm, pr) for pb, pm, pr in rows]
        rows.append((b, m, r))
    part, pivots = 0, 0
    for pb, _, pr in rows:
        pivots |= pb
        if pr:
            part |= pb
    basis = []
    for i in _bits(variables & ~pivots):
        v = 1 << i
        for pb, pm, _ in rows:
            if pm >> i & 1:
                v |= pb
        basis.append(v)
    return part, basis


def _radical(basis: Sequence[int]) -> list[int]:
    """Basis of {v in span(basis) : v.u = 0 for every u in span(basis)}."""
    m = len(basis)
    if m == 0:
        return []
    eqs = [(sum(_par(basis[i] & basis[j]) << i for i in range(m)), 0) for j in range(m)]
    _, ker = _solve(eqs, (1 << m) - 1)  # homogeneous, always solvable
    return [_xor(basis, y) for y in ker]


def _xor(vecs: Sequence[int], pick: int) -> int:
    out = 0
    for i in _bits(pick):
        out ^= vecs[i]
    return out


def _span_basis(vecs: Iterable[int]) -> list[int]:
    s = _Span()
    for v in vecs:
        s.add(v, 0)
    return [s.rows[h][0] for h in sorted(s.rows)]


def z4_gauss_sum(lin: Sequence[int], quad: Sequence[int]) -> tuple[int, int] | None:
    """S = sum over y in F_2^m of i^(sum l_i y_i + 2 sum_{i<j} Q_ij y_i y_j), exactly.
    quad[i] is the symmetric, zero-diagonal row mask. Returns (h, r) with S = sqrt(2)^h omega_8^r,
    or None when S = 0. O(m^3)."""
    l = [x % 4 for x in lin]
    q = list(quad)
    left = set(range(len(l)))
    h = r = 0

    def toggle(a: int, b: int) -> None:
        if a == b:
            l[a] = (l[a] + 2) % 4
        else:
            q[a] ^= 1 << b
            q[b] ^= 1 << a

    def drop(i: int) -> None:
        for j in _bits(q[i]):
            q[j] ^= 1 << i
        q[i] = 0
        left.discard(i)

    while left:
        i = min(left)
        nb = list(_bits(q[i]))
        li = l[i]
        drop(i)
        if li & 1:  # 1 +- i(-1)^m = sqrt2 omega^(+-1) i^(-+m), m = parity of the neighbours
            sgn = 1 if li == 1 else -1
            h += 1
            r += sgn
            for a, j in enumerate(nb):
                l[j] = (l[j] - sgn) % 4
                for k in nb[a + 1:]:
                    toggle(j, k)
            continue
        c = li // 2
        h += 2
        if not nb:
            if c:
                return None
            continue
        # constraint: y_j = c + sum_{K} y_k; substitute y_j
        j, ks = nb[0], nb[1:]
        lj, qj = l[j], list(_bits(q[j]))
        drop(j)
        r += 2 * lj * c
        for a, k in enumerate(ks):
            l[k] = (l[k] + lj - 2 * lj * c) % 4
            if lj & 1:
                for k2 in ks[a + 1:]:
                    toggle(k, k2)
        for m in qj:
            if c:
                l[m] = (l[m] + 2) % 4
            for k in ks:
                toggle(k, m)
    return h, r % 8


# ------------------------------------------------------------------------------- results


@dataclass(frozen=True)
class Sector:
    """probability: joint with acceptance. flips: sector-detector flips (bit = detector index).
    Class c is uniform on c0 + span(basis)."""

    probability: Fraction
    flips: int
    c0: int
    basis: tuple[int, ...]

    def class_probability(self, c: int) -> Fraction:
        """Joint probability of (accept, this sector, class c)."""
        v = c ^ self.c0
        for b in sorted(self.basis, reverse=True):
            v = min(v, v ^ b)
        return self.probability / (1 << len(self.basis)) if v == 0 else Fraction(0)


@dataclass(frozen=True)
class FaultResult:
    acceptance: Fraction  # excludes CompiledSource.ideal_acceptance (projective detectors only)
    infidelity: Fraction | None  # 1 - p_0 given acceptance; None when acceptance = 0
    per_output: tuple[Fraction, ...] | None  # P(c_i = 1) given acceptance
    sectors: tuple[Sector, ...] = ()

    def class_probability(self, c: int) -> Fraction:
        """P(class c | accept)."""
        return sum((s.class_probability(c) for s in self.sectors), Fraction(0)) / self.acceptance


@dataclass(frozen=True)
class ProxyResult:
    """Frame rule: a fair Z flip on each qubit of A, evaluated on labels, exactly."""

    acceptance: Fraction
    error_any_pauli: Fraction | None  # given acceptance; any Xbar or Zbar flip is an error
    error_z_only: Fraction | None  # given acceptance; blind to Zbar flips (e)
    radical_dim: int  # exact joint <= 2^radical_dim * proxy joint in sectors without Zbar flips


# ------------------------------------------------------------------------------- compiler


@dataclass
class CompiledSource:
    """Labels are ints: bits [0,n) A over D; [n, n+nd) detector flips; then k bits e, k bits f."""

    circuit: SourceCircuit
    lives: int
    ideal_acceptance: Fraction  # 2^-(number of projective detectors)
    n: int = 0
    nd: int = 0
    k: int = 0
    _cut: dict[str, Any] = field(default_factory=dict, repr=False)
    _cache: dict[int, FaultResult] = field(default_factory=dict, repr=False)

    # ---- labels
    def label_of_cut_pauli(self, x: int, z: int, before_t: bool) -> int:
        c = self._cut
        lab = 0
        for w in _bits(x):
            lab ^= c["colx"][w]
            if before_t and w in c["dindex"]:
                lab ^= 1 << c["dindex"][w]
        for w in _bits(z):
            lab ^= c["colz"][w]
        return lab

    def fault_label(self, fault: Fault) -> int:
        """Label of one Pauli fault. Labels of a configuration are the XOR of its faults' labels.
        A fault on a qubit that is not between reset and measurement has no effect (label 0)."""
        pos, paulis = fault
        if type(pos) is not int or not 0 <= pos <= self._cut["num_ops"]:
            raise SourceCircuitError(f"bad fault position {pos!r}")
        lab = 0
        for q, p in paulis:
            if p not in ("X", "Y", "Z") or not 0 <= q < self.circuit.num_qubits:
                raise SourceCircuitError(f"bad fault {fault}")
            hit = self._locate(pos, q)
            if hit is None:
                continue
            before, ximg, zimg = hit
            if p in "XY":
                lab ^= self.label_of_cut_pauli(ximg[0], ximg[1], before)
            if p in "ZY":
                lab ^= self.label_of_cut_pauli(zimg[0], zimg[1], before)
        for bit, fix in self._cut["projective"]:
            if lab >> bit & 1:
                lab ^= fix
        return lab

    def label(self, faults: Iterable[Fault]) -> int:
        lab = 0
        for f in faults:
            lab ^= self.fault_label(f)
        return lab

    def split(self, label: int) -> tuple[int, int, int, int]:
        n, nd, k = self.n, self.nd, self.k
        return (label & ((1 << n) - 1), label >> n & ((1 << nd) - 1),
                label >> (n + nd) & ((1 << k) - 1), label >> (n + nd + k))

    @property
    def rigid_mask(self) -> int:
        """Label bits of post-selected detectors that no Z at the cut flips. Any configuration
        whose label meets this mask is rejected with certainty: bucket pairs by these bits."""
        return self._cut["rigid"] << self.n

    def _locate(self, pos: int, q: int):
        """(before_t, X image, Z image) at the cut of a Pauli on qubit q at position pos."""
        c = self._cut
        life = None
        for l, (birth, death) in reversed(c["life_spans"].get(q, [])):
            if birth < pos <= death:
                life = l
                break
        if life is None:
            return None
        before = pos <= c["tpos"].get(life, c["cutpos"])
        touched, imgs = c["pre_images" if before else "post_images"][life]
        if before:  # image just before the first operation at index >= pos
            j = bisect_left(touched, pos)
            return (True, *imgs[j])
        j = bisect_left(touched, pos)  # image just after the last operation at index < pos
        return (False, *imgs[j])

    # ---- exact evaluation
    def evaluate(self, faults: Iterable[Fault], decoder: Callable[[int], tuple[int, int]] | None = None,
                 ) -> FaultResult:
        return self.evaluate_label(self.label(faults), decoder)

    def evaluate_label(self, label: int, decoder: Callable[[int], tuple[int, int]] | None = None,
                       max_sectors: int = 1 << 14) -> FaultResult:
        """Exact result for a label. `decoder(sector_flips) -> (x_mask, z_mask)` optionally applies
        the logical correction Xbar^x_mask Zbar^z_mask in each sector."""
        if decoder is None and label in self._cache:
            return self._cache[label]
        res = self._evaluate(label, decoder, max_sectors)
        if decoder is None:
            if len(self._cache) > 200_000:
                self._cache.clear()
            self._cache[label] = res
        return res

    def acceptance(self, label: int) -> Fraction:
        """Acceptance only; needs no completeness of the detectors."""
        acc = self._accepted_patterns(label)
        return Fraction(0) if acc is None else acc[0]

    def _accepted_patterns(self, label: int):
        c = self._cut
        A, d, _, _ = self.split(label)
        if d & c["rigid"]:
            return None
        if A == 0:
            return None if d & c["post"] else (Fraction(1), 0, [])
        w0 = self._w0(A)
        rad = _radical(w0)
        eqs = [(zm & A, d >> j & 1) for j, zm in c["soft_post"]]
        eqs += [(rho, self._character(rho)) for rho in rad]
        sol = _solve(eqs, A)
        if sol is None:
            return None
        part, basis = sol
        return _pow2(len(basis) + len(rad) - A.bit_count()), part, basis

    def _w0(self, A: int) -> list[int]:
        """Basis of {w subset A : Z^w stabilizes the pre-T state up to sign}."""
        sp = _Span()
        a = self._cut["a_z"]
        for q in _bits(A):
            sp.add(a[q], 1 << q)
        return sp.kernel

    def _character(self, rho: int) -> int:
        """Bit b with (-1)^b = (-i)^|rho|_tau * sign(Z^rho on the pre-T state), rho in a radical."""
        c = self._cut
        tw = rho.bit_count() - 2 * (rho & c["tdg"]).bit_count()
        if tw & 1:
            raise AssertionError("radical element of odd weight")
        return (tw // 2 + (rho & c["tshift"]).bit_count()) & 1

    def _evaluate(self, label: int, decoder, max_sectors: int) -> FaultResult:
        c = self._cut
        if c["incomplete"]:
            raise IncompleteSectorError(c["incomplete"])
        got = self._accepted_patterns(label)
        if got is None:
            return FaultResult(Fraction(0), None, None)
        acc, part, basis = got
        A, d, e, f = self.split(label)
        # group the accepted patterns by the flips of the sector detectors
        def flips_of(w: int) -> int:
            return sum(_par(zm & w) << j for j, zm in c["soft_sector"])
        img = _Span()
        for b in basis:
            img.add(flips_of(b), b)
        dirs = [img.rows[h][1] for h in sorted(img.rows)]
        if len(dirs) > max_sectors.bit_length() - 1:
            raise SourceCircuitError(f"2^{len(dirs)} sectors exceed the cap {max_sectors}")
        sector_prob = acc / (1 << len(dirs))
        sectors = []
        for pick in range(1 << len(dirs)):
            ws = part ^ _xor(dirs, pick)
            flips = (d & c["sector"]) ^ flips_of(ws)
            es, fs = e, f
            for i in range(self.k):
                es ^= _par(c["oz_x"][i] & ws) << i
                fs ^= _par(c["ox_x"][i] & ws) << i
            if decoder is not None:
                dx, dz = decoder(flips)
                es ^= dx
                fs ^= dz
            c0, cb, each = self._classes(A, es, ws)
            if each * (1 << len(cb)) != sector_prob:
                raise AssertionError("class probabilities do not sum to the sector probability")
            sectors.append(Sector(sector_prob, flips, c0 ^ fs, tuple(cb)))
        p0 = sum((s.class_probability(0) for s in sectors), Fraction(0)) / acc
        per = []
        for i in range(self.k):
            tot = Fraction(0)
            for s in sectors:
                if any(b >> i & 1 for b in s.basis):
                    tot += s.probability / 2
                elif s.c0 >> i & 1:
                    tot += s.probability
            per.append(tot / acc)
        return FaultResult(acc, 1 - p0, tuple(per), tuple(sectors))

    def _classes(self, A: int, e: int, ws: int) -> tuple[int, list[int], Fraction]:
        """Affine set of classes c' (before adding f) in the sector of ws, and their joint
        probability: |2^(-|B|/2) sum_w (-i)^|w| <S| Xbar^e Zbar^c' Z^ws Z^w |S>|^2 (up to signs)."""
        c = self._cut
        if e == 0 and A == 0:
            return 0, [], Fraction(1)
        n = self.n
        B, target = A, 0
        for i in _bits(e):
            B ^= c["ox_x"][i]
            target ^= c["a_ox"][i]
        for q in _bits(ws):
            target ^= c["a_z"][q]
        w0 = self._w0(B)
        rad = _radical(w0)
        sp = _Span()
        for q in _bits(B):
            sp.add(c["a_z"][q], 1 << q)
        for i in range(self.k):
            sp.add(c["a_n"][i], 1 << (n + i))
        rest, sol = sp.reduce(target)
        if rest:
            raise AssertionError("sector has no logical class; detectors are inconsistent")
        ker = sp.kernel
        eqs = [(sum(_par(rho & v) << j for j, v in enumerate(ker)),
                self._character(rho) ^ _par(rho & sol)) for rho in rad]
        got = _solve(eqs, (1 << len(ker)) - 1)
        if got is None:
            raise AssertionError("empty class set in a sector of nonzero probability")
        y0, ys = got
        c0 = (sol ^ _xor(ker, y0)) >> n
        cb = _span_basis(_xor(ker, y) >> n for y in ys)
        return c0, cb, _pow2(len(w0) + len(rad) - B.bit_count())

    # ---- frame rule
    def proxy_label(self, label: int) -> ProxyResult:
        """Exact expectation of the frame rule. A comparison instrument, not an estimator."""
        c = self._cut
        A, d, e, f = self.split(label)
        rho = len(_radical(self._w0(A)))
        eqs = [(c["zmask"][j] & A, d >> j & 1) for j in range(self.nd) if c["post"] >> j & 1]
        sol = _solve(eqs, A)
        if sol is None:
            return ProxyResult(Fraction(0), None, None, rho)
        part, basis = sol
        acc = _pow2(len(basis) - A.bit_count())
        no_f = [(c["ox_x"][i] & A, f >> i & 1) for i in range(self.k)]
        no_e = [(c["oz_x"][i] & A, e >> i & 1) for i in range(self.k)]  # Z^w can flip a Zbar with X on D

        def error(conditions):
            good = _solve(eqs + conditions, A)
            return Fraction(1) if good is None else 1 - _pow2(len(good[1]) - len(basis))
        return ProxyResult(acc, error(no_f + no_e), error(no_f), rho)

    # ---- fault-free expectations
    def ideal_expectation(self, pauli: tuple[int, int, int]) -> tuple[int, int] | None:
        """<Phi| i^p X^x Z^z |Phi> for the fault-free state at the cut (after T), as (h, r) meaning
        sqrt(2)^h omega_8^r, or None for 0."""
        c = self._cut
        x, z, p = pauli
        B = sum(1 << i for w, i in c["dindex"].items() if x >> w & 1)
        target = _anti(pauli, c["gens"])
        sp = _Span()
        for q in _bits(B):
            sp.add(c["a_z"][q], 1 << q)
        rest, w1 = sp.reduce(target)
        if rest:
            return None
        zfull = sum(1 << c["dqubits"][q] for q in _bits(w1))
        s = c["group"].phase_of(_mul_hermitian_paulis((x, z, p), (0, zfull, 0)))
        ker = sp.kernel
        tw = lambda v: v.bit_count() - 2 * (v & c["tdg"]).bit_count()
        lin = [-tw(v) + 2 * _par(v & w1) + 2 * _par(v & c["tshift"]) for v in ker]
        quad = [sum(_par(u & v) << j for j, u in enumerate(ker) if j != i) for i, v in enumerate(ker)]
        g = z4_gauss_sum(lin, quad)
        if g is None:
            return None
        return g[0] - B.bit_count(), (g[1] + 2 * s - 2 * tw(w1)) % 8

    def logical_expectation(self, x_mask: int, z_mask: int) -> QSqrt2:
        """<psi| i^|x&z| Xbar^x Zbar^z |psi> for the fault-free output: use it to confirm which
        magic state the circuit makes."""
        cur = (0, 0, (x_mask & z_mask).bit_count() % 4)
        for i in _bits(x_mask):
            cur = _mul_hermitian_paulis(cur, self._cut["ox"][i])
        for i in _bits(z_mask):
            cur = _mul_hermitian_paulis(cur, self._cut["oz"][i])
        v = self.ideal_expectation(cur)
        if v is None:
            return QSqrt2.from_int(0)
        h, r = v
        num, den = ZOmega8.omega_pow(r), Fraction(1)
        if h % 2:
            num, h = num * ZOmega8(0, 1, 0, -1), h - 1
        den = Fraction(2) ** (h // 2)
        val = num.to_zsqrt2()
        return QSqrt2(val.a * den, val.b * den)


def _pow2(e: int) -> Fraction:
    return Fraction(1 << e) if e >= 0 else Fraction(1, 1 << -e)


def _anti(p: tuple[int, int, int], others: Sequence[tuple[int, int, int]]) -> int:
    """Bit i set when p anticommutes with others[i]."""
    x, z = p[0], p[1]
    out = 0
    for i, o in enumerate(others):
        if ((x & o[1]).bit_count() + (z & o[0]).bit_count()) & 1:
            out |= 1 << i
    return out


class _PauliGroup:
    """Abelian group of signed Paulis in echelon form."""

    def __init__(self, gens: Iterable[tuple[int, int, int]], width: int) -> None:
        self.width = width
        self.rows: dict[int, tuple[int, int, int]] = {}
        for g in gens:
            self.add(g)

    def _reduce(self, p: tuple[int, int, int]) -> tuple[int, int, int]:
        while True:
            v = p[0] << self.width | p[1]
            if not v:
                return p
            row = self.rows.get(v.bit_length() - 1)
            if row is None:
                return p
            p = _mul_hermitian_paulis(p, row)

    def add(self, p: tuple[int, int, int]) -> bool:
        p = self._reduce(p)
        v = p[0] << self.width | p[1]
        if not v:
            if p[2] % 4:
                raise SourceCircuitError("inconsistent signs in a stabilizer group")
            return False
        self.rows[v.bit_length() - 1] = p
        return True

    def phase_of(self, p: tuple[int, int, int]) -> int:
        """s with p = i^s * (element of the group); raises if p is not in the group up to phase."""
        p = self._reduce(p)
        if p[0] or p[1]:
            raise SourceCircuitError("Pauli is not in the group")
        return p[2] % 4


def compile_source(circuit: SourceCircuit) -> CompiledSource:
    """Pull detectors and outputs back to the T cut, check the hypotheses, precompute labels."""
    ops = circuit.flat_ops()
    t_idx = [i for i, o in enumerate(ops) if o[0] in ("T", "TDG")]
    if not t_idx:
        raise SourceCircuitError("no T layer")
    if sum(any(o[0] in ("T", "TDG") for o in t.ops) for t in circuit.ticks) != 1:
        raise SourceCircuitError("T gates must sit in one tick")
    cut = t_idx[0]
    for tick in circuit.ticks:
        qs = [q for o in tick.ops for q in op_qubits(o)]
        if len(qs) != len(set(qs)):
            raise SourceCircuitError("operations of a tick overlap")

    # lives
    cur: dict[int, int] = {}
    spans: dict[int, list] = {}
    records: list[int] = []
    resolved: list[tuple[Any, ...]] = []  # operation on lives
    end = len(ops)
    births: list[int] = []
    for i, op in enumerate(ops):
        kind = op[0]
        if kind in ("R", "RX"):
            q = op[1]
            if q in cur:  # reset of a live qubit: the old life ends unobserved
                spans[q][-1][1][1] = i
            cur[q] = len(births)
            births.append(i)
            spans.setdefault(q, []).append((cur[q], [i, end]))
            resolved.append((kind, cur[q]))
            continue
        for q in op_qubits(op):
            if q not in cur:
                raise SourceCircuitError(f"operation {i} {op} uses qubit {q} before a reset")
        if kind in ("M", "MX"):
            q = op[1]
            resolved.append((kind, cur[q]))
            records.append(cur[q])
            spans[q][-1][1][1] = i
            del cur[q]
        elif kind in ("CX_REC", "CZ_REC"):
            if not 0 <= op[1] < len(records):
                raise SourceCircuitError("feed-forward from a record not yet measured")
            resolved.append((kind[:2], records[op[1]], cur[op[2]]))
        else:
            resolved.append((kind, *(cur[q] for q in op[1:])))
    N = len(births)
    used = [r for d in circuit.detectors for r in d.records]
    used += [r for o in circuit.outputs for r in o.x_records + o.z_records]
    if any(not 0 <= r < len(records) for r in used):
        raise SourceCircuitError("record index out of range")

    # images of single-wire Paulis at the cut
    X = [(1 << l, 0, 0) for l in range(N)]
    Z = [(0, 1 << l, 0) for l in range(N)]
    mul = _mul_hermitian_paulis

    def scaled(p, s):
        return p[0], p[1], (p[2] + s) % 4

    def push(op: tuple[Any, ...], sign: int) -> None:
        """Replace images by those of G P G^dag (sign=+1) or G^dag P G (sign=-1)."""
        kind = op[0]
        a = op[1]
        if kind in ("H", "RX", "MX"):
            X[a], Z[a] = Z[a], X[a]
        elif kind in ("S", "SDG"):
            s = sign if kind == "S" else -sign  # S X S^dag = iXZ
            X[a] = scaled(mul(X[a], Z[a]), s)
        elif kind == "X":
            Z[a] = scaled(Z[a], 2)
        elif kind == "Z":
            X[a] = scaled(X[a], 2)
        elif kind == "Y":
            X[a], Z[a] = scaled(X[a], 2), scaled(Z[a], 2)
        elif kind == "CX":
            b = op[2]
            X[a], Z[b] = mul(X[a], X[b]), mul(Z[a], Z[b])
        elif kind == "CZ":
            b = op[2]
            X[a], X[b] = mul(X[a], Z[b]), mul(X[b], Z[a])
        elif kind not in ("I", "R", "M"):
            raise SourceCircuitError(f"unsupported operation {kind}")

    pre = {l: ([], [(X[l], Z[l])]) for l in range(N)}
    for i in range(cut - 1, -1, -1):
        op = resolved[i]
        push(op, +1)
        for l in op[1:]:
            pre[l][0].append(i)
            pre[l][1].append((X[l], Z[l]))
    gens = []
    for l in range(N):
        if births[l] < cut:  # Z just before the reset's own H (RX) is the birth stabilizer
            touched, imgs = pre[l]
            gens.append(imgs[touched.index(births[l]) + 1][1])
        else:
            gens.append((0, 1 << l, 0))
        pre[l][0].reverse()
        pre[l][1].reverse()

    X = [(1 << l, 0, 0) for l in range(N)]
    Z = [(0, 1 << l, 0) for l in range(N)]
    post = {l: ([], [(X[l], Z[l])]) for l in range(N)}
    dqubits, tdg, tpos = [], 0, {}
    for i in range(cut, len(ops)):
        op = resolved[i]
        if op[0] in ("T", "TDG"):
            tpos[op[1]] = i
            if op[0] == "TDG":
                tdg |= 1 << len(dqubits)
            dqubits.append(op[1])
            continue
        push(op, -1)
        for l in op[1:]:
            post[l][0].append(i)
            post[l][1].append((X[l], Z[l]))
    n = len(dqubits)
    dmask = sum(1 << w for w in dqubits)
    dindex = {w: i for i, w in enumerate(dqubits)}

    def on_d(x: int) -> int:
        x &= dmask
        return sum(1 << dindex[w] for w in _bits(x))

    final = dict(cur)

    def observable(pauli, recs, const) -> tuple[int, int, int]:
        acc = (0, 0, 2 * const % 4)
        for q, p in pauli:
            if q not in final:
                raise SourceCircuitError(f"output uses qubit {q}, which is not live at the end")
            l = final[q]
            acc = mul(acc, X[l] if p == "X" else Z[l] if p == "Z" else scaled(mul(X[l], Z[l]), 1))
        for r in recs:
            acc = mul(acc, Z[records[r]])
        return acc

    dets = [observable((), dt.records, dt.constant) for dt in circuit.detectors]
    ox = [observable(o.x, o.x_records, 0) for o in circuit.outputs]
    oz = [observable(o.z, o.z_records, 0) for o in circuit.outputs]
    nd, k = len(dets), len(ox)

    # post-selected parities that are random without faults: project the pre-T state on them
    fixes = []
    n_proj = 0
    for j, dt in enumerate(circuit.detectors):
        if not dt.projective:
            continue
        if not dt.postselect or on_d(dets[j][0]) or any(births[w] > cut for w in _bits(dets[j][0] | dets[j][1])):
            raise SourceCircuitError("projective detectors must be post-selected pre-T parities")
        bad = [i for i, g in enumerate(gens) if _anti(dets[j], [g])]
        if not bad:
            continue
        piv = gens[bad[0]]
        for i in bad[1:]:
            gens[i] = mul(gens[i], piv)
        gens[bad[0]] = dets[j]
        fixes.append((j, piv))
        n_proj += 1

    group = _PauliGroup(gens, N)
    comp = CompiledSource(circuit, N, Fraction(1, 1 << n_proj), n, nd, k)
    c = comp._cut
    zmask = [on_d(p[0]) for p in dets]
    post_mask = sum(1 << j for j, dt in enumerate(circuit.detectors) if dt.postselect)
    colx = [0] * N
    colz = [0] * N
    for idx, p in [(n + j, p) for j, p in enumerate(dets)] + \
                  [(n + nd + i, p) for i, p in enumerate(oz)] + \
                  [(n + nd + k + i, p) for i, p in enumerate(ox)]:
        for w in _bits(p[1]):
            colx[w] |= 1 << idx
        for w in _bits(p[0]):
            colz[w] |= 1 << idx
    a_z = [sum((g[0] >> w & 1) << i for i, g in enumerate(gens)) for w in dqubits]
    c.update(
        dqubits=dqubits, dindex=dindex, tdg=tdg, tpos=tpos, cutpos=cut, num_ops=len(ops), gens=gens, group=group,
        life_spans={q: [(l, tuple(s)) for l, s in v] for q, v in spans.items()}, pre_images=pre,
        post_images=post, colx=colx, colz=colz, a_z=a_z, zmask=zmask, post=post_mask, ox=ox, oz=oz, ox_x=[on_d(p[0]) for p in ox], oz_x=[on_d(p[0]) for p in oz], projective=[],
    )
    c["rigid"] = sum(1 << j for j in range(nd) if post_mask >> j & 1 and not zmask[j])
    c["sector"] = ((1 << nd) - 1) & ~post_mask
    c["soft_post"] = [(j, zmask[j]) for j in range(nd) if post_mask >> j & 1 and zmask[j]]
    c["soft_sector"] = [(j, zmask[j]) for j in range(nd) if not post_mask >> j & 1 and zmask[j]]
    for j, piv in fixes:
        c["projective"].append((n + j, comp.label_of_cut_pauli(piv[0], piv[1], True)))

    # sign character of Z-type stabilizers on D: sign(Z^v) = (-1)^(tshift . v)
    ker = _span_basis(comp._w0((1 << n) - 1))
    red: list[int] = []
    for v in ker:  # ascending top bits: clear lower pivots so each pivot is private
        for u in red:
            if v >> (u.bit_length() - 1) & 1:
                v ^= u
        red.append(v)
    tshift = 0
    for v in red:
        s = group.phase_of((0, sum(1 << dqubits[q] for q in _bits(v)), 0))
        parity = (s // 2) ^ _par(tshift & v)
        if parity:
            tshift ^= 1 << (v.bit_length() - 1)
    c["tshift"] = tshift

    for j, p in enumerate(dets):
        if comp.ideal_expectation(p) != (0, 0):
            nm = circuit.detectors[j].name or str(j)
            raise NondeterministicDetectorError(f"detector {nm} is not deterministic without faults")

    # outputs: canonical, commuting with the environment group, Zbar diagonal on D
    alls = ox + oz
    for i, p in enumerate(alls):
        want = 1 << (i + k if i < k else i - k)
        if _anti(p, alls) != want:
            raise SourceCircuitError("outputs do not satisfy the Pauli relations")
        if _anti(p, dets):
            raise SourceCircuitError("an output anticommutes with a detector")
    det_rank = _Span()
    for p in dets:
        det_rank.add(p[0] << N | p[1], 0)
    on_d_span = _Span()  # combinations of generators without X support on D
    for i, g in enumerate(gens):
        on_d_span.add(on_d(g[0]), 1 << i)
    free = []  # as x|z vectors
    for combo in on_d_span.kernel:
        free.append(_xor([g[0] << N | g[1] for g in gens], combo))
    low = (1 << N) - 1
    commuting = _Span()  # products of these that commute with every output
    for i, v in enumerate(free):
        commuting.add(_anti((v >> N, v & low, 0), alls), 1 << i)
    for combo in commuting.kernel:
        det_rank.add(_xor(free, combo), 0)
    rank = len(det_rank.rows)
    c["incomplete"] = "" if rank == N - k else (
        f"detectors and T-commuting stabilizers have rank {rank}, need {N - k}; add (ideal) checks "
        "of the output block as detectors, or keep to acceptance()")
    xspan = _Span()
    for j in range(nd):
        xspan.add(zmask[j], 1 << j)
    a_n = []
    for p in oz:
        rest, combo = xspan.reduce(on_d(p[0]))
        if rest:
            raise SourceCircuitError("an output Zbar has X support on the T layer")
        for j in _bits(combo):
            p = mul(p, dets[j])
        a_n.append(_anti(p, gens))
    indep = _Span()
    for v in a_n:
        if not indep.add(v, 0):
            raise SourceCircuitError("a product of output Zbar operators is fixed without faults")
    c["a_n"] = a_n
    c["a_ox"] = [_anti(p, gens) for p in ox]
    return comp


@dataclass(frozen=True)
class EncodedPhaseBlock:
    """Code-level form for a reference that is an encoded magic state, not (T layer)(stabilizer state).

    Fault-free state: prod_i exp(logical T^sigma_i) |+...+> of a CSS code; a physical layer
    prod_q T^tau_q is crossed by the Pauli P, giving U P U^dag, then the Pauli R acts, then all checks
    are measured ideally and post-selected. The T layer need not preserve the code. This covers
    cultivation ([[7,1,3]] has no transversal T, so `compile_source` refuses its circuits)."""

    n: int
    hx: tuple[int, ...]
    hz: tuple[int, ...]
    lx: tuple[int, ...]
    lz: tuple[int, ...]
    t: int  # mask of qubits with T
    tdg: int  # mask of qubits with T^dagger
    sigma: tuple[int, ...]  # logical T power of each output: +1, -1 or 0

    def __post_init__(self) -> None:
        k = len(self.lx)
        sp = _Span()
        full = all(sp.add(v, 0) for v in self.hx + self.lx)
        sp = _Span()
        full = full and all(sp.add(v, 0) for v in self.hz + self.lz)
        ok = (full and len(self.lz) == len(self.sigma) == k and len(self.hx) + len(self.hz) == self.n - k
              and not self.t & self.tdg and self._fits(*self.hx, *self.hz, *self.lx, *self.lz, self.t, self.tdg) and all(s in (-1, 0, 1) for s in self.sigma)
              and not any(_par(a & b) for a in self.hx for b in self.hz + self.lz)
              and all(_par(a & b) == 0 for a in self.lx for b in self.hz)
              and all(_par(a & b) == (i == j) for i, a in enumerate(self.lx) for j, b in enumerate(self.lz)))
        if not ok:
            raise SourceCircuitError("not a CSS code with independent checks and dual logical pairs")

    def _fits(self, *masks: int) -> bool:
        return all(0 <= m < 1 << self.n for m in masks)

    def evaluate(self, p: tuple[int, int], r: tuple[int, int] = (0, 0)) -> FaultResult:
        if not self._fits(*p, *r):
            raise SourceCircuitError("fault acts outside the block")
        x, z = p[0] ^ r[0], p[1] ^ r[1]
        n, k = self.n, len(self.lx)
        none = FaultResult(Fraction(0), None, None)
        if any(_par(x & h) for h in self.hz):
            return none
        A = p[0] & (self.t | self.tdg)
        xrows = self.hx + self.lx
        col = lambda v: sum(_par(v & h) << j for j, h in enumerate(xrows))
        a = {1 << q: col(1 << q) for q in range(n)}
        an = [col(v) for v in self.lz]
        e = [i for i in range(k) if _par(x & self.lz[i])]
        f = sum(_par(z & self.lx[i]) << i for i in range(k))
        virt = {1 << (n + i): (an[i], -self.sigma[i]) for i in e if self.sigma[i]}

        def tw(v: int) -> int:
            s = (v & self.t).bit_count() - (v & self.tdg).bit_count()
            return s + sum(sg for b, (_, sg) in virt.items() if v & b)

        def kernel(with_virtual: bool) -> list[int]:
            sp = _Span()
            for q in _bits(A):
                sp.add(a[1 << q], 1 << q)
            if with_virtual:
                for b, (vec, _) in virt.items():
                    sp.add(vec, b)
            return sp.kernel

        w0 = kernel(False)
        rad = _radical(w0)
        got = _solve([(h & A, _par(z & h)) for h in self.hx] + [(v, tw(v) // 2 & 1) for v in rad], A)
        if got is None:
            return none
        ws, basis = got
        acc = _pow2(len(basis) + len(rad) - A.bit_count())
        w0 = kernel(True)
        rad = _radical(w0)
        sp = _Span()
        for q in _bits(A):
            sp.add(a[1 << q], 1 << q)
        for b, (vec, _) in virt.items():
            sp.add(vec, b)
        for i in range(k):
            sp.add(an[i], 1 << (n + k + i))
        rest, sol = sp.reduce(col(ws))
        if rest:
            raise AssertionError("no logical class")
        ker = sp.kernel
        got = _solve([(sum(_par(v & u) << j for j, u in enumerate(ker)), tw(v) // 2 & 1 ^ _par(v & sol))
                      for v in rad], (1 << len(ker)) - 1)
        if got is None:
            raise AssertionError("empty class set")
        c0 = (sol ^ _xor(ker, got[0])) >> (n + k)
        cb = _span_basis(_xor(ker, y) >> (n + k) for y in got[1])
        if _pow2(len(w0) + len(rad) - A.bit_count() - len(virt) + len(cb)) != acc:
            raise AssertionError("class probabilities do not sum to the acceptance")
        for i in range(k):
            f ^= _par(ws & self.lx[i]) << i
        s = Sector(acc, 0, c0 ^ f, tuple(cb))
        per = tuple(Fraction(1, 2) if any(b >> i & 1 for b in cb) else Fraction(s.c0 >> i & 1)
                    for i in range(k))
        return FaultResult(acc, 1 - s.class_probability(0) / acc, per, (s,))


def evaluate_fault_configuration(circuit: SourceCircuit | CompiledSource, faults: Iterable[Fault],
                                 ) -> tuple[Fraction, Fraction | None, tuple[Fraction, ...] | None]:
    """(acceptance probability per attempt, conditional infidelity, per-output error), exact Fractions."""
    comp = circuit if isinstance(circuit, CompiledSource) else compile_source(circuit)
    r = comp.evaluate(faults)
    return r.acceptance * comp.ideal_acceptance, r.infidelity, r.per_output
