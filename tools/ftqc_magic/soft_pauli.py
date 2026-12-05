"""Sparse Pauli transfer for the SOFT d3 circuit and two live output cuts.

Exact points and polynomial coefficients use integer pairs in Q(sqrt(2)).
The modular path is available as a diagnostic for denominator and sign checks.
"""

import argparse
import copy
import hashlib
import json
import math
import sys
import re
import time
from pathlib import Path
from fractions import Fraction

import numpy as np

# Pauli masks use at most 15 bits. This table also works on NumPy 1.x.
_POPCOUNT = np.array([int(i).bit_count() for i in range(1 << 15)], dtype=np.int16)


def read_circuit(path):
    operations = []
    detectors = []
    observables = []
    count = locations = 0
    for line in path.read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        match = re.fullmatch(r"([A-Z_0-9]+)(?:\(([^)]*)\))?(?: (.*))?", line)
        if not match:
            raise ValueError(line)
        name, param, rest = match.groups()
        tokens = (rest or "").split()
        if name in ("QUBIT_COORDS", "SHIFT_COORDS", "TICK"):
            continue
        if name in ("OBSERVABLE_INCLUDE", "DETECTOR"):
            if name == "OBSERVABLE_INCLUDE" and param != "0":
                raise ValueError("only one logical observable supported")
            indices = []
            for token in tokens:
                offset = re.fullmatch(r"rec\[(-\d+)\]", token)
                if not offset or count + int(offset[1]) < 0:
                    raise ValueError(line)
                indices.append(count + int(offset[1]))
            (detectors if name == "DETECTOR" else observables).append(indices)
            continue
        if name == "MPP":
            if param is not None:
                raise ValueError(line)
            for token in tokens:
                xmask = zmask = 0
                for term in token.split("*"):
                    axis, q = term[0], int(term[1:])
                    if (
                        q < 0
                        or q >= 15
                        or axis not in "XYZ"
                        or (xmask | zmask) >> q & 1
                    ):
                        raise ValueError(line)
                    xmask |= int(axis in "XY") << q
                    zmask |= int(axis in "YZ") << q
                operations.append((name, (xmask, zmask), count))
                count += 1
            continue
        noisy = name in ("X_ERROR", "Z_ERROR", "DEPOLARIZE1", "DEPOLARIZE2", "M", "MX")
        if noisy and param not in ("0.001", None):
            raise ValueError(f"Unexpected physical channel parameter in {line}")
        if not noisy and param is not None:
            raise ValueError(line)
        if name not in (
            "R",
            "RX",
            "CX",
            "T",
            "T_DAG",
            "DEPOLARIZE1",
            "DEPOLARIZE2",
            "X_ERROR",
            "Z_ERROR",
            "M",
            "MX",
        ):
            raise ValueError(line)
        args = list(map(int, tokens))
        arity = 2 if name in ("CX", "DEPOLARIZE2") else 1
        if len(args) % arity:
            raise ValueError(line)
        for j in range(0, len(args), arity):
            if any(q < 0 or q >= 15 for q in args[j : j + arity]):
                raise ValueError("d3 runner supports up to 15 qubits")
            operations.append(
                (
                    name,
                    tuple(args[j : j + arity]),
                    count if name in ("M", "MX") else None,
                )
            )
            if name in ("M", "MX"):
                if param is None:
                    raise ValueError("physical measurement noise missing")
                count += 1
            if noisy:
                if param is None:
                    raise ValueError("physical noise rate missing")
                locations += 1

    # Solve the actual homogeneous binary parity checks, independently of detector names.
    rows = []
    for group in detectors:
        row = 0
        for index in group:
            row ^= 1 << index
        rows.append(row)
    for col in range(count):
        pivot = next(
            (
                i
                for i, row in enumerate(rows)
                if row >> col & 1
                and row.bit_length() - 1 >= col
                and row & ((1 << col) - 1) == 0
            ),
            None,
        )
        if pivot is not None:
            value = rows[pivot]
            for i in range(len(rows)):
                if i != pivot and rows[i] >> col & 1:
                    rows[i] ^= value
    if any(row & (row - 1) for row in rows) or len(set(rows) - {0}) != count - 1:
        raise ValueError("acceptance must fix all but one readout to zero")
    free = next(i for i in range(count) if 1 << i not in rows)
    if sum(i == free for group in observables for i in group) % 2 != 1:
        raise ValueError("accepted observable must equal the remaining readout")
    # A measured qubit may be traced immediately only if no future gate uses it before reset.
    for i, (op, args, record) in enumerate(operations):
        if op not in ("M", "MX"):
            continue
        q = args[0]
        for later, targets, _ in operations[i + 1 :]:
            if later in ("X_ERROR", "Z_ERROR", "DEPOLARIZE1", "DEPOLARIZE2"):
                continue
            active = (
                bool((targets[0] | targets[1]) >> q & 1)
                if later == "MPP"
                else q in targets
            )
            if active:
                if later not in ("R", "RX"):
                    raise ValueError("cannot destructively eliminate this measurement")
                break
    if not any(name == "MPP" and record == free for name, _, record in operations):
        raise ValueError(
            "expected the free readout to be terminal joint Pauli measurement"
        )
    return operations, free, locations


class Transfer:
    """Column j is [p^j]Tr(P rho) at the current circuit cut, modulo prime."""

    def __init__(self, order, prime, point=None):
        self.prime, self.order, self.point = prime, order, point
        self.inv2 = pow(2, -1, prime)
        if prime % 8 != 7 or prime > 1_500_000_000:
            raise ValueError("need prime = 7 mod 8 and vector products within int64")
        self.inv_sqrt = pow(pow(2, (prime + 1) // 4, prime), -1, prime)
        if self.inv_sqrt**2 * 2 % prime != 1:
            raise ValueError("no inverse square root")
        # All wires are explicitly prepared before their first gate. Validation is below.
        self.x = np.array([0], dtype=np.uint32)
        self.z = np.array([0], dtype=np.uint32)
        self.v = np.zeros((1, order + 1), dtype=np.int64)
        self.v[0, 0] = 1
        self.peak_rows = 1

    def norm(self, values):
        return values % self.prime

    def half(self, values):
        return values * self.inv2 % self.prime

    def split_t(self, values, active):
        w = values[active] * self.inv_sqrt % self.prime
        values[active] = w
        return w

    def apply_noise(self, values, active, denom):
        slope = (-(denom + 1) * pow(denom, -1, self.prime)) % self.prime
        self.linear(values, active, slope)

    def reduce(self, x, z, v):
        if not len(x):
            self.x, self.z, self.v = x, z, v
            return
        keys = (x << 15) | z
        permutation = np.argsort(keys, kind="stable")
        keys, v = keys[permutation], v[permutation]
        starts = np.r_[0, np.flatnonzero(keys[1:] != keys[:-1]) + 1]
        if len(starts) != len(keys):
            v = self.norm(np.add.reduceat(v, starts, axis=0))
            keys = keys[starts]
        keep = np.any(v != 0, axis=1)
        self.x, self.z, self.v = keys[keep] >> 15, keys[keep] & 32767, v[keep]
        self.peak_rows = max(self.peak_rows, len(self.x))

    def linear(self, v, active, slope):
        a = v[active]
        if self.point is None:
            v[active, 1:] = (a[:, 1:] + a[:, :-1] * slope) % self.prime
        else:
            v[active] = a * ((1 + slope * self.point) % self.prime) % self.prime

    def apply(self, op, args, outcome=0):
        x, z, v = self.x, self.z, self.v
        p = self.prime
        mask = 1 << args[0] if op != "MPP" else 0
        if op in ("X_ERROR", "Z_ERROR", "DEPOLARIZE1", "DEPOLARIZE2"):
            if op == "DEPOLARIZE2":
                mask |= 1 << args[1]
            target = {"X_ERROR": z, "Z_ERROR": x}.get(op)
            if target is None:
                target = x | z
            denom = {"DEPOLARIZE1": 3, "DEPOLARIZE2": 15}.get(op, 1)
            self.apply_noise(v, (target & mask) != 0, denom)
        elif op == "CX":
            c, t = args
            xc, z_t = (x >> c) & 1, (z >> t) & 1
            sign = xc & z_t & (1 ^ (x >> t) ^ (z >> c))
            v[sign != 0] = self.norm(-v[sign != 0])
            self.x = x ^ (xc << t)
            self.z = z ^ (z_t << c)
        elif op in ("R", "RX"):
            keep = ((x | z) & mask) == 0
            x, z, v = x[keep], z[keep], v[keep]
            self.x = np.r_[x, x | (mask if op == "RX" else 0)]
            self.z = np.r_[z, z | (mask if op == "R" else 0)]
            self.v = np.concatenate((v, v))
        elif op in ("T", "T_DAG"):
            active = (x & mask) != 0
            w = self.split_t(v, active)
            minus = ((z[active] & mask) != 0) ^ (op == "T_DAG")
            w[minus] = self.norm(-w[minus])
            self.reduce(
                np.r_[x, x[active]], np.r_[z, z[active] ^ mask], np.concatenate((v, w))
            )
        elif op in ("M", "MX"):
            keep = ((z if op == "MX" else x) & mask) == 0
            x, z, v = x[keep], z[keep], v[keep]
            self.apply_noise(v, ((x | z) & mask) != 0, 1)
            clear = np.uint32(32767 ^ mask)
            self.reduce(x & clear, z & clear, self.half(v))
        elif op == "MPP":
            a, b = args
            # i^(popcount(x&z)) X^x Z^z is the Hermitian Pauli convention.
            parity = lambda t: _POPCOUNT[t] & 1
            keep = (parity(x & b) ^ parity(z & a)) == 0
            x, z, v = x[keep], z[keep], v[keep]
            if (
                outcome is None
            ):  # nonselective measurement, decohere across its two eigenspaces
                self.x, self.z, self.v = x, z, v
                return
            exp = (
                _POPCOUNT[x & z].astype(np.int32)
                + (a & b).bit_count()
                - _POPCOUNT[(x ^ a) & (z ^ b)]
                + 2 * parity(z & a)
            )
            sign = ((exp % 4) == 2) ^ bool(outcome)
            v = self.half(v)
            w = v.copy()
            w[sign] = self.norm(-w[sign])
            self.reduce(np.r_[x, x ^ a], np.r_[z, z ^ b], np.concatenate((v, w)))
        else:
            raise ValueError(op)


class ExactPoint(Transfer):
    """Entries are (a+b*sqrt(2))/D, with one positive D for the whole cut."""

    def __init__(self, value):
        super().__init__(0, 1000000007)
        self.v = np.array([[1, 0]], dtype=object)
        self.value = value
        self.denominator = 1

    def norm(self, values):
        return values

    def half(self, values):
        self.denominator *= 2
        return values

    def split_t(self, values, active):
        # (a+b sqrt(2))/sqrt(2)=(2b+a sqrt(2))/2.
        w = values[active, ::-1].copy()
        w[:, 0] *= 2
        values[~active] *= 2
        values[active] = w
        self.denominator *= 2
        return w

    def apply_noise(self, values, active, denom):
        if not np.any(active):
            return
        multiplier = 1 - Fraction(denom + 1, denom) * self.value
        values[active] *= multiplier.numerator
        values[~active] *= multiplier.denominator
        self.denominator *= multiplier.denominator


class ExactSeries(ExactPoint):
    """Exact bounded-degree polynomials in p with Q(sqrt(2)) coefficients.

    Pack t=p/15 into large binary digit blocks. Computing at t=2^w modulo
    2^(w(K+1)) discards orders above K without evaluating a series tail.
    """

    def __init__(self, degree, locations, halvings):
        super().__init__(Fraction(0))
        self.degree = degree
        self.halvings = halvings
        self.bound = (
            max(
                math.comb(locations, j) * 30**j
                for j in range(min(locations, degree) + 1)
            )
            << halvings
        )
        self.width = self.bound.bit_length() + 2
        self.mask = (1 << (self.width * (degree + 1))) - 1

    def norm(self, values):
        return values & self.mask

    def apply_noise(self, values, active, denom):
        if np.any(active):
            current = values[active]
            # The depolarising eigenvalue on support is 1-(d+1)p/d.
            slope = 15 * (denom + 1) // denom
            values[active] = (current - ((current * slope) << self.width)) & self.mask

    def unpack(self, value):
        value = int(value) & self.mask
        result = []
        base = 1 << self.width
        for j in range(self.degree + 1):
            coefficient = (value + base // 2) % base - base // 2
            if abs(coefficient) > self.bound or self.denominator > 1 << self.halvings:
                raise ArithmeticError("packed polynomial exceeded proved bound")
            value = (value - coefficient) // base
            result.append(str(Fraction(coefficient, self.denominator * 15**j)))
        return result


def evaluate(
    path,
    order,
    prime,
    point,
    progress=False,
    exact=False,
    series=False,
    return_fractions=False,
):
    if order < 0 or exact and not 0 <= point <= 1:
        raise ValueError("invalid truncation or physical noise probability")
    operations, free, locations = read_circuit(path)
    prepared = set()
    for op, args, _ in operations:
        if op in ("R", "RX"):
            prepared.add(args[0])
        elif op not in ("X_ERROR", "Z_ERROR", "DEPOLARIZE1", "DEPOLARIZE2", "MPP"):
            if any(q not in prepared for q in args):
                raise ValueError("uninitialized live wire")
        elif op == "MPP" and any(
            (args[0] | args[1]) >> q & 1 and q not in prepared for q in range(15)
        ):
            raise ValueError("uninitialized wire in MPP")
    if series:
        halvings = sum(
            op in ("T", "T_DAG", "M", "MX", "MPP") for op, _, _ in operations
        )
        sim = ExactSeries(order, locations, halvings)
    else:
        sim = ExactPoint(point) if exact else Transfer(order, prime, point)
    i = 0
    while operations[i][2] != free:
        op, args, _ = operations[i]
        sim.apply(op, args)
        if progress and i % 50 == 0:
            print(i, len(sim.x), flush=True)
        i += 1
    outputs = {}
    for channel, outcome in [("A", None), ("B", 1)]:
        end = copy.deepcopy(sim)
        end.apply("MPP", operations[i][1], outcome)
        for op, args, _ in operations[i + 1 :]:
            end.apply(op, args)
        ident = end.v[(end.x | end.z) == 0]
        if series:
            pair = ident[0] if len(ident) else [0, 0]
            outputs[channel] = [end.unpack(k) for k in pair]
        elif exact:
            pair = ident[0] if len(ident) else [0, 0]
            values = [Fraction(int(k), end.denominator) for k in pair]
            outputs[channel] = values if return_fractions else [str(k) for k in values]
        else:
            outputs[channel] = ident[0].tolist() if len(ident) else [0] * (order + 1)
    return {
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "raw_locations": locations,
        "peak_rows": sim.peak_rows,
        "ring_modulus": None if exact or series else prime,
        "point": str(point) if exact else point,
        (
            "sqrt2_pair"
            if exact
            else "ordinary_p_sqrt2_pair"
            if series
            else "ordinary_p"
        ): outputs,
    }


def exact_point(circuit_path, p):
    """Return (Pr[accepted], Pr[accepted and wrong]) as exact Fractions.

    The caller binds the circuit digest and the physical meaning of the cut.
    The circuit must use the supported gate subset and have one free readout
    on acceptance. Nonzero sqrt(2) components refuse this rational-only API.
    """
    if not isinstance(p, (int, Fraction)) or isinstance(p, bool):
        raise TypeError("p must be an exact integer or Fraction")
    result = evaluate(
        Path(circuit_path),
        0,
        1000000007,
        Fraction(p),
        exact=True,
        return_fractions=True,
    )
    (a, ar), (b, br) = (result["sqrt2_pair"][key] for key in ("A", "B"))
    if ar or br:
        raise ValueError("at least one result has an irrational sqrt(2) coefficient")
    if not 0 <= b <= a <= 1:
        raise ArithmeticError("computed probabilities violate 0 <= B <= A <= 1")
    return a, b


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("circuit", type=Path)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--prime", type=int, default=1000000007)
    parser.add_argument("--point", type=int)
    parser.add_argument("--progress", action="store_true")
    parser.add_argument("--exact-point", type=Fraction)
    parser.add_argument("--exact-series", action="store_true")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(100000)
    args = parser.parse_args()
    t = time.monotonic()
    result = evaluate(
        args.circuit,
        args.order,
        args.prime,
        args.exact_point if args.exact_point is not None else args.point,
        args.progress,
        args.exact_point is not None,
        args.exact_series,
    )
    print(json.dumps(dict(result, seconds=time.monotonic() - t)))
