"""Exact signed Pauli moments for the SOFT -> live surface transfer.

Requires the sibling ftqc_magic package on PYTHONPATH. No Stim dependency.
"""

from collections import Counter
from fractions import Fraction as Q
import itertools
import json

from .soft_escape import DEST, ESCAPE_PINS, FRAMES_SHA, PREFIX_SHA, ROOT, SITES, pinned
from .soft_pauli import ExactPoint, read_circuit


def mask(qs):
    return sum(1 << q for q in qs)


# (x, z, exponent of i in canonical X^x Z^z order, parity of record bits).
IDENTITY = (0, 0, 0, 0)


def mul(a, b):
    x, z, k, r = a
    u, v, l, s = b
    return x ^ u, z ^ v, (k + l + 2 * (z & u).bit_count()) % 4, r ^ s


def record_op(axis, row):
    q = mask(row["output_qubits"])
    return (
        q if axis == "X" else 0,
        q if axis == "Z" else 0,
        2 * int(row["invert"]),
        mask(row["visible_rec_zero_based"]),
    )


def prefix(p):
    path = ROOT / "wan_zapirain/d3-prefix-with-diagnostic.stim"
    pinned(path, PREFIX_SHA)
    ops, free, locations = read_circuit(path)
    assert ops[-1] == ("MPP", (1 << 7, 0), free)
    sim = ExactPoint(p)
    for g, qs, _ in ops[:-1]:
        assert g != "MPP"
        sim.apply(g, qs)
    assert all(not int(v) for v in (sim.x | sim.z) & (32767 ^ mask(SITES)))
    moments = {
        (int(x), int(z)): tuple(map(int, v)) for x, z, v in zip(sim.x, sim.z, sim.v)
    }
    assert moments[0, 0][1] == 0 and moments[0, 0][0] > 0
    return moments, Q(moments[0, 0][0], sim.denominator), locations


def load_suffix(distance):
    fname = f"lattice-surgery-error-detection-3-to-{distance}.stim"
    raw = pinned(ROOT / "msc_ls" / fname, ESCAPE_PINS[distance])
    frame = json.loads(pinned(ROOT / "msc_ls/frames.json", FRAMES_SHA))[fname]
    lines = raw.splitlines()[: frame["cut_after_line"]]
    assert lines[-1] == "TICK" and lines.count("TICK") == 30
    enc = lines.index("RX 241 227 31 257")
    assert lines[enc : enc + 3] == [
        "RX 241 227 31 257",
        "R 1 242 15",
        "CX 241 242 241 15 227 241 257 1 31 15 227 242 31 1 257 15 227 1 31 241 257 242",
    ]
    operations = []
    # A private name for each pre-SWAP carrier moving to an unused site.
    # After resolving the physical suffix we explicitly check only DEST survives.
    original = tuple(
        (500 + q) if q in (0, 3, 10, 12) else d for q, d in zip(SITES, DEST)
    )
    moving = [(a, b) for a, b in zip(original, DEST) if a != b]
    stationary = mask(a for a, b in zip(original, DEST) if a == b)
    operations.extend([("S_DAG", mask(original)), ("DEPOLARIZE1", mask(original))])
    for reverse in (False, True, False):
        for a, b in moving:
            c, t = (b, a) if reverse else (a, b)
            operations.extend(
                [("CX", (1 << c, 1 << t)), ("DEPOLARIZE2", (1 << c) | (1 << t))]
            )
        operations.append(("DEPOLARIZE1", stationary))
    operations.append(("PORT", mask(DEST)))
    rec = 0
    for i, line in enumerate(lines):
        head, *targets = line.split()
        gate = head.split("(")[0]
        if gate in ("QUBIT_COORDS", "DETECTOR", "TICK") or enc <= i < enc + 3:
            continue
        qs = list(map(int, targets))
        if gate in ("DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Z_ERROR"):
            assert head == gate + "(0.001)" and len(qs) == len(set(qs))
        if gate in ("CX", "DEPOLARIZE2"):
            assert len(qs) % 2 == 0
            for c, t in zip(qs[::2], qs[1::2]):
                operations.append(
                    (gate, (1 << c, 1 << t) if gate == "CX" else (1 << c) | (1 << t))
                )
        elif gate in ("M", "MX"):
            assert head == gate
            for q in qs:
                operations.append((gate, (1 << q, 1 << rec)))
                rec += 1
        elif gate in ("R", "RX", "DEPOLARIZE1", "Z_ERROR", "X_ERROR"):
            operations.append((gate, mask(qs)))
        else:
            raise ValueError(line)
    assert rec == frame["visible_measurements"]
    return tuple(reversed(operations)), original, frame


def pullback(op, reverse, source):
    x, z, k, bits = op
    flips = one = two = 0
    for g, arg in reverse:
        if g == "CX":
            c, t = arg
            if x & c:
                x ^= t
            if z & t:
                z ^= c
        elif g == "DEPOLARIZE1":
            one += ((x | z) & arg).bit_count()
        elif g == "DEPOLARIZE2":
            two += bool((x | z) & arg)
        elif g == "X_ERROR":
            flips += (z & arg).bit_count()
        elif g == "Z_ERROR":
            flips += (x & arg).bit_count()
        elif g in ("M", "MX"):
            q, r = arg
            if (x if g == "M" else z) & q:
                return None
            if bits & r:
                bits ^= r
                if g == "M":
                    z ^= q
                else:
                    x ^= q
        elif g in ("RX", "R"):
            if (z if g == "RX" else x) & arg:
                return None
            x &= ~arg
            z &= ~arg
        elif g == "S_DAG":
            k += (x & arg).bit_count()
            z ^= x & arg
        elif g == "PORT":
            assert not (x | z) & ~arg and not bits
        else:
            raise ValueError(g)
    assert not (x | z) & ~mask(source) and not bits
    herm_phase = (k - (x & z).bit_count()) % 4
    assert herm_phase in (0, 2)

    def rename(v):
        return mask(q for q, site in zip(SITES, source) if v & (1 << site))

    return rename(x), rename(z), 1 if herm_phase == 0 else -1, flips, one, two


def build_blocks(distance):
    reverse, source, frame = load_suffix(distance)
    rows = frame["flows"]
    ops = {name: record_op(name[0], row) for name, row in rows.items()}
    lx = ops.pop("X")
    lz = ops.pop("Z")
    ly = mul((0, 0, 1, 0), mul(lx, lz))
    groups = [list(ops)[i : i + 8] for i in range(0, len(ops), 8)]
    blocks = []
    for group_idx, names in enumerate(groups):
        logicals = (IDENTITY, lx, ly) if group_idx == 0 else (IDENTITY,)
        terms = Counter()
        for subset in itertools.product((0, 1), repeat=len(names)):
            stab = IDENTITY
            for include, name in zip(subset, names):
                if include:
                    stab = mul(stab, ops[name])
            for j, log in enumerate(logicals):
                row = pullback(mul(stab, log), reverse, source)
                if row is None:
                    continue
                x, z, sign, f, n1, n2 = row
                terms[x, z, f, n1, n2, j != 0] += sign
        blocks.append((names, group_idx == 0, terms))
    return blocks


def value(block, moments, p):
    names, magic, terms = block
    factors = (1 - 2 * p, 1 - 4 * p / 3, 1 - 16 * p / 15)
    maxima = [max(k[j] for k in terms) for j in (2, 3, 4)]
    powers = [
        [q.numerator**i * q.denominator ** (m - i) for i in range(m + 1)]
        for q, m in zip(factors, maxima)
    ]
    den = moments[0, 0][0] * 2 ** (len(names) + magic + 1)
    for q, m in zip(factors, maxima):
        den *= q.denominator**m
    A = B = 0
    for (x, z, f, n1, n2, logical), mult in terms.items():
        a, b = moments.get((x, z), (0, 0))
        a, b = (2 * b, a) if logical else (2 * a, 2 * b)
        weight = mult * powers[0][f] * powers[1][n1] * powers[2][n2]
        A += weight * a
        B += weight * b
    return Q(A, den), Q(B, den)


def joint_overlaps(distance, moments, p):
    """Project the corrected live state onto the chosen output code and T axis."""
    blocks = []
    probabilities = []
    for block in build_blocks(distance):
        probability, radical = value(block, moments, p)
        if radical or not 0 <= probability <= 1:
            raise ArithmeticError("invalid framed projector probability")
        blocks.append(
            {
                "stabilizers": block[0],
                "includes_magic_axis": block[1],
                "pass_hex": [hex(probability.numerator), hex(probability.denominator)],
            }
        )
        probabilities.append(probability)
    lower = max(Q(0), 1 - sum(1 - v for v in probabilities))
    return lower, min(probabilities), blocks
