"""A causal d3 color-to-surface preparation with an exact framed projector."""

from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re

from ftqc_decoders.decimal_bounds import (
    fraction_to_outward_strs,
    parse_exact_probability,
)
from .soft_factory import CIRCUITS, _ratio

ROOT = Path(__file__).resolve().parent
ESCAPE_PINS = {
    3: "a53254f35270523d0db55ad7a67336d3c9e319fa5cbfcaf0de4c7df45385999c",
    5: "5aa8b00d0d8cd70d95c03f735aed7355eeaf394c7eb132def98fd83b297c19ad",
}
FRAMES_SHA = "6389f3b48a2d03699ba1d293a3c12ff9e800186c106566e0b36c4be5c2720cb6"
PREFIX_SHA = "6210d3c43ec318e3dec6fb2ea15499abe7e3ed8dbc968e00658f2fbd94d6329e"
PHYSICAL = ("R", "RX", "M", "MX", "CX")
NOISE = ("DEPOLARIZE1", "DEPOLARIZE2", "Z_ERROR", "X_ERROR")
SITES = (0, 3, 7, 9, 10, 12, 13)
DEST = (257, 242, 241, 227, 31, 1, 15)
FACES = ((0, 3, 7, 10), (3, 7, 9, 12), (7, 10, 12, 13))


def pinned(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"changed physical evidence: {path.name}")
    return data.decode()


def _coords(text):
    return {
        int(q): (int(x), int(y))
        for x, y, q in re.findall(r"QUBIT_COORDS\((\d+), (\d+)\) (\d+)", text)
    }


def mask(sites):
    return sum(1 << q for q in sites)


def pullback(ops, row, axis, seed=241):
    """Signed adjoint on one flow, including every indicated record bit.

    For a diagonal-in-measurement Pauli, the signed sum of outcomes
    multiplies by the measured operator. An anticommuting Pauli vanishes.
    Reset takes the expectation on the fresh qubit, then traces that wire.
    """
    x = mask(row["output_qubits"]) if axis == "X" else 0
    z = mask(row["output_qubits"]) if axis == "Z" else 0
    negative = row["invert"]
    bits = set(row["visible_rec_zero_based"])
    for gate, qs, record in reversed(ops):
        if gate == "CX":
            c, t = qs
            xc, zt, xt, zc = (x >> c) & 1, (z >> t) & 1, (x >> t) & 1, (z >> c) & 1
            negative ^= bool(xc & zt & (1 ^ xt ^ zc))
            x ^= xc << t
            z ^= zt << c
        else:
            bit = 1 << qs[0]
            test_x = gate in ("MX", "RX")
            if (z if test_x else x) & bit:
                raise ValueError("annihilated Pauli in signed flow")
            if gate in ("RX", "R"):
                x &= ~bit
                z &= ~bit
            elif record in bits:
                bits.remove(record)
                if test_x:
                    x ^= bit
                else:
                    z ^= bit
    target = 0 if seed is None else 1 << seed
    if bits or negative or (x, z) != ((target, 0) if axis == "X" else (0, target)):
        raise ValueError("incorrect signed boundary flow")


def _span(rows):
    result = {0}
    for row in rows:
        result.update([v ^ row for v in result])
    return result


def seam_schedule(source_coords, moves, phase="S_DAG"):
    """Price the orientation and every operation on the transported data."""
    phase_exponent = {"S": 2, "S_DAG": 6}[phase]
    words = _span(mask(face) for face in FACES)
    for word in words:
        # U maps |w> and |complement w> with relative phase +i.
        if (phase_exponent * (7 - 2 * word.bit_count())) % 8 != 2:
            raise ValueError("seam phase would deliver a different magic state")
    carriers = [source_coords[q] for q in SITES]
    stationary = [q for q in carriers if all(q != a for a, b in moves)]
    layers = [[[phase, site] for site in carriers]]
    for reverse in (False, True, False):
        layers.append(
            [["CX", b, a] if reverse else ["CX", a, b] for a, b in moves]
            + [["I", site] for site in stationary]
        )
    return layers


def transfer_witness(distance, source):
    filename = f"lattice-surgery-error-detection-3-to-{distance}.stim"
    raw = pinned(ROOT / "msc_ls" / filename, ESCAPE_PINS[distance])
    witness = json.loads(pinned(ROOT / "msc_ls/frames.json", FRAMES_SHA))[filename]
    lines = raw.splitlines()[: witness["cut_after_line"]]
    enc = lines.index("RX 241 227 31 257")
    ops = []
    ticks = 0
    rec = 0
    active = set()
    busy = set()
    charged = Counter()
    charge_tick = []
    noise = []
    coords = {q: ((x + y) // 2, (x - y) // 2) for q, (x, y) in _coords(raw).items()}
    for i, line in enumerate(lines):
        head, *ts = line.split()
        g = head.split("(")[0]
        if g == "TICK":
            if sorted(charge_tick) != list(range(450)):
                raise ValueError("incomplete physical tick coverage")
            charge_tick.clear()
            busy.clear()
            ticks += 1
        if g in NOISE:
            if head != g + "(0.001)":
                raise ValueError("unexpected source probability")
            ids = list(map(int, ts))
            charge_tick += ids
            width = 2 if g == "DEPOLARIZE2" else 1
            noise.extend((g, ids[k : k + width]) for k in range(0, len(ids), width))
        if g not in PHYSICAL:
            continue
        qs = list(map(int, ts))
        # In the proof harness alone, the reference Steane encoder embeds
        # an arbitrary seed. In the physical layout SOFT supplies that block.
        in_encoder = enc <= i < enc + 3
        if i < enc and set(qs) & set(DEST):
            raise ValueError("preamble touches Steane data")
        if not in_encoder:
            if len(set(qs)) != len(qs) or busy.intersection(qs):
                raise ValueError("overlapping gates")
            busy.update(qs)
        active.update(qs)
        if i == enc:
            qs.remove(241)
        width = 2 if g == "CX" else 1
        for k in range(0, len(qs), width):
            sites = qs[k : k + width]
            if g == "CX" and not in_encoder:
                a, b = (coords[q] for q in sites)
                if sum(abs(u - v) for u, v in zip(a, b)) != 1:
                    raise ValueError("nonlocal CX")
            ops.append((g, sites, rec if g in ("MX", "M") else None))
            rec += g in ("M", "MX")
    if rec != witness["visible_measurements"] or ticks != 30 or charge_tick:
        raise ValueError("changed causal cut")
    for g, qs in noise:
        if active.intersection(qs):
            charged[g] += 1

    # Derive the input-code isometry by propagating the encoder's two
    # classical CSS supports and its independent stabilizer generators.
    pairs = list(map(int, lines[enc + 2].split()[1:]))
    mapping = dict(zip(SITES, DEST))
    span = _span(mask(mapping[q] for q in face) for face in FACES)
    for axis, ancillas in (("X", (227, 31, 257)), ("Z", (1, 242, 15))):

        def encode(site):
            value = 1 << site
            for c, t in zip(pairs[::2], pairs[1::2]):
                a, b = (c, t) if axis == "X" else (t, c)
                value ^= ((value >> a) & 1) << b
            return value

        if (
            _span(encode(q) for q in ancillas) != span
            or encode(241) ^ mask(DEST) not in span
        ):
            raise ValueError("Steane source basis mismatch")
    source_coords = {q: (5 - x, 1 - y) for q, (x, y) in _coords(source).items()}
    moves = [
        (source_coords[q], coords[mapping[q]])
        for q in SITES
        if source_coords[q] != coords[mapping[q]]
    ]
    if (
        len(moves) != 4
        or len({xy for pair in moves for xy in pair}) != 8
        or any(sum(abs(u - v) for u, v in zip(a, b)) != 1 for a, b in moves)
    ):
        raise ValueError("invalid parallel transfer SWAPs")
    seam = seam_schedule(source_coords, moves)
    frames = witness["flows"]
    for key, row in frames.items():
        pullback(ops, row, key[0], 241 if key in ("X", "Z") else None)
    # Independent commuting stabilizers must fix the whole output code.
    # Binary elimination preserves rank without enumerating the stabilizer group.
    for axis in ("X", "Z"):
        rows = [
            mask(r["output_qubits"])
            for k, r in frames.items()
            if k.startswith(axis) and k != axis
        ]
        if not rows:
            raise ValueError("missing code generators")
        pivots = {}
        for row in rows:
            while row:
                i = row.bit_length() - 1
                if i not in pivots:
                    pivots[i] = row
                    break
                row ^= pivots[i]
            if not row:
                raise ValueError("dependent stabilizer")
    if len(frames) != distance**2 + 1:
        raise ValueError("incomplete output frame")
    used = set(source_coords.values()) | {coords[q] for q in active}
    box = [(min(v[i] for v in used), max(v[i] for v in used)) for i in (0, 1)]
    return dict(
        surface_distance=distance,
        transfer_sha256=ESCAPE_PINS[distance],
        flow_table=frames,
        visible_transfer_measurements=rec,
        mesh_box=box,
        rectangle_sites=(1 + box[0][1] - box[0][0]) * (1 + box[1][1] - box[1][0]),
        source_to_surface_swaps=moves,
        transfer_channels=dict(charged),
        seam_layers=seam,
        seam_locations=sum(len(layer) for layer in seam),
        target_frame="Pauli correction signs relative to each output stabilizer and X/Z logical in flow_table",
        attempt_ticks=39 + 1 + 3 + ticks,
    )


def surface_receipt(spec):
    if set(spec) != {"kind", "distance", "p"} or spec["kind"] != "soft-surface":
        raise ValueError("expected soft-surface, distance and p")
    d = spec["distance"]
    if type(d) is not int or d not in ESCAPE_PINS:
        raise ValueError("surface transfer distance must be 3 or 5")
    try:
        from .soft_pauli import exact_point
        from .soft_moments import prefix as physical_prefix, joint_overlaps
    except ModuleNotFoundError as exc:
        raise ValueError("physical SOFT replay requires NumPy") from exc
    p = parse_exact_probability(spec["p"])
    fname, digest, _ = CIRCUITS["reference"]
    path = ROOT / "wan_zapirain" / fname
    source = pinned(path, digest)
    transfer = transfer_witness(d, source)
    moments, acc, _ = physical_prefix(p)
    code, wrong = exact_point(path, p)
    if not 0 < acc <= 1 or not 0 <= wrong <= code <= acc:
        raise ValueError("invalid causal conditioning")
    fin = (code - wrong) / acc
    m = sum(transfer["transfer_channels"].values()) + transfer["seam_locations"]
    fault_free_lower = fin * (1 - p) ** m
    lower, upper, blocks = joint_overlaps(d, moments, p)
    from .soft_histogram import PINS as HISTOGRAMS, contract_histogram

    fidelity, radical = contract_histogram(d, p, moments, ROOT / "msc_ls")
    if radical or not max(fault_free_lower, lower) <= fidelity <= upper:
        raise ArithmeticError("independent encoded-overlap bounds disagree")
    return dict(
        schema="ftqc-soft-surface-2",
        source_sha256=digest,
        p=str(p),
        physical_model="SOFT and msc-ls independent common-rate circuit channels",
        acceptance="SOFT physical prefix flags only; accept all transfer records and track signed frame",
        acceptance_hex=_ratio(acc),
        acceptance_lower=fraction_to_outward_strs(acc, 40)[0],
        input_encoded_overlap_lower=fraction_to_outward_strs(fin, 40)[0],
        fault_free_overlap_lower=fraction_to_outward_strs(fault_free_lower, 40)[0],
        histogram_sha256=HISTOGRAMS[d][0],
        encoded_overlap_hex=_ratio(fidelity),
        block_overlap_interval=[
            fraction_to_outward_strs(lower, 40)[0],
            fraction_to_outward_strs(upper, 40)[1],
        ],
        encoded_overlap_interval=[
            fraction_to_outward_strs(fidelity, 40)[0],
            fraction_to_outward_strs(fidelity, 40)[1],
        ],
        projector_blocks=blocks,
        output_encoded_infidelity_lower=fraction_to_outward_strs(1 - fidelity, 40)[0],
        output_encoded_infidelity_upper=fraction_to_outward_strs(1 - fidelity, 40)[1],
        extra_fault_locations=m,
        output=transfer,
        endpoint="framed rotated surface T at transfer cut, before additional storage or consumer",
        competition_ccz=False,
    )
