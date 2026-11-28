"""Two carry stages on a one-excitation register with transversal rail SWAPs."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json

from ftqc_codes.basis import commute_pauli, parse_pauli
from ftqc_codes.gf2 import rank
from ftqc_compose.stochastic import probability
from ftqc_compose.supports import fields
from ftqc_compose.tails import binomial_tail, sci

WIDTH = 32
# Bound the cost of exact rational powers in the receipt evaluator.
MAX_LEVELS = 12
CHECKS = ("+XZZXI", "+IXZZX", "+XIXZZ", "+ZXIXZ")


def fixed_recovery(checks=CHECKS):
    """Return the unique weight-at-most-one correction for each syndrome."""
    check_ops = [parse_pauli(word, 5) for word in checks]
    if len(check_ops) != 4 or rank(x | (z << 5) for x, z, _ in check_ops) != 4:
        raise ValueError("five-qubit code requires four independent checks")
    if any(not commute_pauli(x, y) for x, y in combinations(check_ops, 2)):
        raise ValueError("five-qubit checks must commute")
    table = ["IIIII"] + [None] * 15
    for site in range(5):
        for axis in "XYZ":
            word = "I" * site + axis + "I" * (4 - site)
            error = parse_pauli("+" + word, 5)
            syndrome = sum((not commute_pauli(error, check)) << j for j, check in enumerate(check_ops))
            if table[syndrome] is not None:
                raise ValueError("single-site correction has a syndrome collision")
            table[syndrome] = word
    return table


def route_permutation(destination):
    """Route source i to destination[i] by odd-even sorting on a line."""
    labels = list(destination)
    width = len(labels)
    if not width or any(type(i) is not int for i in labels) or sorted(labels) != list(range(width)):
        raise ValueError("destination must be a permutation of the rail indices")
    rounds = []
    for phase in range(width):
        lefts = [i for i in range(phase % 2, width - 1, 2) if labels[i] > labels[i + 1]]
        for i in lefts:
            labels[i], labels[i + 1] = labels[i + 1], labels[i]
        if lefts:
            rounds.append(lefts)
    if labels != list(range(width)):
        raise ValueError("route failed to realize permutation")
    return rounds


def _plaquette_positions():
    # For a fixed triple (bits 0,1,3), bits 2 and 4 select the corner.
    return [(2*(w & 3) + ((w >> 2) & 1), 2*((w >> 3) & 1) + ((w >> 4) & 1))
            for w in range(WIDTH)]


def _stage_route(stage, bit, layout="line"):
    x, y, z = 1 << (2*stage), 2 << (2*stage), 4 << (2*stage)
    dest = []
    for source in range(WIDTH):
        controls = bool(source & x), bool(source & y)
        carry = any(controls) if bit else all(controls)
        dest.append(source ^ (z if carry else 0))
    if layout == "plaquettes":
        return [[(source, target) for source, target in enumerate(dest) if source < target]]
    if layout != "line":
        raise ValueError("expected line or plaquettes")
    return route_permutation(dest)


def physical_round(matching, width=WIDTH, layout="line"):
    """Expand line left endpoints or plaquette rail pairs into a physical SWAP round."""
    if layout == "line":
        if any(type(i) is not int or not 0 <= i < width - 1 for i in matching):
            raise ValueError("swap outside line")
        edges = [(i, i + 1) for i in matching]
    elif layout == "plaquettes":
        edges = list(matching)
        if any(not isinstance(edge, (list, tuple)) or len(edge) != 2 or
               any(type(q) is not int or not 0 <= q < width for q in edge) for edge in edges):
            raise ValueError("invalid plaquette rail pair")
    else:
        raise ValueError("expected line or plaquettes")
    used = {q for edge in edges for q in edge}
    if len(used) != 2 * len(edges):
        raise ValueError("overlapping swaps")
    idle = [("I", q) for q in range(width) if q not in used]
    forward = [("CX", a, b) for a, b in edges]
    reverse = [("CX", b, a) for a, b in edges]
    return [forward + idle, reverse + idle, forward + idle]


def _round_map(ticks, width, positions=None, axis=None):
    """Read the swap action and fault support from three elementary grid ticks."""
    if len(ticks) != 3:
        raise ValueError("expected three ticks per swap round")
    # A row of this binary matrix gives the input bits contributing to that output.
    rows = [1 << i for i in range(width)]
    incidents = []
    neighbors = [set() for _ in rows]
    for tick in ticks:
        slots = {}
        for k, op in enumerate(tick):
            name, *sites = op
            if any(type(q) is not int or not 0 <= q < width or q in slots for q in sites):
                raise ValueError("invalid sites or duplicate operation on site")
            if name == "CX" and len(sites) == 2:
                c, t = sites
                if positions is None:
                    if abs(c - t) != 1:
                        raise ValueError("expected local CX on line")
                else:
                    cx, cy = positions[c]
                    tx, ty = positions[t]
                    delta = abs(cx - tx), abs(cy - ty)
                    if ((cx//2, cy//2) != (tx//2, ty//2) or
                            delta != ((1, 0) if axis == 0 else (0, 1))):
                        raise ValueError("nonlocal or wrong-axis plaquette edge")
                rows[t] ^= rows[c]
                neighbors[c].add(t)
                neighbors[t].add(c)
            elif name != "I" or len(sites) != 1:
                raise ValueError("expected local CX or idle")
            slots.update((q, k) for q in sites)
        if len(slots) != width:
            raise ValueError("missing physical location")
        incidents.append(slots)
    predecessors = []
    for i, partners in enumerate(neighbors):
        if len(partners) > 1:
            raise ValueError("round couples overlapping swaps")
        pred = next(iter(partners), i)
        if rows[i] != 1 << pred:
            raise ValueError("three physical ticks fail to implement a swap matching")
        predecessors.append(pred)
        # Each joint fault can reach either output of the pair. Every tick of
        # this SWAP must supply exactly one joint location for its two wires.
        for slots in incidents:
            if pred != i and slots[i] != slots[pred]:
                raise ValueError("expected one joint physical location per pair per tick")
    return predecessors, incidents


def _audit(stages, constants, layout="line"):
    if layout not in ("line", "plaquettes"):
        raise ValueError("expected line or plaquettes")
    positions = _plaquette_positions() if layout == "plaquettes" else None
    if positions is not None and len(set(positions)) != WIDTH:
        raise ValueError("physical rail coordinates collide")
    if len(stages) != len(constants) or not 1 <= len(stages) <= 2:
        raise ValueError("expected a routed stage for every supplied constant")
    labels = list(range(WIDTH))
    decoded_rounds = []
    physical_count = 0
    for s, stage in enumerate(stages):
        if positions is not None and len(stage) != 1:
            raise ValueError("expected one matching per plaquette stage")
        for ticks in stage:
            pred, slots = _round_map(ticks, WIDTH, positions, s)
            labels = [labels[j] for j in pred]
            decoded_rounds.append((pred, slots))
            physical_count += sum(map(len, ticks))
        for output, original in enumerate(labels):
            word = original
            for j, bit in enumerate(constants[:s + 1]):
                left = 2*j
                total = bit + ((word >> left) & 1) + ((word >> (left + 1)) & 1)
                word ^= (total // 2) << (left + 2)
            if word != output:
                raise ValueError(f"carry action mismatch after stage {s} on input {original}")

    # Each coordinate gets a separate physical copy of this tape. Within one
    # coordinate a joint CX location can occur in two distinct output-rail cones.
    cones = []
    for output in range(WIDTH):
        q = output
        cone = []
        for r in reversed(range(len(decoded_rounds))):
            pred, incidents = decoded_rounds[r]
            cone.extend((3*r + t, slots[q]) for t, slots in enumerate(incidents))
            q = pred[q]
        cones.append(cone)
    return cones, physical_count


def _bounds(cone_size, p, levels, blocks=WIDTH):
    q = Fraction(sci(1 - (1 - p)**cone_size, 24))
    # The second cover is also valid for correlated local-stochastic locations.
    local_q = min(1, cone_size*p)
    per_level = [sci(q, 24)]
    for _ in range(levels):
        q = Fraction(sci(binomial_tail(5, 1, q), 24))
        local_q = min(1, Fraction(sci(10*local_q**2, 24)))
        per_level.append(sci(q, 24))
    return sci(min(1, blocks*q), 24), per_level, sci(min(1, blocks*local_q), 24)


def rails_result(spec):
    """Bound the two-stage decoded operation at its external one-hot code boundary."""
    fields(spec, "kind", "constants", "levels", "p", "target",
           *(key for key in ("spectators", "layout") if key in spec))
    layout = spec.get("layout", "line")
    if layout not in ("line", "plaquettes"):
        raise ValueError("expected line or plaquettes")
    spectators = spec.get("spectators", 0)
    if type(spectators) is not int or not 0 <= spectators <= 1024:
        raise ValueError("spectators must be an integer between zero and 1024")
    blocks = WIDTH + spectators
    bits = spec["constants"]
    if spec["kind"] != "carry-rails" or not isinstance(bits, list) or len(bits) != 2:
        raise ValueError("expected carry-rails and two constant bits")
    if any(type(b) is not int or b not in (0, 1) for b in bits):
        raise ValueError("expected two integer bits")
    levels = spec["levels"]
    if type(levels) is not int or not 1 <= levels <= MAX_LEVELS:
        raise ValueError(f"carry-rails evaluator supports 1 through {MAX_LEVELS} levels")
    p, target = probability(spec["p"]), probability(spec["target"])
    recovery = fixed_recovery()
    rounds = [_stage_route(s, b, layout) for s, b in enumerate(bits)]
    stages = [[physical_round(matching, layout=layout) for matching in stage] for stage in rounds]
    cones, physical_count = _audit(stages, bits, layout)
    prefix_cones, _ = _audit(stages[:1], bits[:1], layout)
    prefix_upper, _, _ = _bounds(max(map(len, prefix_cones)), p, levels, blocks)
    upper, per_level, local_upper = _bounds(max(map(len, cones)), p, levels, blocks)
    coordinates = 5**levels
    stage_depths = [3*len(stage) for stage in stages]
    depth = sum(stage_depths)
    result = dict(
        status="conditional", scope="two consecutive decoded carry stages on a five-bit one-hot register",
        input_boundary="ideally encoded one-hot input and known frame, arbitrary reference",
        output_boundary="fixed recursive ideal five-qubit recovery, project onto one-hot sector, then inverse isometry; abort flag on complement",
        conclusion="upper bounds half diamond distance to the ideal two-stage output with clear flag",
        internal_recovery=False, constants=bits, levels=levels, p=str(p), target=str(target),
        noise="independent location indicators with rates at most p, arbitrary local Pauli labels",
        checks=list(CHECKS), recovery_by_syndrome=recovery, stage_columns_checked=[WIDTH]*2,
        rail_count=WIDTH, coordinates=coordinates, swap_rounds=rounds, stage_depths=stage_depths,
        cone_sizes=[len(cone) for cone in cones], cone_locations_sha256=sha256(
            json.dumps(cones, separators=(",", ":")).encode()).hexdigest(),
        spectators=spectators, physical_qubits=blocks*coordinates, depth=depth,
        qubit_ticks=blocks*coordinates*depth,
        physical_locations=(physical_count + spectators*depth)*coordinates, per_rail_upper_by_level=per_level,
        upper=upper, upper_sci=sci(Fraction(upper), 5), target_achieved=Fraction(upper) < target,
        local_stochastic_upper=local_upper, stage_one_ideal_decoder_upper=prefix_upper,
    )
    if "layout" in spec:
        result["layout"] = layout
    if layout == "plaquettes":
        result["rail_coordinates"] = _plaquette_positions()
        result["grid_shape_per_coordinate"] = [8, 4]
    return result
