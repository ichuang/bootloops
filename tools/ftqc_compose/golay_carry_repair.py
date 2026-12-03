"""Install a Golay carry circuit and exhibit the information loss of its parity bus."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import hashlib
import json

from ftqc_codes.codes import golay
from ftqc_uncompute.adapters.qiskit_qasm3 import parse_qasm3_with_metadata
from ftqc_uncompute.arith_verify import verify_arithmetic_channel_qasm3
from ftqc_uncompute.ir_kickmix import ANNOTATION_OPS


RECIPE = "golay23-parity-bus-1"
SITE_COUNT = 23
RATE = Fraction(1, 10000)


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


@lru_cache(maxsize=1)
def basis():
    """Produce a systematic generator and one minimum-weight odd logical representative."""
    rows = list(golay().hx)
    rank = 0
    for column in range(SITE_COUNT):
        pivot = next((i for i in range(rank, len(rows)) if rows[i] >> column & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(len(rows)):
            if i != rank and rows[i] >> column & 1:
                rows[i] ^= rows[rank]
        rank += 1
    span = [0]
    for row in rows:
        span += [x ^ row for x in span]
    top = (1 << SITE_COUNT) - 1
    logical = min((top ^ x for x in span), key=lambda x: (x.bit_count(), x))
    if rank != 11 or logical.bit_count() != 7:
        raise ValueError("unexpected Golay basis")
    return tuple(rows), tuple(i for i in range(SITE_COUNT) if logical >> i & 1)


def site(block, i):
    return SITE_COUNT * block + i


class Circuit:
    def __init__(self, width):
        self.qubits = SITE_COUNT * width
        self.layers = []
        self.operations = []
        self.classical_records = []
        self.witness = None

    def tick(self, ops):
        ops = list(ops)
        occupied = [q for gate, sites, condition in ops for q in sites]
        if not ops or len(occupied) != len(set(occupied)) or not all(0 <= q < self.qubits for q in occupied):
            raise ValueError("invalid or overlapping primitive operands")
        self.layers.append(ops)

    def transversal(self, gate, blocks, condition=None):
        self.tick((gate, tuple(site(b, i) for b in blocks), condition) for i in range(SITE_COUNT))

    def prepare(self, blocks):
        if not blocks:
            return
        rows, _ = basis()
        pivots = [(row & -row).bit_length() - 1 for row in rows]
        self.tick(("RESET0", (site(b, i),), None) for b in blocks for i in range(SITE_COUNT))
        self.tick(("H", (site(b, p),), None) for b in blocks for p in pivots)
        for pivot, row in zip(pivots, rows):
            for j in range(SITE_COUNT):
                if j != pivot and row >> j & 1:
                    self.tick(("CX", (site(b, pivot), site(b, j)), None) for b in blocks)

    def ccz_core(self, root):
        """Use 4abc = a+b+c - (a xor b) - (a xor c) - (b xor c) + (a xor b xor c)."""
        self.tick(("T", (q,), None) for q in root)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            cx = ("CX", (root[i], root[j]), None)
            self.tick([cx])
            self.tick([("TDG", (root[j],), None)])
            self.tick([cx])
        for i in (0, 1):
            self.tick([("CX", (root[i], root[2]), None)])
        self.tick([("T", (root[2],), None)])
        for i in (1, 0):
            self.tick([("CX", (root[i], root[2]), None)])

    def ccx(self, blocks, untouched_inputs):
        _, support = basis()
        self.transversal("H", [blocks[2]])
        fan = [[("CX", (site(b, j), site(b, support[0])), None) for b in blocks] for j in support[1:]]
        for layer in fan:
            self.tick(layer)
        if self.witness is None:
            block = next((b for b in blocks[:2] if b in untouched_inputs), None)
            if block is None:
                raise ValueError("no untouched input control for the proven contraction witness")
            self.witness = dict(block=block, tick_one_based=len(self.layers), support=list(support),
                                fault_gate=["CX", site(block, support[-1]), site(block, support[0])],
                                physical_z_pivot=site(block, support[0]))
        self.ccz_core([site(b, support[0]) for b in blocks])
        for layer in reversed(fan):
            self.tick(layer)
        self.transversal("H", [blocks[2]])

    def hmr(self, block, bit):
        self.transversal("H", [block])
        self.transversal("MZ", [block])
        self.classical_records.append(dict(bit=bit, measurement_tick=len(self.layers),
                                           xor_sites=[site(block, i) for i in basis()[1]]))
        self.prepare([block])

    def conditional_cz(self, blocks, condition):
        # Each branch occupies the same sites. T then T or Tdag implements S or I.
        a, b = blocks
        for gate, selector in (("T", None), ("T_if_1_else_TDG", condition)):
            self.tick((gate, (site(block, j),), selector) for block in blocks for j in range(SITE_COUNT))
        self.transversal("CX", blocks)
        self.transversal("TDG", [b])
        self.transversal("TDG_if_1_else_T", [b], condition)
        self.transversal("CX", [a, b])


def compile_physical(qasm, task, circuit_type=Circuit):
    if task.get("task") not in ("CQ-Add", "QQ-Add") or task.get("width") != 8:
        raise ValueError("expected a pilot eight-bit carry task")
    circuit, _ = parse_qasm3_with_metadata(qasm)
    if not 1 <= circuit.num_qubits <= 32 or len(circuit.ops) > 512:
        raise ValueError("outside bounded Golay lowering profile")
    logical = verify_arithmetic_channel_qasm3(qasm, task)
    if logical.get("status") != "proved":
        raise ValueError("logical theorem refused")
    tape = circuit_type(circuit.num_qubits)
    untouched = set(logical["ports"]["inputs"])
    tape.prepare(sorted(set(range(circuit.num_qubits)) - untouched))
    condition = None
    ready = set()
    for op in circuit.ops:
        k, qs = op.kind, op.qubits
        start = len(tape.layers)
        if k in ANNOTATION_OPS:
            continue
        if k == "PUSH_CONDITION" and condition is None and op.condition in ready:
            condition = op.condition
            continue
        if k == "POP_CONDITION" and condition is not None:
            condition = None
            continue
        if op.condition is not None or (condition is not None and k != "CZ"):
            raise ValueError("unregistered conditional operation")
        if k == "CCX":
            tape.ccx(qs, untouched)
        elif k in ("X", "CX"):
            tape.transversal(k, qs)
        elif k == "HMR":
            bit, = op.bits
            tape.hmr(qs[0], bit)
            ready.add(bit)
        elif k == "CZ" and condition is not None:
            tape.conditional_cz(qs, condition)
        else:
            raise ValueError("unregistered Golay lowering: " + k)
        tape.operations.append(dict(op=k, blocks=list(qs), bit=condition,
                                    start_tick=start, stop_tick=len(tape.layers)))
        untouched.difference_update(qs)
    if condition is not None or tape.witness is None:
        raise ValueError("missing contraction witness or incomplete measurement branch")
    return tape, logical


def certify_golay_carry(qasm, task):
    tape, logical = compile_physical(qasm, task)
    return _receipt(tape, logical, RECIPE, "PARITY_BUS_DEPOLARIZATION")


def _receipt(tape, logical, recipe, reason):
    histogram = Counter()
    active = 0
    for layer in tape.layers:
        for op, operands, bit in layer:
            histogram[op] += 1
            active += len(operands)
    ticks = len(tape.layers)
    volume = ticks * tape.qubits
    bound = 8 * RATE / 15
    schedule = dict(layers=tape.layers, qubits=tape.qubits, idle="all unused occupied sites",
                    classical_records=tape.classical_records)
    return dict(schema="ftqc-golay-carry-repair-1", recipe=recipe, calls=1, p=str(RATE),
                qasm_sha256=logical["qasm_sha256"], circuit_sha256=logical["circuit_sha256"],
                problem_spec_sha256=logical["problem_spec_sha256"], ports=logical["ports"],
                ideal_channel_proved=True, Q_peak=tape.qubits, D_ticks=ticks, V_QxD=volume,
                V_active=active, idle_site_ticks=volume-active, schedule_sha256=digest(schedule),
                logical_to_physical=tape.operations, classical_records=tape.classical_records,
                primitive_histogram=dict(sorted(histogram.items())), contraction_witness=tape.witness,
                eps_total_lower=str(bound), target_met=False, reason=reason)
