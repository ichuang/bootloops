"""A binary-gate implementation of minimum-weight CSS destructive readout."""

from math import comb

from ftqc_decoders.carry_bound import rm_sector_correction


def _ceil_log2(n):
    return (n - 1).bit_length()


def _sector(m, degree):
    if type(m) is not int or not 1 <= m <= 9:
        raise ValueError("m must be an integer from 1 through 9")
    if type(degree) is not int or not 0 <= degree < m:
        raise ValueError("degree must be an integer in 0..m-1")
    n = (1 << m) - 1
    h = sum(comb(m, j) for j in range(1, m - degree))
    entries = 1 << h
    copies = _ceil_log2(h + 1)
    parity = _ceil_log2(n)
    stages = dict(input_copy=copies, parity_trees=parity)
    gates = n * ((1 << copies) - 1) + (h + 1) * ((1 << parity) - 1)
    if h:
        match = _ceil_log2(h)
        stages.update(syndrome_copy=h, literal_complements=1,
                      address_match=match, selected_complements=1,
                      all_selected_false=h, final_complement=1, parity_correction=1)
        gates += (h * (entries - 1) + h * entries + entries * ((1 << match) - 1)
                  + entries + (entries - 1) + 2)
    return dict(m=m, degree=degree, n=n, checks=h, table_entries=entries,
                stages=stages, ticks=sum(stages.values()), gate_upper=gates)


def readout_service(m, high, levels):
    """Two destructive measurement bits, concurrent across sectors and node blocks."""
    if type(levels) is not int or not 1 <= levels <= 8:
        raise ValueError("levels must be an integer from 1 through 8")
    sector_z = _sector(m, high)
    sector_x = _sector(m, m - high - 1)
    sectors = dict(bell_Z=sector_z, bell_X=sector_x)
    n = sector_z["n"]
    per_word_nodes = sum(n**i for i in range(levels))
    coordinates = n**levels
    ticks = levels * max(row["ticks"] for row in sectors.values())
    gates = per_word_nodes * sum(row["gate_upper"] for row in sectors.values())
    # Static table bits can be hard-wired separately at every node. Each gate
    # creates one output and may take up to two private fixed-literal inputs.
    tables = per_word_nodes * sum(row["table_entries"] for row in sectors.values())
    bits = 2 * coordinates + 3 * gates + tables
    broadcast = _ceil_log2(coordinates)
    broadcast_gates = 2 * (coordinates - 1)
    return dict(m=m, high=high, levels=levels, sectors=sectors, coordinates=coordinates,
                nodes_per_sector=per_word_nodes, ticks=ticks, readout_ticks=ticks,
                broadcast_ticks=broadcast, ticks_with_broadcast=ticks + broadcast,
                classical_gate_upper=gates, classical_bit_upper=bits,
                broadcast_copy_gates=broadcast_gates,
                classical_gate_upper_with_broadcast=gates + broadcast_gates,
                classical_bit_upper_with_broadcast=bits + 3 * broadcast_gates,
                replicated_table_bits=tables, offline_tables_materialized=False,
                classical_model="reliable disjoint two-input gates; arbitrary wiring, private fixed bits",
                offline_table_rule="parity of minimum-weight syndrome correction; lexicographic support ties")


def readout_circuit(m, degree, max_gates=100_000):
    """Materialize a small one-node circuit; string input operands are private constants."""
    row = _sector(m, degree)
    if type(max_gates) is not int or max_gates < 0 or row["gate_upper"] > max_gates:
        raise ValueError("explicit decoder exceeds gate budget")
    n, h, entries = row["n"], row["checks"], row["table_entries"]
    layers = [[] for _ in range(row["ticks"])]
    next_wire = n

    def gate(t, op, left, right):
        nonlocal next_wire
        out = next_wire
        next_wire += 1
        layers[t].append((op, left, right, out))
        return out

    def copies(wire, t, depth):
        live = [wire]
        for layer in range(t, t + depth):
            live += [gate(layer, "XOR", x, "0") for x in live]
        return live

    def tree(wires, t, depth, op):
        identity = "0" if op == "XOR" else "1"
        live = list(wires) + [identity] * ((1 << depth) - len(wires))
        for layer in range(t, t + depth):
            live = [gate(layer, op, live[j], live[j + 1]) for j in range(0, len(live), 2)]
        return live[0]

    s = row["stages"]
    inputs = [copies(q, 0, s["input_copy"]) for q in range(n)]
    t = s["input_copy"]
    total = tree([c[0] for c in inputs], t, s["parity_trees"], "XOR")
    masks = [m0 for m0 in range(1, n+1) if m0.bit_count() <= m - degree - 1]
    syndromes = []
    for j, mask in enumerate(masks, 1):
        selected = [c[j] for q, c in enumerate(inputs) if (q + 1) & mask == mask]
        syndromes.append(tree(selected, t, s["parity_trees"], "XOR"))
    t += s["parity_trees"]
    truth = [rm_sector_correction(m, degree, address).bit_count() % 2 for address in range(entries)]
    if h:
        address_bits = [copies(wire, t, h) for wire in syndromes]
        t += h
        absence = []
        for address in range(entries):
            literals = [bits[address] if address >> j & 1 else gate(t, "XOR", bits[address], "1")
                        for j, bits in enumerate(address_bits)]
            match = tree(literals, t + 1, s["address_match"], "AND")
            absent = gate(t + 1 + s["address_match"], "XOR", match, "1") if truth[address] else "1"
            absence.append(absent)
        t += 2 + s["address_match"]
        none = tree(absence, t, h, "AND")
        correction = gate(t + h, "XOR", none, "1")
        total = gate(t + h + 1, "XOR", total, correction)
    return dict(n=n, degree=degree, table=truth, layers=layers, output=total)


def run_readout(circuit, word):
    """Evaluate the compiled binary circuit, enforcing the disjoint-gate convention."""
    n = circuit["n"]
    if type(word) is not int or not 0 <= word < (1 << n):
        raise ValueError("readout word does not fit the code block")
    values = {q: (word >> q) & 1 for q in range(n)}
    values.update({"0": 0, "1": 1})
    for layer in circuit["layers"]:
        used = set()
        updates = {}
        for op, a, b, out in layer:
            for wire in (a, b):
                if wire not in values or (type(wire) is int and wire in used):
                    raise ValueError("gate reads an unavailable or multiply used bit")
                used.add(wire)
            if out in values or out in updates:
                raise ValueError("gate output is not fresh")
            if op == "AND":
                updates[out] = values[a] & values[b]
            elif op == "XOR":
                updates[out] = values[a] ^ values[b]
            else:
                raise ValueError("unknown binary gate")
        values.update(updates)
    return values[circuit["output"]]
