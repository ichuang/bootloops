"""Syndrome-measurement cycle builders and backward-pull validators for LPUs.

Implements:
  1. Optimal bipartite edge coloring (Konig's theorem, pure integer Python).
  2. Graph-coloring schedule per Yoder et al. App. A.5 (pp. 55-56).
  3. 9-tick BB idle-slot embedded schedule matching competition BB cycle timing.
  4. Exact symplectic backward Pauli pull validator (`validate_cycle`).
  5. Clean Stim circuit export (`C=10` merged + 1 return cycle for gross,
     `C=18` merged + 1 return cycle for two-gross) in both Yoder and
     competition card qubit indexing.

Zero IEEE-754 floating-point arithmetic is used anywhere in this module.
"""

from .algebra import bits, kernel
from .lpu import POLY_A, POLY_B, DeformedLPU, LPU, perm_card_to_yoder

# Exact BB 7-layer CX ordering from Fig. 4b / gross_cycle.py (cyclic II..VIII):
# X checks idle in slot 0, Z checks idle in slot 6.
BB_X_SLOTS = (
    None,
    ("L", POLY_A[1]),
    ("R", POLY_B[1]),
    ("R", POLY_B[0]),
    ("R", POLY_B[2]),
    ("L", POLY_A[0]),
    ("L", POLY_A[2]),
)
BB_Z_SLOTS = (
    ("R", POLY_A[0]),
    ("R", POLY_A[2]),
    ("L", POLY_B[0]),
    ("L", POLY_B[1]),
    ("L", POLY_B[2]),
    ("R", POLY_A[1]),
    None,
)


def bipartite_edge_color(edges):
    """Exact optimal edge coloring of a bipartite multigraph (Konig's theorem).

    Args:
        edges: sequence of (left_node, right_node) pairs.

    Returns:
        list of integer colors in 0..Delta-1, one per input edge.
    """
    if not edges:
        return []
    deg_l = {}
    deg_r = {}
    for u, v in edges:
        deg_l[u] = deg_l.get(u, 0) + 1
        deg_r[v] = deg_r.get(v, 0) + 1
    max_deg = max(max(deg_l.values()), max(deg_r.values()))

    # color_l[u][c] = edge_idx incident to u with color c
    # color_r[v][c] = edge_idx incident to v with color c
    color_l = {u: {} for u in deg_l}
    color_r = {v: {} for v in deg_r}
    colors = [-1] * len(edges)

    for idx, (u, v) in enumerate(edges):
        cu = None
        cv = None
        for c in range(max_deg):
            if c not in color_l[u] and c not in color_r[v]:
                cu = cv = c
                break
            if cu is None and c not in color_l[u]:
                cu = c
            if cv is None and c not in color_r[v]:
                cv = c
        if cu == cv:
            color_l[u][cu] = idx
            color_r[v][cu] = idx
            colors[idx] = cu
            continue

        # Flip alternating (cu, cv) Kempe path starting at u (missing cu, has cv)
        path = []
        cur_node = u
        cur_side = "L"
        want_color = cv
        while True:
            if cur_side == "L":
                e_next = color_l[cur_node].get(want_color)
                if e_next is None:
                    break
                path.append(e_next)
                cur_node = edges[e_next][1]
                cur_side = "R"
                want_color = cu if want_color == cv else cv
            else:
                e_next = color_r[cur_node].get(want_color)
                if e_next is None:
                    break
                path.append(e_next)
                cur_node = edges[e_next][0]
                cur_side = "L"
                want_color = cu if want_color == cv else cv

        # Remove path edges from color maps
        for e_p in path:
            pu, pv = edges[e_p]
            old_c = colors[e_p]
            del color_l[pu][old_c]
            del color_r[pv][old_c]
        # Re-insert with swapped colors
        for e_p in path:
            pu, pv = edges[e_p]
            new_c = cv if colors[e_p] == cu else cu
            colors[e_p] = new_c
            color_l[pu][new_c] = e_p
            color_r[pv][new_c] = e_p

        # Now cv is free at both u and v (u had cv swapped to cu; v was missing cv)
        color_l[u][cv] = idx
        color_r[v][cv] = idx
        colors[idx] = cv

    # Verify proper coloring
    for idx, (u, v) in enumerate(edges):
        c = colors[idx]
        if color_l[u].get(c) != idx or color_r[v].get(c) != idx:
            raise ValueError("internal error: invalid bipartite edge coloring")
    return colors


def _check_coupling_op(anc, data, pauli, anc_basis):
    """Return gate tuple writing data's `pauli` onto `anc` prepared in `anc_basis`."""
    if anc_basis == "X":
        if pauli == "X":
            return ("CX", anc, data)
        if pauli == "Z":
            return ("CZ", anc, data)
        if pauli == "Y":
            return ("CY", anc, data)
    elif anc_basis == "Z":
        if pauli == "Z":
            return ("CX", data, anc)
        if pauli == "X":
            return ("CZ", data, anc)
    raise ValueError(f"unsupported coupling ({pauli}, anc_basis={anc_basis})")


def _pauli_at(px, pz, q):
    x = (px >> q) & 1
    z = (pz >> q) & 1
    if x and z:
        return "Y"
    if x:
        return "X"
    if z:
        return "Z"
    return None


def _build_layout(dl, use_bell_for_vbell=True):
    """Assign wire indices to BB data, LPU edges, BB X/Z meters, LPU vertex/cycle meters."""
    n_bb = dl.n_data
    n_edge = dl.n_edge
    n_data = n_bb + n_edge

    # Data wires: 0..n_bb-1 (BB data), n_bb..n_data-1 (LPU edge qubits)
    x_bb_start = n_data
    z_bb_start = x_bb_start + len(dl.deformed_x_checks)
    v_start = z_bb_start + len(dl.deformed_z_checks)

    meters = []  # list of dict(id, kind, prep_basis, target_px, target_pz, bell_pair_partner)
    wire = x_bb_start

    # BB X checks (measured in X basis)
    bb_x_wires = []
    for i, (px, pz) in enumerate(dl.deformed_x_checks):
        bb_x_wires.append(wire)
        meters.append({
            "wire": wire,
            "kind": "bb_x",
            "index": i,
            "prep": "RX",
            "meas": "MX",
            "px": px,
            "pz": pz,
            "bell_partner": None,
            "bell_role": None,
        })
        wire += 1

    # BB Z checks (measured in Z basis for rem3, X basis? No, keep Z basis for rem3 and X/Z dual!)
    # Wait: in def2, Sbar_z has X on edges and Z on BB data. Using X-basis ancilla with
    # CX(anc, edge) and CZ(anc, bb_data) measures it cleanly with zero H gates on data!
    z_bb_basis = "X" if dl.is_pure_z else "Z"
    bb_z_wires = []
    for i, (px, pz) in enumerate(dl.deformed_z_checks):
        bb_z_wires.append(wire)
        meters.append({
            "wire": wire,
            "kind": "bb_z",
            "index": i,
            "prep": "RX" if z_bb_basis == "X" else "R",
            "meas": "MX" if z_bb_basis == "X" else "M",
            "px": px,
            "pz": pz,
            "bell_partner": None,
            "bell_role": None,
        })
        wire += 1

    # Vertex checks A_v (X-basis ancillas; v_Bell split into Bell pair if requested and full mode)
    v_wire_info = []  # list of dict(check_idx, w0, w1_or_None)
    for i, vc in enumerate(dl.vertex_checks):
        if use_bell_for_vbell and vc["is_bell"]:
            w0, w1 = wire, wire + 1
            wire += 2
            meters.append({
                "wire": w0,
                "kind": "vertex",
                "index": i,
                "prep": "RX",
                "meas": "MX",
                "px": vc["px"],
                "pz": vc["pz"],
                "bell_partner": w1,
                "bell_role": "ctrl",
            })
            meters.append({
                "wire": w1,
                "kind": "vertex",
                "index": i,
                "prep": "R",
                "meas": "MX",
                "px": 0,
                "pz": 0,
                "bell_partner": w0,
                "bell_role": "tgt",
            })
            v_wire_info.append({"check_idx": i, "w0": w0, "w1": w1})
        else:
            w0 = wire
            wire += 1
            meters.append({
                "wire": w0,
                "kind": "vertex",
                "index": i,
                "prep": "RX",
                "meas": "MX",
                "px": vc["px"],
                "pz": vc["pz"],
                "bell_partner": None,
                "bell_role": None,
            })
            v_wire_info.append({"check_idx": i, "w0": w0, "w1": None})

    # Cycle checks B_C (Z-basis in rem3, X-basis in def2)
    cyc_basis = "X" if dl.is_pure_z else "Z"
    cyc_wires = []
    for i, (px, pz) in enumerate(dl.cycle_checks):
        cyc_wires.append(wire)
        meters.append({
            "wire": wire,
            "kind": "cycle",
            "index": i,
            "prep": "RX" if cyc_basis == "X" else "R",
            "meas": "MX" if cyc_basis == "X" else "M",
            "px": px,
            "pz": pz,
            "bell_partner": None,
            "bell_role": None,
        })
        wire += 1

    return {
        "n_bb": n_bb,
        "n_edge": n_edge,
        "n_data": n_data,
        "n_wires": wire,
        "x_bb_wires": bb_x_wires,
        "z_bb_wires": bb_z_wires,
        "v_wire_info": v_wire_info,
        "cyc_wires": cyc_wires,
        "meters": meters,
        "z_bb_basis": z_bb_basis,
        "cyc_basis": cyc_basis,
    }


def _collect_couplings(dl, layout):
    """Collect all 2-qubit gates grouped by Yoder App. A.5 phases."""
    n_bb = layout["n_bb"]
    code = dl.code
    ell, m = code.ell, code.m

    bell_preps = []
    v_to_bb = []       # (anc, data, gate_tuple)
    v_to_edge = []     # (anc, edge_wire, gate_tuple)
    c_to_edge = []     # (anc, edge_wire, gate_tuple)
    bb_to_edge = []    # (anc, edge_wire, gate_tuple)

    # Vertex checks (BB ports + LPU edges)
    for info in layout["v_wire_info"]:
        vc = dl.vertex_checks[info["check_idx"]]
        w0, w1 = info["w0"], info["w1"]
        bb_qs = sorted(bits(vc["data_px"] | vc["data_pz"]))
        edge_wires = sorted(n_bb + le for le in vc["inc_edges"])
        if w1 is not None:
            bell_preps.append(("CX", w0, w1))
            # Split BB qubits and edge qubits evenly across (w0, w1) so each side has <= 5 total degree
            for idx, q in enumerate(bb_qs):
                p = _pauli_at(vc["px"], vc["pz"], q)
                w = w0 if idx % 2 == 0 else w1
                v_to_bb.append((w, q, _check_coupling_op(w, q, p, "X")))
            # Split edges cleanly: half to w0, half to w1 (balance total degree)
            c0 = sum(1 for a, _, _ in v_to_bb if a == w0)
            c1 = sum(1 for a, _, _ in v_to_bb if a == w1)
            for ew in edge_wires:
                p = _pauli_at(vc["px"], vc["pz"], ew)
                if c0 <= c1:
                    w = w0
                    c0 += 1
                else:
                    w = w1
                    c1 += 1
                v_to_edge.append((w, ew, _check_coupling_op(w, ew, p, "X")))
        else:
            for q in bb_qs:
                p = _pauli_at(vc["px"], vc["pz"], q)
                v_to_bb.append((w0, q, _check_coupling_op(w0, q, p, "X")))
            for ew in edge_wires:
                p = _pauli_at(vc["px"], vc["pz"], ew)
                v_to_edge.append((w0, ew, _check_coupling_op(w0, ew, p, "X")))

    # Cycle checks (LPU edges only)
    for i, (px, pz) in enumerate(dl.cycle_checks):
        w = layout["cyc_wires"][i]
        for ew in bits(px | pz):
            p = _pauli_at(px, pz, ew)
            c_to_edge.append((w, ew, _check_coupling_op(w, ew, p, layout["cyc_basis"])))

    # BB X checks -> LPU edges
    for i, (px, pz) in enumerate(dl.deformed_x_checks):
        w = layout["x_bb_wires"][i]
        em = (px | pz) >> n_bb
        for le in bits(em):
            ew = n_bb + le
            p = _pauli_at(px, pz, ew)
            bb_to_edge.append((w, ew, _check_coupling_op(w, ew, p, "X")))

    # BB Z checks -> LPU edges
    for i, (px, pz) in enumerate(dl.deformed_z_checks):
        w = layout["z_bb_wires"][i]
        em = (px | pz) >> n_bb
        for le in bits(em):
            ew = n_bb + le
            p = _pauli_at(px, pz, ew)
            bb_to_edge.append((w, ew, _check_coupling_op(w, ew, p, layout["z_bb_basis"])))

    # Standard 7-tick BB schedule layers
    bb_layers = []
    for xt, zt in zip(BB_X_SLOTS, BB_Z_SLOTS):
        layer = []
        for idx in range(code.lm):
            i, j = divmod(idx, m)
            if xt is not None:
                side, (di, dj) = xt
                q = code.node_to_qubit((side, i + di, j + dj))
                layer.append(("CX", layout["x_bb_wires"][idx], q))
            if zt is not None:
                side, (di, dj) = zt
                q = code.node_to_qubit((side, i - di, j - dj))
                w = layout["z_bb_wires"][idx]
                layer.append(_check_coupling_op(w, q, "Z", layout["z_bb_basis"]))
        bb_layers.append(layer)

    return bell_preps, v_to_bb, bb_layers, v_to_edge, c_to_edge, bb_to_edge


def _color_layers(triples):
    """Turn a list of (anc, data, gate_tuple) into minimum collision-free ticks."""
    if not triples:
        return []
    pairs = [(a, d) for a, d, _ in triples]
    cols = bipartite_edge_color(pairs)
    num = max(cols) + 1
    out = [[] for _ in range(num)]
    for (_, _, op), c in zip(triples, cols):
        out[c].append(op)
    return out


def _check_no_collision(layers):
    for t, layer in enumerate(layers):
        used = set()
        for op in layer:
            for q in op[1:]:
                if q in used:
                    raise ValueError(f"tick collision on qubit {q} at tick {t}")
                used.add(q)


def build_cycle(dl, mode="graph_coloring", use_bell_for_vbell=True):
    """Build one syndrome cycle for a DeformedLPU.

    Args:
        dl: DeformedLPU instance.
        mode: "graph_coloring" (Yoder App. A.5) or "embedded_9tick" (BB idle-slot embedded).
        use_bell_for_vbell: if True, implement full-LPU v_Bell as a 2-qubit Bell check.

    Returns:
        dict with keys: layers, layout, mode, num_ticks, bell_preps.
    """
    if mode not in ("graph_coloring", "embedded_9tick"):
        raise ValueError(f"unknown schedule mode {mode!r}")

    layout = _build_layout(dl, use_bell_for_vbell=use_bell_for_vbell)
    bell_preps, v_to_bb, bb_layers, v_to_edge, c_to_edge, bb_to_edge = _collect_couplings(dl, layout)

    prep_layer = [(mt["prep"], mt["wire"]) for mt in layout["meters"]]
    meas_layer = [(mt["meas"], mt["wire"]) for mt in layout["meters"]]

    layers = [prep_layer]
    if bell_preps:
        layers.append(list(bell_preps))

    if mode == "graph_coloring":
        # Yoder App. A.5 strict 5-phase ordering:
        # 1. Bell state prep (above)
        # 2. LPU-check <-> BB-data
        # 3. Standard 7-tick BB schedule
        # 4a. LPU vertex checks <-> LPU edges (edge-colored)
        # 4b. LPU cycle checks <-> LPU edges (edge-colored)
        # 5. BB checks <-> LPU edges (edge-colored)
        layers.extend(_color_layers(v_to_bb))
        layers.extend(bb_layers)
        layers.extend(_color_layers(v_to_edge))
        layers.extend(_color_layers(c_to_edge))
        layers.extend(_color_layers(bb_to_edge))
    else:
        # 9-tick BB idle-slot embedded schedule:
        # Pack v_to_bb and v_to_edge into pre-BB layers, place BB-X->edge into slot 0
        # (where BB X checks are idle) and BB-Z->edge into slot 6 (where BB Z checks
        # are idle), then pack c_to_edge right after! Any remaining bb_to_edge that
        # collide in slot 0/6 spill cleanly into a single extra layer.
        pre_layers = _color_layers(v_to_bb + v_to_edge)
        layers.extend(pre_layers)

        x_wire_set = set(layout["x_bb_wires"])
        z_wire_set = set(layout["z_bb_wires"])
        slot0_used = {q for op in bb_layers[0] for q in op[1:]}
        slot6_used = {q for op in bb_layers[6] for q in op[1:]}
        embedded_bb = [list(lyr) for lyr in bb_layers]
        overflow = []
        for a, ew, op in bb_to_edge:
            if a in x_wire_set and a not in slot0_used and ew not in slot0_used:
                embedded_bb[0].append(op)
                slot0_used.add(a)
                slot0_used.add(ew)
            elif a in z_wire_set and a not in slot6_used and ew not in slot6_used:
                embedded_bb[6].append(op)
                slot6_used.add(a)
                slot6_used.add(ew)
            else:
                overflow.append((a, ew, op))
        layers.extend(embedded_bb)
        layers.extend(_color_layers(overflow))
        layers.extend(_color_layers(c_to_edge))

    layers.append(meas_layer)
    _check_no_collision(layers)

    # Pad idle qubits for explicit Circuit compatibility
    n_wires = layout["n_wires"]
    for layer in layers:
        used = {q for op in layer for q in op[1:]}
        layer.extend(("I", q) for q in range(n_wires) if q not in used)

    validate_cycle(layers, layout, dl.all_checks)
    return {
        "layers": layers,
        "layout": layout,
        "mode": mode,
        "num_ticks": len(layers),
        "bell_preps": len(bell_preps),
    }


def _pull_gate_symp(px, pz, op):
    """Heisenberg backward conjugation of Pauli (px, pz) by Clifford gate `op`."""
    nm = op[0]
    if nm == "I" or nm in ("R", "RX", "M", "MX"):
        return px, pz
    if nm == "H":
        q = op[1]
        bx = (px >> q) & 1
        bz = (pz >> q) & 1
        if bx != bz:
            px ^= 1 << q
            pz ^= 1 << q
        return px, pz
    if nm in ("S", "SDG"):
        # S^dag X S = -Y, S^dag Z S = Z -> X bit toggles Z bit
        q = op[1]
        if (px >> q) & 1:
            pz ^= 1 << q
        return px, pz
    if nm == "CX":
        c, t = op[1], op[2]
        if (px >> c) & 1:
            px ^= 1 << t
        if (pz >> t) & 1:
            pz ^= 1 << c
        return px, pz
    if nm == "CZ":
        c, t = op[1], op[2]
        if (px >> c) & 1:
            pz ^= 1 << t
        if (px >> t) & 1:
            pz ^= 1 << c
        return px, pz
    if nm == "CY":
        # CY = (I x S) CX (I x S^dag); backward = (I x S) CX (I x S^dag)
        c, t = op[1], op[2]
        # Pull through S^dag_t (Wait: CX(c,t) conjugated by S_t)
        # Check: X_c I_t -> X_c Y_t; Z_c I_t -> Z_c I_t;
        #        I_c X_t -> Z_c X_t; I_c Z_t -> Z_c Z_t.
        xc = (px >> c) & 1
        xt = (px >> t) & 1
        zt = (pz >> t) & 1
        if xc:
            px ^= 1 << t
            pz ^= 1 << t
        if xt ^ zt:
            pz ^= 1 << c
        return px, pz
    raise ValueError(f"unsupported gate in backward pull: {op!r}")


def validate_cycle(layers, layout, expected_checks=None):
    """Exact symplectic backward Pauli pull verification of one LPU syndrome cycle.

    Verifies:
      1. Zero tick collisions on every layer.
      2. Every non-partner meter (and every Bell-pair meter parity X_{m0} X_{m1})
         pulls back to its exact target stabilizer check on data, with ONLY
         stabilizing prep terms (X on RX, Z on R) on ancilla wires.
      3. Every generator of the commutant of the measured checks on data pulls
         back to itself on data with zero unwanted disturbance on ancillas.
    """
    _check_no_collision(layers)
    n_data = layout["n_data"]
    data_mask = (1 << n_data) - 1
    entangling = [
        op for layer in reversed(layers) for op in layer
        if op[0] in ("CX", "CZ", "CY", "H", "S", "SDG")
    ]

    # Allowed prep stabilizer bits on each ancilla wire
    rx_mask = 0
    r_mask = 0
    for mt in layout["meters"]:
        if mt["prep"] == "RX":
            rx_mask |= 1 << mt["wire"]
        else:
            r_mask |= 1 << mt["wire"]

    def pull(px, pz):
        for op in entangling:
            px, pz = _pull_gate_symp(px, pz, op)
        bad_anc_x = (px & ~data_mask) & ~rx_mask
        bad_anc_z = (pz & ~data_mask) & ~r_mask
        if bad_anc_x or bad_anc_z:
            return None
        return (px & data_mask, pz & data_mask)

    measured = []
    for mt in layout["meters"]:
        if mt["bell_role"] == "tgt":
            continue
        w = mt["wire"]
        if mt["bell_role"] == "ctrl":
            p = mt["bell_partner"]
            init_px = (1 << w) | (1 << p)
            init_pz = 0
        elif mt["meas"] == "MX":
            init_px, init_pz = 1 << w, 0
        else:
            init_px, init_pz = 0, 1 << w
        res = pull(init_px, init_pz)
        if res is None:
            raise ValueError(f"meter {w} ({mt['kind']}) leaks forbidden Pauli onto ancillas")
        want = (mt["px"], mt["pz"])
        if res != want:
            raise ValueError(
                f"incorrect ideal check at meter {w} ({mt['kind']} index {mt['index']})"
            )
        measured.append(want)

    # Check nondemolition preservation of the full data commutant of all measured checks
    comm_rows = [pz | (px << n_data) for px, pz in measured]
    comm_basis = kernel(comm_rows, 2 * n_data)
    for row in comm_basis:
        gpx = row & data_mask
        gpz = row >> n_data
        res = pull(gpx, gpz)
        if res != (gpx, gpz):
            raise ValueError("syndrome cycle disturbs a commuting data Pauli")
    return True


def expand_to_circuit_ops(layers):
    """Expand CZ/CY into {H, S, SDG, CX} ticks compatible with ftqc_faults.audit.circuit.Circuit."""
    out = []
    for layer in layers:
        has_cz = any(op[0] == "CZ" for op in layer)
        has_cy = any(op[0] == "CY" for op in layer)
        if not has_cz and not has_cy:
            out.append(list(layer))
            continue
        pre_s, pre_h, mid_cx, post_h, post_s = [], [], [], [], []
        for op in layer:
            nm = op[0]
            if nm == "CZ":
                c, t = op[1], op[2]
                pre_h.append(("H", t))
                mid_cx.append(("CX", c, t))
                post_h.append(("H", t))
            elif nm == "CY":
                c, t = op[1], op[2]
                pre_s.append(("SDG", t))
                mid_cx.append(("CX", c, t))
                post_s.append(("S", t))
            else:
                mid_cx.append(op)
        if pre_s:
            out.append(pre_s)
        if pre_h:
            out.append(pre_h)
        out.append(mid_cx)
        if post_h:
            out.append(post_h)
        if post_s:
            out.append(post_s)
    return out


def export_stim_text(dl, rounds=None, mode="graph_coloring", use_card_indices=False):
    """Export a clean Stim circuit string for C merged cycles + 1 return cycle.

    Includes explicit TICK boundaries and (when use_card_indices=True) maps BB
    data qubits back onto the competition card qubit numbering via inverse of
    `perm_card_to_yoder`.
    """
    if rounds is None:
        rounds = dl.code.rounds
    if type(rounds) is not int or rounds < 1:
        raise ValueError("rounds must be a positive integer")

    cyc = build_cycle(dl, mode=mode)
    layout = cyc["layout"]
    n_bb = layout["n_bb"]
    n_edge = layout["n_edge"]

    if use_card_indices:
        p = perm_card_to_yoder(dl.code.name)
        yoder_to_card = [0] * n_bb
        for cq, yq in enumerate(p):
            yoder_to_card[yq] = cq
        remap = lambda q: yoder_to_card[q] if q < n_bb else q
    else:
        remap = lambda q: q

    lines = [
        f"# LPU merged+return circuit: code={dl.code.name} op={dl.instruction} mode={mode} rounds={rounds}+1 card_idx={use_card_indices}",
        f"# n_bb={n_bb} n_edge={n_edge} n_wires={layout['n_wires']} ticks_per_cycle={cyc['num_ticks']}",
    ]

    # Initialize edge qubits in the consistent Def. 2 / Rem. 3 basis
    init_op = dl.pairing["init"]
    edge_qs = [remap(n_bb + i) for i in range(n_edge)]
    lines.append(f"{init_op} " + " ".join(str(q) for q in edge_qs))
    lines.append("TICK")

    def emit_layer(layer):
        grouped = {}
        for op in layer:
            if op[0] == "I":
                continue
            nm = op[0]
            grouped.setdefault(nm, []).extend(remap(q) for q in op[1:])
        for nm in ("RX", "R", "H", "S", "SDG", "CX", "CZ", "CY", "MX", "M"):
            if nm in grouped:
                lines.append(nm + " " + " ".join(str(q) for q in grouped[nm]))
        lines.append("TICK")

    # C merged syndrome cycles
    lines.append(f"REPEAT {rounds} {{")
    for layer in cyc["layers"]:
        emit_layer(layer)
    lines.append("}")

    # Split: measure all edge qubits in the consistent Def. 2 / Rem. 3 basis
    split_op = dl.pairing["split"]
    lines.append(f"{split_op} " + " ".join(str(q) for q in edge_qs))
    lines.append("TICK")

    # 1 return syndrome cycle on original BB code
    code = dl.code
    bb_x_wires = layout["x_bb_wires"]
    bb_z_wires = layout["z_bb_wires"]
    lines.append("RX " + " ".join(str(remap(w)) for w in bb_x_wires))
    lines.append("R " + " ".join(str(remap(w)) for w in bb_z_wires))
    lines.append("TICK")
    for xt, zt in zip(BB_X_SLOTS, BB_Z_SLOTS):
        cx_args = []
        for idx in range(code.lm):
            i, j = divmod(idx, code.m)
            if xt is not None:
                side, (di, dj) = xt
                q = code.node_to_qubit((side, i + di, j + dj))
                cx_args.extend([remap(bb_x_wires[idx]), remap(q)])
            if zt is not None:
                side, (di, dj) = zt
                q = code.node_to_qubit((side, i - di, j - dj))
                cx_args.extend([remap(q), remap(bb_z_wires[idx])])
        lines.append("CX " + " ".join(str(a) for a in cx_args))
        lines.append("TICK")
    lines.append("MX " + " ".join(str(remap(w)) for w in bb_x_wires))
    lines.append("M " + " ".join(str(remap(w)) for w in bb_z_wires))
    return "\n".join(lines) + "\n"
