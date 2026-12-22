"""Phenomenological distance IP specs and complementary encoded probes for LPUs.

Implements:
  1. Exact Eq. (84) from Yoder et al. App. A.8 (p. 62) for space-like (d*_s)
     and time-like (d*_t) phenomenological distance, plus CPLEX .lp export
     and exact integer witness verification.
  2. Complementary encoded CSS/Pauli probes (`X`, `Z` bases) for ALL LPU
     instructions (including pure-X, pure-Z, and non-CSS Y / mixed ops),
     returning `ftqc_faults.audit.circuit.Circuit` objects verified for
     exact determinism and logical action.

Zero IEEE-754 floating-point arithmetic is used anywhere in this module.
"""

from functools import reduce
from operator import xor

from ftqc_codes.gf2 import Echelon
from ftqc_faults.audit.circuit import Circuit

from .algebra import bits, echelon, kernel, parity, reduce_row
from .lpu import (
    _spanning_tree_paths,
    _symp_commutes,
    _symp_to_int,
    _symp_weight,
)
from .lpu_cycle import build_cycle, expand_to_circuit_ops


def _surviving_logical_pairs(dl):
    """Return 11 symplectic (X_i, Z_i) logical basis pairs commuting with target L.

    Lifts a symplectic basis of the surviving logical group of <old_S, L> to
    the deformed merged code on n = n_data + n_edge qubits.
    """
    code = dl.code
    n_data = dl.n_data
    n = dl.n
    lx, lz = dl.target_logical

    # Candidate generators: the 24 original BB logicals
    old_gens = []
    for i in range(12):
        old_gens.append((code.x_log[i], 0))
        old_gens.append((0, code.z_log[i]))

    # Keep generators that commute with L; for those that anticommute, pair
    # with the first anticommuting generator to restore commutation.
    anti = [g for g in old_gens if not _symp_commutes(g, (lx, lz))]
    comm = [g for g in old_gens if _symp_commutes(g, (lx, lz))]
    if not anti:
        raise ValueError("target logical commutes with every BB logical generator")
    pivot = anti[0]
    for g in anti[1:]:
        comm.append((g[0] ^ pivot[0], g[1] ^ pivot[1]))

    # Quotient out <old_stabs, L> to keep exactly 22 independent surviving generators
    stab_basis = echelon(
        [_symp_to_int((hx, 0), n_data) for hx in code.hx]
        + [_symp_to_int((0, hz), n_data) for hz in code.hz]
        + [_symp_to_int((lx, lz), n_data)]
    )
    surv_data = []
    for g in comm:
        v = _symp_to_int(g, n_data)
        rem = reduce_row(v, stab_basis)
        if rem:
            stab_basis[rem.bit_length() - 1] = rem
            surv_data.append(g)
    if len(surv_data) != 22:
        raise ValueError(f"expected 22 surviving logical generators, got {len(surv_data)}")

    # Lift each data logical g = (gx, gz) to the deformed code centralizer
    # by solving M_def * Lambda * (0, e)^T = M_def * Lambda * (g, 0)^T (Wait:
    # actually solve against all_checks over the edge bits only).
    n_edge = dl.n_edge
    # Build linear system over 2*n_edge variables: (ex_0..ex_{ne-1}, ez_0..ez_{ne-1})
    # Variable bit index j in 0..2*n_edge-1 maps to symplectic edge bit.
    data_mask = (1 << n_data) - 1
    aug_rows = []
    check_list = dl.all_checks
    for cx, cz in check_list:
        e_cx = cx >> n_data
        e_cz = cz >> n_data
        # Edge symplectic inner product row: (e_cz, e_cx)
        aug_rows.append(e_cz | (e_cx << n_edge))

    # Build augmented echelon once to lift any RHS vector
    aug_ech = {}
    for ridx, row in enumerate(aug_rows):
        # Track combination of original rows in high bits shifted above 2*n_edge
        cur = row
        comb = 1 << ridx
        for piv in sorted(aug_ech, reverse=True):
            if cur >> piv & 1:
                cur ^= aug_ech[piv][0]
                comb ^= aug_ech[piv][1]
        if cur:
            aug_ech[cur.bit_length() - 1] = (cur, comb)

    # Actually simpler: use standard Gaussian elimination over columns to solve A x = b
    def solve_edge_lift(gx, gz):
        rhs = 0
        for ridx, (cx, cz) in enumerate(check_list):
            if ((cx & gz).bit_count() + (cz & gx).bit_count()) % 2:
                rhs |= 1 << ridx
        # Augment [row | rhs_bit] and eliminate
        sys_rows = []
        for ridx, row in enumerate(aug_rows):
            b = (rhs >> ridx) & 1
            sys_rows.append((row, b))
        piv_map = {}
        for row, b in sys_rows:
            for piv in sorted(piv_map, reverse=True):
                if row >> piv & 1:
                    row ^= piv_map[piv][0]
                    b ^= piv_map[piv][1]
            if row == 0:
                if b != 0:
                    raise ValueError("surviving logical has no edge lift")
                continue
            piv_map[row.bit_length() - 1] = (row, b)
        sol = 0
        for piv in sorted(piv_map):
            row, b = piv_map[piv]
            val = b ^ (((row ^ (1 << piv)) & sol).bit_count() % 2)
            if val:
                sol |= 1 << piv
        ex = sol & ((1 << n_edge) - 1)
        ez = sol >> n_edge
        lifted = (gx | (ex << n_data), gz | (ez << n_data))
        for ch in check_list:
            if not _symp_commutes(lifted, ch):
                raise ValueError("internal error: lifted logical anticommutes with check")
        return lifted

    return [solve_edge_lift(gx, gz) for gx, gz in surv_data]


def phenom_ip_spec(dl):
    """Build exact Eq. (84) phenomenological distance IP specifications (d*_t, d*_s).

    Returns dict with:
      - n: total qubits (n_data + n_edge)
      - time_like: dict(M=stabilizers_minus_vertex, q_list=[target_L])
      - space_like: dict(M=all_deformed_checks, q_list=22_surviving_logicals)
    """
    n_v = len(dl.vertex_checks)
    time_checks = list(dl.all_checks[n_v:])
    # Verify target logical commutes with time_checks (center of gauge group)
    for ch in time_checks:
        if not _symp_commutes(ch, dl.target_logical):
            raise ValueError("target logical anticommutes with a center check")
    surv_logs = _surviving_logical_pairs(dl)
    return {
        "code": dl.code.name,
        "instruction": dl.instruction,
        "n": dl.n,
        "d_code": dl.code.d,
        "rounds": dl.code.rounds,
        "time_like": {
            "M": time_checks,
            "q_list": [dl.target_logical],
        },
        "space_like": {
            "M": list(dl.all_checks),
            "q_list": surv_logs,
        },
    }


def verify_phenom_witness(M_symp, q_symp, p_symp):
    """Verify a candidate Pauli error p=(px, pz) is a valid Eq. (84) witness.

    Checks: M Lambda p^T = 0 and q Lambda p^T = 1.
    Returns exact integer Pauli weight |p|.
    """
    for i, m in enumerate(M_symp):
        if not _symp_commutes(m, p_symp):
            raise ValueError(f"witness anticommutes with check {i}")
    if _symp_commutes(q_symp, p_symp):
        raise ValueError("witness commutes with target logical q")
    return _symp_weight(p_symp)


def write_lp_file(n, M_symp, q_symp, path, sense_name="phenom_dist"):
    """Write exact Yoder Eq. (84) integer linear program in CPLEX .lp format.

    Variables:
      x_i, z_i in {0, 1} for i=0..n-1 (symplectic Pauli bits)
      b_i in {0, 1} for i=0..n-1 (b_i = x_i * z_i for exact Pauli weight)
      k_r >= 0 integer (slack for mod-2 parity constraints)
    """
    lines = [
        f"\\ {sense_name}: n={n} m={len(M_symp)}",
        "Minimize",
        "  obj: " + " + ".join(f"x_{i} + z_{i} - b_{i}" for i in range(n)),
        "Subject To",
    ]
    # Commutation constraints: M Lambda p^T = 0 (mod 2)
    for r, (mx, mz) in enumerate(M_symp):
        terms = []
        for i in bits(mz):
            terms.append(f"x_{i}")
        for i in bits(mx):
            terms.append(f"z_{i}")
        if not terms:
            continue
        lines.append(f"  c_{r}: " + " + ".join(terms) + f" - 2 k_{r} = 0")

    # Anticommutation constraint: q Lambda p^T = 1 (mod 2)
    qx, qz = q_symp
    q_terms = [f"x_{i}" for i in bits(qz)] + [f"z_{i}" for i in bits(qx)]
    if not q_terms:
        raise ValueError("empty target operator q")
    lines.append("  q_anti: " + " + ".join(q_terms) + " - 2 k_q = 1")

    # Linearization of b_i = x_i * z_i: x_i + z_i - b_i <= 1, x_i + z_i - 2 b_i >= 0
    for i in range(n):
        lines.append(f"  w1_{i}: x_{i} + z_{i} - b_{i} <= 1")
        lines.append(f"  w2_{i}: x_{i} + z_{i} - 2 b_{i} >= 0")

    lines.append("Bounds")
    for r in range(len(M_symp)):
        max_k = ((M_symp[r][0].bit_count() + M_symp[r][1].bit_count()) // 2)
        lines.append(f"  0 <= k_{r} <= {max_k}")
    max_kq = (qx.bit_count() + qz.bit_count()) // 2
    lines.append(f"  0 <= k_q <= {max_kq}")

    lines.append("Binary")
    bvars = [f"x_{i}" for i in range(n)] + [f"z_{i}" for i in range(n)] + [f"b_{i}" for i in range(n)]
    for s in range(0, len(bvars), 12):
        lines.append("  " + " ".join(bvars[s:s + 12]))
    lines.append("General")
    kvars = [f"k_{r}" for r in range(len(M_symp))] + ["k_q"]
    for s in range(0, len(kvars), 12):
        lines.append("  " + " ".join(kvars[s:s + 12]))
    lines.append("End")

    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


def _encoder(code, basis):
    """Ideal CSS encoder preparing |0>^12 (basis='Z') or |+>^12 (basis='X')."""
    group = Echelon(code.hx if basis == "Z" else code.hz)
    pivots = set(group.pivots)
    layers = [
        [
            ("!RX" if ((q in pivots) == (basis == "Z")) else "!R", q)
            for q in range(code.n)
        ]
    ]
    for p, h in zip(group.pivots, group.basis):
        for q in bits(h ^ (1 << p)):
            layers.append([("!CX", p, q) if basis == "Z" else ("!CX", q, p)])
    return layers


def _quotient(rows, stabilizers):
    span = echelon(stabilizers)
    out = []
    for row in rows:
        rem = reduce_row(row, span)
        if rem:
            span[rem.bit_length() - 1] = rem
            out.append(row)
    return out


def probe_experiment(dl, rounds, basis, mode="graph_coloring"):
    """Build a complementary encoded Circuit probe for any DeformedLPU instruction.

    Uses ideal encoder & ideal final BB readout in `basis` ('X' or 'Z'), with
    consistent Init/Split basis pairing (Def. 2 <-> |+>/X, Rem. 3 <-> |0>/Z)
    and exact split-frame path corrections on terminal detectors/observables.
    """
    if type(rounds) is not int or not 1 <= rounds <= 64 or basis not in ("X", "Z"):
        raise ValueError("choose 1 to 64 syndrome rounds and basis 'X' or 'Z'")

    code = dl.code
    is_z = basis == "Z"
    cyc_data = build_cycle(dl, mode=mode)
    layout = cyc_data["layout"]
    body_ticks = expand_to_circuit_ops(cyc_data["layers"])

    # Build measurement ordering within one round (mirrors layout["meters"],
    # collapsing Bell-pair target into a parity computed directly by record indices).
    meters_in_order = layout["meters"]
    width = len(meters_in_order)

    # Index meters within one round by (kind, check_idx) -> list of offsets in 0..width-1
    round_offsets = {}
    for off, mt in enumerate(meters_in_order):
        round_offsets.setdefault((mt["kind"], mt["index"]), []).append(off)

    layers = _encoder(code, basis)
    # Initialize LPU edge qubits in the consistent Def. 2 / Rem. 3 basis
    init_op = dl.pairing["init"]
    split_op = dl.pairing["split"]
    edge_wires = list(range(code.n, code.n + dl.n_edge))
    layers.append([(init_op, q) for q in edge_wires] + [("I", q) for q in range(code.n)])

    for _ in range(rounds):
        layers.extend(body_ticks)

    layers.append([(split_op, q) for q in edge_wires] + [("I", q) for q in range(code.n)])
    layers.append([("!M" if is_z else "!MX", q) for q in range(code.n)])

    split_start = width * rounds
    end_start = split_start + dl.n_edge

    # Known deterministic checks in round 0:
    # - In rem3 (Init |0>, Split Z): all cycle checks B_C act purely Z on edges -> +1 in round 0!
    # - In def2 (Init |+>, Split X): all cycle checks B_C act purely X on edges -> +1 in round 0!
    # - BB X checks start +1 on |+>^12 (basis='X'), BB Z checks start +1 on |0>^12 (basis='Z').
    # - Vertex checks A_v:
    #     if every BB port Pauli of A_v matches readout `basis` (i.e. pure Z on |0> or pure X on |+>),
    #     then A_v commutes with init edge stabilizers? Wait: A_v acts with X on edges in rem3 (Init |0>),
    #     so A_v ANTICOMMUTES with edge init Z_e -> individual A_v is RANDOM in round 0!
    #     Only their PRODUCT prod(A_v) = L cancels all edges and is deterministic on matching basis!
    detectors = []
    # Cycle checks deterministic in round 0
    for i in range(len(dl.cycle_checks)):
        detectors.append([round_offsets[("cycle", i)][0]])

    # BB checks matching encoder basis deterministic in round 0 (check zero edge-anticommutation!)
    # In rem3 (init |0>, Z_e): deformed BB checks have Z_e -> commute with init!
    # In def2 (init |+>, X_e): deformed BB checks have X_e -> commute with init!
    # So matching BB checks ALWAYS start deterministic +1 in round 0!
    bb_kind = "bb_z" if is_z else "bb_x"
    num_bb = len(code.hz) if is_z else len(code.hx)
    for i in range(num_bb):
        detectors.append([round_offsets[(bb_kind, i)][0]])

    # Consecutive-round detectors for ALL stabilizers (including Bell pair parity!)
    for r in range(1, rounds):
        for (kind, idx), offs in sorted(round_offsets.items()):
            rec = [width * (r - 1) + o for o in offs] + [width * r + o for o in offs]
            detectors.append(sorted(rec))

    # Split-frame spanning tree paths & cycle parity detectors
    root, paths, fund_cycles = _spanning_tree_paths(
        dl.active_vertices, dl.active_edges, dl.lpu.edges
    )
    for fc in fund_cycles:
        detectors.append(sorted(split_start + i for i in bits(fc)))

    # Map each BB qubit q -> XOR of split-frame path masks for vertices whose port
    # acts on q with a Pauli that anticommutes with the terminal readout `basis`.
    lx, lz = dl.target_logical
    flip_mask = lx if is_z else lz  # X/Y flip Z readout; Z/Y flip X readout
    q_to_path = [0] * code.n
    for vc in dl.vertex_checks:
        pmask = paths[vc["vid"]]
        data_sup = vc["data_px"] | vc["data_pz"]
        for q in bits(data_sup & flip_mask):
            q_to_path[q] ^= pmask

    def terminal_rec(row):
        rec = [end_start + q for q in bits(row)]
        pmask = 0
        for q in bits(row):
            pmask ^= q_to_path[q]
        rec.extend(split_start + i for i in bits(pmask))
        return sorted(rec)

    # Terminal BB stabilizer detectors
    for h in (code.hz if is_z else code.hx):
        detectors.append(terminal_rec(h))

    # Logical observables
    obs = []
    # Check whether target L is deterministic in encoder basis (i.e. pure Z on Z, or pure X on X)
    l_matches_basis = (lx == 0) if is_z else (lz == 0)
    if l_matches_basis:
        # Round-0 vertex check product equals L!
        v_prod = []
        for i in range(len(dl.vertex_checks)):
            v_prod.extend(round_offsets[("vertex", i)])
        obs.append(sorted(v_prod))
        # All 12 original logicals of `basis` are preserved/measured
        l_rows = kernel(code.hx if is_z else code.hz, code.n)
        stabs = code.hz if is_z else code.hx
        reps = _quotient(l_rows, stabs)
    else:
        # L anticommutes with some basis logicals -> only the 11 commuting logicals survive!
        # Take basis logicals that commute with L: parity(row, flip_mask) == 0.
        stabs = code.hz if is_z else code.hx
        all_rows = kernel(code.hx if is_z else code.hz, code.n)
        # Filter to subspace commuting with flip_mask (i.e. parity(row, flip_mask) == 0)
        anti_rows = [r for r in all_rows if parity(r, flip_mask)]
        comm_rows = [r for r in all_rows if not parity(r, flip_mask)]
        if anti_rows:
            piv = anti_rows[0]
            for r in anti_rows[1:]:
                comm_rows.append(r ^ piv)
        reps = _quotient(comm_rows, stabs)
        if len(reps) != 11:
            raise ValueError(f"expected 11 surviving {basis} logicals, got {len(reps)}")

    for rep in reps:
        obs.append(terminal_rec(rep))

    return Circuit(
        layers,
        detectors=detectors,
        observables=obs,
        outputs=[],
        name=f"{code.name} LPU {dl.instruction}, {rounds} rounds ({mode}), {basis} probe",
    )
