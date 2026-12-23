"""Logical Processing Units (LPUs) for the gross and two-gross BB codes.

Implements the exact bivariate bicycle codes, logical bases, auxiliary graphs,
cycle bases, bridge edges, and deformed merged stabilizer codes from:
  Yoder et al., "Tour de gross: A modular quantum computer based on bivariate
  bicycle codes", arXiv:2506.03094v1 (2025), Appendices A.1, A.3, A.4, A.5.
  He, Cowtan, Williamson, Yoder, "Extractors: QLDPC Architectures for
  Efficient Pauli-Based Computation", arXiv:2503.10390v2 (2025), Def. 2, Rem. 3.

Zero IEEE-754 floating-point arithmetic is used anywhere in this module.
"""

from functools import reduce
from operator import xor

from .algebra import bits, echelon, kernel, parity, reduce_row, transpose

# Eq. (27): A = 1 + y + x^3 y^{-1}, B = 1 + x + x^{-1} y^{-3}
POLY_A = ((0, 0), (0, 1), (3, -1))
POLY_B = ((0, 0), (1, 0), (-1, -3))

# Exact isomorphism parameters from g0_code_identity.json mapping competition
# card qubit indices to Yoder et al. Eq. (27) coordinates.
CARD_ISOMORPHISM = {
    "gross": {
        "card_name": "bb144",
        "card_a": ((0, 1), (0, 2), (3, 0)),
        "card_b": ((0, 3), (1, 0), (2, 0)),
        "matrix": ((1, 0), (0, 1)),
        "r_shift": (11, 1),
        "check_shift": (0, 5),
        "swap_lr": False,
    },
    "two_gross": {
        "card_name": "bb288",
        "card_a": ((0, 2), (0, 7), (3, 0)),
        "card_b": ((0, 3), (1, 0), (2, 0)),
        "matrix": ((0, 5), (11, 3)),
        "r_shift": (1, 1),
        "check_shift": (0, 2),
        "swap_lr": True,
    },
}

# Exact specifications from Yoder et al. App. A.1 & A.3
SPECS = {
    "gross": {
        "ell": 12,
        "m": 6,
        "d": 12,
        "rounds": 10,
        "lpu_size": 90,
        # Eq. (32)
        "p": ((4, 0), (5, 0), (6, 1), (4, 2), (5, 4), (6, 5)),
        "q": ((3, 0), (4, 0), (3, 1), (3, 2), (4, 2), (3, 5)),
        "r": ((0, 0), (8, 0), (1, 1), (9, 1), (3, 4), (11, 4)),
        "s": ((1, 0), (9, 0), (4, 4), (8, 4), (0, 5), (8, 5)),
        # Eq. (35)
        "alpha": ((0, 0), (3, 5), (11, 5), (10, 1), (5, 4), (4, 2)),
        "beta": ((0, 0), (2, 4), (1, 2), (2, 5), (1, 1), (3, 1)),
        # No expanding edges for gross
        "extra_l": (),
        "extra_r": (),
        # App. A.3, p. 49: U_l (5 cycles)
        "u_l": (
            (("L", 4, 0), ("R", 3, 2), ("R", 3, 1), ("L", 5, 0)),
            (("R", 3, 5), ("R", 3, 0), ("L", 6, 5), ("L", 4, 2)),
            (("R", 3, 5), ("R", 3, 0), ("L", 6, 5), ("R", 4, 0), ("L", 5, 4)),
            (("L", 4, 0), ("R", 3, 2), ("L", 6, 1), ("L", 5, 4), ("R", 4, 0)),
            (("R", 3, 1), ("R", 3, 2), ("L", 6, 1), ("R", 4, 2), ("L", 5, 0)),
        ),
        # App. A.3, p. 49: U_r (3 cycles)
        "u_r": (
            (("L", 9, 1), ("R", 8, 4), ("R", 8, 5), ("L", 11, 4)),
            (("L", 1, 1), ("R", 1, 0), ("R", 4, 4), ("L", 3, 4)),
            (("L", 0, 0), ("R", 0, 5), ("R", 9, 0), ("L", 9, 1), ("R", 8, 4)),
        ),
        # Vertex identification: x^4 R in G_l == x^9 y L in G_r
        "v_bell_l": ("R", 4, 0),
        "v_bell_r": ("L", 9, 1),
        # Eq. (39): 11 bridge edges
        "bridge_l": (
            ("L", 6, 5), ("L", 4, 2), ("R", 3, 5), ("L", 5, 4),
            ("L", 6, 1), ("R", 4, 2), ("L", 5, 0), ("L", 4, 0),
            ("R", 3, 2), ("R", 3, 1), ("R", 3, 0),
        ),
        "bridge_r": (
            ("L", 11, 4), ("R", 8, 5), ("R", 8, 4), ("L", 0, 0),
            ("R", 1, 0), ("R", 4, 4), ("L", 8, 0), ("R", 9, 0),
            ("R", 0, 5), ("L", 3, 4), ("L", 1, 1),
        ),
        # Eq. (40): extra triangle cycle in U_B
        "u_b_tri": (("R", 4, 0), ("L", 6, 5), ("L", 11, 4)),
        # Fig. 5(b) exact census table (degree -> dict of set_name -> count)
        "fig5_census": {
            3: {"V_l": 0, "E_l": 0, "U_l": 0, "B": 1, "U_B": 1, "U_r": 0, "E_r": 0, "V_r": 0},
            4: {"V_l": 0, "E_l": 1, "U_l": 2, "B": 10, "U_B": 10, "U_r": 2, "E_r": 2, "V_r": 0},
            5: {"V_l": 0, "E_l": 2, "U_l": 3, "B": 0, "U_B": 0, "U_r": 1, "E_r": 8, "V_r": 0},
            6: {"V_l": 11, "E_l": 13, "U_l": 0, "B": 0, "U_B": 0, "U_r": 0, "E_r": 8, "V_r": 11},
            7: {"V_l": 0, "E_l": 2, "U_l": 0, "B": 0, "U_B": 0, "U_r": 0, "E_r": 0, "V_r": 0},
        },
        "v_bell_deg": 5,
    },
    "two_gross": {
        "ell": 12,
        "m": 12,
        "d": 18,
        "rounds": 18,
        "lpu_size": 158,
        # Eq. (33)
        "p": (
            (2, 0), (2, 2), (8, 2), (9, 2), (3, 3),
            (4, 3), (7, 4), (8, 6), (6, 7), (7, 11),
        ),
        "q": (
            (3, 2), (5, 3), (7, 3), (11, 3), (8, 4),
            (8, 5), (6, 7), (4, 8), (1, 9), (1, 10),
        ),
        "r": (
            (4, 2), (11, 2), (0, 5), (1, 5), (5, 5),
            (6, 5), (1, 8), (8, 8), (2, 11), (10, 11),
        ),
        "s": (
            (2, 6), (11, 6), (8, 7), (11, 7), (5, 8),
            (11, 8), (2, 9), (11, 9), (2, 10), (11, 10),
        ),
        # Eq. (36)
        "alpha": ((0, 0), (0, 3), (3, 7), (11, 11), (2, 9), (7, 4)),
        "beta": ((0, 0), (1, 1), (4, 0), (5, 4), (4, 3), (3, 5)),
        # Eq. (41)
        "extra_l": (
            (("L", 3, 3), ("L", 7, 11)),
            (("R", 1, 9), ("R", 8, 5)),
        ),
        # Eq. (53)
        "extra_r": (
            (("L", 5, 5), ("R", 11, 10)),
            (("R", 11, 9), ("R", 2, 6)),
        ),
        # Eqs. (42)-(52): U_l (11 cycles)
        "u_l": (
            (("L", 2, 0), ("L", 3, 3), ("L", 4, 3)),
            (("L", 7, 11), ("L", 8, 2), ("L", 9, 2)),
            (("R", 1, 10), ("R", 1, 9), ("R", 4, 8)),
            (("R", 8, 5), ("R", 8, 4), ("R", 11, 3)),
            (("L", 6, 7), ("R", 5, 3), ("L", 8, 2), ("L", 7, 11), ("R", 6, 7)),
            (("L", 3, 3), ("L", 4, 3), ("R", 5, 3), ("L", 8, 2), ("L", 7, 11)),
            (("L", 7, 11), ("R", 6, 7), ("L", 8, 6), ("R", 7, 3), ("L", 9, 2)),
            (("L", 2, 2), ("R", 1, 10), ("R", 1, 9), ("R", 8, 5), ("R", 11, 3)),
            (("L", 7, 4), ("R", 7, 3), ("L", 8, 6), ("R", 8, 5), ("R", 8, 4)),
            (("L", 2, 2), ("R", 11, 3), ("R", 8, 4), ("L", 7, 4), ("R", 3, 2)),
            (("L", 3, 3), ("R", 3, 2), ("L", 7, 4), ("R", 7, 3), ("L", 9, 2), ("L", 7, 11)),
        ),
        # Eqs. (54)-(62): U_r (9 cycles)
        "u_r": (
            (("L", 11, 2), ("L", 1, 5), ("L", 0, 5)),
            (("L", 4, 2), ("L", 5, 5), ("L", 6, 5)),
            (("R", 11, 8), ("R", 2, 6), ("R", 11, 9)),
            (("R", 11, 8), ("R", 2, 6), ("R", 11, 7)),
            (("R", 2, 10), ("R", 2, 9), ("R", 5, 8)),
            (("L", 5, 5), ("R", 2, 6), ("R", 11, 9), ("R", 11, 10)),
            (("L", 5, 5), ("L", 6, 5), ("L", 8, 8), ("L", 10, 11), ("R", 11, 10)),
            (("L", 11, 2), ("L", 1, 5), ("R", 11, 6), ("R", 8, 7), ("L", 8, 8), ("L", 10, 11)),
            (("L", 0, 5), ("L", 1, 8), ("R", 11, 9), ("R", 11, 10), ("L", 10, 11), ("L", 11, 2)),
        ),
        # Vertex identification: x^3 y^2 R in G_l == x^{10} y^{11} L in G_r
        "v_bell_l": ("R", 3, 2),
        "v_bell_r": ("L", 10, 11),
        # Eq. (63): 17 bridge edges
        "bridge_l": (
            ("L", 7, 4), ("R", 7, 3), ("L", 8, 6), ("R", 6, 7),
            ("L", 7, 11), ("L", 3, 3), ("L", 2, 0), ("L", 4, 3),
            ("R", 5, 3), ("L", 6, 7), ("R", 4, 8), ("R", 1, 9),
            ("R", 1, 10), ("L", 2, 2), ("R", 11, 3), ("R", 8, 5),
            ("R", 8, 4),
        ),
        "bridge_r": (
            ("L", 8, 8), ("L", 6, 5), ("L", 4, 2), ("L", 5, 5),
            ("R", 2, 6), ("R", 11, 9), ("R", 11, 10), ("R", 2, 9),
            ("R", 5, 8), ("R", 2, 10), ("L", 2, 11), ("L", 1, 8),
            ("L", 0, 5), ("L", 11, 2), ("L", 1, 5), ("R", 11, 6),
            ("R", 8, 7),
        ),
        # Eq. (64): extra triangle cycle in U_B
        "u_b_tri": (("R", 3, 2), ("L", 7, 4), ("L", 8, 8)),
        # Fig. 5(c) exact census table
        "fig5_census": {
            3: {"V_l": 0, "E_l": 1, "U_l": 4, "B": 1, "U_B": 1, "U_r": 5, "E_r": 0, "V_r": 0},
            4: {"V_l": 0, "E_l": 1, "U_l": 0, "B": 16, "U_B": 16, "U_r": 1, "E_r": 4, "V_r": 0},
            5: {"V_l": 2, "E_l": 8, "U_l": 6, "B": 0, "U_B": 0, "U_r": 1, "E_r": 11, "V_r": 2},
            6: {"V_l": 13, "E_l": 12, "U_l": 1, "B": 0, "U_B": 0, "U_r": 2, "E_r": 13, "V_r": 13},
            7: {"V_l": 4, "E_l": 10, "U_l": 0, "B": 0, "U_B": 0, "U_r": 0, "E_r": 4, "V_r": 4},
        },
        "v_bell_deg": 5,
    },
}

# Supported in-module instructions (7 core + 2 single-Z + half-LPU sets)
INSTRUCTION_SUPPORT = {
    # name: (has_x1, has_z1, has_x7, has_z7, half)
    "X1": (1, 0, 0, 0, "l"),
    "Z7": (0, 0, 0, 1, "l"),
    "X1Z7": (1, 0, 0, 1, "l"),
    "X7": (0, 0, 1, 0, "r"),
    "Z1": (0, 1, 0, 0, "r"),
    "Z1X7": (0, 1, 1, 0, "r"),
    "Y1": (1, 1, 0, 0, "full"),
    "Y7": (0, 0, 1, 1, "full"),
    "X1X7": (1, 0, 1, 0, "full"),
    "Z1Z7": (0, 1, 0, 1, "full"),
    "Y1Y7": (1, 1, 1, 1, "full"),
    "X1Y7": (1, 0, 1, 1, "full"),
    "Y1X7": (1, 1, 1, 0, "full"),
    "Z1Y7": (0, 1, 1, 1, "full"),
    "Y1Z7": (1, 1, 0, 1, "full"),
}

CORE_INSTRUCTIONS = ("X1", "Z1", "Y1", "X7", "X1X7", "Z1Z7", "Y1Y7")
HALF_LPU_L_INSTRUCTIONS = ("X1", "Z7", "X1Z7")
HALF_LPU_R_INSTRUCTIONS = ("X7", "Z1", "Z1X7")


def _norm_coord(i, j, ell, m):
    return (i % ell, j % m)


def _norm_node(node, ell, m):
    side, i, j = node
    if side not in ("L", "R"):
        raise ValueError(f"invalid side {side!r}")
    return (side, i % ell, j % m)


def _dual_node(node, ell, m):
    """Return xy * gamma^T with (alpha L)^T = alpha^T R and (alpha R)^T = alpha^T L."""
    side, i, j = node
    other = "R" if side == "L" else "L"
    return (other, (1 - i) % ell, (1 - j) % m)


def _edge_key(u, v):
    return (u, v) if u <= v else (v, u)


def _mask_from_nodes(nodes, ell, m):
    lm = ell * m
    mask = 0
    for side, i, j in nodes:
        idx = (0 if side == "L" else lm) + (i % ell) * m + (j % m)
        mask ^= 1 << idx
    return mask


def _poly_shift(terms, di, dj, ell, m):
    return tuple(((_norm_coord(i + di, j + dj, ell, m))) for i, j in terms)


def _poly_transpose(terms, ell, m):
    return tuple(_norm_coord(-i, -j, ell, m) for i, j in terms)


def _poly_to_mask(terms_l, terms_r, ell, m):
    lm = ell * m
    mask = 0
    for i, j in terms_l:
        mask ^= 1 << ((i % ell) * m + (j % m))
    for i, j in terms_r:
        mask ^= 1 << (lm + (i % ell) * m + (j % m))
    return mask


def _symp_commutes(a, b):
    """Return True iff symplectic Pauli vectors a=(ax, az), b=(bx, bz) commute."""
    ax, az = a
    bx, bz = b
    return ((ax & bz).bit_count() + (az & bx).bit_count()) % 2 == 0


def _symp_xor(a, b):
    return (a[0] ^ b[0], a[1] ^ b[1])


def _symp_to_int(p, n):
    return p[0] | (p[1] << n)


def _int_to_symp(v, n):
    mask = (1 << n) - 1
    return (v & mask, v >> n)


def _symp_weight(p):
    return (p[0] | p[1]).bit_count()


def _symp_rank(paulis, n):
    return len(echelon(_symp_to_int(p, n) for p in paulis))


def _symp_span_contains(p, paulis, n):
    basis = echelon(_symp_to_int(q, n) for q in paulis)
    return reduce_row(_symp_to_int(p, n), basis) == 0


def _symp_logical_dim(checks, n):
    """Number of logical qubits k = n - rank(S) for an isotropic stabilizer group."""
    for i in range(len(checks)):
        for j in range(i + 1, len(checks)):
            if not _symp_commutes(checks[i], checks[j]):
                raise ValueError(f"checks {i} and {j} anticommute")
    return n - _symp_rank(checks, n)


def perm_card_to_yoder(code_name):
    """Compute exact permutation list mapping card qubit index -> Yoder qubit index."""
    spec = SPECS[code_name]
    iso = CARD_ISOMORPHISM[code_name]
    ell, m = spec["ell"], spec["m"]
    lm = ell * m
    (m00, m01), (m10, m11) = iso["matrix"]
    rs_i, rs_j = iso["r_shift"]
    swap = iso["swap_lr"]

    perm = [0] * (2 * lm)
    for half in (0, 1):
        for i in range(ell):
            for j in range(m):
                card_q = half * lm + i * m + j
                yi = (m00 * i + m01 * j) % ell
                yj = (m10 * i + m11 * j) % m
                y_half = (1 - half) if swap else half
                if y_half == 1:
                    yi = (yi + rs_i) % ell
                    yj = (yj + rs_j) % m
                yoder_q = y_half * lm + yi * m + yj
                perm[card_q] = yoder_q
    if sorted(perm) != list(range(2 * lm)):
        raise ValueError("invalid permutation: not a bijection")
    return perm


class BBCode:
    """Exact Yoder et al. Eq. (27) bivariate bicycle code and Eqs. (31)-(36) basis."""

    def __init__(self, name):
        if name not in SPECS:
            raise ValueError(f"unknown code name {name!r}; expected one of {sorted(SPECS)}")
        spec = SPECS[name]
        self.name = name
        self.spec = spec
        self.ell = spec["ell"]
        self.m = spec["m"]
        self.lm = self.ell * self.m
        self.n = 2 * self.lm
        self.k = 12
        self.d = spec["d"]
        self.rounds = spec["rounds"]

        # Build X and Z check matrices (index = i * m + j)
        self.hx = []
        self.hz = []
        a_t = _poly_transpose(POLY_A, self.ell, self.m)
        b_t = _poly_transpose(POLY_B, self.ell, self.m)
        for i in range(self.ell):
            for j in range(self.m):
                self.hx.append(
                    _poly_to_mask(
                        _poly_shift(POLY_A, i, j, self.ell, self.m),
                        _poly_shift(POLY_B, i, j, self.ell, self.m),
                        self.ell,
                        self.m,
                    )
                )
                self.hz.append(
                    _poly_to_mask(
                        _poly_shift(b_t, i, j, self.ell, self.m),
                        _poly_shift(a_t, i, j, self.ell, self.m),
                        self.ell,
                        self.m,
                    )
                )

        # Verify CSS commutation and k = 12
        if any(parity(hx, hz) for hx in self.hx for hz in self.hz):
            raise ValueError("BB checks do not commute")
        if self.n - len(echelon(self.hx)) - len(echelon(self.hz)) != 12:
            raise ValueError("BB code dimension is not 12")

        # Build full 12-qubit logical basis Eqs. (31)-(36)
        p, q, r, s = spec["p"], spec["q"], spec["r"], spec["s"]
        alpha, beta = spec["alpha"], spec["beta"]
        p_t = _poly_transpose(p, self.ell, self.m)
        q_t = _poly_transpose(q, self.ell, self.m)
        r_t = _poly_transpose(r, self.ell, self.m)
        s_t = _poly_transpose(s, self.ell, self.m)

        self.x_log = []
        self.z_log = []
        for idx in range(6):
            ai, aj = alpha[idx]
            bi, bj = beta[idx]
            self.x_log.append(
                _poly_to_mask(
                    _poly_shift(p, ai, aj, self.ell, self.m),
                    _poly_shift(q, ai, aj, self.ell, self.m),
                    self.ell,
                    self.m,
                )
            )
            self.z_log.append(
                _poly_to_mask(
                    _poly_shift(s_t, bi + 1, bj + 1, self.ell, self.m),
                    _poly_shift(r_t, bi + 1, bj + 1, self.ell, self.m),
                    self.ell,
                    self.m,
                )
            )
        for idx in range(6):
            ai, aj = alpha[idx]
            bi, bj = beta[idx]
            self.x_log.append(
                _poly_to_mask(
                    _poly_shift(r, -bi, -bj, self.ell, self.m),
                    _poly_shift(s, -bi, -bj, self.ell, self.m),
                    self.ell,
                    self.m,
                )
            )
            self.z_log.append(
                _poly_to_mask(
                    _poly_shift(q_t, -ai + 1, -aj + 1, self.ell, self.m),
                    _poly_shift(p_t, -ai + 1, -aj + 1, self.ell, self.m),
                    self.ell,
                    self.m,
                )
            )

        # Verify logical basis commutation relations and independence
        for idx in range(12):
            if any(parity(self.x_log[idx], h) for h in self.hz):
                raise ValueError(f"Xbar_{idx+1} anticommutes with a Z check")
            if any(parity(self.z_log[idx], h) for h in self.hx):
                raise ValueError(f"Zbar_{idx+1} anticommutes with an X check")
            for jdx in range(12):
                want = 1 if idx == jdx else 0
                if parity(self.x_log[idx], self.z_log[jdx]) != want:
                    raise ValueError(f"basis commutation failed at ({idx+1}, {jdx+1})")

    def node_to_qubit(self, node):
        side, i, j = _norm_node(node, self.ell, self.m)
        return (0 if side == "L" else self.lm) + i * self.m + j

    def qubit_to_node(self, q):
        side = "L" if q < self.lm else "R"
        rem = q % self.lm
        return (side, rem // self.m, rem % self.m)

    def node_label(self, node):
        side, i, j = _norm_node(node, self.ell, self.m)
        return f"x^{i}y^{j}{side}"


def _build_half_graph(code, supp_nodes, extra_edges, side_label):
    """Build half-LPU graph (G_l or G_r) with exact Z-check & dual X-check matchings."""
    ell, m = code.ell, code.m
    verts = [_norm_node(v, ell, m) for v in supp_nodes]
    vset = set(verts)
    if len(vset) != len(verts):
        raise ValueError(f"duplicate vertices in G_{side_label}")

    # Find BB Z-checks touching exactly 2 qubits of supp_nodes (and assert none touch >2 or 1)
    supp_mask = _mask_from_nodes(verts, ell, m)
    base_edges = {}  # edge_key -> (u, v, z_check_idx, x_check_idx)
    z_for_edge = {}
    for zc, row in enumerate(code.hz):
        overlap = row & supp_mask
        if not overlap:
            continue
        qs = list(bits(overlap))
        if len(qs) != 2:
            raise ValueError(
                f"G_{side_label}: Z check {zc} overlaps logical support in {len(qs)} qubits"
            )
        u = code.qubit_to_node(qs[0])
        v = code.qubit_to_node(qs[1])
        ek = _edge_key(u, v)
        if ek in base_edges:
            raise ValueError(f"G_{side_label}: parallel edge {ek} from Z check {zc}")
        # Verify by ZX duality that dual nodes share a unique X check
        du_q = code.node_to_qubit(_dual_node(u, ell, m))
        dv_q = code.node_to_qubit(_dual_node(v, ell, m))
        x_hits = [xc for xc, xrow in enumerate(code.hx) if (xrow >> du_q & 1) and (xrow >> dv_q & 1)]
        if len(x_hits) != 1:
            raise ValueError(
                f"G_{side_label}: expected 1 dual X check for {ek}, found {len(x_hits)}"
            )
        xc = x_hits[0]
        base_edges[ek] = {
            "u": u,
            "v": v,
            "kind": "base",
            "side": side_label,
            "z_check": zc,
            "x_check": xc,
        }
        z_for_edge[ek] = zc

    # Check every incident X check on the dual operator is covered
    dual_mask = _mask_from_nodes([_dual_node(v, ell, m) for v in verts], ell, m)
    covered_x = {e["x_check"] for e in base_edges.values()}
    for xc, xrow in enumerate(code.hx):
        if xrow & dual_mask and xc not in covered_x:
            raise ValueError(f"G_{side_label}: X check {xc} incident to dual logical uncovered")

    edges = dict(base_edges)
    for eu, ev in extra_edges:
        u = _norm_node(eu, ell, m)
        v = _norm_node(ev, ell, m)
        if u not in vset or v not in vset:
            raise ValueError(f"G_{side_label}: expanding edge ({u}, {v}) not in vertex set")
        ek = _edge_key(u, v)
        if ek in edges:
            raise ValueError(f"G_{side_label}: expanding edge {ek} already exists")
        edges[ek] = {
            "u": u,
            "v": v,
            "kind": "extra",
            "side": side_label,
            "z_check": None,
            "x_check": None,
        }
    return verts, edges


def _cycle_edges(cycle_nodes, edge_dict, ell, m):
    """Convert a cyclic sequence of vertices into a list of edge keys."""
    nodes = [_norm_node(v, ell, m) for v in cycle_nodes]
    k = len(nodes)
    eks = []
    for i in range(k):
        ek = _edge_key(nodes[i], nodes[(i + 1) % k])
        if ek not in edge_dict:
            raise ValueError(f"cycle edge {ek} not found in graph")
        eks.append(ek)
    if len(set(eks)) != k:
        raise ValueError(f"repeated edge in cycle {nodes}")
    return tuple(eks)


class LPU:
    """Complete LPU graph G = (V, E, U) for gross (u=90) or two_gross (u=158)."""

    def __init__(self, code_name):
        self.code = BBCode(code_name)
        self.name = code_name
        spec = SPECS[code_name]
        ell, m = self.code.ell, self.code.m

        # Support nodes of X1 and X7
        supp_l = [("L", i, j) for i, j in spec["p"]] + [("R", i, j) for i, j in spec["q"]]
        supp_r = [("L", i, j) for i, j in spec["r"]] + [("R", i, j) for i, j in spec["s"]]

        verts_l, edges_l = _build_half_graph(self.code, supp_l, spec["extra_l"], "l")
        verts_r, edges_r = _build_half_graph(self.code, supp_r, spec["extra_r"], "r")

        self.v_bell_l = _norm_node(spec["v_bell_l"], ell, m)
        self.v_bell_r = _norm_node(spec["v_bell_r"], ell, m)
        if _dual_node(self.v_bell_l, ell, m) != self.v_bell_r:
            raise ValueError("v_Bell identification violates ZX duality")
        if self.v_bell_l not in verts_l or self.v_bell_r not in verts_r:
            raise ValueError("v_Bell nodes missing from half-graphs")

        # Unified vertex IDs: ("l", node) for V_l \ {v_bell}, ("r", node) for V_r \ {v_bell}, "bell" for v_Bell
        def vid_l(node):
            node = _norm_node(node, ell, m)
            return "bell" if node == self.v_bell_l else ("l", node)

        def vid_r(node):
            node = _norm_node(node, ell, m)
            return "bell" if node == self.v_bell_r else ("r", node)

        self.vid_l = vid_l
        self.vid_r = vid_r

        self.v_l = [vid_l(v) for v in verts_l if v != self.v_bell_l]
        self.v_r = [vid_r(v) for v in verts_r if v != self.v_bell_r]
        self.vertices = list(self.v_l) + ["bell"] + list(self.v_r)

        # Port map: vertex_id -> dict of {"X1": q, "Z7": q, "X7": q, "Z1": q}
        self.ports = {v: {} for v in self.vertices}
        for node in verts_l:
            v = vid_l(node)
            self.ports[v]["X1"] = self.code.node_to_qubit(node)
            self.ports[v]["Z7"] = self.code.node_to_qubit(_dual_node(node, ell, m))
        for node in verts_r:
            v = vid_r(node)
            self.ports[v]["X7"] = self.code.node_to_qubit(node)
            self.ports[v]["Z1"] = self.code.node_to_qubit(_dual_node(node, ell, m))

        # Unified edge list: integer edge indices 0..|E|-1
        # Order: E_l, E_r, B
        self.edges = []  # dict with u, v, set ("E_l", "E_r", "B"), kind, z_check, x_check
        self.edge_index_l = {}  # edge_key (node coords) -> edge_idx
        self.edge_index_r = {}  # edge_key (node coords) -> edge_idx
        self.edge_index_b = {}  # (vid_u, vid_v) -> edge_idx

        for ek in sorted(edges_l):
            info = edges_l[ek]
            idx = len(self.edges)
            self.edges.append({
                "u": vid_l(info["u"]),
                "v": vid_l(info["v"]),
                "set": "E_l",
                "kind": info["kind"],
                "z_check": info["z_check"],
                "x_check": info["x_check"],
            })
            self.edge_index_l[ek] = idx

        for ek in sorted(edges_r):
            info = edges_r[ek]
            idx = len(self.edges)
            self.edges.append({
                "u": vid_r(info["u"]),
                "v": vid_r(info["v"]),
                "set": "E_r",
                "kind": info["kind"],
                "z_check": info["z_check"],
                "x_check": info["x_check"],
            })
            self.edge_index_r[ek] = idx

        # Bridge edges (Eq. 39 / Eq. 63)
        b_l = [_norm_node(v, ell, m) for v in spec["bridge_l"]]
        b_r = [_norm_node(v, ell, m) for v in spec["bridge_r"]]
        if len(b_l) != len(b_r):
            raise ValueError("bridge_l and bridge_r length mismatch")
        # Verify top vertices form a path in G_l avoiding v_Bell, bottom form a path in G_r avoiding v_Bell
        for i in range(len(b_l) - 1):
            if _edge_key(b_l[i], b_l[i + 1]) not in self.edge_index_l:
                raise ValueError(f"bridge_l path broken between {b_l[i]} and {b_l[i+1]}")
            if _edge_key(b_r[i], b_r[i + 1]) not in self.edge_index_r:
                raise ValueError(f"bridge_r path broken between {b_r[i]} and {b_r[i+1]}")
        if self.v_bell_l in b_l or self.v_bell_r in b_r:
            raise ValueError("bridge path must avoid v_Bell")

        self.bridge_edge_ids = []
        for nl, nr in zip(b_l, b_r):
            vu, vv = vid_l(nl), vid_r(nr)
            idx = len(self.edges)
            self.edges.append({
                "u": vu,
                "v": vv,
                "set": "B",
                "kind": "bridge",
                "z_check": None,
                "x_check": None,
            })
            self.edge_index_b[(vu, vv)] = idx
            self.bridge_edge_ids.append(idx)

        self.e_l = [i for i, e in enumerate(self.edges) if e["set"] == "E_l"]
        self.e_r = [i for i, e in enumerate(self.edges) if e["set"] == "E_r"]
        self.b = [i for i, e in enumerate(self.edges) if e["set"] == "B"]

        # Cycle bases U_l, U_r, U_B (stored as tuples of edge indices)
        self.u_l = [
            tuple(self.edge_index_l[ek] for ek in _cycle_edges(cyc, edges_l, ell, m))
            for cyc in spec["u_l"]
        ]
        self.u_r = [
            tuple(self.edge_index_r[ek] for ek in _cycle_edges(cyc, edges_r, ell, m))
            for cyc in spec["u_r"]
        ]
        self.u_b = []
        # Squares along the bridge ladder
        for i in range(len(b_l) - 1):
            e_top = self.edge_index_l[_edge_key(b_l[i], b_l[i + 1])]
            e_bot = self.edge_index_r[_edge_key(b_r[i], b_r[i + 1])]
            e_b0 = self.bridge_edge_ids[i]
            e_b1 = self.bridge_edge_ids[i + 1]
            self.u_b.append((e_b0, e_top, e_b1, e_bot))
        # Extra triangle cycle (Eq. 40 / Eq. 64)
        tri0, tri1, tri2 = [_norm_node(v, ell, m) for v in spec["u_b_tri"]]
        e_tri_l = self.edge_index_l[_edge_key(tri0, tri1)]
        e_tri_b = self.edge_index_b[(vid_l(tri1), vid_r(tri2))]
        e_tri_r = self.edge_index_r[_edge_key(tri2, self.v_bell_r)]
        self.u_b.append((e_tri_l, e_tri_b, e_tri_r))

        self.cycles = (
            [(c, "U_l") for c in self.u_l]
            + [(c, "U_r") for c in self.u_r]
            + [(c, "U_B") for c in self.u_b]
        )

        # Verify every cycle is a valid closed loop in G (even degree at every vertex)
        for c, label in self.cycles:
            parity_v = {}
            for eid in c:
                e = self.edges[eid]
                parity_v[e["u"]] = parity_v.get(e["u"], 0) ^ 1
                parity_v[e["v"]] = parity_v.get(e["v"], 0) ^ 1
            if any(val for val in parity_v.values()):
                raise ValueError(f"cycle in {label} is not closed: {c}")

        # Verify cycle sets are linearly independent over GF(2)
        cyc_masks = [sum(1 << eid for eid in c) for c, _ in self.cycles]
        if len(echelon(cyc_masks)) != len(cyc_masks):
            raise ValueError("LPU cycle basis is not linearly independent")

    def census(self):
        """Return exact degree census table matching Fig. 5(b)/(c) plus v_Bell."""
        # Count degrees in the full connectivity graph (including BB data/check edges,
        # excluding the Bell-pair internal edge except when reported separately).
        table = {d: {s: 0 for s in ("V_l", "E_l", "U_l", "B", "U_B", "U_r", "E_r", "V_r")}
                 for d in (3, 4, 5, 6, 7)}

        def bump(deg, set_name):
            if deg not in table:
                table[deg] = {s: 0 for s in ("V_l", "E_l", "U_l", "B", "U_B", "U_r", "E_r", "V_r")}
            table[deg][set_name] += 1

        # Vertex degrees: (# graph edges incident) + (# BB port qubits = 2)
        v_deg = {v: 0 for v in self.vertices}
        for e in self.edges:
            v_deg[e["u"]] += 1
            v_deg[e["v"]] += 1
        for v in self.v_l:
            bump(v_deg[v] + len(set(self.ports[v].values())), "V_l")
        for v in self.v_r:
            bump(v_deg[v] + len(set(self.ports[v].values())), "V_r")

        # v_Bell is implemented as a Bell pair of two check qubits sharing 1 Bell edge
        v_bell_total_data = v_deg["bell"] + len(set(self.ports["bell"].values()))
        if v_bell_total_data % 2 != 0:
            raise ValueError(f"v_Bell total weight {v_bell_total_data} is odd")
        v_bell_each_deg = v_bell_total_data // 2 + 1

        # Edge degrees: 2 endpoints + (# cycles containing e) + (# BB checks attached)
        cyc_count = [0] * len(self.edges)
        for c, _ in self.cycles:
            for eid in c:
                cyc_count[eid] += 1
        for eid, e in enumerate(self.edges):
            bb_checks = (1 if e["z_check"] is not None else 0) + (1 if e["x_check"] is not None else 0)
            deg = 2 + cyc_count[eid] + bb_checks
            bump(deg, e["set"])

        # Cycle degrees: length of cycle
        for c, label in self.cycles:
            bump(len(c), label)

        total_qubits = (
            sum(sum(row.values()) for row in table.values()) + 2
        )
        return {
            "table": table,
            "v_bell_total_data": v_bell_total_data,
            "v_bell_each_deg": v_bell_each_deg,
            "total_qubits": total_qubits,
            "num_vertices": len(self.vertices),
            "num_edges": len(self.edges),
            "num_cycles": len(self.cycles),
            "num_v_l": len(self.v_l) + 1,
            "num_e_l": len(self.e_l),
            "num_u_l": len(self.u_l),
            "num_v_r": len(self.v_r) + 1,
            "num_e_r": len(self.e_r),
            "num_u_r": len(self.u_r),
            "num_b": len(self.b),
            "num_u_b": len(self.u_b),
        }

    def verify_c2(self):
        """Assert Control C2: every cell of Fig. 5(b)/(c) and total LPU size match."""
        spec = SPECS[self.name]
        c = self.census()
        expected = spec["fig5_census"]
        if c["table"] != expected:
            diffs = []
            all_degs = sorted(set(c["table"]) | set(expected))
            for d in all_degs:
                got_r = c["table"].get(d, {})
                exp_r = expected.get(d, {})
                for col in ("V_l", "E_l", "U_l", "B", "U_B", "U_r", "E_r", "V_r"):
                    if got_r.get(col, 0) != exp_r.get(col, 0):
                        diffs.append(f"deg={d}, col={col}: got {got_r.get(col, 0)}, exp {exp_r.get(col, 0)}")
            raise ValueError(f"Control C2 census mismatch for {self.name}: " + "; ".join(diffs))
        if c["total_qubits"] != spec["lpu_size"]:
            raise ValueError(
                f"Control C2 total qubits mismatch for {self.name}: "
                f"got {c['total_qubits']}, exp {spec['lpu_size']}"
            )
        if c["v_bell_each_deg"] != spec["v_bell_deg"]:
            raise ValueError(
                f"Control C2 v_Bell degree mismatch for {self.name}: "
                f"got {c['v_bell_each_deg']}, exp {spec['v_bell_deg']}"
            )
        return c


def _target_logical_symp(code, name):
    hx1, hz1, hx7, hz7, _ = INSTRUCTION_SUPPORT[name]
    lx = (code.x_log[0] if hx1 else 0) ^ (code.x_log[6] if hx7 else 0)
    lz = (code.z_log[0] if hz1 else 0) ^ (code.z_log[6] if hz7 else 0)
    return (lx, lz)


def _basis_pairing(name):
    """Return consistent (basis_label, init_edge, split_basis) per He et al. Def. 2 / Rem. 3."""
    hx1, hz1, hx7, hz7, _ = INSTRUCTION_SUPPORT[name]
    has_x = bool(hx1 or hx7)
    has_z = bool(hz1 or hz7)
    if has_z and not has_x:
        # Pure Z: Def. 2 basis (A_v ~ Z_E, B_C ~ X_E, Sbar ~ X_E) -> Init |+>, Split X
        return {"basis": "def2", "init": "RX", "split": "MX", "edge_vertex_pauli": "Z", "edge_cycle_pauli": "X"}
    # Pure X or mixed X/Z (CSS-X or non-CSS): Rem. 3 dual basis (A_v ~ X_E, B_C ~ Z_E, Sbar ~ Z_E) -> Init |0>, Split Z
    return {"basis": "rem3", "init": "R", "split": "M", "edge_vertex_pauli": "X", "edge_cycle_pauli": "Z"}


def _spanning_tree_paths(active_vertices, active_edges, edge_list):
    """Compute spanning-tree paths from root vertex and fundamental cycles on active subgraph."""
    vlist = list(active_vertices)
    v_to_idx = {v: i for i, v in enumerate(vlist)}
    adj = {v: [] for v in vlist}
    for local_e, eid in enumerate(active_edges):
        u, v = edge_list[eid]["u"], edge_list[eid]["v"]
        adj[u].append((v, local_e))
        adj[v].append((u, local_e))

    root = vlist[0]
    paths = {root: 0}
    stack = [root]
    while stack:
        u = stack.pop()
        for v, local_e in adj[u]:
            if v not in paths:
                paths[v] = paths[u] ^ (1 << local_e)
                stack.append(v)
    if len(paths) != len(vlist):
        raise ValueError("disconnected active LPU subgraph")

    # Verify boundary of every path equals {root, v}
    endpoints = [
        (1 << v_to_idx[edge_list[eid]["u"]]) ^ (1 << v_to_idx[edge_list[eid]["v"]])
        for eid in active_edges
    ]
    for v, pmask in paths.items():
        want = 0 if v == root else ((1 << v_to_idx[root]) ^ (1 << v_to_idx[v]))
        got = reduce(xor, (endpoints[le] for le in bits(pmask)), 0)
        if got != want:
            raise ValueError(f"broken split-frame path boundary at {v}")

    # Fundamental cycles
    cycles = []
    for local_e, eid in enumerate(active_edges):
        u, v = edge_list[eid]["u"], edge_list[eid]["v"]
        cyc = paths[u] ^ paths[v] ^ (1 << local_e)
        if cyc:
            cycles.append(cyc)
    expected_rank = len(active_edges) - len(vlist) + 1
    if len(echelon(cycles)) != expected_rank:
        raise ValueError("incomplete fundamental cycle basis for split frame")
    return root, paths, cycles


class DeformedLPU:
    """Deformed merged code for a single in-module instruction in <X1, Z1, X7, Z7>."""

    def __init__(self, lpu, instruction, drop_cycle_indices=(), drop_edge_indices=()):
        if instruction not in INSTRUCTION_SUPPORT:
            raise ValueError(
                f"unknown instruction {instruction!r}; expected one of {sorted(INSTRUCTION_SUPPORT)}"
            )
        self.lpu = lpu
        self.code = lpu.code
        self.instruction = instruction
        hx1, hz1, hx7, hz7, half = INSTRUCTION_SUPPORT[instruction]
        self.half = half
        self.pairing = _basis_pairing(instruction)
        self.is_pure_z = self.pairing["basis"] == "def2"

        # Active subgraph (half-LPU l, half-LPU r, or full LPU)
        if half == "l":
            self.active_vertices = list(lpu.v_l) + ["bell"]
            self.active_edges = list(lpu.e_l)
            self.active_cycles = [(c, "U_l") for c in lpu.u_l]
        elif half == "r":
            self.active_vertices = ["bell"] + list(lpu.v_r)
            self.active_edges = list(lpu.e_r)
            self.active_cycles = [(c, "U_r") for c in lpu.u_r]
        else:
            self.active_vertices = list(lpu.vertices)
            self.active_edges = list(range(len(lpu.edges)))
            self.active_cycles = list(lpu.cycles)

        # Negative-control hooks (for unit testing)
        drop_e = set(drop_edge_indices)
        if drop_e:
            self.active_edges = [eid for eid in self.active_edges if eid not in drop_e]
        drop_c = set(drop_cycle_indices)
        if drop_c:
            self.active_cycles = [
                cl for i, cl in enumerate(self.active_cycles) if i not in drop_c
            ]
        active_edge_set = set(self.active_edges)

        self.edge_to_local = {eid: i for i, eid in enumerate(self.active_edges)}
        self.n_data = self.code.n
        self.n_edge = len(self.active_edges)
        self.n = self.n_data + self.n_edge

        # Map each BB check to its attached active edge qubits
        x_check_edge_mask = [0] * len(self.code.hx)
        z_check_edge_mask = [0] * len(self.code.hz)
        for eid in self.active_edges:
            e = lpu.edges[eid]
            le = self.edge_to_local[eid]
            use_z = (e["set"] == "E_l" and hx1) or (e["set"] == "E_r" and hx7)
            use_x = (e["set"] == "E_l" and hz7) or (e["set"] == "E_r" and hz1)
            if use_z and e["z_check"] is not None:
                z_check_edge_mask[e["z_check"]] ^= 1 << (self.n_data + le)
            if use_x and e["x_check"] is not None:
                x_check_edge_mask[e["x_check"]] ^= 1 << (self.n_data + le)

        # Build vertex checks A_v (symplectic pairs (px, pz))
        self.vertex_checks = []  # list of dict(vid, px, pz, is_bell, bell_split)
        for v in self.active_vertices:
            inc_edge_mask = 0
            inc_local_edges = []
            for eid in self.active_edges:
                e = lpu.edges[eid]
                if e["u"] == v or e["v"] == v:
                    le = self.edge_to_local[eid]
                    inc_edge_mask |= 1 << (self.n_data + le)
                    inc_local_edges.append(le)
            data_px, data_pz = 0, 0
            vp = lpu.ports[v]
            if hx1 and "X1" in vp:
                data_px ^= 1 << vp["X1"]
            if hz1 and "Z1" in vp:
                data_pz ^= 1 << vp["Z1"]
            if hx7 and "X7" in vp:
                data_px ^= 1 << vp["X7"]
            if hz7 and "Z7" in vp:
                data_pz ^= 1 << vp["Z7"]
            if self.is_pure_z:
                px, pz = data_px, data_pz | inc_edge_mask
            else:
                px, pz = data_px | inc_edge_mask, data_pz
            self.vertex_checks.append({
                "vid": v,
                "px": px,
                "pz": pz,
                "data_px": data_px,
                "data_pz": data_pz,
                "inc_edges": tuple(inc_local_edges),
                "is_bell": (v == "bell" and half == "full"),
            })

        # Build deformed BB checks Sbar
        self.deformed_x_checks = []
        for idx, row in enumerate(self.code.hx):
            em = x_check_edge_mask[idx]
            if self.is_pure_z:
                self.deformed_x_checks.append((row | em, 0))
            else:
                self.deformed_x_checks.append((row, em))

        self.deformed_z_checks = []
        for idx, row in enumerate(self.code.hz):
            em = z_check_edge_mask[idx]
            if self.is_pure_z:
                self.deformed_z_checks.append((em, row))
            else:
                self.deformed_z_checks.append((0, row | em))

        # Build cycle checks B_C
        self.cycle_checks = []
        self.cycle_labels = []
        for cyc, label in self.active_cycles:
            if not set(cyc) <= active_edge_set:
                continue
            em = 0
            for eid in cyc:
                em ^= 1 << (self.n_data + self.edge_to_local[eid])
            if self.is_pure_z:
                self.cycle_checks.append((em, 0))
            else:
                self.cycle_checks.append((0, em))
            self.cycle_labels.append(label)

        self.all_checks = (
            [(vc["px"], vc["pz"]) for vc in self.vertex_checks]
            + self.deformed_x_checks
            + self.deformed_z_checks
            + self.cycle_checks
        )
        self.target_logical = _target_logical_symp(self.code, instruction)
        self.is_css = all((px == 0 or pz == 0) for px, pz in self.all_checks)

    def verify(self):
        """Verify commutation, projection, surviving k'=11, basis pairing, and split frame."""
        # 1. Exact Pauli commutation & surviving dimension k' = 11
        k_prime = _symp_logical_dim(self.all_checks, self.n)
        if k_prime != 11:
            raise ValueError(f"{self.instruction}: expected k'=11, got {k_prime}")

        # 2. Exact projection: product of all vertex checks == target logical L
        prod_x, prod_z = 0, 0
        for vc in self.vertex_checks:
            prod_x ^= vc["px"]
            prod_z ^= vc["pz"]
        if (prod_x, prod_z) != self.target_logical:
            raise ValueError(
                f"{self.instruction}: product of vertex checks != target logical L"
            )

        # 3. Verify exact logical action on BB data:
        #    (a) No extra data-only stabilizer beyond <S, L> is created
        #    (b) L itself IS in data_only_span (already verified by prod(A_v) == L)
        #    (c) Every deformed BB check restricts to its original BB check on data
        #    (d) Projected centralizer on data equals exact commutant of <S, L>
        data_mask = (1 << self.n_data) - 1
        edge_mask = ((1 << self.n_edge) - 1) << self.n_data

        def pack_edge_high(p):
            px, pz = p
            d_part = (px & data_mask) | ((pz & data_mask) << self.n_data)
            e_part = (px >> self.n_data) | ((pz >> self.n_data) << self.n_edge)
            return d_part | (e_part << (2 * self.n_data))

        def unpack_data(val):
            d_part = val & ((1 << (2 * self.n_data)) - 1)
            return (d_part & data_mask, d_part >> self.n_data)

        ech = echelon(pack_edge_high(p) for p in self.all_checks)
        data_only_span = echelon(
            _symp_to_int(unpack_data(row), self.n_data)
            for row in ech.values()
            if (row >> (2 * self.n_data)) == 0
        )
        old_stabs = (
            [(hx, 0) for hx in self.code.hx]
            + [(0, hz) for hz in self.code.hz]
            + [self.target_logical]
        )
        expected_span = echelon(_symp_to_int(p, self.n_data) for p in old_stabs)
        if any(reduce_row(r, expected_span) for r in data_only_span.values()):
            raise ValueError(
                f"{self.instruction}: unexpected extra data-only stabilizer beyond <S, L>"
            )
        if reduce_row(_symp_to_int(self.target_logical, self.n_data), data_only_span) != 0:
            raise ValueError(f"{self.instruction}: target logical L not in data-only stabilizer span")

        # (d) Compute symplectic centralizer of all_checks via kernel of M * Lambda
        # M * Lambda * p^T = 0 where symplectic bit order is (x_0..x_{n-1}, z_0..z_{n-1})
        comm_rows = []
        for px, pz in self.all_checks:
            # Row is (pz, px) because (px, pz) Lambda (qx, qz)^T = px*qz + pz*qx
            comm_rows.append(pz | (px << self.n))
        cent_basis = kernel(comm_rows, 2 * self.n)
        proj_cent = echelon(
            _symp_to_int((c & data_mask, (c >> self.n) & data_mask), self.n_data)
            for c in cent_basis
        )
        # Expected commutant of <old_stabs> on data: kernel of old_stabs * Lambda
        old_comm_rows = [pz | (px << self.n_data) for px, pz in old_stabs]
        expected_cent = echelon(kernel(old_comm_rows, 2 * self.n_data))
        if any(reduce_row(r, proj_cent) for r in expected_cent.values()):
            raise ValueError(
                f"{self.instruction}: a surviving logical or stabilizer has no lift "
                f"(proj_cent rank {len(proj_cent)}, expected_cent rank {len(expected_cent)})"
            )
        # Also verify no data-only Pauli in centralizer anticommutes with L (redundant with
        # L in data_only_span, checked explicitly for clarity).
        if any(
            not _symp_commutes(unpack_data(row), self.target_logical)
            for row in ech.values()
            if (row >> (2 * self.n_data)) == 0
        ):
            raise ValueError(f"{self.instruction}: data-only stabilizer anticommutes with L")

        # 4. Split-frame spanning tree & cycle constraints
        root, paths, fund_cycles = _spanning_tree_paths(
            self.active_vertices, self.active_edges, self.lpu.edges
        )
        # Verify every declared cycle check is in the fundamental cycle space
        cyc_ech = echelon(fund_cycles)
        for cyc, label in self.active_cycles:
            if not set(cyc) <= set(self.edge_to_local):
                continue
            cmask = sum(1 << self.edge_to_local[eid] for eid in cyc)
            if reduce_row(cmask, cyc_ech) != 0:
                raise ValueError(f"{self.instruction}: cycle in {label} outside cycle space")

        # 5. Consistent Init/Split basis pairing check (Def. 2 <-> |+>/X, Rem. 3 <-> |0>/Z)
        # Verify every edge check (cycle + deformed BB check) acts ONLY with split_pauli on edges
        split_pauli = self.pairing["edge_cycle_pauli"]
        for px, pz in self.deformed_x_checks + self.deformed_z_checks + self.cycle_checks:
            ex = px & edge_mask
            ez = pz & edge_mask
            if split_pauli == "X" and ez != 0:
                raise ValueError(f"{self.instruction}: Def.2 pairing violated (Z on edge)")
            if split_pauli == "Z" and ex != 0:
                raise ValueError(f"{self.instruction}: Rem.3 pairing violated (X on edge)")

        return {
            "instruction": self.instruction,
            "half": self.half,
            "is_css": self.is_css,
            "n_data": self.n_data,
            "n_edge": self.n_edge,
            "n_total": self.n,
            "k_prime": k_prime,
            "num_vertex_checks": len(self.vertex_checks),
            "num_cycle_checks": len(self.cycle_checks),
            "num_total_checks": len(self.all_checks),
            "basis_pairing": self.pairing["basis"],
            "init": self.pairing["init"],
            "split": self.pairing["split"],
            "split_cycle_rank": len(cyc_ech),
            "split_root": str(root),
            "target_weight": _symp_weight(self.target_logical),
        }
