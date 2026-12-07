"""Elementary abelian 2-group Pauli fault-bundle models and discrete-tick circuit compiler.

Zero IEEE-754 floats; Python 3.10+ standard library + `fractions.Fraction` +
`ftqc.provenance` only. Enforces mandatory positive pricing on all operations
and live-wire IDLEs (`UNCOSTED-NONCSS-SPAM`, `MISSING-LIVE-IDLE`) and deterministic
PREP preimage compatibility (`F1`).
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Sequence

from ftqc.provenance import bootloops_provenance, digest, reject_floats

from .symplectic import SymplecticCode, pauli_weight, symplectic_inner

# Single-qubit Clifford action matrices on (x_bit, z_bit) -> (out_x, out_z) in Heisenberg backward picture
# Forward conjugation P_out = U P_in U^dag; equivalently backward U^dag P_out U:
# Stored as tuple ((x_of_X, z_of_X), (x_of_Z, z_of_Z)) for FORWARD U P U^dag.
FORWARD_1Q_CLIFFORD: dict[str, tuple[tuple[int, int], tuple[int, int]]] = {
    "I": ((1, 0), (0, 1)),
    "X": ((1, 0), (0, 1)),  # modulo sign!
    "Y": ((1, 0), (0, 1)),
    "Z": ((1, 0), (0, 1)),
    "H": ((0, 1), (1, 0)),
    "S": ((1, 1), (0, 1)),
    "SDG": ((1, 1), (0, 1)),
    "HS": ((1, 1), (1, 0)),
    "SH": ((0, 1), (1, 1)),
    "HSH": ((1, 0), (1, 1)),
}


def _to_fraction(val: Fraction | int | str, label: str) -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (Fraction, int, str)):
        raise ValueError(f"FLOAT-FORBIDDEN: {label} must be exact int/str/Fraction, got {type(val).__name__}")
    return Fraction(val)


def _ceil_div(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError("denominator must be positive")
    if num <= 0:
        return 0
    return (num + den - 1) // den


class FaultBundleModel:
    """Bipartite detector/location model with elementary abelian 2-group fault locations."""

    def __init__(
        self,
        name: str,
        n_locs: int,
        n_det: int,
        n_obs: int,
        m_bits: Sequence[int],
        s_table: Sequence[Sequence[int]],
        o_table: Sequence[Sequence[int]],
        probs: Sequence[Fraction | int | str],
        *,
        dual_generators: Sequence[dict[int, int]] = (),
        retry_factors: Sequence[Fraction | int | str] | None = None,
        retry_groups: Sequence[int] | None = None,
        exhaustion_budget: Fraction | int | str = Fraction(0, 1),
        meta: dict[str, Any] | None = None,
    ) -> None:
        self.name = str(name)
        self.n_locs = int(n_locs)
        self.n_det = int(n_det)
        self.n_obs = int(n_obs)
        if self.n_locs <= 0 or self.n_det < 0 or self.n_obs < 0:
            raise ValueError("INVALID-BUNDLE-MODEL: bad dimensions")
        if len(m_bits) != self.n_locs or len(s_table) != self.n_locs or len(o_table) != self.n_locs or len(probs) != self.n_locs:
            raise ValueError("INVALID-BUNDLE-MODEL: location array length mismatch")

        self.m_bits: tuple[int, ...] = tuple(int(m) for m in m_bits)
        self.s_table: list[tuple[int, ...]] = []
        self.o_table: list[tuple[int, ...]] = []
        self.probs: list[Fraction] = []
        lim_det = 1 << self.n_det
        lim_obs = 1 << self.n_obs

        for loc in range(self.n_locs):
            ml = self.m_bits[loc]
            if ml not in (1, 2, 4):
                raise ValueError(f"INVALID-BUNDLE-DEGREE: location {loc} has m_l={ml}, expected in {{1, 2, 4}}")
            n_br = 1 << ml
            st = tuple(int(x) for x in s_table[loc])
            ot = tuple(int(x) for x in o_table[loc])
            if len(st) != n_br or len(ot) != n_br:
                raise ValueError(f"INVALID-BUNDLE-TABLE: location {loc} expected {n_br} branches")
            if st[0] != 0 or ot[0] != 0:
                raise ValueError(f"HOMOMORPHISM-ERROR: branch 0 at location {loc} must have zero s and o")
            # Enforce abelian 2-group homomorphism on XOR basis generators & pairs
            gens = [1 << j for j in range(ml)]
            for b in range(n_br):
                if st[b] < 0 or st[b] >= lim_det or ot[b] < 0 or ot[b] >= lim_obs:
                    raise ValueError(f"SYNDROME-OUT-OF-RANGE: loc={loc}, branch={b}")
                exp_s = 0
                exp_o = 0
                for j, g in enumerate(gens):
                    if (b >> j) & 1:
                        exp_s ^= st[g]
                        exp_o ^= ot[g]
                if st[b] != exp_s or ot[b] != exp_o:
                    raise ValueError(
                        f"HOMOMORPHISM-ERROR: location {loc} branch {b} violates XOR linearity"
                    )
            self.s_table.append(st)
            self.o_table.append(ot)
            p_val = _to_fraction(probs[loc], f"probs[{loc}]")
            if p_val < 0 or p_val > 1:
                raise ValueError(f"INVALID-PROBABILITY: probs[{loc}]={p_val}")
            self.probs.append(p_val)

        if retry_factors is None:
            self.retry_factors = [Fraction(1, 1)] * self.n_locs
        else:
            if len(retry_factors) != self.n_locs:
                raise ValueError("retry_factors length mismatch")
            self.retry_factors = [_to_fraction(rf, f"retry_factors[{i}]") for i, rf in enumerate(retry_factors)]
        self.retry_groups = (
            tuple(int(g) for g in retry_groups) if retry_groups is not None else tuple(range(self.n_locs))
        )
        self.exhaustion_budget = _to_fraction(exhaustion_budget, "exhaustion_budget")
        if self.exhaustion_budget < 0:
            raise ValueError("exhaustion_budget cannot be negative")

        self.meta: dict[str, Any] = dict(meta or {})
        reject_floats(self.meta, "FaultBundleModel.meta")

        # Exact footprints D_ell, detector neighborhoods L_c, G^1_loc, and detector graph D
        self.footprints: list[int] = []
        self.det_adj: list[int] = [0] * self.n_det
        for loc in range(self.n_locs):
            fp = 0
            for sb in self.s_table[loc]:
                fp |= sb
            self.footprints.append(fp)
            u = fp
            while u:
                lsb = u & -u
                c = lsb.bit_length() - 1
                self.det_adj[c] |= 1 << loc
                u ^= lsb

        # Nonzero-dual generators G_dual subset ker(s) cap ker(o)
        self.dual_generators: list[dict[int, int]] = []
        for idx, gen in enumerate(dual_generators):
            clean_g = {int(k): int(v) for k, v in gen.items() if int(v) != 0}
            if self.syndrome(clean_g) != 0 or self.observable(clean_g) != 0:
                raise ValueError(f"INVALID-DUAL-GENERATOR: generator {idx} fails ker(s) cap ker(o)")
            if clean_g:
                self.dual_generators.append(clean_g)

        self._g1_adj: list[int] | None = None
        self._det_graph_adj: list[int] | None = None
        self._sparsity_cache: dict[str, int] | None = None

    def syndrome(self, cfg: dict[int, int] | Sequence[int]) -> int:
        s = 0
        if isinstance(cfg, dict):
            for loc, br in cfg.items():
                if br:
                    s ^= self.s_table[loc][br]
        else:
            for loc, br in enumerate(cfg):
                if br:
                    s ^= self.s_table[loc][br]
        return s

    def observable(self, cfg: dict[int, int] | Sequence[int]) -> int:
        o = 0
        if isinstance(cfg, dict):
            for loc, br in cfg.items():
                if br:
                    o ^= self.o_table[loc][br]
        else:
            for loc, br in enumerate(cfg):
                if br:
                    o ^= self.o_table[loc][br]
        return o

    @property
    def g1_adj(self) -> list[int]:
        """Location graph G^1_loc bitmask adjacency (`l != l'` with D_l cap D_l' != empty)."""
        if self._g1_adj is None:
            adj = [0] * self.n_locs
            for loc in range(self.n_locs):
                u = self.footprints[loc]
                nb = 0
                while u:
                    lsb = u & -u
                    nb |= self.det_adj[lsb.bit_length() - 1]
                    u ^= lsb
                adj[loc] = nb & ~(1 << loc)
            self._g1_adj = adj
        return self._g1_adj

    @property
    def det_graph_adj(self) -> list[int]:
        """Detector graph D bitmask adjacency (`c != c'` sharing >=1 location footprint)."""
        if self._det_graph_adj is None:
            adj = [0] * self.n_det
            for loc in range(self.n_locs):
                fp = self.footprints[loc]
                u = fp
                while u:
                    lsb = u & -u
                    c = lsb.bit_length() - 1
                    adj[c] |= fp & ~(1 << c)
                    u ^= lsb
            self._det_graph_adj = adj
        return self._det_graph_adj

    def g1_neighbors_list(self, loc: int) -> list[int]:
        u = self.g1_adj[loc]
        out: list[int] = []
        while u:
            lsb = u & -u
            out.append(lsb.bit_length() - 1)
            u ^= lsb
        return out

    def sparsity_params(self) -> dict[str, int]:
        if self._sparsity_cache is not None:
            return dict(self._sparsity_cache)
        w_min_chk = min((m.bit_count() for m in self.det_adj), default=0)
        L_max = max((m.bit_count() for m in self.det_adj), default=0)
        J_max = max((fp.bit_count() for fp in self.footprints), default=0)
        mu_max = 0
        for l1 in range(self.n_locs):
            f1 = self.footprints[l1]
            u = self.g1_adj[l1]
            while u:
                lsb = u & -u
                l2 = lsb.bit_length() - 1
                if l2 > l1:
                    ov = (f1 & self.footprints[l2]).bit_count()
                    if ov > mu_max:
                        mu_max = ov
                u ^= lsb
        self._sparsity_cache = {
            "n_locs": self.n_locs,
            "n_det": self.n_det,
            "n_obs": self.n_obs,
            "w_min_chk": w_min_chk,
            "L_max": L_max,
            "J_max": J_max,
            "mu_max": mu_max,
        }
        return dict(self._sparsity_cache)

    def g1_ball(self, seed_mask: int, radius: int) -> int:
        cur = int(seed_mask)
        frontier = cur
        adj = self.g1_adj
        for _ in range(radius):
            nxt = 0
            u = frontier
            while u:
                lsb = u & -u
                nxt |= adj[lsb.bit_length() - 1]
                u ^= lsb
            frontier = nxt & ~cur
            cur |= frontier
            if not frontier:
                break
        return cur

    def det_components(self, det_mask: int, radius: int = 1) -> list[int]:
        """Decompose active detector subset `det_mask` into connected components in D^radius."""
        if radius < 1:
            raise ValueError("radius must be >= 1")
        d_adj = self.det_graph_adj
        # Precompute r-step reachability on demand when det_mask != 0
        rem = int(det_mask)
        comps: list[int] = []
        while rem:
            lsb = rem & -rem
            seed = lsb
            comp = seed
            frontier = seed
            while frontier:
                # 1..radius hops from frontier inside rem
                reach = frontier
                step_front = frontier
                for _ in range(radius):
                    nxt = 0
                    u = step_front
                    while u:
                        ul = u & -u
                        nxt |= d_adj[ul.bit_length() - 1]
                        u ^= ul
                    step_front = nxt & ~reach
                    reach |= step_front
                    if not step_front:
                        break
                new_in_rem = reach & rem & ~comp
                comp |= new_in_rem
                frontier = new_in_rem
            comps.append(comp)
            rem &= ~comp
        return comps

    def location_components(self, loc_mask: int, radius: int = 1) -> list[int]:
        """Decompose active location subset `loc_mask` into connected components in (G^1_loc)^radius."""
        if radius < 1:
            raise ValueError("radius must be >= 1")
        adj = self.g1_adj
        rem = int(loc_mask)
        comps: list[int] = []
        while rem:
            lsb = rem & -rem
            comp = lsb
            frontier = lsb
            while frontier:
                reach = frontier
                step_front = frontier
                for _ in range(radius):
                    nxt = 0
                    u = step_front
                    while u:
                        ul = u & -u
                        nxt |= adj[ul.bit_length() - 1]
                        u ^= ul
                    step_front = nxt & ~reach
                    reach |= step_front
                    if not step_front:
                        break
                new_in_rem = reach & rem & ~comp
                comp |= new_in_rem
                frontier = new_in_rem
            comps.append(comp)
            rem &= ~comp
        return comps

    @classmethod
    def from_symplectic_code(
        cls,
        code: SymplecticCode,
        *,
        prior_p: Fraction | int | str = Fraction(1, 1000),
        probs: Sequence[Fraction | int | str] | None = None,
        include_observables: bool = True,
    ) -> FaultBundleModel:
        """Build exact 3-branch ({X, Z, Y} = {1, 2, 3}) static FaultBundleModel from SymplecticCode."""
        n = code.n
        c = len(code.checks)
        sx_list = [0] * n
        sz_list = [0] * n
        for r, (ax, az) in enumerate(code.checks):
            rbit = 1 << r
            u = az
            while u:
                lsb = u & -u
                sx_list[lsb.bit_length() - 1] |= rbit
                u ^= lsb
            u = ax
            while u:
                lsb = u & -u
                sz_list[lsb.bit_length() - 1] |= rbit
                u ^= lsb
        s_table: list[tuple[int, int, int, int]] = [
            (0, sx_list[q], sz_list[q], sx_list[q] ^ sz_list[q]) for q in range(n)
        ]

        if include_observables:
            pairs = code.logical_pairs(reduce_weight=False)
            n_obs = 2 * len(pairs)
            ox_list = [0] * n
            oz_list = [0] * n
            for j, (xl, zl) in enumerate(pairs):
                b0 = 1 << (2 * j)
                b1 = 1 << (2 * j + 1)
                for mask, ob in ((zl[1], b0), (xl[1], b1)):
                    u = mask
                    while u:
                        lsb = u & -u
                        ox_list[lsb.bit_length() - 1] |= ob
                        u ^= lsb
                for mask, ob in ((zl[0], b0), (xl[0], b1)):
                    u = mask
                    while u:
                        lsb = u & -u
                        oz_list[lsb.bit_length() - 1] |= ob
                        u ^= lsb
            o_table: list[tuple[int, int, int, int]] = [
                (0, ox_list[q], oz_list[q], ox_list[q] ^ oz_list[q]) for q in range(n)
            ]
        else:
            n_obs = 0
            o_table = [(0, 0, 0, 0)] * n

        if probs is None:
            p_f = _to_fraction(prior_p, "prior_p")
            p_vec = [p_f] * n
        else:
            p_vec = [_to_fraction(pv, f"probs[{i}]") for i, pv in enumerate(probs)]

        duals: list[dict[int, int]] = []
        for ax, az in code.checks:
            cfg: dict[int, int] = {}
            u = ax | az
            while u:
                lsb = u & -u
                q = lsb.bit_length() - 1
                xb = (ax >> q) & 1
                zb = (az >> q) & 1
                cfg[q] = (xb) | (zb << 1)
                u ^= lsb
            if cfg:
                duals.append(cfg)

        return cls(
            f"{code.name}_static",
            n,
            c,
            n_obs,
            [2] * n,
            s_table,
            o_table,
            p_vec,
            dual_generators=duals,
            meta={"source": "static", "code_name": code.name, "code_sha256": code.canonical_sha256()},
        )


def apply_ng_preskill_retry_budget(
    probs: Sequence[Fraction],
    retry_blocks: Sequence[tuple[Sequence[int], Fraction | int | str, int | None]],
) -> tuple[list[Fraction], Fraction]:
    """Scale delivered ancilla location weights by `(1 - rho_rej)^{-1}` + add `rho_rej^{R_max}` penalty.

    Implements `T-3b`: refuses missing finite `R_max` or `rho_rej` outside [0, 1).
    """
    scaled = [_to_fraction(p, f"p[{i}]") for i, p in enumerate(probs)]
    tot_exh = Fraction(0, 1)
    for idx, (locs, rho_in, r_max) in enumerate(retry_blocks):
        rho = _to_fraction(rho_in, f"retry_blocks[{idx}].rho")
        if rho < 0 or rho >= 1:
            raise ValueError(f"INVALID-RETRY-REJECTION: rho={rho} must lie in [0, 1)")
        if rho > 0:
            if r_max is None or int(r_max) < 1:
                raise ValueError(f"UNCOSTED-RETRY-EXHAUSTION: finite R_max >= 1 required for retry block {idx}")
            rm = int(r_max)
            tot_exh += rho ** rm
            factor = (Fraction(1, 1) - rho) ** -1
            for l in locs:
                scaled[int(l)] = scaled[int(l)] * factor
    return scaled, tot_exh


class SyncCircuit:
    """Discrete-tick Clifford + Pauli-SPAM circuit enforcing mandatory IDLEs & nonzero cost."""

    def __init__(self, n_qubits: int, *, name: str = "sync_circuit", strict_pricing: bool = True) -> None:
        self.n_qubits = int(n_qubits)
        self.name = str(name)
        self.strict_pricing = bool(strict_pricing)
        self.ticks: list[list[dict[str, Any]]] = []
        self.measurements: list[dict[str, Any]] = []
        self.active_qubits: set[int] = set()

    def add_tick(
        self,
        ops: Sequence[tuple[Any, ...]],
        *,
        live_qubits: Sequence[int] | None = None,
    ) -> None:
        """Add one parallel tick of operations: `(op_name, qubits_tuple, cost_fraction)`.

        Raises `MISSING-LIVE-IDLE` if any qubit in `live_qubits` (or previously prepared
        and unmeasured qubit) lacks an operation or explicit `IDLE` at this tick.
        Raises `UNCOSTED-NONCSS-SPAM` if `strict_pricing=True` and any op has `cost <= 0`.
        """
        tick_rec: list[dict[str, Any]] = []
        touched: set[int] = set()
        for raw in ops:
            if len(raw) != 3:
                raise ValueError(f"op tuple must be (name, qubits, cost), got {raw!r}")
            op_name = str(raw[0]).upper()
            q_raw = raw[1]
            qubits = (int(q_raw),) if isinstance(q_raw, int) else tuple(int(q) for q in q_raw)
            cost = _to_fraction(raw[2], f"{op_name}_cost")
            if self.strict_pricing and cost <= 0:
                raise ValueError(
                    f"UNCOSTED-NONCSS-SPAM: operation {op_name}{qubits} has non-positive cost {cost}"
                )
            for q in qubits:
                if not (0 <= q < self.n_qubits):
                    raise ValueError(f"qubit {q} out of range 0..{self.n_qubits - 1}")
                if q in touched:
                    raise ValueError(f"TICK-COLLISION: qubit {q} used twice in same tick")
                touched.add(q)

            if op_name in ("PREP_0", "PREP_PLUS", "PREP_Y"):
                self.active_qubits.add(qubits[0])
            elif op_name in ("MEAS_X", "MEAS_Z", "MEAS_Y"):
                m_idx = len(self.measurements)
                self.measurements.append({"tick": len(self.ticks), "op": op_name, "q": qubits[0], "m_idx": m_idx})
                self.active_qubits.discard(qubits[0])
            elif op_name in FORWARD_1Q_CLIFFORD or op_name in ("CX", "CY", "CZ", "IDLE"):
                pass
            else:
                raise ValueError(f"UNSUPPORTED-OP: {op_name!r}")

            tick_rec.append({"op": op_name, "qubits": qubits, "cost": cost})

        req_live = set(self.active_qubits if live_qubits is None else live_qubits)
        # Note: newly prepared qubits in this tick or already live before meas must appear in `touched`
        missing = req_live - touched
        if missing:
            raise ValueError(
                f"MISSING-LIVE-IDLE: active qubits {sorted(missing)} lack op or IDLE at tick {len(self.ticks)}"
            )
        self.ticks.append(tick_rec)

    def _gate_pauli_masks(self, tick_idx: int, op_rec: dict[str, Any]) -> tuple[int, list[tuple[int, int]]]:
        """Return `(m_l, generator_paulis)` for a circuit location just AFTER op fires."""
        op = op_rec["op"]
        qs = op_rec["qubits"]
        if op in ("PREP_0",):
            # Noise right after PREP_0: single bit flip X (m_l=1, X=(1,0) flipped; Z acts trivially on |0>)
            return 1, [(1 << qs[0], 0)]
        if op in ("PREP_PLUS",):
            return 1, [(0, 1 << qs[0])]
        if op in ("PREP_Y",):
            return 1, [(1 << qs[0], 0)]  # X flips |+i> to |-i>
        if op in ("MEAS_X",):
            return 1, [(0, 1 << qs[0])]  # Z before MX flips outcome!
        if op in ("MEAS_Z",):
            return 1, [(1 << qs[0], 0)]  # X before MZ flips outcome!
        if op in ("MEAS_Y",):
            return 1, [(1 << qs[0], 0)]
        if op == "IDLE" or op in FORWARD_1Q_CLIFFORD:
            return 2, [(1 << qs[0], 0), (0, 1 << qs[0])]
        # 2Q Clifford (CX, CY, CZ): 4 generators XI, ZI, IX, IZ -> 15 nontrivial branches
        q0, q1 = qs
        return 2 * 2, [(1 << q0, 0), (0, 1 << q0), (1 << q1, 0), (0, 1 << q1)]

    @staticmethod
    def _backward_step_pauli(op_rec: dict[str, Any], px: int, pz: int) -> tuple[int, int]:
        """Conjugate Pauli (px, pz) one step BACKWARD: U^dag P U (exact Heisenberg)."""
        op = op_rec["op"]
        qs = op_rec["qubits"]
        if op in ("IDLE", "I", "X", "Y", "Z") or op.startswith("PREP_") or op.startswith("MEAS_"):
            return px, pz
        if op in ("H", "S", "SDG", "HS", "SH", "HSH"):
            q = qs[0]
            xb = (px >> q) & 1
            zb = (pz >> q) & 1
            if not (xb or zb):
                return px, pz
            # Forward table holds U P U^dag; use inverse for U^dag P U:
            # H^-1 = H, S^-1 = SDG (both map X->Y, Z->Z mod phase), HS^-1 = SH, SH^-1 = HS, HSH^-1 = HSH
            inv_name = {"H": "H", "S": "SDG", "SDG": "S", "HS": "SH", "SH": "HS", "HSH": "HSH"}[op]
            fx, fz = FORWARD_1Q_CLIFFORD[inv_name]
            nx = (xb & fx[0]) ^ (zb & fz[0])
            nz = (xb & fx[1]) ^ (zb & fz[1])
            px = (px & ~(1 << q)) | (nx << q)
            pz = (pz & ~(1 << q)) | (nz << q)
            return px, pz
        q0, q1 = qs
        x0, z0 = (px >> q0) & 1, (pz >> q0) & 1
        x1, z1 = (px >> q1) & 1, (pz >> q1) & 1
        if op == "CX":
            # Backward CNOT(q0->q1) == forward CNOT(q0->q1): X0->X0 X1, X1->X1, Z0->Z0, Z1->Z0 Z1
            nx0, nz0 = x0, z0 ^ z1
            nx1, nz1 = x0 ^ x1, z1
        elif op == "CZ":
            # CZ symmetric: X0->X0 Z1, Z0->Z0, X1->Z0 X1, Z1->Z1
            nx0, nz0 = x0, z0 ^ x1
            nx1, nz1 = x1, z1 ^ x0
        elif op == "CY":
            # CY(q0->q1) == forward CY: X0->X0 Y1, Z0->Z0, Z1->Z0 Z1, X1->Z0 X1
            # Verify Y1 = X1^Z1: CY^2 = I => backward == forward!
            # Wait: check X0 Y1 = X0 X1 Z1; X1 -> Z0 X1 (since CZ+CX conjugation), Z1 -> Z0 Z1, Y1 -> X1 Z1 (commutes!)
            nx0, nz0 = x0, z0 ^ x1 ^ z1
            nx1, nz1 = x1 ^ x0, z1 ^ x0
        else:
            raise AssertionError(f"unexpected 2Q gate {op}")
        px = (px & ~(1 << q0) & ~(1 << q1)) | (nx0 << q0) | (nx1 << q1)
        pz = (pz & ~(1 << q0) & ~(1 << q1)) | (nz0 << q0) | (nz1 << q1)
        return px, pz

    def compile_fault_bundle_model(
        self,
        detectors: Sequence[Sequence[int]],
        observables: Sequence[Sequence[int]],
        *,
        allow_nondet_checks: bool = False,
    ) -> FaultBundleModel:
        """Compile SyncCircuit + detector/observable measurement XOR masks via backward Heisenberg trace.

        Strictly checks determinism against PREP_{0,+,Y} unless `allow_nondet_checks=True`.
        """
        n_det = len(detectors)
        n_obs = len(observables)
        # Flatten measurements -> list of (det_mask, obs_mask) on each measurement index
        meas_det = [0] * len(self.measurements)
        meas_obs = [0] * len(self.measurements)
        for d_i, mlist in enumerate(detectors):
            for m in mlist:
                meas_det[int(m)] ^= 1 << d_i
        for o_i, mlist in enumerate(observables):
            for m in mlist:
                meas_obs[int(m)] ^= 1 << o_i

        m_lookup: dict[tuple[int, int], int] = {(m["tick"], m["q"]): m["m_idx"] for m in self.measurements}

        # Backward sweep for each detector and observable independently (using bitsets over 0..n_det-1 and 0..n_obs-1!)
        # Actually, backward sweep per Pauli qubit-component at each measurement is O((n_det + n_obs) * ticks * n)!
        # Maintain for each detector/observable its active Pauli (px, pz) during backward sweep:
        det_px = [0] * n_det
        det_pz = [0] * n_det
        obs_px = [0] * n_obs
        obs_pz = [0] * n_obs

        # Record at every (tick, op_idx) -> fault generators and exact sensitivity!
        loc_records: list[tuple[int, list[int], list[int], Fraction]] = []

        for t_idx in range(len(self.ticks) - 1, -1, -1):
            tick_ops = self.ticks[t_idx]
            # First step backwards through measurements at tick t_idx (fault BEFORE measurement toggles meas outcome)
            for op_rec in tick_ops:
                op = op_rec["op"]
                qs = op_rec["qubits"]
                if op.startswith("MEAS_"):
                    q = qs[0]
                    m_idx = m_lookup[(t_idx, q)]
                    dm = meas_det[m_idx]
                    om = meas_obs[m_idx]
                    mx_bit = 1 if op in ("MEAS_X", "MEAS_Y") else 0
                    mz_bit = 1 if op in ("MEAS_Z", "MEAS_Y") else 0
                    for d_i in range(n_det):
                        if (dm >> d_i) & 1:
                            det_px[d_i] ^= mx_bit << q
                            det_pz[d_i] ^= mz_bit << q
                    for o_i in range(n_obs):
                        if (om >> o_i) & 1:
                            obs_px[o_i] ^= mx_bit << q
                            obs_pz[o_i] ^= mz_bit << q

            # Faults injected AFTER non-MEAS ops (classical MEAS_* readout flips toggle meas bit only)
            for op_rec in tick_ops:
                op_nm = op_rec["op"]
                if op_nm.startswith("MEAS_"):
                    q = op_rec["qubits"][0]
                    m_idx = m_lookup[(t_idx, q)]
                    loc_records.append((1, [meas_det[m_idx]], [meas_obs[m_idx]], op_rec["cost"]))
                    continue
                ml, gens = self._gate_pauli_masks(t_idx, op_rec)
                gen_s = [0] * ml
                gen_o = [0] * ml
                for g_idx, (gx, gz) in enumerate(gens):
                    sm = 0
                    for d_i in range(n_det):
                        if symplectic_inner(gx, gz, det_px[d_i], det_pz[d_i]):
                            sm |= 1 << d_i
                    om = 0
                    for o_i in range(n_obs):
                        if symplectic_inner(gx, gz, obs_px[o_i], obs_pz[o_i]):
                            om |= 1 << o_i
                    gen_s[g_idx] = sm
                    gen_o[g_idx] = om
                loc_records.append((ml, gen_s, gen_o, op_rec["cost"]))

            # Now conjugate all active frames backwards through unitary 1Q/2Q gates and check PREP determinism!
            for op_rec in tick_ops:
                op = op_rec["op"]
                if op.startswith("PREP_"):
                    q = op_rec["qubits"][0]
                    prep_x = 1 if op in ("PREP_PLUS", "PREP_Y") else 0
                    prep_z = 1 if op in ("PREP_0", "PREP_Y") else 0
                    for d_i in range(n_det):
                        dx = (det_px[d_i] >> q) & 1
                        dz = (det_pz[d_i] >> q) & 1
                        if ((dx & prep_z) ^ (dz & prep_x)) & 1:
                            if not allow_nondet_checks:
                                raise ValueError(
                                    f"NON-DETERMINISTIC-DETECTOR: detector {d_i} anticommutes with {op}({q}) at tick {t_idx}"
                                )
                        det_px[d_i] &= ~(1 << q)
                        det_pz[d_i] &= ~(1 << q)
                    for o_i in range(n_obs):
                        ox = (obs_px[o_i] >> q) & 1
                        oz = (obs_pz[o_i] >> q) & 1
                        if ((ox & prep_z) ^ (oz & prep_x)) & 1:
                            if not allow_nondet_checks:
                                raise ValueError(
                                    f"NON-DETERMINISTIC-OBSERVABLE: observable {o_i} anticommutes with {op}({q}) at tick {t_idx}"
                                )
                        obs_px[o_i] &= ~(1 << q)
                        obs_pz[o_i] &= ~(1 << q)
                elif not op.startswith("MEAS_") and op != "IDLE":
                    for d_i in range(n_det):
                        det_px[d_i], det_pz[d_i] = self._backward_step_pauli(op_rec, det_px[d_i], det_pz[d_i])
                    for o_i in range(n_obs):
                        obs_px[o_i], obs_pz[o_i] = self._backward_step_pauli(op_rec, obs_px[o_i], obs_pz[o_i])

        # Reverse loc_records into chronological forward order
        loc_records.reverse()
        m_bits: list[int] = []
        s_table: list[list[int]] = []
        o_table: list[list[int]] = []
        probs: list[Fraction] = []
        for ml, gs, go, cost in loc_records:
            m_bits.append(ml)
            probs.append(cost)
            n_br = 1 << ml
            st_row = [0] * n_br
            ot_row = [0] * n_br
            for b in range(1, n_br):
                lsb = b & -b
                j = lsb.bit_length() - 1
                prev = b ^ lsb
                st_row[b] = st_row[prev] ^ gs[j]
                ot_row[b] = ot_row[prev] ^ go[j]
            s_table.append(st_row)
            o_table.append(ot_row)

        return FaultBundleModel(
            f"{self.name}_dem",
            len(loc_records),
            n_det,
            n_obs,
            m_bits,
            s_table,
            o_table,
            probs,
            meta={"source": "circuit", "n_qubits": self.n_qubits, "n_ticks": len(self.ticks)},
        )
