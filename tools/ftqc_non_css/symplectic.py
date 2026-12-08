"""Symplectic stabilizer codes, halving folds, and local-Clifford automorphisms.

Zero IEEE-754 floats; Python 3.10+ standard library + unmodified `ftqc` / `ftqc_codes`
helpers only.

Pauli convention on `n` qubits:
  An `n`-qubit Pauli modulo global phase is a pair `(x, z)` of `n`-bit non-negative
  integers where bit `q` of `x` indicates `X` or `Y` on qubit `q` and bit `q` of `z`
  indicates `Z` or `Y` on qubit `q` (`X=(1,0)`, `Z=(0,1)`, `Y=(1,1)`).
  The physical Pauli weight `(x | z).bit_count()` counts `Y_q` ONCE (never twice).
  Symplectic inner product is `((x1 & z2) ^ (z1 & x2)).bit_count() & 1`.
"""

from __future__ import annotations

from collections import Counter
from typing import Any, Iterable, Sequence

from ftqc.provenance import bootloops_provenance, digest, reject_floats
from ftqc_codes import gf2

SCHEMA_STABILIZER = "ftqc_non_css-stabilizer-1"

# Six single-qubit Clifford maps GL(2, F_2) on `(bit0=X, bit1=Z)` -> `(img_X, img_Z)`
LOCAL_CLIFFORD_MAPS: dict[str, tuple[int, int]] = {
    "I": (1, 2),
    "H": (2, 1),
    "S": (3, 2),
    "SH": (2, 3),
    "HS": (3, 1),
    "HSH": (1, 3),
}


def pauli_weight(px: int, pz: int) -> int:
    """Return physical Pauli weight |supp(px | pz)| so Y counts 1, never 2."""
    return (int(px) | int(pz)).bit_count()


def symplectic_inner(x1: int, z1: int, x2: int, z2: int) -> int:
    """Return symplectic inner product in {0, 1} over F_2."""
    return ((int(x1) & int(z2)) ^ (int(z1) & int(x2))).bit_count() & 1


def _pack2n(x: int, z: int, n: int) -> int:
    return int(x) | (int(z) << n)


def _unpack2n(v: int, n: int) -> tuple[int, int]:
    mask = (1 << n) - 1
    return v & mask, v >> n


def _echelon_nullspace(rows: Sequence[int], width: int) -> list[int]:
    """Return an F_2 basis for ker(rows) subset F_2^width reusing ftqc_codes.gf2.Echelon."""
    ech = gf2.Echelon(rows)
    piv_set = set(ech.pivots)
    pairs = list(zip(ech.basis, ech.pivots))
    null_basis: list[int] = []
    for f in range(width):
        if f in piv_set:
            continue
        vec = 1 << f
        for b, p in pairs:
            if (b >> f) & 1:
                vec |= 1 << p
        null_basis.append(vec)
    return null_basis


class SymplecticCode:
    """Exact F_2^{2n} stabilizer code container with zero IEEE-754 floats."""

    def __init__(
        self,
        name: str,
        n: int,
        checks: Sequence[tuple[int, int]],
        *,
        meta: dict[str, Any] | None = None,
    ) -> None:
        self.name = str(name)
        self.n = int(n)
        if self.n <= 0:
            raise ValueError(f"INVALID-CODE: n must be positive, got {self.n}")
        if not checks:
            raise ValueError("INVALID-CODE: checks must be non-empty")
        lim = 1 << self.n
        clean: list[tuple[int, int]] = []
        for idx, pair in enumerate(checks):
            if not (isinstance(pair, (tuple, list)) and len(pair) == 2):
                raise ValueError(f"INVALID-CHECK: check {idx} must be (x_mask, z_mask)")
            ax, az = int(pair[0]), int(pair[1])
            if ax < 0 or az < 0 or ax >= lim or az >= lim:
                raise ValueError(f"INVALID-CHECK: check {idx} has support outside 0..{self.n - 1}")
            clean.append((ax, az))
        self.checks: tuple[tuple[int, int], ...] = tuple(clean)
        self.meta: dict[str, Any] = dict(meta or {})
        reject_floats(self.meta, "SymplecticCode.meta")

        # Enforce pairwise commutation using bitset inner-product parity check
        m = len(self.checks)
        for i in range(m):
            x1, z1 = self.checks[i]
            for j in range(i + 1, m):
                x2, z2 = self.checks[j]
                if ((x1 & z2) ^ (z1 & x2)).bit_count() & 1:
                    raise ValueError(
                        f"NON-COMMUTING-STABILIZERS: checks {i} and {j} anticommute in {self.name}"
                    )

        self._ech = gf2.Echelon([_pack2n(ax, az, self.n) for ax, az in self.checks])
        self._logical_cache: tuple[tuple[int, int], ...] | None = None
        self._logical_raw_cache: tuple[tuple[int, int], ...] | None = None
        self._canon_dict_cache: dict[str, Any] | None = None
        self._canon_sha_cache: str | None = None

    @property
    def rank(self) -> int:
        return self._ech.rank

    @property
    def k(self) -> int:
        return self.n - self._ech.rank

    @property
    def independent_check_indices(self) -> list[int]:
        return list(self._ech.picked)

    @property
    def is_css(self) -> bool:
        return all((ax == 0 or az == 0) for ax, az in self.checks)

    def commutes_with_all(self, px: int, pz: int) -> bool:
        for idx in self._ech.picked:
            ax, az = self.checks[idx]
            if ((ax & pz) ^ (az & px)).bit_count() & 1:
                return False
        return True

    def in_stabilizer_group(self, px: int, pz: int) -> bool:
        return _pack2n(px, pz, self.n) in self._ech

    def reduce_mod_stabilizers(self, px: int, pz: int) -> tuple[int, int]:
        """Greedily reduce (px, pz) against stored checks to lower Pauli weight."""
        curx, curz = int(px), int(pz)
        curw = pauli_weight(curx, curz)
        chk_list = [self.checks[idx] for idx in self._ech.picked]
        # Bounded 3-pass local greedy reduction preserving exact logical coset
        for _ in range(3):
            improved = False
            for gx, gz in chk_list:
                nx, nz = curx ^ gx, curz ^ gz
                nw = pauli_weight(nx, nz)
                if nw < curw:
                    curx, curz, curw = nx, nz, nw
                    improved = True
            if not improved:
                break
        return curx, curz

    def logical_pairs(self, *, reduce_weight: bool = True) -> tuple[tuple[tuple[int, int], tuple[int, int]], ...]:
        """Compute canonical symplectic logical pairs [(X_i, Z_i)] for i=0..k-1."""
        cache = self._logical_cache if reduce_weight else self._logical_raw_cache
        if cache is not None:
            return cache
        n = self.n
        ind = [self.checks[idx] for idx in self._ech.picked]
        # Swap x <-> z halves: v in ker(M_omega) iff symp(H, v) == 0
        omega_rows = [_pack2n(az, ax, n) for ax, az in ind]
        cent_2n = _echelon_nullspace(omega_rows, 2 * n)

        # Quotient centralizer modulo rowspace(H)
        h_ech = gf2.Echelon([_pack2n(ax, az, n) for ax, az in ind])
        cosets: list[tuple[int, int]] = []
        for vec in cent_2n:
            rem = h_ech.reduce(vec)
            if rem != 0:
                h_ech.add(vec)
                cosets.append(_unpack2n(vec, n))
        if len(cosets) != 2 * self.k:
            raise AssertionError(
                f"internal logical dimension mismatch: got {len(cosets)}, expected {2 * self.k}"
            )

        # Symplectic Gram-Schmidt
        pairs: list[tuple[tuple[int, int], tuple[int, int]]] = []
        pool = list(cosets)
        while pool:
            v = pool.pop(0)
            partner_idx = -1
            for j, w in enumerate(pool):
                if symplectic_inner(v[0], v[1], w[0], w[1]) == 1:
                    partner_idx = j
                    break
            if partner_idx < 0:
                raise AssertionError("degenerate symplectic form on centralizer quotient")
            w = pool.pop(partner_idx)
            new_pool: list[tuple[int, int]] = []
            for u in pool:
                suw = symplectic_inner(u[0], u[1], w[0], w[1])
                suv = symplectic_inner(u[0], u[1], v[0], v[1])
                ux, uz = u
                if suw:
                    ux ^= v[0]
                    uz ^= v[1]
                if suv:
                    ux ^= w[0]
                    uz ^= w[1]
                new_pool.append((ux, uz))
            pool = new_pool
            pairs.append((v, w))

        # Verify exact symplectic pairing before storing
        for i, (xi, zi) in enumerate(pairs):
            if not (self.commutes_with_all(*xi) and self.commutes_with_all(*zi)):
                raise AssertionError("logical generator does not commute with stabilizers")
            for j, (xj, zj) in enumerate(pairs):
                if symplectic_inner(xi[0], xi[1], xj[0], xj[1]) != 0:
                    raise AssertionError("X logicals fail to commute")
                if symplectic_inner(zi[0], zi[1], zj[0], zj[1]) != 0:
                    raise AssertionError("Z logicals fail to commute")
                if symplectic_inner(xi[0], xi[1], zj[0], zj[1]) != (1 if i == j else 0):
                    raise AssertionError("X/Z logical pair fails Kronecker delta")

        self._logical_raw_cache = tuple(pairs)
        if reduce_weight:
            reduced = tuple(
                (self.reduce_mod_stabilizers(*xi), self.reduce_mod_stabilizers(*zi))
                for xi, zi in pairs
            )
            self._logical_cache = reduced
            return reduced
        return self._logical_raw_cache

    def logical_action(self, px: int, pz: int) -> tuple[int, int]:
        """Return (x_action_mask, z_action_mask) modulo global sign against logical pairs."""
        pairs = self.logical_pairs(reduce_weight=False)
        ax_out = 0
        az_out = 0
        for i, (xl, zl) in enumerate(pairs):
            if symplectic_inner(px, pz, zl[0], zl[1]):
                ax_out |= 1 << i
            if symplectic_inner(px, pz, xl[0], xl[1]):
                az_out |= 1 << i
        return ax_out, az_out

    def check_weights(self) -> list[int]:
        return [pauli_weight(ax, az) for ax, az in self.checks]

    def qubit_degrees(self) -> list[int]:
        degs = [0] * self.n
        for ax, az in self.checks:
            u = ax | az
            while u:
                lsb = u & -u
                degs[lsb.bit_length() - 1] += 1
                u ^= lsb
        return degs

    def to_css_matrices(self) -> tuple[list[int], list[int]]:
        if not self.is_css:
            raise ValueError(f"NOT-CSS-CODE: {self.name} contains mixed X/Z or Y support checks")
        hx = [ax for ax, az in self.checks if ax != 0 and az == 0]
        hz = [az for ax, az in self.checks if az != 0 and ax == 0]
        return hx, hz

    @classmethod
    def from_css(
        cls,
        css_code: Any = None,
        *,
        name: str | None = None,
        n: int | None = None,
        hx: Sequence[int] | None = None,
        hz: Sequence[int] | None = None,
        meta: dict[str, Any] | None = None,
    ) -> SymplecticCode:
        """Embed a CSSCode `(H_X, H_Z)` cleanly into SymplecticCode."""
        if css_code is not None:
            cname = str(name or getattr(css_code, "name", "css_code"))
            cn = int(css_code.n)
            chx = list(css_code.hx)
            chz = list(css_code.hz)
            cmeta = dict(getattr(css_code, "meta", {}) or {})
            if meta:
                cmeta.update(meta)
        else:
            if n is None or hx is None or hz is None:
                raise ValueError("from_css requires either css_code or (n, hx, hz)")
            cname = str(name or "css_code")
            cn = int(n)
            chx = list(hx)
            chz = list(hz)
            cmeta = dict(meta or {})
        cmeta.setdefault("source_type", "css")
        checks = [(int(r), 0) for r in chx] + [(0, int(r)) for r in chz]
        return cls(cname, cn, checks, meta=cmeta)

    def canonical_dict(self) -> dict[str, Any]:
        """Deterministic canonical specification object (bit-sorted support indices)."""
        if self._canon_dict_cache is None:
            def _sb(m: int) -> list[int]:
                out: list[int] = []
                u = int(m)
                while u:
                    lsb = u & -u
                    out.append(lsb.bit_length() - 1)
                    u ^= lsb
                return out

            self._canon_dict_cache = {
                "schema": SCHEMA_STABILIZER,
                "name": self.name,
                "n": self.n,
                "k": self.k,
                "rank": self.rank,
                "is_css": self.is_css,
                "checks": [
                    {"x": _sb(ax), "z": _sb(az)}
                    for ax, az in self.checks
                ],
                "independent_check_indices": self.independent_check_indices,
                "meta": self.meta,
            }
        return self._canon_dict_cache

    def canonical_sha256(self) -> str:
        if self._canon_sha_cache is None:
            self._canon_sha_cache = digest(self.canonical_dict())
        return self._canon_sha_cache

    def to_receipt(self) -> dict[str, Any]:
        body = self.canonical_dict()
        sha = digest(body)
        return {
            "schema": SCHEMA_STABILIZER,
            "input_sha256": sha,
            "code_sha256": sha,
            "bootloops": bootloops_provenance("ftqc_non_css"),
            "claim": {
                "name": self.name,
                "n": self.n,
                "k": self.k,
                "rank": self.rank,
                "is_css": self.is_css,
                "num_checks": len(self.checks),
                "min_check_weight": min(self.check_weights()),
                "max_check_weight": max(self.check_weights()),
                "code_sha256": sha,
            },
            "result": body,
        }


def plain_fold(
    P: int,
    E: Sequence[Sequence[int]],
    B: Sequence[int],
    sigma: Sequence[int],
    *,
    name: str = "plain_fold",
    reps_mode: str = "lt",
    meta: dict[str, Any] | None = None,
) -> tuple[SymplecticCode, dict[str, Any]]:
    """Construct a plain-folded (eta = +1) non-CSS stabilizer code from (P, E, B, sigma).

    Parent coordinates: row-major q = t * L + b (0 <= t < P, 0 <= b < L).
    Parent check (i, s) meets parent qubit ((s - E[i][b]) mod P) * L + b.
    Plain involution: pi(t * L + b) = ((t - B[sigma[b]]) mod P) * L + sigma[b].
    Folded qubits use either `q < pi(q)` (`reps_mode="lt"`) or blocks `0..L//2-1` (`"low_blocks"`).
    """
    J = len(E)
    if J == 0:
        raise ValueError("E must have J >= 1 rows")
    L = len(E[0])
    if L <= 0 or L % 2 != 0:
        raise ValueError(f"L must be positive even, got {L}")
    if len(B) != L or len(sigma) != L:
        raise ValueError("B and sigma must have length L")
    P = int(P)
    if P <= 0:
        raise ValueError("P must be positive")
    for i in range(J):
        if len(E[i]) != L:
            raise ValueError("E rows must have uniform length L")

    # Verify fixed-point-free involution pi
    pi = [0] * (L * P)
    for t in range(P):
        for b in range(L):
            q = t * L + b
            sb = int(sigma[b])
            if not (0 <= sb < L):
                raise ValueError("sigma entry out of range")
            t2 = (t - int(B[sb])) % P
            pi[q] = t2 * L + sb
    for q in range(L * P):
        if pi[q] == q or pi[pi[q]] != q:
            raise ValueError(f"INVALID-INVOLUTION: plain fold map fails involution at parent site {q}")

    if reps_mode == "lt":
        reps = [q for q in range(L * P) if q < pi[q]]
    elif reps_mode == "low_blocks":
        if any(int(sigma[b]) < L // 2 for b in range(L // 2)):
            raise ValueError("low_blocks reps_mode requires sigma to map 0..L//2-1 onto L//2..L-1")
        reps = [t * L + b for t in range(P) for b in range(L // 2)]
    else:
        raise ValueError(f"unknown reps_mode {reps_mode!r}")

    rep_idx = {q: idx for idx, q in enumerate(reps)}
    part_idx = {pi[q]: idx for idx, q in enumerate(reps)}
    checks: list[tuple[int, int]] = []
    for i in range(J):
        for s in range(P):
            ax = 0
            az = 0
            for b in range(L):
                pq = ((s - int(E[i][b])) % P) * L + b
                if pq in rep_idx:
                    ax |= 1 << rep_idx[pq]
                else:
                    az |= 1 << part_idx[pq]
            checks.append((ax, az))

    fold_meta = dict(meta or {})
    fold_meta.update(
        {
            "fold_type": "plain_fold",
            "eta": 1,
            "J": J,
            "L": L,
            "P": P,
            "reps_mode": reps_mode,
            "B": [int(x) for x in B],
            "sigma": [int(x) for x in sigma],
        }
    )
    code = SymplecticCode(name, len(reps), checks, meta=fold_meta)
    aux = {
        "fold_representatives": reps,
        "fold_partners": [pi[q] for q in reps],
        "pi": pi,
    }
    return code, aux


def reversing_fold(
    P: int,
    E: Sequence[Sequence[int]],
    B: Sequence[int],
    sigma: Sequence[int],
    *,
    rho: Sequence[int] | None = None,
    A: Sequence[int] | None = None,
    name: str = "reverse_fold",
    meta: dict[str, Any] | None = None,
) -> tuple[SymplecticCode, dict[str, Any]]:
    """Construct a reversing-folded (eta = -1) non-CSS stabilizer code.

    Parent coordinates: block-major q = c * P + t (0 <= c < L, 0 <= t < P).
    Parent check (j, s) meets parent qubit c * P + ((s - E[j][c]) mod P).
    Reversing involution: pi(c * P + t) = sigma[c] * P + ((-t - B[sigma[c]]) mod P).
    Folded qubits follow strictly increasing representatives `q < pi(q)`.
    """
    J = len(E)
    if J == 0 or len(E[0]) % 2 != 0:
        raise ValueError("E must be J x L with even L >= 2")
    L = len(E[0])
    P = int(P)
    if len(B) != L or len(sigma) != L or P <= 0:
        raise ValueError("invalid reversing fold dimensions")

    pi = [0] * (L * P)
    for c in range(L):
        sc = int(sigma[c])
        if not (0 <= sc < L):
            raise ValueError("sigma entry out of range")
        for t in range(P):
            q = c * P + t
            t2 = (-t - int(B[sc])) % P
            pi[q] = sc * P + t2
    for q in range(L * P):
        if pi[q] == q or pi[pi[q]] != q:
            raise ValueError(f"INVALID-INVOLUTION: reversing fold fails involution at {q}")

    reps = [q for q in range(L * P) if q < pi[q]]
    rep_idx = {q: idx for idx, q in enumerate(reps)}
    part_idx = {pi[q]: idx for idx, q in enumerate(reps)}
    checks: list[tuple[int, int]] = []
    for j in range(J):
        for s in range(P):
            ax = 0
            az = 0
            for c in range(L):
                pq = c * P + ((s - int(E[j][c])) % P)
                if pq in rep_idx:
                    ax |= 1 << rep_idx[pq]
                else:
                    az |= 1 << part_idx[pq]
            checks.append((ax, az))

    fold_meta = dict(meta or {})
    fold_meta.update(
        {
            "fold_type": "reversing_fold",
            "eta": -1,
            "J": J,
            "L": L,
            "P": P,
            "B": [int(x) for x in B],
            "sigma": [int(x) for x in sigma],
        }
    )
    if rho is not None:
        fold_meta["rho"] = [int(x) for x in rho]
    if A is not None:
        fold_meta["A"] = [int(x) for x in A]
    code = SymplecticCode(name, len(reps), checks, meta=fold_meta)
    aux = {
        "fold_representatives": reps,
        "fold_partners": [pi[q] for q in reps],
        "pi": pi,
    }
    return code, aux


def twisted_balanced_product(
    P: int,
    E: Sequence[Sequence[int]],
    B: Sequence[int],
    sigma: Sequence[int],
    *,
    eta: int = 1,
    reps_mode: str = "lt",
    rho: Sequence[int] | None = None,
    A: Sequence[int] | None = None,
    name: str = "twisted_bp",
    meta: dict[str, Any] | None = None,
) -> tuple[SymplecticCode, dict[str, Any]]:
    """Unified balanced-product halving fold wrapper (`eta = +1` plain, `eta = -1` reversing)."""
    if eta == 1:
        return plain_fold(P, E, B, sigma, name=name, reps_mode=reps_mode, meta=meta)
    if eta == -1:
        return reversing_fold(P, E, B, sigma, rho=rho, A=A, name=name, meta=meta)
    raise ValueError(f"unsupported twist parameter eta={eta!r}; expected +1 or -1")


def _apply_local_clifford(x: int, z: int, perm: Sequence[int], cliffords: Sequence[str], n: int) -> tuple[int, int]:
    nx = 0
    nz = 0
    u = int(x) | int(z)
    while u:
        lsb = u & -u
        q = lsb.bit_length() - 1
        xb = (x >> q) & 1
        zb = (z >> q) & 1
        img_x, img_z = LOCAL_CLIFFORD_MAPS[cliffords[q]]
        out_pair = 0
        if xb:
            out_pair ^= img_x
        if zb:
            out_pair ^= img_z
        dst = perm[q]
        if out_pair & 1:
            nx |= 1 << dst
        if out_pair & 2:
            nz |= 1 << dst
        u ^= lsb
    return nx, nz


def verify_local_clifford_automorphism(
    code: SymplecticCode,
    perm: Sequence[int],
    cliffords: Sequence[str] | None = None,
    *,
    bundle_invariant: bool = True,
) -> dict[str, Any]:
    """Verify monomial qubit permutation + single-qubit Clifford preserves code and (optionally) bundle weights.

    Refuses with `NON-WEIGHT-PRESERVING-AUTOMORPHISM` when stabilizer rowspace,
    generator check weights, or branch-incidence profiles are altered.
    """
    n = code.n
    if len(perm) != n or set(perm) != set(range(n)):
        raise ValueError(f"INVALID-AUTOMORPHISM: perm must be a bijection on 0..{n - 1}")
    cliffs = ["I"] * n if cliffords is None else list(cliffords)
    if len(cliffs) != n or any(c not in LOCAL_CLIFFORD_MAPS for c in cliffs):
        raise ValueError("INVALID-AUTOMORPHISM: invalid single-qubit Clifford label")

    mapped_checks = [_apply_local_clifford(ax, az, perm, cliffs, n) for ax, az in code.checks]
    if bundle_invariant and Counter(mapped_checks) == Counter(code.checks):
        return {
            "verified": True,
            "code": code.name,
            "n": n,
            "bundle_invariant": bundle_invariant,
        }
    mapped_2n = [_pack2n(mx, mz, n) for mx, mz in mapped_checks]
    for idx, m2 in enumerate(mapped_2n):
        if m2 not in code._ech:
            raise ValueError(
                f"NON-WEIGHT-PRESERVING-AUTOMORPHISM: mapped check {idx} escapes stabilizer group of {code.name}"
            )
    if gf2.rank(mapped_2n) != code.rank:
        raise ValueError("NON-WEIGHT-PRESERVING-AUTOMORPHISM: mapped checks drop rank")

    if bundle_invariant:
        # Must preserve stored check set (exact support & Pauli structure modulo ordering)
        orig_set = set(code.checks)
        mapped_set = set(mapped_checks)
        if orig_set != mapped_set:
            raise ValueError(
                f"NON-WEIGHT-PRESERVING-AUTOMORPHISM: mapped generators alter fault-bundle syndrome weights in {code.name}"
            )
        # Also verify every qubit keeps identical incident check-type profile
        orig_prof = sorted((pauli_weight(ax, az), ax.bit_count(), az.bit_count()) for ax, az in code.checks)
        map_prof = sorted((pauli_weight(mx, mz), mx.bit_count(), mz.bit_count()) for mx, mz in mapped_checks)
        if orig_prof != map_prof:
            raise ValueError(
                f"NON-WEIGHT-PRESERVING-AUTOMORPHISM: check profile changed in {code.name}"
            )

    return {
        "verified": True,
        "code": code.name,
        "n": n,
        "bundle_invariant": bundle_invariant,
    }


def cyclic_fold_automorphism(
    code: SymplecticCode,
    aux: dict[str, Any],
    *,
    shift: int = 1,
) -> list[int]:
    """Derive & verify the cyclic parent shift automorphism on a folded code.

    Refuses with `NON-WEIGHT-PRESERVING-AUTOMORPHISM` on reversing folds or
    whenever parent translation breaks the involution pairing / check weights.
    """
    ftype = str(code.meta.get("fold_type", ""))
    L = int(code.meta.get("L", 0))
    P = int(code.meta.get("P", 0))
    reps = aux.get("fold_representatives")
    pi = aux.get("pi")
    if not reps or not pi or L <= 0 or P <= 0:
        raise ValueError("fold aux metadata missing for cyclic shift extraction")
    if ftype == "reversing_fold" or int(code.meta.get("eta", 1)) == -1:
        raise ValueError(
            "NON-WEIGHT-PRESERVING-AUTOMORPHISM: parent cyclic translation is NOT an involution-respecting symmetry of reversing folds"
        )
    rep_idx = {q: idx for idx, q in enumerate(reps)}
    part_idx = {pi[q]: idx for idx, q in enumerate(reps)}
    perm = [0] * code.n
    cliffs = ["I"] * code.n
    for i, pq in enumerate(reps):
        t, b = divmod(pq, L)
        nq = ((t + shift) % P) * L + b
        if nq in rep_idx:
            perm[i] = rep_idx[nq]
            cliffs[i] = "I"
        else:
            perm[i] = part_idx[nq]
            cliffs[i] = "H"
    verify_local_clifford_automorphism(code, perm, cliffs, bundle_invariant=True)
    return perm


def find_verified_fold_automorphisms(
    code: SymplecticCode,
    aux: dict[str, Any] | None,
) -> list[tuple[list[int], list[str]]]:
    """Search & verify weight-preserving dihedral/involution symmetries of a folded code.

    Tests `(t, b) -> ((sign * t + shift) mod P, b)` across `sign in (+1, -1)` and
    `shift in 0..P-1`, keeping only nontrivial generators that pass
    `verify_local_clifford_automorphism(..., bundle_invariant=True)`.
    """
    if aux is None or code.meta.get("fold_type") not in ("plain_fold", "reversing_fold"):
        return []
    L = int(code.meta.get("L", 0))
    P = int(code.meta.get("P", 0))
    reps = aux.get("fold_representatives")
    pi = aux.get("pi")
    if not reps or not pi or L <= 0 or P <= 0:
        return []
    rep_idx = {q: idx for idx, q in enumerate(reps)}
    part_idx = {pi[q]: idx for idx, q in enumerate(reps)}
    ident = list(range(code.n))
    found: list[tuple[list[int], list[str]]] = []
    seen: set[tuple[tuple[int, ...], tuple[str, ...]]] = set()
    for sign in (1, -1):
        for shift in range(P):
            if sign == 1 and shift == 0:
                continue
            perm = [0] * code.n
            cliffs = ["I"] * code.n
            ok = True
            for i, pq in enumerate(reps):
                t, b = divmod(pq, L)
                nq = ((sign * t + shift) % P) * L + b
                if nq in rep_idx:
                    perm[i] = rep_idx[nq]
                    cliffs[i] = "I"
                elif nq in part_idx:
                    perm[i] = part_idx[nq]
                    cliffs[i] = "H"
                else:
                    ok = False
                    break
            if not ok or perm == ident:
                continue
            key = (tuple(perm), tuple(cliffs))
            if key in seen:
                continue
            try:
                verify_local_clifford_automorphism(code, perm, cliffs, bundle_invariant=True)
            except ValueError:
                continue
            seen.add(key)
            found.append((perm, cliffs))
    return found


def half_shifted_plain_fold_nullspace(J: int, L: int, P: int) -> dict[str, Any]:
    """Compute exact GF(P) nullspace basis for half-shifted Latin plain-fold (E, B).

    Requires even m = L // 2 >= J and odd prime P. Every integer linear combination
    of the returned basis vectors produces an exactly commuting plain-fold code
    with k/n > 1/2 under `reps_mode="low_blocks"`.
    """
    J, L, P = int(J), int(L), int(P)
    if L <= 0 or L % 4 != 0:
        raise ValueError("L must be a positive multiple of 4 for involutive half-shift")
    m = L // 2
    if m < J or P <= 2:
        raise ValueError("requires m = L // 2 >= J and odd prime P > 2")
    half = m // 2
    sigma = [m + ((i + half) % m) for i in range(m)] + [(u + half) % m for u in range(m)]
    nvars = J * L + m
    rows: list[list[int]] = []
    for r1 in range(J):
        for r2 in range(r1, J):
            d = (r1 - r2) % m
            for b in range(m):
                u = (b + d + half) % m
                row = [0] * nvars
                row[r1 * L + b] = (row[r1 * L + b] + 1) % P
                row[r2 * L + sigma[b]] = (row[r2 * L + sigma[b]] - 1) % P
                row[J * L + b] = (row[J * L + b] - 1) % P
                row[r1 * L + sigma[u]] = (row[r1 * L + sigma[u]] - 1) % P
                row[J * L + u] = (row[J * L + u] - 1) % P
                row[r2 * L + u] = (row[r2 * L + u] + 1) % P
                rows.append([x % P for x in row])

    M = [r[:] for r in rows]
    pivs: list[int] = []
    cur = 0
    for col in range(nvars):
        piv = next((r for r in range(cur, len(M)) if M[r][col] % P != 0), -1)
        if piv < 0:
            continue
        M[cur], M[piv] = M[piv], M[cur]
        inv = pow(M[cur][col], P - 2, P)
        M[cur] = [(x * inv) % P for x in M[cur]]
        for r in range(len(M)):
            if r != cur and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [(M[r][k] - fac * M[cur][k]) % P for k in range(nvars)]
        pivs.append(col)
        cur += 1
    free = [c for c in range(nvars) if c not in set(pivs)]
    basis: list[list[int]] = []
    for f in free:
        vec = [0] * nvars
        vec[f] = 1
        for ir, pc in enumerate(pivs):
            vec[pc] = (-M[ir][f]) % P
        basis.append(vec)
    return {
        "J": J,
        "L": L,
        "P": P,
        "sigma": sigma,
        "nvars": nvars,
        "free_indices": free,
        "basis": basis,
    }


def instantiate_from_nullspace(ns: dict[str, Any], coeffs: Sequence[int]) -> tuple[list[list[int]], list[int], list[int]]:
    """Build (E, B, sigma) from deterministic GF(P) basis coefficients."""
    J, L, P = int(ns["J"]), int(ns["L"]), int(ns["P"])
    m = L // 2
    sigma = list(ns["sigma"])
    basis = ns["basis"]
    if len(coeffs) != len(basis):
        raise ValueError(f"expected {len(basis)} coefficients, got {len(coeffs)}")
    sol = [0] * int(ns["nvars"])
    for c, vec in zip(coeffs, basis):
        c_mod = int(c) % P
        if c_mod:
            for k in range(len(sol)):
                sol[k] = (sol[k] + c_mod * vec[k]) % P
    E = [[sol[i * L + b] for b in range(L)] for i in range(J)]
    B = [0] * L
    for i in range(m):
        B[i] = sol[J * L + i]
        B[sigma[i]] = (-sol[J * L + i]) % P
    return E, B, sigma


def check_parent_four_cycles(P: int, E: Sequence[Sequence[int]]) -> int:
    """Count 4-cycles in the protograph parent matrix (J x L blocks, circulant P).

    Zero returns strictly implies parent Tanner graph girth >= 6.
    """
    J, L = len(E), len(E[0])
    cnt = 0
    for r1 in range(J):
        for r2 in range(r1 + 1, J):
            diffs: dict[int, int] = {}
            for b in range(L):
                d = (E[r1][b] - E[r2][b]) % P
                diffs[d] = diffs.get(d, 0) + 1
            for c in diffs.values():
                if c > 1:
                    cnt += c * (c - 1) // 2
    return cnt


def nonabelian_plain_fold_3_12_nullspace(P: int) -> dict[str, Any]:
    """Non-abelian derangement-paired (J=3, L=12) plain-fold GF(P) nullspace.

    Uses fixed-point-free involution `S12` on 12 blocks and derangement shift-pairings
    over the 6 low blocks, avoiding the Z_6 abelian d<=8 cap while keeping null_dim = 20
    and exact commutation under `reps_mode="low_blocks"`.
    """
    J, L, m = 3, 12, 6
    P = int(P)
    if P <= 2:
        raise ValueError("P must be an odd prime > 2")
    sigma = [10, 8, 6, 11, 9, 7, 2, 5, 1, 4, 0, 3]
    match_derange = {
        (0, 0): [5, 4, 3, 2, 1, 0],
        (1, 1): [5, 4, 3, 2, 1, 0],
        (2, 2): [5, 4, 3, 2, 1, 0],
        (0, 1): [4, 2, 0, 5, 3, 1],
        (0, 2): [3, 0, 4, 1, 5, 2],
        (1, 2): [1, 3, 5, 0, 2, 4],
    }
    nvars = J * L + m
    rows: list[list[int]] = []
    for (r1, r2), mu in match_derange.items():
        for b in range(m):
            u = mu[b]
            row = [0] * nvars
            row[r1 * L + b] = (row[r1 * L + b] + 1) % P
            row[r2 * L + sigma[b]] = (row[r2 * L + sigma[b]] - 1) % P
            row[J * L + b] = (row[J * L + b] - 1) % P
            row[r1 * L + sigma[u]] = (row[r1 * L + sigma[u]] - 1) % P
            row[J * L + u] = (row[J * L + u] - 1) % P
            row[r2 * L + u] = (row[r2 * L + u] + 1) % P
            rows.append([x % P for x in row])

    M = [r[:] for r in rows]
    pivs: list[int] = []
    cur = 0
    for col in range(nvars):
        piv = next((r for r in range(cur, len(M)) if M[r][col] % P != 0), -1)
        if piv < 0:
            continue
        M[cur], M[piv] = M[piv], M[cur]
        inv = pow(M[cur][col], P - 2, P)
        M[cur] = [(x * inv) % P for x in M[cur]]
        for r in range(len(M)):
            if r != cur and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [(M[r][k] - fac * M[cur][k]) % P for k in range(nvars)]
        pivs.append(col)
        cur += 1
    free = [c for c in range(nvars) if c not in set(pivs)]
    basis: list[list[int]] = []
    for f in free:
        vec = [0] * nvars
        vec[f] = 1
        for ir, pc in enumerate(pivs):
            vec[pc] = (-M[ir][f]) % P
        basis.append(vec)
    return {
        "J": J,
        "L": L,
        "P": P,
        "sigma": sigma,
        "nvars": nvars,
        "free_indices": free,
        "basis": basis,
    }


def same_side_four_cycle_stats(code: SymplecticCode) -> tuple[int, int]:
    """Return `(same_side_4_cycles, max_total_support_overlap)` across all check pairs.

    Zero same-side 4-cycles ensures no pair of checks shares >=2 X-sites or >=2 Z-sites.
    """
    n = code.n
    qx: list[list[int]] = [[] for _ in range(n)]
    qz: list[list[int]] = [[] for _ in range(n)]
    qu: list[list[int]] = [[] for _ in range(n)]
    for ci, (ax, az) in enumerate(code.checks):
        for lst, msk in ((qx, ax), (qz, az), (qu, ax | az)):
            u = msk
            while u:
                lsb = u & -u
                lst[lsb.bit_length() - 1].append(ci)
                u ^= lsb
    same_hits: dict[tuple[int, int], int] = {}
    for lst in (qx, qz):
        for cs in lst:
            nc = len(cs)
            for i in range(nc):
                c1 = cs[i]
                for j in range(i + 1, nc):
                    c2 = cs[j]
                    key = (c1, c2) if c1 < c2 else (c2, c1)
                    same_hits[key] = same_hits.get(key, 0) + 1
    same_c4 = sum(v * (v - 1) // 2 for v in same_hits.values() if v >= 2)
    tot_hits: dict[tuple[int, int], int] = {}
    for cs in qu:
        nc = len(cs)
        for i in range(nc):
            c1 = cs[i]
            for j in range(i + 1, nc):
                c2 = cs[j]
                key = (c1, c2) if c1 < c2 else (c2, c1)
                tot_hits[key] = tot_hits.get(key, 0) + 1
    max_ov = max(tot_hits.values()) if tot_hits else 0
    return same_c4, max_ov
