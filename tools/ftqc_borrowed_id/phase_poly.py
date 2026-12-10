"""Level-uniform (l >= 2) phase-polynomial targets, ANF analysis, and Clifford classification.

Convention (aligned with Singh-Gidney-Jones & Magic_state_factory_search):
- At Clifford-hierarchy level l >= 2, the base angle is theta = pi / 2^l, and
  Z^{otimes S}(c * theta) = exp(i * c * theta * (I - prod_{j in S} Z_j)) applies phase
  exp(2 * i * c * theta) = omega_{2^l}^c on basis states with odd parity on S.
- Thus phase entries live natively in Z_{2^l} (modulus = 2^l):
  * l = 2 (mod 4): S (+1), CZ (+2), Z (+2), I (0)
  * l = 3 (mod 8): T (+1), CS (+2), CCZ (+4), S (+2), CZ (+4)
  * l = 4 (mod 16): sqrt(T) (+1), CT (+2), CCS (+4), CCCZ (+8)
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, permutations
from typing import Any, Mapping, Sequence

from .cyclotomic import ZOmegaPow2


@dataclass(frozen=True)
class LevelLPhasePoly:
    """Diagonal level-l gate U|x> = omega_{2^l}^{phases[x]} |x> on k qubits (x in 0..2^k-1)."""

    k: int
    l: int
    phases: tuple[int, ...]
    label: str = ""

    def __post_init__(self) -> None:
        if type(self.k) is not int or self.k < 1:
            raise ValueError(f"k must be int >= 1, got {self.k!r}")
        if type(self.l) is not int or self.l < 2:
            raise ValueError(f"l must be int >= 2, got {self.l!r}")
        mod = 1 << self.l
        if len(self.phases) != (1 << self.k):
            raise ValueError(f"Expected {1 << self.k} phases for k={self.k}, got {len(self.phases)}")
        p0 = int(self.phases[0]) % mod
        normed = tuple((int(v) - p0) % mod for v in self.phases)
        object.__setattr__(self, "phases", normed)

    @property
    def modulus(self) -> int:
        return 1 << self.l

    @classmethod
    def from_terms(
        cls,
        k: int,
        l: int,
        terms: Sequence[tuple[tuple[int, ...], int]],
        *,
        label: str = "",
    ) -> LevelLPhasePoly:
        """Build from multilinear monomials ((wires), coeff mod 2^l)."""
        mod = 1 << l
        table = [0] * (1 << k)
        for wires, coeff in terms:
            mask = 0
            for w in wires:
                if w < 0 or w >= k:
                    raise ValueError(f"Wire {w} out of range 0..{k - 1}")
                mask |= 1 << w
            c = int(coeff) % mod
            if c == 0:
                continue
            for x in range(1 << k):
                if (x & mask) == mask:
                    table[x] = (table[x] + c) % mod
        return cls(k=k, l=l, phases=tuple(table), label=label)

    @classmethod
    def from_parity_rotations(
        cls,
        k: int,
        l: int,
        rotations: Sequence[tuple[int, int]],
        *,
        label: str = "",
    ) -> LevelLPhasePoly:
        """Build from parity rotations (wire_mask, coeff mod 2^l)."""
        mod = 1 << l
        table = [0] * (1 << k)
        for x in range(1 << k):
            acc = 0
            for mask, coeff in rotations:
                if (x & mask).bit_count() & 1:
                    acc = (acc + coeff) % mod
            table[x] = acc
        return cls(k=k, l=l, phases=tuple(table), label=label)

    @classmethod
    def named(cls, spec: str, *, l: int = 3) -> LevelLPhasePoly:
        """Standard level-l targets: 'S', 'CZ', 'T', 'T^k', 'CS', 'CS^m', 'CCZ', 'CCZ^m', 'CS+CCZ', 'SQRT_T', 'CT', 'CCS', 'CCCZ'."""
        u = spec.strip().upper()
        if u == "S":
            return cls.from_terms(1, 2, [((0,), 1)], label="S")
        if u == "CZ":
            return cls.from_terms(2, 2, [((0, 1), 2)], label="CZ")
        if u == "T":
            return cls.from_terms(1, l, [((0,), 1 << (l - 3))] if l >= 3 else [((0,), 1)], label="T")
        if u.startswith("T^"):
            k = int(u.split("^", 1)[1])
            c = 1 << (l - 3) if l >= 3 else 1
            return cls.from_terms(k, l, [((i,), c) for i in range(k)], label=f"T^{k}")
        if u == "CS":
            c = 1 << (l - 2) if l >= 3 else 1
            return cls.from_terms(2, l, [((0, 1), c)], label="CS")
        if u.startswith("CS^"):
            m = int(u.split("^", 1)[1])
            c = 1 << (l - 2) if l >= 3 else 1
            return cls.from_terms(2 * m, l, [((2 * i, 2 * i + 1), c) for i in range(m)], label=f"CS^{m}")
        if u == "CCZ":
            c = 1 << (l - 1) if l >= 3 else 2
            return cls.from_terms(3, l, [((0, 1, 2), c)], label="CCZ")
        if u.startswith("CCZ^"):
            m = int(u.split("^", 1)[1])
            c = 1 << (l - 1) if l >= 3 else 2
            return cls.from_terms(3 * m, l, [((3 * i, 3 * i + 1, 3 * i + 2), c) for i in range(m)], label=f"CCZ^{m}")
        if u in ("CS+CCZ", "CS_CCZ"):
            return cls.from_terms(5, 3, [((0, 1), 2), ((2, 3, 4), 4)], label="CS+CCZ")
        if u in ("SQRT_T", "SQRTT"):
            return cls.from_terms(1, 4, [((0,), 1)], label="SQRT_T")
        if u == "CT":
            return cls.from_terms(2, 4, [((0, 1), 2)], label="CT")
        if u == "CCS":
            return cls.from_terms(3, 4, [((0, 1, 2), 4)], label="CCS")
        if u == "CCCZ":
            return cls.from_terms(4, 4, [((0, 1, 2, 3), 8)], label="CCCZ")
        raise ValueError(f"Unknown named target {spec!r}")

    def anf(self) -> list[int]:
        """Exact multilinear ANF coeffs c_mask in Z_{2^l} such that phases[x] = sum_{S <= x} c_S (mod 2^l)."""
        mod = self.modulus
        n_states = 1 << self.k
        coeffs = list(self.phases)
        for i in range(self.k):
            step = 1 << i
            for mask in range(n_states):
                if mask & step:
                    coeffs[mask] = (coeffs[mask] - coeffs[mask ^ step]) % mod
        return coeffs

    def is_in_clifford_level(self, m: int) -> bool:
        """True iff U lies in diagonal C_m: a_T == 0 mod 2^{min(l + |T| - 1 - m, l)} for all T != 0."""
        if m < 0:
            raise ValueError("m must be >= 0")
        coeffs = self.anf()
        for mask in range(1, 1 << self.k):
            c = coeffs[mask]
            if c == 0:
                continue
            d = mask.bit_count()
            req_exp = min(max(0, self.l + d - 1 - m), self.l)
            if (c % (1 << req_exp)) != 0:
                return False
        return True

    def genuine_level_l_monomials(self) -> dict[int, int]:
        """Monomials strictly outside C_{l-1}: coeff % 2^{min(|T|, l)} != 0."""
        coeffs = self.anf()
        out: dict[int, int] = {}
        for mask in range(1, 1 << self.k):
            c = coeffs[mask]
            if c == 0:
                continue
            d = mask.bit_count()
            if (c % (1 << min(d, self.l))) != 0:
                out[mask] = c
        return out

    def non_clifford_monomials(self) -> dict[int, int]:
        """Monomials outside C_2 (Clifford): coeff % 2^{min(l + |T| - 3, l)} != 0 (for l >= 3)."""
        coeffs = self.anf()
        out: dict[int, int] = {}
        for mask in range(1, 1 << self.k):
            c = coeffs[mask]
            if c == 0:
                continue
            d = mask.bit_count()
            req_exp = min(max(0, self.l + d - 3), self.l)
            if (c % (1 << req_exp)) != 0:
                out[mask] = c
        return out

    def dominant_level_l_degree(self) -> int:
        """Exact Prop. 8 / genuine level-l degree via multilinear ANF (0 if inside C_{l-1})."""
        gen = self.genuine_level_l_monomials()
        if not gen:
            return 0
        return max(mask.bit_count() for mask in gen)

    def dominant_non_clifford_degree(self) -> int:
        """Highest degree of a non-Clifford (outside C_2) monomial (0 if Clifford)."""
        nc = self.non_clifford_monomials()
        if not nc:
            return 0
        return max(mask.bit_count() for mask in nc)

    def state_vector(self) -> list[ZOmegaPow2]:
        """Unnormalized 2^l-cyclotomic state 2^{k/2} |Psi> = sum_x omega_{2^l}^{phases[x]} |x>."""
        m = self.modulus
        return [ZOmegaPow2.omega_pow(m, ph) for ph in self.phases]

    def pauli_abs_sq_spectrum(self) -> tuple[tuple[int, int, int], ...]:
        """Exact sorted multiset of (|2^k <Psi| X^a Z^b |Psi>|^2, wt(a), wt(b)) in Z[omega_{2^l}].
        Invariant under all k-qubit Clifford unitaries (C_2)!
        """
        if self.k > 6:
            raise ValueError("Exact Pauli spectrum capped at k <= 6")
        m = self.modulus
        sv = self.state_vector()
        entries: list[tuple[int, int, int]] = []
        n_states = 1 << self.k
        for a in range(n_states):
            for b in range(n_states):
                acc = ZOmegaPow2.zero(m)
                for x in range(n_states):
                    sgn = -1 if ((x & b).bit_count() & 1) else 1
                    term = sv[x].conj() * sv[x ^ a]
                    acc = acc - term if sgn < 0 else acc + term
                ns = acc.abs_sq()
                # Convert Z[omega_m] element to canonical int tuple for exact sorting
                entries.append((hash(ns.coeffs), a.bit_count(), b.bit_count()))
        return tuple(sorted(entries))

    def pauli_abs_sq_multiset(self) -> tuple[tuple[tuple[int, ...], ...], ...]:
        """Deterministic exact sorted multiset of raw Z[omega_{2^l}] norm-squared tuples (no hash dependence)."""
        if self.k > 6:
            raise ValueError("Exact Pauli spectrum capped at k <= 6")
        m = self.modulus
        sv = self.state_vector()
        entries: list[tuple[int, ...]] = []
        n_states = 1 << self.k
        for a in range(n_states):
            for b in range(n_states):
                acc = ZOmegaPow2.zero(m)
                for x in range(n_states):
                    sgn = -1 if ((x & b).bit_count() & 1) else 1
                    term = sv[x].conj() * sv[x ^ a]
                    acc = acc - term if sgn < 0 else acc + term
                entries.append(acc.abs_sq().coeffs)
        return tuple(sorted(entries))

    def strip_diagonal_cliffords(self) -> tuple[LevelLPhasePoly, dict[str, Any]]:
        """Remove exact C_2 diagonal Clifford dressing (Z, S, CZ) when l >= 2."""
        if self.l == 2:
            # At l=2, S and CZ are level-2 targets; strip only Pauli Z (deg-1 even coeffs).
            coeffs = self.anf()
            z_flips = [i for i in range(self.k) if (coeffs[1 << i] & 2) != 0]
            new_phases = list(self.phases)
            for x in range(1 << self.k):
                for i in z_flips:
                    if (x >> i) & 1:
                        new_phases[x] = (new_phases[x] - 2) % 4
            return LevelLPhasePoly(self.k, self.l, tuple(new_phases), label=self.label), {
                "z_flips": z_flips,
                "s_powers": {},
                "cz_pairs": [],
            }
        # For l >= 3: deg-1 Clifford unit is 2^{l-2} (S), deg-2 Clifford unit is 2^{l-1} (CZ).
        coeffs = self.anf()
        s_unit = 1 << (self.l - 2)
        cz_unit = 1 << (self.l - 1)
        s_powers: dict[int, int] = {}
        cz_pairs: list[tuple[int, int]] = []
        new_phases = list(self.phases)
        for i in range(self.k):
            c1 = coeffs[1 << i]
            sp = (c1 // s_unit) % 4
            if sp:
                s_powers[i] = sp
                for x in range(1 << self.k):
                    if (x >> i) & 1:
                        new_phases[x] = (new_phases[x] - sp * s_unit) % self.modulus
        for i, j in combinations(range(self.k), 2):
            c2 = coeffs[(1 << i) | (1 << j)]
            if (c2 // cz_unit) % 2 == 1:
                cz_pairs.append((i, j))
                for x in range(1 << self.k):
                    if ((x >> i) & 1) and ((x >> j) & 1):
                        new_phases[x] = (new_phases[x] - cz_unit) % self.modulus
        return LevelLPhasePoly(self.k, self.l, tuple(new_phases), label=self.label), {
            "s_powers": s_powers,
            "cz_pairs": cz_pairs,
        }

    def equivalent_up_to_diagonal_clifford(self, other: LevelLPhasePoly) -> bool:
        if self.k != other.k or self.l != other.l:
            return False
        diff = LevelLPhasePoly(
            self.k,
            self.l,
            tuple((self.phases[x] - other.phases[x]) % self.modulus for x in range(1 << self.k)),
        )
        return diff.is_in_clifford_level(2)

    def equivalent_up_to_x_and_diagonal_clifford(self, other: LevelLPhasePoly) -> dict[str, Any] | None:
        """Check whether some bit-flip X^s + wire permutation + diagonal C_2 Clifford maps self -> other."""
        if self.k != other.k or self.l != other.l or self.k > 5:
            return None
        n_states = 1 << self.k
        for perm in permutations(range(self.k)):
            for x_mask in range(n_states):
                mapped = [0] * n_states
                for x in range(n_states):
                    y = 0
                    for i, pi in enumerate(perm):
                        if (x >> i) & 1:
                            y |= 1 << pi
                    y ^= x_mask
                    mapped[x] = self.phases[y]
                cand = LevelLPhasePoly(self.k, self.l, tuple(mapped))
                if cand.equivalent_up_to_diagonal_clifford(other):
                    return {"perm": list(perm), "x_mask": x_mask}
        return None
