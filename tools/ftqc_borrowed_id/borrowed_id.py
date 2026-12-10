"""Level-uniform (l >= 2) and extended borrowed-identity distillation certifier.

Implements certified verification for:
- Symmetric (Theorem 3), Two-group (Theorem 5), Sequential/Malleable (Prop. 6 & repaired
  joint-ANF check), and Extended / Synthillation (Appendix H) borrowed-identity factories.
- Exact Theorem BI-1 joint multilinear ANF check-decoupling & Clifford synthesis.
- Disjoint O_Statevec Z[omega_{2^l}] statevector verification (for n_wires <= 12).
- Exact fault-distance certification (w=1,2,3,4, MITM + optional CaDiCaL LRAT via ftqc_codes).
- Exact all-orders Fraction DP for acceptance probability and joint Z-error distribution
  (or certified exact binomial shell upper bounds when r + k > 13).
- Direct ingestion of Magic_state_factory_search gate records and canonical SGJ catalog.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
import sys
import tempfile
from typing import Any, Mapping, Sequence

from .cyclotomic import (
    ZOmegaPow2,
    eval_binomial_tail_exact,
    frac_div,
    parse_exact_fraction,
    round_down_str,
    round_up_str,
)
from .phase_poly import LevelLPhasePoly


class BorrowedIdRefusalError(ValueError):
    """Fail-closed refusal with machine-readable hazard code."""

    def __init__(self, code: str, message: str, witness: dict[str, Any] | None = None) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.detail = message
        self.witness = witness or {}

    def to_dict(self) -> dict[str, Any]:
        return {
            "error": "BorrowedIdRefusalError",
            "code": self.code,
            "detail": self.detail,
            "witness": self.witness,
        }


def _ensure_tools_on_syspath() -> None:
    tools_dir = Path(__file__).resolve().parents[1]
    if tools_dir.joinpath("ftqc_codes").is_dir():
        s = str(tools_dir)
        if s not in sys.path:
            sys.path.insert(0, s)


def rotation_input_cost(coeff: int, l: int) -> int:
    """Level-l magic-state inputs consumed by Z^{otimes S}(coeff * pi / 2^l).
    Rotations that are Clifford at level l cost 0; e.g. at l=3 odd coeff costs 1,
    at l=4 coeff +-1 mod 4 costs 1 and coeff 2 mod 4 costs 2.
    """
    base = 1 << max(l - 2, 1)
    r = int(coeff) % base
    return min(r, base - r)


@dataclass(frozen=True)
class DistanceCert:
    distance: int
    leading_harmful_count: int
    witness_inputs: tuple[int, ...]
    method: str
    lrat_info: dict[str, Any] | None = None


@dataclass(frozen=True)
class BorrowedIdentityFactory:
    """Certified borrowed-identity factory on n_wires = k + r qubits at level l >= 2.

    Each rotation m has bitmask columns[m] (bits 0..k-1 = outputs O, bits k..k+r-1 = checks S)
    and integer coefficient coeffs[m] in Z_{2^l} (phase omega_{2^l}^{coeffs[m]} on odd parity).
    """

    k: int
    r: int
    l: int
    columns: tuple[int, ...]
    coeffs: tuple[int, ...]
    name: str = "borrowed_id_factory"

    def __post_init__(self) -> None:
        if type(self.k) is not int or self.k < 1:
            raise ValueError(f"k must be int >= 1, got {self.k!r}")
        if type(self.r) is not int or self.r < 0:
            raise ValueError(f"r must be int >= 0, got {self.r!r}")
        if type(self.l) is not int or self.l < 2:
            raise ValueError(f"l must be int >= 2, got {self.l!r}")
        if len(self.columns) != len(self.coeffs):
            raise ValueError("columns and coeffs must have equal length")
        n_wires = self.k + self.r
        full_mask = (1 << n_wires) - 1
        mod = 1 << self.l
        norm_cols: list[int] = []
        norm_coeffs: list[int] = []
        for col, c in zip(self.columns, self.coeffs):
            if type(col) is not int or col <= 0 or col > full_mask:
                raise ValueError(f"Column bitmask {col!r} out of range 1..{full_mask}")
            if type(c) is not int:
                raise TypeError(f"Rotation coeff must be int, got {type(c)!r}")
            cm = c % mod
            if cm != 0:
                norm_cols.append(col)
                norm_coeffs.append(cm)
        object.__setattr__(self, "columns", tuple(norm_cols))
        object.__setattr__(self, "coeffs", tuple(norm_coeffs))

    @property
    def n_wires(self) -> int:
        return self.k + self.r

    @property
    def n_rotations(self) -> int:
        return len(self.columns)

    @property
    def n_inputs(self) -> int:
        return sum(rotation_input_cost(c, self.l) for c in self.coeffs)

    @classmethod
    def from_msf_gates(
        cls,
        k: int,
        n_wires: int,
        l: int,
        gates: Sequence[tuple[Sequence[int], int]],
        *,
        name: str = "msf_factory",
    ) -> BorrowedIdentityFactory:
        """Import a gate list `[(support_wires, coeff), ...]` from Magic_state_factory_search."""
        r = n_wires - k
        if r < 0:
            raise ValueError(f"n_wires={n_wires} < k={k}")
        cols: list[int] = []
        coeffs: list[int] = []
        for supp, c in gates:
            mask = 0
            for q in supp:
                if q < 0 or q >= n_wires:
                    raise ValueError(f"Wire {q} out of range 0..{n_wires - 1}")
                mask |= 1 << q
            if mask:
                cols.append(mask)
                coeffs.append(int(c))
        return cls(k=k, r=r, l=l, columns=tuple(cols), coeffs=tuple(coeffs), name=name)

    def fault_pairs(self) -> list[tuple[int, int]]:
        """List of (p_mask_k, s_mask_r) for every noisy level-l input magic state."""
        out_mask = (1 << self.k) - 1
        faults: list[tuple[int, int]] = []
        for col, c in zip(self.columns, self.coeffs):
            cost = rotation_input_cost(c, self.l)
            if cost <= 0:
                continue
            pm = col & out_mask
            sm = col >> self.k
            for _ in range(cost):
                faults.append((pm, sm))
        return faults

    def _subset_sums_up_to_l(self) -> dict[int, int]:
        """Exact sum_{m : T <= S_m} c_m mod 2^l for every nonempty T of size 1..l."""
        mod = 1 << self.l
        sums: dict[int, int] = {}
        for col, c in zip(self.columns, self.coeffs):
            bits = [q for q in range(self.n_wires) if (col >> q) & 1]
            max_d = min(self.l, len(bits))
            for d in range(1, max_d + 1):
                for tup in combinations(bits, d):
                    tm = 0
                    for q in tup:
                        tm |= 1 << q
                    sums[tm] = (sums.get(tm, 0) + c) % mod
        return sums

    def verify_algebraic_structure(self, *, require_non_clifford: bool = True) -> dict[str, Any]:
        """Exact Theorem BI-1 joint multilinear ANF check-decoupling & Clifford synthesis."""
        mod = 1 << self.l
        sums = self._subset_sums_up_to_l()
        out_full = (1 << self.k) - 1

        check_s_pow: dict[int, int] = {}
        check_cz: list[tuple[int, int]] = []
        out_chk_cz: list[tuple[int, int]] = []
        out_anf_terms: list[tuple[tuple[int, ...], int]] = []

        # Exact C_2 divisibility thresholds in Z_{2^l}:
        # deg 1 on check: multiple of 2^{max(l-2, 0)} (at l=2, any deg-1 S is Clifford)
        # deg 2 touching check: multiple of 2^{l-1}
        # deg >= 3 touching check: 0 mod 2^l
        s_unit = 1 << max(self.l - 2, 0)
        cz_unit = 1 << (self.l - 1)

        for tm, s_val in sums.items():
            d = tm.bit_count()
            # ANF coefficient of x^T: (-2)^{d-1} * sum c_m (mod 2^l)
            mult = ((-2) ** (d - 1)) % mod
            anf_c = (mult * s_val) % mod
            if anf_c == 0:
                continue
            chk_part = tm >> self.k
            out_part = tm & out_full
            if chk_part == 0:
                wires = tuple(q for q in range(self.k) if (out_part >> q) & 1)
                out_anf_terms.append((wires, anf_c))
                continue
            # Check-touching monomial! Must satisfy Theorem BI-1 joint ANF condition:
            if d == 1:
                b = (chk_part & -chk_part).bit_length() - 1
                if (anf_c % s_unit) != 0:
                    raise BorrowedIdRefusalError(
                        "NON-CLIFFORD-CHECK-LEAK",
                        f"Check wire {b} has non-Clifford deg-1 ANF coeff {anf_c} mod {mod}",
                        {"check_wire": b, "degree": 1, "coeff": anf_c},
                    )
                sp = ((-anf_c) // s_unit) % 4
                if sp:
                    check_s_pow[b] = sp
            elif d == 2:
                if (anf_c % cz_unit) != 0:
                    wires = [q for q in range(self.n_wires) if (tm >> q) & 1]
                    raise BorrowedIdRefusalError(
                        "NON-CLIFFORD-CHECK-LEAK",
                        f"Deg-2 check-touching pair {wires} has non-Clifford ANF coeff {anf_c} mod {mod}",
                        {"wires": wires, "degree": 2, "coeff": anf_c},
                    )
                if chk_part.bit_count() == 2:
                    qs = [q for q in range(self.r) if (chk_part >> q) & 1]
                    check_cz.append((qs[0], qs[1]))
                else:
                    a = (out_part & -out_part).bit_length() - 1
                    b = (chk_part & -chk_part).bit_length() - 1
                    out_chk_cz.append((a, b))
            else:
                wires = [q for q in range(self.n_wires) if (tm >> q) & 1]
                raise BorrowedIdRefusalError(
                    "NON-CLIFFORD-CHECK-LEAK",
                    f"Deg-{d} check-touching monomial {wires} has nonzero ANF coeff {anf_c} mod {mod}",
                    {"wires": wires, "degree": d, "coeff": anf_c},
                )

        target = LevelLPhasePoly.from_terms(self.k, self.l, out_anf_terms, label=self.name)
        gen_deg = target.dominant_level_l_degree()
        nc_deg = target.dominant_non_clifford_degree() if self.l >= 3 else gen_deg
        if require_non_clifford and nc_deg == 0:
            raise BorrowedIdRefusalError(
                "TRIVIAL-STABILIZER-OUTPUT",
                f"Factory {self.name!r} deposits a trivial Clifford/stabilizer state at level l={self.l}",
                {"l": self.l, "k": self.k},
            )

        clean_target, out_cliff = target.strip_diagonal_cliffords()
        return {
            "target": target,
            "clean_target": clean_target,
            "dominant_level_l_degree": gen_deg,
            "dominant_non_clifford_degree": nc_deg,
            "third_level_target_in_higher_l": bool(self.l >= 4 and gen_deg == 0 and nc_deg > 0),
            "check_s_corrections": check_s_pow,
            "check_cz_corrections": sorted(check_cz),
            "output_check_cz_corrections": sorted(out_chk_cz),
            "output_clifford_corrections": out_cliff,
        }

    def verify_statevector_exact(self) -> dict[str, Any]:
        """Disjoint O_Statevec oracle: exact 2^{n_wires} basis evaluation in Z[omega_{2^l}].
        Requires n_wires <= 12. Independently checks check-decoupling & P_acc(0) == 1.
        """
        if self.n_wires > 12:
            raise ValueError(f"Direct statevector oracle capped at n_wires <= 12, got {self.n_wires}")
        alg = self.verify_algebraic_structure(require_non_clifford=False)
        mod = 1 << self.l
        n_states = 1 << self.n_wires
        s_unit = 1 << max(self.l - 2, 0)
        cz_unit = 1 << (self.l - 1)
        out_mask = (1 << self.k) - 1

        # Build diagonal phases by direct gate application (no ANF / binomials!)
        state_phases = [0] * n_states
        for x in range(n_states):
            ph = 0
            for col, c in zip(self.columns, self.coeffs):
                if (x & col).bit_count() & 1:
                    ph = (ph + c) % mod
            # Apply synthesized Clifford check corrections:
            x_s = x >> self.k
            x_o = x & out_mask
            for b, sp in alg["check_s_corrections"].items():
                if (x_s >> b) & 1:
                    ph = (ph + sp * s_unit) % mod
            for b1, b2 in alg["check_cz_corrections"]:
                if ((x_s >> b1) & 1) and ((x_s >> b2) & 1):
                    ph = (ph + cz_unit) % mod
            for a, b in alg["output_check_cz_corrections"]:
                if ((x_o >> a) & 1) and ((x_s >> b) & 1):
                    ph = (ph + cz_unit) % mod
            state_phases[x] = ph

        # Project check qubits onto |+>^r: unnormalized output amp at x_o is (1/2^r) sum_{x_s} omega^ph
        sv_out: list[ZOmegaPow2] = []
        tgt_sv = alg["target"].state_vector()
        for x_o in range(1 << self.k):
            acc = ZOmegaPow2.zero(mod)
            for x_s in range(1 << self.r):
                x = x_o | (x_s << self.k)
                acc = acc + ZOmegaPow2.omega_pow(mod, state_phases[x])
            # Divide exactly by 2^r (since P_acc(0) == 1 requires every x_s phase equal to x_s=0!):
            sv_out.append(acc.div_exact_int(1 << self.r))
            if sv_out[-1] != tgt_sv[x_o]:
                raise BorrowedIdRefusalError(
                    "STATEVECTOR-ORACLE-MISMATCH",
                    f"Exact Z[omega_{mod}] statevector mismatch at x_o={x_o}",
                )
        return {"verified_statevector_exact": True, "p_acc_noiseless": "1", "cyclotomic_order": mod}

    def certify_distance(self, *, max_exact_weight: int = 7, use_sat_if_available: bool = False) -> DistanceCert:
        """Certify exact Z-fault distance over noisy level-l input slots."""
        faults = self.fault_pairs()
        n_in = len(faults)
        if n_in == 0:
            raise BorrowedIdRefusalError("ZERO-INPUT-FACTORY", f"Factory {self.name!r} has 0 noisy inputs")

        # Weight 1 check:
        w1 = [m for m, (pm, sm) in enumerate(faults) if sm == 0 and pm != 0]
        if w1:
            raise BorrowedIdRefusalError(
                "DISTANCE-1-UNCHECKED-INPUT",
                f"Factory {self.name!r} has {len(w1)} unchecked output-only input fault(s) (d=1)",
                {"witness_inputs": [w1[0]]},
            )

        # Weight 2 check:
        by_syn: dict[int, list[int]] = {}
        for m, (_, sm) in enumerate(faults):
            by_syn.setdefault(sm, []).append(m)
        w2_count = 0
        w2_wit: tuple[int, ...] | None = None
        for idxs in by_syn.values():
            if len(idxs) > 1:
                for i, j in combinations(idxs, 2):
                    if faults[i][0] != faults[j][0]:
                        w2_count += 1
                        if w2_wit is None:
                            w2_wit = (i, j)
        if w2_count > 0:
            assert w2_wit is not None
            return DistanceCert(2, w2_count, w2_wit, "syndrome_collision_w2")

        cap = min(max_exact_weight, n_in)
        found_d: int | None = None
        found_cnt = 0
        found_wit: tuple[int, ...] = ()

        if n_in <= 300 and cap >= 3:
            w3_cnt = 0
            w3_wit: tuple[int, ...] | None = None
            for i, j in combinations(range(n_in), 2):
                s_ij = faults[i][1] ^ faults[j][1]
                p_ij = faults[i][0] ^ faults[j][0]
                for m3 in by_syn.get(s_ij, ()):
                    if m3 > j and (p_ij ^ faults[m3][0]) != 0:
                        w3_cnt += 1
                        if w3_wit is None:
                            w3_wit = (i, j, m3)
            if w3_cnt > 0:
                found_d, found_cnt, found_wit = 3, w3_cnt, w3_wit or ()

        if found_d is None:
            for w in range(4 if n_in <= 300 else 3, cap + 1):
                lw = w // 2
                rw = w - lw
                if comb(n_in, rw) > 400_000:
                    break
                left_map: dict[int, list[tuple[tuple[int, ...], int]]] = {}
                for comb_l in combinations(range(n_in), lw):
                    sm = 0
                    pm = 0
                    for idx in comb_l:
                        pm ^= faults[idx][0]
                        sm ^= faults[idx][1]
                    left_map.setdefault(sm, []).append((comb_l, pm))
                cnt = 0
                wit: tuple[int, ...] | None = None
                for comb_r in combinations(range(n_in), rw):
                    r_min = comb_r[0]
                    sm = 0
                    pm = 0
                    for idx in comb_r:
                        pm ^= faults[idx][0]
                        sm ^= faults[idx][1]
                    for comb_l, l_pm in left_map.get(sm, ()):
                        if comb_l[-1] < r_min and (l_pm ^ pm) != 0:
                            cnt += 1
                            if wit is None:
                                wit = comb_l + comb_r
                if cnt > 0:
                    found_d, found_cnt, found_wit = w, cnt, wit or ()
                    break

        lrat_info: dict[str, Any] | None = None
        if use_sat_if_available and n_in <= 200:
            _ensure_tools_on_syspath()
            try:
                from ftqc_codes import cnf as codes_cnf
                from ftqc_codes import sat as codes_sat

                solver = codes_sat.find_cadical()
                td = found_d if found_d is not None else (cap + 1)
                if solver is not None and td >= 2:
                    chk_rows = [0] * self.r
                    out_rows = [0] * self.k
                    for m, (pm, sm) in enumerate(faults):
                        for a in range(self.k):
                            if (pm >> a) & 1:
                                out_rows[a] |= 1 << m
                        for b in range(self.r):
                            if (sm >> b) & 1:
                                chk_rows[b] |= 1 << m
                    formula = codes_cnf.Formula(n_in, chk_rows, out_rows, td - 1)
                    with tempfile.TemporaryDirectory(prefix="ftqc_bi_sat_") as tmp:
                        res = codes_sat.solve(formula, tmp, "dz_lower", timeout=30, solver=solver)
                        if res[0] == "unsat":
                            lrat_info = res[1]
                        elif res[0] == "sat":
                            word = res[1]
                            cols = tuple(i for i in range(n_in) if (word >> i) & 1)
                            return DistanceCert(len(cols), 1, cols, "cadical_sat_witness", res[2])
            except ImportError:
                pass

        if found_d is None:
            raise BorrowedIdRefusalError(
                "DISTANCE-BUDGET-EXCEEDED",
                f"No harmful fault set up to weight {cap}",
                {"checked_up_to": cap},
            )
        method = "exact_mitm+cadical_lrat" if lrat_info is not None else "exact_mitm"
        return DistanceCert(found_d, found_cnt, found_wit, method, lrat_info)

    def evaluate_at_p(
        self,
        p: Fraction | str | int,
        *,
        distance_cert: DistanceCert | None = None,
        use_sat_if_available: bool = False,
    ) -> dict[str, Any]:
        """Exact all-orders syndrome DP (or certified shell bound) at input Z-error rate p."""
        pf = parse_exact_fraction(p)
        if not (Fraction(0, 1) <= pf <= Fraction(1, 2)):
            raise ValueError(f"p={pf} must lie in [0, 1/2]")
        alg = self.verify_algebraic_structure()
        dcert = distance_cert or self.certify_distance(use_sat_if_available=use_sat_if_available)
        faults = self.fault_pairs()
        n_in = len(faults)
        one_minus_p = Fraction(1, 1) - pf
        d = dcert.distance

        joint_z: dict[int, Fraction] = {}
        p_bits = max(pf.numerator.bit_length(), pf.denominator.bit_length())
        if (self.r + self.k) <= 10 or ((self.r + self.k) <= 13 and p_bits <= 32):
            dp: dict[int, Fraction] = {0: Fraction(1, 1)}
            for pm, sm in faults:
                step = sm | (pm << self.r)
                nxt: dict[int, Fraction] = {}
                for st, prob in dp.items():
                    nxt[st] = nxt.get(st, Fraction(0, 1)) + prob * one_minus_p
                    st2 = st ^ step
                    nxt[st2] = nxt.get(st2, Fraction(0, 1)) + prob * pf
                dp = nxt
            p_triv = dp.get(0, Fraction(0, 1))
            p_acc = p_triv
            for z_mask in range(1, 1 << self.k):
                pr = dp.get(z_mask << self.r, Fraction(0, 1))
                if pr:
                    joint_z[z_mask] = pr
                    p_acc += pr
            p_harm = p_acc - p_triv
            cond_infid = frac_div(p_harm, p_acc) if p_acc > 0 else Fraction(1, 1)
            exact_dp = True
        else:
            p_acc = one_minus_p ** n_in
            lead = dcert.leading_harmful_count * (pf ** d) * (one_minus_p ** (n_in - d))
            tail = eval_binomial_tail_exact(n_in, d, pf)
            p_harm = min(Fraction(1, 1), lead + tail)
            cond_infid = min(Fraction(1, 1), frac_div(p_harm, p_acc)) if p_acc > 0 else Fraction(1, 1)
            exact_dp = False

        # Determine deliverable state count vs output wires (e.g. CS is 1 deliverable 2-qubit state,
        # CCZ is 1 deliverable 3-qubit state, T^k is k deliverable 1-qubit states, etc.)
        return {
            "name": self.name,
            "l": self.l,
            "k": self.k,
            "r": self.r,
            "n_wires": self.n_wires,
            "n_rotations": self.n_rotations,
            "n_inputs": n_in,
            "distance": d,
            "leading_harmful_count": dcert.leading_harmful_count,
            "witness_inputs": list(dcert.witness_inputs),
            "distance_method": dcert.method,
            "lrat_info": dcert.lrat_info,
            "dominant_level_l_degree": alg["dominant_level_l_degree"],
            "dominant_non_clifford_degree": alg["dominant_non_clifford_degree"],
            "target_phases_mod_2l": list(alg["target"].phases),
            "clean_target_phases_mod_2l": list(alg["clean_target"].phases),
            "check_s_corrections": {str(k): v for k, v in alg["check_s_corrections"].items()},
            "check_cz_corrections": [list(pair) for pair in alg["check_cz_corrections"]],
            "output_check_cz_corrections": [list(pair) for pair in alg["output_check_cz_corrections"]],
            "p_input": f"{pf.numerator}/{pf.denominator}",
            "exact_probability_dp": exact_dp,
            "acceptance_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
            "acceptance_lower": round_down_str(p_acc),
            "conditional_infidelity_upper_exact": f"{cond_infid.numerator}/{cond_infid.denominator}",
            "conditional_infidelity_upper": round_up_str(cond_infid),
            "unnormalized_failure_upper_exact": f"{p_harm.numerator}/{p_harm.denominator}",
            "unnormalized_failure_upper": round_up_str(p_harm),
            "joint_z_error_upper": {str(z): f"{pr.numerator}/{pr.denominator}" for z, pr in sorted(joint_z.items())},
        }


# ---------------------------------------------------------------------------
# Builders: Symmetric (Thm 3), Two-Group (Thm 5), Malleable (Prop 6), Catalog
# ---------------------------------------------------------------------------

def build_symmetric_factory(l: int, n_wires: int, s: int, k: int = 1, *, name: str | None = None) -> BorrowedIdentityFactory:
    """SGJ Theorem 3 symmetric family W = {w : w == 1 (mod s)} with all check-touching gates retained."""
    r = n_wires - k
    if r < 1:
        raise ValueError("Require n_wires > k")
    allowed_w = [w for w in range(1, n_wires + 1) if (w - 1) % s == 0]
    out_mask = (1 << k) - 1
    cols: list[int] = []
    coeffs: list[int] = []
    for w in allowed_w:
        for comb_w in combinations(range(n_wires), w):
            mask = sum(1 << q for q in comb_w)
            if (mask >> k) != 0:
                cols.append(mask)
                coeffs.append(1)
    fac = BorrowedIdentityFactory(
        k=k,
        r=r,
        l=l,
        columns=tuple(cols),
        coeffs=tuple(coeffs),
        name=name or f"sym_l{l}_n{n_wires}_s{s}_k{k}",
    )
    fac.verify_algebraic_structure()
    return fac


def build_twogroup_factory(
    l: int,
    n_wires: int,
    k: int,
    s_total: int,
    s_o: int,
    *,
    s_s: int = 1,
    neg_check_only: bool = False,
    name: str | None = None,
) -> BorrowedIdentityFactory:
    """SGJ Theorem 5 two-group family on k outputs and r = n_wires - k checks."""
    r = n_wires - k
    if r < 1:
        raise ValueError("Require n_wires > k")
    w_total = {w for w in range(1, n_wires + 1) if (w - 1) % s_total == 0}
    w_o_set = [0] + [w for w in range(1, k + 1) if (w - 1) % s_o == 0]
    w_s_set = [w for w in range(1, r + 1) if (w - 1) % s_s == 0]
    mod = 1 << l
    cols: list[int] = []
    coeffs: list[int] = []
    for w_o in w_o_set:
        for w_s in w_s_set:
            if (w_o + w_s) not in w_total:
                continue
            sign = (mod - 1) if (neg_check_only and w_o == 0) else 1
            for a_tup in combinations(range(k), w_o):
                for b_tup in combinations(range(k, n_wires), w_s):
                    mask = sum(1 << q for q in (*a_tup, *b_tup))
                    cols.append(mask)
                    coeffs.append(sign)
    fac = BorrowedIdentityFactory(
        k=k,
        r=r,
        l=l,
        columns=tuple(cols),
        coeffs=tuple(coeffs),
        name=name or f"tg_l{l}_n{n_wires}_k{k}_st{s_total}_so{s_o}",
    )
    fac.verify_algebraic_structure()
    return fac


def build_malleable_parent_cuts(l: int, n_wires: int, s: int) -> list[BorrowedIdentityFactory]:
    """SGJ Prop. 6 malleable parent cuts j = 1..n_wires-1 (checks 0..j-1, outputs j..n_wires-1)."""
    allowed_w = [w for w in range(1, n_wires + 1) if (w - 1) % s == 0]
    all_parent_cols = [
        sum(1 << q for q in comb_w)
        for w in allowed_w
        for comb_w in combinations(range(n_wires), w)
    ]
    cuts: list[BorrowedIdentityFactory] = []
    for j in range(1, n_wires):
        # Remap checks 0..j-1 -> k..n_wires-1 and outputs j..n_wires-1 -> 0..k-1
        k = n_wires - j
        cols: list[int] = []
        coeffs: list[int] = []
        for orig_m in all_parent_cols:
            chk_orig = orig_m & ((1 << j) - 1)
            if chk_orig == 0:
                continue
            out_orig = orig_m >> j
            new_m = out_orig | (chk_orig << k)
            cols.append(new_m)
            coeffs.append(1)
        fac = BorrowedIdentityFactory(
            k=k,
            r=j,
            l=l,
            columns=tuple(cols),
            coeffs=tuple(coeffs),
            name=f"malleable_l{l}_n{n_wires}_s{s}_cut{j}",
        )
        fac.verify_algebraic_structure()
        cuts.append(fac)
    return cuts


def _build_synthillation_14_6_2_2ccz() -> BorrowedIdentityFactory:
    """Campbell-Howard [[14, 6, 2]] (6m+2 at m=2) 14T -> 2 CCZ factory (k=6, r=1, A_2=91)."""
    cols = [m0 | (1 << 6) for m0 in range(1, 8)] + [(m1 << 3) | (1 << 6) for m1 in range(1, 8)]
    return BorrowedIdentityFactory(
        k=6,
        r=1,
        l=3,
        columns=tuple(cols),
        coeffs=tuple([1] * len(cols)),
        name="sgj_14_6_2_2ccz",
    )


def _build_sgj_12_3_2_cs2_ccz() -> BorrowedIdentityFactory:
    """SGJ [[12, 3, 2]] T -> CS_{01} CS_{02} (~CCZ) factory (k=3, r=2, N_wires=5, A_2=18)."""
    gates = [
        ([3], 1), ([4], 1),
        ([0, 3, 4], 1), ([1, 3, 4], 1), ([2, 3, 4], 1),
        ([0, 1, 3], 1), ([0, 1, 4], 1),
        ([0, 2, 3], 1), ([0, 2, 4], 1),
        ([1, 2, 3], 1), ([1, 2, 4], 1),
        ([0, 1, 2, 3, 4], 1),
    ]
    return BorrowedIdentityFactory.from_msf_gates(3, 5, 3, gates, name="sgj_12_3_2_cs2_ccz")


def _build_sgj_18_4_2_2cs() -> BorrowedIdentityFactory:
    """SGJ [[18, 4, 2]] T -> CS_{01} CS_{23} factory (k=4, r=2, N_wires=6, A_2=45)."""
    # Derived from staged_best CS03,CS12 relabeled so outputs are (0,1)+(2,3)
    gates = [
        ([0, 4], 1), ([0, 5], 1), ([1, 4], 1), ([1, 5], 1),
        ([0, 4, 5], 1), ([1, 4, 5], 1),
        ([0, 1, 4], 1), ([0, 1, 5], 1), ([0, 1, 4, 5], 1),
        ([2, 4], 1), ([2, 5], 1), ([3, 4], 1), ([3, 5], 1),
        ([2, 4, 5], 1), ([3, 4, 5], 1),
        ([2, 3, 4], 1), ([2, 3, 5], 1), ([2, 3, 4, 5], 1),
    ]
    return BorrowedIdentityFactory.from_msf_gates(4, 6, 3, gates, name="sgj_18_4_2_2cs")


def _build_sgj_18_5_2_cs_ccz() -> BorrowedIdentityFactory:
    """SGJ [[18, 5, 2]] mixed T -> CCZ_{012} + CS_{34} factory (k=5, r=2, N_wires=7, A_2=57)."""
    gates = [
        ([5], 1), ([6], 1),
        ([0, 5, 6], 1), ([1, 5, 6], 1), ([2, 5, 6], 1),
        ([0, 1, 5, 6], 1), ([0, 2, 5, 6], 1), ([1, 2, 5, 6], 1),
        ([0, 1, 2, 5, 6], 1),
        ([3, 5], 1), ([3, 6], 1), ([4, 5], 1), ([4, 6], 1),
        ([3, 5, 6], 1), ([4, 5, 6], 1),
        ([3, 4, 5], 1), ([3, 4, 6], 1), ([3, 4, 5, 6], 1),
    ]
    return BorrowedIdentityFactory.from_msf_gates(5, 7, 3, gates, name="sgj_18_5_2_cs_ccz")



def _build_sgj_8_5_2_ccz_padded() -> BorrowedIdentityFactory:
    """SGJ Fig. 6(c) 6-qubit parent [[8, 5, 2]] Clifford-padded CCZ factory (k=5, r=1, A_2=28)."""
    # Check wire 5 (from q0 in Fig. 6c), outputs 0..4 (from q1..q5 in Fig. 6c):
    gates = [
        ([0, 2, 3, 4, 5], 1), ([1, 2, 3, 4, 5], 1),
        ([0, 4, 5], 1), ([1, 4, 5], 1),
        ([0, 3, 5], 1), ([1, 3, 5], 1),
        ([0, 2, 5], 1), ([1, 2, 5], 1),
    ]
    return BorrowedIdentityFactory.from_msf_gates(5, 6, 3, gates, name="sgj_8_5_2_ccz_padded")

SGJ_CATALOG_BUILDERS = {
    # l = 2
    "sgj_4_2_2_cz": lambda: build_twogroup_factory(2, 3, 2, 1, 1, name="sgj_4_2_2_cz"),
    "sgj_6_1_2_s": lambda: build_symmetric_factory(2, 3, 1, 1, name="sgj_6_1_2_s"),
    "sgj_6_2_2_s2": lambda: build_twogroup_factory(2, 4, 2, 2, 1, name="sgj_6_2_2_s2"),
    "sgj_7_1_3_s": lambda: build_symmetric_factory(2, 4, 2, 1, name="sgj_7_1_3_s"),
    # l = 3
    "sgj_8_3_2_ccz": lambda: build_symmetric_factory(3, 4, 1, 3, name="sgj_8_3_2_ccz"),
    "sgj_8_4_2_ccz_padded": lambda: build_twogroup_factory(3, 5, 4, 2, 1, name="sgj_8_4_2_ccz_padded"),
    "sgj_8_5_2_ccz_padded": _build_sgj_8_5_2_ccz_padded,
    "sgj_12_2_2_cs": lambda: build_twogroup_factory(3, 4, 2, 1, 1, name="sgj_12_2_2_cs"),
    "sgj_12_3_2_cs2_ccz": _build_sgj_12_3_2_cs2_ccz,
    "sgj_14_1_2_t": lambda: build_symmetric_factory(3, 4, 1, 1, name="sgj_14_1_2_t"),
    "sgj_14_2_2_t2": lambda: build_twogroup_factory(3, 5, 2, 2, 1, name="sgj_14_2_2_t2"),
    "sgj_15_1_3_t": lambda: build_symmetric_factory(3, 5, 2, 1, name="sgj_15_1_3_t"),
    "sgj_20_4_2_t4": lambda: build_twogroup_factory(3, 7, 4, 2, 3, neg_check_only=True, name="sgj_20_4_2_t4"),
    "sgj_26_6_2_t6": lambda: build_twogroup_factory(3, 9, 6, 2, 5, name="sgj_26_6_2_t6"),
    "sgj_14_6_2_2ccz": _build_synthillation_14_6_2_2ccz,
    "sgj_18_4_2_2cs": _build_sgj_18_4_2_2cs,
    "sgj_18_5_2_cs_ccz": _build_sgj_18_5_2_cs_ccz,
    # l = 4
    "sgj_16_4_2_cccz": lambda: build_symmetric_factory(4, 5, 1, 4, name="sgj_16_4_2_cccz"),
    "sgj_24_3_2_ccs": lambda: build_twogroup_factory(4, 5, 3, 1, 1, name="sgj_24_3_2_ccs"),
    "sgj_28_2_2_ct": lambda: build_twogroup_factory(4, 5, 2, 1, 1, name="sgj_28_2_2_ct"),
    "sgj_30_1_2_sqrtt": lambda: build_symmetric_factory(4, 5, 1, 1, name="sgj_30_1_2_sqrtt"),
    "sgj_31_1_3_sqrtt": lambda: build_symmetric_factory(4, 6, 2, 1, name="sgj_31_1_3_sqrtt"),
}

SGJ_CATALOG_NAMES = tuple(sorted(SGJ_CATALOG_BUILDERS.keys()))


def get_sgj_catalog_factory(name: str) -> BorrowedIdentityFactory:
    key = name.strip().lower()
    if key not in SGJ_CATALOG_BUILDERS:
        raise ValueError(f"Unknown SGJ borrowed-identity catalog factory {name!r}")
    return SGJ_CATALOG_BUILDERS[key]()


def compute_active_qubits(factory: BorrowedIdentityFactory, *, max_bnb_nodes: int = 80_000) -> dict[str, Any]:
    """Compute certified recycled active-qubit count and physical schedule.
    Uses ftqc_magic.recycle.compress_active_qubits when l == 3 and all coeffs are odd in Z_8,
    and falls back to exact greedy interval trace for general l / extended coefficients.
    """
    _ensure_tools_on_syspath()
    can_use_binary_recycle = (
        factory.l == 3
        and all((c & 1) == 1 for c in factory.coeffs)
        and factory.n_rotations == factory.n_inputs
    )
    if can_use_binary_recycle:
        try:
            from ftqc_magic.matrix import BinaryFactory
            from ftqc_magic.recycle import compress_active_qubits

            out_mask = (1 << factory.k) - 1
            cols = [(c & out_mask, c >> factory.k) for c in factory.columns]
            gamma = [1 if c == 1 else (7 if c == 7 else c) for c in factory.coeffs]
            bf = BinaryFactory.from_columns(
                factory.k, factory.r, cols, gamma=gamma, name=factory.name
            )
            rsched = compress_active_qubits(bf, max_bnb_nodes=max_bnb_nodes, certify_lrat=False)
            d = rsched.to_dict()
            d["events"] = [list(ev) for ev in rsched.events]
            d["method"] = "ftqc_magic_recycle_bnb"
            return d
        except Exception:
            pass

    # General greedy check-lifetime trace over rotation order (keeps all wires active over their span):
    n = factory.n_rotations
    first_pos = [n] * factory.n_wires
    last_pos = [-1] * factory.n_wires
    for t, col in enumerate(factory.columns):
        for w in range(factory.n_wires):
            if (col >> w) & 1:
                if t < first_pos[w]:
                    first_pos[w] = t
                if t > last_pos[w]:
                    last_pos[w] = t
    for a in range(factory.k):
        if last_pos[a] >= 0:
            last_pos[a] = n - 1
    trace = [sum(1 for w in range(factory.n_wires) if first_pos[w] <= t <= last_pos[w]) for t in range(n)]
    peak = max(trace) if trace else factory.n_wires
    return {
        "original_wires": factory.n_wires,
        "active_qubits": peak,
        "qubits_saved": factory.n_wires - peak,
        "column_order": list(range(n)),
        "active_trace": trace,
        "method": "direct_interval_trace",
    }
