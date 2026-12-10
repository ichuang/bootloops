"""Check-symmetry-broken SAT + LRAT solver for d >= 3 multi-output l=3 borrowed identities.

Uses Theorem BI-5:
- At l=3 (modulus 8), c_m in {0, 1} without duplicate columns is complete up to diagonal Cliffords.
- Lexicographic symmetry breaking is applied ONLY on check rows S (never on output wires O for
  asymmetric targets!).
- Every UNSAT result is certified by an LRAT proof re-checked by `ftqc_codes.lrat.check`.
- Every SAT witness is converted to a `BorrowedIdentityFactory` and independently certified.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from itertools import combinations
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Sequence

from .borrowed_id import BorrowedIdentityFactory
from .phase_poly import LevelLPhasePoly


def _ensure_tools_on_syspath() -> None:
    tools_dir = Path(__file__).resolve().parents[1]
    if tools_dir.joinpath("ftqc_codes").is_dir():
        s = str(tools_dir)
        if s not in sys.path:
            sys.path.insert(0, s)


@dataclass(frozen=True)
class MultiOutputSATInstance:
    k: int
    r: int
    d_min: int
    n_max: int | None
    target: LevelLPhasePoly
    candidates: tuple[tuple[int, int], ...]
    nvars: int
    clauses: tuple[tuple[int, ...], ...]
    symmetry_break_checks: bool

    def dimacs(self) -> str:
        lines = [f"p cnf {self.nvars} {len(self.clauses)}"]
        for cl in self.clauses:
            lines.append(" ".join(str(x) for x in cl) + " 0" if cl else "0")
        return "\n".join(lines) + "\n"

    def extract_factory(self, true_vars: set[int], *, name: str | None = None) -> BorrowedIdentityFactory:
        cols: list[int] = []
        for idx, (pm, sm) in enumerate(self.candidates):
            if (idx + 1) in true_vars:
                cols.append(pm | (sm << self.k))
        return BorrowedIdentityFactory(
            k=self.k,
            r=self.r,
            l=3,
            columns=tuple(cols),
            coeffs=tuple([1] * len(cols)),
            name=name or f"sat_l3_k{self.k}_r{self.r}_d{self.d_min}",
        )


def encode_multi_output_d3_cnf(
    k: int,
    r: int,
    target: LevelLPhasePoly,
    *,
    d_min: int = 3,
    n_max: int | None = None,
    symmetry_break_checks: bool = True,
) -> MultiOutputSATInstance:
    """Encode l=3 borrowed-identity existence at distance >= d_min over check-nonzero columns."""
    if target.k != k or target.l != 3:
        raise ValueError("Target must have matching k and l=3")
    if r < 1 or d_min < 2 or d_min > 3:
        raise ValueError("Supports r >= 1 and d_min in {2, 3}")

    # Candidates: all (pm, sm) with sm != 0 in 1..2^r - 1, pm in 0..2^k - 1
    candidates = tuple(
        (pm, sm) for sm in range(1, 1 << r) for pm in range(1 << k)
    )
    m_cand = len(candidates)
    cand_to_var = {pair: idx + 1 for idx, pair in enumerate(candidates)}
    nvars = m_cand
    clauses: list[tuple[int, ...]] = []

    def new_var() -> int:
        nonlocal nvars
        nvars += 1
        return nvars

    def add_xor_tree(var_list: Sequence[int], rhs: int) -> None:
        if not var_list:
            if rhs & 1:
                clauses.append(())
            return
        cur = list(var_list)
        # Balanced 3-XOR tree reduction (shallow O(log_3 L) propagation depth)
        while len(cur) > 3:
            nxt: list[int] = []
            i = 0
            while i + 2 < len(cur):
                a, b, c = cur[i], cur[i + 1], cur[i + 2]
                t = new_var()
                clauses.extend([
                    (-t, a, b, c), (-t, a, -b, -c), (-t, -a, b, -c), (-t, -a, -b, c),
                    (t, -a, -b, -c), (t, -a, b, c), (t, a, -b, c), (t, a, b, -c),
                ])
                nxt.append(t)
                i += 3
            if i + 1 < len(cur):
                a, b = cur[i], cur[i + 1]
                t = new_var()
                clauses.extend([(-t, a, b), (-t, -a, -b), (t, -a, b), (t, a, -b)])
                nxt.append(t)
                i += 2
            while i < len(cur):
                nxt.append(cur[i])
                i += 1
            cur = nxt
        if len(cur) == 1:
            clauses.append((cur[0],) if (rhs & 1) else (-cur[0],))
        elif len(cur) == 2:
            a, b = cur
            if rhs & 1:
                clauses.extend([(a, b), (-a, -b)])
            else:
                clauses.extend([(-a, b), (a, -b)])
        else:
            a, b, c = cur
            if rhs & 1:
                clauses.extend([(a, b, c), (a, -b, -c), (-a, b, -c), (-a, -b, c)])
            else:
                clauses.extend([(-a, -b, -c), (-a, b, c), (a, -b, c), (a, b, -c)])

    def add_sequential_at_most(var_list: Sequence[int], bound: int) -> None:
        n_v = len(var_list)
        if bound >= n_v:
            return
        if bound == 0:
            for v in var_list:
                clauses.append((-v,))
            return
        s = [[new_var() for _ in range(bound)] for _ in range(n_v - 1)]
        clauses.append((-var_list[0], s[0][0]))
        for j in range(1, bound):
            clauses.append((-s[0][j],))
        for i in range(1, n_v - 1):
            clauses.append((-var_list[i], s[i][0]))
            clauses.append((-s[i - 1][0], s[i][0]))
            for j in range(1, bound):
                clauses.append((-var_list[i], -s[i - 1][j - 1], s[i][j]))
                clauses.append((-s[i - 1][j], s[i][j]))
            clauses.append((-var_list[i], -s[i - 1][bound - 1]))
        clauses.append((-var_list[-1], -s[n_v - 2][bound - 1]))

    # 2. Distance >= d_min constraints (sm != 0 already rules out w=1):
    # w = 2: forbid two distinct pm on the SAME sm!
    if d_min >= 3:
        for sm in range(1, 1 << r):
            for p1, p2 in combinations(range(1 << k), 2):
                v1 = cand_to_var[(p1, sm)]
                v2 = cand_to_var[(p2, sm)]
                clauses.append((-v1, -v2))

    # 1. Exact l=3 moment parity equations with AMO-collapsed z_{sm, o_mask} + GF(2) RREF:
    tgt_anf = target.anf()
    n_wires = k + r
    full_o_mask = (1 << k) - 1

    if d_min >= 3:
        # At d_min >= 3, at most 1 pm is active per sm, so z_{sm, o_mask} <-> OR_{pm >= o_mask} x_{pm, sm}
        # equals XOR_{pm >= o_mask} x_{pm, sm}, collapsing linear equation widths by 2^(k - |o_mask|).
        z_vars: dict[tuple[int, int], int] = {}
        for sm in range(1, 1 << r):
            for o_mask in range(1 << k):
                if o_mask == full_o_mask:
                    z_vars[(sm, o_mask)] = cand_to_var[(full_o_mask, sm)]
                else:
                    zv = new_var()
                    z_vars[(sm, o_mask)] = zv
                    support = [cand_to_var[(pm, sm)] for pm in range(1 << k) if (pm & o_mask) == o_mask]
                    clauses.append((-zv, *support))
                    for xv in support:
                        clauses.append((zv, -xv))

        lin_eqs: list[tuple[int, int]] = []
        idx_map: dict[tuple[int, int], int] = {key: i for i, key in enumerate(z_vars)}
        inv_idx_map: list[tuple[int, int]] = list(z_vars.keys())
        for deg in (1, 2, 3):
            div = 1 << (deg - 1)
            for tup in combinations(range(n_wires), deg):
                t_mask = sum(1 << w for w in tup)
                o_mask = t_mask & full_o_mask
                s_mask = t_mask >> k
                row_mask = 0
                for sm in range(1, 1 << r):
                    if (sm & s_mask) == s_mask:
                        row_mask |= 1 << idx_map[(sm, o_mask)]
                rhs = ((tgt_anf[o_mask] // div) & 1) if s_mask == 0 else 0
                lin_eqs.append((row_mask, rhs))

        # Exact GF(2) RREF on (row_mask, rhs) preserving solution set identically
        pivots: list[tuple[int, int]] = []
        piv_cols: list[int] = []
        for rm, rh in lin_eqs:
            for p_col, (p_rm, p_rh) in zip(piv_cols, pivots):
                if (rm >> p_col) & 1:
                    rm ^= p_rm
                    rh ^= p_rh
            if rm == 0:
                if rh & 1:
                    clauses.append(())
                continue
            lsb = (rm & -rm).bit_length() - 1
            for j in range(len(pivots)):
                p_rm, p_rh = pivots[j]
                if (p_rm >> lsb) & 1:
                    pivots[j] = (p_rm ^ rm, p_rh ^ rh)
            piv_cols.append(lsb)
            pivots.append((rm, rh))
        for rm, rh in pivots:
            vlist = []
            m = rm
            while m:
                b = m & -m
                bi = b.bit_length() - 1
                vlist.append(z_vars[inv_idx_map[bi]])
                m ^= b
            add_xor_tree(vlist, rh)
    else:
        for deg in (1, 2, 3):
            div = 1 << (deg - 1)
            for tup in combinations(range(n_wires), deg):
                t_mask = sum(1 << w for w in tup)
                o_mask = t_mask & full_o_mask
                s_mask = t_mask >> k
                hitting = [
                    idx + 1
                    for idx, (pm, sm) in enumerate(candidates)
                    if (pm & o_mask) == o_mask and (sm & s_mask) == s_mask
                ]
                rhs = ((tgt_anf[o_mask] // div) & 1) if s_mask == 0 else 0
                add_xor_tree(hitting, rhs)

    # 3. Optional check-row lexicographic symmetry breaking (sound by BI-5!):
    if symmetry_break_checks and r >= 2:
        # Order check bits by check-column-subset count/lex: require sum_{pm} x_{pm, 1<<b} >= ...
        # More directly: check-row weight / bit-vector lex on the single-bit check syndromes,
        # or simply require that the first non-zero check bit in sorted (pm, sm) order is bit 0:
        # Enforce check row b=0..r-2 <=_lex check row b+1 over column index!
        # Wait: exact S_r symmetry breaking over all columns is subtle when columns are unordered,
        # whereas forcing check-only syndrome weights or bit counts:
        # Simplest 100%-sound S_r symmetry break: for any adjacent check bits (b, b+1),
        # require that the number of active columns with check_bit_b == 1 is <= check_bit_{b+1} == 1?
        # Even simpler and 100% sound on S_r: bit-swap symmetry between check wire b and b+1
        # maps sm -> swap_bits(sm, b, b+1). Ordering the bitmask vector of (sm == 1<<b) vs (sm == 1<<(b+1))?
        # Let's enforce check-bit lexicographic order via pure implication: if no column has (sm == 1<<(b+1)),
        # allow all; wait — check-row symmetry maps the whole column set!
        # A 100% sound and zero-overhead S_r break: break symmetry on check-only syndromes or simply
        # assign check-row lex order on the FIRST difference across columns: wait — columns in candidates
        # are already ordered by (sm, pm). Actually, requiring weight(row_0) <= weight(row_1) <= ... <= weight(row_{r-1})
        # is 100% invariant under S_r? Wait: permuting check wires DOES preserve row weights, so sorting check rows
        # by Hamming weight is NOT losing any orbit, AND wait: sequential counter on all 2^(k+r-1) vars is big.
        # Better: require that the smallest `pm` having `sm == (1<<b)`? No, some `sm = 1<<b` may have 0 columns!
        # Most compact 100% sound S_r break: for each b in 0..r-2, if ANY column has check_bit_b != check_bit_{b+1},
        # the lexicographically smallest (pm, sm) with (b=0, b+1=1) precedes... Wait: that needs auxiliary chain!
        # Let's implement the exact 2-var-per-bucket lex chain comparing check-row b vs check-row b+1 over
        # (pm, base_sm) buckets where base_sm has bits {b, b+1} = 0! That's only 2^{k+r-2} buckets and 100% exact!
        for b in range(r - 1):
            m_b = 1 << b
            m_b1 = 1 << (b + 1)
            mask_pair = m_b | m_b1
            prev_eq: int | None = None
            for base_sm in range(1 << r):
                if base_sm & mask_pair:
                    continue
                for pm in range(1 << k):
                    sm_01 = base_sm | m_b1  # bit b = 0, bit b+1 = 1
                    sm_10 = base_sm | m_b   # bit b = 1, bit b+1 = 0
                    if sm_01 == 0 or sm_10 == 0:
                        continue
                    v01 = cand_to_var[(pm, sm_01)]
                    v10 = cand_to_var[(pm, sm_10)]
                    # Enforce row_b <=_lex row_{b+1}: at first mismatch, v10=0, v01=1 (i.e. not (v10 and not v01))
                    if prev_eq is None:
                        clauses.append((-v10, v01))
                    else:
                        clauses.append((-prev_eq, -v10, v01))
                    nxt_eq = new_var()
                    # nxt_eq <-> prev_eq AND (v10 == v01)
                    if prev_eq is None:
                        clauses.extend([(-nxt_eq, -v10, v01), (-nxt_eq, v10, -v01)])
                        clauses.extend([(nxt_eq, v10, v01), (nxt_eq, -v10, -v01)])
                    else:
                        clauses.extend([(-nxt_eq, prev_eq), (-nxt_eq, -v10, v01), (-nxt_eq, v10, -v01)])
                        clauses.extend([(nxt_eq, -prev_eq, v10, v01), (nxt_eq, -prev_eq, -v10, -v01)])
                    prev_eq = nxt_eq

    if n_max is not None:
        add_sequential_at_most(list(range(1, m_cand + 1)), n_max)

    return MultiOutputSATInstance(
        k=k,
        r=r,
        d_min=d_min,
        n_max=n_max,
        target=target,
        candidates=candidates,
        nvars=nvars,
        clauses=tuple(clauses),
        symmetry_break_checks=symmetry_break_checks,
    )


def find_cadical_binary() -> str | None:
    _ensure_tools_on_syspath()
    try:
        from ftqc_codes import sat as codes_sat

        b = codes_sat.find_cadical()
        if b:
            return b
    except ImportError:
        pass
    for cand in ("cadical", str(Path.home().joinpath(".local", "bin", "cadical"))):
        if Path(cand).is_file():
            return cand
        w = shutil.which(cand)
        if w:
            return w
    return None


def solve_multi_output_d3_with_lrat(
    inst: MultiOutputSATInstance,
    *,
    timeout_sec: int = 60,
    solver_bin: str | None = None,
    scratch_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Run CaDiCaL with LRAT proof logging and independently verify UNSAT via `ftqc_codes.lrat`."""
    _ensure_tools_on_syspath()
    from ftqc_codes import lrat as codes_lrat

    bin_path = solver_bin or find_cadical_binary()
    if bin_path is None:
        raise FileNotFoundError("CaDiCaL binary not found; install cadical or set FTQC_CODES_CADICAL")

    base_tmp = str(scratch_dir) if scratch_dir is not None else os.environ.get("FTQC_SCRATCH_DIR")
    with tempfile.TemporaryDirectory(prefix="ftqc_bi_d3_", dir=base_tmp) as tmp:
        tmp_dir = Path(tmp)
        cnf_path = tmp_dir.joinpath("problem.cnf")
        lrat_path = tmp_dir.joinpath("proof.lrat")
        cnf_text = inst.dimacs()
        cnf_path.write_text(cnf_text, encoding="utf-8")

        model_flags = []
        try:
            help_out = subprocess.run([bin_path, "--help"], capture_output=True, text=True, timeout=10).stdout
            if "modelalllits" in help_out:
                model_flags = ["--modelalllits=true"]
        except (OSError, subprocess.TimeoutExpired):
            pass

        proc = subprocess.run(
            [bin_path, "--lrat", "--no-binary", "-q", *model_flags, str(cnf_path), str(lrat_path)],
            capture_output=True,
            text=True,
            timeout=timeout_sec,
            check=False,
        )
        rc = proc.returncode
        if rc == 20:
            proof_bytes = lrat_path.read_bytes()
            lrat_res = codes_lrat.check(cnf_text, proof_bytes)
            return {
                "status": "unsat",
                "k": inst.k,
                "r": inst.r,
                "d_min": inst.d_min,
                "n_max": inst.n_max,
                "nvars": inst.nvars,
                "nclauses": len(inst.clauses),
                "cnf_sha256": hashlib.sha256(cnf_text.encode("utf-8")).hexdigest(),
                "lrat_verified": True,
                "lrat_proof_sha256": hashlib.sha256(proof_bytes).hexdigest(),
                "lrat_info": lrat_res,
                "lrat_bytes": len(proof_bytes),
            }
        if rc == 10:
            true_vars: set[int] = set()
            for line in proc.stdout.splitlines():
                if line.startswith("v "):
                    for tok in line[2:].split():
                        val = int(tok)
                        if val > 0:
                            true_vars.add(val)
            fac = inst.extract_factory(true_vars)
            alg = fac.verify_algebraic_structure()
            dc = fac.certify_distance(use_sat_if_available=False)
            if dc.distance < inst.d_min:
                raise RuntimeError(f"SAT witness failed distance check: {dc.distance} < {inst.d_min}")
            return {
                "status": "sat",
                "k": inst.k,
                "r": inst.r,
                "d_min": inst.d_min,
                "n_max": inst.n_max,
                "n_inputs": fac.n_inputs,
                "distance": dc.distance,
                "leading_harmful_count": dc.leading_harmful_count,
                "columns": list(fac.columns),
                "target_matches": alg["target"].equivalent_up_to_diagonal_clifford(inst.target),
            }
        raise RuntimeError(f"CaDiCaL exited with unexpected code {rc}: {proc.stderr[-300:]}")
